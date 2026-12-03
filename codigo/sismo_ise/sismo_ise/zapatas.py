# -*- coding: utf-8 -*-
"""
zapatas.py — Verificación de zapatas aisladas (etapa 3).

  1. reacciones(datos): reacciones del modelo 3D de la etapa 1 en cada apoyo: gravedad (CM, CV, CV AZOTEA) y sismo
     espectral E.030-2026 (CQC, 100 % + % ortogonal, escalado al cortante mínimo y con la torsión accidental).
  2. verificar(datos, reac): E.050 (presión en servicio, presión con sismo 0.8E frente a FACTOR_SISMO_QADM·qadm, volteo,
     deslizamiento) y E.060 (punzonamiento, cortante en una dirección, flexión). Peso de la zapata y del relleno incluidos.
  3. cabeceo(datos, R, c): capacidad de momento por cabeceo de la ASCE 41-23 (8.4.2.3), Mc = L·P/2·(1 − q/qc), frente al
     momento en la base de la zapata en el punto de desempeño del pushover con resortes lineales.
  4. giros(datos, R, c): con el pushover sobre lecho de Winkler sin tracción (modelo2d, winkler=True), giro de cabeceo de
     cada zapata frente a los límites IO, LS y CP de la Tabla 8-8 de la ASCE 41-23 (valores reproducidos en FEMA P-2208, Apéndice D).
Unidades: tf, m.
"""
import math
import numpy as np
import pandas as pd
import openseespy.opensees as ops
from . import nolineal as NL, entrada

# ------------------------------------------------------------------ 1. reacciones del modelo 3D
def _apoyos(mod):
    return {p: mod["NUDO"][(p, "Base")] for (p, piso) in mod["NUDO"] if piso == "Base" and "~" not in p}

def _reac(nodos):
    ops.reactions(); return {p: np.array(ops.nodeReaction(n)[:5]) for p, n in nodos.items()}     # Fx Fy Fz Mx My

def reacciones(datos):
    from . import modelo3d, e030
    G = {}
    for k, lc in enumerate(datos["FUENTE_MASA"], 1):
        mod = modelo3d.construir(datos)
        for j in range(1, 50):
            if j == k: continue
            try: ops.remove("loadPattern", j)
            except Exception: pass
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
        ops.test("NormDispIncr", 1e-10, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0)
        ops.analysis("Static"); ops.analyze(1)
        G[lc] = {p: v.tolist() for p, v in _reac(_apoyos(mod)).items()}; ops.wipe()
    p = e030.parametros(datos); M = e030.preparar(datos); e030.modal(M); A = _apoyos(M["mod"]); nm = len(M["T"])
    def resolver(cargas):
        ops.timeSeries("Constant", 777); ops.pattern("Plain", 777, 777)
        for nd, (fx, fy, mz) in cargas.items(): ops.load(nd, fx, fy, 0, 0, 0, mz)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
        ops.test("NormDispIncr", 1e-12, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0)
        ops.analysis("Static"); ops.analyze(1); r = _reac(A)
        ops.remove("loadPattern", 777); ops.wipeAnalysis(); ops.setTime(0.0); ops.remove("timeSeries", 777)
        return r
    Rm = []
    for j in range(nm):
        F = M["Mv"] * M["phi"][:, j]
        Rm.append(resolver({m: (F[3 * i], F[3 * i + 1], F[3 * i + 2]) for i, m in enumerate(M["maestros"])}))
    pts = sorted(A, key=lambda s: (len(s), s)); S = {}
    for d, D in ((0, "X"), (1, "Y")):
        tot = {q: np.zeros(5) for q in pts}; Vb = 0.0
        for dc, fac in [(d, 1.0)] + ([(1 - d, p["ortogonal"])] if p["ortogonal"] > 0 else []):
            sa = np.array([e030.Sa(T, p) for T in M["T"]]) * fac; amp = M["Gamma"][:, dc] * sa
            for q in pts: tot[q] += e030.cqc(np.array([Rm[j][q] * amp[j] for j in range(nm)]), M["w"], p["amort"]) ** 2
            if dc == d: Vb = float(e030.cqc(np.array([sum(Rm[j][q][d] for q in pts) * amp[j] for j in range(nm)]), M["w"], p["amort"]))
        tot = {q: np.sqrt(v) for q, v in tot.items()}
        est = e030.estatico(M, p, d); Vest = est["V"]; esc = max(1.0, p["Vmin"] * Vest / Vb)
        Fpiso = est["F"] * (Vb / Vest); L = M["Ly"] if d == 0 else M["Lx"]
        rt = resolver({m: (0, 0, p["ecc"] * L * Fpiso[i]) for i, m in enumerate(M["maestros"])})
        S[D] = dict(Vdin=Vb, Vest=Vest, escala=esc, R={q: ((tot[q] + np.abs(rt[q])) * esc).tolist() for q in pts})
    ops.wipe()
    return dict(grav=G, sismo=S)

# ------------------------------------------------------------------ 2. E.050 y E.060
def estado(N, Mx, My, Bx, By):
    """'ok' (sin despegue), 'parcial' (resultante fuera del núcleo central) o 'vuelco' (fuera de la zapata o tracción neta)."""
    if N <= 0: return "vuelco", float("inf")
    ex, ey = abs(My) / N, abs(Mx) / N; r = max(ex / Bx, ey / By)
    if ex / Bx + ey / By <= 1 / 6: return "ok", r
    if ex < Bx / 2 and ey < By / 2: return "parcial", r
    return "vuelco", r

def presion(N, Mx, My, Bx, By):
    """Mx alrededor de X (varía con y), My alrededor de Y (varía con x). Con despegue: área efectiva de Meyerhof."""
    A = Bx * By
    qmax = N / A + 6 * abs(Mx) / (Bx * By ** 2) + 6 * abs(My) / (By * Bx ** 2)
    qmin = N / A - 6 * abs(Mx) / (Bx * By ** 2) - 6 * abs(My) / (By * Bx ** 2)
    if qmin >= 0: return qmax, qmin, False
    ex, ey = abs(My) / N, abs(Mx) / N
    return N / (max(Bx - 2 * ex, 1e-3) * max(By - 2 * ey, 1e-3)), 0.0, True

def seccion_base(datos, p):
    """Rectángulos de la columna del primer piso en el punto p, centrados en el rectángulo que los envuelve
    (se supone la zapata centrada en la columna, como en los planos)."""
    NIV = [q for q, _ in datos["PISOS"]]
    sec = next(c[3] for c in datos["COLUMNAS"] if c[1] == p and c[2] == NIV[0])
    r = NL.rects_de(datos["SECCIONES"][sec])
    cx = (min(a[0] for a in r) + max(a[2] for a in r)) / 2; cy = (min(a[1] for a in r) + max(a[3] for a in r)) / 2
    return [(a[0] - cx, a[1] - cy, a[2] - cx, a[3] - cy) for a in r]

def verificar(datos, reac, dims=None):
    """Una fila por zapata con presiones, factores de seguridad y relaciones demanda/capacidad. dims = {punto: (Bx, By)} para probar ampliaciones."""
    from shapely.geometry import box
    from shapely.ops import unary_union
    s = datos["SUELO"]; nl = datos["NL"]; G = reac["grav"]; S = reac["sismo"]
    QADM, GS, GC, DF = s["QADM"], s["GAMMA_S"], s["GAMMA_C"], s["DF"]
    MU = math.tan(math.radians(s["FRICCION"])); KP = math.tan(math.radians(45 + s["FRICCION"] / 2)) ** 2
    FC = datos["FC"] * 10; FY = nl["FY"] * 10; RAIZ = math.sqrt(datos["FC"]) * 10
    filas = []
    for p in sorted(G["CM"], key=lambda q: (len(q), q)):
        z = datos["ZAPATAS"].get(p)
        if z is None: continue
        Bx, By = (dims or {}).get(p, (z["Bx"], z["By"])); A = Bx * By; H = z["H"]
        dbx, sx = entrada._malla(z["acero_x"]); dby, sy = entrada._malla(z["acero_y"])
        d = H - z["rec"] - max(NL.DB[dbx], NL.DB[dby])
        D = np.array(G["CM"][p]); L = sum(np.array(G[lc][p]) for lc in G if lc != "CM")
        Wz = (GC * H + GS * (DF - H)) * A
        def base(v): Fx, Fy, Fz, Mx, My = v; return Fz, abs(Mx) + abs(Fy) * H, abs(My) + abs(Fx) * H, abs(Fx), abs(Fy)
        Nd, Mxd, Myd, _, _ = base(D); Nl, Mxl, Myl, _, _ = base(L)
        r = dict(punto=p, Bx=Bx, By=By)
        r["q_serv"] = presion(Nd + Nl + Wz, Mxd + Mxl, Myd + Myl, Bx, By)[0]
        qs, est_s, eL, fs_d, fs_p = 0.0, "ok", 0.0, 1e9, 1e9; rank = {"ok": 0, "parcial": 1, "vuelco": 2}
        pasivo = lambda b: s["EMPUJE_PASIVO"] * 0.5 * GS * KP * (DF ** 2 - (DF - H) ** 2) * b
        for D_ in ("X", "Y"):
            Ne, Mxe, Mye, Fx, Fy = base(np.array(S[D_]["R"][p])); He = math.hypot(Fx, Fy)
            for sg in (1, -1):
                N = Nd + Nl + Wz + sg * 0.8 * Ne; Mx_, My_ = Mxd + Mxl + 0.8 * Mxe, Myd + Myl + 0.8 * Mye
                qmax, qmin, up = presion(N, Mx_, My_, Bx, By); es, rr = estado(N, Mx_, My_, Bx, By)
                if rank[es] > rank[est_s]: est_s = es
                eL = max(eL, rr)
                if es != "vuelco": qs = max(qs, qmax)
                if sg == -1 and He > 0:
                    fs_d = min(fs_d, MU * max(N, 0) / (0.8 * He))
                    Pp = math.hypot(pasivo(By) * Fx / He, pasivo(Bx) * Fy / He); fs_p = min(fs_p, (MU * max(N, 0) + Pp) / (0.8 * He))
        r.update(q_sis=qs, estado_sis=est_s, e_B=eL, FS_desl=fs_d if s["EMPUJE_PASIVO"] == 0 else fs_p)
        # resistencia (E.060): presiones netas últimas sin el peso propio de la zapata y del relleno
        combos = [(1.4, 1.7, 0.0)] + ([(1.25, 1.25, 1.0), (1.25, 1.25, -1.0), (0.9, 0.0, 1.0), (0.9, 0.0, -1.0)]
                                      if s["COMBOS_E060"] == "todas" else [])
        rects = seccion_base(datos, p); colp = unary_union([box(*rc) for rc in rects])
        crit = colp.buffer(d / 2, join_style=2).intersection(box(-Bx / 2, -By / 2, Bx / 2, By / 2)); b0 = crit.exterior.length; Ac = crit.area
        x0, y0, x1, y1 = colp.bounds; bc = max(x1 - x0, y1 - y0) / min(x1 - x0, y1 - y0)
        phiVc_p = 0.85 * min(0.53 * (1 + 2 / bc), 0.27 * (40 * d / b0 + 2), 1.06) * RAIZ * b0 * d
        peor = dict(punz=0.0, corte=0.0, flex=0.0); sis = 0.0
        for D_ in ("X", "Y"):
            Ne, Mxe, Mye, _, _ = base(np.array(S[D_]["R"][p]))
            for fd, fl, se in combos:
                N = fd * Nd + fl * Nl + se * Ne; Mx_ = fd * Mxd + fl * Mxl + abs(se) * Mxe; My_ = fd * Myd + fl * Myl + abs(se) * Mye
                if se != 0 and estado(N, Mx_, My_, Bx, By)[0] == "vuelco":
                    sis = float("nan"); continue             # la resultante sale de la base: no hay presión de diseño que verificar
                if N <= 0: continue
                qu = presion(N, Mx_, My_, Bx, By)[0]; dc = {}
                dc["punz"] = N * (1 - Ac / A) / phiVc_p; dc["corte"] = dc["flex"] = 0.0
                for (Bp, Bo, c0, c1, db, sep) in ((Bx, By, x0, x1, dbx, sx), (By, Bx, y0, y1, dby, sy)):
                    vol = max(Bp / 2 - c1, c0 + Bp / 2)
                    Vu = qu * Bo * max(vol - d, 0); phiVc = 0.85 * 0.53 * RAIZ * Bo * d
                    Mu = qu * Bo * vol ** 2 / 2; As = NL.AB[db] / sep * Bo; a_ = As * FY / (0.85 * FC * Bo)
                    dc["corte"] = max(dc["corte"], Vu / phiVc); dc["flex"] = max(dc["flex"], Mu / (0.9 * As * FY * (d - a_ / 2)))
                if se == 0:
                    for k in peor: peor[k] = max(peor[k], dc[k])
                elif not math.isnan(sis): sis = max(sis, *dc.values())
        r.update(DC_punz=peor["punz"], DC_corte=peor["corte"], DC_flex=peor["flex"], DC_sismo=sis if len(combos) > 1 else None, d=d)
        filas.append(r)
    return filas

def tabla(datos, filas):
    s = datos["SUELO"]; q1, q2 = s["QADM"], s["FACTOR_SISMO_QADM"] * s["QADM"]
    t = pd.DataFrame([{"Punto": r["punto"], "Bx (m)": r["Bx"], "By (m)": r["By"],
                       "q servicio (kg/cm²)": r["q_serv"] / 10, "q sismo (kg/cm²)": r["q_sis"] / 10 if r["estado_sis"] != "vuelco" else None,
                       "Resultante con sismo": {"ok": "en el núcleo", "parcial": "despegue parcial", "vuelco": "fuera de la base"}[r["estado_sis"]],
                       "FS deslizamiento": r["FS_desl"],
                       "D/C presión servicio": r["q_serv"] / q1,
                       "D/C presión sismo": (r["q_sis"] / q2) if r["estado_sis"] != "vuelco" else float("nan"),
                       "D/C volteo": 2 * r["e_B"], "D/C deslizamiento": s["FS_DESL"] / r["FS_desl"] if r["FS_desl"] > 0 else float("inf"),
                       "D/C punzonamiento": r["DC_punz"], "D/C cortante": r["DC_corte"], "D/C flexión": r["DC_flex"],
                       **({"D/C resistencia con sismo": r["DC_sismo"]} if r["DC_sismo"] is not None else {})} for r in filas]).set_index("Punto")
    dc = [c for c in t.columns if c.startswith("D/C")]
    t["Cumple"] = (t[dc].fillna(0).max(axis=1) <= 1.0) & (t["Resultante con sismo"] != "fuera de la base")
    return t

# ------------------------------------------------------------------ 3. cabeceo (ASCE 41-23, 8.4.2.3)
def _BL(z, d):
    return (z["By"], z["Bx"]) if d == "Y" else (z["Bx"], z["By"])     # (L en la dirección del momento, B perpendicular)

def cabeceo(datos, R, c, metodo="ASCE 41-23"):
    """Momento en la base de cada zapata en el punto de desempeño del pushover con resortes lineales, frente a Mc."""
    from . import desempeno as DS
    s = datos["SUELO"]; QC = s["FACTOR_QC"] * s["QADM"]; d = R["dir"]; out = {}
    for sis in ("DE", "ME"):
        e = DS.METODOS[metodo](R, c, c["SISMOS"][sis])
        if not e["ok"]: out[sis] = None; continue
        i = DS.paso_de(R, e["droof"]); filas = {}
        for k, p in enumerate(R["bases_pt"]):
            z = datos["ZAPATAS"].get(p)
            if z is None: continue
            L, B = _BL(z, d); Wz = (s["GAMMA_C"] * z["H"] + s["GAMMA_S"] * (s["DF"] - z["H"])) * z["Bx"] * z["By"]
            N = R["reac"][i][k][1] + Wz; M = abs(R["reac"][i][k][2]); q = N / (B * L)
            Mc = L * N / 2 * (1 - q / QC) if N > 0 else 0.0; ecc = M / N if N > 0 else float("inf")
            filas[p] = dict(N=N, M=M, Mc=Mc, M_Mc=M / Mc if Mc > 0 else float("inf"), e_L=ecc / L, despega=ecc > L / 6)
        out[sis] = dict(droof=e["droof"], zapatas=filas)
    return out

# ------------------------------------------------------------------ 4. giros (ASCE 41-23, Tabla 8-8)
BL_T = [0.3, 1.0, 3.0, 10.0]; AC_T = [0.02, 0.13, 0.5, 1.0]
TABLA_8_8 = {"IO": [[0.01, 0.007, 0.001, 0.0], [0.02, 0.007, 0.002, 0.0], [0.02, 0.011, 0.002, 0.0], [0.02, 0.015, 0.002, 0.0]],
             "LS": [[0.04, 0.024, 0.003, 0.0], [0.056, 0.04, 0.003, 0.0], [0.068, 0.06, 0.003, 0.0], [0.08, 0.08, 0.003, 0.0]],
             "CP": [[0.05, 0.03, 0.004, 0.0], [0.07, 0.05, 0.004, 0.0], [0.085, 0.075, 0.004, 0.0], [0.1, 0.1, 0.004, 0.0]]}

def limite_giro(nivel, b_Lc, Ac_Af):
    """Interpolación lineal en la Tabla 8-8 (zapata rectangular, A_missing = 0); fuera del rango se toman los extremos."""
    bl = min(max(b_Lc, BL_T[0]), BL_T[-1]); ac = min(max(Ac_Af, AC_T[0]), AC_T[-1])
    fila = [np.interp(ac, AC_T, TABLA_8_8[nivel][i]) for i in range(4)]
    return float(np.interp(bl, BL_T, fila))

def giros(datos, Rw, c, metodo="ASCE 41-23"):
    """Con el pushover sobre Winkler: giro máximo de cada zapata hasta el punto de desempeño, frente a IO, LS y CP."""
    from . import desempeno as DS
    s = datos["SUELO"]; QC = s["FACTOR_QC"] * s["QADM"]; d = Rw["dir"]; out = {}
    for sis in ("DE", "ME"):
        e = DS.METODOS[metodo](Rw, c, c["SISMOS"][sis])
        if not e["ok"]: out[sis] = None; continue
        i = DS.paso_de(Rw, e["droof"]); H = Rw["zap_hist"]; G0 = Rw["zap_grav"]; filas = {}
        for j, p in enumerate(Rw["bases_pt"]):
            z = datos["ZAPATAS"].get(p)
            if z is None: continue
            L, B = _BL(z, d); N = H[i][j][2]
            th = max(abs(H[q][j][0] - G0[j][0]) for q in range(i + 1))
            ac = N / (QC * B * L); bl = B / (N / (B * QC)) if N > 0 else 10.0
            lim = {k: limite_giro(k, bl, ac) for k in ("IO", "LS", "CP")}
            niv = "IO" if th <= lim["IO"] else "LS" if th <= lim["LS"] else "CP" if th <= lim["CP"] else ">CP"
            Mc = L * N / 2 * (1 - N / (QC * B * L)) if N > 0 else 0.0
            filas[p] = dict(B=B, L=L, N=N, M=abs(H[i][j][1]), Mc=Mc, contacto=H[i][j][3], Ac_Af=ac, b_Lc=bl, theta=th,
                            **{f"lim_{k}": v for k, v in lim.items()}, nivel=niv)
        out[sis] = dict(droof=e["droof"], zapatas=filas)
    return out
