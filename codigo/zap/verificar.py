# Verificación de las zapatas del Módulo 2A (2N y 3N): E.050, E.030, E.060 — unidades tf, m
import json, math, sys, numpy as np
from shapely.geometry import box
from shapely.ops import unary_union
sys.path.insert(0, "../ise"); import pushover2d as P2
R = json.load(open("../zap/reacciones.json"))
SEC = {"CT_S": [(-0.375, -0.25, 0.375, 0.05), (-0.15, 0.05, 0.15, 0.25)], "CT_I": [(-0.375, -0.05, 0.375, 0.25), (-0.15, -0.25, 0.15, -0.05)],
       "CL_ID": [(0.075, -0.375, 0.375, 0.375), (-0.375, -0.375, 0.075, -0.075)], "CL_SD": [(-0.375, -0.375, 0.375, -0.075), (-0.375, -0.075, -0.075, 0.375)],
       "CL_SI": [(-0.375, -0.375, -0.075, 0.375), (-0.075, 0.075, 0.375, 0.375)], "CL_II": [(-0.375, 0.075, 0.375, 0.375), (0.075, -0.375, 0.375, 0.075)],
       "CR": [(-0.15, -0.375, 0.15, 0.375)]}
COL = {"1": "CT_I", "2": "CT_I", "3": "CT_I", "4": "CT_I", "5": "CT_S", "6": "CT_S", "7": "CT_S", "8": "CT_S",   # alma de la T hacia el interior (E-01)
       "9": "CL_SI", "10": "CL_II", "11": "CL_SD", "12": "CL_ID",                                  "13": "CR", "14": "CR", "15": "CR", "16": "CR"}   # alas de la L sobre los bordes
H = 0.60; REC = 0.07; DB = 0.0159; d = H - REC - DB            # peralte efectivo medio = 0.514 m
FC = 2100.0; FY = 42000.0; RAIZ = math.sqrt(210) * 10            # √f'c en tf/m² (kg/cm² → ×10)
QADM = 29.8; GS = 1.65; GC = 2.4; DF = 2.30                      # qadm (tf/m²), γ suelo y concreto, desplante
AS_M = 2.0e-4 / 0.175                                            # Ø5/8" @ 17.5 cm = 11.43 cm²/m
MU = math.tan(math.radians(28)); FS_DESL = 1.25

def estado(N, Mx, My, Bx, By):
    """'ok' (sin levantamiento), 'parcial' (resultante fuera del núcleo central), 'vuelco' (resultante fuera de la zapata o tracción neta)."""
    if N <= 0: return "vuelco", float("inf")
    ex, ey = abs(My) / N, abs(Mx) / N; r = max(ex / Bx, ey / By)
    if ex / Bx + ey / By <= 1 / 6: return "ok", r
    if ex < Bx / 2 and ey < By / 2: return "parcial", r
    return "vuelco", r

def presion(N, Mx, My, Bx, By):
    """Mx: momento alrededor de X (varía con y); My: alrededor de Y (varía con x). Si hay levantamiento, área efectiva de Meyerhof."""
    A = Bx * By; qmax = N / A + 6 * abs(Mx) / (Bx * By ** 2) + 6 * abs(My) / (By * Bx ** 2)
    qmin = N / A - 6 * abs(Mx) / (Bx * By ** 2) - 6 * abs(My) / (By * Bx ** 2)
    if qmin >= 0: return qmax, qmin, False
    ex, ey = abs(My) / N, abs(Mx) / N
    Ae = max(Bx - 2 * ex, 1e-3) * max(By - 2 * ey, 1e-3)
    return N / Ae, 0.0, True

def evaluar(n):
    G = R[f"{n}N"]["grav"]; S = R[f"{n}N"]["sismo"]; filas = []
    for p in sorted(G["CM"], key=int):
        t = P2.ZAPATA_EN[p]; Bx, By = P2.zapata_de(p); A = Bx * By
        D = np.array(G["CM"][p]); L = np.array(G["CV"][p]) + np.array(G["CV AZOTEA"][p])
        Wz = (GC * H + GS * (DF - H)) * A                              # peso de la zapata y del relleno sobre ella
        # momentos en la base de la zapata: M + V·h  (Mx con Fy, My con Fx)
        def base(v): Fx, Fy, Fz, Mx, My = v; return Fz, abs(Mx) + abs(Fy) * H, abs(My) + abs(Fx) * H, math.hypot(Fx, Fy)
        Nd, Mxd, Myd, _ = base(D); Nl, Mxl, Myl, _ = base(L)
        r = dict(punto=p, zapata=t, Bx=Bx, By=By)
        # --- servicio
        q1, _, _ = presion(Nd + Nl + Wz, Mxd + Mxl, Myd + Myl, Bx, By); r["q_serv"] = q1
        # --- servicio con sismo (0.8 E, qadm × 1.3)
        qs, qmin_s, lev, fs_d = 0.0, 1e9, False, 1e9; est_s, eL = "ok", 0.0
        rank = {"ok": 0, "parcial": 1, "vuelco": 2}
        for D_ in ("X", "Y"):
            Ne, Mxe, Mye, He = base(np.array(S[D_]["R"][p]))
            for sg in (1, -1):
                N = Nd + Nl + Wz + sg * 0.8 * Ne
                qmax, qmin, up = presion(N, Mxd + Mxl + 0.8 * Mxe, Myd + Myl + 0.8 * Mye, Bx, By)
                es, rr = estado(N, Mxd + Mxl + 0.8 * Mxe, Myd + Myl + 0.8 * Mye, Bx, By)
                if rank[es] > rank[est_s]: est_s = es
                eL = max(eL, rr)
                if es != "vuelco": qs = max(qs, qmax)
                qmin_s = min(qmin_s, qmin if not up else 0.0); lev = lev or up
                if sg == -1: fs_d = min(fs_d, MU * N / (0.8 * He))
        r.update(q_sis=qs, levanta=lev, FS_desl=fs_d, estado_sis=est_s, eL_sis=eL, q_centrada=(Nd + Nl + Wz) / A)
        # --- resistencia (E.060): presiones netas últimas sin peso propio
        qu, Pu_max = 0.0, 0.0
        combos = [(1.4, 1.7, 0.0)]
        for D_ in ("X", "Y"):
            Ne, Mxe, Mye, _ = base(np.array(S[D_]["R"][p]))
            for fd, fl, se in combos:
                N = fd * Nd + fl * Nl + se * Ne
                if N <= 0: continue
                qmax, _, _ = presion(N, fd * Mxd + fl * Mxl + abs(se) * Mxe, fd * Myd + fl * Myl + abs(se) * Mye, Bx, By)
                if qmax > qu: qu, Pu_max = qmax, N
        r.update(qu=qu, Pu=Pu_max)
        # punzonamiento a d/2 de la columna (perímetro real de la sección T, L o rectangular)
        colp = unary_union([box(*rc) for rc in SEC[COL[p]]]); crit = colp.buffer(d / 2, join_style=2).intersection(box(-Bx / 2, -By / 2, Bx / 2, By / 2))
        b0 = crit.exterior.length; Ac = crit.area
        x0, y0, x1, y1 = colp.bounds; bc = max(x1 - x0, y1 - y0) / min(x1 - x0, y1 - y0)
        vc = min(0.53 * (1 + 2 / bc), 0.27 * (40 * d / b0 + 2), 1.06) * RAIZ
        Vu_p = Pu_max - qu * Ac * Pu_max / Pu_max if Pu_max else 0.0
        Vu_p = Pu_max * (1 - Ac / A)                                      # con presión media (Pu/A)
        r.update(Vu_p=Vu_p, phiVc_p=0.85 * vc * b0 * d)
        # cortante en una dirección y flexión, en cada dirección (presión máxima en todo el voladizo: conservador)
        res = []
        for (Bp, Bo, c0, c1) in ((Bx, By, x0, x1), (By, Bx, y0, y1)):
            vol = max(Bp / 2 - c1, c0 + Bp / 2)                            # voladizo mayor desde la cara de la columna
            Vu = qu * Bo * max(vol - d, 0); phiVc = 0.85 * 0.53 * RAIZ * Bo * d
            Mu = qu * Bo * vol ** 2 / 2
            a_ = lambda As: As * FY / (0.85 * FC * Bo)
            As_prov = AS_M * Bo; phiMn = 0.9 * As_prov * FY * (d - a_(As_prov) / 2)
            res.append(dict(vol=vol, Vu=Vu, phiVc=phiVc, Mu=Mu, phiMn=phiMn))
        r.update(dir=res)
        filas.append(r)
    return filas

out = {f"{n}N": evaluar(n) for n in (2, 3)}
json.dump(out, open("../zap/verificacion.json", "w"), indent=1, default=float)
for n, F in out.items():
    print(f"\n=== {n} ===  qadm = {QADM/10:.2f} kg/cm²; con sismo 1.3 qadm = {1.3*QADM/10:.2f}")
    print("pto zap   q_serv  q_sis  lev  FSdes  | punz Vu/φVc | corte X Vu/φVc | corte Y | flex X Mu/φMn | flex Y")
    for r in F:
        dx, dy = r["dir"]
        print(f"{r['punto']:>3} {r['zapata']:5s} {r['q_serv']/10:5.2f}  {r['q_sis']/10:5.2f}  {'sí' if r['levanta'] else 'no':3s} {r['FS_desl']:5.2f}  | "
              f"{r['Vu_p']:5.1f}/{r['phiVc_p']:5.1f} | {dx['Vu']:5.1f}/{dx['phiVc']:5.1f} | {dy['Vu']:5.1f}/{dy['phiVc']:5.1f} | {dx['Mu']:5.1f}/{dx['phiMn']:5.1f} | {dy['Mu']:5.1f}/{dy['phiMn']:5.1f}")
