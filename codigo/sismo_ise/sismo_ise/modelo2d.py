# -*- coding: utf-8 -*-
"""
modelo2d.py — Modelo BIDIMENSIONAL no lineal del edificio para el pushover (etapa 2).

En cada dirección, todos los pórticos resistentes se colocan en un mismo plano y se enlazan nivel por nivel con un
diafragma (equalDOF horizontal a un nudo maestro por nivel): un modelo 2D de pórticos en serie.
  · Pórticos: se reconocen solos a partir de las vigas rectas de la hoja Vigas. Una línea de vigas es pórtico si al menos
    una viga une dos columnas. Las columnas que no están en ningún pórtico de esa dirección trabajan como columnas aisladas.
  · No entran al modelo 2D: vigas curvas, vigas de las secciones de EXCLUIR_SECCIONES; los volados de sección variable
    entran como elementos elásticos.
  · Masa por nivel = la del modelo 3D de la etapa 1 (E.030). Gravedad = CM + CV_GRAV·CV; la carga axial de cada columna se
    iguala a la del modelo 3D con cargas nodales de corrección (el pórtico plano no recibe las cargas de las vigas transversales).
  · Elementos: dispBeamColumn de fibras (Mander + Steel02), NSUB subelementos con los extremos = rótula plástica (0.5 h).
    Modelo híbrido: columnas de fibras y vigas elásticas (0.3 EIg) con rótulas concentradas ASCE 41 en sus extremos.
  · Base: empotrada, resortes lineales (ASCE 41-23 Fig. 8-2 o los de la hoja Zapatas) o zapata sobre un lecho de Winkler
    sin tracción con techo qc (ASCE 41-23, cap. 8, método 2: cabeceo con despegue).
Unidades: tf, m, s.
"""
import math, copy
import numpy as np
import openseespy.opensees as ops
from . import nolineal as NL, entrada

g = 9.80665
TH1 = 5.0e-4         # giro "elástico" del resorte rígido-plástico de las rótulas concentradas (rad)
K_EFF = 0.30         # rigidez efectiva de vigas en el modelo híbrido (ASCE 41-17, Tabla 10-5; 41-23 Tabla 3.1.2.2.4: 0.2)

def silenciar(si=True):
    """Envía los avisos de convergencia de OpenSees a un archivo temporal (no se pierde nada del resultado)."""
    import tempfile, os
    try: ops.logFile(os.path.join(tempfile.gettempdir(), "sismo_ise_opensees.log"), "-noEcho") if si else None
    except Exception: pass

# ------------------------------------------------------------------ datos del modelo 3D (etapa 1)
def datos_3d(datos):
    """Propiedades de secciones, masa por nivel y carga axial de gravedad (CM + CV_GRAV·CV) de cada columna en el 3D."""
    from . import modelo3d
    fac = {"CM": 1.0, "CV": datos["NL"]["CV_GRAV"], "CV AZOTEA": datos["NL"]["CV_GRAV"]}
    N = {}; out = None
    for k, lc in enumerate(datos["FUENTE_MASA"], 1):
        mod = modelo3d.construir(datos)
        if out is None:
            _Ece = 15000 * math.sqrt(datos["FC"] * datos["NL"]["K_FC"]) * 10   # EcE con f'ce (ASCE 41-23)
            out = dict(PROP=mod["PROP"], Ec=_Ece, Gc=mod["Gc"] * _Ece / mod["Ec"], masa={p: mod["W_PISO"][p] / g for p in mod["NIV"][1:]},
                       W=sum(mod["W_PISO"].values()))
        for j in range(1, 50):
            if j == k: continue
            try: ops.remove("loadPattern", j)
            except Exception: pass
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
        ops.test("NormDispIncr", 1e-10, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0)
        ops.analysis("Static"); ops.analyze(1)
        pto = {(c[0], c[2]): c[1] for c in datos["COLUMNAS"]}
        for e, ni, nj, tp, nom, piso, sec, A in mod["ELEM"]:
            if tp != "COL": continue
            key = (pto[(nom, piso)], piso)
            N[key] = N.get(key, 0.0) + fac[lc] * ops.eleResponse(e, "globalForce")[2]
        ops.wipe()
    out["N"] = N
    return out

def prop_variable(D3, S, xi):
    a, b = D3["PROP"][S["inicio"]], D3["PROP"][S["fin"]]
    return {k: a[k] * (1 - xi) + b[k] * xi for k in ("A", "I22", "I33", "J", "h", "As2", "As3")}

# ------------------------------------------------------------------ reconocimiento de pórticos
def porticos(datos, dir_p):
    """Pórticos de la dirección dir_p ('X' o 'Y') y columnas aisladas.
    Devuelve (lista de dict(nombre, coord, vigas), lista de puntos de columnas aisladas)."""
    P = datos["PUNTOS"]; excl = set(datos["NL"]["EXCLUIR_SECCIONES"])
    otra = 1 if dir_p == "Y" else 0; k = 1 - otra
    pts_col = {c[1] for c in datos["COLUMNAS"]}
    lineas = {}
    for v in datos["VIGAS"]:
        nom, pi, pj, piso, sec, rz, pm = v
        if pm is not None or sec in excl: continue
        if abs(P[pi][k] - P[pj][k]) > 1e-6 or abs(P[pi][otra] - P[pj][otra]) < 1e-6: continue
        lineas.setdefault(round(P[pi][k], 6), []).append(v)
    marcos = []
    for c in sorted(lineas):
        vs = lineas[c]
        if not any(v[1] in pts_col and v[2] in pts_col and datos["SECCIONES"][v[4]]["tipo"] != "variable" for v in vs): continue
        eje = "x" if dir_p == "Y" else "y"
        marcos.append(dict(nombre=f"{eje}={c:g}", coord=c, vigas=vs))
    en_marco = {p for m in marcos for p in pts_col if abs(P[p][k] - m["coord"]) < 1e-6}
    aisladas = sorted(pts_col - en_marco, key=lambda p: (P[p][otra], P[p][k]))
    return marcos, aisladas

# ------------------------------------------------------------------ rótulas concentradas (modelo híbrido)
def params_columna(N, Ag, bw, rt, fce, fyte, VVo):
    """ASCE 41-17, Tabla 10-8 (columnas controladas por flexión)."""
    nu = N / (Ag * fce * 10)
    a = max(0.042 - 0.043 * nu + 0.63 * rt - 0.023 * VVo, 0.0)
    b = max(0.5 / (5 + nu / 0.8 / rt * fce / fyte) - 0.01, a)
    c = max(0.24 - 0.4 * nu, 0.0)
    return dict(a=a, b=b, c=c, IO=min(0.15 * a, 0.005), LS=0.5 * b, CP=0.7 * b, nu=nu, rt=rt)

def _material_rotula(ctx, My_p, My_m, prm):
    a, b, c = prm["a"], prm["b"], prm["c"]
    pos = [My_p, TH1, 1.1 * My_p, TH1 + a, max(c, 0.02) * My_p, TH1 + a + 0.002, max(c, 0.02) * My_p, TH1 + b, 0.01 * My_p, TH1 + b + 0.004]
    neg = [-My_m, -TH1, -1.1 * My_m, -TH1 - a, -max(c, 0.02) * My_m, -TH1 - a - 0.002, -max(c, 0.02) * My_m, -TH1 - b, -0.01 * My_m, -TH1 - b - 0.004]
    t = ctx["mats"].nuevo()
    e = [0.0] + pos[1::2]; f = [0.0] + pos[0::2]; en = neg[1::2][::-1]; fn = neg[0::2][::-1]
    ops.uniaxialMaterial("ElasticMultiLinear", t, "-strain", *(en + e), "-stress", *(fn + f))
    return t

def _barra_rotulas(ctx, ni, nj, tipo, dI, dJ, vertical, meta, transf, q):
    XZ = ctx["XZ"]; (xa, za), (xb, zb) = XZ[ni], XZ[nj]
    pa, pb = ((xa, za + dI), (xb, zb - dJ)) if vertical else ((xa + dI, za), (xb - dJ, zb))
    def nodo(p):
        ctx["int"] += 1; t = 500000 + ctx["int"]; ops.node(t, *p); XZ[t] = tuple(p); return t
    fa, ha, hb, fb = nodo(pa), nodo(pa), nodo(pb), nodo(pb)
    for n, f, d in ((ni, fa, dI), (nj, fb, dJ)):
        if d > 1e-9:
            tr = transf("Linear"); ctx["ele"] += 1
            ops.element("elasticBeamColumn", ctx["ele"], n, f, 10.0, ctx["Ec"], 10.0, tr)
        else:
            ctx["ele"] += 1; r_ = ctx["mats"].elastico(1.0e9)
            ops.element("zeroLength", ctx["ele"], n, f, "-mat", r_, r_, r_, "-dir", 1, 2, 3)
    rig = ctx["mats"].elastico(1.0e8)
    ctx["ele"] += 1; ei = ctx["ele"]
    ops.element("zeroLength", ei, fa, ha, "-mat", rig, rig, _material_rotula(ctx, q["Mp"], q["Mm"], q), "-dir", 1, 2, 3)
    t = transf(tipo); ctx["ele"] += 1; ee = ctx["ele"]
    ops.element("elasticBeamColumn", ee, ha, hb, q["Ag"], ctx["Ec"], K_EFF * q["Ig"], t)
    ctx["ele"] += 1; ej = ctx["ele"]
    ops.element("zeroLength", ej, hb, fb, "-mat", rig, rig, _material_rotula(ctx, q["Mp"], q["Mm"], q), "-dir", 1, 2, 3)
    for e, p, ext in ((ei, pa, "i"), (ej, pb, "j")):
        ctx["rotulas"].append(dict(meta, e=e, pos=p, extremo=ext, sec=None, lp=0.0,
                                   hinge={k: q[k] for k in ("Mp", "Mm", "a", "b", "c", "IO", "LS", "CP")}))
    ctx["dibujo"].append(dict(meta, a=pa, b=pb, ni=XZ[ni], nj=XZ[nj]))
    return [ee]

# ------------------------------------------------------------------ armado de cada elemento
def _barras_col(datos, sec, piso, rects, recub):
    ex = entrada.barras_columna(datos, sec, piso)
    a = entrada.armado_columna(datos, sec, piso)
    arm = dict(estribo=a["estribo"] if a else "3/8", s=a["s"] if a else 0.10, ramas=a["ramas"] if a else (2, 2))
    if ex: return [(x, y, A) for x, y, A, db in ex], arm
    bs = NL.barras_txt(a["barras"]); n = sum(k for k, d in bs); As = sum(k * NL.AB[d] for k, d in bs)
    dmax = max(NL.DB[d] for k, d in bs)
    pos = NL.perimetro_barras(rects, recub + NL.DB[arm["estribo"]] + dmax / 2, n)
    return [(p[0], p[1], As / n) for p in pos], arm

def _capas_viga(datos, nom, sec, piso, zona, h, recub):
    a = entrada.armado_viga(datos, nom, sec, piso)
    sup, inf = (a["sup_a"], a["inf_a"]) if zona == "apoyo" else (a["sup_c"], a["inf_c"])
    return NL.capas_viga(sup, inf, h, recub, NL.DB[a["estribo"]]), dict(estribo=a["estribo"], s=a["s"], ramas=(2, 2))

# ------------------------------------------------------------------ un pórtico (o columna aislada) dentro del modelo común
def _portico(datos, D3, ctx, dir_p, marco, x0, base, factor_k, aislada=None):
    PUNTOS, COLUMNAS, LOSAS, DIRL = datos["PUNTOS"], datos["COLUMNAS"], datos["LOSAS"], datos["DIRECCION_LOSA"]
    PROP, SECC = D3["PROP"], datos["SECCIONES"]; Ec, Gc, GAM = D3["Ec"], D3["Gc"], datos["GAMMA"]; nl = datos["NL"]
    otra = 1 if dir_p == "Y" else 0; k_coord = 1 - otra
    Z = ctx["Z"]; NIV = ctx["NIV"]; mats = ctx["mats"]; XZ = ctx["XZ"]
    if aislada: en_linea = lambda p: p == aislada; c0 = PUNTOS[aislada][k_coord]
    else: c0 = marco["coord"]; en_linea = lambda p: abs(PUNTOS[p][k_coord] - c0) < 1e-6
    nombre = aislada and f"columna {aislada}" or marco["nombre"]
    NUDO = {}
    def nudo(p, piso):
        k = (p, piso)
        if k not in NUDO:
            ctx["nodo"] += 1; t = ctx["nodo"]; u = PUNTOS[p][otra] + x0
            NUDO[k] = t; XZ[t] = (u, Z[piso]); ops.node(t, u, Z[piso])
        return NUDO[k]
    cols = [c for c in COLUMNAS if en_linea(c[1])]
    vigas = [] if aislada else marco["vigas"]
    def transf(tipo, dI=0.0, dJ=0.0, vertical=False):
        ctx["tt"] += 1
        if vertical: ops.geomTransf(tipo, ctx["tt"], "-jntOffset", 0.0, dI, 0.0, -dJ)
        else:        ops.geomTransf(tipo, ctx["tt"], "-jntOffset", dI, 0.0, -dJ, 0.0)
        return ctx["tt"]
    PER = {}
    def peralte(sec):
        if SECC[sec]["tipo"] == "variable": return max(PROP[SECC[sec]["inicio"]]["h"], PROP[SECC[sec]["fin"]]["h"])
        return SECC[sec]["h"]
    for nom, pi, pj, piso, sec, rz, pm in vigas:
        for p in (pi, pj): PER[(p, piso)] = max(PER.get((p, piso), 0.0), peralte(sec))
    def semiancho(p, piso, signo):
        secs = [c[3] for c in cols if c[1] == p and (c[2] == piso or NIV[NIV.index(c[2]) - 1] == piso)]
        if not secs: return 0.0
        return max(max(signo * v[otra] for v in PROP[s]["vert"]) for s in secs)
    def nueva_sec(): ctx["sec"] += 1; return 1000 + ctx["sec"]
    def barra(ni, nj, tipo, dI, dJ, vertical, sec_ext, sec_int, lp, meta):
        if ctx["modelo"] == "hibrido" and meta["tipo"] == "VIGA":
            return _barra_rotulas(ctx, ni, nj, tipo, dI, dJ, vertical, meta, transf, ctx["TAB"]["viga"][f"{meta['nombre']}|{meta['piso']}"])
        (xa, za), (xb, zb) = XZ[ni], XZ[nj]; NSUB = int(nl["NSUB"])
        pa, pb = ((xa, za + dI), (xb, zb - dJ)) if vertical else ((xa + dI, za), (xb - dJ, zb))
        Lb = math.hypot(pb[0] - pa[0], pb[1] - pa[1]); lp = min(lp, 0.25 * Lb)
        cortes = [0.0, lp / Lb] + [lp / Lb + (1 - 2 * lp / Lb) * k / (NSUB - 2) for k in range(1, NSUB - 2)] + [1 - lp / Lb, 1.0]
        nodos = [ni]
        for k in range(1, NSUB):
            ctx["int"] += 1; t_ = 500000 + ctx["int"]
            x = pa[0] + (pb[0] - pa[0]) * cortes[k]; z = pa[1] + (pb[1] - pa[1]) * cortes[k]
            ops.node(t_, x, z); XZ[t_] = (x, z); nodos.append(t_)
        nodos.append(nj); tags = []
        for k in range(NSUB):
            t = transf(tipo, dI if k == 0 else 0.0, dJ if k == NSUB - 1 else 0.0, vertical)
            ctx["ele"] += 1; e = ctx["ele"]; sec = sec_ext if k in (0, NSUB - 1) else sec_int
            ops.beamIntegration("Legendre", e, sec, 3)
            ops.element("dispBeamColumn", e, nodos[k], nodos[k + 1], t, e)
            if k in (0, NSUB - 1):
                ctx["rotulas"].append(dict(meta, e=e, ip=1 if k == 0 else 3, sec=sec, pos=pa if k == 0 else pb, lp=lp,
                                           extremo="i" if k == 0 else "j"))
            tags.append(e)
        ctx["dibujo"].append(dict(meta, a=pa, b=pb, ni=XZ[ni], nj=XZ[nj]))
        return tags
    rc, rv = nl["RECUB_COL"], nl["RECUB_VIGA"]
    # --- columnas
    for nom, p, piso, sec, rz in cols:
        abajo = NIV[NIV.index(piso) - 1]; ni, nj = nudo(p, abajo), nudo(p, piso)
        S = SECC[sec]; Pp = PROP[sec]; rects = NL.rects_de(S)
        barras, arm = _barras_col(datos, sec, piso, rects, rc)
        sf = nueva_sec(); NL.seccion_columna(mats, sf, rects, otra, barras, arm, rc)
        sa = nueva_sec(); NL.agregar_cortante(mats, sf, sa, Gc * (Pp["As3"] if dir_p == "Y" else Pp["As2"]))
        h = NL.MON[sf]["h"]
        meta = dict(tipo="COL", nombre=nom, punto=p, piso=piso, portico=nombre, x0=x0, N=0.0, sec=sec, rects=rects, eje=otra,
                    A=Pp["A"], dir=dir_p)
        tags = barra(ni, nj, "PDelta", 0.0, (0.0 if aislada else rz * PER.get((p, piso), 0.0)), True, sa, sa, 0.5 * h, meta)
        ctx["colnudos"][(p, piso, x0)] = (ni, nj, tags)
        W = GAM * Pp["A"] * (Z[piso] - Z[abajo]); ctx["Wn"][ni] = ctx["Wn"].get(ni, 0) + W / 2; ctx["Wn"][nj] = ctx["Wn"].get(nj, 0) + W / 2
    # --- vigas
    fcv = nl["CV_GRAV"]
    for nom, pi, pj, piso, sec, rz, pm in vigas:
        ua, ub = PUNTOS[pi][otra], PUNTOS[pj][otra]
        if ua > ub: pi, pj, ua, ub = pj, pi, ub, ua
        L = ub - ua; ni, nj = nudo(pi, piso), nudo(pj, piso)
        fa = semiancho(pi, piso, +1); fb = semiancho(pj, piso, -1)
        variable = SECC[sec]["tipo"] == "variable"
        Pm = prop_variable(D3, SECC[sec], 0.5) if variable else PROP[sec]; A = Pm["A"]
        if variable:      # volados: elásticos
            t = transf("Linear", rz * fa, rz * fb); ctx["ele"] += 1; e = ctx["ele"]; tags = [e]
            ops.element("elasticBeamColumn", e, ni, nj, A, Ec, Pm["I33"], t)
            ctx["dibujo"].append(dict(tipo="VOLADO", nombre=nom, piso=piso, portico=nombre, x0=x0, a=XZ[ni], b=XZ[nj], ni=XZ[ni], nj=XZ[nj]))
        else:
            b = SECC[sec]["b"]; h = SECC[sec]["h"]
            c1, a1 = _capas_viga(datos, nom, sec, piso, "apoyo", h, rv); c2, a2 = _capas_viga(datos, nom, sec, piso, "centro", h, rv)
            s1 = nueva_sec(); NL.seccion_viga(mats, s1, b, h, c1, rv, a1)
            s1a = nueva_sec(); NL.agregar_cortante(mats, s1, s1a, Gc * 5 / 6 * b * h)
            s2 = nueva_sec(); NL.seccion_viga(mats, s2, b, h, c2, rv, a2)
            s2a = nueva_sec(); NL.agregar_cortante(mats, s2, s2a, Gc * 5 / 6 * b * h)
            meta = dict(tipo="VIGA", nombre=nom, piso=piso, portico=nombre, x0=x0, sec=sec, b=b, h=h, A=b * h)
            tags = barra(ni, nj, "Linear", rz * fa, rz * fb, False, s1a, s2a, 0.5 * h, meta)
        Lc = max(L - fa - fb, 0.0); qg = GAM * A * Lc / L
        for nomL, contorno, cargas in LOSAS:
            if piso not in cargas: continue
            dl = DIRL.get(nomL, "2D"); perp = "X" if dir_p == "Y" else "Y"
            if dl not in (perp, "2D"): continue
            xs = [PUNTOS[p][k_coord] for p in contorno]; us = [PUNTOS[p][otra] for p in contorno]
            lo, hi = min(xs), max(xs)
            if not (abs(lo - c0) < 1e-6 or abs(hi - c0) < 1e-6): continue
            ov = max(0.0, min(ub, max(us)) - max(ua, min(us)))
            if ov <= 0: continue
            c = cargas[piso]; f2 = 0.5 if dl == "2D" else 1.0      # losa en dos direcciones: mitad a cada dirección
            qg += f2 * (c.get("CM", 0) + fcv * c.get("CV", 0) + fcv * c.get("CV AZOTEA", 0)) * (hi - lo) / 2 * ov / L
        ctx["qlin"].append((tags, qg))
    # --- apoyos
    for c in cols:
        if c[2] != NIV[1]: continue
        p = c[1]; n = nudo(p, "Base")
        z = datos["ZAPATAS"].get(p)
        if base == "rigida" or z is None:
            ops.fix(n, 1, 1, 1); ctx["bases"].append((n, n)); ctx["bases_pt"].append(p); continue
        Bx, By = z["Bx"], z["By"]
        k = NL.resortes_zapata(Bx, By, dir_p, datos["SUELO"])
        for kk in ("kh", "kr"):
            if f"{kk}_{dir_p}" in z["k"]: k[kk] = z["k"][f"{kk}_{dir_p}"]
        if "kv" in z["k"]: k["kv"] = z["k"]["kv"]
        nr = n; ng = 900000 + n; ops.node(ng, *XZ[nr]); ops.fix(ng, 1, 1, 1)
        if ctx["winkler"]:
            su = datos["SUELO"]; L = By if dir_p == "Y" else Bx; B = Bx if dir_p == "Y" else By; ns_ = 12
            dx = L / ns_; xs = np.array([-L / 2 + dx * (i + 0.5) for i in range(ns_)])
            fin = np.abs(xs) > L / 2 - L / 6                       # zonas extremas de longitud L/6 (ASCE 41-23, Fig. 8-3)
            A_ = np.array([[fin.sum(), (~fin).sum()], [(xs[fin] ** 2).sum(), (xs[~fin] ** 2).sum()]])
            ke, km = np.linalg.solve(A_, [factor_k * k["kv"], factor_k * k["kr"]]); ke, km = max(ke, 1e-3), max(km, 1e-3)
            mh = mats.elastico(factor_k * k["kh"]); ops.element("zeroLength", ng, ng, nr, "-mat", mh, "-dir", 1)
            ctx["wlist"][p] = []; ctx["wz"][nr] = (su["GAMMA_C"] * z["H"] + su["GAMMA_S"] * (su["DF"] - z["H"])) * Bx * By
            qc = su["FACTOR_QC"] * su["QADM"]
            for i, x in enumerate(xs):
                ki = ke if fin[i] else km; cap = qc * B * dx
                a = 800000 + 20 * n + i; gq = 820000 + 20 * n + i; el = 840000 + 20 * n + i; mt = 860000 + 20 * n + i
                ops.node(a, XZ[nr][0] + x, XZ[nr][1]); ops.node(gq, XZ[nr][0] + x, XZ[nr][1]); ops.fix(gq, 1, 1, 1)
                ops.rigidLink("beam", nr, a)
                ops.uniaxialMaterial("ElasticPP", mt, ki, 1e-9, -cap / ki)      # sin tracción; fluye en compresión con qc
                ops.element("zeroLength", el, gq, a, "-mat", mt, "-dir", 2)
                ctx["wlist"][p].append((el, float(x)))
            ctx["resortes"][p] = dict(k, Bx=Bx, By=By, ke=ke, km=km)
        else:
            mh, mv, mr = (mats.elastico(factor_k * k[x]) for x in ("kh", "kv", "kr"))
            ops.element("zeroLength", ng, ng, nr, "-mat", mh, mv, mr, "-dir", 1, 2, 3)
            ctx["resortes"][p] = dict(k, Bx=Bx, By=By)
        ctx["bases"].append((nr, ng)); ctx["bases_pt"].append(p)
    for piso in NIV[1:]:
        cand = [NUDO[(c[1], piso)] for c in cols if (c[1], piso) in NUDO]
        if cand: ctx["enlace"].setdefault(piso, []).append(min(cand, key=lambda t: XZ[t][0]))
    return NUDO

# ------------------------------------------------------------------ tabla de rótulas del modelo híbrido
def tabla_rotulas(datos, D3, dir_p):
    """My+ y My− de cada viga (con su armado del apoyo) y parámetros ASCE 41. Se calcula antes de armar el modelo."""
    nl = datos["NL"]; T = {"viga": {}}
    fc = datos["FC"]; marcos, _ = porticos(datos, dir_p); cache = {}
    for m in marcos:
        for nom, pi, pj, piso, sec, rz, pm in m["vigas"]:
            if datos["SECCIONES"][sec]["tipo"] == "variable": continue
            b, h = datos["SECCIONES"][sec]["b"], datos["SECCIONES"][sec]["h"]
            capas, arm = _capas_viga(datos, nom, sec, piso, "apoyo", h, nl["RECUB_VIGA"])
            key = (b, h, tuple(capas), arm["s"], arm["estribo"])
            if key not in cache:
                cons = lambda mt: NL.seccion_viga(mt, 11, b, h, capas, nl["RECUB_VIGA"], arm)
                Mp, Mm = NL.momento_nominal(cons, 0.0, D3["Ec"], fc, nl)
                cache[key] = dict(Mp=Mp, Mm=Mm, Ig=b * h ** 3 / 12, Ag=b * h,
                                  **{k: nl[f"VIGA_{k}"] for k in ("a", "b", "c", "IO", "LS", "CP")})
            T["viga"][f"{nom}|{piso}"] = cache[key]
    return T

# ------------------------------------------------------------------ modelo completo de una dirección
def construir(datos, D3, dir_p="Y", base="rigida", factor_k=1.0, _corr=None, winkler=False, TAB=None):
    nl = datos["NL"]; modelo = nl["MODELO"]
    Z = {"Base": 0.0}; z = 0.0
    for nom, h in datos["PISOS"]: z += h; Z[nom] = z
    NIV = ["Base"] + [p for p, _ in datos["PISOS"]]
    ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3); NL.MON.clear()
    ctx = dict(Z=Z, NIV=NIV, mats=NL.Materiales(D3["Ec"], datos["FC"], nl), XZ={}, nodo=0, int=0, ele=0, tt=10, sec=0, rotulas=[],
               dibujo=[], colnudos={}, Wn={}, qlin=[], bases=[], bases_pt=[], resortes={}, enlace={}, modelo=modelo,
               winkler=winkler, wlist={}, wz={}, Ec=D3["Ec"], TAB=TAB)
    marcos, aisladas = porticos(datos, dir_p)
    x0 = 0.0; lista = []
    for m in marcos:
        _portico(datos, D3, ctx, dir_p, m, x0, base, factor_k); lista.append((m["nombre"], x0)); x0 += nl["SEPARACION"]
    for p in aisladas:
        _portico(datos, D3, ctx, dir_p, None, x0, base, factor_k, aislada=p); lista.append((f"columna {p}", x0)); x0 += 10.0
    MAE = {}
    for i, piso in enumerate(NIV[1:]):
        t = 990001 + i; ops.node(t, -10.0, Z[piso]); ops.fix(t, 0, 1, 1); MAE[piso] = t
        ops.mass(t, D3["masa"][piso], 0.0, 0.0)
        for n in ctx["enlace"][piso]: ops.equalDOF(t, n, 1)
    info = dict(ctx); info.update(dir=dir_p, base=base, factor_k=factor_k, MAE=MAE, H=Z[NIV[-1]], marcos=lista, n=len(NIV) - 1,
                                  W=D3["W"], masa=D3["masa"], N3=D3["N"], corr=_corr or {}, nombre=datos.get("NOMBRE", ""))
    for r in info["rotulas"]:
        if r["tipo"] == "COL": r["N"] = D3["N"].get((r["punto"], r["piso"]), 0.0)
    return info

def _cargas_gravedad(info):
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    for tags, q in info["qlin"]: ops.eleLoad("-ele", *tags, "-type", "-beamUniform", -q)
    for n, W in info["Wn"].items(): ops.load(n, 0.0, -W, 0.0)
    for n, P in info["corr"].items(): ops.load(n, 0.0, -P, 0.0)
    for n, W in info["wz"].items(): ops.load(n, 0.0, -W, 0.0)          # peso de zapata y relleno (solo con Winkler)

def _analisis_gravedad(n=10):
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-8, 50); ops.algorithm("Newton"); ops.integrator("LoadControl", 1 / n)
    ops.analysis("Static"); ok = ops.analyze(n); ops.loadConst("-time", 0.0); ops.wipeAnalysis(); return ok == 0

def _axiales(info):
    return {k: ops.eleResponse(tags[0], "localForce")[0] for k, (ni, nj, tags) in info["colnudos"].items()}

def modelo(datos, dir_p="Y", base="rigida", factor_k=1.0, D3=None, winkler=False, iter_axial=6):
    """Construye el modelo, iguala las cargas axiales de columnas a las del 3D y deja aplicada la gravedad."""
    D3 = D3 or datos_3d(datos)
    silenciar()
    TAB = tabla_rotulas(datos, D3, dir_p) if datos["NL"]["MODELO"] == "hibrido" else None
    corr = {}
    for it in range(iter_axial):
        info = construir(datos, D3, dir_p, base, factor_k, _corr=corr, winkler=winkler, TAB=TAB)
        _cargas_gravedad(info); _analisis_gravedad(); N2 = _axiales(info)
        NIV = info["NIV"]; nuevo = dict(corr)
        for (p, piso, x0), (ni, nj, tags) in info["colnudos"].items():
            if (p, piso) not in info["N3"]: continue
            dN = info["N3"][(p, piso)] - N2[(p, piso, x0)]
            i = NIV.index(piso); arriba = NIV[i + 1] if i + 1 < len(NIV) else None
            dN_arr = info["N3"][(p, arriba)] - N2[(p, arriba, x0)] if arriba and (p, arriba, x0) in info["colnudos"] else 0.0
            nuevo[nj] = nuevo.get(nj, 0.0) + dN - dN_arr
        corr = nuevo
    info = construir(datos, D3, dir_p, base, factor_k, _corr=corr, winkler=winkler, TAB=TAB)
    _cargas_gravedad(info); ok = _analisis_gravedad(); N2b = _axiales(info)
    info["err_axial"] = max(abs(N2b[k] - info["N3"][(k[0], k[1])]) / max(abs(info["N3"][(k[0], k[1])]), 1.0)
                            for k in N2b if (k[0], k[1]) in info["N3"])
    info["grav_ok"] = ok; info["MON"] = dict(NL.MON)
    if winkler: info["zap_grav"] = estado_zapatas(info)
    return info

# ------------------------------------------------------------------ modal con condensación a los nudos maestros
def modal(info):
    maes = [info["MAE"][p] for p in info["NIV"][1:]]
    ops.wipeAnalysis(); ops.constraints("Transformation"); ops.numberer("Plain"); ops.system("FullGeneral")
    ops.test("NormDispIncr", 1e-8, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 0.0); ops.analysis("Static")
    ops.analyze(1)
    n = ops.systemSize(); K = np.array(ops.printA("-ret")).reshape(n, n)
    md = np.array([ops.nodeDOFs(m)[0] for m in maes]); mv = np.array([ops.nodeMass(m, 1) for m in maes])
    ops.wipeAnalysis()
    s_ = np.setdiff1d(np.arange(n), md)
    Kc = K[np.ix_(md, md)] - K[np.ix_(md, s_)] @ np.linalg.solve(K[np.ix_(s_, s_)], K[np.ix_(s_, md)])
    Kc = 0.5 * (Kc + Kc.T); Mi = np.diag(1 / np.sqrt(mv))
    lam, V = np.linalg.eigh(Mi @ Kc @ Mi); V = Mi @ V
    T = 2 * math.pi / np.sqrt(lam); phi = V[:, 0] / V[-1, 0]
    PF = (mv * phi).sum() / (mv * phi ** 2).sum(); alfa = (mv * phi).sum() ** 2 / (mv.sum() * (mv * phi ** 2).sum())
    info.update(T=T.tolist(), phi=phi.tolist(), PF=PF, alfa=alfa, m=mv.tolist())
    return T

# ------------------------------------------------------------------ estado de rótulas y zapatas durante el pushover
def _estado_rotulas(info):
    """Por rótula: (acero máx., concreto/εcu, giro del tramo de rótula, curvatura o momento, deformación axial)."""
    out = np.zeros((len(info["rotulas"]), 5))
    for i, r in enumerate(info["rotulas"]):
        if "hinge" in r:
            out[i] = (0.0, 0.0, ops.eleResponse(r["e"], "deformation")[2], ops.eleResponse(r["e"], "force")[2], 0.0); continue
        m = info["MON"][r["sec"]] if "MON" in info else NL.MON[r["sec"]]; fis = []
        for ip in (1, 2, 3): fis.append(ops.eleResponse(r["e"], "section", ip, "deformation")[1])
        df = ops.eleResponse(r["e"], "section", r["ip"], "deformation"); e0, k = df[0], df[1]
        es = max(e0 - y * k for y in m["yb"]); ec = max(-(e0 - y * k) / m["ecu"] for y in m["yc"])
        th = float(np.dot(np.array([5, 8, 5]) / 18.0, fis)) * r["lp"]
        out[i] = (es, ec, th, fis[r["ip"] - 1], e0)
    return out

def estado_zapatas(info):
    """Con Winkler: por zapata (giro, momento, carga axial, fracción en contacto, asentamiento)."""
    out = []
    for p, (nr, ng) in zip(info["bases_pt"], info["bases"]):
        if p not in info["wlist"]: out.append((0, 0, 0, 1, 0)); continue
        F = [(ops.eleResponse(el, "basicForce")[0], x) for el, x in info["wlist"][p]]
        N = -sum(f for f, x in F); M = -sum(f * x for f, x in F); nc = sum(1 for f, x in F if f < -1e-6)
        out.append((ops.nodeDisp(nr, 3), M, N, nc / len(F), ops.nodeDisp(nr, 2)))
    return out

def _hinge_tp(r, th, M):
    h = r["hinge"]
    return max(abs(th) - TH1, 0.0) if abs(M) >= 0.999 * (h["Mp"] if th > 0 else h["Mm"]) or abs(th) > 2 * TH1 else 0.0

def _ultimo(info, st, es_lim=0.05):
    for k, r in enumerate(info["rotulas"]):
        if "hinge" in r:
            if _hinge_tp(r, st[k, 2], st[k, 3]) >= r["hinge"]["a"]: return "rótula de viga en C (θp = a)"
        else:
            if st[k, 0] >= es_lim: return "acero ε = 0.05"
            if st[k, 1] >= 1.0: return "núcleo confinado εcu"
    return None

# ------------------------------------------------------------------ pushover
def pushover(info, patron=None, deriva_techo=None, du=None, parar=True, registrar=False):
    NIV = info["NIV"]; maes = [info["MAE"][p] for p in NIV[1:]]; m = np.array(info["m"]); phi = np.array(info["phi"])
    f = m * (phi if patron == "modal" else 1.0); f = f / f.sum()
    ops.timeSeries("Linear", 2); ops.pattern("Plain", 2, 2)
    for t, fi in zip(maes, f): ops.load(t, fi, 0.0, 0.0)
    c = maes[-1]; dmax = deriva_techo * info["H"]
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    TOL = 1e-6
    ops.test("NormDispIncr", TOL, 60); ops.algorithm("Newton"); ops.integrator("DisplacementControl", c, 1, du); ops.analysis("Static")
    curva = [(0.0, 0.0)]; pisos = [[0.0] * len(maes)]; rot = [np.zeros((len(info["rotulas"]), 5))]; base_u = [0.0]
    b0 = [nr for nr, gn in info["bases"]]; base_u0 = [0.0]; base_w0 = [[0.0] * len(b0)]
    zap = [estado_zapatas(info)] if info["winkler"] else None
    ops.reactions(); reac = [[list(ops.nodeReaction(gn)) for n, gn in info["bases"]]]
    tags = sorted(info["XZ"]) if registrar else []
    U = [[ops.nodeDisp(t)[:3] for t in tags]] if registrar else None
    u_ult = None
    while ops.nodeDisp(c, 1) < dmax:
        ok = ops.analyze(1)
        if ok != 0:
            for fac in (5, 20, 100):
                for alg, arg in (("ModifiedNewton", ["-initial"]), ("NewtonLineSearch", ["-type", "Bisection"]), ("KrylovNewton", []), ("BFGS", [])):
                    ops.algorithm(alg, *arg); ops.test("NormDispIncr", 1e-5 if fac < 100 else 1e-4, 300)
                    ops.integrator("DisplacementControl", c, 1, du / fac); ok = 0
                    for _ in range(fac):
                        ok = ops.analyze(1)
                        if ok != 0: break
                    if ok == 0: break
                if ok == 0: break
            ops.algorithm("Newton"); ops.test("NormDispIncr", TOL, 60); ops.integrator("DisplacementControl", c, 1, du)
        if ok != 0: break
        ops.reactions()
        V = -sum(ops.nodeReaction(gn, 1) for n, gn in info["bases"]); reac.append([list(ops.nodeReaction(gn)) for n, gn in info["bases"]])
        u = ops.nodeDisp(c, 1); curva.append((u, V))
        pisos.append([ops.nodeDisp(t, 1) for t in maes])
        base_u.append(float(np.mean([ops.nodeDisp(n, 1) for n, gn in info["bases"]])))
        base_u0.append(float(np.mean([ops.nodeDisp(n, 1) for n in b0])) if b0 else 0.0)
        base_w0.append([ops.nodeDisp(n, 2) for n in b0])
        st = _estado_rotulas(info); rot.append(st)
        if registrar: U.append([ops.nodeDisp(t)[:3] for t in tags])
        if zap is not None: zap.append(estado_zapatas(info))
        if u_ult is None and _ultimo(info, st): u_ult = u
        if parar and u_ult is not None and u >= 1.25 * u_ult: break
        if len(curva) > 20 and V < 0.6 * max(v for _, v in curva): break
    info["curva"] = np.array(curva); info["pisos"] = np.array(pisos); info["rot"] = np.array(rot); info["base_u"] = np.array(base_u)
    info["base_u0"] = np.array(base_u0); info["base_w0"] = np.array(base_w0); info["base_y0"] = np.array([info["XZ"][n][0] for n in b0])
    if zap is not None: info["zap_hist"] = zap
    if registrar:
        info["U"] = np.array(U); info["U_tags"] = tags
        info["conect"] = [tuple(ops.eleNodes(e)) for e in ops.getEleTags() if len(ops.eleNodes(e)) == 2
                          and all(t in info["XZ"] for t in ops.eleNodes(e))]
        info["base_nodos"] = [n for n, gn in info["bases"]]
    info["reac"] = np.array(reac)          # reacciones (Fx, Fz, M) de cada apoyo en cada paso (paso 0 = solo gravedad)
    return info["curva"]

def estado_ultimo(info, es_lim=0.05, caida=0.80):
    """Estado último: lo primero entre acero ε = 0.05, núcleo confinado εcu, rótula de viga en C (híbrido) y caída al 80 % de Vmax."""
    V = info["curva"][:, 1]; imax = int(np.argmax(V)); R = info["rot"]
    for i in range(1, len(V)):
        c = _ultimo(info, R[i], es_lim)
        if c: return i, c
        if i > imax and V[i] < caida * V[imax]: return i, "caída al 80 % de Vmax"
    return len(V) - 1, "fin del análisis"

def bilineal(curva, iu=None):
    """Bilineal de la ASCE 41-23 (7.4.3.2.4): rama inicial secante al 60 % de Vy y áreas iguales hasta el estado último."""
    d, V = curva[:, 0], curva[:, 1]
    iu = len(V) - 1 if iu is None else iu
    imax = int(np.argmax(V[:iu + 1])); Vmax = V[imax]; du = d[iu]
    area = np.trapezoid(V[:iu + 1], d[:iu + 1]); Vy = Vmax
    for _ in range(200):
        V06 = 0.6 * Vy; d06 = np.interp(V06, V[:imax + 1], d[:imax + 1])
        Ke = V06 / d06; dy = Vy / Ke; Vu = V[iu]
        A_bil = 0.5 * Vy * dy + 0.5 * (Vy + Vu) * (du - dy)
        Vy_new = Vy * area / A_bil if A_bil > 0 else Vy
        if abs(Vy_new - Vy) < 1e-6 * Vy: break
        Vy = 0.5 * Vy + 0.5 * Vy_new
    return dict(Ke=Ke, Vy=Vy, dy=Vy / Ke, Vmax=Vmax, d_Vmax=d[imax], du=du, mu=du / (Vy / Ke))

# ------------------------------------------------------------------ un caso completo
def caso(datos, dir_p, base, D3=None, factor_k=1.0, winkler=False, verbose=True, registrar=False):
    """Modelo + gravedad + modal + pushover + estado último + bilineal. Devuelve un diccionario R (sin objetos de OpenSees)."""
    nl = datos["NL"]
    I = modelo(datos, dir_p, base, factor_k, D3=D3, winkler=winkler); modal(I)
    pushover(I, nl["PATRON"], nl["DERIVA_MAX"], nl["DU"], registrar=registrar)
    iu, causa = estado_ultimo(I); bl = bilineal(I["curva"], iu=iu); bl["causa"] = causa
    claves = ("dir", "base", "factor_k", "Z", "NIV", "H", "W", "masa", "n", "T", "phi", "PF", "alfa", "m", "curva", "pisos", "rot",
              "base_u", "base_u0", "base_w0", "base_y0", "rotulas", "dibujo", "marcos", "resortes", "err_axial", "MON", "bases_pt",
              "zap_hist", "zap_grav", "winkler", "modelo", "nombre", "reac", "U", "U_tags", "conect", "base_nodos", "XZ")
    R = {k: copy.deepcopy(I[k]) for k in claves if k in I}
    R["mat"] = dict(ey=nl["FY"] * nl["K_FY"] / 2.0394e6, fce=datos["FC"] * nl["K_FC"], fyte=nl["FYH"] * nl["K_FY"], VVo=nl["VVO"])
    R.update(iu=iu, bil=bl, tag=f"{datos.get('NOMBRE', '')}_{base}_{dir_p}" + ("_winkler" if winkler else ""))
    if verbose:
        print(f"  {R['tag']}: T1 = {R['T'][0]:.3f} s · Ke = {bl['Ke']:.0f} tf/m · Vy = {bl['Vy']:.1f} tf · Vmax = {bl['Vmax']:.1f} tf · "
              f"du = {100 * bl['du']:.1f} cm · μ = {bl['mu']:.2f} ({causa}) · error axial {100 * R['err_axial']:.2f} %", flush=True)
    return R
