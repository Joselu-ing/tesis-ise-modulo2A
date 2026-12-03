# -*- coding: utf-8 -*-
"""
Pushover "como en ETABS" en OpenSees: modelo de plasticidad concentrada con rótulas automáticas de la ASCE 41.

Equivalencias con ETABS:
  Define > Material Properties          -> concreto f'ce = 1.5 f'c y acero fye = 1.25 fy (resistencias esperadas)
  Section Designer (armado del plano)   -> sección de fibras con las barras del expediente (solo para calcular My)
  Property modifiers                    -> rigidez efectiva ASCE 41 Tabla 10-5: 0.3 EcIg en vigas y columnas
  Hinge properties (Auto, ASCE 41)      -> resorte rotacional en cada extremo, en la cara del nudo:
                                           M3 en vigas (Tabla 10-7) y M3 con la carga axial de gravedad en columnas (Tabla 10-8)
  Load case PUSH-GRAV (nonlinear)       -> CM + 0.25 CV, 10 pasos
  Load case PUSH-X/Y (from PUSH-GRAV)   -> patrón del modo 1, control de desplazamiento del techo
  Pushover curve / Hinge states table   -> tabla por paso con A-B, B-IO, IO-LS, LS-CP, >CP y B-C, C-D, D-E, >E
Curva de la rótula (ETABS, ASCE 41): B = (0, My), C = (a, 1.1 My), D = (a, c·My), E = (b, c·My).
"""
import json, os, math
import numpy as np
import openseespy.opensees as ops
import pushover2d as P2, edificio2d as E, armado as ARM

AQUI = os.path.dirname(os.path.abspath(__file__))
FCE = P2.MAT["fc"] * P2.MAT["k_fc"]; FYTE = P2.MAT["fyh"] * P2.MAT["k_fy"]       # kg/cm²
EY = P2.MAT["fy"] * P2.MAT["k_fy"] / 2.0394e6
MATERIAL = "ElasticMultiLinear"
K_EFF = 0.30                                    # ASCE 41-23 Tabla 10-5 (vigas; columnas con N < 0.1 Ag f'ce)
TH1 = 5.0e-4                                    # giro "elástico" del resorte rígido-plástico (rad)
COLOR_ETABS = {"B": "#FF00FF", "IO": "#0000FF", "LS": "#00FFFF", "CP": "#00C000", "C": "#FFFF00", "D": "#FF8000", "E": "#FF0000"}

# ------------------------------------------------------------------ momento nominal con la sección de fibras
def momento_nominal(constructor, N, ecu_nom=0.003, kmax=0.15, n=300):
    """Mn+ y Mn- (tf·m) de la sección a carga axial N (compresión +): momento cuando la fibra extrema llega a εc = 0.003."""
    out = []
    for signo in (1, -1):
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3); E.MON.clear()
        mats = P2.Materiales(2173706.0); tag = constructor(mats); m = E.MON[tag]
        ops.node(1, 0, 0); ops.node(2, 0, 0); ops.fix(1, 1, 1, 1); ops.fix(2, 0, 1, 0)
        ops.element("zeroLengthSection", 1, 1, 2, tag)
        ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1); ops.load(2, -N, 0.0, 0.0)
        ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Plain"); ops.test("NormUnbalance", 1e-8, 50)
        ops.algorithm("Newton"); ops.integrator("LoadControl", 0.0); ops.analysis("Static"); ops.analyze(1)
        ops.timeSeries("Linear", 2); ops.pattern("Plain", 2, 2); ops.load(2, 0.0, 0.0, float(signo))
        ops.integrator("DisplacementControl", 2, 3, signo * kmax / n); Mn = None; Mprev = 0
        for i in range(n):
            if ops.analyze(1) != 0:
                ops.algorithm("NewtonLineSearch")
                if ops.analyze(1) != 0: break
            k = ops.nodeDisp(2, 3); e0 = ops.nodeDisp(2, 1); M = ops.getLoadFactor(2) * signo
            yext = [min(m["yc"]) - 0.04, max(m["yc"]) + 0.04]          # fibras extremas del recubrimiento
            ec = max(-(e0 - y * k) for y in yext)
            if ec >= ecu_nom: Mn = M; break
            Mprev = M
        out.append(abs(Mn if Mn is not None else Mprev))
    return out

def inercia(rects, eje):
    """Ig de la sección alrededor del eje perpendicular al plano (flexión según la coordenada 'eje')."""
    A = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects)
    c = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[eje] + r[eje + 2]) / 2 for r in rects) / A
    I = 0.0
    for r in rects:
        h = r[eje + 2] - r[eje]; w = (r[3] - r[1]) if eje == 0 else (r[2] - r[0])
        I += w * h ** 3 / 12 + w * h * ((r[eje] + r[eje + 2]) / 2 - c) ** 2
    return I

# ------------------------------------------------------------------ parámetros ASCE 41 (Tablas 10-7 y 10-8)
def params_viga():
    return dict(a=0.025, b=0.05, c=0.2, IO=0.010, LS=0.025, CP=0.050)

def params_columna(N, Ag, bw, VVo=0.6):
    nu = N / (Ag * FCE * 10); rt = 2 * 0.71e-4 / (bw * 0.125)
    a = max(0.042 - 0.043 * nu + 0.63 * rt - 0.023 * VVo, 0.0)
    b = max(0.5 / (5 + nu / 0.8 / rt * FCE / FYTE) - 0.01, a)
    c = max(0.24 - 0.4 * nu, 0.0)
    return dict(a=a, b=b, c=c, IO=min(0.15 * a, 0.005), LS=0.5 * b, CP=0.7 * b, nu=nu, rt=rt)

def tabla_rotulas(n_niv, dir_p, D, D3):
    """My+ / My- de cada columna (con su N de gravedad) y de cada tipo de viga; se guarda en JSON."""
    f = os.path.join(AQUI, f"rotulas_{n_niv}N_{dir_p}.json")
    if os.path.exists(f): return json.load(open(f))
    otra = 1 if dir_p == "Y" else 0; SECC = D["SECCIONES"]; rec = P2.MAT["recub_col"]; T = {"col": {}, "viga": {}}
    N3 = {tuple(k.split("|")): v for k, v in D3["N"].items()}
    NIV = ["Base"] + [p for p, _ in D["PISOS"]]
    for nom, p, piso, sec, rz in D["COLUMNAS"]:
        S = SECC[sec]; niv = NIV.index(piso)
        rects = S["rects"] if S["tipo"] == "poli" else [(-S["h"] / 2, -S["b"] / 2, S["h"] / 2, S["b"] / 2)]
        N = N3.get((p, piso), 0.0)
        cons = lambda mt, rects=rects, sec=sec, niv=niv: E.seccion_columna(mt, 11, rects, otra, 0, 1, rec, barras=ARM.barras_columna(sec, rects, niv))
        Mp, Mm = momento_nominal(cons, N)
        big = max(rects, key=lambda r: (r[2] - r[0]) * (r[3] - r[1])); bw = min(big[2] - big[0], big[3] - big[1])
        Ag = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects)
        T["col"][f"{nom}|{piso}"] = dict(Mp=Mp, Mm=Mm, N=N, Ig=inercia(rects, otra), Ag=Ag, **params_columna(N, Ag, bw))
    tipos = ["X"] if dir_p == "X" else ["Y_BDE", "Y_ACF"]
    for tv in tipos:
        b, h = (0.30, 0.50) if tv == "X" else (0.30, 0.60); rv = P2.MAT["recub_viga"]
        for zona in ("apoyo", "centro"):
            cons = lambda mt, tv=tv, zona=zona, b=b, h=h: E.seccion_viga(mt, 11, b, h, ARM.capas_viga(tv, zona, h, rv), rv, s_est=ARM.VIGAS[tv]["s"])
            Mp, Mm = momento_nominal(cons, 0.0)
            T["viga"][f"{tv}|{zona}"] = dict(Mp=Mp, Mm=Mm, Ig=b * h ** 3 / 12, Ag=b * h, **params_viga())
    json.dump(T, open(f, "w"), indent=1)
    return T

# ------------------------------------------------------------------ elemento con rótulas
def _material_rotula(ctx, My_p, My_m, prm):
    a, b, c = prm["a"], prm["b"], prm["c"]
    pos = [My_p, TH1, 1.1 * My_p, TH1 + a, max(c, 0.02) * My_p, TH1 + a + 0.002, max(c, 0.02) * My_p, TH1 + b, 0.01 * My_p, TH1 + b + 0.004]
    neg = [-My_m, -TH1, -1.1 * My_m, -TH1 - a, -max(c, 0.02) * My_m, -TH1 - a - 0.002, -max(c, 0.02) * My_m, -TH1 - b, -0.01 * My_m, -TH1 - b - 0.004]
    t = ctx["mats"].nuevo()
    if MATERIAL == "HystereticSM":
        ops.uniaxialMaterial("HystereticSM", t, "-posEnv", *pos, "-negEnv", *neg)
    else:     # curva no lineal elástica (pushover monótono)
        e = [0.0] + pos[1::2]; f = [0.0] + pos[0::2]; en = neg[1::2][::-1]; fn = neg[0::2][::-1]
        ops.uniaxialMaterial("ElasticMultiLinear", t, "-strain", *(en + e), "-stress", *(fn + f))
    return t

def barra_rotulas(ctx, ni, nj, tipo, dI, dJ, vertical, meta, transf):
    XZ = ctx["XZ"]; (xa, za), (xb, zb) = XZ[ni], XZ[nj]
    pa, pb = ((xa, za + dI), (xb, zb - dJ)) if vertical else ((xa + dI, za), (xb - dJ, zb))
    def nodo(p):
        ctx["int"] += 1; t = 500000 + ctx["int"]; ops.node(t, *p); XZ[t] = tuple(p); return t
    fa, ha, hb, fb = nodo(pa), nodo(pa), nodo(pb), nodo(pb)
    for n, f, d in ((ni, fa, dI), (nj, fb, dJ)):       # zona rígida del nudo: elemento muy rígido (evita cadenas de restricciones)
        if d > 1e-9:
            tr = transf("Linear"); ctx["ele"] += 1
            ops.element("elasticBeamColumn", ctx["ele"], n, f, 10.0, ctx["Ec"], 10.0, tr)
        else:
            ctx["ele"] += 1; r_ = ctx["mats"].elastico(1.0e9)
            ops.element("zeroLength", ctx["ele"], n, f, "-mat", r_, r_, r_, "-dir", 1, 2, 3)
    TAB = ctx["TAB"]; Ec = ctx["Ec"]
    if meta["tipo"] == "COL":
        q = TAB["col"][f"{meta['nombre']}|{meta['piso']}"]; qi = qj = q
    else:
        qi = qj = TAB["viga"][f"{meta['tipo_viga']}|apoyo"]
    rig = ctx["mats"].elastico(1.0e8)
    ctx["ele"] += 1; ei = ctx["ele"]
    ops.element("zeroLength", ei, fa, ha, "-mat", rig, rig, _material_rotula(ctx, qi["Mp"], qi["Mm"], qi), "-dir", 1, 2, 3)
    t = transf(tipo); ctx["ele"] += 1; ee = ctx["ele"]
    ops.element("elasticBeamColumn", ee, ha, hb, qi["Ag"], Ec, K_EFF * qi["Ig"], t)
    ctx["ele"] += 1; ej = ctx["ele"]
    ops.element("zeroLength", ej, hb, fb, "-mat", rig, rig, _material_rotula(ctx, qj["Mp"], qj["Mm"], qj), "-dir", 1, 2, 3)
    for e, p, ext, q in ((ei, pa, "i", qi), (ej, pb, "j", qj)):
        ctx["rotulas"].append(dict(meta, e=e, pos=p, extremo=ext, sec=None, lp=0.0, hinge={k: q[k] for k in ("Mp", "Mm", "a", "b", "c", "IO", "LS", "CP")}))
    ctx["dibujo"].append(dict(meta, a=pa, b=pb, ni=XZ[ni], nj=XZ[nj]))
    return [ee]

# ------------------------------------------------------------------ estados de las rótulas (como ETABS)
def estados_etabs(info, st):
    """Para cada rótula: θp, M/My y su rango ETABS. Devuelve (rango_desempeño, rango_curva, θp)."""
    des, cur, thp = [], [], []
    for k, r in enumerate(info["rotulas"]):
        h = r["hinge"]; th = st[k, 2]; M = st[k, 3]
        tp = max(abs(th) - TH1, 0.0) if abs(M) >= 0.999 * (h["Mp"] if th > 0 else h["Mm"]) or abs(th) > 2 * TH1 else 0.0
        if tp <= 1e-6: d, c = "A-B", "A-B"
        else:
            d = "B-IO" if tp < h["IO"] else "IO-LS" if tp < h["LS"] else "LS-CP" if tp < h["CP"] else ">CP"
            c = "B-C" if tp < h["a"] else "C-D" if tp < h["a"] + 0.002 else "D-E" if tp < h["b"] else ">E"
        des.append(d); cur.append(c); thp.append(tp)
    return des, cur, np.array(thp)

def alcanzo_C(info, st):
    _, cur, _ = estados_etabs(info, st)
    return any(c in ("C-D", "D-E", ">E") for c in cur)
