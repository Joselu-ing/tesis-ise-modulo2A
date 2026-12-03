# -*- coding: utf-8 -*-
"""
Modelo BIDIMENSIONAL de elementos finitos del Módulo 2A para el pushover (objetivo b) y el desempeño (objetivo c).

En cada dirección, todos los pórticos resistentes se colocan en un mismo plano y se enlazan nivel por nivel con un
diafragma (equalDOF horizontal a un nudo maestro por nivel), como un modelo 2D de pórticos en serie:
  - dirección Y: pórticos A, B, C, D, E, F + la columna 16 (sin pórtico en Y, trabaja como columna aislada);
  - dirección X: pórticos 1 y 3 + las columnas 13, 14 y 15 del eje 2 (sin vigas en X, columnas aisladas).
Cada pórtico se conecta al diafragma por un solo nudo por nivel, para que las vigas puedan alargarse al fisurarse.

Datos (geometría, secciones, losas, cargas) = los del modelo autónomo validado contra ETABS.
Masa por nivel = la del modelo 3D validado (E.030). Gravedad CM + 0.25 CV; la carga axial de cada columna se iguala
a la del modelo 3D con cargas nodales de corrección (el pórtico 2D no recibe las cargas de las vigas transversales).
Elementos: dispBeamColumn de fibras (Mander + Steel02), 4 subelementos con extremos = rótula plástica (0.5h).
Base: empotrada o resortes de la ASCE 41-23 (Figura 8-2) con corrección por empotramiento (Gazetas, 1991).
Unidades: tf, m, s.
"""
import math, json, os
import numpy as np
import openseespy.opensees as ops
import pushover2d as P2
import armado as ARM

g = 9.80665
AQUI = os.path.dirname(os.path.abspath(__file__))
EJES_X = {"A": 0.0, "B": 4.2, "C": 8.4, "D": 12.6, "E": 16.8, "F": 21.0}
EJES_Y = {"1": 3.0, "3": 11.2}
PORTICOS = {"Y": ["A", "B", "C", "D", "E", "F"], "X": ["1", "3"]}
AISLADAS = {"Y": ["16"], "X": ["13", "14", "15"]}
SEPARACION = 40.0          # separación ficticia entre pórticos en el plano del modelo (m)
NSUB = 4

# ------------------------------------------------------------------ datos 3D (masas por nivel y cargas axiales)
# resortes por punto (p -> dict kh, kv, kr) y altura del pedestal rígido (0 = resortes en la base de la columna)
RESORTES_OVR = {}
PEDESTAL = 0.0
# ASCE 41-23 cap. 8, método 2: zapata rígida sobre un lecho de resortes verticales sin tracción y con techo qc (Winkler con despegue)
# WINKLER = {"qc": tf/m², "gs": γ suelo, "gc": γ concreto, "H": peralte, "Df": desplante, "n": franjas}; vacío = resortes lineales
WINKLER = {}
# reforzamiento por encamisado de columnas: {"pisos": [...], "e": espesor (m), "nb": barras nuevas, "barra": "5/8"}
REFUERZO = {}

def datos_3d():
    f = os.path.join(AQUI, "datos3d.json")
    if os.path.exists(f): return json.load(open(f))
    import global3d as G
    out = {}
    for n in (2, 3):
        M = G.construir(n, "rigida"); G.gravedad(M)
        pto = {c[0]: c[1] for c in M["COLUMNAS"]}; N = {}
        for e, sub in M["SUBE"].items():
            it = M["ELEM"][e - 1]
            if it[3] == "COL": N[f"{pto[it[4]]}|{it[5]}"] = ops.eleResponse(sub[0], "localForce")[0]
        masas = {p: ops.nodeMass(M["MAESTRO"][p], 1) for p in M["NIV"][1:]}
        out[str(n)] = dict(N=N, masa=masas, W=sum(M["W_PISO"].values()))
    json.dump(out, open(f, "w"), indent=1)
    return out

# ------------------------------------------------------------------ secciones (ecu propio de cada sección)
MON = {}
def P2_area(rects, n=400):
    """Área de la unión de rectángulos (posiblemente solapados) por muestreo en malla."""
    x0 = min(r[0] for r in rects); x1 = max(r[2] for r in rects); y0 = min(r[1] for r in rects); y1 = max(r[3] for r in rects)
    X, Y = np.meshgrid(np.linspace(x0, x1, n), np.linspace(y0, y1, n))
    m = np.zeros_like(X, bool)
    for r in rects: m |= (X >= r[0]) & (X <= r[2]) & (Y >= r[1]) & (Y <= r[3])
    return m.mean() * (x1 - x0) * (y1 - y0)

def seccion_columna(mats, tag, rects, eje, As_tot, nb, recub, dy=0.02, barras=None):
    otra = 1 - eje
    Atot = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects)
    cu = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[eje] + r[eje + 2]) / 2 for r in rects) / Atot
    u_min = min(r[eje] for r in rects); u_max = max(r[eje + 2] for r in rects)
    big = max(rects, key=lambda r: (r[2] - r[0]) * (r[3] - r[1]))
    core = (max(big[2] - big[0] - 2 * recub, 0.05), max(big[3] - big[1] - 2 * recub, 0.05))
    cc = mats.confinado(*core); nc = mats.no_confinado(); st = mats.acero()
    fcc, ecc, ecu = mats.props(*core)
    ops.section("Fiber", tag)
    for u in np.arange(u_min + dy / 2, u_max, dy):
        A_core = A_cov = 0.0
        for r in rects:
            if not (r[eje] <= u <= r[eje + 2]): continue
            w = r[otra + 2] - r[otra]
            vs = np.linspace(r[otra] + 1e-4, r[otra + 2] - 1e-4, 40)
            den = [all(P2._dentro(rects, *((u + a, v + b) if eje == 0 else (v + b, u + a))) for a in (-recub, recub) for b in (-recub, recub)) for v in vs]
            fr = float(np.mean(den)); A_core += fr * w * dy; A_cov += (1 - fr) * w * dy
        if A_core > 0: ops.fiber(float(cu - u), 0.0, float(A_core), cc)      # y local = -(u - cu): en 2D el eje y local
        if A_cov > 0: ops.fiber(float(cu - u), 0.0, float(A_cov), nc)       # de una columna (x hacia arriba) apunta a -X
    if barras is None:
        pos = P2._perimetro_barras(rects, recub + 0.02, nb); barras = [(p[0], p[1], As_tot / nb) for p in pos]
    for b_ in barras: ops.fiber(float(cu - b_[eje]), 0.0, float(b_[2]), st)
    yb = [float(cu - b_[eje]) for b_ in barras]
    h = u_max - u_min
    MON[tag] = dict(yb=(min(yb), max(yb)), yc=(cu - u_max + recub, cu - u_min - recub), ecu=ecu, h=h, tipo="COL",
                    A=Atot, bw=min(big[2] - big[0], big[3] - big[1]))
    return tag

def seccion_viga(mats, tag, b, h, capas, recub, dy=0.02, s_est=None):
    """Viga rectangular con las capas de acero del plano: capas = [(y, As), ...]."""
    nc = mats.no_confinado(); st = mats.acero(); cc = mats.confinado(b - 2 * recub, h - 2 * recub, s_est)
    ecu = mats.props(b - 2 * recub, h - 2 * recub, s_est)[2]
    ops.section("Fiber", tag)
    for u in np.arange(-h / 2 + dy / 2, h / 2, dy):
        if abs(u) <= h / 2 - recub:
            ops.fiber(float(u), 0.0, (b - 2 * recub) * dy, cc); ops.fiber(float(u), 0.0, 2 * recub * dy, nc)
        else:
            ops.fiber(float(u), 0.0, b * dy, nc)
    for y, As in capas: ops.fiber(float(y), 0.0, float(As), st)
    ys = [y for y, _ in capas]
    MON[tag] = dict(yb=(min(ys), max(ys)), yc=(-h / 2 + recub, h / 2 - recub), ecu=ecu, h=h, tipo="VIGA", A=b * h, bw=b,
                    As_sup=sum(A for y, A in capas if y > 0), As_inf=sum(A for y, A in capas if y < 0), d=h / 2 + max(ys), capas=capas)
    return tag

def agregar_cortante(mats, tf, ta, GAs):
    MON[ta] = MON[tf]; ops.section("Aggregator", ta, mats.elastico(GAs), "Vy", "-section", tf); return ta

# ------------------------------------------------------------------ un pórtico (o columna aislada) dentro del modelo común
def portico(D, ctx, dir_p, eje, x0, base, suelo, factor_k, aislada=None):
    PUNTOS, COLUMNAS, VIGAS, LOSAS, DIRL = D["PUNTOS"], D["COLUMNAS"], D["VIGAS"], D["LOSAS"], D["DIRECCION_LOSA"]
    PROP, SECC, PISOS = D["PROP"], D["SECCIONES"], D["PISOS"]; Ec = D["Ec"]; Gc = D["Gc"]; GAM = D["GAMMA"]
    otra = 1 if dir_p == "Y" else 0          # coordenada en el plano del pórtico
    k_coord = 1 - otra
    Z = ctx["Z"]; NIV = ctx["NIV"]; mats = ctx["mats"]; XZ = ctx["XZ"]
    if aislada: en_linea = lambda p: p == aislada
    else:
        c0 = EJES_X[eje] if dir_p == "Y" else EJES_Y[eje]
        en_linea = lambda p: abs(PUNTOS[p][k_coord] - c0) < 1e-6
    NUDO = {}
    def nudo(p, piso):
        k = (p, piso)
        if k not in NUDO:
            ctx["nodo"] += 1; t = ctx["nodo"]; u = PUNTOS[p][otra] + x0
            NUDO[k] = t; XZ[t] = (u, Z[piso]); ops.node(t, u, Z[piso])
        return NUDO[k]
    cols = [c for c in COLUMNAS if en_linea(c[1])]
    vigas = [] if aislada else [v for v in VIGAS if en_linea(v[1]) and en_linea(v[2]) and v[4] != "V(15x30)"]
    tipo_viga = "X" if dir_p == "X" else ("Y_BDE" if (eje or "") in "BDE" and eje else "Y_ACF")
    def transf(tipo, dI=0.0, dJ=0.0, vertical=False):
        ctx["tt"] += 1
        if vertical: ops.geomTransf(tipo, ctx["tt"], "-jntOffset", 0.0, dI, 0.0, -dJ)
        else:        ops.geomTransf(tipo, ctx["tt"], "-jntOffset", dI, 0.0, -dJ, 0.0)
        return ctx["tt"]
    PER = {}
    def peralte(sec):
        if SECC[sec]["tipo"] == "variable": return max(SECC[SECC[sec]["inicio"]]["h"], SECC[SECC[sec]["fin"]]["h"])
        return SECC[sec]["h"]
    for nom, pi, pj, piso, sec, rz, pm in vigas:
        for p in (pi, pj): PER[(p, piso)] = max(PER.get((p, piso), 0.0), peralte(sec))
    def semiancho(p, piso, signo):
        secs = [c[3] for c in cols if c[1] == p and (c[2] == piso or NIV[NIV.index(c[2]) - 1] == piso)]
        if not secs: return 0.0
        return max(max(signo * v[otra] for v in PROP[s]["vert"]) for s in secs)
    def nueva_sec(): ctx["sec"] += 1; return 1000 + ctx["sec"]
    def barra(ni, nj, tipo, dI, dJ, vertical, sec_ext, sec_int, lp, meta):
        if ctx.get("modelo") == "rotulas" or (ctx.get("modelo") == "hibrido" and meta["tipo"] == "VIGA"):
            import rotulas_etabs as RE     # híbrido: vigas con rótulas concentradas ASCE 41; columnas de fibras
            return RE.barra_rotulas(ctx, ni, nj, tipo, dI, dJ, vertical, meta, transf)
        (xa, za), (xb, zb) = XZ[ni], XZ[nj]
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
    # columnas
    for nom, p, piso, sec, rz in cols:
        abajo = NIV[NIV.index(piso) - 1]; ni, nj = nudo(p, abajo), nudo(p, piso)
        S = SECC[sec]; Pp = PROP[sec]; niv = NIV.index(piso)
        As, nb = P2.As_txt(P2.ARMADO_COL[sec[:2].upper()][niv])
        rects = S["rects"] if S["tipo"] == "poli" else [(-S["h"] / 2, -S["b"] / 2, S["h"] / 2, S["b"] / 2)]
        barras = ARM.barras_columna(sec, rects, niv); fA = 1.0
        if REFUERZO and piso in REFUERZO["pisos"]:
            e_ = REFUERZO["e"]; rj = [(r[0] - e_, r[1] - e_, r[2] + e_, r[3] + e_) for r in rects]
            A0 = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects); Aj = P2_area(rj); fA = Aj / A0
            nuevas = P2._perimetro_barras(rj, P2.MAT["recub_col"] + 0.02, REFUERZO["nb"])
            barras = list(barras) + [(p[0], p[1], P2.BARRA[REFUERZO["barra"]]) for p in nuevas]
            rects = rj; ctx.setdefault("encamisadas", []).append((nom, piso, x0, fA))
        sf = nueva_sec(); seccion_columna(mats, sf, rects, otra, As, nb, P2.MAT["recub_col"], barras=barras)
        sa = nueva_sec(); agregar_cortante(mats, sf, sa, Gc * fA * (Pp["As3"] if dir_p == "Y" else Pp["As2"]))
        h = MON[sf]["h"]
        meta = dict(tipo="COL", nombre=nom, punto=p, piso=piso, portico=aislada or eje, x0=x0, N=0.0, sec=sec, niv=niv, rects=rects,
                    eje=otra, A=Pp["A"], dir=dir_p)
        tags = barra(ni, nj, "PDelta", 0.0, (0.0 if aislada else rz * PER.get((p, piso), 0.0)), True, sa, sa, 0.5 * h, meta)
        ctx["SUB"][("COL", nom, piso, x0)] = tags; ctx["colnudos"][(p, piso, x0)] = (ni, nj, tags)
        W = GAM * Pp["A"] * fA * (Z[piso] - Z[abajo]); ctx["Wn"][ni] = ctx["Wn"].get(ni, 0) + W / 2; ctx["Wn"][nj] = ctx["Wn"].get(nj, 0) + W / 2
    # vigas
    for nom, pi, pj, piso, sec, rz, pm in vigas:
        ua, ub = PUNTOS[pi][otra], PUNTOS[pj][otra]
        if ua > ub: pi, pj, ua, ub = pj, pi, ub, ua
        L = ub - ua; ni, nj = nudo(pi, piso), nudo(pj, piso)
        fa = semiancho(pi, piso, +1); fb = semiancho(pj, piso, -1)
        variable = SECC[sec]["tipo"] == "variable"
        Pm = D["prop_variable"](sec, 0.5) if variable else PROP[sec]; A = Pm["A"]
        if variable:      # volados: elásticos
            t = transf("Linear", rz * fa, rz * fb); ctx["ele"] += 1; e = ctx["ele"]; tags = [e]
            ops.element("elasticBeamColumn", e, ni, nj, A, Ec, Pm["I33"], t)
            ctx["dibujo"].append(dict(tipo="VOLADO", nombre=nom, piso=piso, portico=eje, x0=x0, a=XZ[ni], b=XZ[nj], ni=XZ[ni], nj=XZ[nj]))
        else:
            b = SECC[sec]["b"]; h = SECC[sec]["h"]
            sv = ARM.VIGAS[tipo_viga]["s"]; rv = P2.MAT["recub_viga"]
            s1 = nueva_sec(); seccion_viga(mats, s1, b, h, ARM.capas_viga(tipo_viga, "apoyo", h, rv), rv, s_est=sv)
            s1a = nueva_sec(); agregar_cortante(mats, s1, s1a, Gc * 5 / 6 * b * h)
            s2 = nueva_sec(); seccion_viga(mats, s2, b, h, ARM.capas_viga(tipo_viga, "centro", h, rv), rv, s_est=sv)
            s2a = nueva_sec(); agregar_cortante(mats, s2, s2a, Gc * 5 / 6 * b * h)
            meta = dict(tipo="VIGA", nombre=nom, piso=piso, portico=eje, x0=x0, tipo_viga=tipo_viga, b=b, h=h, A=b * h)
            tags = barra(ni, nj, "Linear", rz * fa, rz * fb, False, s1a, s2a, 0.5 * h, meta)
        Lc = max(L - fa - fb, 0.0); qg = GAM * A * Lc / L
        for nomL, contorno, cargas in LOSAS:
            if piso not in cargas: continue
            if DIRL.get(nomL) != ("X" if dir_p == "Y" else "Y"): continue
            xs = [PUNTOS[p][k_coord] for p in contorno]; us = [PUNTOS[p][otra] for p in contorno]
            lo, hi = min(xs), max(xs)
            if not (abs(lo - c0) < 1e-6 or abs(hi - c0) < 1e-6): continue
            ov = max(0.0, min(ub, max(us)) - max(ua, min(us)))
            if ov <= 0: continue
            c = cargas[piso]
            qg += (c.get("CM", 0) + 0.25 * c.get("CV", 0) + 0.25 * c.get("CV AZOTEA", 0)) * (hi - lo) / 2 * ov / L
        ctx["qlin"].append((tags, qg))
    # apoyos
    for c in cols:
        if c[2] != NIV[1]: continue
        p = c[1]; n = nudo(p, "Base")
        if base == "rigida":
            ops.fix(n, 1, 1, 1); ctx["bases"].append((n, n)); ctx.setdefault("bases_pt", []).append(p)
        else:
            Bx, By = P2.zapata_de(p)
            k = RESORTES_OVR[p] if p in RESORTES_OVR else P2.resortes_zapata(Bx, By, dir_p, suelo)
            nr = n
            ped = k.get("d", PEDESTAL) if p in RESORTES_OVR else PEDESTAL
            if abs(ped) > 1e-9:          # resortes en el fondo de la zapata, unidos a la columna por un pedestal rígido
                nr = 950000 + n; ops.node(nr, XZ[n][0], XZ[n][1] - ped); XZ[nr] = (XZ[n][0], XZ[n][1] - ped)
                if "tt_ped" not in ctx:
                    ctx["tt_ped"] = 940001; ops.geomTransf("Linear", ctx["tt_ped"])
                ops.element("elasticBeamColumn", 960000 + n, nr, n, 1.0, 1e8, 1.0, ctx["tt_ped"])
            ng = 900000 + n; ops.node(ng, *XZ[nr]); ops.fix(ng, 1, 1, 1)
            if WINKLER:
                W_ = WINKLER; L = By if dir_p == "Y" else Bx; B = Bx if dir_p == "Y" else By; ns_ = W_.get("n", 12)
                dx = L / ns_; xs = np.array([-L / 2 + dx * (i + 0.5) for i in range(ns_)])
                fin = np.abs(xs) > L / 2 - L / 6                       # zonas extremas de longitud L/6 (ASCE 41, Fig. 8-3)
                A_ = np.array([[fin.sum(), (~fin).sum()], [(xs[fin] ** 2).sum(), (xs[~fin] ** 2).sum()]])
                ke, km = np.linalg.solve(A_, [factor_k * k["kv"], factor_k * k["kr"]])
                ke, km = max(ke, 1e-3), max(km, 1e-3)
                mh = mats.elastico(factor_k * k["kh"]); ops.element("zeroLength", ng, ng, nr, "-mat", mh, "-dir", 1)
                ctx.setdefault("winkler", {})[p] = []; ctx.setdefault("wz", {})[nr] = (W_["gc"] * W_["H"] + W_["gs"] * (W_["Df"] - W_["H"])) * Bx * By
                for i, x in enumerate(xs):
                    ki = ke if fin[i] else km; cap = W_["qc"] * B * dx
                    a = 800000 + 20 * n + i; gq = 820000 + 20 * n + i; el = 840000 + 20 * n + i; mt = 860000 + 20 * n + i
                    ops.node(a, XZ[nr][0] + x, XZ[nr][1]); ops.node(gq, XZ[nr][0] + x, XZ[nr][1]); ops.fix(gq, 1, 1, 1)
                    ops.rigidLink("beam", nr, a)
                    ops.uniaxialMaterial("ElasticPP", mt, ki, 1e-9, -cap / ki)      # sin tracción; fluye en compresión con qc
                    ops.element("zeroLength", el, gq, a, "-mat", mt, "-dir", 2)
                    ctx["winkler"][p].append((el, float(x)))
                ctx["bases"].append((nr, ng)); ctx["resortes"][p] = dict(k, Bx=Bx, By=By, ke=ke, km=km); ctx.setdefault("bases_pt", []).append(p)
                continue
            mh, mv, mr = (mats.elastico(factor_k * k[x]) for x in ("kh", "kv", "kr"))
            ops.element("zeroLength", ng, ng, nr, "-mat", mh, mv, mr, "-dir", 1, 2, 3)
            ctx["bases"].append((nr, ng)); ctx["resortes"][p] = dict(k, Bx=Bx, By=By); ctx.setdefault("bases_pt", []).append(p)
    # nudo de enlace al diafragma: el de la primera columna de cada nivel
    for piso in NIV[1:]:
        cand = [NUDO[(c[1], piso)] for c in cols if (c[1], piso) in NUDO]
        if cand: ctx["enlace"].setdefault(piso, []).append(min(cand, key=lambda t: XZ[t][0]))
    return NUDO

# ------------------------------------------------------------------ modelo completo de una dirección
def construir(n_niv, dir_p="Y", base="rigida", factor_k=1.0, suelo=None, corregir_axial=True, _corr=None, modelo="fibras"):
    suelo = suelo or P2.SUELO
    D = P2.datos(n_niv); D3 = datos_3d()[str(n_niv)]
    if modelo in ("rotulas", "hibrido"):
        import rotulas_etabs as RE
        TAB = RE.tabla_rotulas(n_niv, dir_p, D, D3)
    Z = {"Base": 0.0}; z = 0.0
    for nom, h in D["PISOS"]: z += h; Z[nom] = z
    NIV = ["Base"] + [p for p, _ in D["PISOS"]]
    ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3); MON.clear()
    ctx = dict(Z=Z, NIV=NIV, mats=P2.Materiales(D["Ec"]), XZ={}, nodo=0, int=0, ele=0, tt=10, sec=0, rotulas=[], dibujo=[],
               SUB={}, colnudos={}, Wn={}, qlin=[], bases=[], resortes={}, enlace={}, modelo=modelo)
    if modelo in ("rotulas", "hibrido"): ctx["TAB"] = TAB; ctx["Ec"] = D["Ec"]
    x0 = 0.0; marcos = []
    for eje in PORTICOS[dir_p]:
        portico(D, ctx, dir_p, eje, x0, base, suelo, factor_k); marcos.append((eje, x0)); x0 += SEPARACION
    for p in AISLADAS[dir_p]:
        portico(D, ctx, dir_p, None, x0, base, suelo, factor_k, aislada=p); marcos.append((p, x0)); x0 += 10.0
    # diafragma: nudo maestro por nivel con la masa del modelo 3D
    MAE = {}
    for i, piso in enumerate(NIV[1:]):
        t = 990001 + i; ops.node(t, -10.0, Z[piso]); ops.fix(t, 0, 1, 1); MAE[piso] = t
        ops.mass(t, D3["masa"][piso], 0.0, 0.0)
        for n in ctx["enlace"][piso]: ops.equalDOF(t, n, 1)
    # cargas axiales del modelo 3D (columna, nivel) -> corrección nodal
    N3 = {}
    for k, v in D3["N"].items():
        p, piso = k.split("|"); N3[(p, piso)] = v
    info = dict(ctx); info.update(n_niv=n_niv, dir=dir_p, base=base, factor_k=factor_k, MAE=MAE, H=Z[NIV[-1]], marcos=marcos,
                W=D3["W"], masa=D3["masa"], N3=N3, corr=_corr or {}, suelo=dict(suelo))
    for r in info["rotulas"]:
        if r["tipo"] == "COL": r["N"] = N3.get((r["punto"], r["piso"]), 0.0)
    return info

def cargas_gravedad(info):
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    for tags, q in info["qlin"]: ops.eleLoad("-ele", *tags, "-type", "-beamUniform", -q)
    for n, W in info["Wn"].items(): ops.load(n, 0.0, -W, 0.0)
    for n, P in info["corr"].items(): ops.load(n, 0.0, -P, 0.0)
    for n, W in info.get("wz", {}).items(): ops.load(n, 0.0, -W, 0.0)          # peso de zapata y relleno (solo con WINKLER)

def _analisis_gravedad(n=10):
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-8, 50); ops.algorithm("Newton"); ops.integrator("LoadControl", 1 / n)
    ops.analysis("Static"); ok = ops.analyze(n); ops.loadConst("-time", 0.0); ops.wipeAnalysis(); return ok == 0

def axiales(info):
    out = {}
    for (p, piso, x0), (ni, nj, tags) in info["colnudos"].items():
        out[(p, piso, x0)] = ops.eleResponse(tags[0], "localForce")[0]
    return out

def modelo(n_niv, dir_p="Y", base="rigida", factor_k=1.0, suelo=None, tipo="fibras"):
    """Construye el modelo, iguala las cargas axiales de columnas a las del 3D y deja aplicada la gravedad."""
    corr = {}
    for it in range(6):                      # 3 iteraciones: la corrección redistribuye algo de carga en pórticos hiperestáticos
        info = construir(n_niv, dir_p, base, factor_k, suelo, _corr=corr, modelo=tipo)
        cargas_gravedad(info); ok = _analisis_gravedad(); N2 = axiales(info)
        NIV = info["NIV"]; nuevo = dict(corr)
        for (p, piso, x0), (ni, nj, tags) in info["colnudos"].items():
            if (p, piso) not in info["N3"]: continue
            dN = info["N3"][(p, piso)] - N2[(p, piso, x0)]
            i = NIV.index(piso); arriba = NIV[i + 1] if i + 1 < len(NIV) else None
            dN_arr = info["N3"][(p, arriba)] - N2[(p, arriba, x0)] if arriba and (p, arriba, x0) in info["colnudos"] else 0.0
            nuevo[nj] = nuevo.get(nj, 0.0) + dN - dN_arr
        corr = nuevo
    info = construir(n_niv, dir_p, base, factor_k, suelo, _corr=corr, modelo=tipo)
    cargas_gravedad(info); ok = _analisis_gravedad()
    N2b = axiales(info)
    info["err_axial"] = max(abs(N2b[k] - info["N3"][(k[0], k[1])]) / max(info["N3"][(k[0], k[1])], 1.0) for k in N2b if (k[0], k[1]) in info["N3"])
    info["grav_ok"] = ok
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

# ------------------------------------------------------------------ pushover con registro de rótulas
def _estado_rotulas(info):
    """Deformaciones en cada rótula: acero máx., concreto/εcu y curvaturas en los 3 puntos del subelemento extremo."""
    out = np.zeros((len(info["rotulas"]), 5))
    if info.get("modelo") == "rotulas":           # rótulas concentradas: giro y momento del resorte
        for i, r in enumerate(info["rotulas"]):
            th = ops.eleResponse(r["e"], "deformation")[2]; M = ops.eleResponse(r["e"], "force")[2]
            out[i] = (0.0, 0.0, th, M, 0.0)
        return out
    for i, r in enumerate(info["rotulas"]):
        if "hinge" in r:                          # híbrido: rótula concentrada de viga
            out[i] = (0.0, 0.0, ops.eleResponse(r["e"], "deformation")[2], ops.eleResponse(r["e"], "force")[2], 0.0); continue
        m = MON[r["sec"]]; fis = []
        for ip in (1, 2, 3):
            df = ops.eleResponse(r["e"], "section", ip, "deformation"); fis.append(df[1])
        df = ops.eleResponse(r["e"], "section", r["ip"], "deformation"); e0, k = df[0], df[1]
        es = max(e0 - y * k for y in m["yb"]); ec = max(-(e0 - y * k) / m["ecu"] for y in m["yc"])
        w = np.array([5, 8, 5]) / 18.0
        th = float(np.dot(w, fis)) * r["lp"]                 # giro del tramo de rótula (∫φ dx)
        out[i] = (es, ec, th, fis[r["ip"] - 1], e0)
    return out

def pushover(info, patron="modal", deriva_techo=0.03, du=0.002, parar=True):
    NIV = info["NIV"]; maes = [info["MAE"][p] for p in NIV[1:]]; m = np.array(info["m"]); phi = np.array(info["phi"])
    f = m * (phi if patron == "modal" else 1.0); f = f / f.sum()
    ops.timeSeries("Linear", 2); ops.pattern("Plain", 2, 2)
    for t, fi in zip(maes, f): ops.load(t, fi, 0.0, 0.0)
    c = maes[-1]; dmax = deriva_techo * info["H"]
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    TOL = 1e-6
    ops.test("NormDispIncr", TOL, 60); ops.algorithm("Newton"); ops.integrator("DisplacementControl", c, 1, du); ops.analysis("Static")
    curva = [(0.0, 0.0)]; pisos = [[0.0] * len(maes)]; rot = [np.zeros((len(info["rotulas"]), 5))]; base_u = [0.0]
    # nudos de la base de las columnas (arranque, sobre el pedestal si lo hay) para la deriva estructural
    b0 = [(nr - 950000 if nr >= 950000 else nr) for nr, gn in info["bases"]]
    base_u0 = [0.0]; base_w0 = [[0.0] * len(b0)]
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
        if info.get("base") == "continuo":      # base sobre el medio continuo: cortante en las columnas del 1er piso
            V = -sum(ops.eleResponse(tags[0], "globalForce")[0] for (p, piso, x0), (ni, nj, tags) in info["colnudos"].items()
                     if piso == NIV[1])
        else:
            V = -sum(ops.nodeReaction(gn, 1) for n, gn in info["bases"])
        u = ops.nodeDisp(c, 1); curva.append((u, V))
        pisos.append([ops.nodeDisp(t, 1) for t in maes])
        base_u.append(float(np.mean([ops.nodeDisp(n, 1) for n, gn in info["bases"]])))
        base_u0.append(float(np.mean([ops.nodeDisp(n, 1) for n in b0])) if b0 else 0.0)
        base_w0.append([ops.nodeDisp(n, 2) for n in b0])
        st = _estado_rotulas(info); rot.append(st)
        if info.get("modelo") == "rotulas":
            import rotulas_etabs as RE
            if u_ult is None and RE.alcanzo_C(info, st): u_ult = u
        elif info.get("modelo") == "hibrido":
            if u_ult is None and ultimo_hibrido(info, st): u_ult = u
        elif u_ult is None and (st[:, 1].max() >= 1.0 or st[:, 0].max() >= 0.05): u_ult = u
        if parar and u_ult is not None and u >= 1.25 * u_ult: break
        if len(curva) > 20 and V < 0.6 * max(v for _, v in curva): break
    info["curva"] = np.array(curva); info["pisos"] = np.array(pisos); info["rot"] = np.array(rot); info["base_u"] = np.array(base_u)
    info["base_u0"] = np.array(base_u0); info["base_w0"] = np.array(base_w0); info["base_y0"] = np.array([info["XZ"][n][0] for n in b0])
    return info["curva"]

def ultimo_hibrido(info, st, es_lim=0.05):
    """Híbrido: rótula de viga que pasa el punto C (θp = a) o columna con εcu del núcleo / acero 0.05."""
    import rotulas_etabs as RE
    for k, r in enumerate(info["rotulas"]):
        if "hinge" in r:
            h = r["hinge"]; th = st[k, 2]; M = st[k, 3]
            tp = max(abs(th) - RE.TH1, 0.0) if abs(M) >= 0.999 * (h["Mp"] if th > 0 else h["Mm"]) or abs(th) > 2 * RE.TH1 else 0.0
            if tp >= h["a"]: return "rótula de viga en C (θp = a)"
        elif st[k, 1] >= 1.0: return "núcleo confinado εcu (columna)"
        elif st[k, 0] >= es_lim: return "acero ε = 0.05 (columna)"
    return None

def estado_ultimo(info, es_lim=0.05, caida=0.80):
    V = info["curva"][:, 1]; imax = int(np.argmax(V)); R = info["rot"]
    if info.get("modelo") == "hibrido":
        for i in range(1, len(V)):
            c = ultimo_hibrido(info, R[i], es_lim)
            if c: return i, c
            if i > imax and V[i] < caida * V[imax]: return i, "caída al 80 % de Vmax"
        return len(V) - 1, "fin del análisis"
    if info.get("modelo") == "rotulas":
        import rotulas_etabs as RE
        for i in range(1, len(V)):
            if RE.alcanzo_C(info, R[i]): return i, "primera rótula en C (pérdida de resistencia, θp = a)"
            if i > imax and V[i] < caida * V[imax]: return i, "caída al 80 % de Vmax"
        return len(V) - 1, "fin del análisis"
    for i in range(1, len(V)):
        if R[i][:, 0].max() >= es_lim: return i, "acero ε = 0.05"
        if R[i][:, 1].max() >= 1.0: return i, "núcleo confinado εcu"
        if i > imax and V[i] < caida * V[imax]: return i, "caída al 80 % de Vmax"
    return len(V) - 1, "fin del análisis"
