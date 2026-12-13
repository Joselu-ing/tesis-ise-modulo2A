# -*- coding: utf-8 -*-
"""
Pushover GLOBAL 3D del Módulo 2A con base rígida o con interacción suelo-estructura (ISE).

Se parte del MISMO script autónomo validado contra ETABS (Modulo2A_2N/3N_autonomo.py): geometría, zonas rígidas
(brazos), diafragma rígido, masas, centro de masa e inercia rotacional, y cargas de gravedad. Solo se cambian:
  1. los elementos elásticos por elementos de fibras (dispBeamColumn, 4 subelementos con extremos de longitud igual a la
     rótula plástica), con concreto de Mander, acero Steel02, cortante y torsión elásticos agregados;
  2. el empotramiento por resortes de cimentación (ASCE 41, Figura 8-2) en cada una de las 16 zapatas;
  3. la gravedad del pushover: CM + 0.25 CV (ASCE 41).
Unidades: tf, m, s.
"""
import math, os, sys
import numpy as np
import openseespy.opensees as ops

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pushover2d as P2          # materiales, resortes y secciones (mismos supuestos que el modelo 2D)
import armado as ARM

g = 9.80665
RUTA = P2.RUTA_MODELOS
DX_FIBRA = 0.05                 # tamaño de las fibras de concreto (m)
NSUB = 4

# ------------------------------------------------------------------ secciones 3D
def _celdas(rects, recub, h=DX_FIBRA):
    """Fibras de concreto (y = eje 2 = X o vertical en vigas, z = eje 3) con clasificación núcleo / recubrimiento."""
    A = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects)
    cy = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[0] + r[2]) / 2 for r in rects) / A
    cz = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[1] + r[3]) / 2 for r in rects) / A
    out = []
    for r in rects:
        ny = max(2, int(round((r[2] - r[0]) / h))); nz = max(2, int(round((r[3] - r[1]) / h)))
        dy, dz = (r[2] - r[0]) / ny, (r[3] - r[1]) / nz
        for i in range(ny):
            for j in range(nz):
                y = r[0] + (i + 0.5) * dy; z = r[1] + (j + 0.5) * dz
                core = all(P2._dentro(rects, y + a, z + b) for a in (-recub, recub) for b in (-recub, recub))
                out.append((y - cy, z - cz, dy * dz, core))
    return out, (cy, cz)

class Secciones:
    def __init__(self, mats, Gc):
        self.m = mats; self.Gc = Gc; self.tag = 2000; self.cache = {}; self.monitor = {}
    def _nuevo(self):
        self.tag += 1; return self.tag
    def columna(self, nombre, rects, As, nb, J, Asy, Asz, recub=0.04, nivel=1):
        key = ("C", nombre, round(As, 6), nb, min(nivel, 2))
        if key in self.cache: return self.cache[key]
        m = self.m; nc = m.no_confinado(); st = m.acero()
        big = max(rects, key=lambda r: (r[2] - r[0]) * (r[3] - r[1]))
        cc = m.confinado(max(big[2] - big[0] - 2 * recub, 0.05), max(big[3] - big[1] - 2 * recub, 0.05))
        ecu = m.props(max(big[2] - big[0] - 2 * recub, 0.05), max(big[3] - big[1] - 2 * recub, 0.05))[2]
        cel, (cy, cz) = _celdas(rects, recub)
        tf = self._nuevo(); ops.section("Fiber", tf, "-GJ", self.Gc * J)
        for y, z, a, core in cel: ops.fiber(y, z, a, cc if core else nc)
        bb = ARM.barras_columna(nombre, rects, nivel)
        bars = [(p[0] - cy, p[1] - cz) for p in bb]
        for (y, z), p in zip(bars, bb): ops.fiber(y, z, p[2], st)
        ta = self._nuevo(); vy = m.elastico(self.Gc * Asy); vz = m.elastico(self.Gc * Asz)
        ops.section("Aggregator", ta, vy, "Vy", vz, "Vz", "-section", tf)
        core_pts = [(y, z) for y, z, a, c in cel if c]
        self.monitor[ta] = dict(bars=np.array(bars), core=np.array(core_pts), ecu=ecu)
        self.cache[key] = ta; return ta
    def viga(self, b, h, capas, J, recub=0.04, s_est=None):
        key = ("V", b, h, tuple((round(y, 4), round(A, 7)) for y, A in capas), s_est)
        if key in self.cache: return self.cache[key]
        m = self.m; nc = m.no_confinado(); st = m.acero()
        cc = m.confinado(b - 2 * recub, h - 2 * recub, s_est); ecu = m.props(b - 2 * recub, h - 2 * recub, s_est)[2]
        rects = [(-h / 2, -b / 2, h / 2, b / 2)]
        cel, _ = _celdas(rects, recub)
        tf = self._nuevo(); ops.section("Fiber", tf, "-GJ", self.Gc * J)
        for y, z, a, core in cel: ops.fiber(y, z, a, cc if core else nc)
        d = recub + 0.02; bars = []
        for y, As in capas:
            for z in (-b / 2 + d, 0.0, b / 2 - d):
                ops.fiber(y, z, As / 3, st); bars.append((y, z))
        ta = self._nuevo(); vy = m.elastico(self.Gc * 5 / 6 * b * h); vz = m.elastico(self.Gc * 5 / 6 * b * h)
        ops.section("Aggregator", ta, vy, "Vy", vz, "Vz", "-section", tf)
        self.monitor[ta] = dict(bars=np.array(bars), core=np.array([(y, z) for y, z, a, c in cel if c]), ecu=ecu)
        self.cache[key] = ta; return ta

# ------------------------------------------------------------------ código que reemplaza partes del script validado
INYECTADO = r'''
# ======== MODIFICACIONES PARA EL PUSHOVER NO LINEAL (global3d.py) ========
import global3d as _G
_MATS = _G.P2.Materiales(Ec); _SEC = _G.Secciones(_MATS, Gc); _CTX = [None]; SUBE = {}; VIGILAR = []; _tagsub = [100000]; _nsub = [600000]
def _barra(a, b, vecxz, tipo_tr, sec_ext, sec_int, lp):
    (xa, ya, za), (xb, yb, zb) = ops.nodeCoord(a), ops.nodeCoord(b)
    L = math.dist((xa, ya, za), (xb, yb, zb)); lp = min(lp, 0.25 * L)
    cortes = [0.0, lp / L] + [lp / L + (1 - 2 * lp / L) * k / (_G.NSUB - 2) for k in range(1, _G.NSUB - 2)] + [1 - lp / L, 1.0]
    nodos = [a]
    for c in cortes[1:-1]:
        _nsub[0] += 1; ops.node(_nsub[0], xa + (xb - xa) * c, ya + (yb - ya) * c, za + (zb - za) * c); nodos.append(_nsub[0])
    nodos.append(b); tags = []
    for k in range(_G.NSUB):
        tt[0] += 1; ops.geomTransf(tipo_tr, tt[0], *vecxz)
        _tagsub[0] += 1; e = _tagsub[0]; sec = sec_ext if k in (0, _G.NSUB - 1) else sec_int
        ops.beamIntegration("Legendre", e, sec, 3)
        ops.element("dispBeamColumn", e, nodos[k], nodos[k + 1], tt[0], e)
        if k in (0, _G.NSUB - 1): VIGILAR.append((e, 1 if k == 0 else 3, sec))
        tags.append(e)
    return tags

def elemento(e, ni, nj, P, t):
    vecxz, dI, dJ = ZONA_RIGIDA[t]
    a, b = brazo_rigido(ni, dI, vecxz), brazo_rigido(nj, dJ, vecxz)
    tipo, sec, piso = _CTX[0]
    nivel = NIV.index(piso)
    if tipo == "COL":
        S = SECCIONES[sec]
        rects = S["rects"] if S["tipo"] == "poli" else [(-S["h"] / 2, -S["b"] / 2, S["h"] / 2, S["b"] / 2)]
        As, nb = _G.P2.As_txt(_G.P2.ARMADO_COL[sec[:2].upper()][min(nivel, 3)])
        ts = _SEC.columna(sec, rects, As, nb, P["J"], P["As2"], P["As3"], nivel=nivel)
        lp = 0.5 * max(max(r[2] for r in rects) - min(r[0] for r in rects), max(r[3] for r in rects) - min(r[1] for r in rects))
        SUBE[e] = _barra(a, b, vecxz, "PDelta", ts, ts, lp); return
    S = SECCIONES.get(sec, {})
    if S.get("tipo") == "variable" or sec == "V(15x30)":      # volados de sección variable y vigas de borde: elásticas
        ops.element("ElasticTimoshenkoBeam", e, a, b, Ec, Gc, P["A"], P["J"], P["I22"], P["I33"], P["As2"], P["As3"], t)
        SUBE[e] = [e]; return
    (x1, y1, _), (x2, y2, _) = ops.nodeCoord(ni), ops.nodeCoord(nj)
    if abs(y2 - y1) < 1e-6: clave = "X"
    else: clave = "Y_BDE" if any(abs(x1 - xx) < 1e-6 and abs(x2 - xx) < 1e-6 for xx in (4.2, 12.6, 16.8)) else "Y_ACF"
    bb, hh = S["b"], S["h"]; sv = _G.ARM.VIGAS[clave]["s"]
    Jv = max(P["J"], 0.05 * _J_rect(bb, hh))   # J reducido como en ETABS, con un mínimo (5 %) para que los nudos intermedios no queden sin rigidez torsional
    te = _SEC.viga(bb, hh, _G.ARM.capas_viga(clave, "apoyo", hh), Jv, s_est=sv); ti = _SEC.viga(bb, hh, _G.ARM.capas_viga(clave, "centro", hh), Jv, s_est=sv)
    SUBE[e] = _barra(a, b, vecxz, "Linear", te, ti, 0.5 * hh)
'''

APOYOS_CODIGO = r'''
# ======== APOYOS: empotramiento o resortes de cimentación ========
SUELO_RES = {}
for punto in APOYOS:
    n = NUDO.get((punto, "Base"))
    if n is None: continue
    if BASE == "rigida":
        ops.fix(n, 1, 1, 1, 1, 1, 1); continue
    Bx, By = _G.P2.zapata_de(punto)
    kX = _G.P2.resortes_zapata(Bx, By, "X", SUELO_ISE); kY = _G.P2.resortes_zapata(Bx, By, "Y", SUELO_ISE)
    x, y, z = ops.nodeCoord(n); ng = 700000 + n
    ops.node(ng, x, y, z); ops.fix(ng, 1, 1, 1, 1, 1, 1)
    k = [kX["kh"], kY["kh"], kX["kv"], kY["kr"], kX["kr"], 1e7]     # ux, uy, uz, giro alrededor de X (plano YZ), alrededor de Y, torsión
    mats = [_MATS.elastico(FACTOR_K * v) if i < 5 else _MATS.elastico(v) for i, v in enumerate(k)]
    ops.element("zeroLength", ng, ng, n, "-mat", *mats, "-dir", 1, 2, 3, 4, 5, 6)
    SUELO_RES[punto] = dict(Bx=Bx, By=By, kx=k[0], ky=k[1], kz=k[2], krx=k[3], kry=k[4])
'''

def construir(n_niv, base="rigida", factor_k=1.0, suelo=None):
    ruta = os.path.join(RUTA, f"Modulo2A_{n_niv}N_autonomo.py")
    txt = open(ruta, encoding="utf-8").read()
    txt = txt.replace('ELEMENTO = "Euler-Bernoulli"', 'ELEMENTO = "Timoshenko"')
    assert "Ec = 15000 * math.sqrt(FC) * 10" in txt
    txt = txt.replace("Ec = 15000 * math.sqrt(FC) * 10", f"Ec = 15000 * math.sqrt(FC * {P2.MAT['k_fc']}) * 10")   # EcE (ASCE 41-23)
    # 1) función elemento no lineal: se inyecta después de la definición original
    i = txt.index("for nom, punto, piso, sec, rz in COLUMNAS:\n    abajo = NIV[NIV.index(piso) - 1]; P = PROP[sec]")
    txt = txt[:i] + INYECTADO + "\n" + txt[i:]
    txt = txt.replace("    e = len(ELEM) + 1\n    elemento(e, ni, nj, P, t)", "    e = len(ELEM) + 1; _CTX[0] = ('COL', sec, piso)\n    elemento(e, ni, nj, P, t)")
    txt = txt.replace("        e = len(ELEM) + 1\n        elemento(e, ns[k], ns[k + 1], P, t)", "        e = len(ELEM) + 1; _CTX[0] = ('VIGA', sec, piso)\n        elemento(e, ns[k], ns[k + 1], P, t)")
    # 2) apoyos
    a = txt.index("for punto in APOYOS:"); b = txt.index("\n", txt.index("ops.fix(NUDO[(punto, \"Base\")]", a))
    txt = txt[:a] + APOYOS_CODIGO + txt[b + 1:]
    # 3) gravedad del pushover: CM + 0.25 CV (+ 0.25 CV azotea); peso propio en todos los subelementos
    txt = txt.replace('ops.timeSeries("Linear", k); ops.pattern("Plain", k, k)',
                      'ops.timeSeries("Linear", k); ops.pattern("Plain", k, k, "-fact", {"CM": 1.0, "CV": 0.25, "CV AZOTEA": 0.25}[lc])')
    txt = txt.replace('if tp == "COL": ops.eleLoad("-ele", e, "-type", "-beamUniform", 0.0, 0.0, -w)',
                      'if tp == "COL": ops.eleLoad("-ele", *SUBE[e], "-type", "-beamUniform", 0.0, 0.0, -w)')
    txt = txt.replace('else: ops.eleLoad("-ele", e, "-type", "-beamUniform", -w, 0.0)',
                      'else: ops.eleLoad("-ele", *SUBE[e], "-type", "-beamUniform", -w, 0.0)')
    assert "_CTX[0] = ('COL'" in txt and "_CTX[0] = ('VIGA'" in txt and "SUELO_RES" in txt and "*SUBE[e]" in txt
    ns = {"__name__": "modelo_nl", "BASE": base, "FACTOR_K": factor_k, "SUELO_ISE": suelo or P2.SUELO}
    exec(compile(txt, f"Modulo2A_{n_niv}N_nolineal", "exec"), ns)
    ns["n_niv"] = n_niv
    return ns

# ------------------------------------------------------------------ análisis
def gravedad(M, n=10):
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-8, 50); ops.algorithm("Newton"); ops.integrator("LoadControl", 1 / n)
    ops.analysis("Static"); ok = ops.analyze(n); ops.loadConst("-time", 0.0); ops.wipeAnalysis()
    return ok == 0

def modal(M, nm=9):
    """Modos con la rigidez tangente actual condensada a los 3 GDL de cada diafragma (las masas solo están en los maestros)."""
    maes = [M["MAESTRO"][p] for p in M["NIV"][1:]]
    ops.wipeAnalysis(); ops.constraints("Transformation"); ops.numberer("Plain"); ops.system("FullGeneral")
    ops.test("NormDispIncr", 1e-8, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 0.0); ops.analysis("Static")
    ops.analyze(1)
    n = ops.systemSize(); K = np.array(ops.printA("-ret")).reshape(n, n)
    mdof = []; mvec = []
    for m in maes:
        eq = ops.nodeDOFs(m)
        for d in (1, 2, 6):
            mdof.append(eq[d - 1]); mvec.append(ops.nodeMass(m, d))
    ops.wipeAnalysis()
    mdof = np.array(mdof); s_ = np.setdiff1d(np.arange(n), mdof)
    Kc = K[np.ix_(mdof, mdof)] - K[np.ix_(mdof, s_)] @ np.linalg.solve(K[np.ix_(s_, s_)], K[np.ix_(s_, mdof)])
    Kc = 0.5 * (Kc + Kc.T); Mi = np.diag(1 / np.sqrt(mvec))
    lam, V = np.linalg.eigh(Mi @ Kc @ Mi); V = Mi @ V
    T = list(2 * math.pi / np.sqrt(lam))
    mx = np.array(mvec[0::3]); ip = np.array(mvec[2::3]); part = []
    for k in range(len(lam)):
        ph = V[:, k].reshape(-1, 3)
        mm = (mx * ph[:, 0] ** 2 + mx * ph[:, 1] ** 2 + ip * ph[:, 2] ** 2).sum()
        gx, gy = (mx * ph[:, 0]).sum(), (mx * ph[:, 1]).sum()
        part.append((gx ** 2 / mm / mx.sum(), gy ** 2 / mm / mx.sum(), ph))
    M["T"] = T; M["part"] = part; M["Kc"] = Kc
    return T

def cortante_basal(M, d):
    ops.reactions()
    if M["BASE"] == "rigida":
        return -sum(ops.nodeReaction(M["NUDO"][(p, "Base")], d) for p in M["APOYOS"] if (p, "Base") in M["NUDO"])
    return -sum(ops.nodeReaction(700000 + M["NUDO"][(p, "Base")], d) for p in M["APOYOS"] if (p, "Base") in M["NUDO"])

def pushover(M, direccion="Y", patron="modal", deriva_techo=0.04, du=0.003, es_lim=0.05):
    d = 1 if direccion == "X" else 2
    NIV = M["NIV"]; maes = [M["MAESTRO"][p] for p in NIV[1:]]
    k = int(np.argmax([p[d - 1] for p in M["part"]])); ph = M["part"][k][2]
    sgn = np.sign(ph[-1, d - 1]) or 1.0
    m = np.array([ops.nodeMass(mm, d) for mm in maes])
    f = m * (sgn * ph[:, d - 1] if patron == "modal" else 1.0); f = f / f.sum()
    ops.timeSeries("Linear", 50); ops.pattern("Plain", 50, 50)
    for mm, fi in zip(maes, f):
        carga = [0.0] * 6; carga[d - 1] = fi; ops.load(mm, *carga)
    ctrl = maes[-1]; H = M["Z"][NIV[-1]]; dmax = deriva_techo * H
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    TOL = 1e-5
    ops.test("NormDispIncr", TOL, 60); ops.algorithm("Newton")
    ops.integrator("DisplacementControl", ctrl, d, du); ops.analysis("Static")
    u_ult = None; gob = []
    curva = [(0.0, 0.0)]; der = []; deform = [(0.0, 0.0)]; rot = []
    VIG = M["VIGILAR"]; MON = M["_SEC"].monitor
    while ops.nodeDisp(ctrl, d) < dmax:
        ok = ops.analyze(1)
        if ok != 0:
            for fac in (5, 20):
                for alg, arg in (("ModifiedNewton", ["-initial"]), ("NewtonLineSearch", ["-type", "Bisection"]), ("KrylovNewton", [])):
                    ops.algorithm(alg, *arg); ops.test("NormDispIncr", TOL if fac == 5 else 10 * TOL, 200)
                    ops.integrator("DisplacementControl", ctrl, d, du / fac); ok = 0
                    for _ in range(fac):
                        ok = ops.analyze(1)
                        if ok != 0: break
                    if ok == 0: break
                if ok == 0: break
            ops.algorithm("Newton"); ops.test("NormDispIncr", TOL, 60); ops.integrator("DisplacementControl", ctrl, d, du)
        if ok != 0: break
        V = cortante_basal(M, d); u = ops.nodeDisp(ctrl, d); curva.append((u, V))
        # derivas en el centro de masa y en las esquinas (máximo por entrepiso, de los nudos de columnas)
        der.append(_derivas(M, d))
        es = ec = 0.0; eg = None
        for e_, ip, s in VIG:
            mon = MON[s]; df = ops.eleResponse(e_, "section", ip, "deformation")
            e0, kz, ky = df[0], df[1], df[2]
            eb = e0 - mon["bars"][:, 0] * kz + mon["bars"][:, 1] * ky
            ecc = e0 - mon["core"][:, 0] * kz + mon["core"][:, 1] * ky
            r_ = -ecc.min() / mon["ecu"]
            if r_ > ec: ec = r_; eg = e_
            es = max(es, eb.max())
        deform.append((es, ec)); gob.append(eg)
        if u_ult is None and (ec >= 1.0 or es >= es_lim): u_ult = u
        if u_ult is not None and u >= 1.3 * u_ult: break
        rot.append(ops.nodeDisp(ctrl, 6))
        if len(curva) > 20 and V < 0.6 * max(v for _, v in curva): break
    M["deform"] = np.array(deform); M["rot"] = np.array(rot); M["gob"] = gob
    return np.array(curva), np.array(der)

def _derivas(M, d):
    NIV = M["NIV"]; Z = M["Z"]; out = []
    cols = {}
    for (p, piso), n in M["NUDO"].items():
        if "~" in p or p not in M["PUNTOS"]: continue
        cols.setdefault(p, {})[piso] = n
    for i in range(1, len(NIV)):
        dr = 0.0
        for p, niv in cols.items():
            if NIV[i] in niv and NIV[i - 1] in niv:
                dr = max(dr, abs(ops.nodeDisp(niv[NIV[i]], d) - ops.nodeDisp(niv[NIV[i - 1]], d)) / (Z[NIV[i]] - Z[NIV[i - 1]]))
        out.append(dr)
    return out
