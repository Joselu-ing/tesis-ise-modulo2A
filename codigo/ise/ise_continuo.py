# -*- coding: utf-8 -*-
"""
INTERACCIÓN SUELO–ESTRUCTURA POR EL MÉTODO DIRECTO: el suelo como MEDIO CONTINUO (OpenSees, 2D).

Modelo:
  - Estrato de suelo residual de toba (SM, EMS) de H = 30 m sobre roca elástica (semiespacio).
    Vs0 = 196 m/s, γ = 1.65 tf/m³, ν = 0.30; módulo compatible con la deformación G = 0.8 G0 (lineal equivalente),
    amortiguamiento del suelo ξs = 3 %. Con H = 30 m el periodo del estrato es Ts = 4H/Vs ≈ 0.6 s = Tp del perfil S2.
  - Malla de elementos cuadriláteros de deformación plana (quad PlaneStrain, ElasticIsotropic), refinada bajo el
    edificio (0.25 m) y gradual hacia los bordes (≤ 2–4 m, ≥ 8 elementos por longitud de onda hasta 10 Hz).
  - Borde inferior: base flexible de Lysmer y Kuhlemeyer (amortiguadores ρr·Vs,r·A y ρr·Vp,r·A) con la señal de
    entrada como fuerza F = ρr·Vs,r·A·v_aflorante(t) (Joyner y Chen, 1975): la roca absorbe las ondas que bajan.
  - Bordes laterales periódicos (nudos izquierdo y derecho atados): columna de campo libre para ondas S verticales.
  - Zapatas rígidas a Df = 2.40 m; excavación sin relleno colaborante (sin contacto lateral, d = 0, igual que en los
    resortes); pedestal rígido de la zapata al arranque de la columna.
  - En 2D cada fila de zapatas (misma coordenada en la dirección de análisis) es una zapata corrida; el espesor de
    la rebanada de suelo (espesor equivalente t_eq) se calibra para que la rigidez vertical del grupo de zapatas
    iguale a la de las fórmulas 3D (Pais y Kausel / Gazetas) usadas en el modelo de resortes.
  - Estructura: los pórticos 2D acoplados por diafragma de edificio2d (fibras, acero del expediente).
Unidades: tf, m, s.
"""
import math, json, os
import numpy as np
import openseespy.opensees as ops
import edificio2d as E
import pushover2d as P2

g = 9.80665
AQUI = os.path.dirname(os.path.abspath(__file__))

# ------------------------------------------------------------------ propiedades
SUELO_C = dict(Vs0=196.0, gamma=1.65, nu=0.30, G_G0=0.80, xi=0.03, H=30.0, Df=2.40,
               Vs_r=760.0, gamma_r=2.20, nu_r=0.25, hz=0.60)

def props(s=SUELO_C):
    rho = s["gamma"] / g; G0 = rho * s["Vs0"] ** 2; G = s["G_G0"] * G0
    Vs = math.sqrt(G / rho); Ey = 2 * G * (1 + s["nu"])
    Vp = Vs * math.sqrt(2 * (1 - s["nu"]) / (1 - 2 * s["nu"]))
    rho_r = s["gamma_r"] / g; Vp_r = s["Vs_r"] * math.sqrt(2 * (1 - s["nu_r"]) / (1 - 2 * s["nu_r"]))
    Ts = 4 * s["H"] / Vs
    return dict(rho=rho, G0=G0, G=G, Vs=Vs, E=Ey, Vp=Vp, rho_r=rho_r, Vp_r=Vp_r, Ts=Ts,
                imp=rho * Vs / (rho_r * s["Vs_r"]))

PUNTOS = {"1": (4.2, 11.2), "2": (8.4, 11.2), "3": (12.6, 11.2), "4": (16.8, 11.2), "5": (4.2, 3.0), "6": (8.4, 3.0),
          "7": (12.6, 3.0), "8": (16.8, 3.0), "9": (0.0, 11.2), "10": (21.0, 11.2), "11": (0.0, 3.0), "12": (21.0, 3.0),
          "13": (0.0, 7.1), "14": (8.4, 7.1), "15": (21.0, 7.1), "16": (23.0, 3.0)}

def filas_zapatas(dir_p):
    """Filas de zapatas en la dirección de análisis: coordenada s, ancho en el plano B, suma de anchos fuera del plano."""
    filas = {}
    for p, (x, y) in PUNTOS.items():
        s = y if dir_p == "Y" else x
        Bx, By = P2.zapata_de(p)
        B_pl, B_fp = (By, Bx) if dir_p == "Y" else (Bx, By)
        f = filas.setdefault(round(s, 3), dict(s=s, puntos=[], B=[], Bfp=[]))
        f["puntos"].append(p); f["B"].append(B_pl); f["Bfp"].append(B_fp)
    out = []
    for s in sorted(filas):
        f = filas[s]
        out.append(dict(s=f["s"], puntos=f["puntos"], B=round(float(np.mean(f["B"])), 3), Bfp=float(sum(f["Bfp"])),
                        Bmax=max(f["B"])))
    return out

# ------------------------------------------------------------------ malla
def _relleno(a, b, h_a, h_b):
    """puntos entre a y b (excluidos) con tamaño que pasa de h_a a h_b"""
    L = b - a
    if L <= max(h_a, h_b) * 1.05: return []
    n = max(1, int(round(L / (0.5 * (h_a + h_b)))))
    t = np.linspace(0, 1, n + 1)[1:-1]
    # distribución geométrica suave
    if abs(h_b - h_a) > 1e-9:
        r = h_b / h_a; t = (r ** t - 1) / (r - 1)
    return list(a + L * t)

def malla(filas, s=SUELO_C, h_min=0.25, h_max=4.0, ancho=75.0, crec=1.18):
    s_min = min(f["s"] - f["Bmax"] / 2 for f in filas) - 1.0
    s_max = max(f["s"] + f["Bmax"] / 2 for f in filas) + 1.0
    # zona refinada
    claves = {round(s_min, 4), round(s_max, 4)}
    for f in filas:
        for c in (f["s"] - f["B"] / 2, f["s"], f["s"] + f["B"] / 2): claves.add(round(c, 4))
    claves = sorted(claves); xs = [claves[0]]
    for a, b in zip(claves[:-1], claves[1:]):
        n = max(1, int(math.ceil((b - a) / h_min - 1e-9))); xs += list(np.linspace(a, b, n + 1)[1:])
    # crecimiento hacia los bordes
    izq, h = [], h_min; x = s_min
    while x > s_min - ancho:
        h = min(h * crec, h_max); x -= h; izq.append(x)
    der, h = [], h_min; x = s_max
    while x < s_max + ancho:
        h = min(h * crec, h_max); x += h; der.append(x)
    xs = sorted(izq) + xs + der
    # profundidad
    Df, H = s["Df"], s["H"]
    zs = list(-np.linspace(0, Df, int(math.ceil(Df / h_min)) + 1))
    z, h = -Df, h_min
    while z > -H + 1e-9:
        h = min(h * 1.12, 2.0); z = max(z - h, -H)
        if z - (-H) < 0.5 * h and z > -H: z = -H
        zs.append(z)
    zs = sorted(set(round(v, 4) for v in zs), reverse=True)
    return np.array(xs), np.array(zs)

# ------------------------------------------------------------------ construcción del suelo
TAG_S = 1_000_000

def ntag(i, j, nz): return TAG_S + i * nz + j

def suelo(filas, t, s=SUELO_C, con_masa=True, base_flexible=True, xs=None, zs=None):
    """Crea nudos (2 GDL), elementos y bordes del suelo. Devuelve el diccionario de la malla."""
    P = props(s)
    if xs is None: xs, zs = malla(filas, s)
    nx, nz = len(xs), len(zs)
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, x in enumerate(xs):
        for j, z in enumerate(zs):
            ops.node(ntag(i, j, nz), float(x), float(z))
    ops.nDMaterial("ElasticIsotropic", 9_000_001, P["E"], s["nu"], 0.0)
    rho = P["rho"] if con_masa else 0.0
    Df = s["Df"]
    def en_excavacion(xc, zc):
        return zc > -Df and any(abs(xc - f["s"]) < f["B"] / 2 for f in filas)
    eles, quads = [], {}
    e = 2_000_000
    for i in range(nx - 1):
        for j in range(nz - 1):
            xc = 0.5 * (xs[i] + xs[i + 1]); zc = 0.5 * (zs[j] + zs[j + 1])
            if en_excavacion(xc, zc): continue
            n1, n2, n3, n4 = ntag(i, j + 1, nz), ntag(i + 1, j + 1, nz), ntag(i + 1, j, nz), ntag(i, j, nz)
            e += 1
            ops.element("quad", e, n1, n2, n3, n4, t, "PlaneStrain", 9_000_001, 0.0, rho, 0.0, 0.0)
            eles.append(e); quads[e] = (i, j)
    # nudos sin elementos (dentro de la excavación): se fijan para no dejar GDL libres
    usados = set()
    for (i, j) in quads.values():
        usados.update([(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)])
    for i in range(nx):
        for j in range(nz):
            if (i, j) not in usados: ops.fix(ntag(i, j, nz), 1, 1)
    # bordes laterales periódicos
    for j in range(nz):
        ops.equalDOF(ntag(0, j, nz), ntag(nx - 1, j, nz), 1, 2)
    # base
    jb = nz - 1; base = []
    for i in range(nx):
        trib = 0.5 * ((xs[i] - xs[i - 1]) if i > 0 else 0.0) + 0.5 * ((xs[i + 1] - xs[i]) if i < nx - 1 else 0.0)
        if i in (0, nx - 1): trib = 0.5 * (xs[1] - xs[0]) + 0.5 * (xs[-1] - xs[-2])   # nudo periódico
        A = trib * t; n = ntag(i, jb, nz)
        if i == nx - 1: continue                       # atado al nudo izquierdo
        if base_flexible:
            na = 3_000_000 + i; ops.node(na, float(xs[i]), float(zs[jb])); ops.fix(na, 1, 1)
            # amortiguadores (área tributaria A): matTag con coeficiente por unidad de área -> escalado por A
            mh = 9_100_000 + 2 * i; mv = mh + 1
            ops.uniaxialMaterial("Viscous", mh, P["rho_r"] * s["Vs_r"] * A, 1.0)
            ops.uniaxialMaterial("Viscous", mv, P["rho_r"] * P["Vp_r"] * A, 1.0)
            ops.element("zeroLength", 3_000_000 + i, na, n, "-mat", mh, mv, "-dir", 1, 2)
        ops.fix(n, 1, 1)          # empotrada para los análisis estáticos; liberar_base() la cambia por amortiguadores
        base.append((n, A))
    return dict(xs=xs, zs=zs, nx=nx, nz=nz, eles=eles, quads=quads, base=base, t=t, P=P, filas=filas)

def zapatas(M, filas, s=SUELO_C, rigido=2e8):
    """Zapata rígida por fila (nudos de 3 GDL atados a la base del suelo) y pedestal rígido hasta z = 0."""
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    xs, zs, nz = M["xs"], M["zs"], M["nz"]
    jD = int(np.argmin(abs(zs + s["Df"])))
    if "tt_rig" not in M:
        M["tt_rig"] = 930001; ops.geomTransf("Linear", M["tt_rig"])
    out = []; e = 4_000_000; nn = 5_000_000
    for k, f in enumerate(filas):
        cols = [i for i, x in enumerate(xs) if f["s"] - f["B"] / 2 - 1e-6 <= x <= f["s"] + f["B"] / 2 + 1e-6]
        copias = []
        for i in cols:
            nn += 1; ops.node(nn, float(xs[i]), float(zs[jD])); ops.equalDOF(ntag(i, jD, nz), nn, 1, 2); copias.append((i, nn))
        for (ia, na), (ib, nb) in zip(copias[:-1], copias[1:]):
            e += 1; ops.element("elasticBeamColumn", e, na, nb, 1.0, rigido, 1.0, M["tt_rig"])
        ic = int(np.argmin([abs(xs[i] - f["s"]) for i, _ in copias])); F = copias[ic][1]
        nn += 1; Ptop = nn; ops.node(Ptop, float(f["s"]), 0.0)
        e += 1; ops.element("elasticBeamColumn", e, F, Ptop, 1.0, rigido, 1.0, M["tt_rig"])
        out.append(dict(fila=f, F=F, P=Ptop, copias=copias))
    M["zap"] = out
    return out

def liberar_base(M, pat=8800, ts=8800):
    """Pasa la base de empotrada a amortiguadores de Lysmer conservando el equilibrio de gravedad:
    las reacciones de la etapa estática se aplican como cargas nodales constantes."""
    ops.reactions()
    R = {n: ops.nodeReaction(n) for n, _ in M["base"]}
    ops.timeSeries("Constant", ts); ops.pattern("Plain", pat, ts)
    for n, _ in M["base"]:
        ops.remove("sp", n, 1); ops.remove("sp", n, 2)
        ops.load(n, -R[n][0], -R[n][1])
    M["R_base"] = R

# ------------------------------------------------------------------ calibración del espesor equivalente
def kv_3d(fila, dir_p="Y"):
    return sum(P2.resortes_zapata(*P2.zapata_de(p), dir_p)["kv"] for p in fila["puntos"])

def rigideces_fe(filas, t=1.0, s=SUELO_C):
    """Rigidez estática (t = 1 m) vertical, horizontal y de giro de cada zapata corrida en la malla."""
    res = []
    for k, f in enumerate(filas):
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 2)
        M = suelo(filas, t, s, con_masa=False, base_flexible=False)
        Z = zapatas(M, filas, s)
        r = {}
        for nombre, carga in (("kv", (0.0, -1.0, 0.0)), ("kh", (1.0, 0.0, 0.0)), ("kr", (0.0, 0.0, 1.0))):
            ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1); ops.load(Z[k]["F"], *carga)
            ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
            ops.test("NormDispIncr", 1e-10, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0)
            ops.analysis("Static"); ops.analyze(1)
            u = ops.nodeDisp(Z[k]["F"])
            r[nombre] = 1.0 / abs(u[1] if nombre == "kv" else u[0] if nombre == "kh" else u[2])
            ops.remove("loadPattern", 1); ops.remove("timeSeries", 1); ops.wipeAnalysis(); ops.setTime(0.0)
            ops.reset()
        res.append(r)
    return res

def calibrar(dir_p="Y", s=SUELO_C):
    filas = filas_zapatas(dir_p)
    fe = rigideces_fe(filas, 1.0, s)
    obj = [kv_3d(f, dir_p) for f in filas]
    t_eq = sum(obj) / sum(r["kv"] for r in fe)
    # rigideces horizontales y de giro 3D por fila
    kh3 = [sum(P2.resortes_zapata(*P2.zapata_de(p), dir_p)["kh"] for p in f["puntos"]) for f in filas]
    kr3 = [sum(P2.resortes_zapata(*P2.zapata_de(p), dir_p)["kr"] for p in f["puntos"]) for f in filas]
    out = dict(dir=dir_p, t_eq=t_eq, filas=[dict(s=f["s"], B=f["B"], Bfp=f["Bfp"], puntos=f["puntos"],
               kv3=o, kv_fe=t_eq * r["kv"], kh3=a, kh_fe=t_eq * r["kh"], kr3=b, kr_fe=t_eq * r["kr"])
               for f, o, r, a, b in zip(filas, obj, fe, kh3, kr3)])
    json.dump(out, open(os.path.join(AQUI, f"ise_calibracion_{dir_p}.json"), "w"), indent=1)
    return out

# ------------------------------------------------------------------ modelo completo suelo + estructura
def modelo_continuo(n_niv, dir_p="Y", t_eq=None, con_masa=True, base_flexible=True, s=SUELO_C, tipo="fibras"):
    """Pórticos 2D (corrección axial del modelo empotrado) sobre el medio continuo. Deja aplicada la gravedad."""
    if t_eq is None:
        f = os.path.join(AQUI, f"ise_calibracion_{dir_p}.json")
        t_eq = json.load(open(f))["t_eq"] if os.path.exists(f) else calibrar(dir_p, s)["t_eq"]
    ref = E.modelo(n_niv, dir_p, "rigida", tipo=tipo)          # correcciones axiales con base empotrada
    corr = ref["corr"]
    info = E.construir(n_niv, dir_p, "rigida", _corr=corr, modelo=tipo)
    filas = filas_zapatas(dir_p)
    # liberar los empotramientos de la base
    for (n, _) in info["bases"]:
        for d in (1, 2, 3): ops.remove("sp", n, d)
    M = suelo(filas, t_eq, s, con_masa=con_masa, base_flexible=base_flexible)
    Z = zapatas(M, filas, s)
    # cada base de columna se une al pedestal de su fila (los pórticos están desplazados solo para dibujar)
    x0s = dict(info["marcos"])
    eje_de_x0 = {x0: eje for eje, x0 in info["marcos"]}
    for (n, _) in info["bases"]:
        x = info["XZ"][n][0]
        x0 = max(v for v in x0s.values() if v <= x + 1e-6); s_loc = x - x0
        k = int(np.argmin([abs(z["fila"]["s"] - s_loc) for z in Z]))
        ops.equalDOF(Z[k]["P"], n, 1, 2, 3)
        Z[k].setdefault("bases", []).append(n)
    # masa y peso de zapatas
    for z in Z:
        Wz = sum(P2.zapata_de(p)[0] * P2.zapata_de(p)[1] * s["hz"] * 2.4 for p in z["fila"]["puntos"])
        z["Wz"] = Wz
        if con_masa: ops.mass(z["F"], Wz / g, Wz / g, 1e-6)
    info.update(M=M, ZAP=Z, t_eq=t_eq, base="continuo", filas=filas, corr=corr)
    # gravedad (estructura + zapatas; el suelo no tiene peso propio: interesa el incremento de esfuerzos)
    E.cargas_gravedad(info)
    for z in Z: ops.load(z["F"], 0.0, -z["Wz"], 0.0)
    ok = E._analisis_gravedad()
    info["grav_ok"] = ok
    return info

# ------------------------------------------------------------------ columna de campo libre (1D)
def columna_1D(s=SUELO_C, dz=None):
    """Una columna de elementos con bordes periódicos: respuesta de campo libre del estrato."""
    ops.wipe()
    fila = [dict(s=0.0, B=0.5, Bmax=0.5, puntos=[], Bfp=0.0)]
    _, zs = malla(fila, s)
    xs = np.array([0.0, 1.0])
    M = suelo([dict(s=-99.0, B=0.0, Bmax=0.0)], 1.0, s, con_masa=True, base_flexible=True, xs=xs, zs=zs)
    return M

# ------------------------------------------------------------------ periodo por flexibilidad (suelo sin masa = base flexible estática)
def modal_flex(info, P=1.0, inicial=False):
    """Matriz de flexibilidad lateral en los nudos maestros (cargas unitarias con la rigidez tangente tras la
    gravedad) -> condensación estática exacta -> periodos con las masas de piso. Sirve para cualquier base."""
    maes = [info["MAE"][p] for p in info["NIV"][1:]]
    n = len(maes); Fm = np.zeros((n, n))
    for k, m in enumerate(maes):
        u0 = np.array([ops.nodeDisp(q, 1) for q in maes])
        for sgn in (1.0, -1.0):
            ops.timeSeries("Constant", 7700); ops.pattern("Plain", 7700, 7700); ops.load(m, sgn * P, 0.0, 0.0)
            ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
            ops.test("NormDispIncr", 1e-10, 20)
            if inicial: ops.algorithm("Linear", "-initial")
            else: ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            if ops.analyze(1) != 0:                      # reintento con tolerancia menos estricta (no cambia los casos que convergen)
                ops.test("NormDispIncr", 1e-8, 100); ops.analyze(1)
            if sgn > 0: Fm[:, k] = (np.array([ops.nodeDisp(q, 1) for q in maes]) - u0) / P
            ops.remove("loadPattern", 7700); ops.remove("timeSeries", 7700)
            # vuelve al estado de gravedad: la carga se retira en el segundo paso (sgn = -1 sin patrón activo)
            if sgn > 0:
                ops.wipeAnalysis(); ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
                ops.test("NormDispIncr", 1e-10, 20); ops.algorithm("Newton"); ops.integrator("LoadControl", 0.0)
                ops.analysis("Static")
                if ops.analyze(1) != 0: ops.test("NormDispIncr", 1e-8, 100); ops.analyze(1)
                ops.wipeAnalysis()
                break
        ops.wipeAnalysis(); ops.setTime(0.0)
    K = np.linalg.inv(0.5 * (Fm + Fm.T)); mv = np.array([ops.nodeMass(m, 1) for m in maes])
    Mi = np.diag(1 / np.sqrt(mv)); lam, V = np.linalg.eigh(Mi @ K @ Mi); V = Mi @ V
    T = 2 * math.pi / np.sqrt(lam); phi = V[:, 0] / V[-1, 0]
    PF = (mv * phi).sum() / (mv * phi ** 2).sum(); alfa = (mv * phi).sum() ** 2 / (mv.sum() * (mv * phi ** 2).sum())
    info.update(T=T.tolist(), phi=phi.tolist(), PF=PF, alfa=alfa, m=mv.tolist(), Kc=K.tolist())
    return T

def rigideces_grupo(filas, t, s=SUELO_C):
    """Rigidez efectiva de cada fila cuando TODAS las filas se cargan a la vez (efecto de grupo a través del
    medio continuo): carga unitaria simultánea vertical, horizontal o momento en todas las zapatas."""
    ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 2)
    M = suelo(filas, t, s, con_masa=False, base_flexible=False); Z = zapatas(M, filas, s)
    out = []
    for nombre, carga, dof in (("kv", (0.0, -1.0, 0.0), 1), ("kh", (1.0, 0.0, 0.0), 0), ("kr", (0.0, 0.0, 1.0), 2)):
        ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1)
        for z in Z: ops.load(z["F"], *carga)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
        ops.test("NormDispIncr", 1e-10, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0)
        ops.analysis("Static"); ops.analyze(1)
        out.append([1.0 / abs(ops.nodeDisp(z["F"])[dof]) for z in Z])
        ops.remove("loadPattern", 1); ops.remove("timeSeries", 1); ops.wipeAnalysis(); ops.reset()
    return [dict(kv=a, kh=b, kr=c) for a, b, c in zip(*out)]
