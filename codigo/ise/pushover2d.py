# -*- coding: utf-8 -*-
"""
Pushover 2D (OpenSeesPy) de un pórtico del Módulo 2A con base rígida o con interacción suelo-estructura (ISE).

- Geometría, secciones, losas y cargas: los mismos datos (Parte A) de los modelos autónomos validados contra ETABS
  (Modulo2A_2N_autonomo.py / Modulo2A_3N_autonomo.py). Unidades: tf, m, s.
- Elementos: forceBeamColumn con secciones de fibras (concreto de Mander confinado y no confinado, acero Steel02)
  agregadas con la rigidez de cortante elástica (G·As), igual que el modelo Timoshenko validado. Zonas rígidas con jntOffset.
- ISE: resortes lineales por zapata (horizontal, vertical y de cabeceo) con las fórmulas de la ASCE 41 (Figura 8-2,
  Pais y Kausel 1988), módulo de corte efectivo G = (G/G0)·γ·Vs²/g y corrección por profundidad de desplante.
- Armado: cuadros de columnas y vigas de los planos de estructuras (ESTRUCTURAS-02-02 a 02-06). [S] = supuesto.
"""
import math, re, os
import numpy as np
import openseespy.opensees as ops

g = 9.80665
_LOCAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "opensees")
RUTA_MODELOS = os.environ.get("RUTA_MODELOS", _LOCAL if os.path.isdir(_LOCAL) else "../ise/opensees")

# ------------------------------------------------------------------ 0. Parámetros de materiales y suelo
MAT = dict(
    fc=210.0, fy=4200.0,              # nominales (kg/cm²)
    k_fc=1.50, k_fy=1.25,             # factores de resistencia esperada (ASCE 41-17, Tabla 10-1)
    fyh=4200.0, s_estribo=0.125, d_estribo=0.71e-4,   # estribos Ø3/8" @ 12.5 cm en zona de confinamiento
    recub_col=0.04, recub_viga=0.04,
)
BARRA = {"3/8": 0.71e-4, "1/2": 1.29e-4, "5/8": 2.00e-4, "3/4": 2.84e-4}

def As_txt(txt):
    """'6Ø3/4+11Ø5/8' -> (área total m², número de barras)."""
    A = n = 0
    for k, d in re.findall(r"(\d+)\s*Ø\s*(\d/\d)", txt):
        A += int(k) * BARRA[d]; n += int(k)
    return A, n

# Cuadro de columnas (ESTRUCTURAS-02-02). Nivel 3 (añadido) = nivel 2 [S]
ARMADO_COL = {
    "CL": {1: "10Ø3/4+16Ø5/8", 2: "8Ø3/4+10Ø5/8", 3: "8Ø3/4+10Ø5/8"},     # C-1 (L)
    "CT": {1: "6Ø3/4+11Ø5/8", 2: "6Ø3/4+11Ø5/8", 3: "6Ø3/4+11Ø5/8"},      # C-2 (T)
    "CR": {1: "4Ø3/4+12Ø5/8", 2: "4Ø3/4+8Ø5/8", 3: "4Ø3/4+8Ø5/8"},        # C-3 (rectangular)
}
# Vigas (ESTRUCTURAS-02-03 a 02-06): (superior en apoyo, inferior en apoyo, superior al centro, inferior al centro)
ARMADO_VIGA = {
    "Y_ACF": ("3Ø5/8+1Ø3/4", "3Ø3/4", "3Ø5/8", "3Ø3/4"),            # V-102/104 (ejes A, C, F), 30x60
    "Y_BDE": ("2Ø3/4+3Ø5/8", "3Ø5/8", "3Ø5/8", "5Ø5/8"),            # V-103 (ejes B, D, E), 30x60
    "X":     ("3Ø5/8+2Ø1/2", "3Ø5/8", "3Ø5/8", "3Ø5/8"),            # V-100/101 (ejes 1 y 3), 30x50
}

SUELO = dict(Vs0=196.0, gamma=1.65,   # γ natural del EMS (corte directo Ca-01, densidad húmeda inicial; capacidad portante)
             nu=0.30, G_G0=0.80, Df=2.40, d_lateral=0.0)
# Zapatas (ESTRUCTURAS-02-01): (Bx, By) en m, por punto del modelo
ZAPATA_TIPO = {"Z-1": (1.90, 1.60), "Z-2": (1.60, 1.30), "Z-3": (1.40, 1.20)}
ZAPATA_EN = {"11": "Z-1", "5": "Z-1", "6": "Z-1", "7": "Z-1", "8": "Z-1", "12": "Z-1", "16": "Z-1G",
             "13": "Z-2", "14": "Z-2", "15": "Z-2", "1": "Z-2", "3": "Z-2", "4": "Z-2",
             "9": "Z-3", "2": "Z-3", "10": "Z-3"}

# ------------------------------------------------------------------ 1. Datos del modelo validado (Parte A)
def datos(n_niv):
    ruta = os.path.join(RUTA_MODELOS, f"Modulo2A_{n_niv}N_autonomo.py")
    txt = open(ruta, encoding="utf-8").read()
    a = txt.index("#  A. DATOS DE ENTRADA"); b = txt.index("# ---------- B2.")
    ns = {}
    exec(txt[a:b], ns)            # Parte A + funciones de propiedades (B1), sin crear el modelo
    # Ec con la resistencia esperada f'ce = k_fc f'c (ASCE 41-23: EcE evaluado con propiedades esperadas)
    ns["Ec"] = 15000 * math.sqrt(ns["FC"] * MAT["k_fc"]) * 10; ns["Gc"] = ns["Ec"] / (2 * (1 + ns["NU"]))
    return ns

# ------------------------------------------------------------------ 2. Resortes de cimentación (ASCE 41, Fig. 8-2)
def resortes_zapata(Bx, By, direccion, s=SUELO):
    """Rigidez horizontal (en la dirección del pórtico), vertical y de cabeceo (giro en el plano del pórtico).
    ASCE 41-17, Figura 8-2 (Pais y Kausel, 1988), con B y L = dimensiones COMPLETAS de la zapata (L >= B),
    eje x a lo largo de L. Corrección por profundidad de desplante D sin contacto lateral (d = 0)."""
    G0 = s["gamma"] / g * s["Vs0"] ** 2; G = s["G_G0"] * G0; nu = s["nu"]
    L, B = max(Bx, By), min(Bx, By); r = L / B
    Kz = G * B / (1 - nu) * (1.55 * r ** 0.75 + 0.8)
    Kx = G * B / (2 - nu) * (3.4 * r ** 0.65 + 1.2)                 # traslación a lo largo de L
    Ky = G * B / (2 - nu) * (3.4 * r ** 0.65 + 0.4 * r + 0.8)       # traslación a lo largo de B
    Kxx = G * B ** 3 / (1 - nu) * (0.4 * r + 0.1)                   # giro alrededor del eje x (largo)
    Kyy = G * B ** 3 / (1 - nu) * (0.47 * r ** 2.4 + 0.034)          # giro alrededor del eje y (corto)
    D = s["Df"]
    bz = 1 + 1 / 21 * D / B * (2 + 2.6 * B / L)
    bh = 1 + 0.21 * math.sqrt(D / B)
    largo_en_dir = (Bx >= By) if direccion == "X" else (By > Bx)    # ¿el lado largo va en la dirección del pórtico?
    d = s.get("d_lateral", 0.0)
    if d > 0:          # contacto lateral en una altura d (ASCE 41-23, Fig. 8-2)
        h = D - d / 2
        bx2 = 1 + 1.6 * (h * d * (B + L) / (B * L ** 2)) ** 0.4
        by2 = 1 + 1.6 * (h * d * (B + L) / (L * B ** 2)) ** 0.4
        bz2 = 1 + 0.32 * (d * (B + L) / (B * L)) ** (2 / 3)
        bxx = 1 + 2.5 * d / B * (1 + 2 * d / B * (d / D) ** -0.2 * math.sqrt(B / L))
        byy = 1 + 1.4 * (d / L) ** 0.6 * (1.5 + 3.7 * (d / L) ** 1.9 * (d / D) ** -0.6)
    else:
        bx2 = by2 = bz2 = bxx = byy = 1.0
    if largo_en_dir:   # empuje a lo largo de L; giro alrededor del eje corto (y)
        kh, kr = Kx * bh * bx2, Kyy * byy
    else:              # empuje a lo largo de B; giro alrededor del eje largo (x)
        kh, kr = Ky * bh * by2, Kxx * bxx
    bz = bz * bz2
    return dict(kh=kh, kv=Kz * bz, kr=kr, G=G, G0=G0, Kz_sur=Kz, beta_z=bz, beta_h=bh)

def zapata_de(punto):
    t = ZAPATA_EN[punto]
    if t == "Z-1G": return (1.60, 1.90)
    return ZAPATA_TIPO[t]

# ------------------------------------------------------------------ 3. Materiales
def mander(fco, fyh, rho_x, rho_y, ke=0.75, eco=0.002):
    flx, fly = ke * rho_x * fyh, ke * rho_y * fyh; fl = (flx + fly) / 2
    fcc = fco * (-1.254 + 2.254 * math.sqrt(1 + 7.94 * fl / fco) - 2 * fl / fco)
    ecc = eco * (1 + 5 * (fcc / fco - 1))
    ecu = 0.004 + 1.4 * (rho_x + rho_y) * fyh * 0.09 / fcc
    return fcc, ecc, ecu

class Materiales:
    def __init__(self, Ec):
        m = MAT; self.Ec = Ec
        self.fce = m["fc"] * m["k_fc"] * 10      # kg/cm² -> tf/m²
        self.fye = m["fy"] * m["k_fy"] * 10
        self.Es = 2.0e8 / g                      # 200 GPa en tf/m²
        self.eco = 0.002                         # εco de Mander et al. (1988)
        self.tag = 0; self.cache = {}
    def nuevo(self):
        self.tag += 1; return self.tag
    def no_confinado(self):
        if "nc" not in self.cache:
            # Mander no confinado = curva de Popovics (Concrete04) con εsp = 0.006
            t = self.nuevo(); f = self.fce; ft = 0.1 * f
            ops.uniaxialMaterial("Concrete04", t, -f, -self.eco, -0.006, self.Ec, ft, ft / self.Ec)
            self.cache["nc"] = t
        return self.cache["nc"]
    def confinado(self, bc, dc, s=None):
        """Núcleo rectangular bc x dc con un estribo cerrado (2 ramas por dirección) Ø3/8" @ s (por defecto el de columnas)."""
        m = MAT; s = s or m["s_estribo"]
        key = ("c", round(bc, 3), round(dc, 3), round(s, 3))
        if key not in self.cache:
            Ab = m["d_estribo"]
            rx, ry = 2 * Ab / (s * dc), 2 * Ab / (s * bc)
            fcc, ecc, ecu = mander(self.fce, m["fyh"] * m["k_fy"] * 10, rx, ry, eco=self.eco)
            # Mander confinado: Concrete04 reproduce la misma ecuación de Popovics/Mander, f = fcc·x·r/(r − 1 + x^r)
            t = self.nuevo(); ft = 0.1 * self.fce
            ops.uniaxialMaterial("Concrete04", t, -fcc, -ecc, -1.5 * ecu, self.Ec, ft, ft / self.Ec)
            self.cache[key] = t; self.cache[key + ("prop",)] = (fcc, ecc, ecu)
            self.cache[("c", round(bc, 3), round(dc, 3), "prop")] = (fcc, ecc, ecu)
        return self.cache[key]
    def props(self, bc, dc, s=None):
        s = s or MAT["s_estribo"]; self.confinado(bc, dc, s)
        return self.cache[("c", round(bc, 3), round(dc, 3), round(s, 3), "prop")]
    def acero(self):
        if "s" not in self.cache:
            t = self.nuevo()
            ops.uniaxialMaterial("Steel02", t, self.fye, self.Es, 0.01, 18, 0.925, 0.15)
            self.cache["s"] = t
        return self.cache["s"]
    def elastico(self, k):
        t = self.nuevo(); ops.uniaxialMaterial("Elastic", t, k); return t

# ------------------------------------------------------------------ 4. Secciones de fibras
def _dentro(rects, x, y, tol=1e-9):
    return any(r[0] - tol <= x <= r[2] + tol and r[1] - tol <= y <= r[3] + tol for r in rects)

def _perimetro_barras(rects, c, n):
    """n puntos equiespaciados sobre el contorno del polígono (unión de rectángulos) retranqueado c."""
    # contorno aproximado: puntos del borde del polígono interior a distancia c (muestreo fino)
    pts = []
    xs = sorted({r[0] for r in rects} | {r[2] for r in rects}); ys = sorted({r[1] for r in rects} | {r[3] for r in rects})
    h = 0.005
    X = np.arange(min(xs) + c, max(xs) - c + 1e-9, h); Y = np.arange(min(ys) + c, max(ys) - c + 1e-9, h)
    ok = lambda x, y: all(_dentro(rects, x + dx, y + dy) for dx in (-c, c) for dy in (-c, c))
    borde = []
    for x in X:
        for y in Y:
            if ok(x, y) and not all(ok(x + dx, y + dy) for dx in (-h, h) for dy in (-h, h)):
                borde.append((x, y))
    borde = np.array(borde)
    # ordenar por ángulo alrededor del centroide y tomar n equiespaciados por longitud
    cen = borde.mean(0); ang = np.arctan2(borde[:, 1] - cen[1], borde[:, 0] - cen[0])
    borde = borde[np.argsort(ang)]
    seg = np.r_[0, np.cumsum(np.hypot(*np.diff(np.vstack([borde, borde[:1]]), axis=0).T))]
    Ltot = seg[-1]; obj = np.arange(n) * Ltot / n
    idx = np.searchsorted(seg[:-1], obj, side="right") - 1
    return borde[np.clip(idx, 0, len(borde) - 1)]

def seccion_fibras(mats, tag, rects, eje, As_tot, n_barras, recub, dy=0.02):
    """rects en ejes (2 = X, 3 = Y) del modelo; 'eje' = coordenada de flexión del pórtico (0 -> X, 1 -> Y).
    Filas de fibras de concreto (núcleo y recubrimiento) a lo largo del eje de flexión + barras."""
    otra = 1 - eje
    Atot = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects)
    cu = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[eje] + r[eje + 2]) / 2 for r in rects) / Atot   # centroide (eje del elemento)
    u_min = min(r[eje] for r in rects); u_max = max(r[eje + 2] for r in rects)
    ops.section("Fiber", tag)
    nc = mats.no_confinado(); st = mats.acero()
    us = np.arange(u_min + dy / 2, u_max, dy)
    for u in us:
        A_core = A_cov = 0.0; core_dims = None
        for r in rects:
            lo, hi = r[eje], r[eje + 2]
            if not (lo <= u <= hi): continue
            w = r[otra + 2] - r[otra]
            # núcleo: dentro del polígono a más de 'recub' de cualquier borde exterior
            vs = np.linspace(r[otra] + 1e-4, r[otra + 2] - 1e-4, 40)
            dentro = [all(_dentro(rects, *( (u + du, v + dv) if eje == 0 else (v + dv, u + du))) for du in (-recub, recub) for dv in (-recub, recub)) for v in vs]
            frac = np.mean(dentro); A_core += frac * w * dy; A_cov += (1 - frac) * w * dy
            core_dims = core_dims or (max(r[2] - r[0] - 2 * recub, 0.05), max(r[3] - r[1] - 2 * recub, 0.05))
        if A_core > 0:
            cmat = mats.confinado(*core_dims)
            ops.fiber(float(u - cu), 0.0, float(A_core), cmat)
        if A_cov > 0:
            ops.fiber(float(u - cu), 0.0, float(A_cov), nc)
    # barras
    pos = _perimetro_barras(rects, recub + 0.02, n_barras)
    for p in pos:
        ops.fiber(float(p[eje] - cu), 0.0, As_tot / n_barras, st)
    yb = [float(p[eje] - cu) for p in pos]
    ecu = min(v[2] for k, v in mats.cache.items() if isinstance(k, tuple) and k[-1] == "prop")
    MONITOR[tag] = dict(yb=(min(yb), max(yb)), yc=(u_min - cu + recub, u_max - cu - recub), ecu=ecu)
    return tag

def seccion_viga(mats, tag, b, h, As_sup, As_inf, recub):
    ops.section("Fiber", tag)
    nc = mats.no_confinado(); st = mats.acero(); cc = mats.confinado(b - 2 * recub, h - 2 * recub)
    dy = 0.02
    for u in np.arange(-h / 2 + dy / 2, h / 2, dy):
        core = abs(u) <= h / 2 - recub
        if core:
            ops.fiber(float(u), 0.0, (b - 2 * recub) * dy, cc); ops.fiber(float(u), 0.0, 2 * recub * dy, nc)
        else:
            ops.fiber(float(u), 0.0, b * dy, nc)
    d = recub + 0.02
    ops.fiber(h / 2 - d, 0.0, As_sup, st); ops.fiber(-h / 2 + d, 0.0, As_inf, st)
    MONITOR[tag] = dict(yb=(-h / 2 + d, h / 2 - d), yc=(-h / 2 + recub, h / 2 - recub),
                        ecu=mats.cache[("c", round(b - 2 * recub, 3), round(h - 2 * recub, 3), "prop")][2])
    return tag

MONITOR = {}
def con_cortante(mats, tag_fib, tag_new, GAs):
    MONITOR[tag_new] = MONITOR.get(tag_fib)
    tv = mats.elastico(GAs)
    ops.section("Aggregator", tag_new, tv, "Vy", "-section", tag_fib)
    return tag_new

# ------------------------------------------------------------------ 5. Construcción del pórtico
def construir(n_niv, eje="C", base="rigida", suelo=SUELO, factor_k=1.0, elastico=False):
    """eje: 'A'..'F' (pórtico en Y, X = constante) o '1', '3' (pórtico en X, Y = constante).
    base: 'rigida' o 'ise'. factor_k multiplica las rigideces del suelo (límites ASCE 41: 0.5 y 2.0)."""
    D = datos(n_niv)
    PUNTOS, COLUMNAS, VIGAS, LOSAS, DIRL = D["PUNTOS"], D["COLUMNAS"], D["VIGAS"], D["LOSAS"], D["DIRECCION_LOSA"]
    PROP, SECC, PISOS = D["PROP"], D["SECCIONES"], D["PISOS"]; Ec = D["Ec"]; Gc = D["Gc"]; GAM = D["GAMMA"]
    FM = D["FUENTE_MASA"]
    ejesX = {"A": 0.0, "B": 4.2, "C": 8.4, "D": 12.6, "E": 16.8, "F": 21.0}; ejesY = {"1": 3.0, "3": 11.2}
    if eje in ejesX: dir_p, c0, k_coord, otra = "Y", ejesX[eje], 0, 1
    else:            dir_p, c0, k_coord, otra = "X", ejesY[eje], 1, 0
    en_linea = lambda p: abs(PUNTOS[p][k_coord] - c0) < 1e-6
    Z = {"Base": 0.0}; z = 0
    for nom, h in PISOS: z += h; Z[nom] = z
    NIV = ["Base"] + [p for p, _ in PISOS]

    ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
    mats = Materiales(Ec); NUDO = {}; XZ = {}; INTERIOR = set(); SUB = {}; VIGILAR = []; MONITOR.clear()
    def nudo(p, piso):
        k = (p, piso)
        if k not in NUDO:
            t = len(NUDO) + 1; u = PUNTOS[p][otra]; NUDO[k] = t; XZ[t] = (u, Z[piso]); ops.node(t, u, Z[piso])
        return NUDO[k]

    cols = [c for c in COLUMNAS if en_linea(c[1])]
    vigas = [v for v in VIGAS if en_linea(v[1]) and en_linea(v[2])]
    tipo_viga = "X" if dir_p == "X" else ("Y_BDE" if eje in "BDE" else "Y_ACF")
    # transformaciones
    ops.geomTransf("PDelta", 1); ops.geomTransf("Linear", 2)
    ttag = [2]
    def transf(tipo, dI=0.0, dJ=0.0, vertical=False):
        ttag[0] += 1
        if vertical: ops.geomTransf(tipo, ttag[0], "-jntOffset", 0.0, dI, 0.0, -dJ)
        else:        ops.geomTransf(tipo, ttag[0], "-jntOffset", dI, 0.0, -dJ, 0.0)
        return ttag[0]
    # peralte de vigas en cada nudo y semiancho de columna en la dirección del pórtico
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
    elems = {"COL": [], "VIGA": []}; sec_tag = [0]
    etag = [0]; NSUB = 4
    def barra(ni, nj, tipo, dI, dJ, vertical, sec_ext, sec_int, nsub, lp_rot=0.3):
        """Elemento de fibras dividido en nsub elementos dispBeamColumn (robusto en el rango de ablandamiento).
        Zonas rígidas (jntOffset) solo en los extremos; sec_ext en los subelementos extremos, sec_int en los interiores."""
        (xa, za), (xb, zb) = XZ[ni], XZ[nj]
        if vertical: pa, pb = (xa, za + dI), (xb, zb - dJ)
        else:        pa, pb = (xa + dI, za), (xb - dJ, zb)
        nodos = [ni]
        Lb = math.hypot(pb[0] - pa[0], pb[1] - pa[1])
        lp_ = min(lp_rot, 0.25 * Lb)
        # subdivisión: extremos de longitud igual a la rótula plástica (regulariza el ablandamiento) y tramos centrales iguales
        cortes = [0.0, lp_ / Lb] + [lp_ / Lb + (1 - 2 * lp_ / Lb) * k / (nsub - 2) for k in range(1, nsub - 2)] + [1 - lp_ / Lb, 1.0]
        for k in range(1, nsub):
            t_ = len(XZ) + 1 + 500000; x = pa[0] + (pb[0] - pa[0]) * cortes[k]; z = pa[1] + (pb[1] - pa[1]) * cortes[k]
            ops.node(t_, x, z); XZ[t_] = (x, z); INTERIOR.add(t_); nodos.append(t_)
        nodos.append(nj); primero = None
        for k in range(nsub):
            d1 = dI if k == 0 else 0.0; d2 = dJ if k == nsub - 1 else 0.0
            t = transf(tipo, d1, d2, vertical=vertical)
            etag[0] += 1; e = etag[0]; primero = primero or e
            sec = sec_ext if k in (0, nsub - 1) else sec_int
            if k in (0, nsub - 1) and MONITOR.get(sec): VIGILAR.append((e, 1 if k == 0 else 3, sec))
            ops.beamIntegration("Legendre", e, sec, 3)
            ops.element("dispBeamColumn", e, nodos[k], nodos[k + 1], t, e)
        SUB[primero] = list(range(primero, etag[0] + 1))
        return primero
    def nueva_sec(): sec_tag[0] += 1; return 1000 + sec_tag[0]
    # --- columnas
    W_nodal = {}; M_nodal = {}
    def add_W(n, W, Wm):
        W_nodal[n] = W_nodal.get(n, 0) + W; M_nodal[n] = M_nodal.get(n, 0) + Wm
    for nom, p, piso, sec, rz in cols:
        abajo = NIV[NIV.index(piso) - 1]; ni, nj = nudo(p, abajo), nudo(p, piso)
        P = PROP[sec]; niv = NIV.index(piso)
        tipo = sec[:2].upper()
        As, nb = As_txt(ARMADO_COL[tipo][niv])
        rects = SECC[sec]["rects"] if SECC[sec]["tipo"] == "poli" else [(-SECC[sec]["h"] / 2, -SECC[sec]["b"] / 2, SECC[sec]["h"] / 2, SECC[sec]["b"] / 2)]
        GAs = Gc * (P["As3"] if dir_p == "Y" else P["As2"])
        if elastico:
            I = P["I22"] if dir_p == "Y" else P["I33"]
            t = transf("PDelta", 0.0, rz * PER.get((p, piso), 0.0), vertical=True)
            etag[0] += 1; e = etag[0]; SUB[e] = [e]
            ops.element("elasticBeamColumn", e, ni, nj, P["A"], Ec, I, t)
        else:
            sf = nueva_sec(); seccion_fibras(mats, sf, rects, otra, As, nb, MAT["recub_col"])
            sa = nueva_sec(); con_cortante(mats, sf, sa, GAs)
            hcol = max(r[otra + 2] for r in rects) - min(r[otra] for r in rects)     # peralte en la dirección del pórtico
            e = barra(ni, nj, "PDelta", 0.0, rz * PER.get((p, piso), 0.0), True, sa, sa, NSUB, lp_rot=0.5 * hcol)
        elems["COL"].append((e, ni, nj, nom, piso))
        W = GAM * P["A"] * (Z[piso] - Z[abajo]); add_W(ni, W / 2, W / 2); add_W(nj, W / 2, W / 2)
    # --- vigas (peso propio en luz libre, a sus extremos) y losas (franja tributaria en una dirección)
    qlin = {}; EXTREMOS = {}   # (elemento) -> (q_grav, q_masa) tf/m
    for nom, pi, pj, piso, sec, rz, pm in vigas:
        ua, ub = PUNTOS[pi][otra], PUNTOS[pj][otra]
        if ua > ub: pi, pj, ua, ub = pj, pi, ub, ua
        L = ub - ua; ni, nj = nudo(pi, piso), nudo(pj, piso)
        fa = semiancho(pi, piso, +1); fb = semiancho(pj, piso, -1)
        variable = SECC[sec]["tipo"] == "variable"
        if variable:
            Pm = D["prop_variable"](sec, 0.5); A = Pm["A"]
            hs = [D["prop_variable"](sec, x)["h"] for x in (0.0, 1.0)]
        else:
            Pm = PROP[sec]; A = Pm["A"]
        voladizo = variable
        if elastico or voladizo:
            I = Pm["I33"]   # flexión vertical de la viga
            t = transf("Linear", rz * fa, rz * fb)
            etag[0] += 1; e = etag[0]; SUB[e] = [e]
            ops.element("elasticBeamColumn", e, ni, nj, A, Ec, I, t)
        else:
            b = SECC[sec]["b"]; h = SECC[sec]["h"]
            sup_a, inf_a, sup_c, inf_c = (As_txt(x)[0] for x in ARMADO_VIGA[tipo_viga])
            s1 = nueva_sec(); seccion_viga(mats, s1, b, h, sup_a, inf_a, MAT["recub_viga"])
            s1a = nueva_sec(); con_cortante(mats, s1, s1a, Gc * 5 / 6 * b * h)
            s2 = nueva_sec(); seccion_viga(mats, s2, b, h, sup_c, inf_c, MAT["recub_viga"])
            s2a = nueva_sec(); con_cortante(mats, s2, s2a, Gc * 5 / 6 * b * h)
            e = barra(ni, nj, "Linear", rz * fa, rz * fb, False, s1a, s2a, NSUB, lp_rot=0.5 * h)
        elems["VIGA"].append((e, ni, nj, nom, piso))
        Lc = max(L - fa - fb, 0.0); Wv = GAM * A * Lc
        qg = Wv / L; qm = Wv / L
        # losas en una dirección (viguetas paralelas al eje 'dir del aligerado'): carga al pórtico = q · ancho tributario
        for nomL, contorno, cargas in LOSAS:
            if piso not in cargas: continue
            xs = [PUNTOS[p][k_coord] for p in contorno]; us = [PUNTOS[p][otra] for p in contorno]
            if DIRL.get(nomL) != ("X" if dir_p == "Y" else "Y"): continue
            lo, hi = min(xs), max(xs)
            if not (abs(lo - c0) < 1e-6 or abs(hi - c0) < 1e-6): continue
            trib = (hi - lo) / 2
            ov = max(0.0, min(ub, max(us)) - max(ua, min(us)))
            if ov <= 0: continue
            c = cargas[piso]
            cm, cv, cva = c.get("CM", 0), c.get("CV", 0), c.get("CV AZOTEA", 0)
            qg += (cm + 0.25 * cv + 0.25 * cva) * trib * ov / L         # gravedad para el pushover: CM + 0.25 CV (ASCE 41)
            qm += (FM["CM"] * cm + FM["CV"] * cv + FM["CV AZOTEA"] * cva) * trib * ov / L   # masa sísmica E.030
        qlin[e] = (qg, qm, L); EXTREMOS[e] = (ni, nj)
        add_W(ni, 0, 0); add_W(nj, 0, 0)
    # --- apoyos
    bases = sorted({nudo(c[1], "Base") for c in cols})
    resortes = {}
    if base == "rigida":
        for n in bases: ops.fix(n, 1, 1, 1)
    else:
        for c in cols:
            if c[2] != NIV[1]: continue
            p = c[1]; n = nudo(p, "Base")
            Bx, By = zapata_de(p)
            k = resortes_zapata(Bx, By, dir_p, suelo)
            u, zz = XZ[n]; ng = 900000 + n; ops.node(ng, u, zz); ops.fix(ng, 1, 1, 1)
            mh, mv, mr = (mats.elastico(factor_k * k[x]) for x in ("kh", "kv", "kr"))
            ops.element("zeroLength", 900000 + n, ng, n, "-mat", mh, mv, mr, "-dir", 1, 2, 3)
            resortes[p] = dict(k, Bx=Bx, By=By, u=u)
    # --- masas (horizontales) en los nudos del pórtico
    for e, (qg, qm, L) in qlin.items():
        ni, nj = EXTREMOS[e]
        add_W(ni, 0, qm * L / 2); add_W(nj, 0, qm * L / 2)
    for n, Wm in M_nodal.items():
        if n in bases and base == "rigida": continue
        if Wm > 0: ops.mass(n, Wm / g, 1e-9, 1e-9)
    info = dict(n_niv=n_niv, eje=eje, dir=dir_p, base=base, NUDO=NUDO, XZ=XZ, elems=elems, qlin=qlin, W_nodal=W_nodal,
                M_nodal=M_nodal, bases=bases, SUB=SUB, INTERIOR=INTERIOR, VIGILAR=VIGILAR, MONITOR=dict(MONITOR), resortes=resortes, Z=Z, NIV=NIV, mats=mats, factor_k=factor_k,
                H=Z[NIV[-1]], suelo=dict(suelo))
    # nudo de control: nudo de techo sobre la columna central
    techo = [n for (p, piso), n in NUDO.items() if piso == NIV[-1] and any(c[1] == p for c in cols)]
    info["control"] = sorted(techo, key=lambda n: XZ[n][0])[len(techo) // 2]
    info["niveles_nudos"] = {piso: [n for (p, pz), n in NUDO.items() if pz == piso and any(c[1] == p for c in cols)] for piso in NIV[1:]}
    return info

# ------------------------------------------------------------------ 6. Análisis
def gravedad(info, n=10):
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    for e, (qg, qm, L) in info["qlin"].items():
        ops.eleLoad("-ele", *info["SUB"][e], "-type", "-beamUniform", -qg)
    for nn, W in info["W_nodal"].items():
        if W > 0: ops.load(nn, 0.0, -W, 0.0)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-8, 50); ops.algorithm("Newton"); ops.integrator("LoadControl", 1 / n)
    ops.analysis("Static"); ok = ops.analyze(n)
    ops.loadConst("-time", 0.0)
    return ok == 0

def modal(info, nm=3):
    lam = ops.eigen("-fullGenLapack", nm)
    T = [2 * math.pi / math.sqrt(l) for l in lam]
    info["T"] = T
    phi = {n: ops.nodeEigenvector(n, 1, 1) for n in info["XZ"]}
    info["phi1"] = phi
    return T

def reaccion_base(info):
    ops.reactions()
    if info["base"] == "rigida":
        return -sum(ops.nodeReaction(n, 1) for n in info["bases"])
    return -sum(ops.nodeReaction(900000 + n, 1) for n in info["bases"])

def pushover(info, patron="modal", deriva_techo=0.04, du=0.002):
    """Control de desplazamiento del nudo de techo. Devuelve (desplazamiento techo total, cortante basal, derivas)."""
    NIV = info["NIV"]; XZ = info["XZ"]
    F = {}
    for piso in NIV[1:]:
        for n in info["niveles_nudos"][piso]:
            m = info["M_nodal"].get(n, 0) / g
            # masa del nivel: todos los nudos del pórtico a esa cota
        nod = [n for n, (u, z) in XZ.items() if abs(z - info["Z"][piso]) < 1e-6 and n < 500000]
        for n in nod:
            m = info["M_nodal"].get(n, 0) / g
            f = m * (info["phi1"][n] if patron == "modal" else 1.0)
            F[n] = F.get(n, 0) + f
    s = sum(F.values()); sgn = 1.0
    if patron == "modal" and s < 0: sgn = -1.0
    ops.timeSeries("Linear", 2); ops.pattern("Plain", 2, 2)
    for n, f in F.items():
        if abs(f) > 0: ops.load(n, sgn * f / abs(s), 0.0, 0.0)
    c = info["control"]; H = info["H"]; dmax = deriva_techo * H
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-6, 100); ops.algorithm("Newton")
    ops.integrator("DisplacementControl", c, 1, du); ops.analysis("Static")
    curva = [(0.0, 0.0)]; der = []; deform = [(0.0, 0.0)]; pisos_n = {piso: info["niveles_nudos"][piso][0] for piso in NIV[1:]}
    base_n = info["bases"][0]
    while ops.nodeDisp(c, 1) < dmax:
        ok = ops.analyze(1)
        if ok != 0:
            for fac in (5, 20, 100):
                for alg, arg in (("Newton", []), ("ModifiedNewton", ["-initial"]), ("NewtonLineSearch", ["-type", "Bisection"]),
                                 ("KrylovNewton", []), ("BFGS", [])):
                    ops.algorithm(alg, *arg); ops.test("NormDispIncr", 1e-4 if fac >= 20 else 1e-5, 300)
                    ops.integrator("DisplacementControl", c, 1, du / fac)
                    ok = 0
                    for _ in range(fac):
                        ok = ops.analyze(1)
                        if ok != 0: break
                    if ok == 0: break
                if ok == 0: break
            ops.algorithm("Newton"); ops.test("NormDispIncr", 1e-6, 100); ops.integrator("DisplacementControl", c, 1, du)
        if ok != 0: break
        V = reaccion_base(info); d = ops.nodeDisp(c, 1)
        curva.append((d, V))
        # derivas de la estructura (sin el desplazamiento rígido de la cimentación): por nivel, en el nudo de control vertical
        u = [ops.nodeDisp(base_n, 1)] + [ops.nodeDisp(pisos_n[p], 1) for p in NIV[1:]]
        zs = [0.0] + [info["Z"][p] for p in NIV[1:]]
        der.append([(u[i + 1] - u[i]) / (zs[i + 1] - zs[i]) for i in range(len(zs) - 1)])   # deriva total de entrepiso
        es_max = 0.0; ec_rel = 0.0
        for e_, ip, sec in info["VIGILAR"]:
            m_ = info["MONITOR"][sec]; dfm = ops.eleResponse(e_, "section", ip, "deformation")
            e0, k_ = dfm[0], dfm[1]
            es_max = max(es_max, *(e0 - y * k_ for y in m_["yb"]))
            ec_rel = max(ec_rel, *(-(e0 - y * k_) / m_["ecu"] for y in m_["yc"]))
        deform.append((es_max, ec_rel))
        if len(curva) > 20 and V < 0.6 * max(v for _, v in curva): break
    info["deform"] = np.array(deform)
    return np.array(curva), np.array(der)

# ------------------------------------------------------------------ 7. Bilinealización (ASCE 41-17, 7.4.3.2.4)
def estado_ultimo(curva, deform, es_lim=0.05, caida=0.80):
    """Índice del estado último: lo primero entre (i) caída de resistencia al 80 % de Vmax,
    (ii) deformación del acero >= es_lim y (iii) deformación del núcleo confinado >= εcu de Mander."""
    V = curva[:, 1]; imax = int(np.argmax(V)); n = len(V) - 1; causa = "fin del análisis"
    for i in range(1, len(V)):
        es, ec = deform[i] if i < len(deform) else (0, 0)
        if es >= es_lim: return i, "acero ε = 0.05"
        if ec >= 1.0:    return i, "núcleo confinado εcu"
        if i > imax and V[i] < caida * V[imax]: return i, "caída al 80 % de Vmax"
    return n, causa

def bilineal(curva, caida=0.80, iu=None):
    d, V = curva[:, 0], curva[:, 1]
    iu = len(V) - 1 if iu is None else iu
    imax = int(np.argmax(V[:iu + 1])); Vmax = V[imax]
    du = d[iu]
    area = np.trapezoid(V[:iu + 1], d[:iu + 1])
    Vy = Vmax
    for _ in range(200):
        V06 = 0.6 * Vy; i6 = np.searchsorted(V[:imax + 1], V06)
        i6 = max(1, min(i6, imax))
        d06 = np.interp(V06, V[:imax + 1], d[:imax + 1])
        Ke = V06 / d06; dy = Vy / Ke
        # tramo post-fluencia lineal hasta (du, V(du))
        Vu = V[iu]
        A_bil = 0.5 * Vy * dy + 0.5 * (Vy + Vu) * (du - dy)
        Vy_new = Vy * area / A_bil if A_bil > 0 else Vy
        if abs(Vy_new - Vy) < 1e-6 * Vy: break
        Vy = 0.5 * Vy + 0.5 * Vy_new
    return dict(Ke=Ke, Vy=Vy, dy=Vy / Ke, Vmax=Vmax, d_Vmax=d[imax], du=du, mu=du / (Vy / Ke))
