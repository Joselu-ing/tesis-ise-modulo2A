# -*- coding: utf-8 -*-
"""
nolineal.py — Materiales, secciones de fibras, armado y resortes de cimentación para el análisis no lineal (etapa 2).

  · Parámetros por defecto de la hoja No_lineal y de la hoja Suelo (se pueden cambiar en el Excel).
  · Lectura del armado escrito como en los planos: "6Ø3/4+11Ø5/8", capas separadas por ";".
  · Concreto de Mander (confinado y no confinado, Concrete04) y acero Steel02, con resistencias esperadas.
  · Secciones de fibras de columnas (unión de rectángulos: T, L, rectangular) y de vigas (capas de acero).
  · Momento nominal de una sección (para las rótulas concentradas del modelo híbrido).
  · Resortes de zapata: ASCE/SEI 41-23, Figura 8-2 (Pais y Kausel, 1988) con corrección por desplante (Gazetas, 1991).
Unidades: tf, m, s (f'c y fy en kg/cm²).
"""
import math, re
import numpy as np
import openseespy.opensees as ops

g = 9.80665

# ------------------------------------------------------------------ parámetros (hoja No_lineal)
NO_LINEAL = [  # (parámetro, valor por defecto, descripción)
    ("FY", 4200.0, "fy nominal del acero de refuerzo (kg/cm²)"),
    ("FYH", 4200.0, "fy nominal de los estribos (kg/cm²)"),
    ("K_FC", 1.50, "Factor de resistencia esperada del concreto (ASCE 41-17, Tabla 10-1)"),
    ("K_FY", 1.25, "Factor de resistencia esperada del acero (ASCE 41-17, Tabla 10-1)"),
    ("RECUB_COL", 0.04, "Recubrimiento libre de columnas (m)"),
    ("RECUB_VIGA", 0.04, "Recubrimiento libre de vigas (m)"),
    ("MODELO", "fibras", "fibras (vigas y columnas de fibras) o hibrido (columnas de fibras y vigas con rótulas ASCE 41)"),
    ("NSUB", 4, "Subelementos por barra (los extremos miden lo que la rótula plástica, 0.5 h)"),
    ("PATRON", "modal", "Patrón de cargas laterales del pushover: modal (modo 1) o uniforme"),
    ("DERIVA_MAX", 0.03, "Deriva de techo máxima del pushover (fracción de la altura)"),
    ("DU", 0.002, "Incremento de desplazamiento del techo por paso (m)"),
    ("CV_GRAV", 0.25, "Fracción de la carga viva en la gravedad del pushover (ASCE 41: 0.25)"),
    ("EXCLUIR_SECCIONES", "", "Secciones de viga que no entran al modelo 2D (separadas por comas), p. ej. vigas de borde de volados"),
    ("SEPARACION", 40.0, "Separación ficticia entre pórticos dentro del plano del modelo 2D (m); no afecta los resultados"),
    ("U_DES", 1.0, "Factor de uso para el desempeño (1.0: el sismo se evalúa sin amplificar)"),
    ("SISMO_SE", 0.50, "Sismo de servicio: fracción del espectro E.030 (ATC-40, sec. 4.2)"),
    ("SISMO_DE", 1.00, "Sismo de diseño: fracción del espectro E.030"),
    ("SISMO_ME", 1.25, "Sismo máximo: fracción del espectro E.030"),
    ("BETA_I", 5.0, "Amortiguamiento inherente (%)"),
    ("TIPO_ATC", "B", "Comportamiento estructural ATC-40, Tabla 8-4: A, B o C"),
    ("SITE_A", 60.0, "Coeficiente a de la ec. 7-30 de la ASCE 41-23 (clase de sitio: A/B 130, BC 110, C 90, CD 75, D/DE/E/F 60)"),
    ("VVO", 0.60, "Relación V/Vo de las columnas para la Tabla 10-8 de la ASCE 41-17"),
    ("VIGA_a", 0.025, "Vigas, Tabla 10-7 de la ASCE 41-17 (en la edición 2023, ACI 369.1): parámetro a (rad). Verifique la fila de su viga"),
    ("VIGA_b", 0.050, "Vigas: parámetro b (rad)"),
    ("VIGA_c", 0.20, "Vigas: resistencia residual c"),
    ("VIGA_IO", 0.010, "Vigas: criterio de aceptación IO (rad)"),
    ("VIGA_LS", 0.025, "Vigas: criterio de aceptación LS (rad)"),
    ("VIGA_CP", 0.050, "Vigas: criterio de aceptación CP (rad)"),
]

SUELO = [
    ("VS0", 196.0, "Velocidad de onda de corte de pequeñas deformaciones (m/s)"),
    ("GAMMA_S", 1.65, "Peso específico del suelo (tf/m³)"),
    ("NU_S", 0.30, "Coeficiente de Poisson del suelo"),
    ("G_G0", 0.80, "Reducción del módulo de corte G/G0 (ASCE 41-23, Tabla 8-1: según la clase de sitio y SXS/2.5)"),
    ("DF", 2.30, "Profundidad de desplante del fondo de la zapata (m)"),
    ("QADM", 29.8, "Capacidad admisible del suelo (tf/m²)"),
    ("FACTOR_QC", 3.0, "Capacidad esperada qc = FACTOR_QC · qadm (ASCE 41-23, 8.4.1.1)"),
    ("FRICCION", 28.0, "Ángulo de fricción suelo–concreto para el deslizamiento (grados)"),
    ("FS_DESL", 1.25, "Factor de seguridad mínimo al deslizamiento"),
    ("FACTOR_SISMO_QADM", 1.30, "Incremento de qadm con sismo (E.050)"),
    ("GAMMA_C", 2.40, "Peso específico del concreto de la zapata (tf/m³)"),
    ("EMPUJE_PASIVO", 0.0, "Fracción del empuje pasivo de Rankine sobre la cara de la zapata que se suma a la fricción en el deslizamiento (0 = solo fricción)"),
    ("COMBOS_E060", "todas", "Combinaciones para la resistencia de la zapata: gravedad (1.4CM + 1.7CV) o todas (además 1.25(CM+CV) ± CS y 0.9CM ± CS)"),
]

def por_defecto(tabla):
    return {k: v for k, v, _ in tabla}

# ------------------------------------------------------------------ barras
AB = {"6mm": 0.28e-4, "8mm": 0.50e-4, "3/8": 0.71e-4, "12mm": 1.13e-4, "1/2": 1.29e-4, "5/8": 1.99e-4, "3/4": 2.84e-4,
      "1": 5.10e-4, "1 3/8": 10.06e-4}
DB = {"6mm": 0.006, "8mm": 0.008, "3/8": 0.0095, "12mm": 0.012, "1/2": 0.0127, "5/8": 0.0159, "3/4": 0.0191,
      "1": 0.0254, "1 3/8": 0.0349}
_RX = re.compile(r"(\d+)\s*[ØøφΦ]\s*([0-9/ ]+(?:mm)?)")

def barras_txt(txt):
    """'6Ø3/4+11Ø5/8' -> [(6, '3/4'), (11, '5/8')]."""
    out = []
    for k, d in _RX.findall(str(txt)):
        d = d.strip().replace('"', "")
        if d not in AB: raise ValueError(f"Diámetro de barra no reconocido: '{d}' en '{txt}' (use {', '.join(AB)})")
        out.append((int(k), d))
    if str(txt).strip() and not out: raise ValueError(f"No se pudo leer el armado '{txt}' (formato: 6Ø3/4+11Ø5/8)")
    return out

def area_txt(txt):
    return sum(n * AB[d] for n, d in barras_txt(txt))

def capas_viga(txt_sup, txt_inf, h, recub, d_est):
    """Capas de acero (y, As) de una viga. Cada texto puede tener varias capas separadas por ';' (1.ª capa = la exterior).
    y se mide desde el eje de la sección (positivo hacia arriba)."""
    out = []
    for txt, signo in ((txt_sup, 1), (txt_inf, -1)):
        for capa, t in enumerate([c for c in str(txt or "").split(";") if c.strip()]):
            bs = barras_txt(t); A = sum(n * AB[d] for n, d in bs); dmax = max(DB[d] for n, d in bs)
            d1 = recub + d_est + dmax / 2 + capa * (0.025 + dmax)
            out.append((signo * (h / 2 - d1), A))
    return out

# ------------------------------------------------------------------ materiales
def mander(fco, fyh, rho_x, rho_y, ke=0.75, eco=0.002):
    flx, fly = ke * rho_x * fyh, ke * rho_y * fyh; fl = (flx + fly) / 2
    fcc = fco * (-1.254 + 2.254 * math.sqrt(1 + 7.94 * fl / fco) - 2 * fl / fco)
    ecc = eco * (1 + 5 * (fcc / fco - 1))
    ecu = 0.004 + 1.4 * (rho_x + rho_y) * fyh * 0.09 / fcc
    return fcc, ecc, ecu

class Materiales:
    """Crea (una sola vez cada uno) los materiales uniaxiales en el dominio actual de OpenSees."""
    def __init__(self, Ec, fc, nl):
        self.Ec = Ec; self.nl = nl
        self.fce = fc * nl["K_FC"] * 10                 # kg/cm² -> tf/m²
        self.fye = nl["FY"] * nl["K_FY"] * 10
        self.fyhe = nl["FYH"] * nl["K_FY"] * 10
        self.Es = 2.0e8 / g                             # 200 GPa en tf/m²
        self.eco = 0.002; self.tag = 0; self.cache = {}
    def nuevo(self):
        self.tag += 1; return self.tag
    def no_confinado(self):
        if "nc" not in self.cache:
            t = self.nuevo(); f = self.fce; ft = 0.1 * f
            ops.uniaxialMaterial("Concrete04", t, -f, -self.eco, -0.006, self.Ec, ft, ft / self.Ec)
            self.cache["nc"] = t
        return self.cache["nc"]
    def _props(self, bc, dc, s, Ab, ramas):
        rx, ry = ramas[0] * Ab / (s * dc), ramas[1] * Ab / (s * bc)
        return mander(self.fce, self.fyhe, rx, ry, eco=self.eco)
    def confinado(self, bc, dc, s, Ab, ramas=(2, 2)):
        key = ("c", round(bc, 3), round(dc, 3), round(s, 3), round(Ab, 7), tuple(ramas))
        if key not in self.cache:
            fcc, ecc, ecu = self._props(bc, dc, s, Ab, ramas)
            t = self.nuevo(); ft = 0.1 * self.fce
            ops.uniaxialMaterial("Concrete04", t, -fcc, -ecc, -1.5 * ecu, self.Ec, ft, ft / self.Ec)
            self.cache[key] = t; self.cache[key + ("prop",)] = (fcc, ecc, ecu)
        return self.cache[key]
    def props(self, bc, dc, s, Ab, ramas=(2, 2)):
        self.confinado(bc, dc, s, Ab, ramas)
        return self.cache[("c", round(bc, 3), round(dc, 3), round(s, 3), round(Ab, 7), tuple(ramas), "prop")]
    def acero(self):
        if "s" not in self.cache:
            t = self.nuevo(); ops.uniaxialMaterial("Steel02", t, self.fye, self.Es, 0.01, 18, 0.925, 0.15)
            self.cache["s"] = t
        return self.cache["s"]
    def elastico(self, k):
        t = self.nuevo(); ops.uniaxialMaterial("Elastic", t, k); return t

# ------------------------------------------------------------------ geometría de secciones
def rects_de(S):
    """Rectángulos (x2 mín, x3 mín, x2 máx, x3 máx) de una sección rect o poli, en sus ejes (2 = X, 3 = Y)."""
    if S["tipo"] == "poli": return [tuple(r) for r in S["rects"]]
    return [(-S["h"] / 2, -S["b"] / 2, S["h"] / 2, S["b"] / 2)]

def centrar(rects):
    """Lleva los rectángulos al centroide de la sección (el eje del elemento pasa por el centroide)."""
    A = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects)
    c2 = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[0] + r[2]) / 2 for r in rects) / A
    c3 = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[1] + r[3]) / 2 for r in rects) / A
    return [(r[0] - c2, r[1] - c3, r[2] - c2, r[3] - c3) for r in rects], (c2, c3)

def _dentro(rects, x, y, tol=1e-9):
    return any(r[0] - tol <= x <= r[2] + tol and r[1] - tol <= y <= r[3] + tol for r in rects)

def perimetro_barras(rects, c, n):
    """n puntos equiespaciados sobre el contorno de la sección (unión de rectángulos) retranqueado c."""
    xs = sorted({r[0] for r in rects} | {r[2] for r in rects}); ys = sorted({r[1] for r in rects} | {r[3] for r in rects})
    h = 0.005
    X = np.arange(min(xs) + c, max(xs) - c + 1e-9, h); Y = np.arange(min(ys) + c, max(ys) - c + 1e-9, h)
    ok = lambda x, y: all(_dentro(rects, x + dx, y + dy) for dx in (-c, c) for dy in (-c, c))
    borde = [(x, y) for x in X for y in Y if ok(x, y) and not all(ok(x + dx, y + dy) for dx in (-h, h) for dy in (-h, h))]
    borde = np.array(borde)
    cen = borde.mean(0); ang = np.arctan2(borde[:, 1] - cen[1], borde[:, 0] - cen[0]); borde = borde[np.argsort(ang)]
    seg = np.r_[0, np.cumsum(np.hypot(*np.diff(np.vstack([borde, borde[:1]]), axis=0).T))]
    obj = np.arange(n) * seg[-1] / n; idx = np.searchsorted(seg[:-1], obj, side="right") - 1
    return borde[np.clip(idx, 0, len(borde) - 1)]

def area_union(rects, n=400):
    x0 = min(r[0] for r in rects); x1 = max(r[2] for r in rects); y0 = min(r[1] for r in rects); y1 = max(r[3] for r in rects)
    X, Y = np.meshgrid(np.linspace(x0, x1, n), np.linspace(y0, y1, n)); m = np.zeros_like(X, bool)
    for r in rects: m |= (X >= r[0]) & (X <= r[2]) & (Y >= r[1]) & (Y <= r[3])
    return m.mean() * (x1 - x0) * (y1 - y0)

def inercia(rects, eje):
    """Ig alrededor del eje perpendicular al plano del pórtico (flexión según la coordenada 'eje')."""
    A = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects)
    c = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[eje] + r[eje + 2]) / 2 for r in rects) / A; I = 0.0
    for r in rects:
        h = r[eje + 2] - r[eje]; w = (r[3] - r[1]) if eje == 0 else (r[2] - r[0])
        I += w * h ** 3 / 12 + w * h * ((r[eje] + r[eje + 2]) / 2 - c) ** 2
    return I

# ------------------------------------------------------------------ secciones de fibras
MON = {}       # datos de cada sección (fibras extremas, εcu, peralte...) para vigilar deformaciones y rótulas

def seccion_columna(mats, tag, rects, eje, barras, arm, recub, dy=0.02):
    """rects centrados en el centroide; eje = coordenada de flexión (0 -> X, 1 -> Y); barras = [(x2, x3, As)]."""
    otra = 1 - eje
    Atot = sum((r[2] - r[0]) * (r[3] - r[1]) for r in rects)
    cu = sum((r[2] - r[0]) * (r[3] - r[1]) * (r[eje] + r[eje + 2]) / 2 for r in rects) / Atot
    u_min = min(r[eje] for r in rects); u_max = max(r[eje + 2] for r in rects)
    big = max(rects, key=lambda r: (r[2] - r[0]) * (r[3] - r[1]))
    core = (max(big[2] - big[0] - 2 * recub, 0.05), max(big[3] - big[1] - 2 * recub, 0.05))
    Ab = AB[arm["estribo"]]; ramas = arm["ramas"]
    cc = mats.confinado(*core, arm["s"], Ab, ramas); nc = mats.no_confinado(); st = mats.acero()
    fcc, ecc, ecu = mats.props(*core, arm["s"], Ab, ramas)
    ops.section("Fiber", tag)
    for u in np.arange(u_min + dy / 2, u_max, dy):
        A_core = A_cov = 0.0
        for r in rects:
            if not (r[eje] <= u <= r[eje + 2]): continue
            w = r[otra + 2] - r[otra]; vs = np.linspace(r[otra] + 1e-4, r[otra + 2] - 1e-4, 40)
            den = [all(_dentro(rects, *((u + a, v + b) if eje == 0 else (v + b, u + a))) for a in (-recub, recub) for b in (-recub, recub)) for v in vs]
            fr = float(np.mean(den)); A_core += fr * w * dy; A_cov += (1 - fr) * w * dy
        if A_core > 0: ops.fiber(float(cu - u), 0.0, float(A_core), cc)
        if A_cov > 0: ops.fiber(float(cu - u), 0.0, float(A_cov), nc)
    for b_ in barras: ops.fiber(float(cu - b_[eje]), 0.0, float(b_[2]), st)
    yb = [float(cu - b_[eje]) for b_ in barras]
    MON[tag] = dict(yb=(min(yb), max(yb)), yc=(cu - u_max + recub, cu - u_min - recub), ecu=ecu, h=u_max - u_min, tipo="COL",
                    A=Atot, bw=min(big[2] - big[0], big[3] - big[1]), rt=ramas[0] * Ab / (min(big[2] - big[0], big[3] - big[1]) * arm["s"]))
    return tag

def seccion_viga(mats, tag, b, h, capas, recub, arm, dy=0.02):
    Ab = AB[arm["estribo"]]
    nc = mats.no_confinado(); st = mats.acero(); cc = mats.confinado(b - 2 * recub, h - 2 * recub, arm["s"], Ab)
    ecu = mats.props(b - 2 * recub, h - 2 * recub, arm["s"], Ab)[2]
    ops.section("Fiber", tag)
    for u in np.arange(-h / 2 + dy / 2, h / 2, dy):
        if abs(u) <= h / 2 - recub:
            ops.fiber(float(u), 0.0, (b - 2 * recub) * dy, cc); ops.fiber(float(u), 0.0, 2 * recub * dy, nc)
        else:
            ops.fiber(float(u), 0.0, b * dy, nc)
    for y, As in capas: ops.fiber(float(y), 0.0, float(As), st)
    ys = [y for y, _ in capas]
    MON[tag] = dict(yb=(min(ys), max(ys)), yc=(-h / 2 + recub, h / 2 - recub), ecu=ecu, h=h, tipo="VIGA", A=b * h, bw=b,
                    As_sup=sum(A for y, A in capas if y > 0), As_inf=sum(A for y, A in capas if y < 0), capas=capas)
    return tag

def agregar_cortante(mats, tf, ta, GAs):
    MON[ta] = MON[tf]; ops.section("Aggregator", ta, mats.elastico(GAs), "Vy", "-section", tf); return ta

def momento_nominal(constructor, N, Ec, fc, nl, ecu_nom=0.003, kmax=0.15, n=300):
    """Mn+ y Mn− (tf·m) de una sección a la carga axial N (compresión +): momento cuando la fibra extrema llega a εc = 0.003.
    Borra el dominio de OpenSees: se usa ANTES de construir el modelo."""
    out = []
    for signo in (1, -1):
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        mats = Materiales(Ec, fc, nl); tag = constructor(mats); m = MON[tag]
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
            yext = [min(m["yc"]) - 0.04, max(m["yc"]) + 0.04]
            if max(-(e0 - y * k) for y in yext) >= ecu_nom: Mn = M; break
            Mprev = M
        out.append(abs(Mn if Mn is not None else Mprev))
    ops.wipe()
    return out

# ------------------------------------------------------------------ resortes de cimentación (ASCE 41-23, Figura 8-2)
def resortes_zapata(Bx, By, direccion, s):
    """Rigidez horizontal (en la dirección del pórtico), vertical y de cabeceo (giro en el plano del pórtico) de una zapata
    rectangular Bx × By. Fórmulas de Pais y Kausel (1988) para la superficie y factores de desplante sin contacto lateral."""
    G0 = s["GAMMA_S"] / g * s["VS0"] ** 2; G = s["G_G0"] * G0; nu = s["NU_S"]
    L, B = max(Bx, By), min(Bx, By); r = L / B
    Kz = G * B / (1 - nu) * (1.55 * r ** 0.75 + 0.8)
    Kx = G * B / (2 - nu) * (3.4 * r ** 0.65 + 1.2)                 # traslación a lo largo de L
    Ky = G * B / (2 - nu) * (3.4 * r ** 0.65 + 0.4 * r + 0.8)       # traslación a lo largo de B
    Kxx = G * B ** 3 / (1 - nu) * (0.4 * r + 0.1)                   # giro alrededor del eje largo
    Kyy = G * B ** 3 / (1 - nu) * (0.47 * r ** 2.4 + 0.034)          # giro alrededor del eje corto
    D = s["DF"]
    bz = 1 + 1 / 21 * D / B * (2 + 2.6 * B / L)
    bx, by = 1 + 0.21 * math.sqrt(D / B), 1 + 0.21 * math.sqrt(D / L)   # traslación a lo largo de L (x) y de B (y)
    largo_en_dir = (Bx >= By) if direccion == "X" else (By > Bx)
    kh, kr = (Kx * bx, Kyy) if largo_en_dir else (Ky * by, Kxx)
    return dict(kh=kh, kv=Kz * bz, kr=kr, G=G, G0=G0, Kz_sup=Kz, beta_z=bz, beta_h=bx if largo_en_dir else by)
