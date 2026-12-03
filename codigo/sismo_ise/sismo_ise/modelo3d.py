# -*- coding: utf-8 -*-
"""
modelo3d.py — Modelo 3D lineal del edificio en OpenSeesPy a partir de los datos de entrada.

construir(datos) arma el modelo con lo que contiene el Excel y lo calcula todo por sí mismo:
  B1. propiedades de las secciones (A, I, J, áreas de cortante) — también secciones en T, L y variables
  B2. cotas de piso                B3. nudos (incluye vigas curvas discretizadas en tramos rectos)
  B4. zonas rígidas a partir de la geometría real de columnas y vigas
  B5. columnas y vigas (Timoshenko con brazos rígidos, o Euler-Bernoulli)
  B6. apoyos empotrados           B7. peso sísmico, centro de masa e inercia rotacional por piso; diafragma rígido
  B8. patrones de gravedad (CM con peso propio, CV, CV de azotea)
Devuelve un diccionario con lo necesario para los análisis (e030.py) y para dibujar.
Unidades: tf, m, s.
"""
import math
import openseespy.opensees as ops

g = 9.80665

def construir(datos):
    """Construye el modelo en el dominio de OpenSees (borra lo anterior) y devuelve un diccionario con sus datos."""
    entrada_ = datos
    FC, NU, GAMMA, TRAMOS = datos["FC"], datos["NU"], datos["GAMMA"], datos["TRAMOS"]
    FUENTE_MASA, ELEMENTO = datos["FUENTE_MASA"], datos["ELEMENTO"]
    MASA_VIGAS, PESO_VIGAS, MASA_LOSA = datos["MASA_VIGAS"], datos["PESO_VIGAS"], datos["MASA_LOSA"]
    PISOS, PUNTOS, SECCIONES = datos["PISOS"], datos["PUNTOS"], datos["SECCIONES"]
    COLUMNAS, VIGAS, APOYOS = datos["COLUMNAS"], datos["VIGAS"], datos["APOYOS"]
    LOSAS, DIRECCION_LOSA = datos["LOSAS"], datos["DIRECCION_LOSA"]
    Ec = 15000 * math.sqrt(FC) * 10          # E.060: Ec = 15 000 √f'c  [kg/cm²]  ->  tf/m²
    Gc = Ec / (2 * (1 + NU))

    # ---------- B1. Propiedades geométricas de las secciones -----------------------------
    def _poligono(P):
        """A, centroide e inercias de un polígono (x2, x3) por el teorema de Green."""
        A = S2 = S3 = I22 = I33 = 0.0
        for i in range(len(P)):
            (a, b), (c, d) = P[i], P[(i + 1) % len(P)]
            k = a * d - c * b
            A += k / 2; S2 += (a + c) * k / 6; S3 += (b + d) * k / 6
            I33 += (a * a + a * c + c * c) * k / 12      # ∫ x2²  (flexión que resiste el eje 2)
            I22 += (b * b + b * d + d * d) * k / 12      # ∫ x3²
        return A, S2, S3, I33, I22

    def _J_rect(a, b):
        a, b = max(a, b), min(a, b)
        return a * b ** 3 * (1 / 3 - 0.21 * (b / a) * (1 - b ** 4 / (12 * a ** 4)))

    def propiedades(nombre):
        """Devuelve dict(A, I22, I33, J, vert) con vértices relativos al centroide en ejes (2, 3)."""
        s = SECCIONES[nombre]
        if s["tipo"] == "rect":
            b, h = s["b"], s["h"]                    # h a lo largo del eje 2, b a lo largo del eje 3
            rects = [(-h / 2, -b / 2, h / 2, b / 2)]
        else:
            rects = s["rects"]                       # (x2_min, x3_min, x2_max, x3_max)
        A = S2 = S3 = I33 = I22 = 0.0
        for x0, y0, x1, y1 in rects:
            a, s2, s3, i33, i22 = _poligono([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
            A += a; S2 += s2; S3 += s3; I33 += i33; I22 += i22
        c2, c3 = S2 / A, S3 / A
        I33 -= A * c2 ** 2; I22 -= A * c3 ** 2
        J = sum(_J_rect(x1 - x0, y1 - y0) for x0, y0, x1, y1 in rects)
        vert = [(x - c2, y - c3) for x0, y0, x1, y1 in rects for x, y in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))]
        # Áreas de cortante (Timoshenko): cada rectángulo aporta 5/6 de su área en la dirección de su lado mayor
        # y una fracción (lado paralelo / lado perpendicular) en la otra. Rectangular: As2 = As3 = 5/6·A.
        As2 = 5 / 6 * sum((x1 - x0) * (y1 - y0) * min(1.0, (x1 - x0) / (y1 - y0)) for x0, y0, x1, y1 in rects)
        As3 = 5 / 6 * sum((x1 - x0) * (y1 - y0) * min(1.0, (y1 - y0) / (x1 - x0)) for x0, y0, x1, y1 in rects)
        m = s.get("mod", {})
        return dict(A=A * m.get("A", 1), I22=I22 * m.get("I2", 1), I33=I33 * m.get("I3", 1), J=J * m.get("J", 1),
                    As2=As2 * m.get("As2", 1), As3=As3 * m.get("As3", 1),
                    vert=vert, h=max(v[0] for v in vert) - min(v[0] for v in vert))

    PROP = {n: propiedades(n) for n, s in SECCIONES.items() if s["tipo"] != "variable"}

    def prop_variable(nombre, xi):
        """Sección variable (VTR): A, J lineales; I con variación LINEAL (como en ETABS)."""
        s = SECCIONES[nombre]; a, b = PROP[s["inicio"]], PROP[s["fin"]]
        return {k: a[k] * (1 - xi) + b[k] * xi for k in ("A", "I22", "I33", "J", "h", "As2", "As3")}

    # ---------- B2. Cotas de piso ------------------------------------------------------
    Z = {"Base": 0.0}; z = 0.0
    for nombre, h in PISOS:
        z += h; Z[nombre] = z
    NIV = ["Base"] + [p for p, _ in PISOS]

    # ---------- B3. Nudos ----------------------------------------------------------------
    ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
    NUDO, XYZ = {}, {}
    def nudo(punto, piso, xy=None):
        if (punto, piso) not in NUDO:
            t = len(NUDO) + 1; x, y = xy if xy else PUNTOS[punto]
            ops.node(t, x, y, Z[piso]); NUDO[(punto, piso)] = t; XYZ[t] = (x, y, Z[piso])
        return NUDO[(punto, piso)]

    def arco(p1, p2, pm, n):
        """n tramos rectos sobre la circunferencia que pasa por p1, pm (punto medio) y p2."""
        (x1, y1), (x2, y2), (x3, y3) = p1, p2, pm
        d = 2 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))
        ux = ((x1**2 + y1**2) * (y2 - y3) + (x2**2 + y2**2) * (y3 - y1) + (x3**2 + y3**2) * (y1 - y2)) / d
        uy = ((x1**2 + y1**2) * (x3 - x2) + (x2**2 + y2**2) * (x1 - x3) + (x3**2 + y3**2) * (x2 - x1)) / d
        r = math.hypot(x1 - ux, y1 - uy); a1, a2, a3 = (math.atan2(y - uy, x - ux) for x, y in (p1, p2, pm))
        da = (a2 - a1) % (2 * math.pi)
        if not ((a3 - a1) % (2 * math.pi) <= da): da -= 2 * math.pi
        return [(ux + r * math.cos(a1 + da * i / n), uy + r * math.sin(a1 + da * i / n)) for i in range(n + 1)]

    # ---------- B4. Zonas rígidas (calculadas con la geometría de columnas y vigas) ---------------
    COL_EN, PERALTE_EN = {}, {}
    for nom, punto, piso, sec, rz in COLUMNAS:
        abajo = NIV[NIV.index(piso) - 1]
        for k in ((punto, piso), (punto, abajo)): COL_EN.setdefault(k, []).append(sec)
    for nom, pi, pj, piso, sec, rz, pm in VIGAS:
        h = PROP[sec]["h"] if sec in PROP else max(PROP[SECCIONES[sec]["inicio"]]["h"], PROP[SECCIONES[sec]["fin"]]["h"])
        for p in (pi, pj): PERALTE_EN[(p, piso)] = max(PERALTE_EN.get((p, piso), 0), h)

    def borde_columna(punto, piso, ux, uy):
        """Distancia del eje de la columna a su cara en la dirección (ux, uy) de la viga (eje 2 = X, eje 3 = Y)."""
        return max([max(v[0] * ux + v[1] * uy for v in PROP[s]["vert"]) for s in COL_EN.get((punto, piso), [])] or [0.0])

    # ---------- B5. Elementos ----------------------------------------------------------
    ELEM = []; PESO = {p: [] for p in NIV}   # PESO[piso] = [(W, x, y, Ip_propio, es_peso_propio)]
    tt = [0]; ZONA_RIGIDA = {}; BRAZOS = []      # BRAZOS: [(elemento, nudo del nudo estructural, nudo extremo)]
    def transf(vecxz, dI=(0, 0, 0), dJ=(0, 0, 0)):
        """Transformación con zonas rígidas. Euler-Bernoulli: -jntOffset. Timoshenko: ElasticTimoshenkoBeam NO aplica
        bien -jntOffset (acorta el elemento pero ignora el brazo rígido), así que las zonas rígidas se modelan como brazos."""
        tt[0] += 1
        if ELEMENTO == "Timoshenko":
            ops.geomTransf("Linear", tt[0], *vecxz); ZONA_RIGIDA[tt[0]] = (vecxz, dI, dJ)
        elif any(abs(v) > 1e-12 for v in (*dI, *dJ)): ops.geomTransf("Linear", tt[0], *vecxz, "-jntOffset", *dI, *dJ)
        else: ops.geomTransf("Linear", tt[0], *vecxz)
        return tt[0]

    def brazo_rigido(n0, d, vecxz):
        """Brazo prácticamente rígido (A = I = J = 1 m⁴, 10·Ec) desde el nudo n0 hasta n0 + d. Devuelve el nudo extremo."""
        if all(abs(v) < 1e-12 for v in d): return n0
        tt[0] += 1; ops.geomTransf("Linear", tt[0], *vecxz)
        m = 800001 + len(BRAZOS); x, y, z = ops.nodeCoord(n0); ops.node(m, x + d[0], y + d[1], z + d[2])
        ops.element("elasticBeamColumn", m, n0, m, 1.0, 10 * Ec, 10 * Gc, 1.0, 1.0, 1.0, tt[0])
        BRAZOS.append((m, n0, m)); return m

    def elemento(e, ni, nj, P, t):
        """Euler-Bernoulli (solo flexión) o Timoshenko (flexión + cortante, como ETABS por defecto)."""
        if ELEMENTO == "Timoshenko":
            vecxz, dI, dJ = ZONA_RIGIDA[t]
            a, b = brazo_rigido(ni, dI, vecxz), brazo_rigido(nj, dJ, vecxz)
            ops.element("ElasticTimoshenkoBeam", e, a, b, Ec, Gc, P["A"], P["J"], P["I22"], P["I33"], P["As2"], P["As3"], t)
        else:
            ops.element("elasticBeamColumn", e, ni, nj, P["A"], Ec, Gc, P["J"], P["I22"], P["I33"], t)

    for nom, punto, piso, sec, rz in COLUMNAS:
        abajo = NIV[NIV.index(piso) - 1]; P = PROP[sec]
        ni, nj = nudo(punto, abajo), nudo(punto, piso)
        t = transf((0, 1, 0), (0, 0, 0), (0, 0, -rz * PERALTE_EN.get((punto, piso), 0)))   # zona rígida superior
        e = len(ELEM) + 1
        elemento(e, ni, nj, P, t)
        ELEM.append((e, ni, nj, "COL", nom, piso, sec, P["A"]))
        W = GAMMA * P["A"] * (Z[piso] - Z[abajo]); x, y = PUNTOS[punto]
        PESO[piso].append((W / 2, x, y, 0, True)); PESO[abajo].append((W / 2, x, y, 0, True))

    for nom, pi, pj, piso, sec, rz, pm in VIGAS:
        if pm is not None: xy = arco(PUNTOS[pi], PUNTOS[pj], pm, TRAMOS)
        elif SECCIONES[sec]["tipo"] == "variable":
            (x1, y1), (x2, y2) = PUNTOS[pi], PUNTOS[pj]; xy = [(x1 + (x2 - x1) * k / TRAMOS, y1 + (y2 - y1) * k / TRAMOS) for k in range(TRAMOS + 1)]
        else: xy = [PUNTOS[pi], PUNTOS[pj]]
        ns = [nudo(pi, piso)] + [nudo(f"{nom}~{k}", piso, q) for k, q in enumerate(xy[1:-1], 1)] + [nudo(pj, piso)]
        Ltot = sum(math.dist(xy[k], xy[k + 1]) for k in range(len(xy) - 1)); s = 0.0
        for k in range(len(xy) - 1):
            (xa, ya), (xb, yb) = xy[k], xy[k + 1]; L = math.dist(xy[k], xy[k + 1]); ux, uy = (xb - xa) / L, (yb - ya) / L
            P = prop_variable(sec, (s + L / 2) / Ltot) if SECCIONES[sec]["tipo"] == "variable" else PROP[sec]
            ra = rz * borde_columna(pi, piso, ux, uy) if k == 0 else 0.0
            rb = rz * borde_columna(pj, piso, -ux, -uy) if k == len(xy) - 2 else 0.0
            t = transf((uy, -ux, 0), (ra * ux, ra * uy, 0), (-rb * ux, -rb * uy, 0))
            e = len(ELEM) + 1
            elemento(e, ns[k], ns[k + 1], P, t)
            ELEM.append((e, ns[k], ns[k + 1], "VIGA", nom, piso, sec, P["A"]))
            # peso propio en la LUZ LIBRE (de cara a cara de columna): el volumen del nudo ya está en la columna
            fa = borde_columna(pi, piso, ux, uy) if (k == 0 and PESO_VIGAS == "luz libre") else 0.0
            fb = borde_columna(pj, piso, -ux, -uy) if (k == len(xy) - 2 and PESO_VIGAS == "luz libre") else 0.0
            Lc = max(L - fa - fb, 0.0); xm, ym = xa + (fa + Lc / 2) * ux, ya + (fa + Lc / 2) * uy
            W = GAMMA * P["A"] * Lc     # inercia propia W·Lc²/4 si va a sus extremos (como ETABS), 0 si al centro
            PESO[piso].append((W, xm, ym, W * Lc * Lc / 4 if MASA_VIGAS == "extremos" else 0.0, True)); s += L

    # ---------- B6. Apoyos ---------------------------------------------------------------
    for punto in APOYOS:
        if (punto, "Base") in NUDO: ops.fix(NUDO[(punto, "Base")], 1, 1, 1, 1, 1, 1)

    # ---------- B7. Cargas de losa -> peso sísmico, centro de masa e inercia rotacional ---------
    def area_poligono(P):
        A = cx = cy = Ixx = Iyy = 0.0
        for i in range(len(P)):
            (x0, y0), (x1, y1) = P[i], P[(i + 1) % len(P)]; c = x0 * y1 - x1 * y0
            A += c / 2; cx += (x0 + x1) * c / 6; cy += (y0 + y1) * c / 6
            Iyy += (x0 * x0 + x0 * x1 + x1 * x1) * c / 12; Ixx += (y0 * y0 + y0 * y1 + y1 * y1) * c / 12
        cx /= A; cy /= A
        return abs(A), cx, cy, abs(Ixx - A * cy * cy + Iyy - A * cx * cx)   # Ip propio por unidad de carga

    def ip_losa(P, direccion):
        """Inercia polar propia por unidad de carga. '2D': masa repartida en el paño.
        'X' / 'Y': losa en una dirección (aligerado); la masa va a los dos bordes de apoyo perpendiculares a las viguetas."""
        A, cx, cy, Ip1 = area_poligono(P)
        if direccion not in ("X", "Y"): return A, cx, cy, Ip1
        i, j = (0, 1) if direccion == "X" else (1, 0)          # i: dirección de las viguetas
        Ajj = 0.0
        for k in range(len(P)):
            a, b = P[k], P[(k + 1) % len(P)]; c = a[0] * b[1] - b[0] * a[1]
            Ajj += (a[j] * a[j] + a[j] * b[j] + b[j] * b[j]) * c / 12
        cj = (cx, cy)[j]; ci = (cx, cy)[i]
        Ijj = abs(abs(Ajj) - A * cj * cj)                       # parte perpendicular a las viguetas: igual que el paño
        v = [p[i] for p in P]; v0, v1 = min(v), max(v)
        f0 = (v1 - ci) / (v1 - v0); f1 = 1 - f0                  # reparto a los dos apoyos por equilibrio
        return A, cx, cy, Ijj + A * (f0 * (v0 - ci) ** 2 + f1 * (v1 - ci) ** 2)

    def masa_a_nudos(P, direccion, piso):
        """Losa membrana en una dirección (como ETABS): la carga va a las dos vigas de apoyo y su masa se concentra en los
        nudos del modelo que están sobre esas vigas (esquinas y nudos intermedios), por longitud tributaria."""
        A, cx, cy, _ = area_poligono(P)
        i, j = (0, 1) if direccion == "X" else (1, 0)
        v = [p[i] for p in P]; v0, v1 = min(v), max(v); f0 = (v1 - (cx, cy)[i]) / (v1 - v0)
        out = []
        for borde in (v0, v1):                            # paño sin viga recta en un extremo (p. ej. borde curvo): no aplica
            tramo = [p[j] for p in P if abs(p[i] - borde) < 1e-6]
            if max(tramo) - min(tramo) < 1e-6: return None
        for borde, frac in ((v0, f0), (v1, 1 - f0)):
            tramo = [p[j] for p in P if abs(p[i] - borde) < 1e-6]; a, b = min(tramo), max(tramo)
            nod = sorted({PUNTOS[pt][j] for (pt, st) in NUDO if st == piso and "~" not in pt and pt in PUNTOS
                          and abs(PUNTOS[pt][i] - borde) < 1e-6 and a - 1e-6 <= PUNTOS[pt][j] <= b + 1e-6})
            if len(nod) < 2: nod = [a, b]
            for k, c in enumerate(nod):
                L = ((nod[k + 1] - c) if k + 1 < len(nod) else 0) / 2 + ((c - nod[k - 1]) if k > 0 else 0) / 2
                xy = (borde, c) if i == 0 else (c, borde)
                out.append((A * frac * L / (b - a), xy[0], xy[1]))
        return out

    for nom, puntos, cargas in LOSAS:
        P_ = [PUNTOS[p] for p in puntos]; dl = DIRECCION_LOSA.get(nom, "2D")
        A, cx, cy, Ip1 = ip_losa(P_, dl)
        for piso, q in cargas.items():
            w = sum(FUENTE_MASA[lc] * v for lc, v in q.items())          # tf/m² que aportan masa
            mn = masa_a_nudos(P_, dl, piso) if MASA_LOSA == "nudos" and dl in ("X", "Y") else None
            if mn:
                for a_, x_, y_ in mn: PESO[piso].append((w * a_, x_, y_, 0.0, False))
            else:
                PESO[piso].append((w * A, cx, cy, w * Ip1, False))

    PESO_PROPIO = FUENTE_MASA["CM"]       # el peso propio entra con el patrón CM
    MAESTRO, W_PISO, CM, IP = {}, {}, {}, {}
    for i, piso in enumerate(NIV[1:], 1):
        filas = [(w * (PESO_PROPIO if pp else 1), x, y, ip) for w, x, y, ip, pp in PESO[piso]]
        W = sum(d[0] for d in filas); xc = sum(d[0] * d[1] for d in filas) / W; yc = sum(d[0] * d[2] for d in filas) / W
        Ip = sum(d[0] * ((d[1] - xc) ** 2 + (d[2] - yc) ** 2) + d[3] for d in filas) / g
        m = 900000 + i
        ops.node(m, xc, yc, Z[piso]); ops.fix(m, 0, 0, 1, 1, 1, 0); XYZ[m] = (xc, yc, Z[piso])
        esclavos = [n for (p, st), n in NUDO.items() if st == piso]
        ops.rigidDiaphragm(3, m, *esclavos)
        ops.mass(m, W / g, W / g, 0, 0, 0, Ip)
        MAESTRO[piso], W_PISO[piso], CM[piso], IP[piso] = m, W, (xc, yc), Ip

    # ---------- B8. Patrones de carga de gravedad (CM incluye peso propio) -------------------
    def reparto(P):
        A, cx, cy, _ = area_poligono(P); w = [0.0] * len(P)
        for i in range(len(P)):
            (x0, y0), (x1, y1) = P[i], P[(i + 1) % len(P)]
            a = abs((x0 - cx) * (y1 - cy) - (x1 - cx) * (y0 - cy)) / 2; w[i] += a / 2; w[(i + 1) % len(P)] += a / 2
        return w
    for k, lc in enumerate(FUENTE_MASA, 1):
        ops.timeSeries("Linear", k); ops.pattern("Plain", k, k)
        if lc == "CM":
            for e, ni, nj, tp, nom, piso, sec, A in ELEM:
                w = GAMMA * A
                if tp == "COL": ops.eleLoad("-ele", e, "-type", "-beamUniform", 0.0, 0.0, -w)
                else: ops.eleLoad("-ele", e, "-type", "-beamUniform", -w, 0.0)
        for nom, puntos, cargas in LOSAS:
            for piso, q in cargas.items():
                if q.get(lc, 0) and all((p, piso) in NUDO for p in puntos):
                    for p, a in zip(puntos, reparto([PUNTOS[p] for p in puntos])):
                        ops.load(NUDO[(p, piso)], 0, 0, -q[lc] * a, 0, 0, 0)

    return dict(nombre=entrada_.get("NOMBRE", ""), Ec=Ec, Gc=Gc, PROP=PROP, Z=Z, NIV=NIV, NUDO=NUDO, XYZ=XYZ, ELEM=ELEM,
                MAESTRO=MAESTRO, W_PISO=W_PISO, CM=CM, IP=IP, PESO=PESO, datos=entrada_)

def resumen(mod):
    """Imprime propiedades de secciones y peso sísmico por piso (para revisar contra el metrado manual)."""
    print(f"Ec = {mod['Ec']:,.1f} tf/m²   ·   nudos = {len(mod['XYZ'])}   ·   elementos = {len(mod['ELEM'])}")
    print("Sección                                   A (m²)     I33 (m⁴)    I22 (m⁴)")
    for n, P in mod["PROP"].items(): print(f"  {n:38s} {P['A']:8.4f}  {P['I33']:10.6f}  {P['I22']:10.6f}")
    print("Piso      Peso sísmico (tf)   XCM (m)   YCM (m)")
    for p in mod["NIV"][1:]: print(f"  {p:8s} {mod['W_PISO'][p]:12.2f}   {mod['CM'][p][0]:8.3f}  {mod['CM'][p][1]:8.3f}")
    print(f"  Total    {sum(mod['W_PISO'].values()):12.2f}")
