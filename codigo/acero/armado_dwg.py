# -*- coding: utf-8 -*-
"""
Armado del expediente de liquidación (planos ESTRUCTURAS E-02, UNSCH 2018) para el Módulo 2A.

Columnas: posiciones de barras leídas del DWG (lámina E-02-02, "Secciones de columnas - Módulo 2A").
  - Ø3/4" = barras marcadas con el círculo de llamada (capa TEXTO, r = 3.73 cm); el resto Ø5/8".
  - Se transforman al sistema de cada sección del modelo (8 simetrías del plano) buscando la que calza con el contorno.
Vigas: armado leído de las elevaciones y cortes de la lámina E-02-03 ("Armadura vigas longitudinales y transversales").
"""
import json, os, math
import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
AB = {"3/8": 0.71e-4, "1/2": 1.29e-4, "5/8": 1.99e-4, "3/4": 2.84e-4, "1": 5.10e-4}
DB = {"3/8": 0.0095, "1/2": 0.0127, "5/8": 0.0159, "3/4": 0.0191, "1": 0.0254}
CELDAS = {"C1_1": (583873.1, 583874.2, 8546417.0, 8546418.1), "C2_1": (583874.8, 583875.9, 8546417.0, 8546418.1), "C3_1": (583876.4, 583877.0, 8546417.0, 8546418.1),
          "C1_2": (583873.1, 583874.2, 8546415.4, 8546416.6), "C2_2": (583874.8, 583875.9, 8546415.4, 8546416.6), "C3_2": (583876.4, 583877.0, 8546415.4, 8546416.6)}
ROTULO = {"C1_1": "10Ø3/4+16Ø5/8", "C2_1": "6Ø3/4+11Ø5/8", "C3_1": "4Ø3/4+12Ø5/8",
          "C1_2": "8Ø3/4+10Ø5/8", "C2_2": "6Ø3/4+11Ø5/8", "C3_2": "4Ø3/4+8Ø5/8"}
ESTRIBO_COL = "2 Ø3/8\": 1@5, 8@12.5, resto @25 cm"

def columnas_dwg():
    E = json.load(open(os.path.join(AQUI, "col_ents.json")))
    out = {}
    for k, w in CELDAS.items():
        inn = lambda p: w[0] <= p[0] <= w[1] and w[2] <= p[1] <= w[3]
        rings = [e["c"] for e in E if e["t"] == "CIRCLE" and e["layer"] == "TEXTO" and abs(e["r"] - 0.0373) < 1e-3 and inn(e["c"])]
        pts = []
        for e in E:
            if e["t"] in ("CIRCLE", "HATCHARC") and round(e["r"], 4) in (0.008, 0.0095, 0.0112) and inn(e["c"]):
                if all(math.dist(e["c"], p) > 0.005 for p in pts): pts.append(e["c"])
        bars = []
        for p in pts:
            d = "3/4" if any(math.dist(p, r) < 0.02 for r in rings) else "5/8"; bars.append([p[0], p[1], d])
        for r in rings:
            if all(math.dist(r, p) > 0.02 for p in pts): bars.append([r[0], r[1], "3/4"])
        # contorno
        segs = [(e["a"], e["b"]) for e in E if e["t"] == "LINE" and e["layer"] == "Columna" and inn(e["a"]) and inn(e["b"])]
        for e in E:
            if e["t"] == "LWPOLYLINE" and e["layer"] == "Columna" and all(inn(p) for p in e["pts"]):
                P = e["pts"]; segs += [(P[i], P[i + 1]) for i in range(len(P) - 1)]
        est = [(e["a"], e["b"]) for e in E if e["t"] == "LINE" and e["layer"] == "estribos" and inn(e["a"]) and inn(e["b"])]
        xs = [p[0] for s in segs for p in s]; ys = [p[1] for s in segs for p in s]
        cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
        rel = lambda p: [p[0] - cx, p[1] - cy]
        out[k] = dict(barras=[rel(b[:2]) + [b[2]] for b in bars], contorno=[[rel(a), rel(b)] for a, b in segs],
                      estribos=[[rel(a), rel(b)] for a, b in est], rotulo=ROTULO[k])
    return out

def _dentro(rects, x, y):
    return any(r[0] - 1e-6 <= x <= r[2] + 1e-6 and r[1] - 1e-6 <= y <= r[3] + 1e-6 for r in rects)

TRANSF = [lambda x, y: (x, y), lambda x, y: (-y, x), lambda x, y: (-x, -y), lambda x, y: (y, -x),
          lambda x, y: (-x, y), lambda x, y: (y, x), lambda x, y: (x, -y), lambda x, y: (-y, -x)]

def barras_modelo(rects, celda, D=None):
    """Barras (x, y, área) en el sistema de la sección del modelo, con la simetría que mejor calza el contorno."""
    D = D or columnas_dwg(); c = D[celda]
    # muestreo del contorno del dibujo: puntos dentro del polígono (por rayos)
    segs = c["contorno"]
    def dentro_dib(x, y):
        n = 0
        for (a, b) in segs:
            if (a[1] > y) != (b[1] > y):
                xi = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
                if xi > x: n += 1
        return n % 2 == 1
    g = np.linspace(-0.4, 0.4, 41); mejor = None
    for k, T in enumerate(TRANSF):
        err = 0
        for x in g:
            for y in g:
                u, v = T(x, y)
                err += dentro_dib(x, y) != _dentro(rects, u, v)
        bars_ok = all(_dentro(rects, *T(b[0], b[1])) for b in c["barras"])
        sc = err + (0 if bars_ok else 10000)
        if mejor is None or sc < mejor[0]: mejor = (sc, k)
    T = TRANSF[mejor[1]]
    return [(*T(b[0], b[1]), AB[b[2]], b[2]) for b in c["barras"]], mejor

# ---------------------------------------------------------------- vigas (lámina E-02-03)
# capas: lista de (texto, capa) con capa 1 = junto a la cara, 2 = segunda capa
VIGAS = {
    "X": dict(nombre="V-100 / V-101 (30×50), ejes 1 y 3", b=0.30, h=0.50,
              apoyo_sup=[("3Ø5/8", 1), ("2Ø1/2", 2)], apoyo_inf=[("3Ø5/8", 1)],
              centro_sup=[("3Ø5/8", 1)], centro_inf=[("3Ø5/8", 1)],
              estribos="Ø3/8\": 1@5, 7@15, resto @20 cm", s_conf=0.15, cortes=("2-2", "1-1"),
              bastones="2Ø1/2\" en apoyos, L = 1.20 m a cada lado"),
    "Y_BDE": dict(nombre="V-103 (30×60), ejes B, D y E", b=0.30, h=0.60,
                  apoyo_sup=[("3Ø5/8+2Ø3/4", 1), ("3Ø3/4", 2)], apoyo_inf=[("3Ø5/8", 1)],
                  centro_sup=[("3Ø5/8", 1)], centro_inf=[("3Ø5/8", 1), ("2Ø5/8", 2)],
                  estribos="Ø3/8\": 1@5, 20@10, resto @20 cm", s_conf=0.10, cortes=("4-4", "3-3"),
                  bastones="2Ø3/4\" + 3Ø3/4\" en apoyos (2.75 m hacia el tramo, 1.70 m hacia el volado); 2Ø5/8\" inferior central L = 4.50 m"),
    "Y_ACF": dict(nombre="V-102 (ejes A y F) y V-104 (eje C) (30×60)", b=0.30, h=0.60,
                  apoyo_sup=[("3Ø5/8+1Ø3/4", 1), ("3Ø3/4", 2)], apoyo_inf=[("3Ø5/8", 1)],
                  centro_sup=[("3Ø5/8", 1)], centro_inf=[("3Ø5/8", 1), ("2Ø1/2", 2)],
                  estribos="Ø3/8\": 1@5, 10@10, resto @20 cm", s_conf=0.10, cortes=("6-6", "5-5"),
                  bastones="1Ø3/4\" + 3Ø3/4\" en apoyos (0.85 a 1.25 m); 2Ø1/2\" inferior central L = 2.00 m"),
}
def As_txt(t):
    A = 0.0; n = 0
    for p in t.split("+"):
        m, d = p.split("Ø"); A += int(m) * AB[d.strip('"')]; n += int(m)
    return A, n

if __name__ == "__main__":
    D = columnas_dwg()
    for k, v in D.items():
        n34 = sum(1 for b in v["barras"] if b[2] == "3/4"); n58 = len(v["barras"]) - n34
        print(k, "dibujo:", f"{n34}Ø3/4+{n58}Ø5/8", "rótulo:", v["rotulo"], "estribos:", len(v["estribos"]))
    json.dump(D, open(os.path.join(AQUI, "columnas_modulo2A.json"), "w"), indent=1)
