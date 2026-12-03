# -*- coding: utf-8 -*-
"""Armado del expediente de liquidación (láminas E-02-02 y E-02-03) para los modelos de fibras.
Columnas: barras en su posición del plano (columnas_modulo2A.json, leído de los planos del expediente técnico de liquidación) llevadas al sistema de cada
sección del modelo; si el número de barras dibujadas difiere del rótulo, el área de las Ø5/8" se ajusta al rótulo.
Vigas: capas de acero de los cortes 1-1 a 6-6."""
import json, os, math
import numpy as np
AQUI = os.path.dirname(os.path.abspath(__file__))
AB = {"3/8": 0.71e-4, "1/2": 1.29e-4, "5/8": 1.99e-4, "3/4": 2.84e-4, "1": 5.10e-4}
DB = {"3/8": 0.0095, "1/2": 0.0127, "5/8": 0.0159, "3/4": 0.0191, "1": 0.0254}
_D = json.load(open(os.path.join(AQUI, "columnas_modulo2A.json")))
CELDA = {"CL": "C1", "CT": "C2", "CR": "C3"}
TRANSF = [lambda x, y: (x, y), lambda x, y: (-y, x), lambda x, y: (-x, -y), lambda x, y: (y, -x),
          lambda x, y: (-x, y), lambda x, y: (y, x), lambda x, y: (x, -y), lambda x, y: (-y, -x)]
def _dentro(rects, x, y):
    return any(r[0] - 1e-6 <= x <= r[2] + 1e-6 and r[1] - 1e-6 <= y <= r[3] + 1e-6 for r in rects)
def _num(t, d):
    for p in t.split("+"):
        m, dd = p.split("Ø")
        if dd.strip('"') == d: return int(m)
    return 0
_cache = {}
def barras_columna(sec_nombre, rects, nivel):
    """(x, y, área, Ø) de las barras de la columna en el sistema de la sección del modelo; nivel 3 = nivel 2."""
    celda = f"{CELDA[sec_nombre[:2].upper()]}_{1 if nivel <= 1 else 2}"
    key = (sec_nombre, celda)
    if key in _cache: return _cache[key]
    c = _D[celda]; segs = c["contorno"]
    def dentro_dib(x, y):
        n = 0
        for (a, b) in segs:
            if (a[1] > y) != (b[1] > y):
                if a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]) > x: n += 1
        return n % 2 == 1
    g = np.linspace(-0.4, 0.4, 33); mejor = None
    for k, T in enumerate(TRANSF):
        err = sum(dentro_dib(x, y) != _dentro(rects, *T(x, y)) for x in g for y in g)
        ok = all(_dentro(rects, *T(b[0], b[1])) for b in c["barras"])
        sc = err + (0 if ok else 10 ** 6)
        if mejor is None or sc < mejor[0]: mejor = (sc, k)
    T = TRANSF[mejor[1]]
    n58_rot = _num(c["rotulo"], "5/8"); n58_dib = sum(1 for b in c["barras"] if b[2] == "5/8")
    f58 = n58_rot / n58_dib if n58_dib else 1.0
    out = [(*T(b[0], b[1]), AB[b[2]] * (f58 if b[2] == "5/8" else 1.0), b[2]) for b in c["barras"]]
    _cache[key] = out
    return out

VIGAS = {
    "X":     dict(apoyo_sup=[("3Ø5/8", 1), ("2Ø1/2", 2)], apoyo_inf=[("3Ø5/8", 1)], centro_sup=[("3Ø5/8", 1)], centro_inf=[("3Ø5/8", 1)], s=0.15),
    "Y_BDE": dict(apoyo_sup=[("3Ø5/8+2Ø3/4", 1), ("3Ø3/4", 2)], apoyo_inf=[("3Ø5/8", 1)], centro_sup=[("3Ø5/8", 1)], centro_inf=[("3Ø5/8", 1), ("2Ø5/8", 2)], s=0.10),
    "Y_ACF": dict(apoyo_sup=[("3Ø5/8+1Ø3/4", 1), ("3Ø3/4", 2)], apoyo_inf=[("3Ø5/8", 1)], centro_sup=[("3Ø5/8", 1)], centro_inf=[("3Ø5/8", 1), ("2Ø1/2", 2)], s=0.10),
}
def capas_viga(tipo, zona, h, recub=0.04, de=0.0095):
    """Lista (y, As) de las capas de acero de una viga: zona = 'apoyo' o 'centro'; y desde el eje de la sección."""
    v = VIGAS[tipo]; out = []
    for cara, signo in (("sup", 1), ("inf", -1)):
        for t, capa in v[f"{zona}_{cara}"]:
            A = 0.0; dmax = 0.0
            for p in t.split("+"):
                m, d = p.split("Ø"); A += int(m) * AB[d]; dmax = max(dmax, DB[d])
            d1 = recub + de + dmax / 2 + (capa - 1) * (0.025 + dmax)
            out.append((signo * (h / 2 - d1), A))
    return out
