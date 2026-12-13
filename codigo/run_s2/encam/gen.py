import sys
src = open("Modulo2A_3N_autonomo.py").read()
def patch(pisos, e):
    blk = f'''
# --- encamisado: pisos {pisos}, espesor {e} m por lado ---
_ENC_PISOS, _ENC_E = {pisos!r}, {e}
for _n in [c[3] for c in COLUMNAS if c[2] in _ENC_PISOS]:
    _s = SECCIONES[_n]; _k = "ENC " + _n
    if _k in SECCIONES: continue
    if _s["tipo"] == "rect": SECCIONES[_k] = dict(tipo="rect", b=_s["b"] + 2*_ENC_E, h=_s["h"] + 2*_ENC_E)
    else:
        from shapely.geometry import box as _box; from shapely.ops import unary_union as _uu
        _g = _uu([_box(*r) for r in _s["rects"]]).buffer(_ENC_E, join_style=2)
        _xs = sorted(set(round(x, 6) for x, y in _g.exterior.coords)); _nr = []
        for _a, _b in zip(_xs[:-1], _xs[1:]):
            _i = _g.intersection(_box(_a, -9, _b, 9))
            for _p in getattr(_i, "geoms", [_i]):
                if _p.area > 1e-9: _q = _p.bounds; _nr.append((_q[0], _q[1], _q[2], _q[3]))
        SECCIONES[_k] = dict(tipo="poli", rects=_nr)
COLUMNAS = [(c[0], c[1], c[2], ("ENC " + c[3]) if c[2] in _ENC_PISOS else c[3], c[4]) for c in COLUMNAS]
'''
    i = src.index("def _poligono")
    return src[:i] + blk + "\n" + src[i:]
for nom, pisos, e in [("E1", ["Story1"], 0.10), ("E12", ["Story1","Story2"], 0.10), ("E123", ["Story1","Story2","Story3"], 0.10),
                      ("E12g", ["Story1","Story2"], 0.15), ("E123g", ["Story1","Story2","Story3"], 0.15), ("E123gg", ["Story1","Story2","Story3"], 0.20)]:
    open(f"encam/M3N_{nom}.py", "w").write(patch(pisos, e))
