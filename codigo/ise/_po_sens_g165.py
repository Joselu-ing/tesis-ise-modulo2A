import sensibilidad as S
for n in (3, 2):
    for nm in [v[0] for v in S.VAR]: r = S.po(nm, n); print("po", nm, n, r["niveles"]["DE"]["dmax"], flush=True)
    S.po("gazetas", n); S.po("base", n, base="rigida")
for rf in ("E12", "E1"):
    S.po("base", 3, refuerzo=rf); S.po("base", 3, refuerzo=rf, base="rigida")
print("FIN po_sens")
