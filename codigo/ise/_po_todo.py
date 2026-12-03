import sensibilidad as S, os, time, sys
tareas = []
for n in (3, 2):
    tareas += [("gazetas", n, None, "ise"), ("base", n, None, "rigida")]
    tareas += [(v[0], n, None, "ise") for v in S.VAR if v[0] != "H45"]
tareas += [("base", 3, "E1", "ise"), ("base", 3, "E12", "ise"), ("base", 3, "E1", "rigida"), ("base", 3, "E12", "rigida")]
for n in (3, 2): tareas.append(("H45", n, None, "ise"))
for nm, n, rf, b in tareas:
    if nm == "H45":
        while not os.path.exists("freefem/m3d/K3d_rellenoZ_H45_h050.txt"): time.sleep(15)
    try:
        r = S.po(nm, n, rf, b); de = r["niveles"]["DE"]
        print(r["nombre"], n, f"T={r['T']:.3f} Ke={r['Ke']:.0f} DE dmax={de['dmax']*100 if de['dmax'] else float('nan'):.3f}% {de['nivel_txt']} ({r['seg']} s)", flush=True)
    except Exception as e: print("ERROR", nm, n, rf, b, e, flush=True)
