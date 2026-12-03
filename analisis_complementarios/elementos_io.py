"""Elementos que superan los criterios de aceptación en los puntos de desempeño (Tabla de elementos fuera de IO).
Usa resultados/pushover.pkl (pushovers.py) y deja resultados/elementos.json."""
import pickle, json, numpy as np
import comun
from sismo_ise import entrada, desempeno as DS
LX = {0.0: "A", 4.2: "B", 8.4: "C", 12.6: "D", 16.8: "E", 21.0: "F", 23.0: "G"}
LY = {3.0: "1", 7.1: "2", 11.2: "3", 0.0: "0"}
EST = ["elástico", "fluencia", "IO–LS", "LS–CP", ">CP"]
def etiqueta(d, r):
    P = d["PUNTOS"]
    if r["tipo"] == "COL":
        x, y = P[r["punto"]]; lab = "16" if r["punto"] == "16" else f"{LX[round(x,1)]}-{LY[round(y,1)]}"
        return f"Columna {lab}", "base" if r["extremo"] == "i" else "cabeza"
    v = next(v for v in d["VIGAS"] if v[0] == r["nombre"] and v[3] == r["piso"])
    (x1, y1), (x2, y2) = P[v[1]], P[v[2]]
    if abs(y1 - y2) < 1e-6:
        a, b = sorted([x1, x2]); ext = LX[round(a,1)] if r["extremo"] == "i" else LX[round(b,1)]
        return f"Viga eje {LY[round(y1,1)]}, tramo {LX[round(a,1)]}–{LX[round(b,1)]}", f"apoyo {ext}"
    a, b = sorted([y1, y2]); ext = LY[round(a,1)] if r["extremo"] == "i" else LY[round(b,1)]
    return f"Viga eje {LX[round(x1,1)]}, tramo {LY[round(a,1)]}–{LY[round(b,1)]}", f"apoyo {ext}"
out = {}
PP = pickle.load(open(comun.SAL / "pushover.pkl", "rb"))
for n in ("2N", "3N"):
    d = entrada.leer_excel(comun.excel(n)); c = DS.config(d); NIV = [p for p, _ in d["PISOS"]]
    for (nn, dr, b), v in PP.items():
        if nn != n: continue
        R, E = v["R"], v["E"]
        for s in ("DE", "ME", "ULT"):
            i = R["iu"] if s == "ULT" else E[s]["ATC-40"]["paso"]
            est, thp = DS.estados(R, i, c)
            filas = []
            for k, r in enumerate(R["rotulas"]):
                if est[k] < 1: continue
                el, pos = etiqueta(d, r); cr = DS.criterios(R, r, c)
                filas.append(dict(elem=el, pos=pos, tipo=r["tipo"], nivel=NIV.index(r["piso"]) + 1, estado=int(est[k]),
                                  thp=float(thp[k]), IO=cr["IO"], LS=cr["LS"], CP=cr["CP"], es=float(R["rot"][i][k, 0]), ec=float(R["rot"][i][k, 1])))
            out[f"{n}_{dr}_{b}_{s}"] = dict(droof=float(R["curva"][i, 0]), filas=filas, causa=R["bil"]["causa"] if s == "ULT" else "")
json.dump(out, open(comun.SAL / "elementos.json", "w"), indent=1)
for k, v in out.items():
    f = v["filas"]; tot = len(f)
    io = [x for x in f if x["estado"] >= 2]
    cnt = {(t, nv): sum(1 for x in f if x["tipo"] == t and x["nivel"] == nv) for t in ("COL", "VIGA") for nv in (1, 2, 3)}
    print(f"{k:18s} δ={100*v['droof']:.1f}cm fluencia={tot} " + " ".join(f"{t[0]}{nv}:{c}" for (t, nv), c in cnt.items() if c) + f" | ≥IO: {len(io)} {v['causa']}")
    for x in sorted(io, key=lambda x: -x["estado"]): print("     ", EST[x["estado"]], x["elem"], x["pos"], "nivel", x["nivel"], "θp=%.4f IO=%.4f LS=%.4f CP=%.4f εs=%.3f εc/εcu=%.2f" % (x["thp"], x["IO"], x["LS"], x["CP"], x["es"], x["ec"]))
