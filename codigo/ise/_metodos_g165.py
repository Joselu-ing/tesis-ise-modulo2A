import json, os, desempeno_metodos as DM
CASOS = DM.CASOS + [(3, "ff3d", "E12"), (3, "ff3d", "E123")]
tabla = {}
for n, b, rf in CASOS:
    R = DM.pushover(n, b, rf); tabla[R["tag"]] = DM.evaluar_todo(R); print("metodos", R["tag"], flush=True)
limpio = {k: {s: {m: {kk: vv for kk, vv in e.items() if kk != "hist"} for m, e in d.items()} for s, d in v.items()} for k, v in tabla.items()}
json.dump(limpio, open(os.path.join(DM.RES, "comparacion.json"), "w"), indent=1, default=float); print("FIN metodos")
