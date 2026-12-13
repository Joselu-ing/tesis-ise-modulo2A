import os, json, pushover2d as P2, desempeno_metodos as DM
P2.SUELO["d_lateral"] = 0.60
DM.RES = os.path.join(DM.RES, "d60"); os.makedirs(DM.RES, exist_ok=True)
out = {}
for n in (3, 2):
    R = DM.pushover(n, "gazetas"); E = DM.evaluar_todo(R)
    out[n] = {s: {m: {k: v for k, v in e.items() if k != "hist"} for m, e in d.items()} for s, d in E.items()}
    print("d60", n, R["T"][0], {m: (round(e["dmax"]*100, 2), e["nivel_txt"]) for m, e in E["DE"].items() if e["ok"]}, flush=True)
json.dump(out, open(os.path.join(DM.RES, "comparacion_d60.json"), "w"), indent=1, default=float)
