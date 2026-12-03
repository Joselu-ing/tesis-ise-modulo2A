import warnings, json; warnings.filterwarnings("ignore")
import global3d as G, openseespy.opensees as ops
out = {}
for n in (2, 3):
    M = G.construir(n, "rigida"); G.gravedad(M)
    pto = {c[0]: c[1] for c in M["COLUMNAS"]}
    res = {}
    for e, sub in M["SUBE"].items():
        it = M["ELEM"][e - 1]
        if it[3] != "COL": continue
        f = ops.eleResponse(sub[0], "localForce")      # N en el extremo i (compresión > 0)
        res[f"{pto[it[4]]}|{it[5]}"] = f[0]
    out[n] = res
json.dump(out, open("ax3d.json", "w"), indent=0)
print(sorted(out[3].items()))
