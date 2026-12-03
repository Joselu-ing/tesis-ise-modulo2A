# Fuerzas en los resortes de cimentación a lo largo del pushover (modelo 2D de fibras, ISE de referencia)
import sys, json, warnings, numpy as np; warnings.filterwarnings("ignore")
sys.path.insert(0, "../ise"); import openseespy.opensees as ops, edificio2d as E
HIST = []; orig = E._estado_rotulas
def captura(info):
    HIST.append([list(ops.nodeReaction(gn)) for n, gn in info["bases"]]); return orig(info)
E._estado_rotulas = captura
out = {}
for n, d in ((3, "Y"), (3, "X"), (2, "Y"), (2, "X")):
    HIST.clear(); I = E.modelo(n, d, "ise"); E.modal(I)
    # reacciones de gravedad (antes del pushover)
    ops.reactions(); G = [list(ops.nodeReaction(gn)) for nn, gn in I["bases"]]
    c = E.pushover(I)
    out[f"{n}N_{d}"] = dict(puntos=I["bases_pt"], grav=G, hist=HIST[:], curva=np.asarray(c).tolist())
    print(n, d, len(HIST), len(c), flush=True)
json.dump(out, open("../zap/reac_pushover.json", "w"))
