# Pushover 2D (fibras) con ISE y zapatas sobre lecho de Winkler sin tracción con techo qc (ASCE 41-23 cap. 8, método 2)
import sys, pickle, warnings, numpy as np; warnings.filterwarnings("ignore")
sys.path.insert(0, "../ise"); import openseespy.opensees as ops, edificio2d as E, pushover2d as P2
n, d = int(sys.argv[1]), sys.argv[2]
E.WINKLER = dict(qc=3 * 29.8, gs=1.65, gc=2.4, H=0.60, Df=2.30, n=12)
HIST = []; orig = E._estado_rotulas
def zap(info):
    out = []
    for p, (nr, ng) in zip(info["bases_pt"], info["bases"]):
        F = [(ops.eleResponse(el, "basicForce")[0], x) for el, x in info["winkler"][p]]   # fuerza en el resorte (+ tracción)
        N = -sum(f for f, x in F); M = -sum(f * x for f, x in F)
        nc = sum(1 for f, x in F if f < -1e-6)
        out.append((ops.nodeDisp(nr, 3), M, N, nc / len(F), ops.nodeDisp(nr, 2)))
    return out
def captura(info): HIST.append(zap(info)); return orig(info)
E._estado_rotulas = captura
I = E.modelo(n, d, "ise"); G0 = zap(I); E.modal(I); c = E.pushover(I)
iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu); bl["causa"] = causa
keep = {k: I[k] for k in ("n_niv","dir","base","Z","NIV","H","W","masa","T","phi","PF","alfa","curva","pisos","rot","base_u",
                          "base_u0","base_w0","base_y0","rotulas","modelo") if k in I}
keep.update(caso=f"cab{n}N", n=n, iu=iu, bil=bl, MON={k: v for k, v in E.MON.items()},
            zap=dict(puntos=I["bases_pt"], grav=G0, hist=HIST, res={p: {k: v for k, v in I["resortes"][p].items()} for p in I["bases_pt"]}))
pickle.dump(keep, open(f"../zap/cab_{n}N_{d}.pkl", "wb"))
print(n, d, f"T1={I['T'][0]:.3f} Vmax={bl['Vmax']:.1f} {causa} err_axial={I['err_axial']:.3f}", flush=True)
