"""Resistencias mínimas (f'ce y fye x 0.75, Ec con la resistencia esperada) y patrón uniforme, 3N, X e Y."""
import warnings, sys, os, time, pickle, math; warnings.filterwarnings("ignore")
import edificio2d as E, pushover2d as P2, desempeno as DS, numpy as np
_datos = P2.datos
def datos_Ec_esperado(n):
    ns = _datos(n); ns["Ec"] = 15000 * math.sqrt(ns["FC"] * 1.50) * 10; ns["Gc"] = ns["Ec"] / (2 * (1 + ns["NU"])); return ns
P2.datos = datos_Ec_esperado
K0 = (P2.MAT["k_fc"], P2.MAT["k_fy"])
out = {}
for caso in ("min", "unif"):
    for d in ("X", "Y"):
        for nom, base in (("C3", "rigida"), ("C4", "ise")):
            f = f"res2d_minunif/{caso}_{nom}_{d}.pkl"
            if os.path.exists(f): R = pickle.load(open(f, "rb"))
            else:
                if caso == "min": P2.MAT["k_fc"], P2.MAT["k_fy"] = 0.75 * K0[0], 0.75 * K0[1]
                else: P2.MAT["k_fc"], P2.MAT["k_fy"] = K0
                t0 = time.time()
                I = E.modelo(3, d, base, 1.0); E.modal(I); c = E.pushover(I, patron=("uniforme" if caso == "unif" else "modal"))
                iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu); bl["causa"] = causa
                R = {k: I[k] for k in ("n_niv","dir","base","factor_k","Z","NIV","H","W","masa","T","phi","PF","alfa","m","curva","pisos","rot","base_u","base_u0","base_w0","base_y0","rotulas","marcos","resortes")}
                R.update(caso=nom, iu=iu, bil=bl, MON={k: v for k, v in E.MON.items()})
                pickle.dump(R, open(f, "wb")); P2.MAT["k_fc"], P2.MAT["k_fy"] = K0
            Ev = DS.evaluar(R)
            out[(caso, nom, d)] = dict(Vmax=R["bil"]["Vmax"], Ke=R["bil"]["Ke"], **{s: (Ev[s]["droof"], Ev[s]["dmax"], Ev[s]["nivel_txt"], Ev[s]["n_estado"]) for s in Ev if Ev[s]["ok"]})
            print(caso, nom, d, "Vmax %.0f Ke %.0f" % (R["bil"]["Vmax"], R["bil"]["Ke"]), {s: ("%.2f cm %.2f%% %s %s" % (v[0]*100, v[1]*100, v[2][:4], v[3])) for s, v in out[(caso, nom, d)].items() if s in ("SE","DE","ME")}, flush=True)
pickle.dump(out, open("res2d_minunif/resumen.pkl", "wb"))
