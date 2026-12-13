"""Pushover con ISE y G/G0 = 0.60 (Tabla 8-1 de la ASCE 41-23 para el sismo de diseño)."""
import warnings, os, pickle; warnings.filterwarnings("ignore")
import edificio2d as E, pushover2d as P2, desempeno as DS
os.makedirs("res2d_gg060", exist_ok=True)
P2.SUELO["G_G0"] = 0.60
for nom, n in (("C2", 2), ("C4", 3)):
    for d in ("X", "Y"):
        f = f"res2d_gg060/{nom}_{d}.pkl"
        if os.path.exists(f): R = pickle.load(open(f, "rb"))
        else:
            I = E.modelo(n, d, "ise", 1.0); E.modal(I); c = E.pushover(I)
            iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu); bl["causa"] = causa
            R = {k: I[k] for k in ("n_niv","dir","base","factor_k","Z","NIV","H","W","masa","T","phi","PF","alfa","m","curva","pisos","rot","base_u","base_u0","base_w0","base_y0","rotulas","marcos","resortes")}
            R.update(caso=nom, iu=iu, bil=bl, MON={k: v for k, v in E.MON.items()}); pickle.dump(R, open(f, "wb"))
        Ev = DS.evaluar(R); R0 = pickle.load(open(f"res2d/{nom}_{d}.pkl", "rb"))
        print(nom, d, "T %.3f (%.3f) Ke %.0f (%.0f) Vmax %.0f (%.0f)" % (R["T"][0], R0["T"][0], R["bil"]["Ke"], R0["bil"]["Ke"], R["bil"]["Vmax"], R0["bil"]["Vmax"]),
              {s: "%.2f cm %.2f%% %s %s" % (e["droof"]*100, e["dmax"]*100, e["nivel_txt"][:4], e["n_estado"]) for s, e in Ev.items() if e["ok"]}, flush=True)
