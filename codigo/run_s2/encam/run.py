import io, contextlib, warnings, sys, os, pickle; warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, e030_ops as e
p = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=4.5, ecc=0.05, ortogonal=0.30, ecc_din=True, amort=0.05, Vmin=0.90,
         fac_deriva=0.85, lim_deriva=0.007, lim_piso_blando=0.70, lim_torsion=1.30)
out = {}
for nom in sys.argv[1].split(","):
    scr = "Modulo2A_3N_autonomo.py" if nom == "orig" else f"encam/M3N_{nom}.py"
    with contextlib.redirect_stdout(io.StringIO()): M = e.analisis_E030(scr, nom, p)
    t = e.tabla_derivas(M, p); v = e.verificaciones(M, p)
    T = [M["est"][d]["T"] for d in (0, 1)]
    out[nom] = dict(der=t, T=T, P=M["P"].sum(), K=M["K"], V=[M["din"][d]["V"][0]*M["escala"][d] for d in (0,1)])
    print("==", nom, "T", np.round(T, 3), "P", round(M["P"].sum(), 1))
    print(t[["Δ inelástica X", "Δ inelástica Y", "¿Cumple X?", "¿Cumple Y?"]].round(4).to_string(), flush=True)
pickle.dump(out, open(f"encam/res_{sys.argv[1].replace(',','_')}.pkl", "wb"))
