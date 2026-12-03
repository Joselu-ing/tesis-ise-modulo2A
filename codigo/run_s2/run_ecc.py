import io, contextlib, warnings; warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd, e030_ops as e, validacion_etabs as v
base = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=8, ecc=0.05, amort=0.05, Vmin=0.80, fac_deriva=0.75, lim_deriva=0.007, lim_piso_blando=0.70, lim_torsion=1.30)
for k, f, scr in (("2N","TABLAS_2P.xlsx","Modulo2A_2N_autonomo.py"),("3N","TABLAS.xlsx","Modulo2A_3N_autonomo.py")):
    E = v.resultados_etabs(v.leer_etabs(f), casos={"estatico":{"X":"SISMO ESTATICO XX","Y":"SISMO ESTATICO YY"},"dinamico":{"X":"DINAMICO_X","Y":"DINAMICO_Y"}})
    p = dict(base, ortogonal=0.0, ecc_din=True)
    with contextlib.redirect_stdout(io.StringIO()): M = e.analisis_E030(scr, k, p)
    for d, D in ((0,"X"),(1,"Y")):
        eo = np.array(E["pisos"][f"Δel din {D}"]); oo = np.array(M["din"][d]["deriva"])
        print(k, D, "ETABS(ecc)", np.round(eo,6), "OPS(ecc)", np.round(oo,6), "err%", np.round(100*(oo/eo-1),2), "V", np.round(M["din"][d]["V"],2), np.round(E["pisos"][f"V din {D} (tf)"].to_numpy(),2))
    p3 = dict(base, ortogonal=0.30, ecc_din=True)
    with contextlib.redirect_stdout(io.StringIO()): M3 = e.analisis_E030(scr, k, p3)
    print(k, "E.030 (100/30 + ecc) deriva inelástica X,Y:", [np.round(6*np.array(M3["din"][d]["deriva"]),4).tolist() for d in (0,1)], "V", [np.round(M3["din"][d]["V"],2).tolist() for d in (0,1)])
