import os, sys
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, RAIZ)
RUTA_S2 = os.environ.get("RUTA_S2", os.path.join(RAIZ, "..", "run_s2"))
# Compara el análisis E.030 del paquete (desde el Excel) con el código usado en la tesis (scripts autónomos + e030_ops)
import sys, io, contextlib, warnings, json, numpy as np; warnings.filterwarnings("ignore")
sys.path.insert(0, RUTA_S2)
from sismo_ise import entrada, e030
import e030_ops as viejo
p_tesis = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=4.5, ecc=0.05, ortogonal=0.30, ecc_din=True, amort=0.05, Vmin=0.90,
               fac_deriva=0.85, lim_deriva=0.007, lim_piso_blando=0.70, lim_torsion=1.30)
def resumen(M, p):
    f = p["fac_deriva"] * p["R"]
    return {"T": list(M["T"][:6]), "P": list(M["P"]), "CR": [list(c) for c in M["CR"]],
            **{f"Vest_{D}": M["est"][d]["V"] for d, D in ((0, "X"), (1, "Y"))},
            **{f"Vdin_{D}": list(M["din"][d]["V"]) for d, D in ((0, "X"), (1, "Y"))},
            **{f"deriva_{D}": list(f * np.array(M["din"][d]["deriva"])) for d, D in ((0, "X"), (1, "Y"))},
            **{f"K_{D}": list(M["K"][d]) for d, D in ((0, "X"), (1, "Y"))},
            **{f"torsion_{D}": list(M["torsion"][d]) for d, D in ((0, "X"), (1, "Y"))},
            **{f"escala_{D}": M["escala"][d] for d, D in ((0, "X"), (1, "Y"))}}
informe = {}
for n in (2, 3):
    with contextlib.redirect_stdout(io.StringIO()):
        A = viejo.analisis_E030(f"{RUTA_S2}/Modulo2A_{n}N_autonomo.py", "tesis", p_tesis); ra = resumen(A, p_tesis)
        d = entrada.leer_excel(f"{RAIZ}/ejemplos/Modulo2A/Modulo2A_{n}N.xlsx"); p = e030.parametros(d)
        B = e030.analisis_E030(d, p); rb = resumen(B, p)
    err = {k: float(np.max(np.abs(np.array(ra[k], float) - np.array(rb[k], float)) / np.maximum(np.abs(np.array(ra[k], float)), 1e-9))) for k in ra}
    informe[f"{n}N"] = dict(err_rel_max=err, R=p["R"], tesis=ra, paquete=rb)
    print(f"{n} niveles: R = {p['R']}, error relativo máximo = {max(err.values()):.2e}")
    print(f"   T1..3 = {np.round(rb['T'][:3], 3)}  Vest = {rb['Vest_X']:.2f}  Vdin X/Y = {rb['Vdin_X'][0]:.2f}/{rb['Vdin_Y'][0]:.2f}  "
          f"deriva máx X/Y = {max(rb['deriva_X']):.4f}/{max(rb['deriva_Y']):.4f}  torsión X/Y = {max(rb['torsion_X']):.2f}/{max(rb['torsion_Y']):.2f}")
json.dump(informe, open(RAIZ + "/validacion/validacion_etapa1.json", "w"), indent=1, default=float)
