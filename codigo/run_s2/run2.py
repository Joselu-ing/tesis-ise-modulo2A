import sys, os, io, contextlib, warnings, pickle; warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd
import e030_ops as e, figuras_tesis as ft, validacion_etabs as v
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 300)
p = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=8, ecc=0.05, ortogonal=0.30, amort=0.05, Vmin=0.80,
         fac_deriva=0.75, lim_deriva=0.007, lim_piso_blando=0.70, lim_torsion=1.30)
ARCH = {"2N": "TABLAS_2P.xlsx", "3N": "TABLAS.xlsx"}
SCR = {"2N": ("Modulo2A_2N_autonomo.py", "2 niveles (actual)"), "3N": ("Modulo2A_3N_autonomo.py", "3 niveles (+1 nivel)")}
CAS = {"estatico": {"X": "SISMO ESTATICO XX", "Y": "SISMO ESTATICO YY"}, "dinamico": {"X": "SISMO DINAMICO XX", "Y": "SISMO DINAMICO YY-1"}}
MOD = {}
pickle.dump({k: None for k in MOD}, open("dummy.pkl","wb"))
ETABS, COMP = {}, {}
for k, f in ARCH.items():
    E = v.resultados_etabs(v.leer_etabs(f), casos=CAS); ETABS[k] = E; E["revision"] = v.revisar_etabs(E, p)
    with contextlib.redirect_stdout(io.StringIO()):
        MOD[k] = e.analisis_E030(*SCR[k], p)
    C = v.comparar(E, MOD[k], p); COMP[k] = C
    print("==== RESUMEN", k, E["casos"]); print(v.resumen_validacion(C).round(3).to_string())
import shutil
if os.path.isdir("validacion"): shutil.rmtree("validacion")
os.makedirs("validacion", exist_ok=True)
for k, C in COMP.items():
    idx, om = v.generar_validacion(C, k, carpeta=f"validacion/figuras_{k}", mostrar=False, protegidos=list(ARCH.values()))
    print(k, "omitidas:", om); v.exportar_validacion(C, f"validacion/Validacion_ETABS_OpenSees_{k}.xlsx", ETABS[k]["revision"])
    C["tabla"].to_pickle(f"validacion/tabla_{k}.pkl")
# también los casos con excentricidad (DINAMICO_X / DINAMICO_Y) para informar
for k, f in ARCH.items():
    E2 = v.resultados_etabs(v.leer_etabs(f), casos={"estatico": CAS["estatico"], "dinamico": {"X": "DINAMICO_X", "Y": "DINAMICO_Y"}})
    print("ECC", k, (6*E2["pisos"][["Δel din X", "Δel din Y"]]).round(4).to_string(), E2["pisos"][["V din X (tf)", "V din Y (tf)"]].round(2).to_string())
    E1 = ETABS[k]; print("SIN ECC 100/30", k, (6*E1["pisos"][["Δel din X", "Δel din Y"]]).round(4).to_string(), E1["pisos"][["V din X (tf)", "V din Y (tf)"]].round(2).to_string())
import pickle
for k, M in MOD.items():
    print("OPS", k, [np.round(6*np.array(M["din"][d]["deriva"]),4).tolist() for d in (0,1)])
os.makedirs("res", exist_ok=True)
print(ft.exportar_excel(MOD["2N"], MOD["3N"], p, "res/Modulo2A_resultados_S2.xlsx"))
