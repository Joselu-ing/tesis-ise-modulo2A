import sys, os, io, contextlib, warnings, pickle; warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd
import e030_ops as e, figuras_tesis as ft, validacion_etabs as v
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 300)
p = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=8, ecc=0.05, ortogonal=0.30, amort=0.05, Vmin=0.80,
         fac_deriva=0.75, lim_deriva=0.007, lim_piso_blando=0.70, lim_torsion=1.30)
ft.UNIDADES["sistema"] = "tecnico"; ft.estilo_tesis()
ARCH = v.buscar_tablas_etabs(nombres=["TABLAS.xlsx", "TABLAS_2P.xlsx"]); print(ARCH)
print(pd.DataFrame([v.huella_etabs(r) for r in ARCH.values()], index=list(ARCH)).round(3).to_string())
SCR = {"2N": ("Modulo2A_2N_autonomo.py", "2 niveles (actual)"), "3N": ("Modulo2A_3N_autonomo.py", "3 niveles (+1 nivel)")}
ETABS, COMP, MOD = {}, {}, {}
for k, f in sorted(ARCH.items()):
    E = v.resultados_etabs(v.leer_etabs(f)); ETABS[k] = E
    rev = v.revisar_etabs(E, p); E["revision"] = rev; print("REVISION", k); print(rev if len(rev) else "sin observaciones")
    with contextlib.redirect_stdout(io.StringIO()):
        M = e.analisis_E030(*SCR[k], p)
    MOD[k] = M
    C = v.comparar(E, M, p); COMP[k] = C
    print("==== RESUMEN", k); print(v.resumen_validacion(C).round(3).to_string())
    t = C["tabla"]; print(t.round(4).to_string())
os.makedirs("validacion", exist_ok=True)
for k, C in COMP.items():
    idx, om = v.generar_validacion(C, k, carpeta=f"validacion/figuras_{k}", mostrar=False, protegidos=list(ARCH.values()))
    print(k, "omitidas:", om); print(v.exportar_validacion(C, f"validacion/Validacion_ETABS_OpenSees_{k}.xlsx", ETABS[k]["revision"]))
pickle.dump({k: COMP[k]["tabla"] for k in COMP}, open("comp_tablas.pkl", "wb"))
# Excel completo para figuras de tesis
A, B = MOD["2N"], MOD["3N"]
print(ft.exportar_excel(A, B, p, "Modulo2A_resultados_S2.xlsx"))
