import io, contextlib, warnings, os, shutil; warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd, e030_ops as e, figuras_tesis as ft
p = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=4.5, ecc=0.05, ortogonal=0.30, ecc_din=True, amort=0.05, Vmin=0.90,
         fac_deriva=0.85, lim_deriva=0.007, lim_piso_blando=0.70, lim_torsion=1.30)
ft.UNIDADES["sistema"] = "tecnico"; ft.estilo_tesis()
with contextlib.redirect_stdout(io.StringIO()):
    A = e.analisis_E030("Modulo2A_2N_autonomo.py", "2 niveles (actual)", p)
    B = e.analisis_E030("Modulo2A_3N_autonomo.py", "3 niveles (+1 nivel)", p)
for M in (A, B):
    print(M["nombre"]); print(e.tabla_derivas(M, p).round(4).to_string()); print(e.tabla_pisos(M, p).T.round(4).to_string()); print(e.verificaciones(M, p).to_string())
print(e.comparar_periodos(A, B, n=6).round(3).to_string())
if os.path.exists("res_irreg/Modulo2A_resultados_S2.xlsx"): os.remove("res_irreg/Modulo2A_resultados_S2.xlsx")
ruta = ft.exportar_excel(A, B, p, "res_irreg/Modulo2A_resultados_S2.xlsx"); print(ruta)
R = ft.leer_excel(ruta); print(ft.revisar_datos(R).to_string())
if os.path.isdir("res_irreg/figuras_tesis"): shutil.rmtree("res_irreg/figuras_tesis")
idx, om = ft.generar_todas(R, carpeta="res_irreg/figuras_tesis"); print("omitidas", om); print(idx.to_string())
