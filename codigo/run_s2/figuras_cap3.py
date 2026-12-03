"""Figuras del análisis E.030 y de la verificación con ETABS, con los nombres de archivo de la tesis.

Uso (desde esta carpeta):  PYTHONPATH=../estilo python figuras_cap3.py
Requiere res_irreg/Modulo2A_resultados_S2.xlsx (lo genera figs_irreg.py) y TABLAS.xlsx / TABLAS_2P.xlsx (exportadas de ETABS).
"""
import io, contextlib, warnings, os
warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import e030_ops as e, figuras_tesis as ft, validacion_etabs as v

os.makedirs("figuras", exist_ok=True)
ft.UNIDADES["sistema"] = "tecnico"; ft.estilo_tesis()
# La tesis usa el caso irregular (R = 4.5), que genera figs_irreg.py en res_irreg/
XLSX = "res_irreg/Modulo2A_resultados_S2.xlsx"
R = ft.leer_excel(XLSX)


def guardar(fig, nombre):
    if fig is None:
        print("omitida", nombre); return
    fig.savefig(f"figuras/{nombre}.pdf"); plt.close(fig); print("ok", nombre)


for fn, nombre in ((ft.fig_espectro, "espectro_e030"), (ft.fig_modelo_3d, "modelo_3d"), (ft.fig_modos_3d, "modos_3d"),
                   (ft.fig_periodos, "periodos_masa"), (ft.fig_mac, "mac_2n_3n"), (ft.fig_formas_altura, "formas_altura"),
                   (ft.fig_derivas, "derivas_2n_3n"), (ft.fig_rigidez, "rigidez_entrepiso"), (ft.fig_cm_cr, "cm_cr"),
                   (ft.fig_cortantes, "cortantes"), (ft.fig_torsion, "torsion")):
    guardar(fn(R), nombre)

p = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=8, ecc=0.05, ortogonal=0.30, amort=0.05, Vmin=0.80,
         fac_deriva=0.75, lim_deriva=0.007, lim_piso_blando=0.70, lim_torsion=1.30)
for clave, tablas, modelo in (("3n", "TABLAS.xlsx", "Modulo2A_3N_autonomo.py"), ("2n", "TABLAS_2P.xlsx", "Modulo2A_2N_autonomo.py")):
    T = v.leer_etabs(tablas)
    # mismos casos de ETABS que run2.py (los casos con excentricidad se informan aparte)
    casos = {"estatico": {"X": "SISMO ESTATICO XX", "Y": "SISMO ESTATICO YY"},
             "dinamico": {"X": "SISMO DINAMICO XX", "Y": "SISMO DINAMICO YY-1"}}
    E = v.resultados_etabs(T, casos=casos)
    with contextlib.redirect_stdout(io.StringIO()):
        M = e.analisis_E030(modelo, clave.upper(), p)
    C = v.comparar(E, M, p)
    if clave == "3n":
        guardar(v.fig_val_periodos(C, "3N"), "val_3n_periodos")
        guardar(v.fig_val_mac(C), "val_3n_mac")
        guardar(v.fig_val_derivas(C, "3N"), "val_3n_derivas")
        guardar(v.fig_val_estatico(C, "3N"), "val_3n_estatico")
    guardar(v.fig_val_resumen(C), f"val_{clave}_resumen")
