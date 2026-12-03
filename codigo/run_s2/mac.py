import io, contextlib, warnings; warnings.filterwarnings("ignore")
import os; os.makedirs("figuras", exist_ok=True)
import matplotlib; matplotlib.use("Agg")
import e030_ops as e, figuras_tesis as ft, validacion_etabs as v
ft.UNIDADES["sistema"]="tecnico"; ft.estilo_tesis()
R=ft.leer_excel("res/Modulo2A_resultados_S2.xlsx")
f=ft.fig_mac(R); f.suptitle(""); f._suptitle=None; f.savefig("figuras/mac_2n_3n.pdf")
p = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=8, ecc=0.05, ortogonal=0.30, amort=0.05, Vmin=0.80, fac_deriva=0.75, lim_deriva=0.007, lim_piso_blando=0.70, lim_torsion=1.30)
CAS = {"estatico": {"X": "SISMO ESTATICO XX", "Y": "SISMO ESTATICO YY"}, "dinamico": {"X": "SISMO DINAMICO XX", "Y": "SISMO DINAMICO YY-1"}}
E = v.resultados_etabs(v.leer_etabs("TABLAS.xlsx"), casos=CAS)
with contextlib.redirect_stdout(io.StringIO()): M = e.analisis_E030("Modulo2A_3N_autonomo.py", "3N", p)
C = v.comparar(E, M, p)
g = v.fig_val_mac(C, "3N") if v.fig_val_mac.__code__.co_argcount > 1 else v.fig_val_mac(C)
g.suptitle(""); g._suptitle=None; g.savefig("figuras/val_3n_mac.pdf"); print("ok")
