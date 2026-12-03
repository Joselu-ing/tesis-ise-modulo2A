# -*- coding: utf-8 -*-
"""Paso a paso completo: lee el catálogo, procesa, escala (E.030-2026 Art. 47.5), guarda y dibuja.
Uso: python procesar_registros.py [carpeta]   (la carpeta debe tener catalogo.json y los archivos crudos)"""
import os, sys, json, numpy as np
import registros as R, fig_registros as FR
carpeta = sys.argv[1] if len(sys.argv) > 1 else R.CARPETA
# periodos de referencia: el rango 0.2T-1.5T cubre todos los modelos usados (2N empotrado ... 3N con ISE de Gazetas)
P = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "res_ise", "ff_periodos.json")))
T_ref = {"2N emp.": P["empotrado_2N"][0], "3N emp.": P["empotrado_3N"][0], "2N 3D": P["ff3d_relleno50_2N"][0],
         "3N 3D": P["ff3d_relleno50_3N"][0], "3N Gaz.": P["gazetas_3N"][0]}
Tmin, Tmax = 0.2 * min(T_ref.values()), 1.5 * max(T_ref.values())
conj = R.cargar_conjunto(carpeta)
pares = [dict(Sa1=list(r["comp"].values())[0]["Sa"], Sa2=list(r["comp"].values())[1]["Sa"]) for r in conj]
esc = R.escalar(pares, Tmin, Tmax, U=1.0)
R.guardar(conj, esc, os.path.join(carpeta, "procesados.npz"))
fig = os.path.join(carpeta, "figuras")
for r in conj:
    for k in r["comp"]: FR.fig_paso_a_paso(r, k, fig)
FR.fig_conjunto(conj, esc, fig); FR.fig_escalamiento(conj, esc, fig, T_ref)
json.dump(dict(tabla=FR.tabla(conj, esc), T_ref=T_ref, Tmin=Tmin, Tmax=Tmax, f_com=esc["f_com"], min_ratio=esc["min_ratio"]),
          open(os.path.join(carpeta, "tabla_registros.json"), "w"), indent=1, default=float)
print(f"rango de escalamiento {Tmin:.3f}-{Tmax:.3f} s; factores", np.round(esc["fac"], 2), "factor común", round(esc["f_com"], 3))
