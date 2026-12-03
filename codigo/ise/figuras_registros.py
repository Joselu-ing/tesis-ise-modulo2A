# -*- coding: utf-8 -*-
"""Solo redibuja las figuras de los registros, sin volver a procesarlos (no toca procesados.npz)."""
import os, sys, json
import registros as R, fig_registros as FR
carpeta = sys.argv[1] if len(sys.argv) > 1 else R.CARPETA
P = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "res_ise", "ff_periodos.json")))
T_ref = {"2N emp.": P["empotrado_2N"][0], "3N emp.": P["empotrado_3N"][0], "2N 3D": P["ff3d_relleno50_2N"][0],
         "3N 3D": P["ff3d_relleno50_3N"][0], "3N Gaz.": P["gazetas_3N"][0]}
Tmin, Tmax = 0.2 * min(T_ref.values()), 1.5 * max(T_ref.values())
conj = R.cargar_conjunto(carpeta)
pares = [dict(Sa1=list(r["comp"].values())[0]["Sa"], Sa2=list(r["comp"].values())[1]["Sa"]) for r in conj]
esc = R.escalar(pares, Tmin, Tmax, U=1.0)
fig = os.path.join(carpeta, "figuras")
for r in conj:
    for k in r["comp"]: FR.fig_paso_a_paso(r, k, fig)
FR.fig_conjunto(conj, esc, fig); FR.fig_escalamiento(conj, esc, fig, T_ref)
