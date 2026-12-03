# -*- coding: utf-8 -*-
"""Pushover de los pórticos sobre el medio continuo (suelo elástico sin masa), para comparar con base rígida y resortes."""
import sys, os, json, time, pickle
import numpy as np
import edificio2d as E, ise_continuo as C
n = int(sys.argv[1]); t0 = time.time()
info = C.modelo_continuo(n, "Y", con_masa=False)
C.modal_flex(info)
curva = E.pushover(info, "modal", deriva_techo=0.03, du=0.002)
iu, motivo = E.estado_ultimo(info); u_ult = float(curva[iu, 0])
out = dict(curva=curva.tolist(), T=info["T"], phi=info["phi"], m=info["m"], PF=info["PF"], alfa=info["alfa"], W=info["W"],
           pisos=info["pisos"].tolist(), base_u=info["base_u"].tolist(), u_ult=u_ult, iu=int(iu), motivo=motivo, t_eq=info["t_eq"])
json.dump(out, open(os.path.join(C.AQUI, "res_ise", f"po_continuo_{n}N.json"), "w"), default=float)
print(f"pushover continuo {n}N: {len(curva)} pasos, Vmax = {curva[:,1].max():.1f} tf, {time.time()-t0:.0f} s")
