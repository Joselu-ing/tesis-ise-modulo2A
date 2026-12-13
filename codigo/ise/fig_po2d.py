# -*- coding: utf-8 -*-
"""Curvas de capacidad del modelo 2D (objetivo b) y tabla de variaciones por ISE."""
import pickle, glob, sys, json
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, "../ise/opensees")
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
R = {f.split("/")[-1][:-4]: pickle.load(open(f, "rb")) for f in glob.glob("res2d/*.pkl")}
AZ, NA = "#0072B2", "#D55E00"
fig, axs = plt.subplots(2, 2, figsize=(16 / 2.54, 12.5 / 2.54), sharey=True, layout="constrained")
for j, dr in enumerate(("X", "Y")):
    for i, (cr, ci, tit) in enumerate((("C1", "C2", "2 niveles (actual)"), ("C3", "C4", "3 niveles (+1 nivel)"))):
        ax = axs[j, i]; k = lambda c: f"{c}_{dr}"
        cut = lambda c: R[k(c)]["curva"][: R[k(c)]["iu"] + 1]
        if k(ci + "-LI") in R and k(ci + "-LS") in R:
            li, ls = cut(ci + "-LI"), cut(ci + "-LS"); x = np.linspace(0, min(li[-1, 0], ls[-1, 0]), 200)
            ax.fill_between(100 * x, np.interp(x, li[:, 0], li[:, 1]), np.interp(x, ls[:, 0], ls[:, 1]), color=NA, alpha=0.15, lw=0)
        for c, col, ls_ in ((cr, AZ, "-"), (ci, NA, "--")):
            cv = cut(c); bl = R[k(c)]["bil"]; Vu = cv[-1, 1]
            ax.plot(100 * cv[:, 0], cv[:, 1], color=col, lw=1.6, ls=ls_)
            ax.plot([0, 100 * bl["dy"], 100 * bl["du"]], [0, bl["Vy"], Vu], color=col, lw=0.8, ls=":")
            ax.plot(100 * bl["du"], Vu, "x", color=col, ms=6, mew=1.5)
        ax.set_title(f"({'abcd'[2 * j + i]})  {tit}, dirección {dr}", loc="left", fontweight="bold", fontsize=9)
        ax.set_xlim(0, None); ax.set_ylim(0, 340)
        if j == 1: ax.set_xlabel("Desplazamiento del techo (cm)")
    axs[j, 0].set_ylabel("Cortante basal (tf)")
h = [Line2D([], [], color=AZ, lw=1.6), Line2D([], [], color=NA, lw=1.6, ls="--"), plt.Rectangle((0, 0), 1, 1, color=NA, alpha=0.15, lw=0),
     Line2D([], [], color="gray", ls=":", lw=0.8), Line2D([], [], color="gray", marker="x", ls="none")]
fig.legend(h, ["Base rígida", "Con ISE (valor esperado)", "ISE, rigidez del suelo ×0.5 a ×2", "Bilineal ASCE 41", "Estado último"],
           loc="outside lower center", ncol=3)
fig.savefig("curvas_capacidad_2D.pdf"); fig.savefig("curvas_capacidad_2D.png", dpi=300); plt.close(fig)

# resumen
res = {}
for key, r in sorted(R.items()):
    b = r["bil"]; res[key] = dict(T=r["T"][0], W=r["W"], H=r["H"], Ke=b["Ke"], Vy=b["Vy"], Vmax=b["Vmax"], dy=b["dy"], du=b["du"], mu=b["mu"],
                                  causa=b["causa"], err_axial=r["err_axial"])
    print(key, {a: (round(v, 3) if isinstance(v, float) else v) for a, v in res[key].items()})
json.dump(res, open("resumen_2d.json", "w"), indent=1)
