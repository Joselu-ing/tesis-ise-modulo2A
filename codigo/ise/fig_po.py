import json, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "../ise/opensees")
import figuras_tesis as ft
ft.estilo_tesis()
R = json.load(open("resultados_po_C.json"))
AZ, NA = "#0072B2", "#D55E00"
fig, axs = plt.subplots(1, 2, figsize=(16 / 2.54, 7.2 / 2.54), sharey=True)
for ax, (cr, ci, tit) in zip(axs, (("C1", "C2", "(a)  2 niveles (actual)"), ("C3", "C4", "(b)  3 niveles (+1 nivel)"))):
    a = np.array(R[f"{cr}|modal"]["curva"]); b = np.array(R[f"{ci}|modal"]["curva"])
    li = np.array(R[f"{ci}-LI|modal"]["curva"]); ls = np.array(R[f"{ci}-LS|modal"]["curva"])
    x = np.linspace(0, min(li[-1, 0], ls[-1, 0], 0.30), 200)
    ax.fill_between(100 * x, np.interp(x, li[:, 0], li[:, 1]), np.interp(x, ls[:, 0], ls[:, 1]), color=NA, alpha=0.15, lw=0,
                    label="ISE, rigidez del suelo ×0.5 a ×2")
    ka = a[:, 0] <= 0.30; kb = b[:, 0] <= 0.30
    ax.plot(100 * a[ka, 0], a[ka, 1], color=AZ, lw=1.6, label="Base rígida")
    ax.plot(100 * b[kb, 0], b[kb, 1], color=NA, lw=1.6, ls="--", label="Con ISE (valor esperado)")
    for c, col in ((cr, AZ), (ci, NA)):
        bl = R[f"{c}|modal"]["bil"]
        cv = np.array(R[f"{c}|modal"]["curva"]); Vu = np.interp(bl["du"], cv[:, 0], cv[:, 1])
        ax.plot([0, 100 * bl["dy"], 100 * bl["du"]], [0, bl["Vy"], Vu], color=col, lw=0.8, ls=":")
        ax.plot(100 * bl["du"], Vu, marker="x", color=col, ms=6, mew=1.5, ls="none")
    ax.set_title(tit, loc="left", fontweight="bold")
    ax.set_xlabel("Desplazamiento del techo (cm)"); ax.set_xlim(0, None); ax.set_ylim(0, None)
axs[0].set_ylabel("Cortante basal (tf)")
from matplotlib.lines import Line2D
h, l = axs[0].get_legend_handles_labels()
h += [Line2D([], [], color="gray", ls=":", lw=0.8), Line2D([], [], color="gray", marker="x", ls="none")]
l += ["Bilineal ASCE 41", "Estado último (εcu del núcleo)"]
fig.legend(h, l, loc="outside lower center", ncol=3)
fig.savefig("curvas_capacidad_eje_C.pdf"); fig.savefig("curvas_capacidad_eje_C.png", dpi=300)
print("ok")
