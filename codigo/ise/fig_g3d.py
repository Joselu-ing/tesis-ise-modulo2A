import json, sys, glob
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, "../ise/opensees")
import figuras_tesis as ft
ft.estilo_tesis()
R = {f.split("/")[-1][:-5]: json.load(open(f)) for f in glob.glob("res3d/*.json")}
AZ, NA = "#0072B2", "#D55E00"
for dr in ("X", "Y"):
    fig, axs = plt.subplots(1, 2, figsize=(16 / 2.54, 7.2 / 2.54), sharey=True)
    for ax, (cr, ci, tit) in zip(axs, (("C1", "C2", "(a)  2 niveles (actual)"), ("C3", "C4", "(b)  3 niveles (+1 nivel)"))):
        k = lambda c: f"{c}_{dr}_modal"
        if k(cr) not in R or k(ci) not in R: continue
        cut = lambda c: np.array(R[k(c)]["curva"])[:R[k(c)]["iu"] + 1]
        a = cut(cr); b = cut(ci)
        if k(ci + "-LI") in R and k(ci + "-LS") in R:
            li = cut(ci + "-LI"); ls = cut(ci + "-LS")
            x = np.linspace(0, min(li[-1, 0], ls[-1, 0]), 200)
            ax.fill_between(100 * x, np.interp(x, li[:, 0], li[:, 1]), np.interp(x, ls[:, 0], ls[:, 1]), color=NA, alpha=0.15, lw=0)
        ax.plot(100 * a[:, 0], a[:, 1], color=AZ, lw=1.6)
        ax.plot(100 * b[:, 0], b[:, 1], color=NA, lw=1.6, ls="--")
        for c, col in ((cr, AZ), (ci, NA)):
            bl = R[k(c)]["bil"]; cv = np.array(R[k(c)]["curva"]); Vu = np.interp(bl["du"], cv[:, 0], cv[:, 1])
            ax.plot([0, 100 * bl["dy"], 100 * bl["du"]], [0, bl["Vy"], Vu], color=col, lw=0.8, ls=":")
            ax.plot(100 * bl["du"], Vu, marker="x", color=col, ms=6, mew=1.5, ls="none")
        ax.set_title(tit, loc="left", fontweight="bold")
        ax.set_xlabel(f"Desplazamiento del techo en {dr} (cm)"); ax.set_xlim(0, None); ax.set_ylim(0, None)
    axs[0].set_ylabel("Cortante basal (tf)")
    h = [Line2D([], [], color=AZ, lw=1.6), Line2D([], [], color=NA, lw=1.6, ls="--"),
         plt.Rectangle((0, 0), 1, 1, color=NA, alpha=0.15, lw=0), Line2D([], [], color="gray", ls=":", lw=0.8),
         Line2D([], [], color="gray", marker="x", ls="none")]
    l = ["Base rígida", "Con ISE (valor esperado)", "ISE, rigidez del suelo ×0.5 a ×2", "Bilineal ASCE 41", "Estado último"]
    fig.legend(h, l, loc="outside lower center", ncol=3)
    fig.savefig(f"curvas_capacidad_3D_{dr}.pdf"); fig.savefig(f"curvas_capacidad_3D_{dr}.png", dpi=300); plt.close(fig)
# tabla resumen
filas = []
for key in sorted(R):
    r = R[key]; b = r["bil"]
    filas.append((key, round(r["T"][0], 3), round(r["T"][1], 3), round(r["W"], 1), round(b["Ke"]), round(b["Vy"], 1), round(b["Vmax"], 1),
                  round(100 * b["dy"], 2), round(100 * b["du"], 2), round(b["mu"], 2), round(100 * b["du"] / r["H"], 2), b["causa"], r["gob"][4] if r["gob"] else ""))
for f in filas: print(*f, sep="\t")
