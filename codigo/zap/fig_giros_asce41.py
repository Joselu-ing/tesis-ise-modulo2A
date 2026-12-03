import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
J = json.load(open("asce41_giros.json"))
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6), sharey=True)
cIO, cLS, cCP = "#cfe8d6", "#f6e3b4", "#f3c4b6"
for ax, (c, tit) in zip(axs.flat, [("2N_X_DE", "(a) 2 niveles, sismo en X"), ("2N_Y_DE", "(b) 2 niveles, sismo en Y"),
                                   ("3N_X_DE", "(c) 3 niveles, sismo en X"), ("3N_Y_DE", "(d) 3 niveles, sismo en Y")]):
    R = J[c]; ks = sorted(R, key=int); x = np.arange(len(ks))
    for i, k in enumerate(ks):
        v = R[k]; io, ls, cp = v["lim_IO"]*1e3, v["lim_LS"]*1e3, v["lim_CP"]*1e3
        ax.bar(i, io, 0.7, color=cIO, edgecolor="none")
        ax.bar(i, min(ls, 40) - io, 0.7, bottom=io, color=cLS, edgecolor="none")
        if ls < 40: ax.bar(i, min(cp, 40) - ls, 0.7, bottom=ls, color=cCP, edgecolor="none")
        th = v["theta"]*1e3
        ax.plot(i, th, "o", ms=4.5, color="#c0392b" if th > cp else ("#d35400" if th > ls else ("#2c3e50" if th > io else "#1e7a46")), zorder=3)
    ax.set_xticks(x); ax.set_xticklabels(ks, fontsize=7); ax.set_ylim(0, 40); ax.set_title(tit, loc="left", fontsize=8.5)
    ax.grid(axis="y", color="#e5e5e5", lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
for ax in axs[:, 0]: ax.set_ylabel("Giro de la zapata (mrad)")
for ax in axs[1]: ax.set_xlabel("Zapata")
from matplotlib.patches import Patch; from matplotlib.lines import Line2D
fig.legend([Patch(color=cIO), Patch(color=cLS), Patch(color=cCP), Line2D([], [], marker="o", ls="", color="#2c3e50")],
           ["hasta IO", "IO a LS", "LS a CP", "giro ante el sismo de diseño"], loc="lower center", ncol=4, frameon=False, fontsize=7.5)
fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig("fig_giros_asce41.pdf"); fig.savefig("fig_giros_asce41.png", dpi=160)
print("ok")
