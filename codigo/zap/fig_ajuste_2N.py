import json, sys, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
sys.path.insert(0, "../ise"); from ise_continuo import PUNTOS
exec("\n".join(l for l in open("verificar.py").read().splitlines() if l.startswith(("SEC =", "COL =", "       \""))))
import pushover2d as P2
A = json.load(open("ajuste_2N.json")); N = json.load(open("ajuste_2N_ampliacion.json"))
OK, NO, INK, MUTED = "#1baf7a", "#d64545", "#1f2328", "#6b7280"; QA, LIM = 2.98, 1.25
paneles = [("(a) Presión en servicio, zapatas actuales", lambda p: (A[p]["q"], A[p]["q"] <= QA), False, "{:.2f}"),
           ("(b) Deslizamiento con sismo E.030, solo fricción (cálculo anterior)", lambda p: (A[p]["FS"], A[p]["FS"] >= LIM), False, "FS {:.2f}"),
           ("(c) Presión en servicio con 9, 10 y 15 ampliadas", lambda p: ((N[p] if p in N else A[p])["q"], (N[p] if p in N else A[p])["q"] <= QA), True, "{:.2f}"),
           ("(d) Deslizamiento con fricción + 50 % del empuje pasivo, 9, 10 y 15 ampliadas", lambda p: ((N[p] if p in N else A[p])["FSp"], (N[p] if p in N else A[p])["FSp"] >= LIM), True, "FS {:.2f}")]
fig, axs = plt.subplots(2, 2, figsize=(15, 9.6))
for ax, (tit, f, amp, fmt) in zip(axs.flat, paneles):
    for x in sorted({c[0] for c in PUNTOS.values()}): ax.axvline(x, color="#d0d4da", lw=0.7, ls="-.", zorder=0)
    for y in sorted({c[1] for c in PUNTOS.values()}): ax.axhline(y, color="#d0d4da", lw=0.7, ls="-.", zorder=0)
    nok = 0
    for p, (x, y) in PUNTOS.items():
        Bx, By = P2.zapata_de(p); v, ok = f(p); nok += ok
        if amp and p in N:
            bx, by = N[p]["b"]
            ax.add_patch(Rectangle((x - bx/2, y - by/2), bx, by, fc=OK if ok else NO, ec="white", lw=2, alpha=0.9, zorder=2))
            ax.add_patch(Rectangle((x - Bx/2, y - By/2), Bx, By, fc="none", ec="white", lw=1.2, ls="--", zorder=3))
            By_t = by
        else:
            ax.add_patch(Rectangle((x - Bx/2, y - By/2), Bx, By, fc=OK if ok else NO, ec="white", lw=2, alpha=0.9, zorder=2)); By_t = By
        for (a, b, c, d) in SEC[COL[p]]: ax.add_patch(Rectangle((x + a, y + b), c - a, d - b, fc="#3a3f47", ec="none", zorder=4))
        ax.text(x, y + By_t/2 + 0.15, p, ha="center", va="bottom", fontsize=9, color=INK)
        t = fmt.format(v) + (f"\n{N[p]['b'][0]:.2f}×{N[p]['b'][1]:.2f}" if amp and p in N else "")
        if p == "16": ax.text(x + Bx/2 + 0.12, y, t, ha="left", va="center", fontsize=8, color=MUTED)
        else: ax.text(x - (0.3 if p == "12" else 0), y - By_t/2 - 0.12, t, ha="center", va="top", fontsize=8, color=MUTED)
    ax.set_title(f"{tit}\ncumplen {nok} de 16", loc="left", fontsize=10.5, color=INK)
    ax.set_xlim(-1.6, 25.6); ax.set_ylim(1.0, 12.9); ax.set_aspect("equal"); ax.spines[:].set_visible(False)
    ax.set_xticks(sorted({c[0] for c in PUNTOS.values()})); ax.set_yticks(sorted({c[1] for c in PUNTOS.values()})); ax.tick_params(labelsize=8, colors=MUTED)
fig.legend(handles=[Patch(fc=OK, label="Cumple"), Patch(fc=NO, label="No cumple"), Patch(fc="#3a3f47", label="Columna"),
                    Line2D([], [], color="#9aa3ad", ls="--", label="zapata existente (bajo la ampliación)")], loc="lower center", ncol=4, frameon=False, fontsize=10.5)
fig.suptitle("Edificio actual (2 niveles): presión en servicio (qadm = 2.98 kg/cm²) y deslizamiento con sismo E.030 (FS ≥ 1.25)", x=0.02, ha="left", fontsize=13, color=INK)
fig.tight_layout(rect=(0, 0.04, 1, 0.96)); fig.savefig("fig_ajuste_2N.png", dpi=130); fig.savefig("fig_ajuste_2N.pdf")
