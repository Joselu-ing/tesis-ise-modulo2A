import sys, json, pickle, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib import cm, colors
sys.path.insert(0, "../ise"); from ise_continuo import PUNTOS
exec("\n".join(l for l in open("verificar.py").read().splitlines() if l.startswith(("SEC =", "COL =", "       \""))))
import pushover2d as P2
N_ = int(sys.argv[1]) if len(sys.argv) > 1 else 2; CL_ = "C2" if N_ == 2 else "C4"
J = json.load(open(f"cabeceo_{N_}N.json")); INK, MUTED = "#1f2328", "#6b7280"; CL, CC = "#8a94a3", "#2a78d6"
fig = plt.figure(figsize=(15, 10.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.95])
for c, d in enumerate("XY"):
    ax = fig.add_subplot(gs[0, c])
    for tag, f, col, lab in (("lineal", f"../ise/res2d/{CL_}_{d}.pkl", CL, "resortes lineales"), ("cabeceo", f"cab_{N_}N_{d}.pkl", CC, "cabeceo no lineal (ASCE 41, método 2)")):
        R = pickle.load(open(f, "rb")); cu = np.array(R["curva"])
        ax.plot(cu[:, 0] * 100, cu[:, 1], color=col, lw=2, label=lab)
        for s, mk in (("DE", "o"), ("ME", "s")):
            e = J[f"{tag}_{d}"][s]
            if e["ok"]: y = np.interp(e["dt"], cu[:, 0], cu[:, 1]); ax.plot(e["dt"] * 100, y, mk, color=col, ms=8, mec="white", mew=1.5, zorder=5)
    ax.plot([], [], "o", color=MUTED, label="sismo de diseño (DE)"); ax.plot([], [], "s", color=MUTED, label="sismo máximo (ME)")
    ax.set_xlabel("desplazamiento del techo (cm)"); ax.set_ylabel("cortante basal (tf)"); ax.set_xlim(0, None); ax.set_ylim(0, 420)
    ax.set_title(f"({'a' if d == 'X' else 'b'}) Curva de capacidad en {d}: Vmax {J[f'lineal_{d}']['Vmax']:.0f} → {J[f'cabeceo_{d}']['Vmax']:.0f} tf", loc="left", fontsize=11, color=INK)
    ax.grid(alpha=0.3); ax.spines[["top", "right"]].set_visible(False); ax.legend(fontsize=9, frameon=False, loc="lower right")
norm = colors.Normalize(0, 18); cmap = colors.LinearSegmentedColormap.from_list("az", ["#dbe9f9", "#2a78d6", "#0b2f5e"])
for c, d in enumerate("XY"):
    ax = fig.add_subplot(gs[1, c]); Z = J[f"cabeceo_{d}"]["DE"]["zap"]
    for x in sorted({v[0] for v in PUNTOS.values()}): ax.axvline(x, color="#d0d4da", lw=0.7, ls="-.", zorder=0)
    for y in sorted({v[1] for v in PUNTOS.values()}): ax.axhline(y, color="#d0d4da", lw=0.7, ls="-.", zorder=0)
    for p, (x, y) in PUNTOS.items():
        Bx, By = P2.zapata_de(p); z = Z[p]; th = z["theta"] * 1000
        ax.add_patch(Rectangle((x - Bx/2, y - By/2), Bx, By, fc=cmap(norm(th)), ec="white", lw=2, zorder=2))
        for (a, b, c2, d2) in SEC[COL[p]]: ax.add_patch(Rectangle((x + a, y + b), c2 - a, d2 - b, fc="#ffffff" if th > 9 else "#3a3f47", ec="none", zorder=3, alpha=0.85))
        ax.text(x, y + By/2 + 0.15, p, ha="center", va="bottom", fontsize=9, color=INK)
        txt = f"{th:.1f} mrad\ncontacto {z['contacto']*100:.0f}%"
        if p == "16": ax.text(x + Bx/2 + 0.12, y, txt, ha="left", va="center", fontsize=7.5, color=MUTED)
        else: ax.text(x - (0.3 if p == "12" else 0), y - By/2 - 0.12, txt, ha="center", va="top", fontsize=7.5, color="#c0392b" if z["contacto"] < 0.15 else MUTED)
    ax.set_xlim(-1.6, 25.8); ax.set_ylim(1.0, 12.8); ax.set_aspect("equal"); ax.spines[:].set_visible(False)
    ax.set_xticks(sorted({v[0] for v in PUNTOS.values()})); ax.set_yticks(sorted({v[1] for v in PUNTOS.values()})); ax.tick_params(labelsize=8, colors=MUTED)
    ax.set_title(f"({'c' if d == 'X' else 'd'}) Giro de cada zapata con el sismo de diseño, pushover en {d}", loc="left", fontsize=11, color=INK)
cax = fig.add_axes([0.32, 0.06, 0.36, 0.014]); cb = fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
cb.set_label("giro de la zapata (mrad = rad × 1000)", fontsize=10)
fig.suptitle(("Edificio actual (2 niveles)" if N_ == 2 else "Edificio ampliado (3 niveles)") + ": zapatas con cabeceo no lineal, ASCE 41-23", x=0.02, ha="left", fontsize=13, color=INK)
fig.subplots_adjust(left=0.05, right=0.98, top=0.93, bottom=0.12, hspace=0.18, wspace=0.12)
fig.savefig(f"fig_cabeceo_{N_}N.png", dpi=130); fig.savefig(f"fig_cabeceo_{N_}N.pdf")
