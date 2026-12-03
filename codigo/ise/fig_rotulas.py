# -*- coding: utf-8 -*-
"""Formación de rótulas en el modelo 2D: elevaciones de los pórticos con el estado de cada rótula (ASCE 41)
en cuatro instantes del pushover: primera fluencia, punto de desempeño DE, punto de desempeño ME y estado último."""
import pickle, sys, json
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, "../ise/opensees")
import desempeno as DS
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
COL = {0: None, 1: "#2E8B57", 2: "#F0C419", 3: "#E67E22", 4: "#C0392B"}
LAB = {1: "Fluencia (< IO)", 2: "IO – LS", 3: "LS – CP", 4: "> CP o εcu"}

def dibujar(ax, R, est, ancho=3.0, filas=2):
    """Pórticos en 'filas' filas, uno al lado del otro, con las rótulas coloreadas por estado."""
    x0s = sorted({d["x0"] for d in R["dibujo"]}); off = {}; nf = int(np.ceil(len(x0s) / filas))
    dy = R["H"] + 4.0
    rng = {}
    for x0 in x0s:
        xs = [p[0] - x0 for d in R["dibujo"] if d["x0"] == x0 for p in (d["ni"], d["nj"], d["a"], d["b"])]
        rng[x0] = (min(xs), max(xs))
    for f in range(filas):
        pos = 0.0
        for x0 in x0s[f * nf:(f + 1) * nf]:
            off[x0] = (pos - rng[x0][0] - x0, -f * dy); pos += rng[x0][1] - rng[x0][0] + ancho
    for d in R["dibujo"]:
        ox, oy = off[d["x0"]]
        if d["tipo"] == "VOLADO":
            ax.plot([d["a"][0] + ox, d["b"][0] + ox], [d["a"][1] + oy, d["b"][1] + oy], color="0.65", lw=0.8); continue
        ax.plot([d["ni"][0] + ox, d["nj"][0] + ox], [d["ni"][1] + oy, d["nj"][1] + oy], color="0.35", lw=0.9, solid_capstyle="butt")
    for x0 in x0s:
        ox, oy = off[x0]
        xs = [d["ni"][0] for d in R["dibujo"] if d["x0"] == x0 and d["tipo"] == "COL" and d["ni"][1] == 0.0]
        if xs:
            ax.plot([min(xs) + ox - 0.6, max(xs) + ox + 0.6], [oy, oy], color="0.2", lw=1.2)
        nom = [m for m, xx in R["marcos"] if abs(xx - x0) < 1e-6][0]
        ax.text(x0 + ox + (rng[x0][0] + rng[x0][1]) / 2, oy - 0.8, f"Eje {nom}" if len(nom) == 1 else f"Col. {nom}", ha="center", va="top", fontsize=6.5)
    for k, r in enumerate(R["rotulas"]):
        e = est[k]
        if e == 0: continue
        ox, oy = off[r["x0"]]
        mk = "s" if r["tipo"] == "COL" else "o"
        ax.plot(r["pos"][0] + ox, r["pos"][1] + oy, mk, ms=3.4 if e > 1 else 2.8, color=COL[e], mec="k" if e >= 3 else COL[e], mew=0.4, zorder=5)
    ax.set_aspect("equal"); ax.axis("off")

def figura(caso, salida):
    R = pickle.load(open(f"res2d/{caso}.pkl", "rb")); E = DS.evaluar(R)
    # instantes
    i_y = next(i for i in range(len(R["rot"])) if R["rot"][i][:, 0].max() >= DS.ey)
    inst = [("Primera fluencia", i_y)]
    for s in ("DE", "ME"):
        if E[s]["ok"]: inst.append((f"Punto de desempeño, {DS.NOMBRE_SISMO[s].lower()}", E[s]["paso"]))
    inst.append(("Estado último", R["iu"]))
    fig, axs = plt.subplots(2, 2, figsize=(16 / 2.54, 11.5 / 2.54)); axs = axs.ravel()
    for ax in axs[len(inst):]: ax.axis("off")
    for ax, (tit, i) in zip(axs, inst):
        est, _ = DS.estados(R, i); d = 100 * R["curva"][i, 0]; V = R["curva"][i, 1]
        dibujar(ax, R, est, ancho=3.0, filas=2 if R["dir"] == "Y" else 1)
        ax.set_title(f"{tit}\ntecho {d:.1f} cm, V = {V:.0f} tf", loc="left", fontsize=7.5, fontweight="bold")
    h = [Line2D([], [], marker="o", ls="none", color=COL[k], mec="k" if k >= 3 else COL[k], mew=0.4, ms=5) for k in (1, 2, 3, 4)]
    h += [Line2D([], [], marker="s", ls="none", color="0.5", ms=4.5), Line2D([], [], marker="o", ls="none", color="0.5", ms=4.5)]
    fig.legend(h, [LAB[k] for k in (1, 2, 3, 4)] + ["Columna", "Viga"], loc="lower center", ncol=6, fontsize=6.5, frameon=False)
    fig.subplots_adjust(hspace=0.25, wspace=0.08, bottom=0.08, top=0.93, left=0.01, right=0.99)
    fig.savefig(salida + ".pdf"); fig.savefig(salida + ".png", dpi=300); plt.close(fig)
    return E

if __name__ == "__main__":
    for c in ("C3_Y", "C4_Y", "C3_X", "C4_X"):
        figura(c, f"rotulas_{c}"); print("ok", c)
