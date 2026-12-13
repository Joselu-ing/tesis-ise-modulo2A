"""Figuras 4.10 y 4.11 con el formato de las figuras de rótulas del modelo de fibras (4.29 a 4.32)."""
import pickle, sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
sys.path.insert(0, "../ise/opensees")
import rotulas_etabs as RE, desempeno as DS
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
EST = {"B": ("Fluencia (< IO)", "#2a78d6", 3.2), "IO": ("IO – LS", "#eda100", 5.0), "LS": ("LS – CP", "#e0662b", 6.0),
       "CP": ("> CP", "#c62828", 7.0), "PR": ("Pérdida de resistencia (C–E)", "#1f2328", 7.0)}
ORDEN = ["B", "IO", "LS", "CP", "PR"]
GRIS = "#8a94a3"; TINTA = "#1f2328"
def estado(d, c):
    if c in ("C-D", "D-E", ">E"): return "PR"
    return {"A-B": None, "B-IO": "B", "IO-LS": "IO", "LS-CP": "LS", ">CP": "CP"}[d]
def dibujar(ax, R, i, amp=10.0, gap=4.5):
    x0s = sorted({d["x0"] for d in R["dibujo"]})
    rng = {x0: (min(p[0] - x0 for d in R["dibujo"] if d["x0"] == x0 for p in (d["ni"], d["nj"])),
                max(p[0] - x0 for d in R["dibujo"] if d["x0"] == x0 for p in (d["ni"], d["nj"]))) for x0 in x0s}
    off = {}; pos = 0.0
    for x0 in x0s: off[x0] = pos - rng[x0][0] - x0; pos += rng[x0][1] - rng[x0][0] + gap
    zs = [0.0] + [R["Z"][p] for p in R["NIV"][1:]]; us = np.r_[R["base_u"][i], R["pisos"][i]]
    ux = lambda z: amp * np.interp(z, zs, us)
    ise = R["base"] != "rigida"
    for d in R["dibujo"]:
        ox = off[d["x0"]]; (xa, za), (xb, zb) = d["ni"], d["nj"]
        ax.plot([xa + ox, xb + ox], [za, zb], color="#e3e6ea", lw=0.6, zorder=0)
        ax.plot([xa + ox + ux(za), xb + ox + ux(zb)], [za, zb], color="#5b6470", lw=0.9, zorder=1)
    bases = {(d["x0"], d["ni"][0]) for d in R["dibujo"] if d["tipo"] == "COL" and abs(d["ni"][1]) < 1e-6}
    for x0, x in bases:
        X = x + off[x0] + ux(0.0)
        if ise:
            B, H = 1.4, 0.45
            ax.add_patch(Polygon([(X - B / 2, 0), (X + B / 2, 0), (X + B / 2, -H), (X - B / 2, -H)], closed=True, fc="#c9b79c", ec="#7a6a52", lw=0.5, zorder=2))
        else:
            ax.plot([X - 0.8, X + 0.8], [0, 0], color=TINTA, lw=0.8)
            for k in range(5): ax.plot([X - 0.8 + 0.4 * k, X - 1.0 + 0.4 * k], [0, -0.35], color=TINTA, lw=0.5)
    des, cur, _ = RE.estados_etabs(R, R["rot"][i]); est = [estado(a, b) for a, b in zip(des, cur)]
    for r, e in sorted(zip(R["rotulas"], est), key=lambda q: -1 if q[1] is None else ORDEN.index(q[1])):
        if e is None: continue
        x, z = r["pos"]; lab, col, ms = EST[e]
        ax.plot(x + off[r["x0"]] + ux(z), z, "o", ms=ms, mfc=col, mec="white", mew=0.4, zorder=4 + ORDEN.index(e))
    for x0 in x0s:
        nom = [m for m, xx in R["marcos"] if abs(xx - x0) < 1e-6][0]
        ax.text(x0 + off[x0] + sum(rng[x0]) / 2, -1.6, f"Eje {nom}" if len(nom) == 1 else {"13": "A-2", "14": "C-2", "15": "F-2"}.get(nom, nom), ha="center", va="top", fontsize=7, color=GRIS)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_ylim(-2.6, R["H"] + 0.8)
    return est
for c in ("C4_Y", "C4_X"):
    R = pickle.load(open(f"res2d_rot/{c}.pkl", "rb")); Ev = DS.evaluar(R); n = R["iu"]
    des0 = [RE.estados_etabs(R, R["rot"][i])[0] for i in range(n + 1)]
    i_y = next(i for i in range(n + 1) if any(d != "A-B" for d in des0[i]))
    pasos = [("Primera rótula", i_y)]
    for s, t in (("DE", "Sismo de diseño"), ("ME", "Sismo máximo")):
        if Ev[s]["ok"]: pasos.append((t, Ev[s]["paso"]))
    pasos.append(("Estado último", n))
    fig, axs = plt.subplots(len(pasos), 1, figsize=(6.6, 1.73 * len(pasos)))
    for ax, (tit, i) in zip(axs, pasos):
        est = dibujar(ax, R, i)
        nf = sum(e is not None for e in est); nio = sum(e in ("IO", "LS", "CP", "PR") for e in est); npr = sum(e == "PR" for e in est)
        extra = f" · {npr} con pérdida de resistencia" if npr else ""
        ax.set_title(f"{tit} (paso {i}):  techo {100 * R['curva'][i, 0]:.1f} cm · V = {R['curva'][i, 1]:.0f} tf · {nf} rótulas en fluencia · {nio} superan IO{extra}",
                     fontsize=7.5, loc="left", color=TINTA)
    h = [Line2D([], [], marker="o", ls="", mfc=EST[k][1], mec="white", ms=EST[k][2]) for k in ORDEN]
    h += [Polygon([(0, 0)], fc="#c9b79c", ec="#7a6a52"), Line2D([], [], color="#5b6470", lw=0.9), Line2D([], [], color="#e3e6ea", lw=2)]
    fig.legend(h, [EST[k][0] for k in ORDEN] + ["Zapata", "Deformada (×10)", "Geometría inicial"], ncol=4, fontsize=7, frameon=False, loc="lower center")
    fig.tight_layout(rect=(0, 0.07, 1, 1), h_pad=0.9)
    for ext in ("pdf", "png"): fig.savefig(f"etabs_deformada_{c}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
print("ok")
