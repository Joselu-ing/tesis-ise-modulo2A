# -*- coding: utf-8 -*-
"""Dibujos del armado del expediente: secciones de columnas (de los planos del expediente técnico de liquidación), cortes y elevaciones de vigas."""
import json, sys, math
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Polygon, FancyBboxPatch
sys.path.insert(0, "../ise/opensees"); sys.path.insert(0, "../acero"); sys.path.insert(0, ".")
import armado_dwg as A
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
C34, C58, C12, CEST = "#B2182B", "#2166AC", "#1B7837", "#4D4D4D"
COLD = {"3/4": C34, "5/8": C58, "1/2": C12, "3/8": "#777777"}
import os
D = json.load(open("columnas_modulo2A.json")) if os.path.exists("columnas_modulo2A.json") else A.columnas_dwg()

def cota(ax, a, b, txt, off, horiz=True, fs=6.5):
    if horiz:
        y = a[1] + off; ax.annotate("", (a[0], y), (b[0], y), arrowprops=dict(arrowstyle="<->", lw=0.5, color="0.3", shrinkA=0, shrinkB=0))
        ax.text((a[0] + b[0]) / 2, y + (0.012 if off > 0 else -0.012), txt, ha="center", va="bottom" if off > 0 else "top", fontsize=fs, color="0.3")
        for p in (a, b): ax.plot([p[0], p[0]], [p[1], y], color="0.6", lw=0.3)
    else:
        x = a[0] + off; ax.annotate("", (x, a[1]), (x, b[1]), arrowprops=dict(arrowstyle="<->", lw=0.5, color="0.3", shrinkA=0, shrinkB=0))
        ax.text(x + (-0.012 if off < 0 else 0.012), (a[1] + b[1]) / 2, txt, ha="right" if off < 0 else "left", va="center", fontsize=fs, color="0.3", rotation=90)
        for p in (a, b): ax.plot([p[0], x], [p[1], p[1]], color="0.6", lw=0.3)

# ---------------------------------------------------------------- columnas
fig, axs = plt.subplots(2, 3, figsize=(16 / 2.54, 13.5 / 2.54), layout="none")
for i, piso in enumerate(("1", "2")):
    for j, col in enumerate(("C1", "C2", "C3")):
        ax = axs[i, j]; c = D[f"{col}_{piso}"]
        xs = [p[0] for s in c["contorno"] for p in s]; ys = [p[1] for s in c["contorno"] for p in s]
        # contorno relleno: reconstruir polígono ordenando segmentos
        segs = [tuple(map(tuple, s)) for s in c["contorno"]]
        poly = [segs[0][0], segs[0][1]]; usados = {0}
        while len(usados) < len(segs):
            ult = poly[-1]; ok = False
            for k, (a, b) in enumerate(segs):
                if k in usados: continue
                if math.dist(a, ult) < 1e-4: poly.append(b); usados.add(k); ok = True; break
                if math.dist(b, ult) < 1e-4: poly.append(a); usados.add(k); ok = True; break
            if not ok: break
        ax.add_patch(Polygon(poly, closed=True, fc="#EDEDED", ec="k", lw=0.9))
        for a, b in c["estribos"]: ax.plot([a[0], b[0]], [a[1], b[1]], color=CEST, lw=0.9)
        for x, y, d in c["barras"]: ax.add_patch(Circle((x, y), A.DB[d] / 2 * 1.15, fc=COLD[d], ec="k", lw=0.3, zorder=5))
        x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
        cota(ax, (x0, y1), (x1, y1), f"{100 * (x1 - x0):.0f}", 0.06)
        cota(ax, (x0, y0), (x0, y1), f"{100 * (y1 - y0):.0f}", -0.06, horiz=False)
        n34 = sum(1 for b in c["barras"] if b[2] == "3/4"); n58 = len(c["barras"]) - n34
        txt = c["rotulo"].replace("Ø", "Ø").replace("/4", "/4\"").replace("/8", "/8\"")
        nota = "" if f"{n34}Ø3/4+{n58}Ø5/8" == c["rotulo"] else f"\n(dibujo: {n34}Ø3/4\"+{n58}Ø5/8\")"
        ax.text(0.5, -0.02, txt + nota, transform=ax.transAxes, ha="center", va="top", fontsize=6.8)
        ax.set_xlim(-0.52, 0.48); ax.set_ylim(-0.5, 0.52); ax.set_aspect("equal"); ax.axis("off")
        if i == 0: ax.set_title(col + {"C1": " (L)", "C2": " (T)", "C3": " (rectangular)"}[col], fontsize=9, fontweight="bold")
    axs[i, 0].text(-0.62, 0.0, ["Nivel 1", "Niveles 2 y 3*"][i], rotation=90, va="center", ha="center", fontsize=8.5, fontweight="bold",
                   transform=axs[i, 0].transData)
h = [plt.Line2D([], [], marker="o", ls="none", mfc=C34, mec="k", ms=6), plt.Line2D([], [], marker="o", ls="none", mfc=C58, mec="k", ms=5),
     plt.Line2D([], [], color=CEST, lw=1)]
fig.legend(h, ["Ø3/4\"", "Ø5/8\"", f"Estribos {A.ESTRIBO_COL}"], loc="lower center", ncol=3, fontsize=7, frameon=False)
fig.subplots_adjust(left=0.06, right=0.99, top=0.95, bottom=0.12, hspace=0.35, wspace=0.05)
fig.savefig("armado_columnas.pdf"); fig.savefig("armado_columnas.png", dpi=300); plt.close(fig)

# ---------------------------------------------------------------- cortes de vigas
def barras_capa(b, h, texto, capa, cara, rec=0.04, de=0.0095):
    """Barras de 'nØd+mØd' en la capa indicada; en la capa 1 las corridas (Ø5/8) van en las esquinas."""
    lst = []
    for p in texto.split("+"):
        m, d = p.split("Ø"); lst += [d] * int(m)
    n = len(lst); dmax = max(A.DB[d] for d in lst)
    y1 = rec + de + dmax / 2 + (capa - 1) * (dmax + 0.025)
    y = h / 2 - y1 if cara == "sup" else -h / 2 + y1
    xs = np.linspace(-b / 2 + rec + de + dmax / 2, b / 2 - rec - de - dmax / 2, n) if n > 1 else [0.0]
    if capa == 1 and n > 2 and "5/8" in lst:
        lst.remove("5/8"); lst.remove("5/8"); medio = sorted(lst, key=lambda d: A.DB[d])
        k = len(medio); orden = [None] * k
        izq, der = 0, k - 1; grandes = [d for d in medio if d != "5/8"]; chicas = [d for d in medio if d == "5/8"]
        sec = []
        while grandes or chicas:          # alterna para que quede lo más simétrico posible
            if grandes: sec.append(grandes.pop())
            if chicas: sec.append(chicas.pop())
        lst = ["5/8"] + sec + ["5/8"]
    return [(x, y, d) for x, d in zip(xs, lst)]

def dibujar_corte(ax, b, h, sup, inf, titulo):
    ax.add_patch(Rectangle((-b / 2, -h / 2), b, h, fc="#EDEDED", ec="k", lw=0.9))
    r = 0.04; ax.add_patch(Rectangle((-b / 2 + r, -h / 2 + r), b - 2 * r, h - 2 * r, fc="none", ec=CEST, lw=0.9))
    for cara, capas in (("sup", sup), ("inf", inf)):
        for t, c in capas:
            for x, y, d in barras_capa(b, h, t, c, cara): ax.add_patch(Circle((x, y), A.DB[d] / 2 * 1.15, fc=COLD[d], ec="k", lw=0.3, zorder=5))
    cota(ax, (-b / 2, -h / 2), (b / 2, -h / 2), f"{100 * b:.0f}", -0.05)
    cota(ax, (-b / 2, -h / 2), (-b / 2, h / 2), f"{100 * h:.0f}", -0.05, horiz=False)
    ts = " + ".join(t for t, c in sup); ti = " + ".join(t for t, c in inf)
    ax.text(b / 2 + 0.03, h / 2 - 0.04, ts.replace("Ø", " Ø"), fontsize=6.3, va="top"); ax.text(b / 2 + 0.03, -h / 2 + 0.05, ti.replace("Ø", " Ø"), fontsize=6.3, va="bottom")
    ax.set_title(titulo, fontsize=7.5, fontweight="bold"); ax.set_xlim(-0.27, 0.48); ax.set_ylim(-0.42, 0.36); ax.set_aspect("equal"); ax.axis("off")

fig, axs = plt.subplots(2, 3, figsize=(16 / 2.54, 13 / 2.54), layout="none")
for j, (k, v) in enumerate(A.VIGAS.items()):
    dibujar_corte(axs[0, j], v["b"], v["h"], v["apoyo_sup"], v["apoyo_inf"], f"Corte {v['cortes'][0]}: apoyo")
    dibujar_corte(axs[1, j], v["b"], v["h"], v["centro_sup"], v["centro_inf"], f"Corte {v['cortes'][1]}: centro del tramo")
    axs[0, j].text(0.5, 1.13, v["nombre"].replace(", ", "\n", 1).replace(" (ejes", "\n(ejes"), transform=axs[0, j].transAxes, ha="center", fontsize=7.5, fontweight="bold", color="0.2")
    axs[1, j].text(0.5, -0.06, "Estribos " + v["estribos"], transform=axs[1, j].transAxes, ha="center", va="top", fontsize=6.3)
h = [plt.Line2D([], [], marker="o", ls="none", mfc=COLD[d], mec="k", ms=s) for d, s in (("3/4", 6), ("5/8", 5), ("1/2", 4.3))]
fig.legend(h, ["Ø3/4\"", "Ø5/8\"", "Ø1/2\""], loc="lower center", ncol=3, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.01))
fig.subplots_adjust(left=0.02, right=0.99, top=0.86, bottom=0.1, hspace=0.38, wspace=0.05)
fig.savefig("armado_vigas_cortes.pdf"); fig.savefig("armado_vigas_cortes.png", dpi=300); plt.close(fig)
print("ok")
