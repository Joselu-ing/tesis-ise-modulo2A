# -*- coding: utf-8 -*-
"""Paso 2: resortes de cimentación (ASCE 41-23, Figura 8-2) y corrección por empotramiento (Gazetas, 1991)."""
import json, math, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon
sys.path.insert(0, "../ise/opensees")
import pushover2d as P2
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
g = 9.80665; S = P2.SUELO
G0 = S["gamma"] / g * S["Vs0"] ** 2; G = S["G_G0"] * G0; nu = S["nu"]; D = S["Df"]
filas = []
for nom, (Bx, By), n in (("Z-1", (1.90, 1.60), 7), ("Z-2", (1.60, 1.30), 6), ("Z-3", (1.40, 1.20), 3)):
    L, B = max(Bx, By), min(Bx, By); r = L / B
    Kz = G * B / (1 - nu) * (1.55 * r ** 0.75 + 0.8)
    KxL = G * B / (2 - nu) * (3.4 * r ** 0.65 + 1.2)
    KyB = G * B / (2 - nu) * (3.4 * r ** 0.65 + 0.4 * r + 0.8)
    Kxx = G * B ** 3 / (1 - nu) * (0.4 * r + 0.1)
    Kyy = G * B ** 3 / (1 - nu) * (0.47 * r ** 2.4 + 0.034)
    bz = 1 + 1 / 21 * D / B * (2 + 2.6 * B / L); bh = 1 + 0.21 * math.sqrt(D / B)
    filas.append(dict(zap=nom, n=n, B=B, L=L, r=r, Kz=Kz, KxL=KxL, KyB=KyB, Kxx=Kxx, Kyy=Kyy, bz=bz, bh=bh,
                      Kz_e=Kz * bz, KxL_e=KxL * bh, KyB_e=KyB * bh))
json.dump(dict(G0=G0, G=G, nu=nu, D=D, filas=filas), open("resortes_paso.json", "w"), indent=1)
for f in filas: print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in f.items()})

fig = plt.figure(figsize=(16 / 2.54, 7.5 / 2.54))
ax = fig.add_axes([0.0, 0.05, 0.42, 0.9]); ax.set_aspect("equal"); ax.axis("off")
# esquema: terreno, zapata empotrada y resortes
ax.add_patch(Rectangle((-1.6, -2.9), 3.2, 2.9, color="#EFE6D8", lw=0))
ax.plot([-1.6, 1.6], [0, 0], color="0.3", lw=1.2)
for x in np.arange(-1.5, 1.6, 0.25): ax.plot([x, x - 0.15], [0, 0.12], color="0.5", lw=0.6)
ax.add_patch(Rectangle((-0.8, -2.3), 1.6, 0.6, fc="0.75", ec="0.2", lw=1))      # zapata
ax.add_patch(Rectangle((-0.15, -1.7), 0.3, 1.9, fc="0.85", ec="0.2", lw=1))     # columna
ax.annotate("", xy=(1.15, 0), xytext=(1.15, -2.3), arrowprops=dict(arrowstyle="<->", lw=0.8))
ax.text(1.22, -1.15, "D = 2.30 m", fontsize=7, va="center")
ax.annotate("", xy=(-0.8, -1.55), xytext=(-0.15, -1.55), arrowprops=dict(arrowstyle="<-", lw=0.8))
ax.annotate("", xy=(0.15, -1.55), xytext=(0.8, -1.55), arrowprops=dict(arrowstyle="->", lw=0.8))
ax.text(-0.5, -1.45, "B o L", fontsize=7, ha="center")
ax.text(-1.55, -1.95, "d = 0\n(sin contacto\nlateral)", fontsize=6.5, va="center")
def resorte(x0, y0, x1, y1, n=6, a=0.07):
    t = np.linspace(0, 1, 2 * n + 1); px = x0 + (x1 - x0) * t; py = y0 + (y1 - y0) * t
    nx, ny = -(y1 - y0), (x1 - x0); L = math.hypot(nx, ny); nx, ny = nx / L * a, ny / L * a
    off = np.array([0] + [(-1) ** k for k in range(2 * n - 1)] + [0])
    ax.plot(px + off * nx, py + off * ny, color="#0072B2", lw=1)
resorte(0, -2.3, 0, -2.9 + 0.15); ax.text(0.1, -2.75 + 0.05, "", fontsize=7)
ax.text(0.12, -2.6, "", fontsize=7)
resorte(0.8, -2.0, 1.1, -2.0, n=4); ax.text(1.12, -1.92, "", fontsize=7)
ax.text(0.12, -2.65, "kv", fontsize=7, color="#0072B2", ha="left")
ax.text(0.86, -1.88, "kh", fontsize=7, color="#0072B2")
ax.annotate("", xy=(-0.55, -2.45), xytext=(-0.25, -2.45), arrowprops=dict(arrowstyle="->", connectionstyle="arc3,rad=0.6", color="#0072B2", lw=1))
ax.text(-0.75, -2.5, "kr", fontsize=7, color="#0072B2")
ax.set_xlim(-1.7, 1.9); ax.set_ylim(-3.0, 0.4)
ax.set_title("(a) Zapata empotrada", loc="left", fontweight="bold", fontsize=9)
# barras: superficie vs empotrada
ax2 = fig.add_axes([0.52, 0.18, 0.46, 0.72])
x = np.arange(len(filas)); w = 0.2
vals = [("kv superficie", [f["Kz"] for f in filas], "#9ecae1"), ("kv con D", [f["Kz_e"] for f in filas], "#0072B2"),
        ("kh superficie", [f["KyB"] for f in filas], "#fdd0a2"), ("kh con D", [f["KyB_e"] for f in filas], "#D55E00")]
for i, (lab, v, c) in enumerate(vals):
    ax2.bar(x + (i - 1.5) * w, np.array(v) / 1000, w * 0.92, color=c, label=lab)
for j, f in enumerate(filas):
    ax2.text(j - 0.5 * w, f["Kz_e"] / 1000 + 0.8, f"×{f['bz']:.2f}", ha="center", fontsize=6.5, color="#0072B2")
    ax2.text(j + 1.5 * w, f["KyB_e"] / 1000 + 0.8, f"×{f['bh']:.2f}", ha="center", fontsize=6.5, color="#D55E00")
ax2.set_xticks(x, [f"{f['zap']}\n{f['L']:.2f}×{f['B']:.2f} m" for f in filas], fontsize=7)
ax2.set_ylabel("Rigidez (10³ tf/m)"); ax2.set_ylim(0, 48)
ax2.legend(fontsize=6.5, frameon=False, ncol=2, loc="upper right")
ax2.set_title("(b) Efecto de la profundidad D", loc="left", fontweight="bold", fontsize=9)
fig.savefig("fig_resortes.pdf", bbox_inches="tight"); fig.savefig("fig_resortes.png", dpi=300, bbox_inches="tight")
