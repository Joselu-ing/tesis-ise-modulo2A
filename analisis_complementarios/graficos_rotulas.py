"""Paso 3. Figuras de rótulas en los puntos de desempeño, base rígida frente a ISE (2N y 3N, X e Y).
Requiere resultados/pushover.pkl. Salidas: resultados/rotulas_ise_<n>_<dir>.pdf/png."""
import pickle, math, numpy as np
import comun
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
from sismo_ise import entrada, desempeno as DS
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
P = pickle.load(open(comun.SAL / "pushover.pkl", "rb"))
D_PUNTOS = entrada.leer_excel(comun.excel("3N"))["PUNTOS"]
EST = [("Fluencia (< IO)", "#2a78d6", 3.2), ("IO – LS", "#eda100", 5.0), ("LS – CP", "#e0662b", 6.0), ("> CP", "#c62828", 7.0)]
GRIS = "#8a94a3"; TINTA = "#1f2328"
LX = {0.0: "A", 4.2: "B", 8.4: "C", 12.6: "D", 16.8: "E", 21.0: "F", 23.0: "16"}; LY = {3.0: "1", 7.1: "2", 11.2: "3"}

def nombre_marco(m):
    if m.startswith("x="): return "Eje " + LX[round(float(m[2:]), 1)]
    if m.startswith("y="): return "Eje " + LY[round(float(m[2:]), 1)]
    p = m.split()[-1]; x, y = D_PUNTOS[p]
    return "16" if p == "16" else f"{LX[round(x,1)]}-{LY[round(y,1)]}"

def compactar(R, gap=4.5):
    """Desplaza cada pórtico para dejarlos a 'gap' metros uno de otro (solo para dibujar)."""
    XZ = R["XZ"]; x0s = sorted(R["marcos"], key=lambda t: t[1]); nuevo = {}; cur = 0.0; desp = {}
    lims = []
    for i, (m, x0) in enumerate(x0s):
        hi = x0s[i + 1][1] if i + 1 < len(x0s) else 1e9
        xs = [p[0] for t, p in XZ.items() if x0 - 1 <= p[0] < hi - 1 and t < 900000]
        lo, hi_ = min(xs), max(xs); desp[m] = cur - lo; lims.append((m, x0, hi, cur, cur + hi_ - lo)); cur += hi_ - lo + gap
    def f(x):
        for m, a, b, c, d in lims:
            if a - 1 <= x < b - 1: return x + desp[m]
        return x
    return f, lims

def dibujar(ax, R, c, i, amp, rigida):
    f, lims = compactar(R); XZ = R["XZ"]; idx = {t: k for k, t in enumerate(R["U_tags"])}; U = R["U"][i]
    def pos(t):
        x, z = XZ[t]; u = U[idx[t]]; return f(x) + amp * u[0], z + amp * u[1]
    for a, b in R["conect"]:
        if a >= 900000 or b >= 900000 or a >= 800000 or b >= 800000: continue
        if XZ[a] == XZ[b]: continue
        (x1, z1), (x2, z2) = pos(a), pos(b)
        ax.plot([f(XZ[a][0]), f(XZ[b][0])], [XZ[a][1], XZ[b][1]], color="#e3e6ea", lw=0.6, zorder=0)
        ax.plot([x1, x2], [z1, z2], color="#5b6470", lw=0.9, zorder=1)
    for n in R["base_nodos"]:
        x, z = pos(n); th = amp * U[idx[n]][2] * 3; B = 1.4; H = 0.45
        ca, sa = math.cos(th), math.sin(th)
        pts = [(-B / 2, 0), (B / 2, 0), (B / 2, -H), (-B / 2, -H)]
        if rigida:
            ax.plot([x - 0.8, x + 0.8], [0, 0], color=TINTA, lw=0.8)
            for k in range(5): ax.plot([x - 0.8 + 0.4 * k, x - 1.0 + 0.4 * k], [0, -0.35], color=TINTA, lw=0.5)
        else:
            ax.add_patch(Polygon([(x + p * ca - q * sa, z + p * sa + q * ca) for p, q in pts], closed=True, fc="#c9b79c", ec="#7a6a52", lw=0.5, zorder=2))
    est, thp = DS.estados(R, i, c)
    # posición deformada de cada rótula: nudo más cercano
    tagsxy = np.array([XZ[t] for t in R["U_tags"]]); 
    for r, e in sorted(zip(R["rotulas"], est), key=lambda q: q[1]):
        if e == 0: continue
        k = int(np.argmin(np.hypot(tagsxy[:, 0] - r["pos"][0], tagsxy[:, 1] - r["pos"][1]))); t = R["U_tags"][k]
        u = U[idx[t]]; x, z = f(r["pos"][0]) + amp * u[0], r["pos"][1] + amp * u[1]; lab, col, ms = EST[e - 1]
        ax.plot(x, z, "o", ms=ms, mfc=col, mec="white", mew=0.4, zorder=4 + e)
    for m, a, b, c0, c1 in lims: ax.text((c0 + c1) / 2, -1.6, nombre_marco(m), ha="center", va="top", fontsize=7, color=GRIS)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_ylim(-2.6, R["H"] + 0.8)

def fig_rotulas(n, dr, amp):
    rows = []
    for s in ("DE", "ME"):
        for b in ("rigida", "ise"):
            v = P[(n, dr, b)]; e = v["E"][s]["ATC-40"]; rows.append((s, b, v["R"], e))
    c = DS.config(entrada.leer_excel(comun.excel(n)))
    fig, axs = plt.subplots(4, 1, figsize=(6.6, 6.9))
    for ax, (s, b, R, e) in zip(axs, rows):
        dibujar(ax, R, c, e["paso"], amp, b == "rigida")
        est, _ = DS.estados(R, e["paso"], c)
        ax.set_title(f"{'Sismo de diseño' if s == 'DE' else 'Sismo máximo'} · {'base rígida' if b == 'rigida' else 'con ISE'}:  "
                     f"techo {100 * e['droof']:.1f} cm · {int((est >= 1).sum())} rótulas en fluencia · {int((est >= 2).sum())} superan IO · {e['nivel_txt'].lower()}",
                     fontsize=7.5, loc="left", color=TINTA)
    h = [Line2D([], [], marker="o", ls="", mfc=cl, mec="white", ms=ms) for _, cl, ms in EST]
    h += [Polygon([(0, 0)], fc="#c9b79c", ec="#7a6a52"), Line2D([], [], color="#5b6470", lw=0.9), Line2D([], [], color="#e3e6ea", lw=2)]
    fig.legend(h, [t for t, _, _ in EST] + ["Zapata (giro ×30)", f"Deformada (×{amp})", "Geometría inicial"], ncol=4, fontsize=7,
               frameon=False, loc="lower center")
    fig.tight_layout(rect=(0, 0.06, 1, 1), h_pad=0.2)
    for ext in ("pdf", "png"): fig.savefig(comun.SAL / f"rotulas_ise_{n}_{dr}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)

if __name__ == "__main__":
    for n in ("2N", "3N"):
        for dr in "XY": fig_rotulas(n, dr, 10)
    print("figuras de rótulas en", comun.SAL)
