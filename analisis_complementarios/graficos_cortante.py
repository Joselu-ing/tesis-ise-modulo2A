"""Paso 4. Figuras de la relación demanda/capacidad por cortante (3N, X e Y).
Requiere resultados/pushover.pkl y resultados/cortante.json."""
import json
import comun
from graficos_rotulas import P, plt, TINTA, GRIS, compactar, nombre_marco
from matplotlib.lines import Line2D
C = json.load(open(comun.SAL / "cortante.json"))
BINS = [(0.0, 0.4, "#84b9f3", 1.2), (0.4, 0.6, "#338ced", 1.8), (0.6, 0.8, "#1b64be", 2.6), (0.8, 1.0, "#0e3d7e", 3.4), (1.0, 9, "#c62828", 3.4)]
ETQ = ["< 0.40", "0.40 – 0.60", "0.60 – 0.80", "0.80 – 1.00", "> 1.00 (falla)"]
def grupo(r): return (r["tipo"], r["nombre"], r["piso"], r.get("punto"), r["x0"], r.get("portico"))

def panel(ax, R, filas, s):
    f, lims = compactar(R)
    dc = {}
    for r, x in zip(R["rotulas"], filas):
        g = grupo(r); v = x[f"V_{s}"] / x["VnN1"]
        p = dc.setdefault(g, {"dc": 0, "pos": []}); p["dc"] = max(p["dc"], v); p["pos"].append(r["pos"])
    XZ = R["XZ"]
    top = max(dc.values(), key=lambda p: p["dc"])
    for g, p in dc.items():
        if len(p["pos"]) < 2: continue
        (x1, z1), (x2, z2) = p["pos"][0], p["pos"][1]
        lo, hi, col, lw = next(t for t in BINS if t[0] <= p["dc"] < t[1])
        ax.plot([f(x1), f(x2)], [z1, z2], color=col, lw=lw, solid_capstyle="round", zorder=2 + p["dc"])
    (x1, z1), (x2, z2) = top["pos"][0], top["pos"][1]
    ax.annotate(f"{top['dc']:.2f}", ((f(x1) + f(x2)) / 2, (z1 + z2) / 2), xytext=(6, 4), textcoords="offset points",
                fontsize=7, color=TINTA, fontweight="bold", zorder=9)
    for n in R["base_nodos"]:
        x, z = XZ[n]
        ax.plot([f(x) - 0.6, f(x) + 0.6], [z, z], color="#7a6a52", lw=1.2, zorder=1)
    for m, a, b, c0, c1 in lims: ax.text((c0 + c1) / 2, -1.6, nombre_marco(m), ha="center", va="top", fontsize=7, color=GRIS)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_ylim(-2.6, R["H"] + 0.8)
    return top["dc"]

def figura(n, dr):
    fig, axs = plt.subplots(4, 1, figsize=(6.6, 6.9))
    k = 0
    for s in ("DE", "ME"):
        for b in ("rigida", "ise"):
            R = P[(n, dr, b)]["R"]; filas = C[f"{n}_{dr}_{b}"]["filas"]; ax = axs[k]; k += 1
            m = panel(ax, R, filas, s)
            ax.set_title(f"{'Sismo de diseño' if s == 'DE' else 'Sismo máximo'} · {'base rígida' if b == 'rigida' else 'con ISE'}:  "
                         f"D/C máxima {m:.2f}", fontsize=7.5, loc="left", color=TINTA)
    h = [Line2D([], [], color=c, lw=max(lw, 2.2), solid_capstyle="round") for _, _, c, lw in BINS]
    fig.legend(h, ETQ, ncol=5, fontsize=7, frameon=False, loc="lower center", title="Relación demanda/capacidad por cortante, $V_u/V_n$", title_fontsize=7)
    fig.tight_layout(rect=(0, 0.07, 1, 1), h_pad=0.2)
    for ext in ("pdf", "png"): fig.savefig(comun.SAL / f"cortante_{n}_{dr}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
if __name__ == "__main__":
    for dr in "YX": figura("3N", dr)
    print("figuras de cortante en", comun.SAL)
