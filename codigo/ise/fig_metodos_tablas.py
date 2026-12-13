"""Tablas de nivel de desempeño por método (figura de comparación, panel c dividido por sismo: SE, DE y ME)."""
import json, os, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams["font.family"] = "Inter"
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "res_ise", "metodos", "comparacion.json")))
casos = [("empotrado_2N", "2N empotrado"), ("gazetas_2N", "2N Gazetas"), ("ff3d_2N", "2N 3D relleno"), ("empotrado_3N", "3N empotrado"),
         ("gazetas_3N", "3N Gazetas"), ("ff3d_3N", "3N 3D relleno"), ("ff3d_E1_3N", "3N 3D + E1"), ("ff3d_E12_3N", "3N 3D + E12")]
met = ["ATC-40", "FEMA 440", "ASCE 41-23"]
COL = {"IO": "#a3dbb7", "DC": "#f7d58f", "LS": "#f2a37c", "CP": "#e06666"}
ABR = {"Ocupación inmediata": "IO", "Control de daño": "DC", "Seguridad de vida": "LS", "Estabilidad estructural": "CP"}
for k, s in enumerate(("SE", "DE", "ME"), 1):
    fig, ax = plt.subplots(figsize=(4.75, 3.56))
    for i, (c, lab) in enumerate(casos):
        y = len(casos) - 1 - i
        ax.text(-0.06, y + 0.5, lab, ha="right", va="center", fontsize=8)
        for j, m in enumerate(met):
            e = D[c][s][m]; nv = ABR.get(e["nivel_txt"], "CP") if e.get("ok") else "CP"
            ax.add_patch(Rectangle((j + 0.02, y + 0.04), 0.96, 0.92, color=COL[nv], lw=0))
            bold = nv != "IO"; tc = "#7a1f1f" if bold else "#333333"
            ax.text(j + 0.5, y + 0.64, nv, ha="center", va="center", fontsize=7.5, color=tc, fontweight="bold" if bold else "normal")
            ax.text(j + 0.5, y + 0.33, ("%.2f %%" % (e["dmax"] * 100)) if e.get("ok") else "—", ha="center", va="center", fontsize=7.5, color=tc, fontweight="bold" if bold else "normal")
    for j, m in enumerate(met):
        ax.text(j + 0.5, -0.35, f"{s}\n{m}", ha="center", va="top", fontsize=7.5)
    ax.axvline(0, color="#666666", lw=0.8)
    ax.set_xlim(0, 3); ax.set_ylim(-0.05, len(casos)); ax.axis("off")
    fig.savefig(f"fig_metodos_comparacion_p3_{k}.pdf", bbox_inches="tight")
    plt.close(fig)
print("ok tablas")
