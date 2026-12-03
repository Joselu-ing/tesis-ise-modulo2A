# Planta de cimentación del Módulo 2A (3 niveles): cumple / no cumple por verificación
import json, sys, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
sys.path.insert(0, "../ise"); from ise_continuo import PUNTOS
exec(open("verificar.py").read().split("def estado")[0].split("R = json")[0])   # importa os, SEC
exec("\n".join(l for l in open("verificar.py").read().splitlines() if l.startswith(("SEC =", "COL =", "       \"")) ))
N = sys.argv[1] if len(sys.argv) > 1 else "3N"
V = {r["punto"]: r for r in json.load(open("verificacion.json"))[N]}; A = json.load(open("asce41_zapatas.json"))
OK, NO, INK, MUTED = "#1baf7a", "#d64545", "#1f2328", "#6b7280"
QADM = 29.8
crit = [("(a) Presión en servicio  q ≤ qadm = 2.98 kg/cm²", lambda p: V[p]["q_serv"] <= QADM),
        ("(b) Volteo con sismo E.030 (0.8E): resultante dentro de la zapata", lambda p: V[p]["estado_sis"] != "vuelco"),
        ("(c) Deslizamiento con sismo E.030: FS ≥ 1.25", lambda p: V[p]["FS_desl"] >= 1.25),
        ("(d) ASCE 41-23, sismo de diseño: M ≤ Mc en X y en Y", lambda p: all(0 < A[f"{N}_{d}"][p]["DE"]["ratio"] <= 1 for d in "XY"))]
def valor(k, p):
    r = V[p]
    if k == 0: return f"{r['q_serv']/10:.2f}"
    if k == 1: return f"e/L {min(r['eL_sis'], 9.99):.2f}"
    if k == 2: return f"FS {r['FS_desl']:.2f}"
    rx, ry = (A[f"{N}_{d}"][p]["DE"]["ratio"] for d in "XY")
    return f"X {'tracc.' if rx < 0 else f'{rx:.1f}'} · Y {ry:.1f}"
fig, axs = plt.subplots(2, 2, figsize=(15, 9.6))
for k, (ax, (tit, f)) in enumerate(zip(axs.flat, crit)):
    for x in sorted({c[0] for c in PUNTOS.values()}): ax.axvline(x, color="#d0d4da", lw=0.7, ls="-.", zorder=0)
    for y in sorted({c[1] for c in PUNTOS.values()}): ax.axhline(y, color="#d0d4da", lw=0.7, ls="-.", zorder=0)
    n_ok = 0
    for p, (x, y) in PUNTOS.items():
        r = V[p]; Bx, By = r["Bx"], r["By"]; ok = f(p); n_ok += ok
        ax.add_patch(Rectangle((x - Bx/2, y - By/2), Bx, By, fc=OK if ok else NO, ec="white", lw=2, alpha=0.9, zorder=2))
        for (a, b, c, d) in SEC[COL[p]]: ax.add_patch(Rectangle((x + a, y + b), c - a, d - b, fc="#3a3f47", ec="none", zorder=3))
        ax.text(x, y + By/2 + 0.18, f"{p} · {r['zapata'].replace('Z-1G','Z-1')}", ha="center", va="bottom", fontsize=8.5, color=INK)
        if p == "16": ax.text(x + Bx/2 + 0.12, y, valor(k, p).replace(" · ", "\n"), ha="left", va="center", fontsize=8, color=MUTED)
        else: ax.text(x - (0.35 if p == "12" else 0), y - By/2 - 0.18, valor(k, p), ha="center", va="top", fontsize=8, color=MUTED)
    ax.set_title(f"{tit}\ncumplen {n_ok} de 16", loc="left", fontsize=10.5, color=INK)
    ax.set_xlim(-1.6, 25.6); ax.set_ylim(1.2, 13.0); ax.set_aspect("equal")
    ax.set_xticks(sorted({c[0] for c in PUNTOS.values()})); ax.set_yticks(sorted({c[1] for c in PUNTOS.values()}))
    ax.tick_params(labelsize=8, colors=MUTED); ax.spines[:].set_visible(False)
fig.legend(handles=[Patch(fc=OK, label="Cumple"), Patch(fc=NO, label="No cumple"), Patch(fc="#3a3f47", label="Columna")],
           loc="lower center", ncol=3, frameon=False, fontsize=11)
fig.suptitle(("Zapatas del Módulo 2A con el tercer nivel:" if N == "3N" else "Zapatas del Módulo 2A actual (2 niveles):") + " planta de cimentación (cotas en m, al eje)", x=0.02, ha="left", fontsize=13, color=INK)
fig.tight_layout(rect=(0, 0.04, 1, 0.96)); fig.savefig(f"fig_zapatas_planta_{N}.png", dpi=130); fig.savefig(f"fig_zapatas_planta_{N}.pdf")
