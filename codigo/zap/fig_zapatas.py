import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
V = json.load(open("verificacion.json")); A = json.load(open("asce41_zapatas.json"))
pts = [r["punto"] for r in V["3N"]]; zap = {r["punto"]: r["zapata"].replace("Z-1G", "Z-1") for r in V["3N"]}
lab = [f"{p}\n{zap[p]}" for p in pts]; x = np.arange(len(pts)); w = 0.38
C2, C3, INK, MUTED = "#8fb8e8", "#2a78d6", "#1f2328", "#6b7280"
fig, ax = plt.subplots(3, 1, figsize=(13, 12.5))
# (a) presión de servicio con momentos de gravedad
for k, (n, c) in enumerate((("2N", C2), ("3N", C3))):
    q = [r["q_serv"] / 10 for r in V[n]]; ax[0].bar(x + (k - 0.5) * w, q, w - 0.04, color=c, label=f"{n[0]} niveles", zorder=3)
ax[0].axhline(2.98, color="#c0392b", lw=1.6, ls="--", zorder=4, label="qadm = 2.98 kg/cm²")
ax[0].set_ylim(0, 4.6); ax[0].set_ylabel("presión máxima (kg/cm²)"); ax[0].set_title("(a) Presión sobre el suelo en servicio (CM + CV, con los momentos de gravedad)", loc="left", fontsize=11)
# (b) excentricidad con sismo E.030 (0.8E): e/L, núcleo central 1/6 y borde 1/2
for k, (n, c) in enumerate((("2N", C2), ("3N", C3))):
    e = [min(r["eL_sis"], 3.4) for r in V[n]]; ax[1].bar(x + (k - 0.5) * w, e, w - 0.04, color=c, label=f"{n[0]} niveles", zorder=3)
ax[1].axhline(1 / 6, color="#eda100", lw=1.6, ls="--", zorder=4, label="e/L = 1/6: empieza el levantamiento")
ax[1].axhline(0.5, color="#c0392b", lw=1.6, ls="--", zorder=4, label="e/L = 1/2: resultante fuera de la zapata (vuelco)")
ax[1].set_ylabel("excentricidad e/L"); ax[1].set_title("(b) Excentricidad de la carga con sismo E.030 (CM + CV ± 0.8E, base empotrada, R = 4.5)", loc="left", fontsize=11)
# (c) ASCE 41-23: M / Mc en el sismo de diseño, 3 niveles con ISE
for k, (d, c) in enumerate((("Y", "#1baf7a"), ("X", "#7a5af8"))):
    r = [A[f"3N_{d}"][p]["DE"]["ratio"] for p in pts]; r = [v if v > 0 else 7.0 for v in r]   # columna 9 en X: tracción neta
    b = ax[2].bar(x + (k - 0.5) * w, np.minimum(r, 7.0), w - 0.04, color=c, label=f"pushover en {d}", zorder=3)
ax[2].axhline(1.0, color="#c0392b", lw=1.6, ls="--", zorder=4, label="M = Mc: la zapata cabecea")
ax[2].text(8 + w / 2, 7.05, "tracción", ha="center", fontsize=8, color=MUTED)
ax[2].set_ylabel("M / Mc"); ax[2].set_ylim(0, 8.2)
ax[2].set_title("(c) ASCE 41-23: momento en la zapata / capacidad de cabeceo, sismo de diseño (3 niveles con ISE)", loc="left", fontsize=11)
for a in ax:
    a.set_xticks(x); a.set_xticklabels(lab, fontsize=8.5); a.grid(axis="y", alpha=0.3, zorder=0)
    a.spines[["top", "right"]].set_visible(False); a.legend(fontsize=9, loc="upper left", frameon=False, ncol=3)
ax[2].set_xlabel("columna y tipo de zapata")
fig.tight_layout(); fig.savefig("fig_zapatas.png", dpi=130); fig.savefig("fig_zapatas.pdf")
