"""Figura del efecto de la ISE en el pabellón de 3 niveles (giro de las zapatas, momentos en la base y
reparto del desplazamiento de techo). Usa resultados/pushover.pkl (pushovers.py)."""
import pickle, json, numpy as np
import comun
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sismo_ise import entrada
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
P = pickle.load(open(comun.SAL / "pushover.pkl", "rb"))
LX = {0.0: "A", 4.2: "B", 8.4: "C", 12.6: "D", 16.8: "E", 21.0: "F", 23.0: "16"}; LY = {3.0: "1", 7.1: "2", 11.2: "3"}
AZ, NA, VE, GR, TI, SU = "#2a78d6", "#d9822b", "#7a6a52", "#c9ced6", "#1f2328", "#6b7280"
d = entrada.leer_excel(comun.excel("3N"))
lab = lambda p: "16" if p == "16" else f"{LX[round(d['PUNTOS'][p][0],1)]}-{LY[round(d['PUNTOS'][p][1],1)]}"
def est(ax):
    ax.grid(True, axis="x", color="#e5e7eb", lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.tick_params(colors=SU, labelsize=7)
datos = {}
for dr in "XY":
    Rr, Ri = P[("3N", dr, "rigida")]["R"], P[("3N", dr, "ise")]["R"]
    out = {}
    for s in ("DE", "ME"):
        e = P[("3N", dr, "ise")]["E"][s]["ATC-40"]; i = e["paso"]; ci = Ri["curva"]
        wi = (e["droof"] - ci[i - 1, 0]) / (ci[i, 0] - ci[i - 1, 0]); L = lambda A: (1 - wi) * np.asarray(A[i - 1]) + wi * np.asarray(A[i])
        u = e["droof"]; V = float(L(ci[:, 1]))
        cr = Rr["curva"]; im = int(np.argmax(cr[:, 1])); j = int(np.searchsorted(cr[:im + 1, 1], V)); j = max(1, min(j, im))
        w = (V - cr[j - 1, 1]) / (cr[j, 1] - cr[j - 1, 1]); u_rig = cr[j - 1, 0] + w * (cr[j, 0] - cr[j - 1, 0])
        Mr = {lab(p): abs((1 - w) * Rr["reac"][j - 1][k][2] + w * Rr["reac"][j][k][2]) for k, p in enumerate(Rr["bases_pt"])}
        Mi = {lab(p): abs(L(Ri["reac"])[k][2]) for k, p in enumerate(Ri["bases_pt"])}
        idx = {t: k for k, t in enumerate(Ri["U_tags"])}
        UU = L(Ri["U"]); th = {lab(p): -1000 * UU[idx[nb]][2] for p, nb in zip(Ri["bases_pt"], Ri["base_nodos"])}
        tr = float(L(Ri["base_u0"]))
        out[s] = dict(u=100 * u, V=V, est=100 * u_rig, tras=100 * tr, giro=100 * (u - u_rig - tr), Mr=Mr, Mi=Mi, th=th,
                      redM=100 * (1 - sum(Mi.values()) / sum(Mr.values())))
    datos[dr] = out
    print(dr, {s: (round(v["u"], 2), round(v["est"], 2), round(v["tras"], 3), round(v["giro"], 2), round(v["redM"], 1)) for s, v in out.items()})

fig = plt.figure(figsize=(6.6, 7.4)); gs = fig.add_gridspec(3, 2, height_ratios=[0.8, 1.5, 1.5], hspace=0.55, wspace=0.35)
# (a) descomposición del desplazamiento de techo
ax = fig.add_subplot(gs[0, :]); filas = [(dr, s) for dr in "XY" for s in ("DE", "ME")]
y = np.arange(len(filas))[::-1]
for yy, (dr, s) in zip(y, filas):
    v = datos[dr][s]; a, b, c_ = v["est"], v["giro"], v["tras"]
    ax.barh(yy, a, color=GR, height=0.6); ax.barh(yy, b, left=a, color=NA, height=0.6); ax.barh(yy, c_, left=a + b, color=AZ, height=0.6)
    ax.text(a + b + c_ + 0.15, yy, f"{v['u']:.1f} cm  (cimentación {100 * (b + c_) / v['u']:.0f} %)", va="center", fontsize=7, color=TI)
ax.set_yticks(y); ax.set_yticklabels([f"{dr} · {'sismo de diseño' if s == 'DE' else 'sismo máximo'}" for dr, s in filas], fontsize=7)
ax.set_xlabel("Desplazamiento del techo en el punto de desempeño con ISE (cm)", fontsize=8); ax.set_xlim(0, 17); est(ax)
ax.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in (GR, NA, AZ)],
          ["Deformación de la estructura (base rígida, mismo cortante)", "Giro y asiento de las zapatas", "Traslación de las zapatas"],
          fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.42), ncol=2)
ax.set_title("a) Origen del desplazamiento del techo", fontsize=8.5, loc="left", color=TI, pad=30)
# (b) giro de cada zapata y (c) momento en la base de cada columna, sismo de diseño
for col, dr in enumerate("XY"):
    v = datos[dr]["DE"]; cols = sorted(v["th"], key=lambda c: ("Z", 0) if c == "16" else (c[0], int(c[2]))); yv = np.arange(len(cols))[::-1]
    ax = fig.add_subplot(gs[1, col]); ax.barh(yv, [v["th"][c] for c in cols], color=VE, height=0.65)
    ax.set_yticks(yv); ax.set_yticklabels(cols, fontsize=6.5); ax.set_xlabel("Giro de la zapata (mrad)", fontsize=7.5); est(ax)
    ax.set_title(f"b) Giro de las zapatas, dirección {dr}, DE", fontsize=8.5, loc="left", color=TI)
    ax = fig.add_subplot(gs[2, col]); h = 0.38
    ax.barh(yv + h / 2, [v["Mr"][c] for c in cols], height=h, color=GR, label="Base rígida")
    ax.barh(yv - h / 2, [v["Mi"][c] for c in cols], height=h, color=AZ, label="Con ISE")
    ax.set_yticks(yv); ax.set_yticklabels(cols, fontsize=6.5); ax.set_xlabel("Momento en la base de la columna (tf·m)", fontsize=7.5); est(ax)
    ax.set_title(f"c) Momento en la base, {dr}, DE (−{v['redM']:.0f} %)", fontsize=8.5, loc="left", color=TI)
    if col == 1: ax.legend(fontsize=7, frameon=False, loc="lower center", bbox_to_anchor=(-0.2, -0.45), ncol=2)
for ext in ("pdf", "png"): fig.savefig(comun.SAL / f"efecto_ise_3N.{ext}", dpi=200, bbox_inches="tight")
json.dump(datos, open(comun.SAL / "efecto_ise.json", "w"), indent=1, default=float)
