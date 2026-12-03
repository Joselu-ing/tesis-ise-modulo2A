"""Pushover paso a paso: curva con los eventos y evolución del número de rótulas por estado."""
import pickle, sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "../ise/opensees")
import desempeno as DS
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
COL = {1: "#2E8B57", 2: "#F0C419", 3: "#E67E22", 4: "#C0392B"}
LAB = {1: "Fluencia (< IO)", 2: "IO – LS", 3: "LS – CP", 4: "> CP o εcu"}
fig, axs = plt.subplots(2, 2, figsize=(16 / 2.54, 11 / 2.54), sharex="col", gridspec_kw=dict(height_ratios=[1.2, 1]))
eventos = {}
DIR = sys.argv[1] if len(sys.argv) > 1 else "Y"
for j, (c, tit) in enumerate(((f"C3_{DIR}", "Base rígida"), (f"C4_{DIR}", "Con ISE"))):
    R = pickle.load(open(f"res2d/{c}.pkl", "rb")); E = DS.evaluar(R); n = R["iu"] + 1
    cv = R["curva"][:n]; d = 100 * cv[:, 0]
    cnt = np.zeros((n, 5)); prim = {}
    for i in range(n):
        est, _ = DS.estados(R, i)
        for k in range(5): cnt[i, k] = (est == k).sum()
        for k in (1, 2, 3, 4):
            if k not in prim and (est >= k).any():
                kk = int(np.argmax(est >= k)); r = R["rotulas"][kk]; prim[k] = (i, r)
        for t in ("COL", "VIGA"):
            if ("y" + t) not in prim:
                m = [q for q, r in enumerate(R["rotulas"]) if r["tipo"] == t and est[q] >= 1]
                if m: prim["y" + t] = (i, R["rotulas"][m[0]])
    ax = axs[0, j]; ax.plot(d, cv[:, 1], color="#0072B2" if j == 0 else "#D55E00", lw=1.6)
    marcas = [("yVIGA", "1.ª fluencia en viga", "o"), ("yCOL", "1.ª fluencia en columna", "s"), (2, "1.ª rótula > IO", "^"), (3, "1.ª rótula > LS", "D")]
    if "yVIGA" in prim and "yCOL" in prim and prim["yVIGA"][0] == prim["yCOL"][0]:
        i = prim["yVIGA"][0]; rv, rc = prim["yVIGA"][1], prim["yCOL"][1]
        ax.plot(d[i], cv[i, 1], "o", color="k", mfc="white", ms=5, zorder=5)
        ax.annotate(f"1.ª fluencia: viga {rv['nombre']} (eje {rv['portico']})\ny columna {rc['nombre']} (eje {rc['portico']})", (d[i], cv[i, 1]),
                    xytext=(8, -18), textcoords="offset points", fontsize=6)
        marcas = marcas[2:]
    for key, lab, mk in marcas:
        if key in prim:
            i, r = prim[key]; ax.plot(d[i], cv[i, 1], mk, color="k", mfc="white", ms=5, zorder=5)
            dx = -8 if i > 0.8 * n else 8
            ax.annotate(f"{lab}\n{'columna' if r['tipo'] == 'COL' else 'viga'} {r['nombre']}, eje {r['portico']}", (d[i], cv[i, 1]), xytext=(dx, -20),
                        textcoords="offset points", fontsize=6, ha="right" if dx < 0 else "left")
    for s in ("DE", "ME"):
        if E[s]["ok"]: ax.axvline(100 * E[s]["droof"], color="0.6", lw=0.8, ls="--"); ax.text(100 * E[s]["droof"] + 0.2, 20, s, fontsize=7, color="0.4")
    ax.plot(d[-1], cv[-1, 1], "x", color="k", ms=7); ax.set_ylim(0, 340)
    ax.set_title(f"({'ab'[j]})  {tit}, 3 niveles, dirección {DIR}", loc="left", fontweight="bold", fontsize=9)
    ax2 = axs[1, j]; base = np.zeros(n)
    for k in (1, 2, 3, 4):
        ax2.fill_between(d, base, base + cnt[:, k], color=COL[k], lw=0, label=LAB[k]); base = base + cnt[:, k]
    ax2.set_xlabel("Desplazamiento del techo (cm)"); ax2.set_xlim(0, None)
    eventos[c] = {str(k): (float(d[i]), r["tipo"], r["nombre"], r["portico"], r["piso"]) for k, (i, r) in prim.items()}
axs[0, 0].set_ylabel("Cortante basal (tf)"); axs[1, 0].set_ylabel("N.º de rótulas")
h, l = axs[1, 0].get_legend_handles_labels(); fig.legend(h, l, loc="outside lower center", ncol=4, fontsize=7)
suf = "" if DIR == "Y" else "_X"
fig.savefig(f"pushover_eventos{suf}.pdf"); fig.savefig(f"pushover_eventos{suf}.png", dpi=300)
import json; json.dump(eventos, open(f"eventos{suf}.json", "w"), indent=1); print(json.dumps(eventos, indent=0, ensure_ascii=False))
