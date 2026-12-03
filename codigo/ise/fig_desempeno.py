# -*- coding: utf-8 -*-
"""Figuras y tablas del objetivo c): espectro de capacidad ATC-40, perfiles de deriva y resumen."""
import pickle, json, sys, math
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, "../ise/opensees")
import desempeno as DS
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
g = 9.80665
AZ, NA = "#0072B2", "#D55E00"
CS = {"SE": "#56B4E9", "DE": "#E69F00", "ME": "#CC79A7"}
res = {}
fig, axs = plt.subplots(2, 2, figsize=(16 / 2.54, 14 / 2.54), sharex=True, sharey=True, layout="constrained")
for j, dr in enumerate(("X", "Y")):
    for i, (c, tit) in enumerate((("C3", "Base rígida"), ("C4", "Con ISE"))):
        R = pickle.load(open(f"res2d/{c}_{dr}.pkl", "rb")); E = DS.evaluar(R); res[f"{c}_{dr}"] = E
        ax = axs[j, i]; Sd, Sa = DS.capacidad(R)
        ax.plot(100 * Sd, Sa, color=AZ if c == "C3" else NA, lw=1.8, zorder=4)
        ax.plot(100 * Sd[-1], Sa[-1], "x", color="k", ms=6, zorder=5)
        for s, fac in DS.SISMOS.items():
            T, Sd5, Sa5 = DS.demanda_adrs(fac); ax.plot(100 * Sd5, Sa5, color=CS[s], lw=0.9, ls="--")
            e = E[s]
            if e["ok"]:
                T, Sdr, Sar = DS.demanda_adrs(fac, e["SRA"], e["SRV"]); ax.plot(100 * Sdr, Sar, color=CS[s], lw=1.3)
                ax.plot(100 * e["dp"], e["ap"], "o", color=CS[s], mec="k", ms=6, zorder=6)
        txt = "\n".join(f"{s}: techo {100 * E[s]['droof']:.1f} cm, βeff {E[s]['beff']:.0f} %" if E[s]["ok"] else f"{s}: sin punto" for s in DS.SISMOS)
        ax.text(0.97, 0.97, txt, transform=ax.transAxes, ha="right", va="top", fontsize=7,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", lw=0.5))
        for Tl in (0.5, 1.0, 1.5):
            k = 4 * math.pi ** 2 / (Tl ** 2 * g); sd = np.linspace(0, 0.25, 50); ax.plot(100 * sd, sd * k, color="0.85", lw=0.6, zorder=0)
            x = min(0.25, 0.70 / k); ax.text(100 * x - 0.3, x * k - 0.05, f"T = {Tl} s", fontsize=7, color="0.55", ha="right", rotation=0)
        ax.set_title(f"({'abcd'[2 * j + i]})  {tit}, dirección {dr}", loc="left", fontweight="bold", fontsize=9)
        ax.set_xlim(0, 25); ax.set_ylim(0, 1.1)
        if j == 1: ax.set_xlabel("Desplazamiento espectral Sd (cm)")
    axs[j, 0].set_ylabel("Aceleración espectral Sa (g)")
h = [Line2D([], [], color=AZ, lw=1.8), Line2D([], [], color=NA, lw=1.8)] + [Line2D([], [], color=CS[s], lw=1.3) for s in DS.SISMOS] + \
    [Line2D([], [], color="0.4", lw=0.9, ls="--"), Line2D([], [], marker="o", color="0.6", mec="k", ls="none")]
fig.legend(h, ["Capacidad, base rígida", "Capacidad, con ISE", "SE (0.5 DE)", "DE (E.030)", "ME (1.25 DE)", "Demanda elástica 5 %", "Punto de desempeño"],
           loc="outside lower center", ncol=4, fontsize=7)
fig.savefig("espectro_capacidad_ATC40.pdf"); fig.savefig("espectro_capacidad_ATC40.png", dpi=300); plt.close(fig)

# perfiles de deriva en los puntos de desempeño
fig, axs = plt.subplots(1, 2, figsize=(16 / 2.54, 7 / 2.54), sharey=True)
for ax, dr in zip(axs, ("X", "Y")):
    for c, col in (("C3", AZ), ("C4", NA)):
        R = pickle.load(open(f"res2d/{c}_{dr}.pkl", "rb")); E = res[f"{c}_{dr}"]
        z = [R["Z"][p] for p in R["NIV"]]
        for s, ls in (("DE", "-"), ("ME", "--")):
            if not E[s]["ok"]: continue
            d = 100 * np.array(E[s]["derivas"]); x = np.repeat(d, 2); y = np.repeat(z, 2)[1:-1]
            ax.plot(x, y, color=col, ls=ls, lw=1.5)
    for lim, t in ((1.0, "IO"), (2.0, "LS")):
        ax.axvline(lim, color="0.5", lw=0.8, ls=":"); ax.text(lim + 0.03, 11.4, t, fontsize=7, color="0.4")
    ax.set_xlim(0, 2.3); ax.set_xlabel("Deriva de entrepiso (%)"); ax.set_title(f"Dirección {dr}", loc="left", fontweight="bold", fontsize=9)
    ax.set_yticks(z, ["Base", "Nivel 1", "Nivel 2", "Nivel 3"])
axs[0].set_ylabel("")
h = [Line2D([], [], color=AZ, lw=1.5), Line2D([], [], color=NA, lw=1.5), Line2D([], [], color="0.4", lw=1.5), Line2D([], [], color="0.4", lw=1.5, ls="--")]
fig.legend(h, ["Base rígida", "Con ISE", "Sismo de diseño", "Sismo máximo"], loc="outside lower center", ncol=4, fontsize=7)
fig.savefig("derivas_desempeno.pdf"); fig.savefig("derivas_desempeno.png", dpi=300); plt.close(fig)

# resumen JSON (también para 2N)
for c in ("C1", "C2"):
    for dr in ("X", "Y"):
        res[f"{c}_{dr}"] = DS.evaluar(pickle.load(open(f"res2d/{c}_{dr}.pkl", "rb")))
limpio = {k: {s: {a: b for a, b in e.items() if a not in ("hist", "estados", "thp")} for s, e in v.items()} for k, v in res.items()}
json.dump(limpio, open("desempeno_2d.json", "w"), indent=1, default=float)
for k in sorted(limpio):
    for s, e in limpio[k].items():
        print(k, s, f"{100*e['droof']:.1f} cm, V={e['V']:.0f}, βeff={e['beff']:.1f}, Teff={e['Teff']:.2f}, dmax={100*e['dmax']:.2f}%, {e['nivel_txt']}, {e['n_estado']}")
