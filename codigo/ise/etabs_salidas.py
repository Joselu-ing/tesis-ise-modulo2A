# -*- coding: utf-8 -*-
"""Salidas "estilo ETABS" del pushover con rótulas concentradas: propiedades de rótula, tabla de la curva pushover
por paso con los rangos de las rótulas, deformadas con los colores de ETABS, comparación con el modelo de fibras."""
import pickle, json, sys, math
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, "../ise/opensees")
import rotulas_etabs as RE, desempeno as DS
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
COL = RE.COLOR_ETABS
ORD_D = ["A-B", "B-IO", "IO-LS", "LS-CP", ">CP"]; ORD_C = ["A-B", "B-C", "C-D", "D-E", ">E"]

def color_etabs(d, c):
    if c == ">E" or c == "D-E": return "E" if c == ">E" else "D"
    if c == "C-D": return "C"
    return {"A-B": None, "B-IO": "B", "IO-LS": "IO", "LS-CP": "LS", ">CP": "CP"}[d]

# ---------------------------------------------------------------- 1. propiedades de rótula (como el cuadro de ETABS)
T = json.load(open("rotulas_3N_Y.json"))
fig, axs = plt.subplots(1, 2, figsize=(16 / 2.54, 6.5 / 2.54))
for ax, (nom, q, tit) in zip(axs, (("Y_BDE|apoyo", T["viga"]["Y_BDE|apoyo"], "(a) Viga V-103, apoyo (M3)"),
                                    ("C1|Story1", T["col"]["C1|Story1"], "(b) Columna B-1 (sección T), nivel 1 (M3)"))):
    a, b, c = q["a"], q["b"], q["c"]
    for signo, My, ls in ((1, q["Mp"], "-"), (-1, q["Mm"], "--")):
        x = [0, 0, a, a, b, b + 0.01]; y = [0, 1, 1.1, c, c, 0.0]
        ax.plot([signo * v for v in x], [signo * v for v in y], color="k", lw=1.3, ls=ls)
    for k, (xx, yy) in zip("ABCDE", [(0, 0), (0, 1), (a, 1.1), (a, c), (b, c)]):
        ax.plot(xx, yy, "o", color="k", ms=3.5); ax.text(xx + 0.001, yy + 0.05, k, fontsize=7.5, fontweight="bold")
    for k in ("IO", "LS", "CP"):
        ax.axvline(q[k], color=COL[k], lw=1.2, ls=":"); ax.text(q[k], 1.22, k, color=COL[k] if k != "LS" else "#00A0A0", fontsize=7, ha="center", fontweight="bold")
    ax.axhline(0, color="0.7", lw=0.5); ax.axvline(0, color="0.7", lw=0.5)
    ax.set_xlim(-b - 0.015, b + 0.02); ax.set_ylim(-1.25, 1.38); ax.set_xlabel("Giro plástico θp (rad)"); ax.set_title(tit, loc="left", fontsize=8.5, fontweight="bold")
    ax.text(0.98, 0.04, f"My+ = {q['Mp']:.1f} tf·m\nMy− = {q['Mm']:.1f} tf·m\na = {a:.3f}, b = {b:.3f}, c = {c:.2f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5,
            bbox=dict(fc="white", ec="0.8", lw=0.5))
axs[0].set_ylabel("M / My")
fig.savefig("etabs_rotula_propiedades.pdf"); fig.savefig("etabs_rotula_propiedades.png", dpi=300); plt.close(fig)

# ---------------------------------------------------------------- 2. tabla de la curva pushover (como ETABS)
def tabla_pushover(R):
    filas = []
    for i in range(R["iu"] + 1 if R["iu"] + 1 < len(R["curva"]) else len(R["curva"])):
        des, cur, tp = RE.estados_etabs(R, R["rot"][i])
        f = dict(Paso=i, Desplazamiento_m=round(R["curva"][i, 0], 4), Cortante_tf=round(R["curva"][i, 1], 2))
        for k in ORD_C: f[k] = cur.count(k)
        f["A-IO"] = des.count("A-B") + des.count("B-IO")
        for k in ("IO-LS", "LS-CP", ">CP"): f[k] = des.count(k)
        f["Total"] = len(des); filas.append(f)
    return pd.DataFrame(filas)

tablas = {}
with pd.ExcelWriter("etabs_tablas_pushover.xlsx") as w:
    for c in ("C3_X", "C4_X", "C3_Y", "C4_Y", "C1_X", "C2_X", "C1_Y", "C2_Y"):
        R = pickle.load(open(f"res2d_rot/{c}.pkl", "rb")); df = tabla_pushover(R); tablas[c] = df
        df.to_excel(w, sheet_name=f"PUSH {c}", index=False)
json.dump({k: v.to_dict("records") for k, v in tablas.items()}, open("etabs_tablas_pushover.json", "w"))

# ---------------------------------------------------------------- 3. deformadas con los colores de ETABS
def deformada(ax, R, i, esc=10.0):
    x0s = sorted({d["x0"] for d in R["dibujo"]}); dyrow = R["H"] + 4.5; nf = int(np.ceil(len(x0s) / 2)) if R["dir"] == "Y" else len(x0s)
    rng = {x0: (min(p[0] - x0 for d in R["dibujo"] if d["x0"] == x0 for p in (d["ni"], d["nj"])),
                max(p[0] - x0 for d in R["dibujo"] if d["x0"] == x0 for p in (d["ni"], d["nj"]))) for x0 in x0s}
    off = {}
    for f in range(2):
        pos = 0.0
        for x0 in x0s[f * nf:(f + 1) * nf]:
            off[x0] = (pos - rng[x0][0] - x0, -f * dyrow); pos += rng[x0][1] - rng[x0][0] + 3.0
    zs = [0.0] + [R["Z"][p] for p in R["NIV"][1:]]; us = np.r_[R["base_u"][i], R["pisos"][i]]
    ux = lambda z: esc * np.interp(z, zs, us)
    for d in R["dibujo"]:
        ox, oy = off[d["x0"]]
        (xa, za), (xb, zb) = d["ni"], d["nj"]
        ax.plot([xa + ox, xb + ox], [za + oy, zb + oy], color="0.85", lw=0.6)
        ax.plot([xa + ox + ux(za), xb + ox + ux(zb)], [za + oy, zb + oy], color="0.25" if d["tipo"] != "VOLADO" else "0.6", lw=0.8)
    des, cur, tp = RE.estados_etabs(R, R["rot"][i])
    for k, r in enumerate(R["rotulas"]):
        ce = color_etabs(des[k], cur[k])
        if ce is None: continue
        ox, oy = off[r["x0"]]; x, z = r["pos"]
        ax.plot(x + ox + ux(z), z + oy, "o", ms=3.4, color=COL[ce], mec="k", mew=0.3, zorder=5)
    for x0 in x0s:
        ox, oy = off[x0]; nom = [m for m, xx in R["marcos"] if abs(xx - x0) < 1e-6][0]
        ax.text(x0 + ox + sum(rng[x0]) / 2, oy - 0.9, f"Eje {nom}" if len(nom) == 1 else f"Col. {nom}", ha="center", va="top", fontsize=5.8)
    ax.set_aspect("equal"); ax.axis("off")

for c in ("C4_Y", "C4_X", "C3_Y", "C3_X"):
    R = pickle.load(open(f"res2d_rot/{c}.pkl", "rb")); Ev = DS.evaluar(R); n = R["iu"]
    des0 = [RE.estados_etabs(R, R["rot"][i])[0] for i in range(n + 1)]
    i_y = next(i for i in range(n + 1) if any(d != "A-B" for d in des0[i]))
    pasos = [("Primera rótula (paso %d)" % i_y, i_y)]
    for s in ("DE", "ME"):
        if Ev[s]["ok"]: pasos.append((f"Punto de desempeño {s} (paso {Ev[s]['paso']})", Ev[s]["paso"]))
    pasos.append((f"Estado último (paso {n})", n))
    fig, axs = plt.subplots(2, 2, figsize=(16 / 2.54, 11.5 / 2.54), layout="none"); axs = axs.ravel()
    for ax, (tit, i) in zip(axs, pasos):
        deformada(ax, R, i); ax.set_title(f"{tit}\ntecho {100 * R['curva'][i, 0]:.1f} cm, V = {R['curva'][i, 1]:.0f} tf", loc="left", fontsize=7.3, fontweight="bold")
    for ax in axs[len(pasos):]: ax.axis("off")
    h = [Line2D([], [], marker="o", ls="none", color=COL[k], mec="k", mew=0.3, ms=5) for k in ("B", "IO", "LS", "CP", "C", "D", "E")]
    fig.legend(h, ["B", "IO", "LS", "CP", "C", "D", "E"], loc="lower center", ncol=7, fontsize=7, frameon=False)
    fig.subplots_adjust(hspace=0.22, wspace=0.06, bottom=0.07, top=0.93, left=0.01, right=0.99)
    fig.savefig(f"etabs_deformada_{c}.pdf"); fig.savefig(f"etabs_deformada_{c}.png", dpi=300); plt.close(fig)

# ---------------------------------------------------------------- 4. fibras frente a rótulas concentradas
fig, axs = plt.subplots(1, 2, figsize=(16 / 2.54, 6.8 / 2.54), sharey=True)
for ax, dr in zip(axs, ("X", "Y")):
    for c, col, ls in (("C3", "#0072B2", "-"), ("C4", "#D55E00", "-")):
        for carpeta, lsx, lab in (("res2d", "-", "fibras"), ("res2d_rot", "--", "rótulas")):
            R = pickle.load(open(f"{carpeta}/{c}_{dr}.pkl", "rb")); cv = R["curva"][: R["iu"] + 1]
            ax.plot(100 * cv[:, 0], cv[:, 1], color=col, ls=lsx, lw=1.5)
            ax.plot(100 * cv[-1, 0], cv[-1, 1], "x", color=col, ms=5)
    ax.set_title(f"3 niveles, dirección {dr}", loc="left", fontsize=9, fontweight="bold"); ax.set_xlabel("Desplazamiento del techo (cm)"); ax.set_xlim(0, None); ax.set_ylim(0, 350)
axs[0].set_ylabel("Cortante basal (tf)")
h = [Line2D([], [], color="#0072B2", lw=1.5), Line2D([], [], color="#D55E00", lw=1.5), Line2D([], [], color="0.3", lw=1.5), Line2D([], [], color="0.3", lw=1.5, ls="--")]
fig.legend(h, ["Base rígida", "Con ISE", "Fibras (Mander + Steel02)", "Rótulas ASCE 41 (como ETABS)"], loc="outside lower center", ncol=4, fontsize=7)
fig.savefig("fibras_vs_rotulas.pdf"); fig.savefig("fibras_vs_rotulas.png", dpi=300); plt.close(fig)
print("ok")
