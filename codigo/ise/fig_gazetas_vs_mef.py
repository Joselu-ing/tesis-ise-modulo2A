# -*- coding: utf-8 -*-
"""Comparación directa: ISE con resortes de Gazetas (subestructura) vs ISE con elementos finitos (medio continuo)."""
import json, os, pickle, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ise_post as PO
COL = PO.COL; GZ, FE, EM = COL["res"], COL["con"], "#a9a9a3"
cal = json.load(open("ise_calibracion_Y.json")); post = json.load(open("ise_post.json"))
fig = plt.figure(figsize=(15, 9.2)); gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=0.28)
# 1. rigideces por fila
ax = fig.add_subplot(gs[0, 0]); rows = cal["filas"]; x = np.arange(3); w = 0.26
nombres = [("kv", "vertical"), ("kh", "horizontal"), ("kr", "giro")]
for k, (key, lab) in enumerate(nombres):
    g = sum(r[key + "3"] for r in rows); f = sum(r[key + "_gr"] for r in rows)
    ax.bar(k - w / 2, 1.0, w * 0.92, color=GZ, label="Gazetas (16 zapatas)" if k == 0 else None)
    ax.bar(k + w / 2, f / g, w * 0.92, color=FE, label="Elementos finitos (grupo)" if k == 0 else None)
    ax.text(k + w / 2, f / g + 0.05, f"{f/g:.2f}", ha="center", fontsize=8)
ax.set_xticks(range(3)); ax.set_xticklabels([n for _, n in nombres]); ax.axhline(1, color=COL["gris"], lw=0.7)
ax.set_ylabel("rigidez total / rigidez de Gazetas"); ax.set_title("1. Rigidez de la cimentación", fontsize=10, loc="left")
ax.legend(fontsize=7.5, loc="upper left"); ax.grid(axis="x", visible=False)
# 2. periodos
ax = fig.add_subplot(gs[0, 1]); per = {2: (0.368, 0.488, 0.482), 3: (0.457, 0.590, 0.590)}
for j, n in enumerate((2, 3)):
    e, g, f = per[n]
    for k, (v, c, lab) in enumerate(((e, EM, "empotrado"), (g, GZ, "Gazetas"), (f, FE, "elementos finitos"))):
        ax.bar(j + (k - 1) * 0.27, v, 0.25, color=c, label=lab if j == 0 else None)
        ax.text(j + (k - 1) * 0.27, v + 0.008, f"{v:.3f}", ha="center", fontsize=7.5)
ax.set_xticks([0, 1]); ax.set_xticklabels(["2 niveles", "3 niveles"]); ax.set_ylabel("periodo fundamental T (s)")
ax.set_title("2. Periodo (alargamiento: Gazetas 1.33/1.29, MEF 1.31/1.29)", fontsize=10, loc="left"); ax.legend(fontsize=7.5, loc="upper left")
ax.set_ylim(0, 0.72); ax.grid(axis="x", visible=False)
# 3. curvas de capacidad
ax = fig.add_subplot(gs[0, 2])
for n, cas, ls in ((2, ("C1_Y", "C2_Y"), ":"), (3, ("C3_Y", "C4_Y"), "-")):
    rig = pickle.load(open(f"res2d/{cas[0]}.pkl", "rb")); gz = pickle.load(open(f"res2d/{cas[1]}.pkl", "rb"))
    fe = json.load(open(f"res_ise/po_continuo_{n}N.json"))
    for cur, iu, c, lab in ((rig["curva"], rig["iu"], EM, "empotrado"), (gz["curva"], gz["iu"], GZ, "Gazetas"), (np.array(fe["curva"]), fe["iu"], FE, "elementos finitos")):
        cur = np.array(cur); ax.plot(cur[:iu + 1, 0] * 100, cur[:iu + 1, 1], color=c, ls=ls, lw=1.6, label=f"{n}N {lab}")
ax.set_xlabel("desplazamiento de techo (cm)"); ax.set_ylabel("cortante basal (tf)")
ax.set_title("3. Curvas de capacidad (pushover)", fontsize=10, loc="left"); ax.legend(fontsize=6.8, ncol=2, loc="lower right")
# 4. historia de techo 3N
ax = fig.add_subplot(gs[1, 0:2])
for c, col, lab, lw in (("empotrado", EM, "empotrado", 0.9), ("resortes", GZ, "Gazetas (resortes + amortiguadores)", 1.1), ("continuo", FE, "elementos finitos (medio continuo)", 1.1)):
    r = PO.cargar(c, 3); rel = r["u"][:, -1] - (r["uff"] if c == "continuo" else 0.0)
    ax.plot(r["t"], rel * 100, color=col, lw=lw, label=f"{lab}: máx {abs(rel).max()*100:.1f} cm")
ax.set_xlim(2, 20); ax.set_xlabel("tiempo (s)"); ax.set_ylabel("desplazamiento de techo (cm)")
ax.set_title("4. Respuesta de techo, 3 niveles, sismo de diseño E.030", fontsize=10, loc="left"); ax.legend(fontsize=7.5, loc="lower right", ncol=3)
# 5. derivas
ax = fig.add_subplot(gs[1, 2]); env = post["envolventes"]
for n, ls in ((2, ":"), (3, "-")):
    H = PO.cargar("empotrado", n)["H"]; yy = np.repeat(H, 2)[1:-1]
    for c, col, lab in (("empotrado", EM, "empotrado"), ("resortes", GZ, "Gazetas"), ("continuo", FE, "MEF")):
        d = np.array(env[f"{c}_{n}N"]["deriva_max"]) * 100
        ax.plot(np.repeat(d, 2), yy, color=col, ls=ls, lw=1.6, label=f"{n}N {lab}")
ax.axvline(1.0, color=COL["gris"], lw=0.7, ls="--"); ax.text(1.02, 11.3, "1 % IO/DC", fontsize=7, color=COL["gris"])
ax.set_xlim(0, 1.4); ax.set_xlabel("deriva máxima (%)"); ax.set_ylabel("altura (m)")
ax.set_title("5. Derivas de entrepiso", fontsize=10, loc="left"); ax.legend(fontsize=6.8, ncol=2, loc="lower left")
fig.suptitle("ISE con resortes de Gazetas (subestructura) vs ISE con elementos finitos (suelo como medio continuo) – dirección Y", fontsize=12, x=0.01, ha="left")
fig.savefig("fig_gazetas_vs_mef.png", dpi=150, bbox_inches="tight"); fig.savefig("fig_gazetas_vs_mef.pdf", bbox_inches="tight")
