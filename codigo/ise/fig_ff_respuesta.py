# -*- coding: utf-8 -*-
"""Respuesta del edificio con la cimentación afinada en FreeFEM 3D vs Gazetas y el continuo 2D."""
import json, os, pickle, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ise_post as PO
COL = PO.COL
CAS = [("empotrado", "empotrado", "#a9a9a3", "-"), ("resortes", "Gazetas (resortes z = 0)", COL["res"], "-"),
       ("continuo", "continuo 2D (OpenSees)", COL["emp"], "-"), ("ff3d_vacio_ffm", "3D sin relleno (d = 0)", "#8a5cc2", "-"),
       ("ff3d_relleno50_ffm", "3D relleno 0.5G", COL["con"], "-"), ("ff3d_relleno50_fim", "3D relleno 0.5G + FIM", "#0b6e4f", "--")]
R = json.load(open("res_ise/ff_resumen_th.json"))
fig = plt.figure(figsize=(15, 9.5)); gs = fig.add_gridspec(2, 3, hspace=0.36, wspace=0.27)
ax = fig.add_subplot(gs[0, 0:2])
for c, lab, col, ls in CAS:
    r = PO.cargar(c, 3); rel = r["u"][:, -1] - (r["uff"] if c == "continuo" else 0.0)
    ax.plot(r["t"], rel * 100, color=col, ls=ls, lw=1.0 if c != "empotrado" else 0.8, label=f"{lab}: {abs(rel).max()*100:.1f} cm")
ax.set_xlim(3, 17); ax.set_xlabel("tiempo (s)"); ax.set_ylabel("desplazamiento de techo (cm)")
ax.set_title("(a) Desplazamiento de techo, 3 niveles, sismo de diseño E.030 (relativo al campo libre)", fontsize=9.5, loc="left")
ax.legend(fontsize=7.5, ncol=3, loc="lower center")
ax = fig.add_subplot(gs[0, 2])
for n, ls in ((2, ":"), (3, "-")):
    H = PO.cargar("empotrado", n)["H"]; yy = np.repeat(H, 2)[1:-1]
    for c, lab, col, _ in CAS:
        d = np.array(R[f"{c}_{n}N"].get("drift_est", R[f"{c}_{n}N"]["drift"])) * 100   # deriva de la estructura
        ax.plot(np.repeat(d, 2), yy, color=col, ls=ls, lw=1.5, label=lab if n == 3 else None)
ax.axvline(1.0, color=COL["gris"], lw=0.7, ls="--"); ax.text(1.02, 11.4, "1 % IO/DC", fontsize=7, color=COL["gris"])
ax.set_xlim(0, 1.7); ax.set_xlabel("deriva máxima (%)"); ax.set_ylabel("altura (m)")
ax.set_title("(b) Derivas (— 3N, ··· 2N)", fontsize=9.5, loc="left"); ax.legend(fontsize=6.8, loc="lower left")
# (c) pushover
ax = fig.add_subplot(gs[1, 0:2])
for n, cas, ls in ((2, ("C1_Y", "C2_Y"), ":"), (3, ("C3_Y", "C4_Y"), "-")):
    curvas = [("empotrado", pickle.load(open(f"res2d/{cas[0]}.pkl", "rb")), "#a9a9a3"), ("Gazetas", pickle.load(open(f"res2d/{cas[1]}.pkl", "rb")), COL["res"]),
              ("continuo 2D", json.load(open(f"res_ise/po_continuo_{n}N.json")), COL["emp"])]
    for cs, lab, col in (("vacio", "3D sin relleno", "#8a5cc2"), ("relleno50", "3D relleno 0.5G", COL["con"])):
        f = f"res_ise/po_ff3d_{cs}_{n}N.json"
        if os.path.exists(f): curvas.append((lab, json.load(open(f)), col))
    for lab, d, col in curvas:
        cur = np.array(d["curva"]); iu = d["iu"]
        ax.plot(cur[:iu + 1, 0] * 100, cur[:iu + 1, 1], color=col, ls=ls, lw=1.6, label=f"{n}N {lab}")
        ax.plot(cur[iu, 0] * 100, cur[iu, 1], "o", color=col, ms=4)
ax.set_xlabel("desplazamiento de techo (cm)"); ax.set_ylabel("cortante basal (tf)")
ax.set_title("(c) Curvas de capacidad, dirección Y (● = estado último)", fontsize=9.5, loc="left"); ax.legend(fontsize=7, ncol=2, loc="lower right")
# (d) incremento de deriva del 1er piso respecto de la base empotrada: promedio de los siete registros reales
import glob
def _prom(m, n):
    v = [json.load(open(f)) for f in sorted(glob.glob(f"registros/res/DE_{m}_{n}N_R*_*.json"))]
    v = np.array([x.get("drift_est", x["drift"])[0] for x in v]).reshape(-1, 2).max(axis=1)   # máximo de las dos componentes
    return v.mean()
CASR = [("resortes", "Gazetas (resortes z = 0)", COL["res"]), ("resortes-fim", "Gazetas + FIM", "#f2a65a"),
        ("ff3d-vacio", "3D sin relleno + FIM", "#8a5cc2"), ("ff3d", "3D relleno 0.5G + FIM", "#0b6e4f"),
        ("ff3d-relleno", "3D relleno G + FIM", COL["con"])]
ax = fig.add_subplot(gs[1, 2]); w = 0.15
for j, n in enumerate((2, 3)):
    d0 = _prom("empotrado", n)
    for k, (c, lab, col) in enumerate(CASR):
        v = (_prom(c, n) / d0 - 1) * 100; xx = j + (k - 2) * w
        ax.bar(xx, v, w * 0.92, color=col, label=lab if j == 0 else None); ax.text(xx, v + 1, f"{v:+.0f}", ha="center", fontsize=7)
ax.axhline(0, color=COL["gris"], lw=0.7); ax.set_xticks([0, 1]); ax.set_xticklabels(["2 niveles", "3 niveles"])
ax.set_ylabel("Δ deriva del 1.er piso por ISE (%)"); ax.set_ylim(-5, 45); ax.legend(fontsize=6.8, loc="upper left"); ax.grid(axis="x", visible=False)
ax.set_title("(d) Influencia de la ISE en la deriva (7 registros reales)", fontsize=9.5, loc="left")
fig.suptitle("Respuesta con la cimentación afinada en FreeFEM 3D frente a Gazetas y al continuo 2D – dirección Y", fontsize=12, x=0.01, ha="left")
fig.savefig("fig_ff_respuesta.png", dpi=150, bbox_inches="tight"); fig.savefig("fig_ff_respuesta.pdf", bbox_inches="tight"); print("ok")
