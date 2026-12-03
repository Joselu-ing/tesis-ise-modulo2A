"""Elevaciones de vigas del Módulo 2A tomadas de la lámina E-02-03 del expediente (redibujado a partir de los planos del expediente técnico de liquidación)."""
import sys, pickle, math, re
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Arc
sys.path.insert(0, "../acero"); import jsonrender as J
objs = pickle.load(open("../acero/e03.pkl", "rb"))
VENT = [("V-100 y V-200 (30×50), eje 1 — vigas longitudinales", (583903.6, 583919.6, 8546419.85, 8546422.0)),
        ("V-103 y V-203 (30×60), ejes B, D y E — vigas transversales", (583936.8, 583950.5, 8546420.15, 8546422.2)),
        ("V-102 y V-202 (30×60), ejes A y F", (583936.8, 583950.5, 8546417.85, 8546419.9)),
        ("V-104 y V-204 (30×60), eje C", (583936.8, 583950.5, 8546415.55, 8546417.6))]
fig, axs = plt.subplots(len(VENT), 1, figsize=(16 / 2.54, 4.6 * len(VENT) / 2.54), layout="none")
for ax, (tit, (x0, x1, y0, y1)) in zip(axs, VENT):
    ins = lambda p: x0 <= p[0] <= x1 and y0 <= p[1] <= y1
    for o in objs:
        e = o.get("entity")
        try:
            if e == "LINE" and ins(o["start"]) and ins(o["end"]):
                a, b = o["start"], o["end"]; ax.plot([a[0], b[0]], [a[1], b[1]], color="k", lw=0.35)
            elif e == "LWPOLYLINE" and all(ins(p) for p in o["points"]):
                P = o["points"]; ax.plot([p[0] for p in P], [p[1] for p in P], color="k", lw=0.5)
            elif e == "CIRCLE" and ins(o["center"]): ax.add_patch(Circle(o["center"][:2], o["radius"], fill=False, ec="#B2182B", lw=0.6))
            elif e in ("TEXT", "MTEXT") and ins(o["ins_pt"]):
                t = J.limpiar(str(o.get("text_value", o.get("text", "")))).replace("''", '"')
                hh = o.get("height") or o.get("text_height") or 0.05
                fs = max(2.5, min(6.0, 0.8 * hh * (16 / 2.54 * 72) / (x1 - x0)))
                if t.strip() and not t.startswith("V-"): ax.text(o["ins_pt"][0], o["ins_pt"][1], t, fontsize=fs, color="#08306B", va="bottom")
        except Exception: pass
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(tit, loc="left", fontsize=7.5, fontweight="bold")
fig.subplots_adjust(left=0.01, right=0.99, top=0.97, bottom=0.01, hspace=0.25)
fig.savefig("armado_vigas_elevaciones.pdf"); fig.savefig("armado_vigas_elevaciones.png", dpi=350)
