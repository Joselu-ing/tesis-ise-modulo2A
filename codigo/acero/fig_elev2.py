"""Elevaciones de vigas (lámina E-02-03-R) en paneles legibles: cada viga en dos tramos a mayor escala."""
import sys, pickle
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
sys.path.insert(0, "../acero"); import jsonrender as J
objs = pickle.load(open("e03.pkl", "rb"))
VENT = [("V-100 y V-200 (30×50), eje 1 — vigas longitudinales", (583903.6, 583919.6, 8546419.85, 8546422.0)),
        ("V-103 y V-203 (30×60), ejes B, D y E — vigas transversales", (583936.8, 583950.5, 8546420.15, 8546422.2)),
        ("V-102 y V-202 (30×60), ejes A y F", (583936.8, 583950.5, 8546417.85, 8546419.9)),
        ("V-104 y V-204 (30×60), eje C", (583936.8, 583950.5, 8546415.55, 8546417.6))]
W = 16.0 / 2.54
def dibujar(ax, win, fsmin):
    x0, x1, y0, y1 = win
    ins = lambda p: x0 - 0.3 <= p[0] <= x1 + 0.3 and y0 <= p[1] <= y1
    ppm = W * 72 / (x1 - x0)
    for o in objs:
        e = o.get("entity")
        try:
            if e == "LINE" and ins(o["start"]) and ins(o["end"]):
                a, b = o["start"], o["end"]; ax.plot([a[0], b[0]], [a[1], b[1]], color="k", lw=0.5)
            elif e == "LWPOLYLINE" and all(ins(p) for p in o["points"]):
                P = o["points"]; ax.plot([p[0] for p in P], [p[1] for p in P], color="k", lw=0.8)
            elif e == "CIRCLE" and ins(o["center"]):
                ax.add_patch(Circle(o["center"][:2], o["radius"], fill=False, ec="#B2182B", lw=0.9))
            elif e in ("TEXT", "MTEXT") and ins(o["ins_pt"]):
                t = J.limpiar(str(o.get("text_value", o.get("text", "")))).replace("''", '"')
                hh = o.get("height") or o.get("text_height") or 0.05
                fs = max(fsmin, min(8.0, 0.8 * hh * ppm))
                if t.strip() and not t.startswith("V-"):
                    ax.text(o["ins_pt"][0], o["ins_pt"][1], t, fontsize=fs, color="#08306B", va="bottom", clip_on=True)
        except Exception: pass
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect("equal"); ax.axis("off")
for k, (tit, (x0, x1, y0, y1)) in enumerate(VENT, 1):
    xm = 0.5 * (x0 + x1); ov = 0.25
    tramos = [(x0, xm + ov), (xm - ov, x1)]
    L = tramos[0][1] - tramos[0][0]; h = (y1 + 0.18 - y0) / L * W
    fig, axs = plt.subplots(2, 1, figsize=(W, 2 * h + 0.42), layout="none")
    for i, (ax, (a, b)) in enumerate(zip(axs, tramos)):
        dibujar(ax, (a, b, y0, y1 + 0.18), 4.6)
        ax.text(0.0, 1.0, ["Tramo izquierdo", "Tramo derecho (continuación)"][i], transform=ax.transAxes,
                fontsize=7, color="0.35", va="bottom", ha="left", style="italic")
    fig.suptitle(tit, x=0.01, ha="left", fontsize=9, fontweight="bold", y=0.995)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.94, bottom=0.0, hspace=0.06)
    fig.savefig(f"armado_vigas_elev_v{k}.pdf"); fig.savefig(f"armado_vigas_elev_v{k}.png", dpi=200)
    plt.close(fig)
