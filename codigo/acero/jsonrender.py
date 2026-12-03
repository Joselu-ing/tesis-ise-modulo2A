"""Lee el JSON de libredwg (dwgread -O JSON) y dibuja las entidades simples de modelspace en una ventana."""
import json, sys, math, re
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle
def cargar(fn):
    d = json.loads(open(fn, "rb").read().decode("latin-1"), strict=False)
    return d["OBJECTS"]
def limpiar(t):
    t = re.sub(r"\\[A-Za-z][^;\\{}]*;", "", t); t = t.replace("{", "").replace("}", "").replace("\\L", "").replace("\\P", " ")
    return t.replace("%%C", "Ø").replace("%%c", "Ø")
def dibujar(objs, x0, x1, y0, y1, out, size=20, txt=True):
    fig = plt.figure(figsize=(size, size * (y1 - y0) / (x1 - x0))); ax = fig.add_axes([0, 0, 1, 1])
    ins = lambda p: x0 <= p[0] <= x1 and y0 <= p[1] <= y1
    for o in objs:
        e = o.get("entity")
        try:
            if e == "LINE":
                a, b = o["start"], o["end"]
                if ins(a) and ins(b): ax.plot([a[0], b[0]], [a[1], b[1]], "k-", lw=0.4)
            elif e == "LWPOLYLINE":
                pts = o["points"]
                if all(ins(p) for p in pts):
                    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
                    if o.get("flag", 0) & 512 or o.get("flag", 0) & 1: xs.append(xs[0]); ys.append(ys[0])
                    ax.plot(xs, ys, "b-", lw=0.6)
            elif e == "CIRCLE":
                c = o["center"]
                if ins(c): ax.add_patch(Circle(c[:2], o["radius"], fill=False, ec="r", lw=0.6))
            elif e == "ARC":
                c = o["center"]
                if ins(c): ax.add_patch(Arc(c[:2], 2 * o["radius"], 2 * o["radius"], theta1=math.degrees(o["start_angle"]), theta2=math.degrees(o["end_angle"]), ec="g", lw=0.5))
            elif e in ("TEXT", "MTEXT") and txt:
                p = o["ins_pt"]
                if ins(p): ax.text(p[0], p[1], limpiar(o.get("text_value", o.get("text", ""))), fontsize=6, color="m")
        except Exception: pass
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect("equal")
    fig.savefig(out, dpi=100); plt.close(fig)
if __name__ == "__main__":
    objs = cargar(sys.argv[1]); dibujar(objs, *map(float, sys.argv[3:7]), sys.argv[2])
