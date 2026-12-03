import ezdxf, json, sys
from ezdxf import recover
from collections import Counter, defaultdict
doc, aud = recover.readfile("ESTRUCTURAS-02-02.dxf"); msp = doc.modelspace()
W = (583871.5, 583878.5, 8546414.6, 8546418.8)
ents = []
for e in msp:
    t = e.dxftype()
    try:
        if t == "CIRCLE":
            c = e.dxf.center
            if W[0] <= c.x <= W[1] and W[2] <= c.y <= W[3]: ents.append(dict(t=t, layer=e.dxf.layer, c=[c.x, c.y], r=e.dxf.radius, color=e.dxf.color))
        elif t == "LINE":
            a, b = e.dxf.start, e.dxf.end
            if all(W[0] <= p.x <= W[1] and W[2] <= p.y <= W[3] for p in (a, b)): ents.append(dict(t=t, layer=e.dxf.layer, a=[a.x, a.y], b=[b.x, b.y], color=e.dxf.color))
        elif t == "LWPOLYLINE":
            pts = [list(p[:2]) for p in e.get_points()]
            if all(W[0] <= p[0] <= W[1] and W[2] <= p[1] <= W[3] for p in pts): ents.append(dict(t=t, layer=e.dxf.layer, pts=pts, closed=e.closed, color=e.dxf.color))
        elif t == "HATCH":
            for path in e.paths:
                if hasattr(path, "vertices"):
                    pts = [list(v[:2]) for v in path.vertices]
                    if pts and all(W[0] <= p[0] <= W[1] and W[2] <= p[1] <= W[3] for p in pts): ents.append(dict(t="HATCHPOLY", layer=e.dxf.layer, pts=pts, color=e.dxf.color))
                else:
                    for ed in path.edges:
                        if ed.EDGE_TYPE == "ArcEdge" or type(ed).__name__ == "ArcEdge":
                            c = ed.center
                            if W[0] <= c[0] <= W[1] and W[2] <= c[1] <= W[3]: ents.append(dict(t="HATCHARC", layer=e.dxf.layer, c=[c[0], c[1]], r=ed.radius))
                        elif type(ed).__name__ == "LineEdge":
                            pass
        elif t in ("TEXT", "MTEXT"):
            p = e.dxf.insert
            if W[0] <= p.x <= W[1] and W[2] <= p.y <= W[3]: ents.append(dict(t="TEXT", layer=e.dxf.layer, p=[p.x, p.y], s=e.plain_text() if t == "MTEXT" else e.dxf.text))
    except Exception as ex: pass
json.dump(ents, open("../acero/col_ents.json", "w"))
print(Counter((e["t"], e["layer"]) for e in ents))
rs = Counter(round(e["r"], 4) for e in ents if e["t"] in ("CIRCLE", "HATCHARC")); print(rs)
