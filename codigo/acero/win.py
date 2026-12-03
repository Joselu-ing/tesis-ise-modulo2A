import sys, ezdxf, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ezdxf import recover, bbox
from ezdxf.addons.drawing import RenderContext, Frontend
from ezdxf.addons.drawing.matplotlib import MatplotlibBackend
fn, out, x0, x1, y0, y1 = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:7])
doc, aud = recover.readfile(fn); msp = doc.modelspace()
sel = []
for e in msp:
    try:
        b = bbox.extents([e], fast=True)
        if b.has_data and b.extmin.x >= x0 and b.extmax.x <= x1 and b.extmin.y >= y0 and b.extmax.y <= y1: sel.append(e)
    except Exception: pass
print(len(sel))
fig = plt.figure(figsize=(20, 20 * (y1 - y0) / (x1 - x0))); ax = fig.add_axes([0, 0, 1, 1])
ctx = RenderContext(doc); be = MatplotlibBackend(ax)
Frontend(ctx, be).draw_entities(sel); be.finalize()
ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_facecolor("white"); fig.patch.set_facecolor("white")
fig.savefig(out, dpi=100)
from collections import Counter; print(Counter(e.dxftype() for e in sel))
