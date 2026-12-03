import sys, ezdxf, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ezdxf import recover
from ezdxf.addons.drawing import RenderContext, Frontend
from ezdxf.addons.drawing.matplotlib import MatplotlibBackend
fn, out = sys.argv[1], sys.argv[2]
doc, aud = recover.readfile(fn)
fig = plt.figure(figsize=(30, 20)); ax = fig.add_axes([0, 0, 1, 1])
ctx = RenderContext(doc); Frontend(ctx, MatplotlibBackend(ax)).draw_layout(doc.modelspace(), finalize=True)
fig.savefig(out, dpi=80); print(ax.get_xlim(), ax.get_ylim())
