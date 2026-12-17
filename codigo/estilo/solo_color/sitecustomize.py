"""Solo cambia los colores de las figuras al azul oscuro y rojo oscuro de la tesis (no toca fuentes, tamaños, líneas ni marcadores)."""
import os, colorsys
_d = os.path.dirname(os.path.abspath(__file__))
_div = os.path.normpath(os.path.join(_d, "../dividir/sitecustomize.py"))
if os.environ.get("FIG_DIVIDIR"):
    exec(compile(open(_div, encoding="utf-8").read(), _div, "exec"), {"__name__": "sc_dividir", "__file__": _div})
def _act():
    import matplotlib; matplotlib.use("Agg")
    from matplotlib import colors as mc
    from matplotlib.figure import Figure
    AZUL, ROJO = "#1F3A68", "#8B1A1A"
    def mapc(c):
        try: r, g, b, a = mc.to_rgba(c)
        except Exception: return c
        if a < 0.02: return c
        h, l, s = colorsys.rgb_to_hls(r, g, b)
        if s < 0.12 or max(r, g, b) - min(r, g, b) < 0.08: return c
        H = h * 360
        if 160 <= H <= 270: base = AZUL
        elif H <= 50 or H >= 300: base = ROJO
        else: return c
        R, G, B = mc.to_rgb(base)
        if l > 0.6:
            t = min(0.85, (l - 0.25) / 0.75)
            R, G, B = R + (1 - R) * t, G + (1 - G) * t, B + (1 - B) * t
        return (R, G, B, a)
    def recolor_artist(o):
        for g, p in (("get_color", "set_color"), ("get_markerfacecolor", "set_markerfacecolor"), ("get_markeredgecolor", "set_markeredgecolor")):
            if hasattr(o, g) and hasattr(o, p):
                try:
                    c = getattr(o, g)()
                    if isinstance(c, str) and c in ("none", "None", "auto"): continue
                    getattr(o, p)(mapc(c))
                except Exception: pass
        for g, p in (("get_facecolor", "set_facecolor"), ("get_edgecolor", "set_edgecolor")):
            if hasattr(o, g) and hasattr(o, p):
                try:
                    c = getattr(o, g)()
                    if hasattr(c, "ndim") and getattr(c, "ndim", 1) == 2:
                        if len(c): getattr(o, p)([mapc(tuple(x)) for x in c])
                    else: getattr(o, p)(mapc(c))
                except Exception: pass
    def recolor(fig):
        for ax in fig.get_axes():
            for ln in ax.get_lines(): recolor_artist(ln)
            for col in ax.collections:
                if getattr(col, "get_array", None) is not None and col.get_array() is not None: continue
                recolor_artist(col)
            for pt in ax.patches: recolor_artist(pt)
            for t in ax.texts:
                recolor_artist(t)
                bb = t.get_bbox_patch()
                if bb is not None: recolor_artist(bb)
            leg = ax.get_legend()
            if leg is not None:
                for h in getattr(leg, "legend_handles", []): recolor_artist(h)
        for leg in fig.legends:
            for h in getattr(leg, "legend_handles", []): recolor_artist(h)
    _orig = Figure.savefig
    def savefig(self, *a, **k):
        if not getattr(self, "_solo_color", False):
            recolor(self); self._solo_color = True
        return _orig(self, *a, **k)
    Figure.savefig = savefig
_act()
