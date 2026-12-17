"""Divide en paneles las figuras de varios paneles (observación 19: texto ilegible al tamaño impreso).

Se activa al poner esta carpeta en PYTHONPATH. Al guardar una figura PDF con varios paneles, además del archivo
completo guarda cada panel por separado (nombre_p1.pdf, nombre_p2.pdf, ...) con su barra de color, y la leyenda
general, si la hay, en nombre_leyenda.pdf. El estilo de la figura no se modifica: cada panel se recorta de la misma
figura, ocultando los demás, de modo que conserva su tamaño de letra original.
"""
import os


def _activar():
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.figure import Figure
    from matplotlib.transforms import Bbox

    _orig = Figure.savefig

    def _es_barra(ax):
        return ax.get_label() == "<colorbar>" or hasattr(ax, "_colorbar")

    def _barras_de(fig, ax):
        out = []
        for c in fig.get_axes():
            cb = getattr(c, "_colorbar", None)
            if cb is not None:
                m = getattr(cb, "mappable", None)
                if m is not None and getattr(m, "axes", None) is ax:
                    out.append(c)
        return out

    def _dividir(fig, fname, k):
        base, ext = os.path.splitext(str(fname))
        if ext.lower() != ".pdf":
            return
        principales = [a for a in fig.get_axes() if not _es_barra(a) and a.get_visible() and (a.has_data() or a.images or a.collections or a.patches or a.lines or a.texts)]
        # ejes gemelos (twinx/twiny) ocupan la misma posición: van en el mismo panel
        grupos = []
        for a in principales:
            pa = a.get_position().bounds
            for g in grupos:
                pb = g[0].get_position().bounds
                if all(abs(x - y) < 1e-3 for x, y in zip(pa, pb)):
                    g.append(a); break
            else:
                grupos.append([a])
        if len(grupos) < 2:
            return
        r = fig.canvas.get_renderer()
        vis = {a: a.get_visible() for a in fig.get_axes()}
        leyendas = list(fig.legends)
        sup = fig._suptitle
        sup_txt = sup.get_text() if sup is not None else None
        if sup is not None:
            sup.set_text("")
        try:
            for i, gr in enumerate(grupos, 1):
                ax = gr[0]
                grupo = list(gr) + [c for g in gr for c in _barras_de(fig, g)]
                for a in fig.get_axes():
                    a.set_visible(a in grupo)
                for lg in leyendas:
                    lg.set_visible(False)
                # etiquetas de ejes compartidos: se muestran en cada panel
                for g in gr:
                    if g is ax:
                        g.tick_params(labelleft=True, labelbottom=True)
                fig.canvas.draw()
                bb = Bbox.union([a.get_tightbbox(r) for a in grupo]).transformed(fig.dpi_scale_trans.inverted())
                _orig(fig, f"{base}_p{i}{ext}", bbox_inches=bb.padded(0.06), **{x: y for x, y in k.items() if x not in ("bbox_inches", "pad_inches")})
            if leyendas:
                for a in fig.get_axes():
                    a.set_visible(False)
                for lg in leyendas:
                    lg.set_visible(True)
                fig.canvas.draw()
                bb = Bbox.union([lg.get_window_extent(r) for lg in leyendas]).transformed(fig.dpi_scale_trans.inverted())
                _orig(fig, f"{base}_leyenda{ext}", bbox_inches=bb.padded(0.04), **{x: y for x, y in k.items() if x not in ("bbox_inches", "pad_inches")})
        finally:
            for a, v in vis.items():
                a.set_visible(v)
            for lg in leyendas:
                lg.set_visible(True)
            if sup is not None:
                sup.set_text(sup_txt)

    def savefig(self, fname, *a, **k):
        res = _orig(self, fname, *a, **k)
        nombres = os.environ.get("FIG_DIVIDIR", "")
        nombre = os.path.splitext(os.path.basename(str(fname)))[0]
        if nombres == "*" or nombre in nombres.split(","):
            try:
                _dividir(self, fname, k)
            except Exception as e:
                import sys
                print("aviso: no se pudo dividir", nombre, e, file=sys.stderr)
        return res

    Figure.savefig = savefig
    import matplotlib.pyplot as plt
    plt.savefig = lambda *a, **k: plt.gcf().savefig(*a, **k)


try:
    import importlib.util
    if importlib.util.find_spec("matplotlib") is not None and os.environ.get("FIG_DIVIDIR"):
        _activar()
except Exception as e:
    import sys
    print("aviso: división de figuras no activada:", e, file=sys.stderr)
