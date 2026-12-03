"""Estilo común de las figuras de la tesis (observación 19 del revisor).

Se carga automáticamente cuando esta carpeta está en PYTHONPATH:

    PYTHONPATH=codigo/estilo python codigo/ise/fig_sens_refuerzo.py

Al guardar cada figura:
- lleva la figura al ancho con que entra en la tesis (FIG_ANCHO_CM, por defecto 15 cm = ancho de texto),
  de modo que el tamaño de letra del archivo es el tamaño impreso;
- usa la tipografía del documento (Latin Modern Roman) con un mínimo de 7.5 pt;
- cambia los colores por negro, grises, azul oscuro y rojo oscuro, y distingue las series por tipo de
  línea y marcador;
- usa mapas de color de grises o azul oscuro–blanco–rojo oscuro.
"""
import os

AZUL, ROJO, NEGRO, GRIS, GRIS_CLARO = "#1F3A68", "#8B1A1A", "#000000", "#6E6E6E", "#A8A8A8"
PALETA = [AZUL, ROJO, NEGRO, GRIS, GRIS_CLARO]
LINEAS = ["-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1))]
MARCAS = ["o", "s", "^", "D", "v", "x", "P", "*"]
T_MIN, T_MAX = 8.0, 10.0
CM = 1 / 2.54


def _activar():
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import rcParams, colors as mcolors
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.colors import LinearSegmentedColormap
    import numpy as np

    from matplotlib import font_manager
    import glob as _glob
    for _f in _glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fuentes", "*.ttf")):
        font_manager.fontManager.addfont(_f)
    _fam = font_manager.FontProperties(fname=_glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fuentes", "*Regular.ttf"))[0]).get_name()
    import matplotlib._mathtext as _mt
    _mt.SHRINK_FACTOR = 0.9   # subíndices y superíndices de al menos 7 pt impresos
    rcParams.update({
        "font.family": "serif", "font.serif": [_fam, "DejaVu Serif"],
        "mathtext.fontset": "cm", "font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "axes.prop_cycle": matplotlib.cycler(color=PALETA[:4], linestyle=LINEAS[:4]),
        "image.cmap": "Greys", "axes.unicode_minus": False,
    })
    SEQ = LinearSegmentedColormap.from_list("tesis_seq", ["#FFFFFF", "#9BB0CF", AZUL, "#0B1A33"])
    DIV = LinearSegmentedColormap.from_list("tesis_div", [AZUL, "#FFFFFF", ROJO])

    def _neutro(c):
        """True si el color ya es negro, gris, blanco o casi transparente."""
        try:
            r, g, b, a = mcolors.to_rgba(c)
        except Exception:
            return True
        return a < 0.05 or (max(r, g, b) - min(r, g, b) < 0.08)

    def _a_paleta(c, tabla):
        """Asigna al color c un color de la paleta, siempre el mismo dentro de la figura."""
        if c is None or (isinstance(c, str) and c == "none") or _neutro(c):
            return c, None
        k = mcolors.to_hex(c)
        if k.upper() in [x.upper() for x in PALETA]:
            return c, [x.upper() for x in PALETA].index(k.upper())
        if k not in tabla:
            tabla[k] = len(tabla)
        i = tabla[k]
        return PALETA[i % len(PALETA)], i

    def _cmap(m):
        n = getattr(m, "name", "")
        if n.startswith("tesis_") or n in ("Greys", "gray", "binary", "Greys_r", "gray_r"):
            return m
        div = any(s in n for s in ("RdBu", "coolwarm", "bwr", "seismic", "RdYlBu", "PuOr", "Spectral"))
        return DIV if div else SEQ

    def _restyle(fig):
        tabla = {}
        for ax in fig.get_axes():
            leg = ax.get_legend()
            for ln in ax.get_lines():
                col, i = _a_paleta(ln.get_color(), tabla)
                if i is None:
                    continue
                ln.set_color(col)
                if ln.get_linestyle() not in ("None", "", " ", "none"):
                    ln.set_linestyle(LINEAS[i % len(LINEAS)])
                    n = len(ln.get_xdata()) if hasattr(ln.get_xdata(), "__len__") else 1
                    if ln.get_marker() in ("None", None, "", " ") and n > 8:
                        ln.set_marker(MARCAS[i % len(MARCAS)])
                        ln.set_markevery(max(1, n // 6))
                        ln.set_markersize(3.5)
                        ln.set_markerfacecolor("white")
                else:
                    ln.set_marker(ln.get_marker() if ln.get_marker() not in ("None", None) else MARCAS[i % len(MARCAS)])
                mfc = ln.get_markerfacecolor()
                if not (isinstance(mfc, str) and mfc in ("white", "none")):
                    c2, _ = _a_paleta(mfc, tabla)
                    ln.set_markerfacecolor(c2)
                c3, _ = _a_paleta(ln.get_markeredgecolor(), tabla)
                ln.set_markeredgecolor(c3)
            for col in ax.collections:
                if getattr(col, "get_array", None) is not None and col.get_array() is not None and col.get_cmap() is not None:
                    col.set_cmap(_cmap(col.get_cmap()))
                    continue
                try:
                    fc = col.get_facecolor()
                    if len(fc):
                        col.set_facecolor([_mix(_a_paleta(tuple(c), tabla)[0], c) for c in fc])
                    ec = col.get_edgecolor()
                    if len(ec):
                        col.set_edgecolor([_mix(_a_paleta(tuple(c), tabla)[0], c) for c in ec])
                except Exception:
                    pass
            for p in ax.patches:
                for get, put in ((p.get_facecolor, p.set_facecolor), (p.get_edgecolor, p.set_edgecolor)):
                    c = get()
                    put(_mix(_a_paleta(c, tabla)[0], c))
            for im in ax.images:
                im.set_cmap(_cmap(im.get_cmap()))
            for t in ax.texts:
                c, _ = _a_paleta(t.get_color(), tabla)
                t.set_color(c)
                bb = t.get_bbox_patch()
                if bb is not None:
                    bb.set_facecolor(_mix(_a_paleta(bb.get_facecolor(), tabla)[0], bb.get_facecolor()))
                    bb.set_edgecolor(_mix(_a_paleta(bb.get_edgecolor(), tabla)[0], bb.get_edgecolor()))
            if leg is not None:
                _rehacer_leyenda(ax, leg)
        for leg in fig.legends:
            for h in leg.legend_handles:
                _copiar_estilo(h, tabla)

    def _mix(nuevo, viejo):
        """Conserva la transparencia del color original."""
        try:
            a = mcolors.to_rgba(viejo)[3]
            r, g, b, _ = mcolors.to_rgba(nuevo)
            return (r, g, b, a)
        except Exception:
            return nuevo

    def _copiar_estilo(h, tabla):
        if isinstance(h, Line2D):
            col, i = _a_paleta(h.get_color(), tabla)
            if i is not None:
                h.set_color(col)
                if h.get_linestyle() not in ("None", "", " ", "none"):
                    h.set_linestyle(LINEAS[i % len(LINEAS)])
            mfc = h.get_markerfacecolor()
            if not (isinstance(mfc, str) and mfc in ("white", "none")):
                h.set_markerfacecolor(_a_paleta(mfc, tabla)[0])
            h.set_markeredgecolor(_a_paleta(h.get_markeredgecolor(), tabla)[0])
        elif hasattr(h, "get_facecolor"):
            for get, put in (("get_facecolor", "set_facecolor"), ("get_edgecolor", "set_edgecolor")):
                try:
                    c = getattr(h, get)()
                    if hasattr(c, "ndim") and getattr(c, "ndim", 1) == 2:
                        getattr(h, put)([_mix(_a_paleta(tuple(x), tabla)[0], x) for x in c])
                    else:
                        getattr(h, put)(_mix(_a_paleta(c, tabla)[0], c))
                except Exception:
                    pass

    def _rehacer_leyenda(ax, leg):
        import matplotlib.legend as mleg
        handles, labels = ax.get_legend_handles_labels()
        if not handles:
            return
        props = dict(loc=leg._loc, ncol=leg._ncols, frameon=leg.get_frame_on(), title=leg.get_title().get_text() or None)
        try:
            anc = leg.get_bbox_to_anchor()
            if leg._bbox_to_anchor is not None:
                props["bbox_to_anchor"] = anc.transformed(ax.transAxes.inverted()).bounds
        except Exception:
            pass
        leg.remove()
        ax.legend(handles, labels, **{k: v for k, v in props.items() if v is not None})

    def _letras(fig):
        for t in fig.findobj(matplotlib.text.Text):
            if not t.get_text().strip():
                continue
            s = t.get_fontsize()
            t.set_fontsize(min(max(s, T_MIN), T_MAX))
            t.set_fontfamily([_fam, "DejaVu Serif"])

    def _ajustar_titulos(fig):
        """Parte en dos líneas los títulos de panel más anchos que su panel."""
        try:
            r = fig.canvas.get_renderer()
        except Exception:
            return
        cambio = False
        for ax in fig.get_axes():
            for t in (ax.title, ax._left_title, ax._right_title, ax.xaxis.label):
                txt = t.get_text()
                if not txt or "\n" in txt:
                    continue
                if "$" in txt and txt.count("$") % 2 == 0:
                    trozos = txt.split("$"); txt_ok = all(" " not in trozos[i] for i in range(1, len(trozos), 2))
                else:
                    txt_ok = True
                if t.get_window_extent(r).width > ax.get_window_extent(r).width * 1.02 and " " in txt:
                    pal = txt.split(" "); mejor = None
                    for i in range(1, len(pal)):
                        if " ".join(pal[:i]).count("$") % 2:
                            continue
                        a, b = " ".join(pal[:i]), " ".join(pal[i:])
                        m = max(len(a), len(b))
                        if mejor is None or m < mejor[0]:
                            mejor = (m, a + "\n" + b)
                    if mejor:
                        t.set_text(mejor[1]); cambio = True
        if cambio and not fig.legends and not fig.get_constrained_layout():
            try:
                fig.tight_layout(pad=0.4)
            except Exception:
                pass

    def _titulo_corto(txt):
        """Deja la letra del panel y la primera frase; la descripción completa va en la nota de la figura."""
        import re
        m = re.match(r"^(\([a-z]\)\s*)(.*)$", txt.replace("\n", " "), re.S)
        if not m or len(txt) <= 34:
            return txt
        cuerpo = m.group(2)
        cortes = [i for i in (cuerpo.find(":"), cuerpo.find(","), cuerpo.find(" ("), cuerpo.find(" – "), cuerpo.find(" - "),
                              cuerpo.find(": "), cuerpo.find(" — ")) if i > 4]
        if cortes:
            cuerpo = cuerpo[:min(cortes)]
        return m.group(1) + cuerpo.strip()

    def _compactar(fig):
        """Para figuras pensadas a otro tamaño: títulos cortos y una sola leyenda común bajo los paneles."""
        hs, ls = [], []
        for ax in fig.get_axes():
            ax.set_title(_titulo_corto(ax.get_title()), loc="left") if ax.get_title() else None
            if ax.get_title(loc="left"):
                ax.set_title(_titulo_corto(ax.get_title(loc="left")), loc="left")
            leg = ax.get_legend()
            if leg is not None:
                for h, t in zip(leg.legend_handles, [t.get_text() for t in leg.get_texts()]):
                    if t and t not in ls:
                        hs.append(h); ls.append(t)
                leg.remove()
        if hs and not fig.legends:
            fig.legend(hs, ls, loc="outside lower center", ncol=min(3, len(ls)), frameon=False)

    _orig = Figure.savefig

    def savefig(self, fname, *a, **k):
        if getattr(self, "_estilo_tesis", False) or os.environ.get("FIG_SIN_ESTILO"):
            return _orig(self, fname, *a, **k)
        nombre = os.path.splitext(os.path.basename(str(fname)))[0]
        ancho = float(os.environ.get("FIG_ANCHO_CM_" + nombre, os.environ.get("FIG_ANCHO_CM", "15"))) * CM
        w, h = self.get_size_inches()
        fac = ancho / w
        alto = h * fac
        # altura mínima según el número de filas de paneles (sin contar barras de color)
        filas = set()
        for ax in self.get_axes():
            if ax.get_label() == "<colorbar>" or not ax.get_visible() or not ax.axison:
                continue
            ss = ax.get_subplotspec()
            if ss is not None:
                filas.update(range(ss.rowspan.start, ss.rowspan.stop))
        nf = max(1, len(filas))
        alto_min = (nf * 4.8 + 1.0 + (0.8 if self.legends else 0)) * CM
        alto = min(max(alto, alto_min, float(os.environ.get("FIG_ALTO_MIN_CM", "5")) * CM), 22 * CM)
        if os.environ.get("FIG_ALTO_CM_" + nombre):
            alto = float(os.environ["FIG_ALTO_CM_" + nombre]) * CM
        self.set_size_inches(ancho, alto)
        if fac < 0.75:
            import sys
            print(f"aviso estilo: {nombre} reducida a {fac:.2f} de su ancho; revisar la composición", file=sys.stderr)
            _compactar(self)
        if self._suptitle is not None and not os.environ.get("FIG_CON_TITULO"):
            self._suptitle.set_text("")   # el título va en el caption de LaTeX (APA)
        for ln in self.findobj(Line2D):
            ln.set_linewidth(min(max(ln.get_linewidth() * min(1, fac * 1.6), 0.6), 1.6))
            ln.set_markersize(min(max(ln.get_markersize() * min(1, fac * 1.6), 2.5), 5))
        _restyle(self)
        _letras(self)
        rcParams["pdf.fonttype"] = 42
        rcParams["mathtext.fontset"] = "cm"
        rcParams["font.family"] = "serif"; rcParams["font.serif"] = [_fam, "DejaVu Serif"]
        try:
            if self.legends:
                self.set_layout_engine("constrained")
            elif not self.get_constrained_layout():
                self.tight_layout(pad=0.4)
        except Exception:
            pass
        _ajustar_titulos(self)
        k.setdefault("dpi", 300)
        k.pop("bbox_inches", None)
        self._estilo_tesis = True
        try:
            return _orig(self, fname, *a, bbox_inches="tight", pad_inches=0.02, **k)
        finally:
            self._estilo_tesis = False

    Figure.savefig = savefig
    import matplotlib.pyplot as plt
    plt.savefig = lambda *a, **k: plt.gcf().savefig(*a, **k)


if not os.environ.get("FIG_SIN_ESTILO"):
    try:
        import importlib.util
        if importlib.util.find_spec("matplotlib") is not None:
            _activar()
    except Exception as e:  # el estilo nunca debe impedir correr un script
        import sys
        print("aviso: estilo de figuras no aplicado:", e, file=sys.stderr)
