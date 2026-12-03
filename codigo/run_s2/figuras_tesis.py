# =====================================================================================
#  FIGURAS DE CALIDAD CIENTÍFICA — Módulo 2A EPIC-UNSCH (2 niveles vs 3 niveles)
#  Sistema de visualización uniforme para tesis y artículo (Matplotlib + Seaborn)
# -------------------------------------------------------------------------------------
#  PRINCIPIOS
#   · Los resultados se grafican TAL CUAL salen del análisis (OpenSees / Excel exportado):
#     sin suavizado, sin interpolación, sin valores añadidos. Entre pisos se unen los
#     puntos con segmentos rectos (o escalones, opcional) solo como guía visual.
#   · La geometría se dibuja a escala real (relación de aspecto verdadera X:Y:Z).
#   · Las formas modales se dibujan con un factor de amplificación VISUAL que se indica
#     en la propia figura (no altera los periodos ni las formas, solo su tamaño en pantalla).
#   · Una línea normativa solo se dibuja si su valor está en la hoja «Parametros».
#   · Los archivos de entrada nunca se sobrescriben: todo se guarda en una carpeta nueva.
#
#  USO
#     import figuras_tesis as ft
#     R = ft.leer_excel("Modulo2A_OpenSees_E030_completo.xlsx")   # o ft.desde_modelos(A, B, p)
#     ft.generar_todas(R, carpeta="figuras_tesis")
# =====================================================================================
import os, math, re, warnings, logging
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MaxNLocator
from matplotlib.lines import Line2D

g = 9.80665           # m/s²  (1 tf = 9.80665 kN)

# =====================================================================================
# 1. CONFIGURACIÓN GRÁFICA GLOBAL
# =====================================================================================
CM = 1 / 2.54                                   # cm → pulgadas
ANCHO = {"completo": 16.0 * CM,                 # ancho útil de una página A4 con márgenes de 2.5 cm
         "medio": 7.8 * CM,                     # media columna
         "columna_articulo": 8.5 * CM}          # una columna de revista (Elsevier/Springer)
DPI = 600
FORMATOS = ("png", "pdf", "svg")

# Paleta Okabe-Ito (apta para daltonismo; verificada: separación CVD ΔE ≥ 11).
PALETA = {"azul": "#0072B2", "bermellon": "#D55E00", "verde": "#009E73", "naranja": "#E69F00",
          "celeste": "#56B4E9", "purpura": "#CC79A7", "amarillo": "#F0E442", "negro": "#000000",
          "gris": "#7F7F7F", "gris_claro": "#BFBFBF", "gris_muy_claro": "#E6E6E6"}

# Identidad de cada modelo: color + marcador + tipo de línea (nunca solo el color).
ESTILO_MODELO = {
    "2N": dict(color=PALETA["azul"], marker="o", ls="-", mfc=PALETA["azul"], label="2 niveles (actual)"),
    "3N": dict(color=PALETA["bermellon"], marker="s", ls="--", mfc="white", label="3 niveles (+1 nivel)"),
}
ESTILO_NORMA = dict(color=PALETA["negro"], ls=(0, (6, 3)), lw=1.0)   # = LW["referencia"]   # líneas normativas: negro discontinuo
# Elementos del modelo 3D (misma lógica de colores que el modelo de referencia del usuario)
COLOR_COLUMNA, COLOR_VIGA, COLOR_APOYO = PALETA["azul"], "#4D4D4D", PALETA["purpura"]

UNIDADES = {"sistema": "SI"}
FS_MIN = 7.0                     # pt — tamaño mínimo de cualquier texto en la figura impresa
LW = dict(datos=1.4, referencia=1.0, geometria=0.7, deformada=0.9, contorno=0.6)   # grosores uniformes (pt)     # "SI" → kN, kN/m · "tecnico" → tf, tf/m (unidades del modelo)


def estilo_tesis(tam=9):
    """Aplica la plantilla gráfica a TODAS las figuras de la sesión (Matplotlib y Seaborn)."""
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    fuentes = ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"]
    disponibles = {f.name for f in mpl.font_manager.fontManager.ttflist}
    sans = next((f for f in fuentes if f in disponibles), "DejaVu Sans")
    mpl.rcParams.update({
        # tipografía
        "font.family": "sans-serif", "font.sans-serif": [sans] + fuentes, "font.size": tam,
        "axes.titlesize": tam + 1, "axes.titleweight": "bold", "axes.labelsize": tam,
        "xtick.labelsize": tam - 1, "ytick.labelsize": tam - 1, "legend.fontsize": tam - 1,
        "figure.titlesize": tam + 2, "figure.titleweight": "bold",
        "mathtext.fontset": "custom", "mathtext.rm": sans, "mathtext.it": f"{sans}:italic",
        "mathtext.bf": f"{sans}:bold", "mathtext.default": "it",
        # fondo y márgenes
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "figure.dpi": 110, "savefig.dpi": DPI,
        "figure.constrained_layout.use": True,
        # ejes
        "axes.linewidth": 0.8, "axes.edgecolor": "black", "axes.labelcolor": "black",
        "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
        "axes.titlepad": 6, "axes.labelpad": 3, "axes.prop_cycle": mpl.cycler(color=[
            PALETA[k] for k in ("azul", "bermellon", "verde", "naranja", "celeste", "purpura")]),
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.width": 0.8,
        "ytick.major.width": 0.8, "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "xtick.major.size": 3.5, "ytick.major.size": 3.5, "xtick.minor.size": 2, "ytick.minor.size": 2,
        # cuadrícula discreta
        "axes.grid": True, "axes.grid.which": "major", "grid.color": "#E3E3E3", "grid.linewidth": 0.45,
        "grid.linestyle": "-",
        # líneas y marcadores
        "lines.linewidth": 1.4, "lines.markersize": 5, "lines.markeredgewidth": 0.9,
        # leyendas sin recuadro
        "legend.frameon": False, "legend.handlelength": 2.4, "legend.borderaxespad": 0.3,
        "legend.columnspacing": 1.2,
        # exportación vectorial con texto editable
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })
    return sans


def _fs(reduccion):
    """Tamaño de anotación = base − reducción, nunca por debajo de 7 pt (legible impreso)."""
    return max(FS_MIN, mpl.rcParams["font.size"] - reduccion)


def _rejilla_menor(ax, x=True, y=True):
    """Marcas menores en el eje (sin líneas de cuadrícula menores) + cuadrícula principal discreta."""
    if x: ax.xaxis.set_minor_locator(AutoMinorLocator())
    if y: ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.grid(which="minor", visible=False)
    ax.grid(which="major", color="#E3E3E3", lw=0.45)


def etiqueta_panel(ax, letra, titulo=None, x=-0.02, y=1.02):
    """Rótulo «(a) título» alineado a la izquierda sobre el panel."""
    txt = f"({letra})" + (f"  {titulo}" if titulo else "")
    ax.set_title(txt, loc="left", fontweight="bold", pad=6)


def _techo(v, paso=None):
    """Límite superior 'redondo' del eje que contiene a v (sin recortar datos)."""
    if v <= 0: return 1.0
    e = 10 ** math.floor(math.log10(v)); paso = paso or e / 2
    return math.ceil(v * 1.0000001 / paso) * paso + (paso if v / (math.ceil(v / paso) * paso) > 0.93 else 0)


# ---- unidades -----------------------------------------------------------------------
def fuerza(v):
    return np.asarray(v, float) * (g if UNIDADES["sistema"] == "SI" else 1.0)

def u_fuerza(): return "kN" if UNIDADES["sistema"] == "SI" else "tf"
def u_rigidez(): return "kN/m" if UNIDADES["sistema"] == "SI" else "tf/m"


# =====================================================================================
# 2. EXPORTACIÓN
# =====================================================================================
class Exportador:
    """Guarda cada figura en PNG (600 DPI), PDF (vectorial) y SVG con numeración ordenada."""

    def __init__(self, carpeta="figuras_tesis", prefijo="Fig", protegidos=()):
        self.carpeta = carpeta; self.prefijo = prefijo; self.n = 0; self.registro = []
        self.protegidos = {os.path.abspath(p) for p in protegidos}
        os.makedirs(carpeta, exist_ok=True)

    def guardar(self, fig, nombre, descripcion=""):
        self.n += 1
        base = f"{self.prefijo}_{self.n:02d}_{_slug(nombre)}"
        rutas = []
        for ext in FORMATOS:
            ruta = os.path.join(self.carpeta, f"{base}.{ext}")
            if os.path.abspath(ruta) in self.protegidos:
                raise RuntimeError(f"Se evitó sobrescribir un archivo original: {ruta}")
            fig.savefig(ruta, dpi=DPI if ext == "png" else None, format=ext)
            rutas.append(ruta)
        self.registro.append(dict(numero=self.n, archivo=base, descripcion=descripcion))
        return rutas

    def indice(self):
        df = pd.DataFrame(self.registro)
        df.to_csv(os.path.join(self.carpeta, "indice_figuras.csv"), index=False, encoding="utf-8-sig")
        return df


def _slug(s):
    s = s.lower()
    for a, b in zip("áéíóúñ", "aeioun"): s = s.replace(a, b)
    return re.sub(r"[^a-z0-9]+", "_", s).strip("_")


# =====================================================================================
# 3. DATOS: desde los modelos OpenSees en memoria o desde el Excel de resultados
# =====================================================================================
#  Estructura común R = {"param": {...}, "MAC": DataFrame|None,
#                        "modelos": {"2N": {...}, "3N": {...}}, "faltantes": [...]}
CLAVES = ("2N", "3N")


def exportar_excel(A, B, p, ruta, e030=None):
    """Excel COMPLETO (resultados + geometría + parámetros) para poder rehacer TODAS las figuras.
    Nunca sobrescribe: si 'ruta' existe se añade un sufijo _v2, _v3…"""
    import e030_ops as e
    ruta = _ruta_libre(ruta)
    with pd.ExcelWriter(ruta) as w:
        par = {k: v for k, v in p.items() if np.isscalar(v)}
        pd.Series(par, name="valor").rename_axis("parametro").to_excel(w, sheet_name="Parametros")
        pd.DataFrame(e.matriz_MAC(A, B, 3), index=[1, 2, 3], columns=[1, 2, 3]).to_excel(w, sheet_name="MAC")
        for M, k in ((A, "2N"), (B, "3N")):
            pd.Series({"nombre": M["nombre"], "Lx (m)": M["Lx"], "Ly (m)": M["Ly"],
                       "r_giro (m)": math.sqrt((M["Lx"] ** 2 + M["Ly"] ** 2) / 12)}, name="valor"
                      ).to_excel(w, sheet_name=f"Info {k}")
            e.tabla_modal(M).to_excel(w, sheet_name=f"Modal {k}")
            e.tabla_pisos(M, p).to_excel(w, sheet_name=f"Pisos {k}")
            e.tabla_derivas(M, p).to_excel(w, sheet_name=f"Derivas {k}")
            e.verificaciones(M, p).to_excel(w, sheet_name=f"E030 {k}")
            for d in (0, 1):
                e.reparto_cortante(M, d, 0).to_excel(w, sheet_name=f"Cortante col {k} {'XY'[d]}", index=False)
            # formas modales en los centros de masa (ux, uy, θz) — normalizadas a masa unitaria
            nm = M["phi"].shape[1]; npz = len(M["pisos"]); filas = []
            for kk in range(nm):
                v = M["phi"][:, kk].reshape(-1, 3)
                for i in range(npz):
                    filas.append((kk + 1, M["pisos"][i], M["z"][i], *v[i]))
            pd.DataFrame(filas, columns=["Modo", "Piso", "z (m)", "ux", "uy", "rz (rad)"]).to_excel(
                w, sheet_name=f"FormaPiso {k}", index=False)
            # geometría
            pd.DataFrame([(n, *c) for n, c in M["xyz"].items() if n < 900000], columns=["Nudo", "X (m)", "Y (m)", "Z (m)"]
                         ).to_excel(w, sheet_name=f"Nudos {k}", index=False)
            pd.DataFrame(M["elem"], columns=["Elemento", "Nudo i", "Nudo j", "Tipo"]).to_excel(
                w, sheet_name=f"Elementos {k}", index=False)
            pd.DataFrame({"Nudo": M["apoyos"]}).to_excel(w, sheet_name=f"Apoyos {k}", index=False)
            filas = [(n, kk + 1, *M["phi_nudo"][n][kk]) for n in M["phi_nudo"] for kk in range(min(6, nm))]
            pd.DataFrame(filas, columns=["Nudo", "Modo", "ux", "uy"]).to_excel(w, sheet_name=f"FormaNudo {k}", index=False)
    return ruta


def _ruta_libre(ruta):
    if not os.path.exists(ruta): return ruta
    b, x = os.path.splitext(ruta); i = 2
    while os.path.exists(f"{b}_v{i}{x}"): i += 1
    return f"{b}_v{i}{x}"


def leer_excel(ruta):
    """Lee el Excel de resultados (formato del cuaderno). Solo lectura: no lo modifica.
    Devuelve R y anota en R['faltantes'] las hojas que no existen (sus figuras se omiten)."""
    x = pd.ExcelFile(ruta); hojas = set(x.sheet_names); falt = []
    lee = lambda h, **kw: pd.read_excel(x, h, **kw) if h in hojas else (falt.append(h) or None)
    R = {"fuente": os.path.basename(ruta), "faltantes": falt, "modelos": {}}
    par = lee("Parametros", index_col=0)
    R["param"] = {} if par is None else {k: (float(v) if _es_num(v) else v) for k, v in par["valor"].items()}
    mac = lee("MAC", index_col=0); R["MAC"] = None if mac is None else mac.to_numpy(float)
    for k in CLAVES:
        m = {"clave": k}
        info = lee(f"Info {k}", index_col=0)
        m["nombre"] = ESTILO_MODELO[k]["label"] if info is None else str(info["valor"]["nombre"])
        m["modal"] = lee(f"Modal {k}", index_col=0)
        m["pisos"] = lee(f"Pisos {k}", index_col=0)
        m["derivas"] = lee(f"Derivas {k}", index_col=0)
        m["e030"] = lee(f"E030 {k}", index_col=0)
        m["cortante_col"] = {D: lee(f"Cortante col {k} {D}") for D in "XY"}
        m["forma_piso"] = lee(f"FormaPiso {k}")
        nud, ele, apo, fn = lee(f"Nudos {k}"), lee(f"Elementos {k}"), lee(f"Apoyos {k}"), lee(f"FormaNudo {k}")
        if nud is not None and ele is not None:
            m["xyz"] = {int(r[0]): (r[1], r[2], r[3]) for r in nud.itertuples(index=False)}
            m["elem"] = [(int(a), int(b), int(c), t) for a, b, c, t in ele.itertuples(index=False)]
            m["apoyos"] = [] if apo is None else apo["Nudo"].astype(int).tolist()
            xs = [c[0] for c in m["xyz"].values()]; ys = [c[1] for c in m["xyz"].values()]
            m["Lx"], m["Ly"] = max(xs) - min(xs), max(ys) - min(ys)
        if fn is not None:
            m["phi_nudo"] = {}
            for n, kk, ux, uy in fn.itertuples(index=False):
                m["phi_nudo"].setdefault(int(kk), {})[int(n)] = (ux, uy)
        if info is not None:
            m["r_giro"] = float(info["valor"]["r_giro (m)"])
        if m["pisos"] is not None:
            m["z"] = np.cumsum(m["pisos"]["h (m)"].to_numpy(float))
        R["modelos"][k] = m
    return R


def desde_modelos(A, B, p, carpeta_tmp="_tmp_resultados"):
    """Pasa los modelos en memoria por el mismo Excel completo (una sola ruta de datos)."""
    os.makedirs(carpeta_tmp, exist_ok=True)
    ruta = exportar_excel(A, B, p, os.path.join(carpeta_tmp, "resultados_completos.xlsx"))
    return leer_excel(ruta), ruta


def _es_num(v):
    try: float(v); return True
    except Exception: return False


# =====================================================================================
# 4. REVISIÓN DE LOS DATOS (se informa, no se corrige)
# =====================================================================================
def revisar_datos(R):
    """Lista de observaciones sobre datos faltantes o inconsistentes. No modifica nada."""
    obs = []
    for h in R["faltantes"]:
        obs.append(("Falta hoja", h, "Las figuras que la usan se omiten."))
    P = R["param"]
    for clave, uso in (("lim_deriva", "línea límite de deriva"), ("fac_deriva", "factor de deriva inelástica"),
                       ("R", "espectro"), ("TP", "espectro"), ("TL", "espectro")):
        if clave not in P:
            obs.append(("Parámetro no documentado", clave, f"No se dibuja: {uso}."))
    for k, m in R["modelos"].items():
        d, pz = m.get("derivas"), m.get("pisos")
        if d is not None and "fac_deriva" in P and "R" in P:
            for D in "XY":
                f = P["fac_deriva"] * P["R"]
                err = np.abs(d[f"Δ inelástica {D}"] - f * d[f"Δ elástica {D}"]).max()
                if err > 1e-9:
                    obs.append(("Inconsistencia", f"Derivas {k} {D}", f"Δinel ≠ {f:g}·Δel (máx. dif. {err:.2e})."))
        if pz is not None:
            for D in "XY":
                if (pz[f"K{D} (tf/m)"] <= 0).any():
                    obs.append(("Valor no físico", f"Pisos {k}", f"Rigidez K{D} ≤ 0."))
        mo = m.get("modal")
        if mo is not None and (np.diff(mo["T (s)"].to_numpy()) > 1e-9).any():
            obs.append(("Orden", f"Modal {k}", "Los periodos no están en orden decreciente."))
        if mo is not None:
            for c in ("ΣUX (%)", "ΣUY (%)"):
                if mo[c].iloc[-1] < 90:
                    obs.append(("E.030", f"Modal {k}", f"{c} = {mo[c].iloc[-1]:.1f} % < 90 %."))
    return pd.DataFrame(obs, columns=["Tipo", "Dónde", "Detalle"])


# =====================================================================================
# 5. FIGURAS
# =====================================================================================
def _leyenda_modelos(ax, claves, loc="best", **kw):
    hs = [Line2D([], [], color=ESTILO_MODELO[k]["color"], ls=ESTILO_MODELO[k]["ls"], marker=ESTILO_MODELO[k]["marker"],
                 mfc=ESTILO_MODELO[k]["mfc"], label=ESTILO_MODELO[k]["label"]) for k in claves]
    return ax.legend(handles=hs, loc=loc, **kw)


def _texto_max(ax, x, y, txt, color, dx=6, dy=0, lado="der"):
    """Rotula un valor máximo en negrita; lado='izq' lo coloca a la izquierda del punto."""
    ax.annotate(txt, (x, y), xytext=(dx if lado == "der" else -dx, dy), textcoords="offset points",
                fontsize=_fs(1), fontweight="bold", color=color, va="center",
                ha="left" if lado == "der" else "right", zorder=6,
                bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.9))   # fondo: no tapa líneas normativas


def _lados(valores_max):
    """El valor más grande se rotula a la derecha; los demás a la izquierda (evita cruzar otras curvas)."""
    kmax = int(np.argmax(valores_max))
    return ["der" if i == kmax else "izq" for i in range(len(valores_max))]


# ---------------------------------------------------------------- 5.1 Espectro E.030
def C_E030(T, TP, TL):
    """Factor de amplificación sísmica C de la Norma E.030 (con la rama 1+7.5T/TP para T < 0.2TP)."""
    T = np.asarray(T, float)
    return np.where(T < 0.2 * TP, 1 + 7.5 * T / TP, np.where(T < TP, 2.5, np.where(T < TL, 2.5 * TP / np.maximum(T, 1e-12),
                    2.5 * TP * TL / np.maximum(T, 1e-12) ** 2)))


def fig_espectro(R, Tmax=3.0):
    P = R["param"]
    if not all(k in P for k in ("Z", "U", "S", "R", "TP", "TL")):
        return None
    fig, ax = plt.subplots(figsize=(ANCHO["completo"], 6.5 * CM))
    T = np.linspace(0, Tmax, 3001)                      # malla fina de la función analítica (no son resultados)
    sa = P["Z"] * P["U"] * C_E030(T, P["TP"], P["TL"]) * P["S"] / P["R"]
    ax.plot(T, sa, color="black", lw=1.4, label=r"Espectro de diseño $S_a/g = ZUCS/R$")
    for t, lab in ((P["TP"], r"$T_P$"), (P["TL"], r"$T_L$")):
        ax.axvline(t, color=PALETA["gris"], ls=":", lw=0.9)
        ax.text(t, 1.02, f"{lab} = {t:g} s", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=_fs(1), color=PALETA["gris"])
    for k, m in R["modelos"].items():
        if m.get("modal") is None: continue
        st = ESTILO_MODELO[k]; mo = m["modal"].head(3)
        Ti = mo["T (s)"].to_numpy(); si = P["Z"] * P["U"] * C_E030(Ti, P["TP"], P["TL"]) * P["S"] / P["R"]
        ax.plot(Ti, si, ls="none", marker=st["marker"], color=st["color"], mfc=st["mfc"], ms=6, zorder=5,
                label=f"Modos 1–3, {st['label']}")
    ax.set_xlim(0, Tmax); ax.set_ylim(0, _techo(sa.max() * 1.05))
    # Detalle: los periodos de los modos 1–3 están muy próximos y sus marcadores se tapan en el espectro.
    # El recuadro los separa por modelo (filas) sin cambiar su abscisa T.
    ms = [k for k in CLAVES if R["modelos"].get(k, {}).get("modal") is not None]
    if ms:
        Ts = np.concatenate([R["modelos"][k]["modal"]["T (s)"].head(3).to_numpy() for k in ms])
        a, b = Ts.min(), Ts.max(); mg = 0.12 * (b - a)
        ins = ax.inset_axes([0.36, 0.67, 0.21, 0.23])          # zona libre sobre la rama descendente
        for fila, k in enumerate(reversed(ms)):
            st = ESTILO_MODELO[k]; Ti = R["modelos"][k]["modal"]["T (s)"].head(3).to_numpy()
            ins.plot(Ti, np.full(3, fila), ls="none", marker=st["marker"], color=st["color"], mfc=st["mfc"], ms=5)
            for j, t in enumerate(Ti):
                ins.annotate(f"{j+1}", (t, fila), xytext=(0, 5), textcoords="offset points", ha="center",
                             fontsize=_fs(9), color=st["color"])
        ins.set_xlim(a - mg, b + mg); ins.set_ylim(-0.7, len(ms) - 0.3)
        ins.set_yticks(range(len(ms))); ins.set_yticklabels([k for k in reversed(ms)], fontsize=_fs(9))
        ins.tick_params(axis="x", labelsize=_fs(9)); ins.xaxis.set_major_locator(MaxNLocator(4))
        ins.set_title("Detalle: $T$ (s) de los modos 1, 2, 3", fontsize=_fs(9), fontweight="normal", pad=3)
        ins.grid(axis="y", visible=False)
        for sp in ("top", "right"): ins.spines[sp].set_visible(True)
        ins.patch.set_alpha(1)
    ax.set_xlabel(r"Periodo, $T$ (s)"); ax.set_ylabel(r"Pseudoaceleración, $S_a/g$")
    _rejilla_menor(ax); ax.legend(loc="upper right")
    ax.text(0.99, 0.62, f"Z = {P['Z']:g}   U = {P['U']:g}   S = {P['S']:g}\nR = {P['R']:g}   amort. = {100*P.get('amort',0.05):g} %",
            transform=ax.transAxes, ha="right", va="top", fontsize=_fs(1))
    return fig


# ---------------------------------------------------------------- 5.2 Modelo 3D
def _segmentos(m, desp=None, esc=0.0):
    out = []
    for e, a, b, tp in m["elem"]:
        pa, pb = np.array(m["xyz"][a], float), np.array(m["xyz"][b], float)
        if desp is not None:
            pa[:2] += esc * np.asarray(desp.get(a, (0, 0))); pb[:2] += esc * np.asarray(desp.get(b, (0, 0)))
        out.append((pa, pb, tp))
    return out


def _es_columna(pa, pb, tp):
    """Columna o tramo rígido vertical (extremo superior de columna) → se dibuja como columna."""
    return tp == "COL" or (tp == "BRAZO" and abs(pa[2] - pb[2]) > 1e-6)


def _limites_3d(R):
    xyz = np.array([c for m in R["modelos"].values() if "xyz" in m for c in m["xyz"].values()])
    return xyz.min(0), xyz.max(0)


def _ejes_3d(ax, lo, hi, margen=0.5, ejes=True, zoom=1.15):
    lo = lo - margen; hi = hi + margen; lo[2] = 0
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_zlim(0, hi[2])
    try: ax.set_box_aspect(tuple(hi - lo), zoom=zoom)               # escala REAL X:Y:Z (zoom = solo tamaño)
    except TypeError: ax.set_box_aspect(tuple(hi - lo))
    ax.view_init(elev=22, azim=-58)
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_facecolor("white"); a.pane.set_edgecolor("#D9D9D9"); a._axinfo["grid"]["linewidth"] = 0.3
        a._axinfo["grid"]["color"] = "#E6E6E6"
    if ejes:
        ax.set_xlabel("X (m)", labelpad=-2); ax.set_ylabel("Y (m)", labelpad=-2); ax.set_zlabel("Z (m)", labelpad=-4)
        ax.tick_params(labelsize=_fs(2), pad=-2)
        ax.zaxis.set_major_locator(MaxNLocator(4)); ax.yaxis.set_major_locator(MaxNLocator(3))
    else:
        ax.set_axis_off()


def fig_modelo_3d(R):
    ms = [k for k in CLAVES if "xyz" in R["modelos"].get(k, {})]
    if not ms: return None
    lo, hi = _limites_3d(R)
    fig = plt.figure(figsize=(ANCHO["completo"], 7.2 * CM), constrained_layout=False)
    for i, k in enumerate(ms):
        m = R["modelos"][k]; ax = fig.add_subplot(1, len(ms), i + 1, projection="3d", computed_zorder=False)
        for pa, pb, tp in _segmentos(m):
            c = _es_columna(pa, pb, tp)
            ax.plot(*zip(pa, pb), color=COLOR_COLUMNA if c else COLOR_VIGA, lw=LW["datos"] if c else LW["geometria"])
        ap = np.array([m["xyz"][n] for n in m["apoyos"]])
        if len(ap): ax.scatter(ap[:, 0], ap[:, 1], ap[:, 2], marker="s", s=9, color=COLOR_APOYO, depthshade=False, zorder=6)
        _ejes_3d(ax, lo, hi, zoom=1.12)
        ax.set_title(f"({'abc'[i]})  {m['nombre']}", loc="left", fontweight="bold")
    hs = [Line2D([], [], color=COLOR_COLUMNA, lw=1.3, label="Columna"), Line2D([], [], color=COLOR_VIGA, lw=0.7, label="Viga"),
          Line2D([], [], color=COLOR_APOYO, marker="s", ls="none", ms=4, label="Empotramiento")]
    fig.legend(handles=hs, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.0, right=0.96, bottom=0.13, top=0.94, wspace=0.12)
    return fig


# ---------------------------------------------------------------- 5.3 Formas modales 3D
def fig_modos_3d(R, n=3, fraccion=0.10):
    """Filas = modelos, columnas = modos. Factor visual común: el mayor desplazamiento dibujado
    de cada modo = fraccion × mayor dimensión en planta (se indica en la figura)."""
    ms = [k for k in CLAVES if "phi_nudo" in R["modelos"].get(k, {}) and "xyz" in R["modelos"][k]]
    if not ms: return None
    lo, hi = _limites_3d(R); Lref = max(hi[0] - lo[0], hi[1] - lo[1]); dmax = fraccion * Lref
    fig = plt.figure(figsize=(ANCHO["completo"], 4.6 * CM * len(ms)), constrained_layout=False)
    letras = iter("abcdefghi")
    for i, k in enumerate(ms):
        m = R["modelos"][k]; mo = m["modal"]
        for j in range(n):
            ax = fig.add_subplot(len(ms), n, i * n + j + 1, projection="3d", computed_zorder=False)
            desp = m["phi_nudo"][j + 1]; amp = max(np.hypot(*v) for v in desp.values()); esc = dmax / amp
            for pa, pb, tp in _segmentos(m):
                ax.plot(*zip(pa, pb), color=PALETA["gris_claro"], lw=0.45)
            for pa, pb, tp in _segmentos(m, desp, esc):
                c = _es_columna(pa, pb, tp)
                ax.plot(*zip(pa, pb), color=COLOR_COLUMNA if c else COLOR_VIGA, lw=0.9 if c else 0.6)
            _ejes_3d(ax, lo, hi, margen=dmax, ejes=False, zoom=1.25)
            T = mo["T (s)"].iloc[j]; tipo = mo["Tipo"].iloc[j]
            masa = max(mo["UX (%)"].iloc[j], mo["UY (%)"].iloc[j], mo["RZ (%)"].iloc[j])
            ax.set_title(f"({next(letras)})  {m['nombre'].split(' (')[0]} · Modo {j+1}", loc="left",
                         fontsize=_fs(0.5), fontweight="bold", pad=0)
            ax.text2D(0.0, 0.93, f"$T$ = {T:.3f} s · {tipo} ({masa:.1f} %)", transform=ax.transAxes,
                      fontsize=_fs(1.5))
    fig.text(0.5, 0.005, f"En gris claro, la estructura sin deformar. Amplificación visual igual en todos los modos: "
             f"desplazamiento máximo dibujado = {dmax:.1f} m (formas normalizadas).", ha="center", va="bottom",
             fontsize=_fs(1.5), style="italic")
    fig.subplots_adjust(left=0, right=1, bottom=0.06, top=0.94, wspace=0.0, hspace=0.12)
    return fig


# ---------------------------------------------------------------- 5.4 Periodos y masa participativa
def fig_periodos(R, n=6):
    ms = [k for k in CLAVES if R["modelos"].get(k, {}).get("modal") is not None]
    if len(ms) < 2: return None
    A, B = (R["modelos"][k]["modal"].head(n) for k in ms)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(ANCHO["completo"], 6.8 * CM), gridspec_kw=dict(width_ratios=[1.35, 1]))
    x = np.arange(1, n + 1); w = 0.38
    for k, df, dx in ((ms[0], A, -w / 2), (ms[1], B, w / 2)):
        st = ESTILO_MODELO[k]
        ax1.bar(x + dx, df["T (s)"], w, color=st["color"] if k == "2N" else "white", edgecolor=st["color"], lw=1.0,
                hatch=None if k == "2N" else "////", label=st["label"])
    for i in range(n):
        ta, tb = A["T (s)"].iloc[i], B["T (s)"].iloc[i]
        ax1.text(x[i] + w / 2, tb, f"{100*(tb/ta-1):+.1f} %", ha="center", va="bottom", fontsize=_fs(2))
    ax1.set_xticks(x); ax1.set_xlabel("Modo de vibración"); ax1.set_ylabel(r"Periodo natural, $T$ (s)")
    ax1.set_ylim(0, _techo(max(A["T (s)"].max(), B["T (s)"].max()) * 1.12)); ax1.grid(axis="x", visible=False)
    _rejilla_menor(ax1, x=False); ax1.grid(axis="x", which="both", visible=False); ax1.legend(loc="upper right")
    etiqueta_panel(ax1, "a", "Periodos naturales")
    # (b) masa participativa en la dirección dominante de los 3 primeros modos
    comps = (("UX (%)", "$U_X$"), ("UY (%)", "$U_Y$"), ("RZ (%)", "$R_Z$")); xs = np.arange(3)
    for k, df, dx in ((ms[0], A, -w / 2), (ms[1], B, w / 2)):
        st = ESTILO_MODELO[k]; base = np.zeros(3)
        for (c, lab), alfa, hat in zip(comps, (1.0, 0.55, 0.25), ("", "....", "xxxx")):
            v = df[c].iloc[:3].to_numpy()
            ax2.bar(xs + dx, v, w, bottom=base, color=mpl.colors.to_rgba(st["color"], alfa), edgecolor="white", lw=0.6,
                    hatch=hat)
            base += v
    ax2.set_xticks(np.r_[xs - w / 2, xs + w / 2]); ax2.set_xticklabels(["2N"] * 3 + ["3N"] * 3, fontsize=_fs(2))
    for i in xs:
        ax2.text(i, -0.13, f"Modo {i+1}", transform=ax2.get_xaxis_transform(), ha="center", va="top")
    ax2.set_ylim(0, 100)
    ax2.set_ylabel("Masa participativa (%)"); _rejilla_menor(ax2, x=False); ax2.grid(axis="x", which="both", visible=False)
    hs = [mpl.patches.Patch(facecolor=mpl.colors.to_rgba("gray", a), hatch=h, edgecolor="white", label=l)
          for (c, l), a, h in zip(comps, (1.0, 0.55, 0.25), ("", "....", "xxxx"))]
    ax2.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, handlelength=1.4, columnspacing=1.2,
               title="Componente (tono del color de cada modelo)", title_fontsize=_fs(2))
    etiqueta_panel(ax2, "b", "Masa participativa")
    return fig


# ---------------------------------------------------------------- 5.5 MAC
def fig_mac(R):
    if R.get("MAC") is None: return None
    mac = R["MAC"]; n = mac.shape[0]
    fig, ax = plt.subplots(figsize=(ANCHO["medio"], 6.6 * CM))
    try:
        import seaborn as sns
        sns.heatmap(mac, vmin=0, vmax=1, cmap="Blues", annot=True, fmt=".3f", square=True, linewidths=1.5,
                    linecolor="white", cbar_kws=dict(label="MAC", shrink=0.85), ax=ax,
                    annot_kws=dict(fontsize=_fs(1)))
        ax.set_xticklabels(range(1, n + 1)); ax.set_yticklabels(range(1, n + 1), rotation=0)
    except Exception:
        im = ax.imshow(mac, vmin=0, vmax=1, cmap="Blues"); fig.colorbar(im, ax=ax, label="MAC")
        for (i, j), v in np.ndenumerate(mac): ax.text(j, i, f"{v:.3f}", ha="center", va="center",
                                                      color="white" if v > 0.6 else "black")
    ax.set_xlabel("Modo, 3 niveles"); ax.set_ylabel("Modo, 2 niveles"); ax.grid(False)
    # sin título interno: el título va en el pie de figura (APA)
    return fig


# ---------------------------------------------------------------- 5.6 Formas modales en altura
def fig_formas_altura(R, n=3):
    ms = [k for k in CLAVES if R["modelos"].get(k, {}).get("forma_piso") is not None]
    if not ms: return None
    zmax = max(R["modelos"][k]["z"].max() for k in ms)
    fig, axs = plt.subplots(1, n, figsize=(ANCHO["completo"], 7.2 * CM), sharey=True)
    comps = (("ux", "$u_X$", "-"), ("uy", "$u_Y$", "--"), ("rz (rad)", r"$r\,\theta_Z$", ":"))
    for j, ax in enumerate(axs):
        for k in ms:
            m = R["modelos"][k]; st = ESTILO_MODELO[k]; fp = m["forma_piso"]; f = fp[fp["Modo"] == j + 1]
            z = np.r_[0, f["z (m)"].to_numpy()]
            r = m.get("r_giro", 1.0)
            vals = {c: f[c].to_numpy() * (r if c.startswith("rz") else 1) for c, _, _ in comps}
            amax = max(np.abs(v).max() for v in vals.values())
            dom = max(vals, key=lambda c: np.abs(vals[c][-1])); sg = np.sign(vals[dom][-1]) or 1.0
            for c, lab, ls in comps:
                ax.plot(np.r_[0, sg * vals[c] / amax], z, ls=ls, color=st["color"], marker=st["marker"], mfc=st["mfc"],
                        ms=3.5, lw=1.1)
        ax.axvline(0, color="black", lw=0.6); ax.set_xlim(-1.05, 1.05); ax.set_ylim(0, _techo(zmax, 1.0))
        mo = R["modelos"][ms[0]]["modal"]
        etiqueta_panel(ax, "abc"[j], f"Modo {j+1}")
        ax.set_xlabel("Amplitud normalizada (–)"); _rejilla_menor(ax)
    axs[0].set_ylabel(r"Altura, $z$ (m)")
    hs = [Line2D([], [], color="black", ls=ls, label=lab) for _, lab, ls in comps]
    hs += [Line2D([], [], color=ESTILO_MODELO[k]["color"], marker=ESTILO_MODELO[k]["marker"], mfc=ESTILO_MODELO[k]["mfc"],
                  ls="none", label=ESTILO_MODELO[k]["label"]) for k in ms]
    fig.legend(handles=hs, loc="outside lower center", ncol=5)
    return fig


# ---------------------------------------------------------------- 5.7 Derivas
def _xlim_derivas(R):
    P = R["param"]; v = [P["lim_deriva"]] if "lim_deriva" in P else []
    for m in R["modelos"].values():
        if m.get("derivas") is not None:
            v += list(m["derivas"][["Δ inelástica X", "Δ inelástica Y"]].to_numpy().ravel())
    return _techo(max(v) * 1.18, 0.001)


def _panel_deriva(ax, R, claves, D, xmax, escalon=False):
    P = R["param"]; npmax = max(len(R["modelos"][k]["derivas"]) for k in claves)
    lados = _lados([R["modelos"][k]["derivas"][f"Δ inelástica {D}"].max() for k in claves])
    for i, k in enumerate(claves):
        d = R["modelos"][k]["derivas"]; st = ESTILO_MODELO[k]
        x = d[f"Δ inelástica {D}"].to_numpy(float); y = np.arange(1, len(x) + 1)     # valor del entrepiso i en el nivel i
        if escalon:
            xs = np.repeat(x, 2); ys = np.ravel([[yy - 1, yy] for yy in y])
            ax.plot(xs, ys, color=st["color"], ls=st["ls"], lw=1.4)
            ax.plot(x, y - 0.5, ls="none", marker=st["marker"], color=st["color"], mfc=st["mfc"])
        else:
            ax.plot(x, y, color=st["color"], ls=st["ls"], marker=st["marker"], mfc=st["mfc"], ms=5.5)
        j = int(np.argmax(x))
        _texto_max(ax, x[j], y[j] - (0.5 if escalon else 0), f"{x[j]:.4f}", st["color"], dx=8, lado=lados[i])
    if "lim_deriva" in P:
        ax.axvline(P["lim_deriva"], **ESTILO_NORMA)
        ax.text(P["lim_deriva"], 1.0, f" {P['lim_deriva']:.3f}", transform=ax.get_xaxis_transform(),
                ha="left", va="top", rotation=0, fontsize=_fs(1.5))
    ax.set_xlim(0, xmax); ax.set_ylim(0 if escalon else 0.5, npmax + (0 if escalon else 0.5))
    ax.set_yticks(range(1, npmax + 1)); ax.set_yticklabels([f"Piso {i}" for i in range(1, npmax + 1)])
    ax.xaxis.set_major_locator(MaxNLocator(5)); _rejilla_menor(ax, y=False)
    ax.set_xlabel(r"Deriva inelástica de entrepiso, $\Delta_i/h_i$ (–)")


def fig_derivas(R, claves=CLAVES, escalon=False):
    """(a) dirección X, (b) dirección Y, misma escala horizontal para todos los modelos y figuras."""
    claves = [k for k in claves if R["modelos"].get(k, {}).get("derivas") is not None]
    if not claves: return None
    xmax = _xlim_derivas(R)
    fig, axs = plt.subplots(1, 2, figsize=(ANCHO["completo"], 6.4 * CM), sharey=True)
    for ax, D, l in zip(axs, "XY", "ab"):
        _panel_deriva(ax, R, claves, D, xmax, escalon); etiqueta_panel(ax, l, f"Dirección {D}")
    hs = [Line2D([], [], color=ESTILO_MODELO[k]["color"], ls=ESTILO_MODELO[k]["ls"], marker=ESTILO_MODELO[k]["marker"],
                 mfc=ESTILO_MODELO[k]["mfc"], label=R["modelos"][k]["nombre"]) for k in claves]
    if "lim_deriva" in R["param"]:
        hs.append(Line2D([], [], **ESTILO_NORMA, label=f"Límite E.030 ({R['param']['lim_deriva']:g})"))
    fig.legend(handles=hs, loc="outside lower center", ncol=len(hs))
    return fig


# ---------------------------------------------------------------- 5.8 Rigidez de entrepiso
def fig_rigidez(R):
    ms = [k for k in CLAVES if R["modelos"].get(k, {}).get("pisos") is not None]
    if len(ms) < 2: return None
    fig, axs = plt.subplots(1, 3, figsize=(ANCHO["completo"], 6.6 * CM), gridspec_kw=dict(width_ratios=[1, 1, 0.9]))
    npmax = max(len(R["modelos"][k]["pisos"]) for k in ms); h = 0.36
    kmax = max(fuerza(R["modelos"][k]["pisos"][f"K{D} (tf/m)"]).max() for k in ms for D in "XY")
    esc = 1e3; xmax = _techo(kmax / esc * 1.25)
    for ax, D, l in zip(axs[:2], "XY", "ab"):
        Ka = fuerza(R["modelos"][ms[0]]["pisos"][f"K{D} (tf/m)"]); Kb = fuerza(R["modelos"][ms[1]]["pisos"][f"K{D} (tf/m)"])
        for k, K, dy in ((ms[0], Ka, h / 2), (ms[1], Kb, -h / 2)):
            st = ESTILO_MODELO[k]; y = np.arange(1, len(K) + 1) + dy
            ax.barh(y, K / esc, h, color=st["color"] if k == "2N" else "white", edgecolor=st["color"], lw=1.0,
                    hatch=None if k == "2N" else "////")
            for yy, kk in zip(y, K):
                ax.text(kk / esc, yy, f" {kk/esc:,.0f}", va="center", ha="left", fontsize=_fs(2))
        for i in range(min(len(Ka), len(Kb))):
            ax.text(xmax * 0.98, i + 1, f"{100*(Kb[i]/Ka[i]-1):+.1f} %", ha="right", va="center",
                    fontsize=_fs(1.5), color=PALETA["gris"])
        ax.set_xlim(0, xmax); ax.set_ylim(0.4, npmax + 0.6); ax.set_yticks(range(1, npmax + 1))
        ax.set_yticklabels([f"Piso {i}" for i in range(1, npmax + 1)]); ax.grid(axis="y", which="both", visible=False)
        ax.xaxis.set_minor_locator(AutoMinorLocator()); ax.grid(axis="x", which="minor", color="#EFEFEF", lw=0.3)
        ax.set_xlabel(f"Rigidez lateral, $K_{D}$ (×10³ {u_rigidez()})"); etiqueta_panel(ax, l, f"Rigidez de entrepiso {D}")
    if axs[1].get_shared_y_axes() is not None: axs[1].set_yticklabels([])
    # (c) relación Ki/Ki+1 — criterio de piso blando si está documentado
    ax = axs[2]; lim = R["param"].get("lim_piso_blando")
    # Eje vertical categórico (par de pisos): cada serie se desplaza ligeramente para no taparse.
    series = [(k, D, ls_) for k in ms for D, ls_ in (("X", "-"), ("Y", ":"))]
    desf = np.linspace(-0.27, 0.27, len(series))
    for (k, D, ls_), dy in zip(series, desf):
        st = ESTILO_MODELO[k]; K = R["modelos"][k]["pisos"][f"K{D} (tf/m)"].to_numpy(float); r = K[:-1] / K[1:]
        y = np.arange(1, len(r) + 1) + dy
        ax.plot(r, y, ls=ls_, color=st["color"], marker=st["marker"], mfc=st["mfc"], lw=LW["referencia"])
        for xx, yy in zip(r, y):
            ax.annotate(f"{xx:.2f} {D}", (xx, yy), xytext=(5, 0), textcoords="offset points", va="center",
                        fontsize=_fs(9), color=st["color"])
    if lim is not None:
        ax.axvline(lim, **ESTILO_NORMA); ax.text(lim, 1.0, f" {lim:.2f}", transform=ax.get_xaxis_transform(), va="top", ha="left",
                                                  fontsize=_fs(1.5))
    ax.set_xlim(0, _techo(max(1.0, ax.get_xlim()[1]) * 1.15, 0.25)); ax.set_ylim(0.5, npmax - 0.5)
    ax.set_yticks(range(1, npmax)); ax.set_yticklabels([f"{i}/{i+1}" for i in range(1, npmax)])
    ax.set_xlabel(r"$K_i/K_{i+1}$ (–)"); ax.set_ylabel("Pisos"); _rejilla_menor(ax, y=False)
    etiqueta_panel(ax, "c", "Regularidad")
    hs = [mpl.patches.Patch(facecolor=ESTILO_MODELO[k]["color"] if k == "2N" else "white", edgecolor=ESTILO_MODELO[k]["color"],
                            hatch=None if k == "2N" else "////", label=ESTILO_MODELO[k]["label"]) for k in ms]
    hs += [Line2D([], [], color="black", ls="-", label="$K_i/K_{i+1}$ en X"), Line2D([], [], color="black", ls=":", label="$K_i/K_{i+1}$ en Y")]
    if lim is not None: hs.append(Line2D([], [], **ESTILO_NORMA, label=f"Piso blando E.030 ({lim:.2f})"))
    fig.legend(handles=hs, loc="outside lower center", ncol=len(hs))
    return fig


# ---------------------------------------------------------------- 5.9 Centro de masa y de rigidez
def fig_cm_cr(R, zoom=True):
    ms = [k for k in CLAVES if R["modelos"].get(k, {}).get("pisos") is not None]
    if not ms: return None
    ncol = len(ms)
    fig, axs = plt.subplots(1 + int(zoom), ncol, figsize=(ANCHO["completo"], (11.5 if zoom else 6) * CM),
                            gridspec_kw=dict(height_ratios=[1, 1.15] if zoom else [1]), squeeze=False)
    lo, hi = _limites_3d(R) if any("xyz" in R["modelos"][k] for k in ms) else (None, None)
    tonos = ["#9ECAE1", "#4292C6", "#08306B"]                      # secuencial (piso 1 → 3)
    allp = np.array([[r[c] for c in ("XCM (m)", "YCM (m)", "XCR (m)", "YCR (m)")] for k in ms
                     for _, r in R["modelos"][k]["pisos"].iterrows()])
    zx = (np.r_[allp[:, 0], allp[:, 2]].min(), np.r_[allp[:, 0], allp[:, 2]].max())
    zy = (np.r_[allp[:, 1], allp[:, 3]].min(), np.r_[allp[:, 1], allp[:, 3]].max())
    pad = 0.15 * max(zx[1] - zx[0], zy[1] - zy[0], 1.0)
    for j, k in enumerate(ms):
        m = R["modelos"][k]; pz = m["pisos"]
        filas = [(axs[0, j], False)] + ([(axs[1, j], True)] if zoom else [])
        for ax, es_zoom in filas:
            if "xyz" in m:
                z1 = m["z"][0]
                for pa, pb, tp in _segmentos(m):
                    if tp != "COL" and abs(pa[2] - z1) < 1e-6 and abs(pb[2] - z1) < 1e-6:
                        ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=PALETA["gris_claro"], lw=0.7, zorder=1)
                cols = {(round(m["xyz"][a][0], 3), round(m["xyz"][a][1], 3)) for e, a, b, tp in m["elem"] if tp == "COL"}
                cx, cy = np.array(list(cols)).T
                ax.plot(cx, cy, ls="none", marker="+", color=PALETA["gris"], ms=4, mew=0.8, zorder=2)
            for i, (piso, r) in enumerate(pz.iterrows()):
                c = tonos[i % len(tonos)]
                ax.annotate("", xy=(r["XCR (m)"], r["YCR (m)"]), xytext=(r["XCM (m)"], r["YCM (m)"]),
                            arrowprops=dict(arrowstyle="-|>", color=c, lw=0.9, shrinkA=3, shrinkB=4, mutation_scale=7), zorder=4)
                ax.plot(r["XCM (m)"], r["YCM (m)"], "o", color=c, mec="black", mew=0.5, ms=6 if es_zoom else 4.5, zorder=5)
                ax.plot(r["XCR (m)"], r["YCR (m)"], "^", color="white", mec=c, mew=1.3, ms=7 if es_zoom else 5, zorder=5)
                if es_zoom:
                    ax.annotate(f"CM{i+1}", (r["XCM (m)"], r["YCM (m)"]), xytext=(7, 5 if i % 2 == 0 else -5), textcoords="offset points",
                                ha="left", va="center", fontsize=_fs(2), color=c, fontweight="bold")
                    ax.annotate(f"CR{i+1}", (r["XCR (m)"], r["YCR (m)"]), xytext=(0, 8 if i % 2 == 0 else -9),
                                textcoords="offset points", ha="center", va="bottom" if i % 2 == 0 else "top", fontsize=_fs(2), color=c, fontweight="bold")
            ax.set_aspect("equal"); ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)" if j == 0 else "")
            if es_zoom:
                ax.set_xlim(zx[0] - pad, zx[1] + pad); ax.set_ylim(zy[0] - pad, zy[1] + pad); _rejilla_menor(ax)
                etiqueta_panel(ax, "cd"[j], f"Detalle, {m['nombre'].split(' (')[0]}")
            else:
                if lo is not None: ax.set_xlim(lo[0] - 1, hi[0] + 1); ax.set_ylim(lo[1] - 1, hi[1] + 1)
                if zoom: ax.add_patch(mpl.patches.Rectangle((zx[0] - pad, zy[0] - pad), zx[1] - zx[0] + 2 * pad,
                                                            zy[1] - zy[0] + 2 * pad, fill=False, ls="--", lw=0.6, ec="black"))
                etiqueta_panel(ax, "ab"[j], m["nombre"])
    hs = [Line2D([], [], marker="o", ls="none", color="gray", mec="black", label="Centro de masa (CM)"),
          Line2D([], [], marker="^", ls="none", mfc="white", mec="gray", mew=1.3, label="Centro de rigidez (CR)"),
          Line2D([], [], marker="+", ls="none", color=PALETA["gris"], label="Columna"),
          Line2D([], [], color="gray", lw=0.9, marker=">", markevery=[1], ms=4, label="Excentricidad CM→CR")]
    hs += [Line2D([], [], color=tonos[i], lw=3, label=f"Piso {i+1}") for i in range(max(len(R["modelos"][k]["pisos"]) for k in ms))]
    fig.legend(handles=hs, loc="outside lower center", ncol=4, handlelength=1.4)
    return fig


# ---------------------------------------------------------------- 5.10 Cortantes de entrepiso
def fig_cortantes(R):
    ms = [k for k in CLAVES if R["modelos"].get(k, {}).get("pisos") is not None]
    if not ms: return None
    npmax = max(len(R["modelos"][k]["pisos"]) for k in ms)
    vmax = max(fuerza(R["modelos"][k]["pisos"][c]).max() for k in ms for c in ("V est X (tf)", "V est Y (tf)",
                                                                              "V din X (tf)", "V din Y (tf)"))
    fig, axs = plt.subplots(1, 2, figsize=(ANCHO["completo"], 6.4 * CM), sharey=True)
    for ax, D, l in zip(axs, "XY", "ab"):
        for k in ms:
            st = ESTILO_MODELO[k]; pz = R["modelos"][k]["pisos"]; n = len(pz)
            for c, ls_, mk in ((f"V est {D} (tf)", "-", st["marker"]), (f"V din {D} (tf)", ":", st["marker"])):
                V = fuerza(pz[c]); xs = np.repeat(V, 2); ys = np.ravel([[i, i + 1] for i in range(n)])
                ax.plot(xs, ys, color=st["color"], ls=ls_, lw=1.3)
            Vb = fuerza(pz[f"V est {D} (tf)"])[0]
            _texto_max(ax, Vb, 0.5, f"{Vb:,.0f}", st["color"], dx=4, dy=6 if k == "2N" else -6)
        ax.set_xlim(0, _techo(vmax * 1.12)); ax.set_ylim(0, npmax); ax.set_yticks(range(npmax + 1))
        ax.set_yticklabels(["Base"] + [f"N{i}" for i in range(1, npmax + 1)]); _rejilla_menor(ax, y=False)
        ax.set_xlabel(f"Cortante de entrepiso, $V_{D}$ ({u_fuerza()})"); etiqueta_panel(ax, l, f"Dirección {D}")
    axs[0].set_ylabel("Nivel")
    hs = [Line2D([], [], color=ESTILO_MODELO[k]["color"], lw=2, label=ESTILO_MODELO[k]["label"]) for k in ms]
    hs += [Line2D([], [], color="black", ls="-", label="Estático"), Line2D([], [], color="black", ls=":", label="Dinámico (CQC, sin escalar)")]
    fig.legend(handles=hs, loc="outside lower center", ncol=len(hs))
    return fig


# ---------------------------------------------------------------- 5.11 Irregularidad torsional
def fig_torsion(R):
    ms = [k for k in CLAVES if R["modelos"].get(k, {}).get("pisos") is not None]
    if not ms: return None
    lim = R["param"].get("lim_torsion"); npmax = max(len(R["modelos"][k]["pisos"]) for k in ms)
    fig, axs = plt.subplots(1, 2, figsize=(ANCHO["completo"], 6.0 * CM), sharey=True, sharex=True)
    vmax = max(R["modelos"][k]["pisos"][f"Δmáx/Δprom {D}"].max() for k in ms for D in "XY")
    for ax, D, l in zip(axs, "XY", "ab"):
        lados = _lados([R["modelos"][k]["pisos"][f"Δmáx/Δprom {D}"].max() for k in ms])
        for k, lado in zip(ms, lados):
            st = ESTILO_MODELO[k]; v = R["modelos"][k]["pisos"][f"Δmáx/Δprom {D}"].to_numpy(float); y = np.arange(1, len(v) + 1)
            ax.plot(v, y, color=st["color"], ls=st["ls"], marker=st["marker"], mfc=st["mfc"])
            j = int(np.argmax(v)); _texto_max(ax, v[j], y[j], f"{v[j]:.2f}", st["color"], dx=8, lado=lado)
        if lim is not None:
            ax.axvline(lim, **ESTILO_NORMA)
            ax.text(lim, 1.0, f" {lim:.2f}", transform=ax.get_xaxis_transform(), va="top", fontsize=_fs(1.5))
        ax.set_xlim(1.0, _techo(max(vmax, lim or 0) * 1.08, 0.05)); ax.set_ylim(0.5, npmax + 0.5)
        ax.set_yticks(range(1, npmax + 1)); ax.set_yticklabels([f"Piso {i}" for i in range(1, npmax + 1)])
        ax.set_xlabel(r"$\Delta_{máx}/\Delta_{prom}$ (–)"); _rejilla_menor(ax, y=False); etiqueta_panel(ax, l, f"Sismo en {D}")
    hs = [Line2D([], [], color=ESTILO_MODELO[k]["color"], ls=ESTILO_MODELO[k]["ls"], marker=ESTILO_MODELO[k]["marker"],
                 mfc=ESTILO_MODELO[k]["mfc"], label=ESTILO_MODELO[k]["label"]) for k in ms]
    if lim is not None: hs.append(Line2D([], [], **ESTILO_NORMA, label=f"Irregularidad torsional E.030 ({lim:.2f})"))
    fig.legend(handles=hs, loc="outside lower center", ncol=len(hs))
    return fig


# ---------------------------------------------------------------- 5.12 Reparto del cortante entre columnas
def fig_reparto_columnas(R, D="X"):
    ms = [k for k in CLAVES if R["modelos"].get(k, {}).get("cortante_col", {}).get(D) is not None]
    if not ms: return None
    vmax = max(R["modelos"][k]["cortante_col"][D]["% del piso"].abs().max() for k in ms)
    fig, axs = plt.subplots(len(ms), 1, figsize=(ANCHO["completo"], 5.2 * CM * len(ms)), squeeze=False)
    lo, hi = _limites_3d(R) if any("xyz" in R["modelos"][k] for k in ms) else (None, None)
    norm = mpl.colors.Normalize(0, _techo(vmax, 1.0)); cmap = mpl.colormaps["Blues"]
    for i, k in enumerate(ms):
        ax = axs[i, 0]; m = R["modelos"][k]; t = m["cortante_col"][D]
        if "xyz" in m:
            z1 = m["z"][0]
            for pa, pb, tp in _segmentos(m):
                if tp != "COL" and abs(pa[2] - z1) < 1e-6 and abs(pb[2] - z1) < 1e-6:
                    ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=PALETA["gris_claro"], lw=0.6, zorder=1)
        sc = ax.scatter(t["X (m)"], t["Y (m)"], c=t["% del piso"], cmap=cmap, norm=norm, s=55, edgecolors="black",
                        linewidths=0.4, zorder=3)
        for _, r in t.iterrows():
            ax.annotate(f"{r['% del piso']:.1f}", (r["X (m)"], r["Y (m)"]), xytext=(0, 5.5), textcoords="offset points",
                        ha="center", fontsize=_fs(3))
        ax.set_aspect("equal"); ax.set_ylabel("Y (m)"); ax.grid(False)
        if lo is not None: ax.set_xlim(lo[0] - 1, hi[0] + 1); ax.set_ylim(lo[1] - 1.5, hi[1] + 1.5)
        etiqueta_panel(ax, "abc"[i], f"{m['nombre']} · piso 1 · sismo en {D}")
    axs[-1, 0].set_xlabel("X (m)")
    fig.colorbar(mpl.cm.ScalarMappable(norm, cmap), ax=axs[:, 0], orientation="horizontal", location="bottom",
                 label="Cortante que toma cada columna (% del cortante del piso 1)", shrink=0.6, aspect=35, pad=0.02)
    return fig


# =====================================================================================
# 6. TABLA DE DIFERENCIAS PORCENTUALES (2N → 3N)
# =====================================================================================
def tabla_diferencias(R):
    A, B = R["modelos"]["2N"], R["modelos"]["3N"]; filas = []
    if A.get("modal") is not None and B.get("modal") is not None:
        for i in range(min(6, len(A["modal"]), len(B["modal"]))):
            a, b = A["modal"]["T (s)"].iloc[i], B["modal"]["T (s)"].iloc[i]
            filas.append(("Periodo", f"Modo {i+1}", "s", a, b))
    for D in "XY":
        if A.get("derivas") is not None:
            for i in range(min(len(A["derivas"]), len(B["derivas"]))):
                filas.append((f"Deriva inelástica {D}", f"Piso {i+1}", "–", A["derivas"][f"Δ inelástica {D}"].iloc[i],
                              B["derivas"][f"Δ inelástica {D}"].iloc[i]))
            filas.append((f"Deriva inelástica {D}", "Máxima", "–", A["derivas"][f"Δ inelástica {D}"].max(),
                          B["derivas"][f"Δ inelástica {D}"].max()))
        if A.get("pisos") is not None:
            for i in range(min(len(A["pisos"]), len(B["pisos"]))):
                filas.append((f"Rigidez K{D}", f"Piso {i+1}", u_rigidez(), fuerza(A["pisos"][f"K{D} (tf/m)"].iloc[i]),
                              fuerza(B["pisos"][f"K{D} (tf/m)"].iloc[i])))
            filas.append((f"Cortante basal estático {D}", "Base", u_fuerza(), fuerza(A["pisos"][f"V est {D} (tf)"].iloc[0]),
                          fuerza(B["pisos"][f"V est {D} (tf)"].iloc[0])))
    if A.get("pisos") is not None:
        filas.append(("Peso sísmico", "Total", u_fuerza(), fuerza(A["pisos"]["Peso P (tf)"].sum()), fuerza(B["pisos"]["Peso P (tf)"].sum())))
    t = pd.DataFrame(filas, columns=["Magnitud", "Nivel / modo", "Unidad", "2 niveles", "3 niveles"])
    t["Diferencia (%)"] = 100 * (t["3 niveles"] / t["2 niveles"] - 1)
    return t



# =====================================================================================
# 8. FICHA DE REVISIÓN EDITORIAL (qué representa cada figura y qué se cuidó)
# =====================================================================================
AUDITORIA = [
 ("espectro_E030", "Espectro de diseño E.030 y periodos de los modos 1–3", "Ramas C(T), TP, TL, parámetros Z U S R",
  "Marcadores de modos superpuestos (T muy próximos)", "Recuadro de detalle por modelo con la misma abscisa T; TP/TL rotulados; parámetros en el gráfico",
  "Curva calculada con los parámetros documentados; T leídos del Excel"),
 ("modelo_3D_2N_3N", "Geometría de pórticos de ambos modelos", "Columnas, vigas (incl. curva), empotramientos",
  "Altura exagerada ×1.2 en la versión previa", "Escala real X:Y:Z; mismos límites en (a) y (b); simbología columna/viga/apoyo",
  "Nudos y elementos del modelo OpenSees, sin modificar"),
 ("modos_vibracion_3D", "Modos 1–3 de ambos modelos", "Deformada y estructura sin deformar, T, tipo y % de masa",
  "Amplificación no declarada", "Factor visual común y declarado en la figura; mismos límites", "Formas modales del análisis; solo cambia el tamaño dibujado"),
 ("periodos_masa_participativa", "Periodos y masa participativa", "T por modo, ΔT %, UX/UY/RZ",
  "Leyenda de componentes ambigua", "Rótulo 2N/3N bajo cada barra; tramas + tono por componente", "Valores del Excel (verificados)"),
 ("MAC_2N_3N", "Correlación de formas modales 2N–3N", "Matriz MAC 3×3", "Título incorrecto", "Criterio de aseguramiento modal; valores en cada celda", "MAC calculado"),
 ("formas_modales_altura", "Forma modal por nivel (CM)", "ux, uy, r·θz normalizados", "—", "Tipo de línea = componente, color/marcador = modelo",
  "Normalización a máx. = 1 declarada en el eje; base = 0 por empotramiento"),
 ("derivas_comparacion_2N_3N", "Deriva inelástica por entrepiso X e Y", "Δi/hi, límite E.030, máximos",
  "Curva suavizada (Pchip) en la versión previa; rótulos superpuestos", "Solo valores calculados unidos por rectas; máximos en negrita sin cruces; misma escala en X e Y",
  "Valores idénticos al Excel (verificado)"),
 ("derivas_2N", "Deriva inelástica, 2 niveles", "Ídem", "—", "Misma escala horizontal que la comparación", "Ídem"),
 ("derivas_3N", "Deriva inelástica, 3 niveles", "Ídem", "—", "Misma escala horizontal que la comparación", "Ídem"),
 ("rigidez_lateral_entrepiso", "Rigidez de entrepiso y regularidad", "K por piso, ΔK %, Ki/Ki+1, límite 0.70",
  "Barras desplazadas 0.5 m (previa); símbolos de Ki/Ki+1 superpuestos", "Barras agrupadas por piso; series de Ki/Ki+1 separadas en el eje categórico y rotuladas",
  "K del Excel; conversión tf→kN declarada"),
 ("centro_masa_rigidez", "CM y CR por piso", "Planta, columnas, CM, CR, excentricidad",
  "Columnas dibujadas como cuadrados ficticios (previa); rótulos superpuestos", "Columnas como marcas de posición; detalle ampliado; flecha CM→CR en la leyenda",
  "Coordenadas del Excel"),
 ("cortantes_entrepiso", "Cortante de entrepiso estático y dinámico", "V por nivel (escalones), V basal", "—",
  "Escalón = cortante constante en el entrepiso; dinámico declarado «sin escalar»", "Valores del Excel"),
 ("irregularidad_torsional", "Δmáx/Δprom por piso", "Relación, límite 1.30", "Rótulos sobre líneas", "Rótulos a lados opuestos; eje desde 1.0 (mínimo teórico)",
  "Valores del Excel (verificados)"),
 ("reparto_cortante_columnas_X", "% del cortante del piso 1 por columna, sismo X", "Planta, escala de color común", "Barra de color sobre el título",
  "Barra horizontal inferior; misma escala para 2N y 3N", "Valores del Excel"),
 ("reparto_cortante_columnas_Y", "Ídem, sismo Y", "Ídem", "Ídem", "Ídem", "Ídem"),
]


def tabla_auditoria():
    return pd.DataFrame(AUDITORIA, columns=["Figura", "Qué representa", "Elementos técnicos", "Problema detectado",
                                            "Mejora aplicada", "Integridad de los datos"])


# =====================================================================================
# 7. GENERAR TODO
# =====================================================================================
CATALOGO = [  # (función, nombre de archivo, descripción)
    (fig_espectro, "espectro_E030", "Espectro de pseudoaceleraciones E.030 con los periodos de ambos modelos"),
    (fig_modelo_3d, "modelo_3D_2N_3N", "Modelo estructural 3D en OpenSees: (a) 2 niveles, (b) 3 niveles"),
    (fig_modos_3d, "modos_vibracion_3D", "Tres primeros modos de vibración de ambos modelos"),
    (fig_periodos, "periodos_masa_participativa", "(a) Periodos naturales, (b) masa participativa"),
    (fig_mac, "MAC_2N_3N", "Matriz MAC entre los modos del modelo de 2 y 3 niveles"),
    (fig_formas_altura, "formas_modales_altura", "Formas modales en altura (modos 1 a 3)"),
    (fig_derivas, "derivas_comparacion_2N_3N", "Derivas inelásticas en X e Y, 2 vs 3 niveles"),
    (lambda R: fig_derivas(R, ("2N",)), "derivas_2N", "Derivas inelásticas en X e Y, 2 niveles"),
    (lambda R: fig_derivas(R, ("3N",)), "derivas_3N", "Derivas inelásticas en X e Y, 3 niveles"),
    (fig_rigidez, "rigidez_lateral_entrepiso", "Rigidez lateral de entrepiso y regularidad Ki/Ki+1"),
    (fig_cm_cr, "centro_masa_rigidez", "Centros de masa y de rigidez por piso"),
    (fig_cortantes, "cortantes_entrepiso", "Cortantes de entrepiso estático y dinámico"),
    (fig_torsion, "irregularidad_torsional", "Relación Δmáx/Δprom por piso"),
    (lambda R: fig_reparto_columnas(R, "X"), "reparto_cortante_columnas_X", "Reparto del cortante entre columnas, sismo X"),
    (lambda R: fig_reparto_columnas(R, "Y"), "reparto_cortante_columnas_Y", "Reparto del cortante entre columnas, sismo Y"),
]


def generar_todas(R, carpeta="figuras_tesis", mostrar=False, protegidos=()):
    estilo_tesis()
    ex = Exportador(carpeta, protegidos=protegidos); omitidas = []
    for fn, nombre, desc in CATALOGO:
        fig = fn(R)
        if fig is None:
            omitidas.append(nombre); continue
        ex.guardar(fig, nombre, desc)
        plt.show() if mostrar else plt.close(fig)
    idx = ex.indice()
    tabla_diferencias(R).to_csv(os.path.join(carpeta, "diferencias_2N_3N.csv"), index=False, encoding="utf-8-sig")
    revisar_datos(R).to_csv(os.path.join(carpeta, "revision_datos.csv"), index=False, encoding="utf-8-sig")
    tabla_auditoria().to_csv(os.path.join(carpeta, "auditoria_figuras.csv"), index=False, encoding="utf-8-sig")
    return idx, omitidas
