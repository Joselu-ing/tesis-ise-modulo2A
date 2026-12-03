# -*- coding: utf-8 -*-
"""graficos_nl.py — Figuras de las etapas 2 y 3: curvas de capacidad, espectro de capacidad, rótulas, derivas y zapatas."""
import math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from . import desempeno as DS

AZUL, NARANJA, VERDE, GRIS, TINTA, SUAVE = "#2a78d6", "#d9822b", "#1baf7a", "#8a94a3", "#1f2328", "#6b7280"
ESTADO = [("Elástico", "#c9ced6"), ("Fluencia (< IO)", "#2a78d6"), ("IO – LS", "#1baf7a"), ("LS – CP", "#eda100"), ("> CP", "#d64545")]
NIVEL_CORTO = ["OI", "CD", "SV", "EE", "Inestable"]

def _estilo(ax):
    ax.grid(True, color="#e5e7eb", lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.tick_params(colors=SUAVE, labelsize=8)

def fig_curvas(casos, titulo=""):
    """casos = {etiqueta: R}. Curva de capacidad (cortante basal vs desplazamiento del techo) con su bilineal y el estado último."""
    fig, ax = plt.subplots(figsize=(6.4, 4.0)); col = [AZUL, NARANJA, VERDE, GRIS]
    for k, (lab, R) in enumerate(casos.items()):
        c = R["curva"]; b = R["bil"]; iu = R["iu"]; cl = col[k % 4]
        ax.plot(100 * c[:, 0], c[:, 1], color=cl, lw=2, label=lab)
        ax.plot([0, 100 * b["dy"], 100 * b["du"]], [0, b["Vy"], c[iu, 1]], color=cl, lw=1, ls="--")
        ax.plot(100 * c[iu, 0], c[iu, 1], "o", ms=6, mfc="white", mec=cl, mew=1.6)
    ax.set_xlabel("Desplazamiento del techo (cm)", color=TINTA, fontsize=9); ax.set_ylabel("Cortante basal (tf)", color=TINTA, fontsize=9)
    ax.set_xlim(0); ax.set_ylim(0); _estilo(ax)
    h, l = ax.get_legend_handles_labels()
    h += [Line2D([], [], color=SUAVE, ls="--", lw=1), Line2D([], [], marker="o", ls="", mfc="white", mec=SUAVE)]
    l += ["Bilineal (ASCE 41-23)", "Estado último"]
    ax.legend(h, l, fontsize=8, frameon=False, loc="lower right")
    if titulo: ax.set_title(titulo, fontsize=10, color=TINTA, loc="left")
    fig.tight_layout(); return fig

def fig_adrs(R, c, E, titulo=""):
    """Espectro de capacidad (ATC-40) con la demanda elástica de cada sismo y los puntos de desempeño de los tres métodos."""
    Sd, Sa = DS.capacidad(R); fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(100 * Sd, Sa, color=TINTA, lw=2.2, label="Espectro de capacidad")
    mk = {"ATC-40": "o", "FEMA 440": "s", "ASCE 41-23": "^"}; cl = {"SE": VERDE, "DE": AZUL, "ME": NARANJA}
    for s, fac in c["SISMOS"].items():
        T, Sdd, Sad = DS.demanda_adrs(c, fac); ax.plot(100 * Sdd, Sad, color=cl[s], lw=1, ls=":")
        e = E[s]["ATC-40"]
        if e["ok"]:
            _, Sdr, Sar = DS.demanda_adrs(c, fac, e["SRA"], e["SRV"]); ax.plot(100 * Sdr, Sar, color=cl[s], lw=1.3, label=f"{DS.NOMBRE_SISMO[s]} (β = {e['beff']:.1f} %)")
        for m, e in E[s].items():
            if e["ok"]: ax.plot(100 * e["droof"] / R["PF"], np.interp(e["droof"] / R["PF"], Sd, Sa), mk[m], color=cl[s], ms=6, mec="white")
    ax.set_xlim(0, 100 * Sd[-1] * 1.4); ax.set_ylim(0, max(Sa) * 2.2)
    ax.set_xlabel("Sd, desplazamiento espectral (cm)", fontsize=9, color=TINTA); ax.set_ylabel("Sa (g)", fontsize=9, color=TINTA); _estilo(ax)
    h, l = ax.get_legend_handles_labels()
    h += [Line2D([], [], color=SUAVE, ls=":", lw=1)] + [Line2D([], [], marker=v, ls="", color=SUAVE) for v in mk.values()]
    l += ["Demanda elástica (5 %)"] + list(mk)
    ax.legend(h, l, fontsize=7.5, frameon=False, loc="upper right")
    if titulo: ax.set_title(titulo, fontsize=10, color=TINTA, loc="left")
    fig.tight_layout(); return fig

def fig_derivas(R, E, metodo="ATC-40", lim=(0.01, 0.02), titulo=""):
    fig, ax = plt.subplots(figsize=(4.4, 4.2)); z = [0.0] + [R["Z"][p] for p in R["NIV"][1:]]
    cl = {"SE": VERDE, "DE": AZUL, "ME": NARANJA}
    for s, d in E.items():
        e = d[metodo]
        if not e["ok"]: continue
        dr = np.repeat(100 * np.array(e["derivas"]), 2); zz = np.r_[[z[0]], np.repeat(z[1:-1], 2), [z[-1]]]
        ax.plot(dr, zz, color=cl[s], lw=2, label=f"{s}: {NIVEL_CORTO[e['nivel']]}")
    for v, t in zip(lim, ("1 %", "2 %")): ax.axvline(100 * v, color=GRIS, lw=0.8, ls="--"); ax.text(100 * v, z[-1], f" {t}", fontsize=7, color=SUAVE, va="top")
    ax.set_xlabel("Deriva de entrepiso (%)", fontsize=9, color=TINTA); ax.set_ylabel("Altura (m)", fontsize=9, color=TINTA)
    ax.set_xlim(0); ax.set_ylim(0, z[-1]); _estilo(ax); ax.legend(fontsize=8, frameon=False, title=metodo, title_fontsize=8)
    if titulo: ax.set_title(titulo, fontsize=10, color=TINTA, loc="left")
    fig.tight_layout(); return fig

def fig_rotulas(R, c, i, titulo=""):
    """Un panel por pórtico (y por columna aislada) con el estado de cada rótula en el paso i."""
    est, _ = DS.estados(R, i, c)
    nombres = [m for m, _ in R["marcos"]]; x0s = dict(R["marcos"])
    anchos, centros = [], []
    for m in nombres:
        xs = [p for d in R["dibujo"] if d["portico"] == m for p in (d["ni"][0], d["nj"][0])] or [x0s[m]]
        anchos.append(max(max(xs) - min(xs), 3.0) + 1.0); centros.append((max(xs) + min(xs)) / 2)
    H = R["H"]; fig, axs = plt.subplots(1, len(nombres), figsize=(min(18, 1.2 + 0.32 * sum(anchos) + 0.4 * len(nombres)), 2.0 + 0.18 * H),
                                        gridspec_kw=dict(width_ratios=anchos), squeeze=False)
    for ax, m, w, cx in zip(axs[0], nombres, anchos, centros):
        for d in R["dibujo"]:
            if d["portico"] != m: continue
            ax.plot([d["ni"][0], d["nj"][0]], [d["ni"][1], d["nj"][1]], color="#9aa3ae" if d["tipo"] != "VOLADO" else "#d5d9df", lw=1.4, zorder=1)
        for r, e in zip(R["rotulas"], est):
            if r["portico"] == m and e > 0: ax.plot(*r["pos"], "o", ms=5, color=ESTADO[e][1], mec="white", mew=0.5, zorder=3)
        ax.set_xlim(cx - w / 2, cx + w / 2); ax.set_ylim(-0.3, H + 0.3); ax.set_aspect("equal", adjustable="box"); ax.axis("off")
        ax.set_title(m, fontsize=8, color=SUAVE, y=-0.04, va="top")
    fig.legend([Line2D([], [], marker="o", ls="", color=cl) for _, cl in ESTADO[1:]], [t for t, _ in ESTADO[1:]], fontsize=7, frameon=False,
               ncol=4, loc="lower center")
    if titulo: fig.suptitle(titulo, fontsize=10, color=TINTA, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.12, 1, 0.95)); return fig

def fig_zapatas(tabla, titulo=""):
    """Relaciones demanda/capacidad por zapata (barras horizontales; > 1 no cumple)."""
    cols = [c for c in tabla.columns if c.startswith("D/C")]
    fig, ax = plt.subplots(figsize=(6.6, 0.32 * len(tabla) + 1.4)); y = np.arange(len(tabla)); h = 0.8 / len(cols)
    paleta = [AZUL, NARANJA, VERDE, "#7a5cc7", GRIS, "#c05b8a"]
    for k, cn in enumerate(cols):
        ax.barh(y + (k - (len(cols) - 1) / 2) * h, tabla[cn].values, height=h * 0.9, color=paleta[k % 6], label=cn.replace("D/C ", ""))
    ax.axvline(1.0, color="#d64545", lw=1); ax.set_yticks(y); ax.set_yticklabels([f"Zapata {p}" for p in tabla.index], fontsize=7)
    ax.invert_yaxis(); ax.set_xlabel("Demanda / capacidad", fontsize=9, color=TINTA); _estilo(ax)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    if titulo: ax.set_title(titulo, fontsize=10, color=TINTA, loc="left")
    fig.tight_layout(); return fig

def fig_planta_zapatas(datos, tabla, titulo=""):
    """Planta de cimentación: zapatas a escala, en verde si cumplen todas las verificaciones y en rojo si alguna no cumple."""
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    for p, z in datos["ZAPATAS"].items():
        if p not in tabla.index: continue
        x, y = datos["PUNTOS"][p]; ok = bool(tabla.loc[p, "Cumple"])
        ax.add_patch(plt.Rectangle((x - z["Bx"] / 2, y - z["By"] / 2), z["Bx"], z["By"], fc="#d7f0e3" if ok else "#f6d5d5",
                                   ec=VERDE if ok else "#d64545", lw=1.2))
        ax.text(x, y, p, ha="center", va="center", fontsize=8, color=TINTA)
    xs = [datos["PUNTOS"][p][0] for p in datos["ZAPATAS"]]; ys = [datos["PUNTOS"][p][1] for p in datos["ZAPATAS"]]
    ax.set_xlim(min(xs) - 2, max(xs) + 2); ax.set_ylim(min(ys) - 2, max(ys) + 2); ax.set_aspect("equal")
    ax.set_xlabel("X (m)", fontsize=9); ax.set_ylabel("Y (m)", fontsize=9); _estilo(ax)
    ax.legend([plt.Rectangle((0, 0), 1, 1, fc="#d7f0e3", ec=VERDE), plt.Rectangle((0, 0), 1, 1, fc="#f6d5d5", ec="#d64545")],
              ["Cumple", "No cumple"], fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    if titulo: ax.set_title(titulo, fontsize=10, color=TINTA, loc="left")
    fig.tight_layout(); return fig

def fig_giros(giros, titulo=""):
    """Giro de cabeceo de cada zapata frente a los límites IO, LS y CP de la ASCE 41-23 (Tabla 8-8)."""
    pts = list(giros); y = np.arange(len(pts)); fig, ax = plt.subplots(figsize=(6.4, 0.32 * len(pts) + 1.4))
    for k, p in enumerate(pts):
        g_ = giros[p]
        ax.plot([0, 1000 * g_["lim_IO"]], [k, k], color="#cfe8d6", lw=7, solid_capstyle="butt")
        ax.plot([1000 * g_["lim_IO"], 1000 * g_["lim_LS"]], [k, k], color="#f6e3b4", lw=7, solid_capstyle="butt")
        ax.plot([1000 * g_["lim_LS"], 1000 * g_["lim_CP"]], [k, k], color="#f3c4b6", lw=7, solid_capstyle="butt")
        ax.plot(1000 * g_["theta"], k, "o", color=TINTA, ms=5)
    ax.set_yticks(y); ax.set_yticklabels([f"Zapata {p}" for p in pts], fontsize=7); ax.invert_yaxis()
    ax.set_xlabel("Giro de cabeceo (mrad)", fontsize=9, color=TINTA); _estilo(ax)
    ax.legend([Line2D([], [], color=c_, lw=7) for c_ in ("#cfe8d6", "#f6e3b4", "#f3c4b6")] + [Line2D([], [], marker="o", ls="", color=TINTA)],
              ["≤ IO", "IO – LS", "LS – CP", "Giro de la zapata"], fontsize=7, frameon=False, loc="lower right")
    if titulo: ax.set_title(titulo, fontsize=10, color=TINTA, loc="left")
    fig.tight_layout(); return fig
