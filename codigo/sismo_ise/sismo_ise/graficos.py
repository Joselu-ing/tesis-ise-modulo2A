# -*- coding: utf-8 -*-
"""graficos.py — Figuras del modelo y del análisis E.030 (modelo 3D, modos, planta CM/CR, espectro, derivas, objetivo a)."""
import math
import numpy as np
import matplotlib.pyplot as plt
from .e030 import Sa, g, tabla_modal, matriz_MAC, reparto_cortante

# ------------------------------------------------------------------ 10. Gráficos (estilo del modelo 3D)
COL_COL, COL_VIGA, COL_APOYO = "#1f3fd6", "#3a3a3a", "#c400c4"

def _ajustar(fig):
    """tight_layout solo si la figura no usa ya otro motor de diseño (p. ej. la plantilla de figuras_tesis)."""
    if fig.get_layout_engine() is None:
        fig.tight_layout()

def _lineas(M, desp=None, esc=0.0):
    segs = []
    for e, a, b, tp in M["elem"]:
        pa, pb = np.array(M["xyz"][a]), np.array(M["xyz"][b])
        if desp is not None:
            pa = pa + esc * np.r_[desp.get(a, (0, 0)), 0]; pb = pb + esc * np.r_[desp.get(b, (0, 0)), 0]
        segs.append((pa, pb, tp))
    return segs

def fig_modelo_3d(M, titulo=None, ax=None):
    if ax is None:
        fig = plt.figure(figsize=(7, 6)); ax = fig.add_subplot(projection="3d")
    for pa, pb, tp in _lineas(M):
        ax.plot(*zip(pa, pb), color=COL_COL if tp == "COL" else COL_VIGA, lw=1.8 if tp == "COL" else 1.1)
    ap = np.array([M["xyz"][n] for n in M["apoyos"]])
    ax.scatter(ap[:, 0], ap[:, 1], ap[:, 2], marker="s", s=40, color=COL_APOYO, depthshade=False)
    cm = np.array([[*c, z] for c, z in zip(M["CM"], M["z"])])
    ax.scatter(cm[:, 0], cm[:, 1], cm[:, 2], color="#eb6834", s=30, depthshade=False, label="CM")
    ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)"); ax.set_zlabel("Z (m)")
    ax.set_box_aspect((M["Lx"], M["Ly"] + 1e-9, max(M["z"]) * 1.2))
    ax.set_title(titulo or f"Modelo 3D — {M['nombre']}")
    return ax.figure

def fig_modos_3d(M, n=3):
    fig = plt.figure(figsize=(5 * n, 4.8))
    for k in range(n):
        ax = fig.add_subplot(1, n, k + 1, projection="3d")
        desp = {nd: M["phi_nudo"][nd][k] for nd in M["phi_nudo"]}
        amp = max(np.hypot(*v) for v in desp.values()); esc = 0.06 * max(M["Lx"], M["Ly"]) / amp
        for pa, pb, tp in _lineas(M):
            ax.plot(*zip(pa, pb), color="#cfcfcf", lw=0.6)
        for pa, pb, tp in _lineas(M, desp, esc):
            ax.plot(*zip(pa, pb), color=COL_COL if tp == "COL" else COL_VIGA, lw=1.4)
        ax.set_box_aspect((M["Lx"], M["Ly"], max(M["z"]) * 1.2)); ax.set_axis_off()
        ax.set_title(f"Modo {k+1}: T = {M['T'][k]:.3f} s\n{M['tipo'][k]}")
    fig.suptitle(f"Modos de vibración — {M['nombre']}")
    return fig

def fig_planta(M):
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for pa, pb, tp in _lineas(M):
        if tp == "VIGA" and abs(pa[2] - M["z"][0]) < 1e-6:
            ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color="#9a9a9a", lw=0.9)
    for (x, y), n in M["nudos"][0.0].items():
        ax.add_patch(plt.Rectangle((x - 0.18, y - 0.18), 0.36, 0.36, color=COL_COL))
    cols = plt.cm.Oranges(np.linspace(0.45, 0.95, len(M["pisos"])))
    for i, p in enumerate(M["pisos"]):
        (xm, ym), (xr, yr) = M["CM"][i], M["CR"][i]
        ax.plot(xm, ym, "o", color=cols[i], ms=9, mec="k", label=f"CM {p}")
        ax.plot(xr, yr, "^", color=cols[i], ms=10, mec="k", label=f"CR {p}")
        ax.annotate("", xy=(xr, yr), xytext=(xm, ym), arrowprops=dict(arrowstyle="->", color=cols[i]))
    ax.set_aspect("equal"); ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)"); ax.grid(alpha=0.3)
    ax.legend(ncol=2 * len(M["pisos"]), fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14), frameon=False)
    ax.set_title(f"Centro de masa (●) y centro de rigidez (▲) — {M['nombre']}")
    _ajustar(fig); return fig

def fig_espectro(p):
    T = np.linspace(0, 3, 301)
    fig, ax = plt.subplots(figsize=(7, 3.6))
    ax.plot(T, [Sa(t, p) / g for t in T], color=COL_COL, lw=2)
    ax.axvline(p["TP"], ls="--", color="gray"); ax.axvline(p["TL"], ls=":", color="gray")
    ax.text(p["TP"], ax.get_ylim()[1] * 0.95, " TP", color="gray"); ax.text(p["TL"], ax.get_ylim()[1] * 0.95, " TL", color="gray")
    ax.set_xlabel("Periodo T (s)"); ax.set_ylabel("Sa / g"); ax.grid(alpha=0.3)
    ax.set_title(f"Espectro E.030: Z={p['Z']}, U={p['U']}, S={p['S']}, TP={p['TP']}, TL={p['TL']}, R={p['R']}")
    return fig

def fig_comparacion(MODS, p):
    f = p["fac_deriva"] * p["R"]; colores = ["#1f3fd6", "#eb6834", "#1baf7a"]
    fig, axs = plt.subplots(1, 4, figsize=(16, 4.2), sharey=True)
    for c, M in zip(colores, MODS):
        z = [0] + M["z"]
        for j, d in enumerate((0, 1)):
            v = [0] + list(1000 * f * np.array(M["din"][d]["deriva"]))
            axs[j].step(v, z, where="post", color=c, lw=2, label=M["nombre"])
            for vi, zi, zj in zip(v[1:], z[:-1], z[1:]): axs[j].text(vi, (zi + zj) / 2, f" {vi:.2f}", color=c, fontsize=8)
            axs[2 + j].barh(np.array(M["z"]) - (0.5 if c == colores[0] else 0), M["K"][d] / 1000, height=0.45, color=c,
                            label=M["nombre"])
    for j, D in enumerate("XY"):
        axs[j].axvline(1000 * p["lim_deriva"], color="r", ls="--"); axs[j].set_title(f"Deriva inelástica {D} (‰)")
        axs[2 + j].set_title(f"Rigidez lateral K{D} (×10³ tf/m)")
    axs[0].set_ylabel("Altura (m)"); axs[0].legend()
    for a in axs: a.grid(alpha=0.3)
    return fig


def fig_objetivo_a(A, B):
    """Figura resumen: periodos, MAC, formas modales en altura y rigidez de entrepiso."""
    colA, colB = "#1f3fd6", "#eb6834"
    fig = plt.figure(figsize=(16, 9)); gs = fig.add_gridspec(2, 4)
    ax = fig.add_subplot(gs[0, :2]); n = 6; x = np.arange(n)
    ax.bar(x - 0.2, A["T"][:n], 0.4, color=colA, label=A["nombre"]); ax.bar(x + 0.2, B["T"][:n], 0.4, color=colB, label=B["nombre"])
    for i in range(n):
        ax.text(x[i] + 0.2, B["T"][i], f"+{100*(B['T'][i]/A['T'][i]-1):.0f}%", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels([f"Modo {i+1}" for i in x]); ax.set_ylabel("T (s)"); ax.legend(); ax.set_title("(a) Periodos naturales")
    ax = fig.add_subplot(gs[0, 2]); mac = matriz_MAC(A, B, 3)
    im = ax.imshow(mac, cmap="Blues", vmin=0, vmax=1)
    for (i, j), v in np.ndenumerate(mac): ax.text(j, i, f"{v:.2f}", ha="center", va="center", color="w" if v > 0.6 else "k")
    ax.set_xticks(range(3)); ax.set_yticks(range(3)); ax.set_xticklabels([1, 2, 3]); ax.set_yticklabels([1, 2, 3])
    ax.set_xlabel(f"Modos {B['nombre']}"); ax.set_ylabel(f"Modos {A['nombre']}"); ax.set_title("(b) MAC")
    ax = fig.add_subplot(gs[0, 3])
    for M, c in ((A, colA), (B, colB)):
        Mr = M["Mr"][:3] * 100; bottom = np.zeros(3)
        for j, (lab, hatch) in enumerate((("UX", ""), ("UY", "//"), ("RZ", ".."))):
            ax.bar(np.arange(3) + (0.2 if c == colB else -0.2), Mr[:, j], 0.38, bottom=bottom, color=c, alpha=[1, 0.65, 0.35][j],
                   hatch=hatch, edgecolor="w", label=f"{M['nombre']} {lab}"); bottom += Mr[:, j]
    ax.set_xticks(range(3)); ax.set_xticklabels(["Modo 1", "Modo 2", "Modo 3"]); ax.set_ylabel("%")
    ax.legend(fontsize=6, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.08), frameon=False)
    ax.set_title("(c) Masa participativa")
    r = math.sqrt((A["Lx"] ** 2 + A["Ly"] ** 2) / 12)
    for k in range(3):
        ax = fig.add_subplot(gs[1, k])
        for M, c in ((A, colA), (B, colB)):
            v = M["phi"][:, k].reshape(-1, 3); z = [0] + M["z"]
            comp = {"UX": v[:, 0], "UY": v[:, 1], "r·θ": r * v[:, 2]}; a = max(np.abs(np.r_[*comp.values()]).max(), 1e-12)
            sg = np.sign(max((c_[-1] for c_ in comp.values()), key=abs)) or 1
            for (lab, val), ls in zip(comp.items(), ("-", "--", ":")):
                ax.plot(sg * np.r_[0, val] / a, z, ls, color=c, marker="o", ms=3, label=f"{M['nombre']} {lab}")
        ax.axvline(0, color="k", lw=0.6); ax.set_xlim(-1.1, 1.1); ax.set_title(f"({'def'[k]}) Forma modal {k+1}")
        ax.set_xlabel("Amplitud normalizada"); ax.set_ylabel("z (m)") if k == 0 else None
        if k == 0: ax.legend(fontsize=6)
    ax = fig.add_subplot(gs[1, 3])
    for M, c, dz in ((A, colA, -0.3), (B, colB, 0.3)):
        ax.barh(np.array(M["z"]) + dz, M["K"][0] / 1000, 0.55, color=c, label=f"{M['nombre']} X")
        ax.plot(M["K"][1] / 1000, np.array(M["z"]) + dz, "k^", ms=6)
    ax.set_xlabel("K de entrepiso (×10³ tf/m)  [barra X · ▲ Y]"); ax.set_ylabel("z (m)"); ax.legend(fontsize=7); ax.set_title("(g) Rigidez lateral")
    _ajustar(fig); return fig

def fig_reparto_cortante(M, d=0, piso=0):
    t = reparto_cortante(M, d, piso)
    fig, ax = plt.subplots(figsize=(8, 4))
    for pa, pb, tp in _lineas(M):
        if tp == "VIGA" and abs(pa[2] - M["z"][piso]) < 1e-6: ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color="#bbbbbb", lw=0.8)
    sc = ax.scatter(t["X (m)"], t["Y (m)"], s=t["% del piso"] * 35, c=t["% del piso"], cmap="Blues", edgecolors="k")
    for _, rr in t.iterrows(): ax.text(rr["X (m)"], rr["Y (m)"] + 0.6, f"{rr['% del piso']:.1f}%", ha="center", fontsize=7)
    plt.colorbar(sc, label="% del cortante del piso"); ax.set_aspect("equal"); ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)")
    ax.set_title(f"Cortante que toma cada columna (% del piso)\n{M['nombre']} · piso {piso+1} · sismo en {'XY'[d]}")
    _ajustar(fig); return fig


# ------------------------------------------------------------------ 11. Gráficos interactivos (Plotly)
def interactivo_modos(M, n=6):
    """Modelo 3D interactivo: elige el modo en el menú y gira/haz zoom con el ratón."""
    import plotly.graph_objects as go
    def coords(desp=None, esc=0):
        X, Y, Z = [], [], []
        for pa, pb, tp in _lineas(M, desp, esc):
            X += [pa[0], pb[0], None]; Y += [pa[1], pb[1], None]; Z += [pa[2], pb[2], None]
        return X, Y, Z
    X0, Y0, Z0 = coords()
    fig = go.Figure([go.Scatter3d(x=X0, y=Y0, z=Z0, mode="lines", line=dict(color="#cccccc", width=2), name="Sin deformar", hoverinfo="skip")])
    vis = []
    for k in range(min(n, len(M["T"]))):
        desp = {nd: M["phi_nudo"][nd][k] for nd in M["phi_nudo"]}
        esc = 0.06 * max(M["Lx"], M["Ly"]) / max(np.hypot(*v) for v in desp.values())
        X, Y, Z = coords(desp, esc)
        fig.add_trace(go.Scatter3d(x=X, y=Y, z=Z, mode="lines", line=dict(color="#1f3fd6", width=4), visible=(k == 0),
                                   name=f"Modo {k+1}"))
    ap = np.array([M["xyz"][a] for a in M["apoyos"]])
    fig.add_trace(go.Scatter3d(x=ap[:, 0], y=ap[:, 1], z=ap[:, 2], mode="markers", marker=dict(symbol="square", size=4, color="#c400c4"),
                               name="Apoyos"))
    nk = min(n, len(M["T"]))
    botones = [dict(label=f"Modo {k+1}: T={M['T'][k]:.3f} s ({M['tipo'][k]})", method="update",
                    args=[{"visible": [True] + [j == k for j in range(nk)] + [True]}]) for k in range(nk)]
    fig.update_layout(updatemenus=[dict(buttons=botones, x=0, y=1.08, xanchor="left")], height=600,
                      title=f"{M['nombre']} — modos de vibración (OpenSees)",
                      scene=dict(aspectmode="data", xaxis_title="X (m)", yaxis_title="Y (m)", zaxis_title="Z (m)"))
    return fig

def interactivo_derivas(MODS, p):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    f = p["fac_deriva"] * p["R"]; cols = ["#1f3fd6", "#eb6834", "#1baf7a"]
    fig = make_subplots(1, 2, shared_yaxes=True, subplot_titles=("Dirección X", "Dirección Y"))
    for c, M in zip(cols, MODS):
        for j in (0, 1):
            v = 1000 * f * np.array(M["din"][j]["deriva"])
            z = [0] + M["z"]; xs, ys = [], []
            for i, vi in enumerate(v): xs += [vi, vi]; ys += [z[i], z[i + 1]]
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines+markers", line=dict(color=c, width=3),
                                     name=M["nombre"], showlegend=(j == 0),
                                     hovertemplate="z = %{y:.1f} m<br>deriva = %{x:.2f} ‰<extra>" + M["nombre"] + "</extra>"), 1, j + 1)
        for j in (1, 2):
            fig.add_vline(x=1000 * p["lim_deriva"], line=dict(color="red", dash="dash"), row=1, col=j)
    fig.update_xaxes(title="Deriva inelástica (‰)"); fig.update_yaxes(title="Altura (m)", col=1)
    fig.update_layout(height=480, title=f"Derivas inelásticas ({p['fac_deriva']}·R = {f:g})")
    return fig


# ------------------------------------------------------------------ 12. Derivas (formato de tesis: deriva vs piso)
def fig_deriva_estilo(MODS, p, d, comparar=True):
    """Deriva inelástica vs piso (valores calculados unidos con segmentos rectos), límite E.030 y valor máximo (como en las tesis)."""
    D = "XY"[d]; f = p["fac_deriva"] * p["R"]; cols = ["#3b6fc4", "#e0702a", "#2e9e6b"]
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    nmax = max(len(M["pisos"]) for M in MODS); xmax = p["lim_deriva"]
    for i, M in enumerate(MODS):
        y = np.arange(len(M["pisos"]) + 1); x = np.r_[0, f * np.array(M["din"][d]["deriva"])]
        ax.plot(x, y, "-", color=cols[i], lw=1.6)          # segmentos rectos entre valores calculados (sin interpolar)
        ax.plot(x, y, "o", color=cols[i], ms=6)
        ax.plot([], [], "-o", color=cols[i], ms=5, label=f"Deriva {M['nombre']}" if len(MODS) > 1 else "Deriva")
        k = int(np.argmax(x)); xmax = max(xmax, x.max())
        ax.annotate(f"{x[k]:.4f}", (x[k], y[k]), xytext=(8, 4 + 12 * i), textcoords="offset points",
                    fontsize=11, fontweight="bold", color=cols[i] if len(MODS) > 1 else "black")
    ax.axvline(p["lim_deriva"], color="red", ls=(0, (5, 3)), lw=1.8, label=f"Límite E.030 ({p['lim_deriva']:g})")
    ax.set_xlim(0, xmax * 1.35); ax.set_ylim(0, nmax + 0.1); ax.set_yticks(range(nmax + 1))
    ax.set_xlabel("Derivas (Δi)", fontsize=11, family="serif"); ax.set_ylabel("Pisos", fontsize=11, family="serif")
    ax.set_title(f'DERIVA INELÁSTICA EN "{D}"', fontsize=12, family="serif")
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=True, edgecolor="#3b6fc4", fontsize=9)
    _ajustar(fig); return fig

