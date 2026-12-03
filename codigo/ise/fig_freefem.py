# -*- coding: utf-8 -*-
"""Figuras del modelado afinado con FreeFEM (2D adaptativo en frecuencia y 3D de las 16 zapatas)."""
import os, sys, json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.patches import Rectangle
AQ = os.path.dirname(os.path.abspath(__file__)); FF = os.path.join(AQ, "freefem"); sys.path.insert(0, FF)
import ise_teoria as TE, ise_continuo as C, ise_dinamico as D
import post_estatico2d as PE2, post_dinamico2d as PD2
COL = TE.COL; S = C.SUELO_C; PP = C.props(S); FILAS = C.filas_zapatas("Y")
CF = ["#2a78d6", "#1baf7a", "#eda100"]

def leer_msh2d(ruta):
    L = open(ruta).read().split(); nv, nt, nbe = int(L[0]), int(L[1]), int(L[2]); p = 3
    V = np.array(L[p:p + 3 * nv], float).reshape(nv, 3); p += 3 * nv
    T = np.array(L[p:p + 4 * nt], int).reshape(nt, 4); p += 4 * nt
    B = np.array(L[p:p + 3 * nbe], int).reshape(nbe, 3)
    return V[:, 0], V[:, 1], T[:, :3] - 1, B

def zapatas_2d(ax, color="#2b2b28"):
    for f in FILAS:
        ax.add_patch(Rectangle((f["s"] - f["B"] / 2, -S["Df"]), f["B"], S["hz"], fc="#bdbdb6", ec=color, lw=0.8, zorder=5))
        ax.plot([f["s"], f["s"]], [-S["Df"] + S["hz"], 0.0], color=color, lw=2.2, zorder=5)

# ------------------------------------------------------------------ 1. malla adaptativa 2D
def fig_malla():
    x, y, T, B = leer_msh2d(os.path.join(FF, "din_per_malla.msh")); tri = mtri.Triangulation(x, y, T)
    xo, yo, To, _ = leer_msh2d(os.path.join(FF, "estatico2d_final.msh"))
    fig = plt.figure(figsize=(14, 8.6)); gsp = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.25, wspace=0.12)
    axs = [fig.add_subplot(gsp[0, :]), fig.add_subplot(gsp[1, 0]), fig.add_subplot(gsp[1, 1])]
    ax = axs[0]; ax.triplot(tri, lw=0.15, color="#6b6b66"); zapatas_2d(ax); ax.set_aspect("equal")
    ax.set_xlim(x.min(), x.max()); ax.set_ylim(-31, 1); ax.set_xlabel("coordenada Y (m)"); ax.set_ylabel("elevación (m)")
    ax.set_title(f"(a) Malla adaptativa del análisis dinámico: {len(x):,} nudos, {len(T):,} triángulos P2".replace(",", " "), fontsize=9.5, loc="left")
    ax.grid(False)
    ax = axs[1]; ax.triplot(tri, lw=0.25, color="#6b6b66"); zapatas_2d(ax); ax.set_aspect("equal")
    ax.set_xlim(0.5, 13.7); ax.set_ylim(-8, 0.6); ax.set_title("(b) Detalle: refinamiento en los bordes de las zapatas", fontsize=9.5, loc="left"); ax.grid(False)
    ax.set_xlabel("coordenada Y (m)")
    ax = axs[2]; t2 = mtri.Triangulation(xo, yo, To[:, :3] - 0 if To.max() < len(xo) else To[:, :3])
    ax.triplot(mtri.Triangulation(xo, yo, To), lw=0.12, color="#6b6b66"); zapatas_2d(ax); ax.set_aspect("equal")
    ax.set_xlim(2.0, 4.0); ax.set_ylim(-3.1, -1.5); ax.grid(False)
    ax.set_title(f"(c) Malla estática final ({len(xo):,} nudos): borde de la fila 1".replace(",", " "), fontsize=9.5, loc="left")
    ax.set_xlabel("coordenada Y (m)")
    guardar(fig, "fig_ff_malla_2d")

# ------------------------------------------------------------------ 2. campos de onda
def fig_campos():
    x, y, T, B = leer_msh2d(os.path.join(FF, "din_per_malla.msh")); tri = mtri.Triangulation(x, y, T)
    fr = [1.5, 2.0, 5.0]
    fig, axs = plt.subplots(3, 1, figsize=(13, 11.5))
    d = PD2.leer("din_per")
    # (a) campo cinemático total a 2.0 Hz: fase del máximo desplazamiento de superficie
    A = np.loadtxt(os.path.join(FF, "din_per_campo_1.txt")); i2 = int(np.argmin(abs(d["f"] - 2.0)))
    uff = d["uff"][i2]; esc = 0.01 / abs(uff)                     # campo libre de superficie = 1 cm
    ph = -np.angle(uff); rot = np.exp(1j * ph)
    ux = (A[:, 0] + 1j * A[:, 1]) * rot * esc; uz = (A[:, 2] + 1j * A[:, 3]) * rot * esc; gx = (A[:, 4] + 1j * A[:, 5]) * rot * esc
    # campo dispersado = total - campo libre (columna lejana interpolada en profundidad)
    col = abs(x - (x.min() + 15)) < 1.5; o = np.argsort(y[col]); yc = y[col][o]
    def ff(v): return np.interp(y, yc, v[col][o].real) + 1j * np.interp(y, yc, v[col][o].imag)
    us, ws = ux - ff(ux), uz - ff(uz); u0 = abs(ff(ux)[np.argmax(y)])
    mag = np.sqrt(abs(us) ** 2 + abs(ws) ** 2) / u0 * 100
    ax = axs[0]; m = ax.tripcolor(tri, mag, cmap="magma_r", shading="gouraud", vmin=0, vmax=np.percentile(mag[(abs(x - 7) < 12) & (y > -12)], 99.5))
    zapatas_2d(ax); ax.set_aspect("equal"); ax.set_xlim(-30, 42); ax.set_ylim(-31, 2); ax.grid(False)
    cb = fig.colorbar(m, ax=ax, shrink=0.85, pad=0.01); cb.set_label("|u − u_campo libre| / u_sup (%)")
    ax.set_title("(a) Interacción cinemática a 2.0 Hz (onda SV vertical): campo dispersado por las excavaciones y zapatas rígidas sin masa",
                 fontsize=9.5, loc="left")
    ax.set_ylabel("elevación (m)")
    # (b) modo de giro de la fila 1 a 5 Hz: campo radiado (Re w)
    A5 = np.loadtxt(os.path.join(FF, "din_per_campo_2.txt"))
    w5 = A5[:, 8] + 1j * A5[:, 9]; u5 = A5[:, 6] + 1j * A5[:, 7]
    mag = np.sqrt(abs(u5) ** 2 + abs(w5) ** 2)
    vis = (x > -30) & (x < 42) & ((abs(x - FILAS[0]["s"]) > 3) | (y < -6)); vw = np.percentile(abs(w5.real[vis]), 99)
    ax = axs[1]; m = ax.tripcolor(tri, w5.real, cmap="PuOr_r", shading="gouraud", vmin=-vw, vmax=vw)
    zapatas_2d(ax); ax.set_aspect("equal"); ax.set_xlim(-30, 42); ax.set_ylim(-31, 2); ax.grid(False)
    cb = fig.colorbar(m, ax=ax, shrink=0.85, pad=0.01); cb.set_label("Re(w) / θ zapata (m/rad)")
    ax.set_title("(b) Impedancia de giro de la fila 1 a 5 Hz: ondas radiadas por la zapata (desplazamiento vertical, giro unitario)", fontsize=9.5, loc="left")
    ax.set_ylabel("elevación (m)")
    # (c) modo vertical de la fila 1 a 5 Hz
    wv = A5[:, 14] + 1j * A5[:, 15]
    vv = np.percentile(abs(wv.real[vis]), 99)
    ax = axs[2]; m = ax.tripcolor(tri, wv.real, cmap="PuOr_r", shading="gouraud", vmin=-vv, vmax=vv)
    zapatas_2d(ax); ax.set_aspect("equal"); ax.set_xlim(-30, 42); ax.set_ylim(-31, 2); ax.grid(False)
    cb = fig.colorbar(m, ax=ax, shrink=0.85, pad=0.01); cb.set_label("Re(w) / w zapata")
    ax.set_title("(c) Impedancia vertical de la fila 1 a 5 Hz: ondas P y de Rayleigh hacia el estrato y la roca (filas 2 y 3 fijas)", fontsize=9.5, loc="left")
    ax.set_xlabel("coordenada Y (m)"); ax.set_ylabel("elevación (m)")
    fig.tight_layout(); guardar(fig, "fig_ff_campos_2d")

# ------------------------------------------------------------------ 3. convergencia, impedancias y cinemática 2D
def fig_impedancias():
    cal = json.load(open(os.path.join(AQ, "ise_calibracion_Y.json"))); t = cal["t_eq"]
    fig, axs = plt.subplots(2, 2, figsize=(13, 9))
    ax = axs[0, 0]; conv = PE2.leer(); fin = PE2.derivadas(conv[-1][3])
    nd = [c[2] for c in conv]
    for key, mk, lab in (("kv", "o", "vertical"), ("kh", "s", "horizontal"), ("kr", "^", "giro")):
        v = np.array([PE2.derivadas(c[3])[key]["ind"][0] for c in conv]) / fin[key]["ind"][0]
        ax.semilogx(nd, v, marker=mk, ms=5, label=f"FreeFEM P2 adaptativo, {lab}")
        ose = cal["filas"][0][key + "_fe"] / t / fin[key]["ind"][0]
        ax.axhline(ose, ls=":", lw=1.1, color=ax.lines[-1].get_color())
        ax.text(1.05e4, ose + 0.002, f"malla OpenSees (h = 0.25 m), {lab}: {100*(ose-1):+.0f} %", fontsize=7.5, va="bottom", color=ax.lines[-1].get_color())
    ax.set_xlim(1e4, 1.2e6); ax.set_xlabel("grados de libertad"); ax.set_ylabel("rigidez / valor convergido")
    ax.set_title("(a) Convergencia de la rigidez estática de la fila 1 (t = 1 m)", fontsize=9.5, loc="left"); ax.legend(fontsize=7.5, loc="center right")
    dp, dl = PD2.leer("din_per"), PD2.leer("din_lys"); rp, rl = PD2.rigideces(dp), PD2.rigideces(dl); f = dp["f"]
    ax = axs[0, 1]
    for key, c, lab in (("kh", CF[0], "horizontal"), ("kv", CF[1], "vertical"), ("kr", CF[2], "giro")):
        k0 = fin[key]["ind"][0]
        ax.plot(f, rl[key]["ind"][:, 0].real / k0, color=c, label=f"{lab}, bordes absorbentes")
        ax.plot(f, rp[key]["ind"][:, 0].real / k0, color=c, ls=":", lw=1.2, label=f"{lab}, bordes periódicos")
    for fs, lab in ((1 / 0.482, "2N"), (1 / 0.590, "3N")): ax.axvline(fs, color=COL["gris"], lw=0.6, ls="--"); ax.text(fs, 0.05, lab, fontsize=7, ha="center")
    ax.axvline(PP["Vs"] / (4 * S["H"]), color=COL["res"], lw=0.8); ax.text(PP["Vs"] / (4 * S["H"]) + 0.1, 0.15, "f_s = Vs/4H", fontsize=7, color=COL["res"])
    ax.set_ylim(0, 2.4); ax.set_xlim(0, 10); ax.set_xlabel("frecuencia (Hz)"); ax.set_ylabel("Re(k̃) / k estática")
    ax.set_title("(b) Rigidez dinámica de la fila 1 (deformación plana)", fontsize=9.5, loc="left"); ax.legend(fontsize=7, ncol=2, loc="upper left")
    ax = axs[1, 0]
    for key, c, lab, bk in (("kh", CF[0], "horizontal", "beta_h"), ("kv", CF[1], "vertical", "beta_v"), ("kr", CF[2], "giro", "beta_r")):
        k = rl[key]["ind"][:, 0]; ax.plot(f, k.imag / (2 * abs(k.real)), color=c, label=f"FreeFEM 2D, {lab}")
        nist = [D.radiacion_zapata(1.9, 1.6, "Y", fi)[bk] + S["xi"] for fi in f]
        ax.plot(f, nist, color=c, ls="--", lw=1.1, label=f"NIST 3D (Z-1) + ξ, {lab}")
    ax.axhline(S["xi"], color=COL["gris"], lw=0.7, ls=":"); ax.text(9.8, S["xi"] + 0.01, "ξ suelo = 3 %", fontsize=7, ha="right")
    for fs in (1 / 0.482, 1 / 0.590): ax.axvline(fs, color=COL["gris"], lw=0.6, ls="--")
    ax.set_ylim(0, 0.8); ax.set_xlim(0, 10); ax.set_xlabel("frecuencia (Hz)"); ax.set_ylabel("β = Im(k̃) / 2Re(k̃)")
    ax.set_title("(c) Amortiguamiento de la cimentación: radiación 2D vs 3D", fontsize=9.5, loc="left"); ax.legend(fontsize=7, ncol=2, loc="upper right")
    ax = axs[1, 1]; cin = PD2.cinematica(dp)
    for k in range(3):
        ax.plot(f, abs(cin[:, 3 * k] / dp["uff"]), color=CF[k], label=f"FreeFEM, fila {k+1} (|u_zap / u_cl|)")
    ax.plot(f, np.maximum(np.cos(2 * np.pi * f * S["Df"] / PP["Vs"]), 0.453), color=COL["gris"], ls="--", lw=1.1, label="NIST GCR 12-917-21: cos(2πfD/Vs)")
    ax.plot(f, abs(cin[:, 2] / dp["uff"]) * FILAS[0]["B"], color=CF[0], ls=":", lw=1.1, label="fila 1, giro cinemático θB/u_cl")
    for fs in (1 / 0.482, 1 / 0.590): ax.axvline(fs, color=COL["gris"], lw=0.6, ls="--")
    ax.set_xlim(0, 10); ax.set_ylim(0, 1.15); ax.set_xlabel("frecuencia (Hz)"); ax.set_ylabel("función de transferencia")
    ax.set_title("(d) Interacción cinemática: movimiento de entrada de la cimentación (FIM/FFM)", fontsize=9.5, loc="left"); ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout(); guardar(fig, "fig_ff_impedancias_2d")

def guardar(fig, nombre):
    fig.savefig(os.path.join(AQ, nombre + ".png"), dpi=150, bbox_inches="tight"); fig.savefig(os.path.join(AQ, nombre + ".pdf"), bbox_inches="tight")
    plt.close(fig); print("ok", nombre)


# ------------------------------------------------------------------ 4. modelo 3D de las 16 zapatas
def _flex_base(k):
    """rigidez lateral en la base de la columna con giro libre y rigidez al giro (resorte a profundidad d)."""
    d = k.get("d", 0.0); return 1 / (1 / k["kh"] + d ** 2 / k["kr"]), k["kr"], k["kv"]

def fig_3d():
    import ise_freefem as F, post_estatico3d as P3, conv3d as CV, pushover2d as P2
    from scipy.interpolate import griddata
    # La figura original de cinco paneles se dividió en cuatro archivos (observación 19 del revisor)
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(15 / 2.54, 7.2 / 2.54))
    # (a) planta: desplazamiento UY a z = -Df, modo de grupo (todas las zapatas UY = 1), excavación sin relleno
    V = np.loadtxt(os.path.join(FF, "m3d/K3d_rellenoZ_h050.txt.campoY")); info = json.load(open(os.path.join(FF, "m3d/rellenoZ_h050.json")))
    ax = ax_a
    sel = abs(V[:, 2] + 1.2) < 0.45
    xi_, yi_ = np.meshgrid(np.linspace(-12, 35, 240), np.linspace(-10, 24, 180))
    zi = griddata(V[sel, :2], V[sel, 4], (xi_, yi_), method="linear")
    m = ax.contourf(xi_, yi_, zi, levels=np.linspace(0, 1, 21), cmap="viridis")
    for z in info["zap"]:
        ax.add_patch(Rectangle((z["xf"] - z["Bx"] / 2, z["yf"] - z["By"] / 2), z["Bx"], z["By"], fc="none", ec="w", lw=0.9))
    fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.22, shrink=0.9).set_label("$u_Y$ / $u_{zapata}$")
    ax.set_aspect("equal"); ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)"); ax.grid(False); ax.set_xlim(-8, 31); ax.set_ylim(-6, 20)
    ax.set_title("(a) Planta a z = −1.2 m", loc="left")
    # (b) corte vertical por X = 8.4 m
    ax = ax_b; sel = abs(V[:, 0] - 8.4) < 0.5
    yi2, zi2 = np.meshgrid(np.linspace(-12, 26, 220), np.linspace(-30, 0, 160))
    z2 = griddata(V[sel][:, [1, 2]], V[sel, 4], (yi2, zi2), method="linear")
    m = ax.contourf(yi2, zi2, z2, levels=np.linspace(0, 1, 21), cmap="viridis")
    for z in info["zap"]:
        if abs(z["xf"] - 8.4) < 0.5:
            ax.add_patch(Rectangle((z["yf"] - z["By"] / 2, -S["Df"]), z["By"], 0.6, fc="#bdbdb6", ec="w", lw=0.8))
            ax.add_patch(Rectangle((z["yp"] - 0.3, -S["Df"] + 0.6), 0.6, S["Df"] - 0.6, fc="#bdbdb6", ec="w", lw=0.8))
    ax.set_xlabel("Y (m)"); ax.set_ylabel("z (m)"); ax.grid(False)
    ax.set_title("(b) Corte por el eje C (X = 8.4 m)", loc="left")
    fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.22, shrink=0.9).set_label("$u_Y$ / $u_{zapata}$")
    guardar(fig, "fig_ff_3d_campo")
    # (c) validación: zapata aislada, convergencia vs Pais-Kausel
    fig, ax = plt.subplots(figsize=(9 / 2.54, 6.5 / 2.54)); R = CV.resultados(); g = R["gazetas"]
    for c, lab, col in ((2, "vertical", CF[1]), (1, "horizontal", CF[0]), (3, "giro (eje largo)", CF[2])):
        h = np.array(R[0.0]["h"]); Kd = np.array(R[0.0]["K"])[:, c]
        ax.plot(h, Kd / g["sup"][c], "o-", color=col, ms=4, label=f"superficial, {lab}")
        ax.plot(0, R[0.0]["Kinf"][c] / g["sup"][c], "*", color=col, ms=9)
    ax.axhline(1, color=COL["gris"], lw=0.8); ax.text(0.31, 1.005, "Pais y Kausel (1988)", fontsize=7.5, ha="right", va="bottom")
    ax.set_xlim(-0.01, 0.32); ax.set_ylim(0.95, 1.32); ax.set_xlabel("tamaño de elemento junto a la zapata h (m)"); ax.set_ylabel("K FreeFEM / K Pais-Kausel")
    ax.legend(); guardar(fig, "fig_ff_3d_validacion")
    # (d) rigideces en la base de la columna: lateral (giro libre), giro, vertical — media de las 16 zapatas
    fig, ax = plt.subplots(figsize=(15 / 2.54, 7.5 / 2.54)); casos = []
    gz = {p: P2.resortes_zapata(*P2.zapata_de(p), "Y") for p in C.PUNTOS}
    casos.append(("Gazetas / ASCE 41\n(resortes en z = 0)", {p: dict(kh=v["kh"], kv=v["kv"], kr=v["kr"]) for p, v in gz.items()}, COL["res"]))
    for c, lab, col in (("vacio", "FreeFEM 3D: excavación\nsin relleno (d = 0)", "#8a5cc2"), ("relleno50", "FreeFEM 3D: relleno\nG = 0.5 G (más probable)", COL["con"]),
                        ("relleno", "FreeFEM 3D: relleno\nG = G (cota superior)", "#0b6e4f")):
        casos.append((lab, F.resortes3d(c), col))
    ref = {p: _flex_base(v) for p, v in casos[0][1].items()}
    x = np.arange(3); w = 0.8 / len(casos)
    for j, (lab, kk, col) in enumerate(casos):
        r = np.array([[_flex_base(kk[p])[i] / ref[p][i] for i in range(3)] for p in C.PUNTOS]).mean(axis=0)
        ax.bar(x + (j - (len(casos) - 1) / 2) * w, r, w * 0.92, color=col, label=lab.replace("\n", " "))
        for i in range(3): ax.text(x[i] + (j - (len(casos) - 1) / 2) * w, r[i] * 1.06, f"{r[i]:.2f}", ha="center", fontsize=7.5)
    ax.set_yscale("log"); ax.set_ylim(0.05, 30)
    ax.axhline(1, color=COL["gris"], lw=0.7); ax.set_xticks(x)
    ax.set_xticklabels(["lateral en la base de la columna\n(giro libre, con el brazo del pedestal)", "giro", "vertical (vuelco)"])
    ax.set_ylabel("rigidez / Gazetas (media de 16 zapatas)"); ax.legend(fontsize=7.5, ncol=2, loc="upper left"); ax.grid(axis="x", visible=False)
    guardar(fig, "fig_ff_3d_rigidez")
    # (e) periodos
    fig, ax = plt.subplots(figsize=(15 / 2.54, 6.5 / 2.54)); P = json.load(open(os.path.join(AQ, "res_ise/ff_periodos.json"))); te = json.load(open(os.path.join(AQ, "ise_teoria.json")))["base"]
    filas = [("empotrado", "empotrado", "#a9a9a3"), ("gazetas", "Gazetas", COL["res"]), ("con", "continuo 2D", COL["emp"]),
             ("ff3d_vacio", "3D sin relleno", "#8a5cc2"), ("ff3d_relleno50", "3D relleno 0.5G", COL["con"]), ("ff3d_relleno", "3D relleno G", "#0b6e4f")]
    w = 0.13
    for j, n in enumerate((2, 3)):
        for k, (key, lab, col) in enumerate(filas):
            v = te[str(n)]["T_con"] if key == "con" else P[f"{key}_{n}N"][0]
            xx = j + (k - 2.5) * w; ax.bar(xx, v, w * 0.92, color=col, label=lab if j == 0 else None)
            ax.text(xx, v + 0.01, f"{v:.2f}", ha="center", fontsize=6.5, rotation=90, va="bottom")
    ax.set_xticks([0, 1]); ax.set_xticklabels(["2 niveles", "3 niveles"]); ax.set_ylabel("periodo fundamental T (s)"); ax.set_ylim(0, 0.95)
    ax.legend(fontsize=7, ncol=2, loc="upper left"); ax.grid(axis="x", visible=False)
    ax.set_ylim(0, 1.05)
    guardar(fig, "fig_ff_3d_periodos")

if __name__ == "__main__":
    for f in sys.argv[1:] or ["malla", "campos", "impedancias", "3d"]: globals()["fig_" + f]()
