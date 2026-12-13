# -*- coding: utf-8 -*-
"""Gráficos y resultados de la ISE: medio continuo, bulbo de presiones, deformada del suelo durante el sismo,
interacción cinemática (FIM/FFM), interacción inercial (funciones de transferencia), historias y envolventes."""
import math, json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch
import matplotlib.colors as mcolors
import openseespy.opensees as ops
import pushover2d as P2
import ise_continuo as C
import ise_dinamico as D
import ise_teoria as TE

AQUI = os.path.dirname(os.path.abspath(__file__)); RES = D.RES
g = 9.80665
COL = TE.COL
MOD = dict(empotrado=("Base empotrada", COL["emp"], "-"), resortes=("Resortes + amortiguadores", COL["res"], "--"),
           continuo=("Medio continuo (MEF)", COL["con"], "-"))
S = C.SUELO_C; PP = C.props(S)

def cargar(c, n):
    f = os.path.join(RES, f"th_{c}_{n}N.npz")
    return dict(np.load(f, allow_pickle=True)) if os.path.exists(f) else None

def guardar(fig, nombre):
    fig.savefig(os.path.join(AQUI, nombre + ".png"), dpi=160, bbox_inches="tight")
    fig.savefig(os.path.join(AQUI, nombre + ".pdf"), bbox_inches="tight"); plt.close(fig)

# ------------------------------------------------------------------ geometría para dibujar
def portico_esquema(n, filas):
    D_ = P2.datos(n); z = [0.0]
    for _, h in D_["PISOS"]: z.append(z[-1] + h)
    xs = [f["s"] for f in filas]
    lines = [[(x, 0.0), (x, z[-1])] for x in xs]
    lines += [[(xs[0], zz), (xs[-1], zz)] for zz in z[1:]]
    return lines, z

def dibujar_malla(ax, xs, zs, filas, color="#b9b9b2", lw=0.25, lim=None):
    segs = []
    exc = lambda xc, zc: zc > -S["Df"] and any(abs(xc - f["s"]) < f["B"] / 2 for f in filas)
    for i in range(len(xs) - 1):
        for j in range(len(zs) - 1):
            xc, zc = 0.5 * (xs[i] + xs[i + 1]), 0.5 * (zs[j] + zs[j + 1])
            if exc(xc, zc): continue
            if lim and not (lim[0] - 5 < xc < lim[1] + 5 and zc > lim[2] - 5): continue
            segs.append([(xs[i], zs[j]), (xs[i + 1], zs[j]), (xs[i + 1], zs[j + 1]), (xs[i], zs[j + 1])])
    ax.add_collection(PolyCollection(segs, facecolor="#efe6d6", edgecolor=color, linewidths=lw))

def fig_malla(n=3, dir_p="Y"):
    filas = C.filas_zapatas(dir_p); xs, zs = C.malla(filas); cal = json.load(open(os.path.join(AQUI, f"ise_calibracion_{dir_p}.json")))
    fig = plt.figure(figsize=(14, 5.6)); gs = fig.add_gridspec(2, 2, width_ratios=[1.75, 1], height_ratios=[1, 1])
    ax = fig.add_subplot(gs[:, 0]); az = fig.add_subplot(gs[0, 1]); at = fig.add_subplot(gs[1, 1])
    dibujar_malla(ax, xs, zs, filas, lw=0.15)
    lines, z = portico_esquema(n, filas)
    for a in (ax, az):
        a.add_collection(LineCollection(lines, colors=COL["tinta"], linewidths=1.6))
        for f in filas:
            a.add_patch(Rectangle((f["s"] - f["B"] / 2, -S["Df"] - 0.6), f["B"], 0.6, fc="#8e8e86", ec=COL["tinta"], lw=0.6))
            a.plot([f["s"], f["s"]], [-S["Df"], 0], color=COL["tinta"], lw=2.4)
    # amortiguadores de Lysmer en la base (dibujo esquemático) y bordes periódicos
    for x in np.linspace(xs[0], xs[-1], 28):
        ax.plot([x, x], [zs[-1], zs[-1] - 1.6], color=COL["emp"], lw=0.8); ax.plot([x - 0.9, x + 0.9], [zs[-1] - 1.6, zs[-1] - 1.6], color=COL["emp"], lw=0.8)
    ax.text(0.5 * (xs[0] + xs[-1]), zs[-1] - 4.2, f"base de Lysmer y Kuhlemeyer: amortiguadores ρr·Vs,r y ρr·Vp,r (roca Vs = {S['Vs_r']:.0f} m/s); entrada F = ρr·Vs,r·A·v(t)",
            ha="center", fontsize=7.5, color=COL["emp"])
    for x in (xs[0], xs[-1]):
        ax.annotate("", xy=(x, -8), xytext=(x, -22), arrowprops=dict(arrowstyle="<->", color=COL["res"], lw=1))
    ax.text(xs[0] + 2, -15, "borde periódico\n(campo libre)", fontsize=7.5, color=COL["res"])
    ax.text(xs[-1] - 2, -15, "borde periódico\n(campo libre)", fontsize=7.5, color=COL["res"], ha="right")
    ax.set_xlim(xs[0] - 2, xs[-1] + 2); ax.set_ylim(zs[-1] - 6, z[-1] + 3); ax.set_aspect("equal")
    ax.set_xlabel("coordenada en la dirección Y (m)"); ax.set_ylabel("elevación (m)")
    ax.set_title(f"Medio continuo: estrato SM/toba H = {S['H']:.0f} m, Vs = {PP['Vs']:.0f} m/s (G = 0.8 G0), {len(xs)*len(zs)} nudos, Ts = {PP['Ts']:.2f} s",
                 fontsize=9.5, loc="left")
    dibujar_malla(az, xs, zs, filas, lw=0.3, lim=(-3, 14.5, -8))
    az.set_xlim(-3, 14.5); az.set_ylim(-8, z[-1] + 1); az.set_aspect("equal")
    az.set_title("Detalle: zapatas a Df = 2.40 m, excavación sin contacto lateral, pedestales", fontsize=9, loc="left")
    for k, f in enumerate(filas): az.text(f["s"], -S["Df"] - 1.0 - 1.6 * (k % 2), f"B = {f['B']:.2f} m", ha="center", fontsize=7, va="top",
                                          bbox=dict(fc="white", ec="none", pad=0.6))
    # calibración: rigidez de cada fila en el continuo (cargadas todas a la vez = efecto de grupo) / fórmulas 3D
    rows = cal["filas"]; xb = np.arange(len(rows)); wb = 0.24
    for k, (key, lab, c) in enumerate((("kv", "vertical", COL["emp"]), ("kh", "horizontal", COL["con"]), ("kr", "giro", COL["res"]))):
        r3 = np.array([r[key + "3"] for r in rows]); rg = np.array([r.get(key + "_gr", r[key + "_fe"]) for r in rows])
        ra = np.array([r[key + "_fe"] for r in rows])
        at.bar(xb + (k - 1) * wb, rg / r3, wb * 0.9, color=c, label=f"{lab} (grupo)")
        at.plot(xb + (k - 1) * wb, ra / r3, "D", color=COL["tinta"], ms=4, mfc="white", mew=1.0)
    at.plot([], [], "D", color=COL["tinta"], ms=4, mfc="white", label="fila cargada sola")
    at.axhline(1, color=COL["gris"], lw=0.8); at.set_yscale("log"); at.set_ylim(0.3, 10)
    at.set_xticks(xb); at.set_xticklabels([f"fila s = {r['s']:.1f} m ({len(r['puntos'])} zap.)" for r in rows], fontsize=8)
    at.set_ylabel("K continuo / K fórmulas 3D")
    at.set_title(f"Calibración: t_eq = {cal['t_eq']:.1f} m iguala la rigidez vertical de las zapatas (cada fila cargada sola)", fontsize=9, loc="left")
    at.legend(fontsize=7, ncol=2, loc="upper left"); at.grid(axis="x", visible=False)
    fig.tight_layout(); guardar(fig, "fig_ise_malla_continuo")

# ------------------------------------------------------------------ bulbo de presiones bajo la gravedad
def fig_bulbo(n=3, dir_p="Y"):
    info = C.modelo_continuo(n, dir_p, con_masa=False)
    M = info["M"]; xs, zs, nz = M["xs"], M["zs"], M["nz"]; filas = info["filas"]; t = info["t_eq"]
    polys, sv, txy = [], [], []
    for e, (i, j) in M["quads"].items():
        st = np.array(ops.eleResponse(e, "stresses")).reshape(-1, 3).mean(axis=0)
        polys.append([(xs[i], zs[j]), (xs[i + 1], zs[j]), (xs[i + 1], zs[j + 1]), (xs[i], zs[j + 1])])
        sv.append(-st[1]); txy.append(st[2])
    sv = np.array(sv)
    asent = {z["fila"]["s"]: ops.nodeDisp(z["F"], 2) * 1000 for z in info["ZAP"]}
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw=dict(width_ratios=[1.7, 1]))
    m = np.array([np.mean([p[0] for p in q]) for q in polys]); zc = np.array([np.mean([p[1] for p in q]) for q in polys])
    sel = (m > -12) & (m < 24) & (zc > -16)
    cmap = plt.get_cmap("Blues")
    pc = PolyCollection([polys[k] for k in np.where(sel)[0]], array=sv[sel], cmap=cmap, edgecolors="none",
                        norm=mcolors.Normalize(0, np.percentile(sv[sel], 99)))
    ax[0].add_collection(pc); cb = fig.colorbar(pc, ax=ax[0], shrink=0.85); cb.set_label("Δσv por el edificio (tf/m²)")
    lines, z = portico_esquema(n, filas)
    ax[0].add_collection(LineCollection([[(a, b) for a, b in l] for l in lines], colors=COL["tinta"], linewidths=1.4))
    for f in filas:
        ax[0].add_patch(Rectangle((f["s"] - f["B"] / 2, -S["Df"] - 0.6), f["B"], 0.6, fc="#8e8e86", ec=COL["tinta"], lw=0.6))
        ax[0].plot([f["s"], f["s"]], [-S["Df"], 0], color=COL["tinta"], lw=2.2)
        ax[0].text(f["s"], -S["Df"] - 1.2 - 1.3 * (filas.index(f) % 2), f"{abs(asent[f['s']]):.1f} mm", ha="center", fontsize=7, va="top",
                   bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.8))
    ax[0].set_xlim(-12, 24); ax[0].set_ylim(-16, z[-1] + 2); ax[0].set_aspect("equal")
    ax[0].set_xlabel("coordenada Y (m)"); ax[0].set_ylabel("elevación (m)")
    ax[0].set_title(f"Bulbos de presiones del {n}N (gravedad) y asentamientos\nΔσv promedio en la rebanada 2D de {t:.1f} m", fontsize=9.5, loc="left")
    # presión de contacto de cada fila (primer elemento bajo la zapata) y perfil bajo la fila 1
    def perfil(ic):
        pr = {}
        for (e, (i, j)), v in zip(M["quads"].items(), sv):
            if i in (ic - 1, ic): pr.setdefault(round(0.5 * (zs[j] + zs[j + 1]), 3), []).append(v)
        zz = np.array(sorted(pr)); return zz, np.array([np.mean(pr[z]) for z in zz])
    # presión media de contacto de cada fila: promedio de σv en la primera capa bajo toda la zapata
    jD = int(np.argmin(abs(zs + S["Df"]))); qf = []
    for f in filas:
        v = [sv[k] for k, (e, (i, j)) in enumerate(M["quads"].items())
             if j == jD and abs(0.5 * (xs[i] + xs[i + 1]) - f["s"]) < f["B"] / 2]
        qf.append(float(np.mean(v)))
    f0 = filas[0]; ic0 = int(np.argmin(abs(xs - f0["s"]))); zz, vv = perfil(ic0); under = zz < -S["Df"]
    dz = -S["Df"] - zz[under]
    def faja(q, B, x, z):
        t1 = np.arctan((x - B / 2) / z); t2 = np.arctan((x + B / 2) / z); a = t2 - t1
        return q / np.pi * (a + np.sin(a) * np.cos(a + 2 * t1))
    zpos = np.maximum(dz, 1e-4)
    sola = faja(qf[0], f0["B"], 0.0, zpos)
    suma = sum(faja(q, f["B"], f0["s"] - f["s"], zpos) for q, f in zip(qf, filas))
    ax[1].plot(vv[under], dz, color=COL["con"], label="medio continuo (MEF, estrato de 30 m)")
    ax[1].plot(suma, dz, color=COL["tinta"], ls="--", lw=1.3, label="Boussinesq: 3 fajas superpuestas")
    ax[1].plot(sola, dz, color=COL["gris"], ls=":", lw=1.3, label="Boussinesq: solo la faja s = %.1f m" % f0["s"])
    ax[1].set_ylim(14, 0); ax[1].set_xlabel("Δσv bajo el eje de la fila s = %.1f m (tf/m²)" % f0["s"])
    ax[1].set_ylabel("profundidad bajo la zapata (m)"); ax[1].legend(fontsize=7.5, loc="lower right")
    ax[1].set_title("Disipación del esfuerzo con la profundidad", fontsize=9.5, loc="left")
    q0 = qf[0]
    fig.tight_layout(); guardar(fig, f"fig_ise_bulbo_{n}N")
    return dict(asentamientos_mm=asent, q0=q0)

# ------------------------------------------------------------------ deformada del medio continuo durante el sismo
def deformaciones_corte(xs, zs, nz, U):
    """γxy promedio por celda a partir de los desplazamientos nodales (campo [nnodos, 2] en orden i*nz + j)."""
    ux = U[:, 0].reshape(len(xs), nz); uz = U[:, 1].reshape(len(xs), nz)
    dx = np.diff(xs)[:, None]; dz = np.diff(zs)[None, :]
    dux_dz = 0.5 * ((ux[:-1, 1:] - ux[:-1, :-1]) + (ux[1:, 1:] - ux[1:, :-1])) / dz
    duz_dx = 0.5 * ((uz[1:, :-1] - uz[:-1, :-1]) + (uz[1:, 1:] - uz[:-1, 1:])) / dx
    return dux_dz + duz_dx

def fig_campo(n=3):
    r = cargar("continuo", n)
    if r is None: return None
    xs, zs = r["xs"], r["zs"]; nz = len(zs); filas = C.filas_zapatas("Y")
    tc = r["t_campo"]; campo = r["campo"]; t = r["t"]; u = r["u"]; uff = r["uff"]
    rel = u[:, -1] - uff
    k_pk = int(np.argmin(abs(tc - t[np.argmax(abs(rel))])))
    U = campo[k_pk].astype(float)
    ib = [i * nz + nz - 1 for i in range(len(xs))]; ub = U[ib].mean(axis=0); U = U - ub   # relativo a la base del estrato
    gam = deformaciones_corte(xs, zs, nz, U)
    esc = 120.0
    fig, ax = plt.subplots(1, 1, figsize=(13, 5.2))
    polys, vals = [], []
    for i in range(len(xs) - 1):
        for j in range(nz - 1):
            xc, zc = 0.5 * (xs[i] + xs[i + 1]), 0.5 * (zs[j] + zs[j + 1])
            if zc > -S["Df"] and any(abs(xc - f["s"]) < f["B"] / 2 for f in filas): continue
            if not (-30 < xc < 42): continue
            ids = [i * nz + j, (i + 1) * nz + j, (i + 1) * nz + j + 1, i * nz + j + 1]
            pts = [(xs[a // nz] + esc * U[a, 0], zs[a % nz] + esc * U[a, 1]) for a in ids]
            polys.append(pts); vals.append(gam[i, j] * 100)
    vals = np.array(vals); vm = np.percentile(abs(vals), 99.5)
    pc = PolyCollection(polys, array=vals, cmap="RdBu_r", norm=mcolors.TwoSlopeNorm(0, -vm, vm), edgecolors="#ffffff", linewidths=0.05)
    ax.add_collection(pc); cb = fig.colorbar(pc, ax=ax, shrink=0.8, pad=0.01); cb.set_label("deformación angular γxy (%)")
    # estructura deformada (desplazamientos de piso y zapatas, misma escala)
    H = r["H"]; it = int(np.argmin(abs(t - tc[k_pk])))
    uP = r["uF"][it] - r["rF"][it] * S["Df"] - ub[0]; uFr = r["uF"][it] - ub[0]; uu = r["u"][it] - ub[0]
    lines = []
    sF = r["filas_s"]
    for k, s_ in enumerate(sF):
        xsd = [s_ + esc * uP[k]] + [s_ + esc * uu[q] for q in range(len(H) - 1)]
        lines.append(list(zip(xsd, H)))
        ax.plot([s_ + esc * uFr[k], s_ + esc * uP[k]], [-S["Df"], 0], color=COL["tinta"], lw=2.2)
    for q in range(1, len(H)):
        ax.plot([sF[0] + esc * uu[q - 1], sF[-1] + esc * uu[q - 1]], [H[q], H[q]], color=COL["tinta"], lw=1.6)
    ax.add_collection(LineCollection(lines, colors=COL["tinta"], linewidths=1.6))
    ax.set_xlim(-30, 42); ax.set_ylim(-31.5, H[-1] + 3); ax.set_aspect("equal")
    ax.set_xlabel("coordenada Y (m)"); ax.set_ylabel("elevación (m)")
    ax.set_title(f"{n}N sobre el medio continuo, instante de máximo desplazamiento relativo de techo (t = {tc[k_pk]:.2f} s) – deformada ×{esc:.0f} relativa a la base del estrato",
                 fontsize=9.5, loc="left")
    fig.tight_layout(); guardar(fig, f"fig_ise_campo_deformado_{n}N")
    return float(tc[k_pk])

def animacion(n=3, cada=3):
    import matplotlib.animation as anim
    r = cargar("continuo", n)
    if r is None: return
    xs, zs = r["xs"], r["zs"]; nz = len(zs); filas = C.filas_zapatas("Y")
    tc = r["t_campo"]; campo = r["campo"]; t = r["t"]; H = r["H"]; sF = r["filas_s"]
    m = (xs > -30) & (xs < 42); i0, i1 = np.where(m)[0][[0, -1]]
    esc = 120.0
    ib = [i * nz + nz - 1 for i in range(len(xs))]
    rel = [c.astype(float) - c.astype(float)[ib].mean(axis=0) for c in campo[::cada]]
    gam0 = [deformaciones_corte(xs, zs, nz, c) for c in rel]
    vm = np.percentile(np.abs(np.concatenate([gg.ravel() for gg in gam0])), 99.5) * 100
    fig, ax = plt.subplots(figsize=(8, 3.6), dpi=80)
    def cuadro(k):
        ax.clear(); U = rel[k]; gam = gam0[k] * 100; ubx = (campo[k * cada].astype(float)[ib].mean(axis=0))[0]
        polys, vals = [], []
        for i in range(i0, i1):
            for j in range(nz - 1):
                xc, zc = 0.5 * (xs[i] + xs[i + 1]), 0.5 * (zs[j] + zs[j + 1])
                if zc > -S["Df"] and any(abs(xc - f["s"]) < f["B"] / 2 for f in filas): continue
                ids = [i * nz + j, (i + 1) * nz + j, (i + 1) * nz + j + 1, i * nz + j + 1]
                polys.append([(xs[a // nz] + esc * U[a, 0], zs[a % nz] + esc * U[a, 1]) for a in ids]); vals.append(gam[i, j])
        ax.add_collection(PolyCollection(polys, array=np.array(vals), cmap="RdBu_r", norm=mcolors.TwoSlopeNorm(0, -vm, vm), edgecolors="none"))
        it = int(np.argmin(abs(t - tc[k * cada]))); uP = r["uF"][it] - r["rF"][it] * S["Df"] - ubx
        uu = r["u"][it] - ubx; uFr = r["uF"][it] - ubx
        for q in range(len(sF)):
            xsd = [sF[q] + esc * uP[q]] + [sF[q] + esc * uu[p] for p in range(len(H) - 1)]
            ax.plot(xsd, H, color=COL["tinta"], lw=1.5)
            ax.plot([sF[q] + esc * uFr[q], sF[q] + esc * uP[q]], [-S["Df"], 0], color=COL["tinta"], lw=2)
        for p in range(1, len(H)):
            ax.plot([sF[0] + esc * uu[p - 1], sF[-1] + esc * uu[p - 1]], [H[p], H[p]], color=COL["tinta"], lw=1.4)
        ax.set_xlim(-30, 42); ax.set_ylim(-31, H[-1] + 2); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"{n}N sobre el medio continuo · t = {tc[k*cada]:5.2f} s · deformada ×{esc:.0f} · color = γxy", fontsize=9)
    nf = min(len(gam0), int(24.0 / (tc[1] - tc[0]) / cada))           # primeros 24 s
    a = anim.FuncAnimation(fig, cuadro, frames=nf, interval=100)
    a.save(os.path.join(AQUI, f"anim_ise_continuo_{n}N.gif"), writer=anim.PillowWriter(fps=10)); plt.close(fig)

# ------------------------------------------------------------------ funciones de transferencia y respuesta
def suavizar(f, H, fl, w=1.12):
    out = []
    for fc in fl:
        m = (f > fc / w) & (f < fc * w); out.append(np.exp(np.mean(np.log(H[m] + 1e-12))) if m.any() else np.nan)
    return np.array(out)

def acel_abs(r, base, sismo):
    """Aceleración absoluta del techo: en excitación uniforme OpenSees da la relativa."""
    a = r["a"][:, -1]
    if base == "continuo": return a
    ag = np.interp(r["t"], sismo["t"] + D.DT_S, sismo["sup_fe"], left=0, right=0)
    return a + ag

def identificar(f, H, fmin=0.8, fmax=4.0):
    m = (f >= fmin) & (f <= fmax); fi = f[m]; Hi = H[m]
    k = int(np.nanargmax(Hi)); fp = fi[k]; hp = Hi[k] / math.sqrt(2)
    izq = fi[:k][Hi[:k] < hp]; der = fi[k:][Hi[k:] < hp]
    if len(izq) and len(der): xi = (der[0] - izq[-1]) / (2 * fp)
    else: xi = np.nan
    return fp, xi

def fig_cinematica(n=3):
    r = cargar("continuo", n); sis = np.load(os.path.join(RES, "sismo.npz"))
    if r is None: return None
    t = r["t"]; dt = t[1] - t[0]; aff = r["aff"]; aF = r["aF"]
    f = np.fft.rfftfreq(len(t), dt); fl = np.logspace(np.log10(0.3), np.log10(10), 120)
    Fff = np.abs(np.fft.rfft(aff))
    th = json.load(open(os.path.join(AQUI, "ise_teoria.json")))
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.9))
    sF = r["filas_s"]; ls = ["-", "--", ":"]
    for k in range(aF.shape[1]):
        Hk = suavizar(f, np.abs(np.fft.rfft(aF[:, k])) / np.maximum(Fff, 1e-12), fl)
        ax[0].plot(fl, Hk, color=COL["con"], ls=ls[k % 3], label=f"zapata fila s = {sF[k]:.1f} m")
    ax[0].axhline(1, color=COL["gris"], lw=0.8)
    ax[0].set_xscale("log"); ax[0].set_xlabel("frecuencia (Hz)"); ax[0].set_ylabel("|FIM / FFM|")
    ax[0].set_title("Filtrado cinemático (incluye la inercia del edificio)", fontsize=9.5, loc="left"); ax[0].legend(fontsize=7.5)
    Tm = np.logspace(np.log10(0.05), np.log10(3), 60)
    Sff = D.espectro_resp(aff, dt, Tm)
    for k in range(aF.shape[1]):
        ax[1].plot(Tm, D.espectro_resp(aF[:, k], dt, Tm) / Sff, color=COL["con"], ls=ls[k % 3], label=f"MEF, fila s = {sF[k]:.1f} m")
    kin = th["cinematica"]
    Tk = np.array(kin["T"]); bsa = np.array(kin["bsa"]); e = np.array(kin["e"])
    ax[1].plot(Tk, bsa * e, color=COL["tinta"], lw=1.3, ls="-.", label="ASCE 41-23: RRS_bsa·RRS_e")
    ax[1].plot(Tk, e, color=COL["gris"], lw=1.1, ls=":", label="ASCE 41-23: solo empotramiento RRS_e")
    ax[1].axhline(1, color=COL["gris"], lw=0.8); ax[1].set_xscale("log"); ax[1].set_ylim(0.4, 1.6)
    ax[1].set_xlabel("periodo T (s)"); ax[1].set_ylabel("Sa(FIM) / Sa(FFM)")
    ax[1].set_title("Razón de espectros de respuesta", fontsize=9.5, loc="left"); ax[1].legend(fontsize=7, loc="lower right")
    # espectros
    ax[2].plot(Tm, D.espectro_E030(Tm) / g, color=COL["tinta"], lw=2.4, alpha=0.3, label="E.030 (diseño)")
    ax[2].plot(Tm, Sff / g, color=COL["emp"], label="campo libre FFM")
    ax[2].plot(Tm, D.espectro_resp(aF[:, 0], dt, Tm) / g, color=COL["con"], ls="--", label="cimentación FIM (fila 1)")
    ax[2].set_xscale("log"); ax[2].set_xlabel("periodo T (s)"); ax[2].set_ylabel("Sa (g)")
    ax[2].set_title("Movimiento de entrada a la cimentación", fontsize=9.5, loc="left"); ax[2].legend(fontsize=7.5)
    fig.tight_layout(); guardar(fig, f"fig_ise_cinematica_{n}N")
    return {f"fila_{sF[k]:.1f}": float(np.abs(aF[:, k]).max() / np.abs(aff).max()) for k in range(aF.shape[1])}

def fig_inercial_th(n=3):
    sis = np.load(os.path.join(RES, "sismo.npz"))
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.9)); resumen = {}
    for c, (lab, colr, ls) in MOD.items():
        r = cargar(c, n)
        if r is None: continue
        t = r["t"]; dt = t[1] - t[0]; f = np.fft.rfftfreq(len(t), dt); fl = np.logspace(np.log10(0.6), np.log10(6), 140)
        aff = r["aff"] if c == "continuo" else np.interp(t, sis["t"] + D.DT_S, sis["sup_fe"], left=0, right=0)
        Hr = suavizar(f, np.abs(np.fft.rfft(acel_abs(r, c, sis))) / np.maximum(np.abs(np.fft.rfft(aff)), 1e-12), fl, 1.06)
        fp, xi = identificar(fl, Hr)
        ax[0].plot(fl, Hr, color=colr, ls=ls, label=f"{lab}: T_ef = {1/fp:.2f} s, ξ_eq ≈ {100*xi:.0f} %")
        rel = r["u"][:, -1] - (r["uff"] if c == "continuo" else 0.0)
        ax[1].plot(t, rel * 100, color=colr, ls=ls, lw=1.0, label=lab)
        ax[2].plot(t, r["V"], color=colr, ls=ls, lw=1.0, label=lab)
        resumen[c] = dict(T_id=1 / fp, xi_id=xi, u_max_cm=float(abs(rel).max() * 100), V_max=float(abs(r["V"]).max()), T_modal=r["T"].tolist())
    ax[0].set_xscale("log"); ax[0].set_xlabel("frecuencia (Hz)"); ax[0].set_ylabel("|ü techo absoluta / ü campo libre|")
    ax[0].set_title("Función de transferencia techo/campo libre (respuesta no lineal)", fontsize=9.5, loc="left"); ax[0].legend(fontsize=7, loc="upper left")
    ax[1].set_xlabel("tiempo (s)"); ax[1].set_ylabel("desplazamiento de techo relativo al terreno (cm)")
    ax[1].set_title("Respuesta de techo", fontsize=9.5, loc="left"); ax[1].legend(fontsize=7, loc="lower right"); ax[1].set_xlim(0, 24)
    ax[2].set_xlabel("tiempo (s)"); ax[2].set_ylabel("cortante basal (tf)")
    ax[2].set_title("Cortante basal", fontsize=9.5, loc="left"); ax[2].legend(fontsize=7, loc="lower right"); ax[2].set_xlim(0, 24)
    fig.tight_layout(); guardar(fig, f"fig_ise_respuesta_{n}N")
    return resumen

def fig_envolventes():
    fig, ax = plt.subplots(1, 4, figsize=(15, 4.2), gridspec_kw=dict(width_ratios=[1, 1, 1.25, 1.25])); res = {}
    for j, n in enumerate((2, 3)):
        for c, (lab, colr, ls) in MOD.items():
            r = cargar(c, n)
            if r is None: continue
            H = r["H"]; u = r["u"]
            ub = (r["uff"][:, None] if c == "continuo" else 0.0)
            uu = np.c_[np.zeros(len(u)), u] - np.c_[np.zeros(len(u)), np.repeat(ub, u.shape[1], axis=1) if c == "continuo" else np.zeros_like(u)]
            if c == "continuo": uu = np.c_[np.zeros(len(u)), u - r["uff"][:, None]]
            dr = np.abs(np.diff(uu, axis=1) / np.diff(H)[None, :]).max(axis=0)
            yy = np.repeat(H, 2)[1:-1]; xx = np.repeat(dr * 100, 2)
            ax[j].plot(xx, yy, color=colr, ls=ls, label=lab)
            res[f"{c}_{n}N"] = dict(deriva_max=[float(v) for v in dr], V=float(abs(r["V"]).max()))
            # histéresis cortante–techo
            rel = u[:, -1] - (r["uff"] if c == "continuo" else 0.0)
            ax[2 + j].plot(rel * 100, r["V"], color=colr, ls=ls, lw=0.8, label=lab)
        ax[j].axvline(1.0, color=COL["gris"], lw=0.8, ls=":"); ax[j].text(1.02, 0.25, "IO / DC\n(ATC-40)", fontsize=7, color=COL["gris"])
        ax[j].set_xlim(0, 1.45)
        ax[j].set_xlabel("deriva máxima de entrepiso (%)"); ax[j].set_ylabel("altura (m)")
        ax[j].set_title(f"Derivas {n} niveles (sismo de diseño)", fontsize=9.5, loc="left"); ax[j].legend(fontsize=7, loc="upper left")
        ax[2 + j].set_xlabel("desplazamiento de techo (cm)"); ax[2 + j].set_ylabel("cortante basal (tf)")
        ax[2 + j].set_title(f"Lazos cortante–desplazamiento {n} niveles", fontsize=9.5, loc="left"); ax[2 + j].legend(fontsize=7, loc="lower right")
    fig.tight_layout(); guardar(fig, "fig_ise_envolventes")
    return res

def fig_pushover():
    import pickle
    casos = {2: ("C1_Y", "C2_Y"), 3: ("C3_Y", "C4_Y")}
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.0)); res = {}
    for j, n in enumerate((2, 3)):
        rig = pickle.load(open(os.path.join(AQUI, "res2d", casos[n][0] + ".pkl"), "rb"))
        res_ = pickle.load(open(os.path.join(AQUI, "res2d", casos[n][1] + ".pkl"), "rb"))
        con = json.load(open(os.path.join(RES, f"po_continuo_{n}N.json")))
        for (lab, colr, ls), cur, iu in ((MOD["empotrado"], rig["curva"], rig["iu"]), (MOD["resortes"], res_["curva"], res_["iu"]),
                                         (MOD["continuo"], np.array(con["curva"]), con["iu"])):
            cur = np.array(cur); lab = lab.replace(" + amortiguadores", "")
            ax[j].plot(cur[:iu + 1, 0] * 100, cur[:iu + 1, 1], color=colr, ls=ls, label=lab)
            ax[j].plot(cur[iu, 0] * 100, cur[iu, 1], "o", color=colr, ms=5, mec="white")
            V = cur[:, 1]; Vm = V.max(); k = np.argmax(V >= 0.6 * Vm); Ke = V[k] / cur[k, 0]
            res[f"{n}N_{lab}"] = dict(Ke=float(Ke), Vmax=float(Vm), du_cm=float(cur[iu, 0] * 100))
        ax[j].set_xlabel("desplazamiento de techo (cm)"); ax[j].set_ylabel("cortante basal (tf)")
        ax[j].set_title(f"Curva de capacidad {n} niveles, dirección Y", fontsize=9.5, loc="left"); ax[j].legend(fontsize=7.5, loc="lower right")
    fig.tight_layout(); guardar(fig, "fig_ise_pushover_continuo")
    return res


if __name__ == "__main__":
    que = sys.argv[1:] or ["malla", "bulbo", "campo", "cin", "iner", "env", "anim"]
    out = {}
    if "malla" in que: fig_malla(3)
    if "bulbo" in que: out["bulbo"] = {n: fig_bulbo(n) for n in (2, 3)}
    if "campo" in que: out["t_campo"] = {n: fig_campo(n) for n in (2, 3)}
    if "cin" in que: out["cinematica"] = {n: fig_cinematica(n) for n in (2, 3)}
    if "iner" in que: out["inercial_th"] = {n: fig_inercial_th(n) for n in (2, 3)}
    if "env" in que: out["envolventes"] = fig_envolventes()
    if "po" in que: out["pushover"] = fig_pushover()
    if "anim" in que: animacion(3)
    f = os.path.join(AQUI, "ise_post.json")
    prev = json.load(open(f)) if os.path.exists(f) else {}
    prev.update(json.loads(json.dumps(out, default=float))); json.dump(prev, open(f, "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float)[:3000])
