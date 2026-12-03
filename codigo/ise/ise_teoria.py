# -*- coding: utf-8 -*-
"""
Base teórica de la ISE aplicada al Módulo 2A (dirección Y):
  1. Funciones de impedancia dinámica de las zapatas (NIST GCR 12-917-21, Tablas 2-2 y 2-3; Pais y Kausel, 1988).
  2. Interacción INERCIAL: alargamiento del periodo T̃/T (Veletsos y Meek, 1974; NIST, ec. 2-3) y amortiguamiento
     del sistema β0 = βf + βi/(T̃/T)^3 (Veletsos y Nair, 1975; NIST, ec. 2-6 y 2-7).
  3. Interacción CINEMÁTICA: promediado en la losa de base RRS_bsa y empotramiento RRS_e (ASCE 41-23 §8.5.1).
  4. Verificación de la columna de suelo: función de transferencia analítica (Kramer, 1996) vs elementos finitos.
"""
import math, json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pushover2d as P2
import ise_continuo as C
import ise_dinamico as D

AQUI = os.path.dirname(os.path.abspath(__file__))
g = 9.80665
COL = dict(emp="#2a78d6", res="#eb6834", con="#1baf7a", ama="#eda100", gris="#6b6b66", tinta="#2b2b28")
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#9a9a92", "axes.linewidth": 0.6, "grid.color": "#e3e3de",
                     "grid.linewidth": 0.6, "axes.grid": True, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "lines.linewidth": 1.8})
S = C.SUELO_C; PP = C.props(S)

# ------------------------------------------------------------------ 1. impedancias dinámicas
def impedancias():
    tipos = {"Z-1 (1.90×1.60)": (1.9, 1.6), "Z-2 (1.60×1.30)": (1.6, 1.3), "Z-3 (1.40×1.20)": (1.4, 1.2)}
    a0 = np.linspace(0.001, 2.0, 200)
    out = {}
    for nom, (Bx, By) in tipos.items():
        B = min(Bx, By) / 2
        f = a0 * PP["Vs"] / (2 * math.pi * B)
        r = [D.radiacion_zapata(Bx, By, "Y", fi) for fi in f]
        out[nom] = dict(a0=a0, f=f, alfa_v=[x["alfa_v"] for x in r], alfa_r=[x["alfa_r"] for x in r],
                        beta_h=[x["beta_h"] for x in r], beta_v=[x["beta_v"] for x in r], beta_r=[x["beta_r"] for x in r], B=B)
    return out

def fig_impedancias(Ts_mod):
    imp = impedancias()
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
    ls = ["-", "--", ":"]
    for k, (nom, d) in enumerate(imp.items()):
        ax[0].plot(d["a0"], d["alfa_v"], color=COL["emp"], ls=ls[k], label=f"vertical αz – {nom}")
        ax[0].plot(d["a0"], d["alfa_r"], color=COL["res"], ls=ls[k], label=f"cabeceo αθ – {nom}")
        ax[1].plot(d["a0"], np.array(d["beta_h"]) * 100, color=COL["con"], ls=ls[k], label=f"horizontal – {nom}")
        ax[1].plot(d["a0"], np.array(d["beta_v"]) * 100, color=COL["emp"], ls=ls[k], label=f"vertical – {nom}")
        ax[1].plot(d["a0"], np.array(d["beta_r"]) * 100, color=COL["res"], ls=ls[k], label=f"cabeceo – {nom}")
    # a0 del sistema para 2N y 3N (zapata Z-1)
    B1 = imp["Z-1 (1.90×1.60)"]["B"]
    aa = [2 * math.pi / T * B1 / PP["Vs"] for T in Ts_mod.values()]
    for x in ax: x.axvspan(min(aa), max(aa) + 0.01, color=COL["ama"], alpha=0.35, lw=0)
    ax[0].annotate(f"edificio (2N y 3N con ISE): a0 = {min(aa):.3f}–{max(aa):.3f}", (max(aa), 0.97), xytext=(0.35, 0.72),
                   fontsize=7.5, arrowprops=dict(arrowstyle="->", lw=0.6, color=COL["tinta"]))
    ax[0].set_xlabel("frecuencia adimensional a0 = ωB/Vs"); ax[0].set_ylabel("modificador de rigidez dinámica α = K(ω)/K")
    ax[0].set_ylim(0.55, 1.05); ax[0].set_title("Rigidez dinámica de las zapatas", fontsize=9.5, loc="left")
    ax[1].set_xlabel("frecuencia adimensional a0 = ωB/Vs"); ax[1].set_ylabel("amortiguamiento de radiación β (%)")
    ax[1].set_title("Amortiguamiento de radiación de las zapatas", fontsize=9.5, loc="left")
    ax[1].set_ylim(0, 100)
    h0, l0 = ax[0].get_legend_handles_labels(); h1, l1 = ax[1].get_legend_handles_labels()
    ax[0].legend(h0[:2], ["vertical αz", "cabeceo αθ"], fontsize=7.5, loc="lower left")
    ax[1].legend(h1[:3], ["horizontal", "vertical", "cabeceo"], fontsize=7.5, loc="upper left")
    fig.text(0.5, -0.02, "línea continua Z-1, discontinua Z-2, punteada Z-3 · NIST GCR 12-917-21 (Tablas 2-2 y 2-3), Pais y Kausel (1988) · "
             f"G = 0.8 G0, Vs = {PP['Vs']:.0f} m/s, ν = 0.30", ha="center", fontsize=7.5, color=COL["gris"])
    fig.tight_layout(); fig.savefig(os.path.join(AQUI, "fig_ise_impedancias.png"), dpi=160, bbox_inches="tight")
    fig.savefig(os.path.join(AQUI, "fig_ise_impedancias.pdf"), bbox_inches="tight"); plt.close(fig)
    return imp

# ------------------------------------------------------------------ 2. interacción inercial (sistema de un grado equivalente)
def sistema_equivalente(n_niv, T_fijo, phi, m, H, factor_G=1.0, beta_s=0.03, beta_i=0.05):
    """Veletsos y Meek (1974) / NIST GCR 12-917-21 §2.2: estructura de un grado (M*, k*, h*) sobre la cimentación
    con rigidez traslacional Kx y de cabeceo Kθ del grupo de zapatas (dirección Y)."""
    m = np.array(m); phi = np.array(phi); h = np.array(H[1:])
    Mst = (m * phi).sum() ** 2 / (m * phi ** 2).sum(); hst = (m * phi * h).sum() / (m * phi).sum()
    kst = 4 * math.pi ** 2 * Mst / T_fijo ** 2
    s_ = dict(S); s_["G_G0"] = S["G_G0"] * factor_G
    Kx = Kz_s = 0.0; puntos = []
    for p, (x, y) in C.PUNTOS.items():
        k = P2.resortes_zapata(*P2.zapata_de(p), "Y", dict(P2.SUELO, G_G0=P2.SUELO["G_G0"] * factor_G))
        puntos.append((y, k)); Kx += k["kh"]
    sb = sum(y * k["kv"] for y, k in puntos) / sum(k["kv"] for y, k in puntos)
    Kth = sum(k["kv"] * (y - sb) ** 2 + k["kr"] for y, k in puntos)
    Tt_T = math.sqrt(1 + kst / Kx + kst * hst ** 2 / Kth)
    Tt = Tt_T * T_fijo; f = 1 / Tt
    # amortiguamiento de radiación del grupo a la frecuencia del sistema
    Vs = math.sqrt(s_["G_G0"] * PP["G0"] / PP["rho"])
    ch = cv = cr = 0.0
    for p, (x, y) in C.PUNTOS.items():
        r = D.radiacion_zapata(*P2.zapata_de(p), "Y", f, s_)
        ch += r["c_h"]; cv += r["c_v"] * (y - sb) ** 2; cr += r["c_r"]
    w = 2 * math.pi * f
    bx = w * ch / (2 * Kx); byy = w * (cv + cr) / (2 * Kth)
    Tx_T = math.sqrt(kst / Kx); Tyy_T = math.sqrt(kst * hst ** 2 / Kth)
    beta_f = ((Tt_T ** 2 - 1) / Tt_T ** 2) * beta_s + (1 / (Tt_T / Tx_T) ** 2) * bx + (1 / (Tt_T / Tyy_T) ** 2) * byy
    beta0 = beta_f + beta_i / Tt_T ** 3
    return dict(n=n_niv, T=T_fijo, Tt=Tt, Tt_T=Tt_T, M=Mst, h=hst, k=kst, Kx=Kx, Kth=Kth, sigma=Vs * T_fijo / hst,
                h_VsT=hst / (Vs * T_fijo), beta_x=bx, beta_yy=byy, beta_f=beta_f, beta0=beta0, Vs=Vs,
                part_x=kst / Kx, part_th=kst * hst ** 2 / Kth)

def fig_inercial(base):
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.9), gridspec_kw=dict(width_ratios=[1.15, 1.15, 1]))
    for key, colr, lab in ((2, COL["emp"], "2 niveles"), (3, COL["res"], "3 niveles")):
        b = base[key]
        x = [b["T"] * 0 + sistema_equivalente(key, b["T"], b["phi"], b["m"], b["H"], factor_G=f)["h_VsT"] for f in b["fac"]]
        ax[0].plot(x, np.array(b["T_fac"]) / b["T0"], color=colr, label=f"{lab}: pórticos sobre zapatas aisladas (resortes)")
        rr = [sistema_equivalente(key, b["T"], b["phi"], b["m"], b["H"], factor_G=f) for f in b["fac"]]
        ax[0].plot(x, [r["Tt_T"] for r in rr], color=colr, ls="--", lw=1.2, label=f"{lab}: losa rígida (Veletsos y Meek)")
        r0 = sistema_equivalente(key, b["T"], b["phi"], b["m"], b["H"]); x0 = r0["h_VsT"]
        ax[0].plot(x0, b["T_res"] / b["T"], "s", color=colr, ms=6, mfc="white", mew=1.5)
        ax[0].plot(x0, b["T_con"] / b["T"], "D", color=colr, ms=6, mew=1.2, mec="white")
        ax[0].annotate(f"{lab}: resortes {b['T_res']/b['T']:.2f}, continuo {b['T_con']/b['T']:.2f}", (x0, b["T_con"] / b["T"]),
                       xytext=(10, -22 if key == 2 else 14), textcoords="offset points", fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.5, color=colr))
        ax[1].plot(x, [100 * v for v in b["beta0_fac"]], color=colr, label=lab)
        ax[1].plot(x0, 100 * b["beta"]["beta0"], "o", color=colr, ms=7, mec="white", mew=1.5)
        ax[1].annotate(f"β0 = {100*b['beta']['beta0']:.1f} %", (x0, 100 * b["beta"]["beta0"]), xytext=(8, 4), textcoords="offset points", fontsize=7.5)
        base[key]["eq"] = r0
    ax[0].plot([], [], "s", color=COL["gris"], mfc="white", label="punto del EMS: resortes"); ax[0].plot([], [], "D", color=COL["gris"], label="punto del EMS: medio continuo (MEF)")
    ax[0].set_xscale("log"); ax[0].set_xlabel("h* / (Vs·T)"); ax[0].set_ylabel("alargamiento del periodo T̃/T")
    ax[0].set_title("Interacción inercial: periodo", fontsize=9.5, loc="left"); ax[0].legend(fontsize=7, loc="upper left")
    ax[1].axhline(5, color=COL["gris"], lw=0.9, ls="--"); ax[1].text(0.035, 4.88, "βi = 5 % (base empotrada)", fontsize=7.5, color=COL["gris"])
    ax[1].set_xscale("log"); ax[1].set_xlabel("h* / (Vs·T)"); ax[1].set_ylabel("amortiguamiento del sistema β0 (%)")
    ax[1].set_title("Interacción inercial: amortiguamiento", fontsize=9.5, loc="left"); ax[1].legend(fontsize=7.5, loc="lower left")
    # descomposición del alargamiento por componente
    comps = ["h", "v", "r"]; nombres = {"h": "traslación\nhorizontal", "v": "asentamiento\ndiferencial", "r": "giro de cada\nzapata"}
    xb = np.arange(3); wbar = 0.36
    for j, (key, colr) in enumerate(((2, COL["emp"]), (3, COL["res"]))):
        b = base[key]; q = (b["T0_res"] / b["T0"]) ** 2 - 1
        parts = [((b["T_comp"][c] / b["T0"]) ** 2 - 1) / q * 100 for c in comps]
        bars = ax[2].bar(xb + (j - 0.5) * wbar, parts, wbar * 0.92, color=colr, label=f"{key} niveles")
        for xx, v in zip(xb + (j - 0.5) * wbar, parts): ax[2].text(xx, v + 1.5, f"{v:.0f} %", ha="center", fontsize=7.5)
    ax[2].set_xticks(xb); ax[2].set_xticklabels([nombres[c] for c in comps], fontsize=8)
    ax[2].set_ylabel("aporte a (T̃/T)² − 1  (%)"); ax[2].set_title("¿Qué flexibiliza la base?", fontsize=9.5, loc="left")
    ax[2].legend(fontsize=7.5); ax[2].grid(axis="x", visible=False)
    fig.text(0.5, -0.03, "curvas y barras: rigidez inicial (sin fisurar); marcadores: modelos tras la gravedad · suelo ×0.1 a ×10; marcadores: suelo del EMS (G = 0.8 G0, Vs = %.0f m/s) · β0 = βf + βi/(T̃/T)³ con βf por componentes (NIST GCR 12-917-21) · βs = 3 %%" % PP["Vs"],
             ha="center", fontsize=7.5, color=COL["gris"])
    fig.tight_layout(); fig.savefig(os.path.join(AQUI, "fig_ise_inercial.png"), dpi=160, bbox_inches="tight")
    fig.savefig(os.path.join(AQUI, "fig_ise_inercial.pdf"), bbox_inches="tight"); plt.close(fig)

# ------------------------------------------------------------------ 2b. periodos del modelo de resortes por componente
def periodo_resortes(n, comp="todos", factor=1.0, inicial=True):
    """Periodo del modelo de pórticos con resortes: comp = 'h', 'v', 'r' deja flexible solo esa componente
    (las otras ×10⁴, prácticamente rígidas); factor escala la rigidez del suelo (G)."""
    import edificio2d as E
    orig = P2.resortes_zapata
    def envoltura(Bx, By, d, s=P2.SUELO):
        k = dict(orig(Bx, By, d, s))
        for c, key in (("h", "kh"), ("v", "kv"), ("r", "kr")):
            k[key] *= factor if comp in ("todos", c) else 1e4
        return k
    P2.resortes_zapata = envoltura
    try:
        info = E.modelo(n, "Y", "ise"); T = C.modal_flex(info, inicial=inicial)[0]
    finally:
        P2.resortes_zapata = orig
    return T

def beta_modelo(n, T, comps, Tt, beta_s=0.03, beta_i=0.05):
    """Amortiguamiento del sistema con cimentación de zapatas aisladas: generalización de NIST (ec. 2-7) a
    flexibilidades en serie: cada componente aporta ((Tc/T)²−1)/(T̃/T)² de su amortiguamiento de radiación."""
    f = 1 / Tt; rr = [D.radiacion_zapata(*P2.zapata_de(p), "Y", f) for p in C.PUNTOS]
    kk = [P2.resortes_zapata(*P2.zapata_de(p), "Y") for p in C.PUNTOS]
    w = 2 * math.pi * f
    bc = dict(h=w * sum(r["c_h"] for r in rr) / (2 * sum(k["kh"] for k in kk)),
              v=w * sum(r["c_v"] for r in rr) / (2 * sum(k["kv"] for k in kk)),
              r=w * sum(r["c_r"] for r in rr) / (2 * sum(k["kr"] for k in kk)))
    q = (Tt / T) ** 2
    bf = (q - 1) / q * beta_s + sum(((comps[c] / T) ** 2 - 1) / q * bc[c] for c in ("h", "v", "r"))
    return dict(beta_c=bc, beta_f=bf, beta0=bf + beta_i / (Tt / T) ** 3)

# ------------------------------------------------------------------ 3. interacción cinemática (ASCE 41-23 §8.5.1)
def rrs_bsa(T, be_m):
    be = min(be_m / 0.3048, 260.0); b0 = 0.0023 * be / np.asarray(T)
    out = []
    for b in np.atleast_1d(b0):
        if b <= 1:
            Bb = 1 + b ** 2 + b ** 4 + b ** 6 / 2 + b ** 8 / 4 + b ** 10 / 12
        else:
            Bb = math.exp(2 * b ** 2) * (1 / (math.sqrt(math.pi) * b)) * (1 - 1 / (16 * b ** 2))
        out.append(0.25 + 0.75 * math.sqrt(max((1 - math.exp(-2 * b ** 2) * Bb) / b ** 2, 0.0)))
    return np.array(out)

def rrs_e(T, e_m, Vs_ms):
    e = e_m / 0.3048; vs = Vs_ms / 0.3048
    return np.maximum(0.25 + 0.75 * np.cos(2 * np.pi * e / (np.asarray(T) * vs)), 0.25)

# ------------------------------------------------------------------ 4. columna de suelo: verificación
def tf_analitica(f, s=S):
    """|u_sup / u_aflorante| de un estrato uniforme amortiguado sobre roca elástica (Kramer, 1996, ec. 7.39)."""
    Vs_c = PP["Vs"] * np.sqrt(1 + 2j * s["xi"])
    alfa = PP["rho"] * Vs_c / (PP["rho_r"] * s["Vs_r"])
    k = 2 * np.pi * f / Vs_c
    return np.abs(1 / (np.cos(k * s["H"]) + 1j * alfa * np.sin(k * s["H"])))

def fig_columna():
    d = np.load(os.path.join(D.RES, "sismo.npz")); t = d["t"]; dt = t[1] - t[0]
    f = np.fft.rfftfreq(len(t), dt)
    Fr, Fs = np.fft.rfft(d["acc_roca"]), np.fft.rfft(d["sup_fe"])
    # función de transferencia empírica (suavizada, Konno-Ohmachi simplificado: media móvil logarítmica)
    H = np.abs(Fs) / np.maximum(np.abs(Fr), 1e-12)
    fl = np.logspace(np.log10(0.2), np.log10(12), 160); Hs = []
    for fc in fl:
        m = (f > fc / 1.12) & (f < fc * 1.12); Hs.append(np.exp(np.mean(np.log(H[m] + 1e-12))) if m.any() else np.nan)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    ax[0].plot(fl, tf_analitica(fl), color=COL["tinta"], lw=1.4, label="analítica (estrato sobre roca)")
    ax[0].plot(fl, Hs, color=COL["con"], ls="--", label="medio continuo MEF")
    ax[0].axvline(1 / PP["Ts"], color=COL["gris"], lw=0.8, ls=":"); ax[0].text(1 / PP["Ts"] * 1.05, 0.4, f"fs = Vs/4H = {1/PP['Ts']:.2f} Hz", fontsize=7.5)
    ax[0].set_xscale("log"); ax[0].set_xlabel("frecuencia (Hz)"); ax[0].set_ylabel("|ü superficie / ü afloramiento rocoso|")
    ax[0].set_title("Columna de suelo: función de transferencia", fontsize=9.5, loc="left"); ax[0].legend(fontsize=7.5)
    Tm = np.logspace(np.log10(0.04), np.log10(4), 80)
    ax[1].plot(Tm, D.espectro_E030(Tm) / g, color=COL["tinta"], lw=2.4, alpha=0.35, label="E.030-2026, sismo de diseño (S2)")
    ax[1].plot(Tm, D.espectro_resp(d["sup_fe"], dt, Tm) / g, color=COL["con"], label="campo libre en superficie (MEF)")
    ax[1].plot(Tm, D.espectro_resp(d["acc_roca"], dt, Tm) / g, color=COL["emp"], ls="--", label="afloramiento rocoso (deconvolución)")
    ax[1].set_xscale("log"); ax[1].set_xlabel("periodo T (s)"); ax[1].set_ylabel("Sa (g), ξ = 5 %")
    ax[1].set_title("Espectros de respuesta", fontsize=9.5, loc="left"); ax[1].legend(fontsize=7.5, loc="lower left")
    ax[2].plot(t, d["acc_roca"] / g, color=COL["emp"], lw=0.7, label="roca (entrada del modelo continuo)")
    ax[2].plot(t, d["sup_fe"] / g + 1.2, color=COL["con"], lw=0.7, label="superficie libre (+1.2 g de separación)")
    ax[2].set_xlabel("tiempo (s)"); ax[2].set_ylabel("aceleración (g)"); ax[2].legend(fontsize=7.5, loc="upper right")
    ax[2].set_title(f"Acelerogramas (PGA roca {abs(d['acc_roca']).max()/g:.2f} g, superficie {abs(d['sup_fe']).max()/g:.2f} g)", fontsize=9.5, loc="left")
    fig.tight_layout(); fig.savefig(os.path.join(AQUI, "fig_ise_columna_suelo.png"), dpi=160, bbox_inches="tight")
    fig.savefig(os.path.join(AQUI, "fig_ise_columna_suelo.pdf"), bbox_inches="tight"); plt.close(fig)

if __name__ == "__main__":
    import edificio2d as E
    base = {}
    for n in (2, 3):
        r = E.modelo(n, "Y", "rigida"); T = C.modal_flex(r)
        rs = E.modelo(n, "Y", "ise"); Tr = C.modal_flex(rs)
        rc = C.modelo_continuo(n, "Y", con_masa=False); Tc = C.modal_flex(rc)
        H = [0.0]; z = 0.0
        for _, h in P2.datos(n)["PISOS"]: z += h; H.append(z)
        base[n] = dict(T=T[0], phi=r["phi"], m=r["m"], H=H, T_res=Tr[0], T_con=Tc[0])
        r0 = E.modelo(n, "Y", "rigida"); T0 = C.modal_flex(r0, inicial=True)[0]; base[n]["T0"] = T0
        base[n]["T0_res"] = periodo_resortes(n, "todos", 1.0)
        base[n]["T_comp"] = {c: periodo_resortes(n, c) for c in ("h", "v", "r")}
        base[n]["beta"] = beta_modelo(n, T0, base[n]["T_comp"], base[n]["T0_res"])
        base[n]["fac"] = [0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 3.0, 6.0, 10.0]
        base[n]["T_fac"] = [base[n]["T0_res"] if f == 1.0 else periodo_resortes(n, "todos", f) for f in base[n]["fac"]]
        bf = []
        for f, Tf in zip(base[n]["fac"], base[n]["T_fac"]):
            # se escalan también los componentes con el mismo factor (aprox. proporcional)
            comps = {c: T0 * math.sqrt(1 + ((base[n]["T_comp"][c] / T0) ** 2 - 1) / f) for c in ("h", "v", "r")}
            bf.append(beta_modelo(n, T0, comps, Tf)["beta0"])
        base[n]["beta0_fac"] = bf
        print(n, "componentes", base[n]["T_comp"], "beta", base[n]["beta"], flush=True)
    imp = fig_impedancias({"2N": base[2]["T_res"], "3N": base[3]["T_res"]})
    fig_inercial(base)
    fig_columna()
    # cinemática: dimensiones de la planta
    be = math.sqrt(21.0 * 11.2 + 2.0 * 3.0)
    Tk = np.logspace(-1.3, 0.6, 60)
    kin = dict(be=be, T=Tk.tolist(), bsa=rrs_bsa(Tk, be).tolist(), e=rrs_e(Tk, S["Df"], PP["Vs"]).tolist())
    out = {n: {k: v for k, v in base[n].items()} for n in base}
    json.dump(dict(base=out, cinematica=kin, suelo=PP), open(os.path.join(AQUI, "ise_teoria.json"), "w"), indent=1, default=float)
    for n in (2, 3):
        e = base[n]["eq"]
        print(n, "losa rígida: T=%.3f T~(fórmula)=%.3f  T~/T=%.3f  resortes %.3f continuo %.3f | k/Kx=%.3f kh²/Kθ=%.3f | βx=%.3f βθ=%.4f βf=%.3f β0=%.3f  h/(VsT)=%.3f"
              % (e["T"], e["Tt"], e["Tt_T"], base[n]["T_res"], base[n]["T_con"], e["part_x"], e["part_th"], e["beta_x"], e["beta_yy"], e["beta_f"], e["beta0"], e["h_VsT"]))
