# -*- coding: utf-8 -*-
"""Figuras: ejemplo paso a paso de los tres métodos y comparación de desplazamientos y niveles de desempeño."""
import os, json, pickle, math, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import desempeno as DS, desempeno_metodos as M, ise_teoria as TE
COL = TE.COL; g = DS.g; RM = M.RES
C_CAP, C_A, C_F, C_S = "#2b2b28", "#2a78d6", "#1baf7a", "#eda100"
D = json.load(open(os.path.join(RM, "comparacion.json")))

def ejemplo(tag="ff3d_3N", s="DE"):
    R = pickle.load(open(os.path.join(RM, f"R_{tag}.pkl"), "rb")); fac = DS.SISMOS[s]
    a, f, c = (D[tag][s][m] for m in ("ATC-40", "FEMA 440", "ASCE 41-23"))
    Sd, Sa = DS.capacidad(R)
    fig, ax = plt.subplots(2, 2, figsize=(14.5, 11))
    # (a) ATC-40
    x = ax[0, 0]; T5, Sd5, Sa5 = DS.demanda_adrs(fac); _, Sdr, Sar = DS.demanda_adrs(fac, a["SRA"], a["SRV"])
    x.plot(Sd * 100, Sa, color=C_CAP, lw=2, label="espectro de capacidad")
    x.plot(Sd5 * 100, Sa5, color="#a9a9a3", lw=1.2, label="demanda elástica, β = 5 %")
    x.plot(Sdr * 100, Sar, color=C_A, lw=1.6, label=f"demanda reducida, βeff = {a['beff']:.1f} %")
    x.plot([0, a["dy"] * 100, a["dp"] * 100], [0, a["ay"], a["ap"]], color=C_A, ls="--", lw=1, label="bilineal de áreas iguales")
    x.plot(a["dp"] * 100, a["ap"], "o", color=C_A, ms=9, mec="k"); x.set_xlim(0, Sd[-1] * 100 * 1.05); x.set_ylim(0, max(Sa5.max(), Sa.max()) * 1.1)
    x.text(0.97, 0.97, "\n".join([f"Paso 1: d_pi inicial = cruce con la demanda elástica", f"Paso 2: bilineal: d_y = {a['dy']*100:.2f} cm, a_y = {a['ay']:.3f} g",
            f"Paso 3: β0 = 63.7(a_y d_pi − d_y a_pi)/(a_pi d_pi) = {a['b0']:.1f} %", f"Paso 4: κ = {a['kappa']:.2f} (tipo B) → βeff = κβ0 + 5 = {a['beff']:.1f} %",
            f"Paso 5: SRA = {a['SRA']:.2f}, SRV = {a['SRV']:.2f}", f"Paso 6: nuevo cruce; convergencia en {a['it']} iteraciones",
            f"Punto: d_p = {a['dp']*100:.2f} cm → δ_techo = Γ1·d_p = {a['droof']*100:.1f} cm"]),
           transform=x.transAxes, ha="right", va="top", fontsize=7.6, bbox=dict(fc="white", ec="#cccccc"))
    x.set_xlabel("Sd (cm)"); x.set_ylabel("Sa (g)"); x.legend(fontsize=7.5, loc="lower right")
    x.set_title(f"(a) ATC-40, procedimiento A: δ = {a['droof']*100:.1f} cm, deriva = {a['dmax']*100:.2f} %", fontsize=9.5, loc="left")
    # (b) FEMA 440
    x = ax[0, 1]; T = np.linspace(0.02, 4, 600); Se = DS.espectro(fac, T); Sre = Se / f["B"]
    Sdre = Sre * g * T ** 2 / (4 * math.pi ** 2)
    x.plot(Sd * 100, Sa, color=C_CAP, lw=2, label="espectro de capacidad")
    x.plot(Se * g * T ** 2 / (4 * math.pi ** 2) * 100, Se, color="#a9a9a3", lw=1.2, label="demanda elástica, β = 5 %")
    x.plot(Sdre * 100, Sre, color=C_F, lw=1.3, ls=":", label=f"demanda con βeff = {f['beff']:.1f} % (÷B = {f['B']:.2f})")
    x.plot(Sdre * 100, Sre * f["M"], color=C_F, lw=1.8, label=f"MADRS = M × demanda (M = {f['M']:.2f})")
    smax = Sd[-1] * 1.05
    for TT, lab, ls in ((f["Teff"], "Teff", ":"), (f["Tsec"], "Tsec", "--")):
        sa_line = np.array([0, smax]) * 4 * math.pi ** 2 / (g * TT ** 2); x.plot(np.array([0, smax]) * 100, sa_line, color="#6b6b66", lw=0.8, ls=ls)
        x.text(smax * 100 * 0.55, sa_line[1] * 0.55, f"{lab} = {TT:.3f} s", fontsize=7, rotation=0, color="#6b6b66")
    ap = np.interp(f["dp"], Sd, Sa); x.plot(f["dp"] * 100, ap, "o", color=C_F, ms=9, mec="k")
    x.set_xlim(0, smax * 100); x.set_ylim(0, max(Se.max(), Sa.max()) * 1.1)
    x.text(0.97, 0.97, "\n".join([f"Paso 1: bilineal en d_pi → μ = d_pi/d_y = {f['mu']:.2f}, α = {f['alfa']:.2f}",
            f"Paso 2: T0 = {f['T0']:.3f} s; Teff = [0.2(μ−1)² − 0.038(μ−1)³ + 1]T0 = {f['Teff']:.3f} s",
            f"Paso 3: βeff = 4.9(μ−1)² − 1.1(μ−1)³ + 5 = {f['beff']:.1f} %", f"Paso 4: B = 4/(5.6 − ln βeff) = {f['B']:.2f}",
            f"Paso 5: d = Sa(Teff)/B · Teff² g/4π²; iterar hasta d = d_pi ({f['it']} iter.)", f"Paso 6: M = (Teff/Tsec)² = {f['M']:.2f}: el MADRS corta en d_p",
            f"Punto: d_p = {f['dp']*100:.2f} cm → δ_techo = {f['droof']*100:.1f} cm"]),
           transform=x.transAxes, ha="right", va="top", fontsize=7.6, bbox=dict(fc="white", ec="#cccccc"))
    x.set_xlabel("Sd (cm)"); x.set_ylabel("Sa (g)"); x.legend(fontsize=7.5, loc="lower right")
    x.set_title(f"(b) FEMA 440, linealización equivalente: δ = {f['droof']*100:.1f} cm, deriva = {f['dmax']*100:.2f} %", fontsize=9.5, loc="left")
    # (c) ASCE 41-23
    x = ax[1, 0]; cv = R["curva"][: R["iu"] + 1]; bl = R["bil"]
    x.plot(cv[:, 0] * 100, cv[:, 1], color=C_CAP, lw=2, label="curva de capacidad (pushover)")
    dy = bl["Vy"] / bl["Ke"]; x.plot([0, dy * 100, bl["du"] * 100], [0, bl["Vy"], cv[-1, 1]], color=C_S, ls="--", lw=1.2, label="bilineal ASCE 41 (secante al 0.6 Vy)")
    x.plot([0, 0.6 * bl["Vy"] / c["k0"] * 100], [0, 0.6 * bl["Vy"]], color="#6b6b66", lw=0.8, ls=":", label="rigidez elástica inicial Ki")
    x.axvline(c["droof"] * 100, color=C_S, lw=1.2); x.plot(c["droof"] * 100, c["V"], "o", color=C_S, ms=9, mec="k")
    x.text(0.97, 0.05, "\n".join([f"Paso 1: Ti = {c['Ti']:.3f} s; Te = Ti√(Ki/Ke) = {c['Te']:.3f} s",
            f"Paso 2: Sa(Te) = {c['Sa']:.3f} g (E.030, R = 1)", f"Paso 3: μ_strength = Sa/(Vy/W)·Cm = {c['mu']:.2f} (Cm = {c['Cm']:.1f})",
            f"Paso 4: C0 = Γ1 = {c['C0']:.3f}", f"Paso 5: C1 = 1 + (μ−1)/(a Te²) = {c['C1']:.3f} (a = 60, sitio D)",
            f"Paso 6: C2 = 1 + [(μ−1)/Te]²/800 = {c['C2']:.3f}", f"Paso 7: δt = C0C1C2·Sa·Te²g/4π² = {c['droof']*100:.1f} cm"]),
           transform=x.transAxes, ha="right", va="bottom", fontsize=7.6, bbox=dict(fc="white", ec="#cccccc"))
    x.set_xlabel("desplazamiento de techo (cm)"); x.set_ylabel("cortante basal (tf)"); x.legend(fontsize=7.5, loc="upper left")
    x.set_title(f"(c) ASCE 41-23, método de coeficientes: δt = {c['droof']*100:.1f} cm, deriva = {c['dmax']*100:.2f} %", fontsize=9.5, loc="left")
    # (d) derivas
    x = ax[1, 1]; H = [0.0] + [R["Z"][p] for p in R["NIV"][1:]]; yy = np.repeat(H, 2)[1:-1]
    for e, col, lab in ((a, C_A, "ATC-40"), (f, C_F, "FEMA 440"), (c, C_S, "ASCE 41-23")):
        x.plot(np.repeat(np.array(e["derivas"]) * 100, 2), yy, color=col, lw=2, label=f"{lab}: total")
        x.plot(np.repeat(np.array(e["der_inel"]) * 100, 2), yy, color=col, lw=1.2, ls="--", label=f"{lab}: inelástica")
    th = json.load(open("res_ise/refuerzo/th_original_ff3d_3N.json")) if tag == "ff3d_3N" and s == "DE" else None
    if th: x.plot(np.repeat(np.array(th["drift_est"]) * 100, 2), yy, color="k", lw=1.5, ls="-.", label="tiempo-historia (registro artificial)")
    x.axvline(1.0, color=COL["res"], lw=1); x.text(1.0, H[-1] * 0.98, " IO: total ≤ 1 %", fontsize=7, color=COL["res"])
    x.axvline(0.5, color=COL["res"], lw=1, ls="--"); x.text(0.5, H[-1] * 0.92, " IO: inelástica ≤ 0.5 %", fontsize=7, color=COL["res"])
    x.set_xlim(0, 1.6); x.set_xlabel("deriva de entrepiso (%)"); x.set_ylabel("altura (m)"); x.legend(fontsize=7, loc="lower right")
    niv = lambda e: e["nivel_txt"].replace("Ocupación inmediata", "IO").replace("Control de daño", "DC")
    x.set_title(f"(d) Derivas en el punto de desempeño: ATC-40 {niv(a)}, FEMA 440 {niv(f)}, ASCE 41 {niv(c)}", fontsize=9.5, loc="left")
    fig.suptitle(f"Desempeño paso a paso por tres métodos – {'3' if '3N' in tag else '2'} niveles, base {dict(ff3d="3D con relleno (FreeFEM)", gazetas="Gazetas", empotrado="empotrada")[tag.split('_')[0]]}, {DS.NOMBRE_SISMO[s].lower()}", fontsize=12, x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(f"fig_metodos_ejemplo_{tag}_{s}.png", dpi=150, bbox_inches="tight"); fig.savefig(f"fig_metodos_ejemplo_{tag}_{s}.pdf", bbox_inches="tight"); print("ok ejemplo")

def comparacion():
    casos = [("empotrado_2N", "2N empotrado"), ("gazetas_2N", "2N Gazetas"), ("ff3d_2N", "2N 3D relleno"),
             ("empotrado_3N", "3N empotrado"), ("gazetas_3N", "3N Gazetas"), ("ff3d_3N", "3N 3D relleno"),
             ("ff3d_E1_3N", "3N 3D + E1"), ("ff3d_E12_3N", "3N 3D + E12")]
    met = [("ATC-40", C_A), ("FEMA 440", C_F), ("ASCE 41-23", C_S)]
    fig = plt.figure(figsize=(15, 9.5)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], hspace=0.35, wspace=0.15)
    for j, s in enumerate(("DE", "ME")):
        x = fig.add_subplot(gs[0, j]); w = 0.26
        for k, (m, col) in enumerate(met):
            v = [D[t][s][m]["dmax"] * 100 if D[t][s][m]["ok"] else np.nan for t, _ in casos]
            x.bar(np.arange(len(casos)) + (k - 1) * w, v, w * 0.92, color=col, label=m)
        x.axhline(1.0, color=COL["res"], lw=1, ls="--"); x.text(len(casos) - 0.5, 1.02, "1 % IO/DC", fontsize=7, color=COL["res"], ha="right")
        if s == "DE":
            TR = json.load(open("registros/resumen_th.json")); mapa = {"gazetas": "resortes"}; primero = True
            for i, (t, _) in enumerate(casos):
                base, n = t.rsplit("_", 1); k = f"DE_{mapa.get(base, base)}_{n}"
                if k in TR:
                    v = max(TR[k]["drift_est_prom"]) * 100
                    x.plot(i, v, "kD", ms=6, label="tiempo-historia, 7 registros (promedio)" if primero else None); primero = False
        x.set_xticks(range(len(casos))); x.set_xticklabels([l for _, l in casos], rotation=30, ha="right", fontsize=8)
        x.set_ylabel("deriva máxima de entrepiso (%)"); x.legend(fontsize=7.5, loc="upper left"); x.grid(axis="x", visible=False)
        x.set_title(f"({'ab'[j]}) {DS.NOMBRE_SISMO[s]}: deriva en el punto de desempeño", fontsize=9.5, loc="left")
    # matriz de niveles
    x = fig.add_subplot(gs[1, :]); cols = [(s, m) for s in ("SE", "DE", "ME") for m, _ in met]
    cmap = {0: "#9fd9b9", 1: "#f6d58b", 2: "#f3a76b", 3: "#e06f5a", 4: "#b03a2e"}; corto = {0: "IO", 1: "DC", 2: "LS", 3: "EE", 4: "I"}
    for i, (t, lab) in enumerate(casos):
        for j, (s, m) in enumerate(cols):
            e = D[t][s][m]; nv = e["nivel"]
            req = {"SE": 0, "DE": 0, "ME": 2}[s]; ok = nv <= req
            x.add_patch(Rectangle((j, len(casos) - 1 - i), 1, 1, fc=cmap[nv], ec="white", lw=2))
            txt = corto[nv] + ("" if not e["ok"] else f"\n{e['dmax']*100:.2f} %")
            x.text(j + 0.5, len(casos) - 0.5 - i, txt, ha="center", va="center", fontsize=7.5, fontweight="bold" if not ok else "normal",
                   color="#7a1f14" if not ok else "#1f1f1c")
    x.set_xlim(0, len(cols)); x.set_ylim(0, len(casos)); x.set_yticks(np.arange(len(casos)) + 0.5); x.set_yticklabels([l for _, l in casos][::-1], fontsize=8)
    x.set_xticks(np.arange(len(cols)) + 0.5); x.set_xticklabels([f"{s}\n{m}" for s, m in cols], fontsize=7.5); x.tick_params(length=0)
    for j in (3, 6): x.axvline(j, color="k", lw=1.2)
    x.grid(False)
    for sp in x.spines.values(): sp.set_visible(False)
    x.set_title("(c) Nivel de desempeño (IO: ocupación inmediata, DC: control de daño). Objetivo de edificación esencial: IO en SE y DE, LS en ME; en negrita y rojo, lo que no cumple",
                fontsize=9, loc="left")
    fig.savefig("fig_metodos_comparacion.png", dpi=150, bbox_inches="tight"); fig.savefig("fig_metodos_comparacion.pdf", bbox_inches="tight"); print("ok comparacion")

if __name__ == "__main__":
    ejemplo(); comparacion()

def ejemplo_separado(tag="ff3d_3N", s="DE"):
    """Una figura limpia por método (sin cajas de texto); los pasos van en el texto de la tesis."""
    R = pickle.load(open(os.path.join(RM, f"R_{tag}.pkl"), "rb")); fac = DS.SISMOS[s]
    a, f, c = (D[tag][s][m] for m in ("ATC-40", "FEMA 440", "ASCE 41-23"))
    Sd, Sa = DS.capacidad(R); smax = Sd[-1] * 1.05
    def fin(fig, nombre):
        fig.tight_layout(); fig.savefig(nombre + ".png", dpi=150, bbox_inches="tight"); fig.savefig(nombre + ".pdf", bbox_inches="tight"); plt.close(fig)
    # ATC-40
    fig, x = plt.subplots(figsize=(6.2, 4.4))
    T5, Sd5, Sa5 = DS.demanda_adrs(fac); _, Sdr, Sar = DS.demanda_adrs(fac, a["SRA"], a["SRV"])
    x.plot(Sd * 100, Sa, color=C_CAP, lw=2.2, label="espectro de capacidad")
    x.plot(Sd5 * 100, Sa5, color="#a9a9a3", lw=1.3, label="demanda elástica (β = 5 %)")
    x.plot(Sdr * 100, Sar, color=C_A, lw=1.8, label=f"demanda reducida (βeff = {a['beff']:.1f} %)")
    x.plot([0, a["dy"] * 100, a["dp"] * 100], [0, a["ay"], a["ap"]], color=C_A, ls="--", lw=1.1, label="bilineal de áreas iguales")
    x.plot(a["dy"] * 100, a["ay"], "s", color=C_A, ms=6); x.annotate("(d_y, a_y)", (a["dy"] * 100, a["ay"]), xytext=(-55, 8), textcoords="offset points", fontsize=8, color=C_A)
    x.plot(a["dp"] * 100, a["ap"], "o", color=C_A, ms=10, mec="k", zorder=5)
    x.annotate(f"punto de desempeño\nd_p = {a['dp']*100:.2f} cm, a_p = {a['ap']:.3f} g", (a["dp"] * 100, a["ap"]), xytext=(-150, 60), textcoords="offset points", fontsize=8,
               arrowprops=dict(arrowstyle="-", color="#6b6b66", lw=0.7))
    x.set_xlim(0, smax * 100); x.set_ylim(0, max(Sa5.max(), Sa.max()) * 1.08)
    x.set_xlabel("desplazamiento espectral Sd (cm)"); x.set_ylabel("aceleración espectral Sa (g)"); x.legend(fontsize=8.5, loc="upper right")
    fin(fig, f"fig_metodo_atc40_{tag}_{s}")
    # FEMA 440
    fig, x = plt.subplots(figsize=(6.2, 4.4)); T = np.linspace(0.02, 4, 600); Se = DS.espectro(fac, T); Sre = Se / f["B"]
    Sdre = Sre * g * T ** 2 / (4 * math.pi ** 2)
    x.plot(Sd * 100, Sa, color=C_CAP, lw=2.2, label="espectro de capacidad")
    x.plot(Se * g * T ** 2 / (4 * math.pi ** 2) * 100, Se, color="#a9a9a3", lw=1.3, label="demanda elástica (β = 5 %)")
    x.plot(Sdre * 100, Sre, color=C_F, lw=1.3, ls=":", label=f"demanda con βeff = {f['beff']:.1f} %")
    x.plot(Sdre * 100, Sre * f["M"], color=C_F, lw=2.0, label=f"MADRS (M = {f['M']:.2f})")
    for TT, lab, ls in ((f["Teff"], "T_eff", ":"), (f["Tsec"], "T_sec", "--")):
        sl = np.array([0, smax]) * 4 * math.pi ** 2 / (g * TT ** 2); x.plot(np.array([0, smax]) * 100, sl, color="#6b6b66", lw=0.9, ls=ls, label=f"{lab} = {TT:.3f} s")
    ap = np.interp(f["dp"], Sd, Sa); x.plot(f["dp"] * 100, ap, "o", color=C_F, ms=10, mec="k", zorder=5)
    x.annotate(f"punto de desempeño\nd_p = {f['dp']*100:.2f} cm, a_p = {ap:.3f} g", (f["dp"] * 100, ap), xytext=(-170, -70), textcoords="offset points", fontsize=8,
               arrowprops=dict(arrowstyle="-", color="#6b6b66", lw=0.7))
    x.set_xlim(0, smax * 100); x.set_ylim(0, max(Se.max(), Sa.max()) * 1.08)
    x.set_xlabel("desplazamiento espectral Sd (cm)"); x.set_ylabel("aceleración espectral Sa (g)"); x.legend(fontsize=8.5, loc="upper right")
    fin(fig, f"fig_metodo_fema440_{tag}_{s}")
    # ASCE 41-23
    fig, x = plt.subplots(figsize=(6.2, 4.4)); cv = R["curva"][: R["iu"] + 1]; bl = R["bil"]; dy = bl["Vy"] / bl["Ke"]
    x.plot(cv[:, 0] * 100, cv[:, 1], color=C_CAP, lw=2.2, label="curva de capacidad (pushover)")
    x.plot([0, dy * 100, bl["du"] * 100], [0, bl["Vy"], cv[-1, 1]], color=C_S, ls="--", lw=1.3, label=r"bilineal ($K_e$ secante a $0.6\,V_y$)")
    x.plot([0, 0.6 * bl["Vy"] / c["k0"] * 100], [0, 0.6 * bl["Vy"]], color="#6b6b66", lw=0.9, ls=":", label=r"rigidez elástica inicial $K_i$")
    x.plot(dy * 100, bl["Vy"], "s", color=C_S, ms=6); x.annotate(f"$V_y$ = {bl['Vy']:.0f} tf", (dy * 100, bl["Vy"]), xytext=(-25, 10), textcoords="offset points", fontsize=8, color=C_S)
    x.axvline(c["droof"] * 100, color=C_S, lw=1.0, ls="-."); x.plot(c["droof"] * 100, c["V"], "o", color=C_S, ms=10, mec="k", zorder=5)
    x.annotate(f"desplazamiento objetivo\n$\\delta_t$ = {c['droof']*100:.1f} cm, V = {c['V']:.0f} tf", (c["droof"] * 100, c["V"]), xytext=(15, -50), textcoords="offset points", fontsize=8,
               arrowprops=dict(arrowstyle="-", color="#6b6b66", lw=0.7))
    x.set_xlabel("desplazamiento de techo (cm)"); x.set_ylabel("cortante basal (tf)"); x.legend(fontsize=8.5, loc="upper left"); x.set_ylim(0, cv[:, 1].max() * 1.12)
    fin(fig, f"fig_metodo_asce41_{tag}_{s}")
    # derivas
    fig, x = plt.subplots(figsize=(6.2, 4.4)); H = [0.0] + [R["Z"][p] for p in R["NIV"][1:]]; yy = np.repeat(H, 2)[1:-1]
    for e, col, lab in ((a, C_A, "ATC-40"), (f, C_F, "FEMA 440"), (c, C_S, "ASCE 41-23")):
        x.plot(np.repeat(np.array(e["derivas"]) * 100, 2), yy, color=col, lw=2.2, label=f"{lab}: total ({e['dmax']*100:.2f} %)")
        x.plot(np.repeat(np.array(e["der_inel"]) * 100, 2), yy, color=col, lw=1.2, ls="--", label=f"{lab}: inelástica ({e['dinel']*100:.2f} %)")
    th = "registros/resumen_th.json"
    if s == "DE" and os.path.exists(th) and f"DE_{tag}" in json.load(open(th)):
        t = json.load(open(th))[f"DE_{tag}"]; de = np.array(t["drift_est_prom"])
        x.plot(np.repeat(de * 100, 2), yy, color="k", lw=1.6, ls="-.", label=f"tiempo-historia, 7 registros ({de.max()*100:.2f} %)")
    x.axvline(1.0, color=COL["res"], lw=1.1); x.text(1.01, H[-1] * 0.97, "IO: total ≤ 1 %", fontsize=8, color=COL["res"])
    x.axvline(0.5, color=COL["res"], lw=1.1, ls="--"); x.text(0.51, H[-1] * 0.90, "IO: inelástica ≤ 0.5 %", fontsize=8, color=COL["res"])
    x.set_xlim(0, 1.5); x.set_xlabel("deriva de entrepiso (%)"); x.set_ylabel("altura (m)"); x.legend(fontsize=8, loc="lower right")
    fin(fig, f"fig_metodo_derivas_{tag}_{s}")
    print("ok separadas")

if __name__ == "__main__":
    ejemplo_separado()
