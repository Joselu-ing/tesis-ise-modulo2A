# -*- coding: utf-8 -*-
"""Figuras del tratamiento de registros paso a paso, del conjunto y del escalamiento E.030-2026."""
import os, sys, json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import registros as R, ise_teoria as TE
from scipy.signal import butter, sosfreqz
COL = TE.COL; g = 9.81; DT = R.DT
C1, C2, CG = "#2a78d6", "#eda100", "#8a8a84"

def guardar(fig, nombre, carpeta):
    os.makedirs(carpeta, exist_ok=True)
    fig.savefig(os.path.join(carpeta, nombre + ".png"), dpi=150, bbox_inches="tight")
    fig.savefig(os.path.join(carpeta, nombre + ".pdf"), bbox_inches="tight"); plt.close(fig)

def fig_paso_a_paso(reg, k, carpeta):
    """Seis paneles: crudo vs corregido (a, v, d), Fourier con filtro y ruido, Husid y recorte, espectros."""
    c = reg["comp"][k]; et = c["etapas"]
    a0 = et["remuestreado"]; t0 = np.arange(len(a0)) * DT
    fig, ax = plt.subplots(3, 2, figsize=(14, 10.5))
    # (a) aceleración
    x = ax[0, 0]; x.plot(t0, a0 / g, color=CG, lw=0.6, label=f"remuestreado (dt orig. = {et['dt_orig']:.4f} s)")
    x.plot(t0, et["corregido"] / g, color=C1, lw=0.6, label="corregido y filtrado")
    x.axvspan(*et["recorte"], color=COL["con"], alpha=0.08, label="ventana útil (recorte)")
    x.axvline(et["n_pre"] * DT, color="k", lw=0.6, ls=":"); x.text(et["n_pre"] * DT, x.get_ylim()[1] * 0.9, " fin pre-evento", fontsize=7)
    x.set_ylabel("aceleración (g)"); x.set_xlabel("tiempo (s)"); x.legend(fontsize=7, loc="upper right")
    x.set_title("(a) Pasos 1-4: lectura, remuestreo, línea base y filtrado", fontsize=9.5, loc="left")
    # (b) velocidad y desplazamiento por integración en la ventana útil: sin corregir derivan
    x = ax[0, 1]; i0 = int(round(et["recorte"][0] / DT)); af = c["acc"]; tw = et["recorte"][0] + np.arange(len(af)) * DT
    ar = a0[i0:i0 + len(af)]; vr = np.cumsum(ar) * DT; dr = np.cumsum(vr) * DT
    vc = np.cumsum(af) * DT; dc = np.cumsum(vc) * DT
    x.plot(tw, dr * 100, color=CG, lw=0.9, label="desplazamiento sin corregir")
    x.plot(tw, dc * 100, color=C1, lw=1.0, label="desplazamiento corregido")
    x2 = x.twinx(); x2.plot(tw, vc * 100, color=C2, lw=0.6, alpha=0.8, label="velocidad corregida"); x2.set_ylabel("velocidad (cm/s)", color=C2)
    x.set_ylabel("desplazamiento (cm)"); x.set_xlabel("tiempo (s)")
    lim = 2.5 * max(abs(dc).max() * 100, 1); x.set_ylim(-lim, lim)
    x.legend(fontsize=7, loc="upper left"); x2.legend(fontsize=7, loc="lower right")
    x.set_title("(b) Paso 5: integración; la corrección de línea base elimina la deriva", fontsize=9.5, loc="left")
    # (c) Fourier, ruido y filtro
    x = ax[1, 0]; f, A = R.fourier(et["linea_base"], DT); x.loglog(f[1:], A[1:], color=CG, lw=0.5, label="antes del filtro")
    f2, A2 = R.fourier(et["corregido"], DT); x.loglog(f2[1:], A2[1:], color=C1, lw=0.5, label="después del filtro")
    npre = et["n_pre"]
    if npre > int(5 / DT):
        fr, Ar = R.fourier(et["linea_base"][:npre], DT); x.loglog(fr[1:], Ar[1:] * np.sqrt(len(et["linea_base"]) / npre), color="#c0392b", lw=0.6, label="ruido pre-evento (escalado)")
    sos = butter(4, [et["f1"], min(et["f2"], 0.45 / DT)], btype="band", fs=1 / DT, output="sos")
    ww, h = sosfreqz(sos, worN=4096, fs=1 / DT); x3 = x.twinx(); x3.semilogx(ww[1:], np.abs(h[1:]) ** 2, color="k", lw=1.0, ls="--", label="filtro (fase cero) |H|²")
    x3.set_ylim(0, 1.1); x3.set_ylabel("|H|²")
    x.axvline(et["f1"], color="k", lw=0.5, ls=":"); x.axvline(et["f2"], color="k", lw=0.5, ls=":")
    x.set_xlim(0.03, 50); x.set_xlabel("frecuencia (Hz)"); x.set_ylabel("amplitud de Fourier (m/s)")
    x.legend(fontsize=7, loc="lower left"); x3.legend(fontsize=7, loc="lower right")
    x.set_title(f"(c) Paso 4: Butterworth orden 4, {et['f1']:.2f}-{et['f2']:.0f} Hz", fontsize=9.5, loc="left")
    # (d) Husid
    x = ax[1, 1]; Ia = R.arias(et["corregido"], DT); t1 = np.arange(len(Ia)) * DT
    x.plot(t1, Ia / Ia[-1] * 100, color=C1); p = c["par"]
    i5, i95 = np.searchsorted(Ia, 0.05 * Ia[-1]), np.searchsorted(Ia, 0.95 * Ia[-1])
    x.axhline(5, color=CG, lw=0.6, ls=":"); x.axhline(95, color=CG, lw=0.6, ls=":")
    x.axvspan(i5 * DT, i95 * DT, color=C2, alpha=0.15, label=f"D5-95 = {p['D595']:.1f} s")
    x.axvspan(*et["recorte"], color=COL["con"], alpha=0.08, label=f"ventana útil = {et['recorte'][1]-et['recorte'][0]:.1f} s")
    x.set_xlabel("tiempo (s)"); x.set_ylabel("intensidad de Arias acumulada (%)"); x.legend(fontsize=7, loc="lower right")
    x.set_title(f"(d) Paso 6: gráfico de Husid; Ia = {p['Ia']:.3f} m/s", fontsize=9.5, loc="left")
    # (e) registro final
    x = ax[2, 0]; af = c["acc"]; tf = np.arange(len(af)) * DT
    v = np.cumsum(af) * DT; d = np.cumsum(v) * DT
    x.plot(tf, af / g, color=C1, lw=0.6); x.set_ylabel("aceleración (g)"); x.set_xlabel("tiempo (s)")
    x.text(0.01, 0.95, f"PGA = {p['PGA']:.3f} g   PGV = {p['PGV']:.1f} cm/s   PGD = {p['PGD']:.1f} cm   Tm = {p['Tm']:.2f} s",
           transform=x.transAxes, fontsize=8, va="top")
    x.set_title("(e) Registro procesado y recortado (sin escalar)", fontsize=9.5, loc="left")
    # (f) espectros
    x = ax[2, 1]; Sc = R.D.espectro_resp(R.remuestrear(et["crudo"], et["dt_orig"]) - np.mean(et["crudo"]), DT, R.TT) / g
    x.plot(R.TT, Sc, color=CG, lw=1.0, label="crudo (sin media)"); x.plot(R.TT, c["Sa"], color=C1, lw=1.4, label="procesado")
    x.set_xscale("log"); x.set_xlabel("periodo T (s)"); x.set_ylabel("Sa (g), ξ = 5 %"); x.legend(fontsize=7)
    x.set_title("(f) Paso 7: espectro de respuesta; el filtrado no altera la banda útil", fontsize=9.5, loc="left")
    fig.suptitle(f"Tratamiento del registro {reg['id']}: {reg['sismo']} ({reg.get('fecha','')}), estación {reg.get('estacion','')}, componente {k}",
                 fontsize=11.5, x=0.01, ha="left")
    fig.tight_layout(); guardar(fig, f"fig_reg_{reg['id']}_{k}".replace("/", "-"), carpeta)

def fig_conjunto(conj, esc, carpeta):
    n = len(conj); fig, ax = plt.subplots(n, 2, figsize=(14, 1.55 * n + 0.8), sharex=True)
    ax = np.atleast_2d(ax)
    tmax = max(len(c["acc"]) for r in conj for c in r["comp"].values()) * DT
    for i, (r, f) in enumerate(zip(conj, esc["fac"])):
        for j, (k, c) in enumerate(r["comp"].items()):
            t = np.arange(len(c["acc"])) * DT; x = ax[i, j]
            x.plot(t, c["acc"] * f / g, color=C1 if j == 0 else C2, lw=0.5)
            x.text(0.005, 0.92, f"{r['id']} {r['sismo']} – {k}: PGA esc. = {c['par']['PGA']*f:.2f} g (×{f:.2f})", transform=x.transAxes, fontsize=7.5, va="top")
            m = abs(c["acc"] * f / g).max() * 1.15; x.set_ylim(-m, m); x.set_xlim(0, tmax)
    ax[-1, 0].set_xlabel("tiempo (s)"); ax[-1, 1].set_xlabel("tiempo (s)")
    fig.supylabel("aceleración (g)", fontsize=10)
    fig.suptitle("Conjunto de registros procesados y escalados (componentes horizontales)", fontsize=11.5, x=0.01, ha="left")
    fig.tight_layout(); guardar(fig, "fig_reg_conjunto", carpeta)

def fig_escalamiento(conj, esc, carpeta, T_ref):
    T = R.TT; fig, ax = plt.subplots(1, 2, figsize=(14, 5.3))
    x = ax[0]
    for r, s in zip(conj, esc["srss"]):
        x.plot(T, s, lw=0.8, alpha=0.8, label=r["id"])
    x.plot(T, R.objetivo(T, esc["U"]), color="k", lw=2, label="E.030-2026, R = 1")
    x.set_xscale("log"); x.set_xlabel("periodo T (s)"); x.set_ylabel("Sa SRSS (g)"); x.legend(fontsize=7, ncol=2)
    x.set_title("(a) Espectros SRSS de los registros procesados, sin escalar", fontsize=9.5, loc="left")
    x = ax[1]
    for r, s, f in zip(conj, esc["srss"], esc["fac"]): x.plot(T, s * f, lw=0.6, color=CG, alpha=0.8)
    x.plot([], [], lw=0.6, color=CG, label="SRSS escalados (7 pares)")
    x.plot(T, esc["prom"], color=C1, lw=2.2, label="promedio de los SRSS escalados")
    x.plot(T, esc["obj"], color="k", lw=1.8, label=f"objetivo: espectro E.030 con R = 1 (U = {esc['U']:g})")
    x.axvspan(esc["Tmin"], esc["Tmax"], color=COL["con"], alpha=0.12, label=f"0.2T-1.5T = {esc['Tmin']:.2f}-{esc['Tmax']:.2f} s")
    for i_, (lab, tt) in enumerate(sorted(T_ref.items(), key=lambda z: z[1])): x.axvline(tt, color=CG, lw=0.6, ls=":"); x.text(tt, 0.05 + 0.12 * (i_ % 3), lab, fontsize=6.5, rotation=90)
    x.set_xscale("log"); x.set_xlabel("periodo T (s)"); x.set_ylabel("Sa (g)"); x.legend(fontsize=7.5, loc="upper right")
    x.set_title(f"(b) Paso 8: escalamiento Art. 47.5; mín. promedio/objetivo en el rango = {esc['min_ratio']:.3f}", fontsize=9.5, loc="left")
    fig.tight_layout(); guardar(fig, "fig_reg_escalamiento", carpeta)

def tabla(conj, esc):
    filas = []
    for r, f in zip(conj, esc["fac"]):
        cs = list(r["comp"].values())
        filas.append(dict(id=r["id"], sismo=r["sismo"], fecha=r.get("fecha", ""), Mw=r.get("Mw", ""), estacion=r.get("estacion", ""),
                          PGA=[c["par"]["PGA"] for c in cs], PGV=[c["par"]["PGV"] for c in cs], D595=[c["par"]["D595"] for c in cs],
                          Tm=[c["par"]["Tm"] for c in cs], f1=[c["etapas"]["f1"] for c in cs], fac=f))
    return filas
