# -*- coding: utf-8 -*-
"""ISE afinada con FreeFEM: resortes de grupo 3D (16 zapatas, malla corregida) en el fondo de la zapata (pedestal rígido),
amortiguadores NIST y, opcionalmente, movimiento de entrada filtrado por la interacción cinemática (FreeFEM 2D)."""
import os, sys, json, time, pickle, numpy as np
import openseespy.opensees as ops
AQUI = os.path.dirname(os.path.abspath(__file__)); FF = os.path.join(AQUI, "freefem"); sys.path.insert(0, FF)
import edificio2d as E, pushover2d as P2, ise_continuo as C, ise_dinamico as D
import post_estatico3d as P3, post_dinamico2d as PD2
RES = D.RES; g = 9.81

# variantes para la sensibilidad: (malla del grupo, serie aislada para la corrección de malla)
VARIANTES = {"relleno50": ("m3d/rellenoZ_h050", "rellenoZ_aislada"), "relleno25": ("m3d/rellenoZ25_h050", "rellenoZ25_aislada"),
             "relleno": ("m3d/relleno_h050", "relleno_aislada"), "relleno50_H15": ("m3d/rellenoZ_H15_h050", "rellenoZ_aislada"),
             "relleno50_H45": ("m3d/rellenoZ_H45_h050", "rellenoZ_aislada")}
KFAC = 1.0      # factor sobre las rigideces (sensibilidad a Vs: K ~ G ~ Vs^2)
CFAC = 1.0      # factor sobre los amortiguadores de radiación
GAMMA_FREEFEM = 1.65   # γ con el que se generaron las rigideces de FreeFEM (corrida con Df = 2.40 m, E = 13 444.3 tf/m²)

def resortes3d(caso="relleno"):
    """Resortes de grupo 3D con acoplamiento h-giro: 'vacio' = excavación sin relleno (fondo de zapata a Df, d = 0 de
    Gazetas); 'relleno*' = zapata + pedestal embebidos en el relleno compactado (contacto pleno)."""
    if caso == "vacio":
        info, K = P3.corregido("m3d/estrato_h050", 0.5); R = P3.resortes_acoplados(info, K, C.SUELO_C["Df"])
    else:
        malla, serie = VARIANTES[caso]
        info, K, _ = P3.corregido_gen(malla, serie, 0.5, 16); R = P3.resortes_acoplados(info, K, 0.0)
    # FreeFEM se corrió con E = 13 933.2 tf/m² (γ = 1.71 tf/m³). El modelo es elástico lineal con fondo rígido y el relleno
    # tiene G proporcional al del estrato, así que K ∝ E ∝ γ: se escala exactamente al γ actual.
    fg = C.SUELO_C["gamma"] / GAMMA_FREEFEM
    out = {}
    for r in R:
        assert r["p"] not in out
        out[r["p"]] = dict(kh=float(r["kh"]) * KFAC * fg, kv=float(r["kv"]) * KFAC * fg, kr=float(r["kr"]) * KFAC * fg, d=float(r["d"]))
    return out

def activar(caso="relleno"):
    E.RESORTES_OVR.clear(); E.RESORTES_OVR.update(resortes3d(caso)); E.PEDESTAL = 0.0
def desactivar():
    E.RESORTES_OVR.clear(); E.PEDESTAL = 0.0

def transferencia_cinematica():
    """H(f) = u_zapata / u_campo libre (promedio de las tres filas), FreeFEM 2D con bordes periódicos."""
    d = PD2.leer("din_per"); c = PD2.cinematica(d)
    H = np.mean(c[:, 0::3], axis=1) / d["uff"]
    return d["f"], H

def filtrar_fim(acc, dt):
    f0, H = transferencia_cinematica()
    F = np.fft.rfft(acc); f = np.fft.rfftfreq(len(acc), dt)
    Hr = np.interp(f, np.r_[0.0, f0], np.r_[1.0, H.real]); Hi = np.interp(f, np.r_[0.0, f0], np.r_[0.0, H.imag])
    return np.fft.irfft(F * (Hr + 1j * Hi), n=len(acc))

def th_resortes3d(n_niv, acc, dt=D.DT_S, dir_p="Y", xi=0.05):
    info = E.modelo(n_niv, dir_p, "ise")
    T = C.modal_flex(info); f_sis = 1 / T[0]
    tagm = 8_500_000; tage = 8_600_000; idx = 0; rad = {}
    for (n, ng) in info["bases"]:
        p = D._punto_de_base(info, n); k = info["resortes"][p]
        r = D.radiacion_zapata(k["Bx"], k["By"], dir_p, f_sis); w = 2 * np.pi * f_sis
        c = tuple(CFAC * x for x in (2 * r["beta_h"] * k["kh"] / w, 2 * r["beta_v"] * r["alfa_v"] * k["kv"] / w, 2 * r["beta_r"] * r["alfa_r"] * k["kr"] / w))
        idx += 1
        for j in range(3): ops.uniaxialMaterial("Viscous", tagm + 3 * idx + j, max(c[j], 1e-9), 1.0)
        ops.element("zeroLength", tage + idx, ng, n, "-mat", tagm + 3 * idx, tagm + 3 * idx + 1, tagm + 3 * idx + 2, "-dir", 1, 2, 3)
        rad[p] = dict(beta_h=r["beta_h"], beta_v=r["beta_v"], beta_r=r["beta_r"], c=c)
    info["radiacion"] = rad
    a0, a1 = D.rayleigh_coef(xi, 1 / T[0], 1 / T[-1] if len(T) > 1 else 5 / T[0])
    ops.rayleigh(a0, 0.0, 0.0, a1)
    ops.timeSeries("Path", 60, "-dt", dt, "-values", *acc.tolist())
    ops.pattern("UniformExcitation", 60, 1, "-accel", 60)
    D._transitorio()
    return D._bucle(info, len(acc) * dt + 4.0, T=T, base="resortes")

def periodos():
    out = {}
    for n in (2, 3):
        for caso in ("empotrado", "gazetas", "ff3d_vacio", "ff3d_relleno50", "ff3d_relleno"):
            desactivar()
            if caso.startswith("ff3d"): activar(caso.split("_")[1])
            info = E.modelo(n, "Y", "rigida" if caso == "empotrado" else "ise")
            out[f"{caso}_{n}N"] = [float(v) for v in C.modal_flex(info, inicial=False)]     # tangente tras la gravedad
            out[f"{caso}_{n}N_ini"] = [float(v) for v in C.modal_flex(info, inicial=True)]
    desactivar(); return out

def pushover3d(n, caso="relleno"):
    activar(caso)
    I = E.modelo(n, "Y", "ise"); E.modal(I); c = E.pushover(I)
    iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu); bl["causa"] = causa
    desactivar()
    return dict(curva=np.array(c).tolist(), iu=int(iu), bil={k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else (v if isinstance(v, str) else np.asarray(v).tolist()))
                                        for k, v in bl.items() if k != "curva"},
                T=I["T"], base_u=I.get("base_u"))

if __name__ == "__main__":
    caso = sys.argv[1]
    if caso == "periodos":
        P = periodos(); json.dump(P, open(os.path.join(RES, "ff_periodos.json"), "w"), indent=1); print(P)
    elif caso == "pushover":
        n = int(sys.argv[2]); cs = sys.argv[3]; t0 = time.time(); r = pushover3d(n, cs)
        json.dump(r, open(os.path.join(RES, f"po_ff3d_{cs}_{n}N.json"), "w"), default=lambda o: np.asarray(o).tolist())
        print(n, r["bil"].get("Ke"), r["bil"].get("Vmax"), r["bil"].get("du"), f"{time.time()-t0:.0f}s")
    else:          # th n [ffm|fim] [relleno|vacio]
        n = int(sys.argv[2]); entrada = sys.argv[3]; cs = sys.argv[4]; Dd = np.load(os.path.join(RES, "sismo.npz"))
        acc = Dd["sup_fe"] if entrada == "ffm" else filtrar_fim(Dd["sup_fe"], D.DT_S)
        activar(cs); t0 = time.time(); r = th_resortes3d(n, acc)
        np.savez_compressed(os.path.join(RES, f"th_ff3d_{cs}_{entrada}_{n}N.npz"), **{k: v for k, v in r.items() if k != "radiacion"})
        print(f"ff3d {cs} {entrada} {n}N listo en {time.time()-t0:.0f} s ; ok = {r['ok']} ; T = {r['T']}")
