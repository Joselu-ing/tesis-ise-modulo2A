# -*- coding: utf-8 -*-
"""
ISE dinámica: sismo compatible con el espectro E.030-2026 (sismo de diseño, S2) en la superficie libre,
deconvolución a la roca con la columna de suelo, y análisis tiempo-historia de tres modelos:
  (1) EMPOTRADO  : base rígida, entrada = movimiento de campo libre en superficie (FFM)
  (2) RESORTES   : subestructura, resortes de Pais-Kausel/Gazetas + amortiguadores de radiación (NIST GCR 12-917-21),
                   entrada = FFM (no incluye la interacción cinemática)
  (3) CONTINUO   : método directo, el suelo como medio continuo; entrada en la roca (incluye ISE inercial y cinemática)
"""
import math, json, os, sys, time
import numpy as np
import openseespy.opensees as ops
import edificio2d as E
import pushover2d as P2
import ise_continuo as C
import desempeno as DS

g = 9.80665
AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "res_ise"); os.makedirs(RES, exist_ok=True)
DT = 0.005            # paso de integración
DT_S = 0.01           # paso del registro

# ------------------------------------------------------------------ espectro de respuesta
def espectro_resp(acc, dt, T, xi=0.05):
    """Pseudo-aceleración espectral (m/s²) por el método exacto de Nigam y Jennings (lineal a trozos)."""
    T = np.atleast_1d(T); w = 2 * np.pi / T; wd = w * np.sqrt(1 - xi ** 2)
    e = np.exp(-xi * w * dt); s, c = np.sin(wd * dt), np.cos(wd * dt)
    a11 = e * (xi * w / wd * s + c); a12 = e * s / wd
    a21 = -e * w / np.sqrt(1 - xi ** 2) * s; a22 = e * (c - xi * w / wd * s)
    t1 = (2 * xi ** 2 - 1) / (w ** 2 * dt); t2 = 2 * xi / (w ** 3 * dt)
    b11 = e * ((t1 + xi / w) * s / wd + (t2 + 1 / w ** 2) * c) - t2
    b12 = -e * (t1 * s / wd + t2 * c) - 1 / w ** 2 + t2
    b21 = e * ((t1 + xi / w) * (c - xi * w / wd * s) - (t2 + 1 / w ** 2) * (wd * s + xi * w * c)) + 1 / (w ** 2 * dt)
    b22 = -e * (t1 * (c - xi * w / wd * s) - t2 * (wd * s + xi * w * c)) - 1 / (w ** 2 * dt)
    u = np.zeros_like(w); v = np.zeros_like(w); umax = np.zeros_like(w)
    for i in range(len(acc) - 1):
        p0, p1 = -acc[i], -acc[i + 1]
        u, v = a11 * u + a12 * v + b11 * p0 + b12 * p1, a21 * u + a22 * v + b21 * p0 + b22 * p1
        umax = np.maximum(umax, np.abs(u))
    return w ** 2 * umax

def espectro_E030(T, fac=1.0):
    return DS.espectro(fac, T) * g          # m/s², E.030-2026, Z = 0.25, U = 1, S2 (S = 1.30, Tp = 0.6 s, TL = 2.0 s)

# ------------------------------------------------------------------ sismo sintético compatible con el espectro
def sismo_sintetico(dur=30.0, dt=DT_S, semilla=7, n_iter=25, fac=1.0, t1=3.0, t2=15.0, c_dec=0.25):
    """Ruido blanco modulado por una envolvente trapezoidal (subida cuadrática 0–t1, fase intensa t1–t2,
    decaimiento exponencial; Jennings et al., 1968) y ajustado iterativamente al espectro E.030 en el dominio
    de la frecuencia. Fase intensa de 12 s, coherente con sismos de subducción de la costa peruana."""
    rng = np.random.default_rng(semilla)
    t = np.arange(0, dur, dt); n = len(t)
    env = np.where(t < t1, (t / t1) ** 2, np.where(t <= t2, 1.0, np.exp(-c_dec * (t - t2))))
    acc = rng.standard_normal(n) * env
    Tm = np.logspace(np.log10(0.04), np.log10(4.0), 70); Sobj = espectro_E030(Tm, fac)
    f = np.fft.rfftfreq(n, dt)
    for it in range(n_iter):
        S = espectro_resp(acc, dt, Tm)
        r = Sobj / S
        fr = np.interp(f, (1 / Tm)[::-1], r[::-1], left=r[-1], right=r[0])
        A = np.fft.rfft(acc) * fr
        A[f > 25] = 0.0; A[f < 0.1] = 0.0
        acc = np.fft.irfft(A, n) * np.minimum(1.0, 1.05 * env / max(env.max(), 1e-9) + 0.0)
    acc = corregir_linea_base(acc, dt)
    S = espectro_resp(acc, dt, Tm)
    return t, acc, Tm, S, Sobj

def corregir_linea_base(acc, dt):
    t = np.arange(len(acc)) * dt
    v = np.cumsum(acc) * dt; d = np.cumsum(v) * dt
    p = np.polyfit(t, d, 3)                      # se resta un polinomio cúbico en desplazamiento
    dcorr = np.polyval(np.polyder(np.polyder(p)), t)
    return acc - dcorr

# ------------------------------------------------------------------ amortiguamiento de Rayleigh
def rayleigh_coef(xi, f1, f2):
    w1, w2 = 2 * np.pi * f1, 2 * np.pi * f2
    a0 = 2 * xi * w1 * w2 / (w1 + w2); a1 = 2 * xi / (w1 + w2)
    return a0, a1

# ------------------------------------------------------------------ columna 1D: campo libre y deconvolución
def correr_columna(acc_roca, dt=DT_S, s=C.SUELO_C):
    """Columna de campo libre con base flexible; entrada = aceleración del afloramiento rocoso. Devuelve la
    aceleración en superficie (FFM) y la del fondo del estrato."""
    M = C.columna_1D(s)
    P = M["P"]
    a0, a1 = rayleigh_coef(s["xi"], P["Vs"] / (4 * s["H"]), 10.0)
    ops.rayleigh(a0, 0.0, 0.0, a1)           # comprometida (lineal: igual a la inicial)
    C.liberar_base(M)                         # sin gravedad: reacciones nulas
    v = np.cumsum(acc_roca) * dt              # velocidad del afloramiento
    ops.timeSeries("Path", 50, "-dt", dt, "-values", *v.tolist())
    ops.pattern("Plain", 50, 50)
    for n, A in M["base"]:
        ops.load(n, P["rho_r"] * s["Vs_r"] * A, 0.0)
    top = C.ntag(0, 0, M["nz"]); bot = C.ntag(0, M["nz"] - 1, M["nz"])
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-10, 10); ops.algorithm("Linear")
    ops.integrator("Newmark", 0.5, 0.25); ops.analysis("Transient")
    nst = int(round(len(acc_roca) * dt / DT)); a_top, a_bot = [], []
    for i in range(nst):
        ops.analyze(1, DT)
        if i % int(round(dt / DT)) == int(round(dt / DT)) - 1:
            a_top.append(ops.nodeAccel(top, 1)); a_bot.append(ops.nodeAccel(bot, 1))
    return np.array(a_top), np.array(a_bot)

def deconvolucion(acc_sup, dt=DT_S, n_iter=3):
    """Busca la señal en el afloramiento rocoso cuya respuesta en superficie sea acc_sup (sistema lineal:
    corrección espectral compleja, 2-3 iteraciones)."""
    n = len(acc_sup); f = np.fft.rfftfreq(n, dt)
    Fobj = np.fft.rfft(acc_sup); roca = acc_sup.copy() * 0.5
    for it in range(n_iter):
        sup, _ = correr_columna(roca, dt)
        sup = sup[:n] if len(sup) >= n else np.r_[sup, np.zeros(n - len(sup))]
        Fs = np.fft.rfft(sup); Fr = np.fft.rfft(roca)
        Hf = Fs / np.where(np.abs(Fr) > 1e-12, Fr, 1e-12)
        Hf = np.where(np.abs(Hf) < 0.2, 0.2 * Hf / np.maximum(np.abs(Hf), 1e-12), Hf)
        # filtro pasa-bajos 10-15 Hz: el amortiguamiento de Rayleigh sobreamortigua las altas frecuencias y la
        # deconvolución las amplificaría artificialmente (Kramer, 1996); no afecta el rango estructural (< 10 Hz)
        taper = np.where(f <= 10, 1.0, np.where(f >= 15, 0.0, 0.5 * (1 + np.cos(np.pi * (f - 10) / 5))))
        Fr_new = Fobj / Hf * taper
        roca = np.fft.irfft(Fr_new, n)
        err = np.linalg.norm(sup - acc_sup) / np.linalg.norm(acc_sup)
        print(f"   deconvolución it {it}: error relativo en superficie = {err:.3f}", flush=True)
    return roca

# ------------------------------------------------------------------ amortiguadores de radiación (NIST GCR 12-917-21)
def radiacion_zapata(Bx, By, dir_p, f_sis, s=C.SUELO_C):
    """Coeficientes de amortiguamiento de radiación (c_h, c_v, c_r) a la frecuencia del sistema, NIST GCR 12-917-21,
    Tablas 2-2 y 2-3 (Pais y Kausel, 1988), semidimensiones B ≤ L. Devuelve también β y α dinámicos."""
    Pp = C.props(s); G = Pp["G"]; nu = s["nu"]; Vs = Pp["Vs"]
    L, B = max(Bx, By) / 2, min(Bx, By) / 2; r = L / B
    psi = min(math.sqrt(2 * (1 - nu) / (1 - 2 * nu)), 2.5)
    a0 = 2 * math.pi * f_sis * B / Vs
    Kz = G * B / (1 - nu) * (3.1 * r ** 0.75 + 1.6)
    Ky = G * B / (2 - nu) * (6.8 * r ** 0.65 + 0.8 * r + 1.6)
    Kx = G * B / (2 - nu) * (6.8 * r ** 0.65 + 2.4)
    Kxx = G * B ** 3 / (1 - nu) * (3.2 * r + 0.8)
    Kyy = G * B ** 3 / (1 - nu) * (3.73 * r ** 2.4 + 0.27)
    az = 1 - (0.4 + 0.2 / r) * a0 ** 2 / (10 / (1 + 3 * (r - 1)) + a0 ** 2)
    axx = 1 - (0.55 + 0.01 * math.sqrt(r - 1)) * a0 ** 2 / (2.4 - 0.4 / r ** 3 + a0 ** 2)
    ayy = 1 - 0.55 * a0 ** 2 / (0.6 + 1.4 / r ** 3 + a0 ** 2)
    bz = 4 * psi * r / (Kz / (G * B)) * a0 / (2 * az)
    by = 4 * r / (Ky / (G * B)) * a0 / 2
    bx = 4 * r / (Kx / (G * B)) * a0 / 2
    bxx = (4 * psi / 3) * r * a0 ** 2 / ((Kxx / (G * B ** 3)) * (2.2 - 0.4 / r ** 3 + a0 ** 2)) * a0 / (2 * axx)
    byy = (4 * psi / 3) * r ** 3 * a0 ** 2 / ((Kyy / (G * B ** 3)) * (1.8 / (1 + 1.75 * (r - 1)) + a0 ** 2)) * a0 / (2 * ayy)
    k = P2.resortes_zapata(Bx, By, dir_p, dict(P2.SUELO, G_G0=s["G_G0"]))   # resortes del modelo (con empotramiento)
    largo_en_dir = (Bx >= By) if dir_p == "X" else (By > Bx)
    bh, br, ar = (bx, byy, ayy) if largo_en_dir else (by, bxx, axx)
    w = 2 * math.pi * f_sis
    return dict(a0=a0, beta_h=bh, beta_v=bz, beta_r=br, alfa_v=az, alfa_r=ar,
                c_h=2 * bh * k["kh"] / w, c_v=2 * bz * az * k["kv"] / w, c_r=2 * br * ar * k["kr"] / w,
                k=k)

# ------------------------------------------------------------------ utilidades de registro
def cortante_basal(info):
    V = 0.0
    for (p, piso, x0), (ni, nj, tags) in info["colnudos"].items():
        if piso == info["NIV"][1]:
            V += ops.eleResponse(tags[0], "globalForce")[0]
    return -V

def nudos_maestros(info): return [info["MAE"][p] for p in info["NIV"][1:]]

def _transitorio(alg="Newton"):
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-6, 30); ops.algorithm(alg)
    ops.integrator("Newmark", 0.5, 0.25); ops.analysis("Transient")

def _paso(dt):
    ok = ops.analyze(1, dt)
    if ok != 0:
        for alg, sub in (("KrylovNewton", 2), ("ModifiedNewton", 4), ("NewtonLineSearch", 8)):
            ops.algorithm(alg); ok = ops.analyze(sub, dt / sub); ops.algorithm("Newton")
            if ok == 0: break
    return ok

# ------------------------------------------------------------------ análisis tiempo-historia
def th_estructura(n_niv, base, acc_ffm, dt=DT_S, dir_p="Y", f_sis=None, xi=0.05):
    """EMPOTRADO o RESORTES (+ amortiguadores) con excitación uniforme = campo libre."""
    info = E.modelo(n_niv, dir_p, "rigida" if base == "empotrado" else "ise")
    T = C.modal_flex(info); T1 = T[0]
    if base == "resortes":
        f_sis = f_sis or 1 / T1
        rad = {p: radiacion_zapata(kk["Bx"], kk["By"], dir_p, f_sis) for p, kk in info["resortes"].items()}
        # amortiguadores en paralelo con cada resorte (mismo par de nudos)
        tagm = 8_500_000; tage = 8_600_000; idx = 0
        for (n, ng) in info["bases"]:
            # punto de la zapata: se busca por coordenadas
            p = _punto_de_base(info, n)
            r = rad[p]; idx += 1
            ops.uniaxialMaterial("Viscous", tagm + 3 * idx, r["c_h"], 1.0)
            ops.uniaxialMaterial("Viscous", tagm + 3 * idx + 1, r["c_v"], 1.0)
            ops.uniaxialMaterial("Viscous", tagm + 3 * idx + 2, r["c_r"], 1.0)
            ops.element("zeroLength", tage + idx, ng, n, "-mat", tagm + 3 * idx, tagm + 3 * idx + 1, tagm + 3 * idx + 2,
                        "-dir", 1, 2, 3)
        info["radiacion"] = {p: {k: v for k, v in r.items() if k != "k"} for p, r in rad.items()}
    # Rayleigh 5 % en el modo 1 y en el último modo lateral del modelo condensado
    a0, a1 = rayleigh_coef(xi, 1 / T[0], 1 / T[-1] if len(T) > 1 else 5 / T[0])
    ops.rayleigh(a0, 0.0, 0.0, a1)
    ops.timeSeries("Path", 60, "-dt", dt, "-values", *acc_ffm.tolist())
    ops.pattern("UniformExcitation", 60, 1, "-accel", 60)
    _transitorio()
    return _bucle(info, len(acc_ffm) * dt + 4.0, T=T, base=base)

def _punto_de_base(info, n):
    x = info["XZ"][n][0]; x0s = dict(info["marcos"])
    eje, x0 = max(((e, v) for e, v in info["marcos"] if v <= x + 1e-6), key=lambda t: t[1])
    sl = x - x0
    for p, (px, py) in C.PUNTOS.items():
        if eje == p: return p
        if info["dir"] == "Y" and eje in E.EJES_X and abs(px - E.EJES_X[eje]) < 1e-6 and abs(py - sl) < 1e-6: return p
        if info["dir"] == "X" and eje in E.EJES_Y and abs(py - E.EJES_Y[eje]) < 1e-6 and abs(px - sl) < 1e-6: return p
    raise KeyError(n)

def th_continuo(n_niv, acc_roca, dt=DT_S, dir_p="Y", xi_e=0.05, guardar_campo=True):
    info = C.modelo_continuo(n_niv, dir_p, con_masa=True, base_flexible=True)
    M = info["M"]; P = M["P"]; s = C.SUELO_C
    T = C.modal_flex(info)
    C.liberar_base(M)
    # amortiguamiento por regiones: suelo 3 % (Ts y 10 Hz), estructura 5 % (modo 1 y último lateral)
    as0, as1 = rayleigh_coef(s["xi"], P["Vs"] / (4 * s["H"]), 10.0)
    ae0, ae1 = rayleigh_coef(xi_e, 1 / T[0], 1 / T[-1])
    soil = set(M["eles"])
    estr = [e for e in ops.getEleTags() if e not in soil and not (3_000_000 <= e < 3_100_000) and not (4_000_000 <= e < 4_100_000)]
    ops.region(1, "-ele", *M["eles"], "-rayleigh", as0, 0.0, 0.0, as1)
    ops.region(2, "-ele", *estr, "-rayleigh", 0.0, 0.0, 0.0, ae1)
    ops.region(3, "-node", *nudos_maestros(info), *[z["F"] for z in info["ZAP"]], "-rayleigh", ae0, 0.0, 0.0, 0.0)
    v = np.cumsum(acc_roca) * dt
    ops.timeSeries("Path", 70, "-dt", dt, "-values", *v.tolist())
    ops.pattern("Plain", 70, 70)
    for n, A in M["base"]:
        ops.load(n, P["rho_r"] * s["Vs_r"] * A, 0.0)
    _transitorio()
    return _bucle(info, len(acc_roca) * dt + 4.0, T=T, base="continuo", guardar_campo=guardar_campo)

def derivas(res):
    """Deriva total (relativa al suelo) y estructural (descontando la traslación media de la base de las columnas y el
    cabeceo rígido de la planta, pendiente de los desplazamientos verticales de la base). Devuelve (total, estructural)."""
    u = np.asarray(res["u"]); H = np.asarray(res["H"]); uu = np.c_[np.zeros(len(u)), u]
    tot = np.abs(np.diff(uu, axis=1) / np.diff(H)[None, :]).max(axis=0)
    if "ub" not in res or len(np.atleast_1d(res["ub"])) == 0: return tot, tot
    ub = np.asarray(res["ub"]); wb = np.asarray(res["wb"]); yb = np.asarray(res["yb"])
    A = np.c_[yb - yb.mean(), np.ones_like(yb)]; th = np.linalg.lstsq(A, wb.T, rcond=None)[0][0]     # giro rígido (rad)
    us = np.c_[ub, u]; ds = np.diff(us, axis=1) / np.diff(H)[None, :] + th[:, None]                  # w = θ·y -> u_z+ = -θ·z
    return tot, np.abs(ds).max(axis=0)

def _bucle(info, dur, T, base, guardar_campo=False):
    maes = nudos_maestros(info); nst = int(round(dur / DT)); k_reg = int(round(DT_S / DT))
    out = dict(t=[], u=[], a=[], V=[], drift=[], ok=True)
    cont = base == "continuo"
    if cont:
        M = info["M"]; nz = M["nz"]
        ff = C.ntag(0, 0, nz)                                   # campo libre: borde lateral (periódico) en superficie
        out.update(uff=[], aff=[], aF=[], uF=[], rF=[], campo=[], t_campo=[])
        Fn = [z["F"] for z in info["ZAP"]]
        soil_nodes = [C.ntag(i, j, nz) for i in range(M["nx"]) for j in range(nz)]
    # nudos de la base de las columnas (z = 0) para la deriva estructural (sin traslación ni cabeceo rígido de la base)
    bnod = []
    if not cont and info.get("bases"):
        for (nr, ng) in info["bases"]:
            n0 = nr - 950000 if nr >= 950000 else nr; bnod.append((n0, info["XZ"][n0][0]))
        out.update(ub=[], wb=[])
    t0 = time.time()
    for i in range(nst):
        if _paso(DT) != 0:
            out["ok"] = False; print("   no converge en t =", (i + 1) * DT, flush=True); break
        if (i + 1) % k_reg == 0:
            out["t"].append((i + 1) * DT)
            u = [ops.nodeDisp(m, 1) for m in maes]
            out["u"].append(u); out["a"].append([ops.nodeAccel(m, 1) for m in maes])
            out["V"].append(cortante_basal(info))
            if bnod:
                out["ub"].append(np.mean([ops.nodeDisp(b, 1) for b, _ in bnod])); out["wb"].append([ops.nodeDisp(b, 2) for b, _ in bnod])
            if cont:
                out["uff"].append(ops.nodeDisp(ff, 1)); out["aff"].append(ops.nodeAccel(ff, 1))
                out["aF"].append([ops.nodeAccel(f, 1) for f in Fn]); out["uF"].append([ops.nodeDisp(f, 1) for f in Fn])
                out["rF"].append([ops.nodeDisp(f, 3) for f in Fn])
                if guardar_campo and (i + 1) % (5 * k_reg) == 0:
                    out["campo"].append(np.array([ops.nodeDisp(nd) for nd in soil_nodes], dtype=np.float32))
                    out["t_campo"].append((i + 1) * DT)
        if (i + 1) % 1000 == 0:
            print(f"   {base}: t = {(i + 1) * DT:5.1f} s  ({time.time() - t0:5.0f} s)", flush=True)
    res = {k: np.array(v) for k, v in out.items() if k not in ("ok",)}
    res["ok"] = out["ok"]; res["T"] = np.array(T)
    res["H"] = np.array([0.0] + [sum(h for _, h in P2.datos(info["n_niv"])["PISOS"][:k + 1]) for k in range(info["n_niv"])])
    if cont:
        res["xs"] = info["M"]["xs"]; res["zs"] = info["M"]["zs"]; res["t_eq"] = info["t_eq"]
        res["filas_s"] = np.array([z["fila"]["s"] for z in info["ZAP"]])
    if bnod: res["yb"] = np.array([y for _, y in bnod])
    if "radiacion" in info: res["radiacion"] = json.dumps(info["radiacion"])
    return res

# ------------------------------------------------------------------ programa
if __name__ == "__main__":
    caso = sys.argv[1]
    if caso == "sismo":
        t, acc_s, Tm, S, Sobj = sismo_sintetico()
        print("PGA superficie = %.3f g" % (abs(acc_s).max() / g))
        roca = deconvolucion(acc_s)
        sup, bot = correr_columna(roca)
        np.savez(os.path.join(RES, "sismo.npz"), t=t, acc_sup=acc_s, acc_roca=roca, sup_fe=sup[:len(t)], Tm=Tm, S=S, Sobj=Sobj)
        print("PGA roca = %.3f g ; PGA superficie FE = %.3f g" % (abs(roca).max() / g, abs(sup).max() / g))
    else:
        n = int(sys.argv[2]); D = np.load(os.path.join(RES, "sismo.npz"))
        t0 = time.time()
        if caso == "continuo":
            r = th_continuo(n, D["acc_roca"])
        else:
            r = th_estructura(n, caso, D["sup_fe"])
        np.savez_compressed(os.path.join(RES, f"th_{caso}_{n}N.npz"), **r)
        print(f"{caso} {n}N listo en {time.time() - t0:.0f} s ; ok = {r['ok']} ; T = {r['T']}")
