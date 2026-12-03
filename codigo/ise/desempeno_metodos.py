# -*- coding: utf-8 -*-
"""Desempeño sísmico por tres métodos estáticos no lineales sobre el mismo pushover:
  1. ATC-40 (1996), espectro de capacidad, procedimiento A, con los dos criterios de la Tabla 11-2
     (deriva total y deriva inelástica) y el estado de las rótulas (ASCE 41, Tablas 10-7 y 10-8).
  2. FEMA 440 (2005), linealización equivalente mejorada (cap. 6): periodo y amortiguamiento efectivos en
     función de la ductilidad, reducción B(β) y punto de desempeño por la intersección con el MADRS.
  3. ASCE 41-23, método de coeficientes (sec. 7.4.3.3): δt = C0·C1·C2·Sa·Te²·g/(4π²).
Los tres usan el mismo espectro E.030-2026 (R = 1, U = 1) para SE, DE y ME y los mismos criterios de rótulas."""
import os, sys, json, math, pickle, time, numpy as np
import desempeno as DS

g = DS.g
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "res_ise", "metodos"); os.makedirs(RES, exist_ok=True)
SITE_A = 60.0          # ASCE 41-23 ec. 7-29: a = 60 para clase de sitio D (Vs30 = 180-360 m/s; EMS: Vs30 ~ 350 m/s)

# ------------------------------------------------------------------ pushover y datos comunes
def pushover(n, base, refuerzo=None, caso_ise="relleno50"):
    """base: 'empotrado' | 'gazetas' | 'ff3d'. Guarda y devuelve el diccionario R del pushover."""
    tag = f"{base}{'_' + refuerzo if refuerzo else ''}_{n}N"; f = os.path.join(RES, f"R_{tag}.pkl")
    if os.path.exists(f): return pickle.load(open(f, "rb"))
    import edificio2d as E, pushover2d as P2, ise_freefem as F
    E.REFUERZO.clear(); F.desactivar()
    if refuerzo:
        import refuerzo as RF; E.REFUERZO.update(RF.OPC[refuerzo])
    if base == "ff3d": F.activar(caso_ise)
    I = E.modelo(n, "Y", "rigida" if base == "empotrado" else "ise"); E.modal(I); c = E.pushover(I)
    iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu); bl["causa"] = causa
    R = {k: I[k] for k in ("Z", "NIV", "H", "W", "T", "PF", "alfa", "curva", "pisos", "rot", "base_u", "base_u0", "base_w0", "base_y0", "rotulas")}
    R.update(iu=iu, bil=bl, MON={k: v for k, v in E.MON.items()}, tag=tag, n=n, base=base, refuerzo=refuerzo)
    R["curva"] = np.asarray(R["curva"]); F.desactivar(); E.REFUERZO.clear()
    pickle.dump(R, open(f, "wb")); return R

def paso_de(R, droof):
    i = int(np.searchsorted(R["curva"][:, 0], droof)); return min(max(i, 1), R["iu"])

def derivas_inelasticas(R, i):
    """ATC-40: deriva inelástica = deriva total menos la deriva en el punto de fluencia efectiva de la bilineal."""
    dy_roof = R["bil"]["Vy"] / R["bil"]["Ke"]; iy = paso_de(R, dy_roof)
    dt = np.array(DS.derivas(R, i)); dyl = np.array(DS.derivas(R, iy))
    return dt, np.maximum(dt - dyl, 0.0), dyl

def nivel_atc_global(dt, di, V, W):
    """ATC-40 Tabla 11-2 con los dos criterios (deriva total y deriva inelástica)."""
    dmax, imax = float(np.max(dt)), float(np.max(di))
    if dmax <= 0.01 and imax <= 0.005: return 0
    if dmax <= 0.02 and imax <= 0.015: return 1
    if dmax <= 0.02: return 2                      # seguridad de vida: deriva total 0.02, inelástica sin límite
    if dmax <= 0.33 * V / W: return 3
    return 4

def evaluar_en(R, droof, V):
    i = paso_de(R, droof); dt, di, dyl = derivas_inelasticas(R, i); est, thp = DS.estados(R, i)
    ng = nivel_atc_global(dt, di, V, R["W"]); ne = DS.nivel_elementos(est)
    return dict(paso=i, derivas=dt.tolist(), der_inel=di.tolist(), der_fluencia=dyl.tolist(), dmax=float(dt.max()), dinel=float(di.max()),
                nivel_global=ng, nivel_elem=ne, n_estado=[int((est == k).sum()) for k in range(5)], thp_max=float(np.max(thp)) if len(thp) else 0.0)

# ------------------------------------------------------------------ 1. ATC-40
def atc40(R, fac):
    pp = DS.punto_desempeno(R, fac)
    if not pp["ok"]: return dict(ok=False, motivo=pp["motivo"], nivel=4, nivel_txt=DS.NIVELES[4])
    ev = evaluar_en(R, pp["droof"], pp["V"]); niv = max(ev["nivel_global"], ev["nivel_elem"])
    return dict(ok=True, metodo="ATC-40", droof=pp["droof"], V=pp["V"], Teff=pp["Teff"], beff=pp["beff"], b0=pp["b0"], kappa=pp["kappa"],
                SRA=pp["SRA"], SRV=pp["SRV"], dp=pp["dp"], ap=pp["ap"], dy=pp["dy"], ay=pp["ay"], it=len(pp["hist"]), **ev, nivel=niv, nivel_txt=DS.NIVELES[niv])

# ------------------------------------------------------------------ 2. FEMA 440, linealización equivalente
def fema440_coef(mu, T0, beta0=None):
    """FEMA 440 ecs. 6-5 a 6-10 (coeficientes optimizados para cualquier curva de capacidad)."""
    beta0 = DS.BETA_I if beta0 is None else beta0
    m = mu - 1.0
    if mu < 4.0:
        beff = 4.9 * m ** 2 - 1.1 * m ** 3 + beta0; Teff = (0.20 * m ** 2 - 0.038 * m ** 3 + 1.0) * T0
    elif mu <= 6.5:
        beff = 14.0 + 0.32 * m + beta0; Teff = (0.28 + 0.13 * m + 1.0) * T0
    else:
        Teff = (0.89 * (math.sqrt(m / (1 + 0.05 * (mu - 2))) - 1) + 1.0) * T0
        beff = 19.0 * ((0.64 * m - 1) / (0.64 * m) ** 2) * (Teff / T0) ** 2 + beta0
    return beff, Teff

def B_fema(beff):
    return 4.0 / (5.6 - math.log(beff))           # ec. 6-11, β en %

def fema440(R, fac, tol=0.005):
    Sd, Sa = DS.capacidad(R); Ke = R["bil"]["Ke"] / R["W"] / R["alfa"] * R["PF"]
    T0 = 2 * math.pi * math.sqrt(1 / (Ke * g))                 # periodo inicial de la bilineal (s)
    d = min(DS.espectro(fac, T0)[0] * g * T0 ** 2 / (4 * math.pi ** 2), Sd[-1]); hist = []
    for it in range(80):
        dy, ay, api = DS.bilineal_atc(Sd, Sa, d, Ke)
        mu = max(d / dy, 1.0); alfa = ((api - ay) / (d - dy)) / Ke if d > dy * 1.0001 else 0.0
        beff, Teff = fema440_coef(mu, T0) if mu > 1.0 else (DS.BETA_I, T0)
        B = B_fema(beff); Sa_d = DS.espectro(fac, Teff)[0] / B
        dn = Sa_d * g * Teff ** 2 / (4 * math.pi ** 2)            # desplazamiento de demanda = intersección con el MADRS
        hist.append((d, dn, mu, beff, Teff))
        if dn > Sd[-1] * 1.0001 and it > 5:
            return dict(ok=False, metodo="FEMA 440", motivo="la demanda supera la capacidad última", nivel=4, nivel_txt=DS.NIVELES[4], hist=hist)
        if abs(dn - d) <= tol * d: d = dn; break
        d = 0.5 * d + 0.5 * min(dn, Sd[-1])
    Tsec = 2 * math.pi * math.sqrt(d / (np.interp(d, Sd, Sa) * g)); M = (Teff / Tsec) ** 2
    droof = d * R["PF"]; V = float(np.interp(droof, R["curva"][:, 0], R["curva"][:, 1]))
    # límite de resistencia mínima (FEMA 440 ec. 4-3): solo aplica si la pendiente post-elástica efectiva es negativa
    Rr = DS.espectro(fac, T0)[0] / ay; h = 1 + 0.15 * math.log(T0)
    alfa_e = alfa; Rmax = (d / dy + abs(alfa_e) ** (-h) / 4) if alfa_e < 0 else float("inf")
    ev = evaluar_en(R, droof, V); niv = max(ev["nivel_global"], ev["nivel_elem"])
    return dict(ok=True, metodo="FEMA 440", droof=droof, V=V, dp=d, mu=mu, alfa=alfa, T0=T0, Teff=Teff, Tsec=Tsec, beff=beff, B=B, M=M,
                dy=dy, ay=ay, R=Rr, Rmax=Rmax, it=len(hist), **ev, nivel=niv, nivel_txt=DS.NIVELES[niv], hist=hist)

# ------------------------------------------------------------------ 3. ASCE 41-23, método de coeficientes
def asce41(R, fac):
    c = R["curva"]; bl = R["bil"]; W = R["W"]; n = R["n"]
    Ti = R["T"][0]
    k0 = np.polyfit(c[1:4, 0], c[1:4, 1], 1)[0]                 # rigidez lateral elástica inicial (tangente)
    Te = Ti * math.sqrt(k0 / bl["Ke"])                          # ec. 7-27
    Sa = DS.espectro(fac, Te)[0] * B_fema(5.0) / B_fema(DS.BETA_I)     # espectro al 5 % llevado a β_i (ASCE 41-23 ec. 2-11)
    Cm = 1.0 if (n <= 2 or Te > 1.0) else 0.9                   # Tabla 7-4: pórticos de concreto, 3 o más pisos
    mu_s = Sa / (bl["Vy"] / W) * Cm                             # ec. 7-31
    C0 = R["PF"]                                                # Γ1 con φ_techo = 1 (sec. 7.4.3.3.2, opción 1)
    Tc = min(max(Te, 0.2), 1.0)
    C1 = 1.0 if Te > 1.0 else 1 + (mu_s - 1) / (SITE_A * Tc ** 2)       # ec. 7-29
    C2 = 1.0 if Te > 0.7 else 1 + ((mu_s - 1) / Te) ** 2 / 800           # ec. 7-30
    dt = C0 * C1 * C2 * Sa * Te ** 2 * g / (4 * math.pi ** 2)            # ec. 7-28
    # límite de inestabilidad dinámica (ec. 7-32): solo con pendiente post-elástica negativa
    imax = int(np.argmax(c[: R["iu"] + 1, 1])); alfa_e = -1.0 if imax < R["iu"] and c[R["iu"], 1] < 0.8 * c[imax, 1] else 0.0
    ok = dt <= c[R["iu"], 0]
    if not ok: return dict(ok=False, metodo="ASCE 41-23", motivo="δt supera el desplazamiento último", droof=dt, C0=C0, C1=C1, C2=C2, Te=Te, Sa=Sa, mu=mu_s, nivel=4, nivel_txt=DS.NIVELES[4])
    V = float(np.interp(dt, c[:, 0], c[:, 1])); ev = evaluar_en(R, dt, V)
    # ASCE 41 juzga por elementos; se informa también el nivel global de ATC-40 para comparar
    niv = max(ev["nivel_global"], ev["nivel_elem"])
    return dict(ok=True, metodo="ASCE 41-23", droof=dt, V=V, Ti=Ti, Te=Te, k0=k0, Ke=bl["Ke"], Vy=bl["Vy"], Sa=Sa, Cm=Cm, mu=mu_s,
                C0=C0, C1=C1, C2=C2, **ev, nivel=niv, nivel_txt=DS.NIVELES[niv])

METODOS = {"ATC-40": atc40, "FEMA 440": fema440, "ASCE 41-23": asce41}

def evaluar_todo(R):
    out = {}
    for s, fac in DS.SISMOS.items():
        out[s] = {m: f(R, fac) for m, f in METODOS.items()}
    return out

CASOS = [(2, "empotrado", None), (2, "gazetas", None), (2, "ff3d", None),
         (3, "empotrado", None), (3, "gazetas", None), (3, "ff3d", None), (3, "ff3d", "E1")]

if __name__ == "__main__":
    tabla = {}
    for n, b, rf in CASOS:
        t0 = time.time(); R = pushover(n, b, rf); E = evaluar_todo(R); tabla[R["tag"]] = E
        for s in ("DE", "ME"):
            for m, e in E[s].items():
                if e["ok"]:
                    print(f"{R['tag']:16s} {s} {m:10s} δ={e['droof']*100:5.1f} cm  dmax={e['dmax']*100:4.2f}%  dinel={e['dinel']*100:4.2f}%  rótulas={e['n_estado']}  -> {e['nivel_txt']}", flush=True)
                else: print(f"{R['tag']:16s} {s} {m:10s} sin punto: {e['motivo']}", flush=True)
        print(f"   ({time.time()-t0:.0f} s)", flush=True)
    limpio = {k: {s: {m: {kk: vv for kk, vv in e.items() if kk != "hist"} for m, e in d.items()} for s, d in v.items()} for k, v in tabla.items()}
    json.dump(limpio, open(os.path.join(RES, "comparacion.json"), "w"), indent=1, default=float)
