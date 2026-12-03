# -*- coding: utf-8 -*-
"""
desempeno.py — Desempeño sísmico por tres métodos estáticos no lineales sobre el mismo pushover (etapa 2):
  1. ATC-40 (1996), espectro de capacidad, procedimiento A (iterativo); si no converge, procedimiento B.
     Niveles con la Tabla 11-2 (deriva total y deriva inelástica) y con el estado de las rótulas.
  2. FEMA 440 (2005), linealización equivalente mejorada (cap. 6).
  3. ASCE 41-23, método de coeficientes (sec. 7.4.3.3): δt = C0·C1·C2·Sa·Te²·g/(4π²).
Los tres usan el espectro E.030-2026 elástico (R = 1) con U = U_DES, escalado para el sismo de servicio (SE), de diseño (DE)
y máximo (ME). Rótulas: criterios de aceptación de la ASCE 41-23 (Tablas 10-7 y 10-8 de la ASCE 41-17; en la edición 2023 esos parámetros están en la ACI 369.1).
"""
import math
import numpy as np

g = 9.80665
NIVELES = ["Ocupación inmediata", "Control de daño", "Seguridad de vida", "Estabilidad estructural",
           "Inestable (más allá de la estabilidad estructural)"]
NOMBRE_SISMO = {"SE": "Sismo de servicio", "DE": "Sismo de diseño", "ME": "Sismo máximo"}

def config(datos):
    p, nl = datos["E030"], datos["NL"]
    return dict(Z=p["Z"], U=nl["U_DES"], S=p["S"], TP=p["TP"], TL=p["TL"], BETA_I=nl["BETA_I"], TIPO=nl["TIPO_ATC"],
                SITE_A=nl["SITE_A"], SISMOS={"SE": nl["SISMO_SE"], "DE": nl["SISMO_DE"], "ME": nl["SISMO_ME"]},
                VIGA={k: nl[f"VIGA_{k}"] for k in ("IO", "LS", "CP")})

def C_e030(T, TP, TL):
    if T < 0.2 * TP: return 1 + 7.5 * T / TP
    if T < TP: return 2.5
    if T < TL: return 2.5 * TP / T
    return 2.5 * TP * TL / T ** 2

def espectro(c, fac, T):
    return np.array([fac * c["Z"] * c["U"] * C_e030(t, c["TP"], c["TL"]) * c["S"] for t in np.atleast_1d(T)])   # Sa/g

# ------------------------------------------------------------------ espectro de capacidad y ATC-40
def capacidad(R):
    cu = R["curva"][: R["iu"] + 1]
    return cu[:, 0] / R["PF"], cu[:, 1] / R["W"] / R["alfa"]

def bilineal_atc(Sd, Sa, dpi, Ke):
    """Bilineal ATC-40: rama inicial con Ke y áreas iguales hasta (dpi, api)."""
    api = np.interp(dpi, Sd, Sa); m = Sd <= dpi
    A = np.trapezoid(np.r_[Sa[m], api], np.r_[Sd[m], dpi])
    dy = (A - 0.5 * api * dpi) / (0.5 * Ke * dpi - 0.5 * api)
    dy = min(max(dy, 1e-6), dpi); ay = Ke * dy
    if ay > api:
        # Sin solución de áreas iguales con ay <= api: bilineal elastoplástica por (dpi, api), límite continuo de la anterior.
        ay = api; dy = min(api / Ke, dpi)
    return dy, ay, api

def amortiguamiento(c, dy, ay, dpi, api):
    b0 = 63.7 * (ay * dpi - dy * api) / (api * dpi) if dpi > dy else 0.0
    f = (ay * dpi - dy * api) / (api * dpi); T_ = c["TIPO"]
    if T_ == "A": k = 1.0 if b0 <= 16.25 else 1.13 - 0.51 * f
    elif T_ == "B": k = 0.67 if b0 <= 25 else 0.845 - 0.446 * f
    else: k = 0.33
    beff = k * b0 + c["BETA_I"]
    lim = {"A": (0.33, 0.50), "B": (0.44, 0.56), "C": (0.56, 0.67)}[T_]
    SRA = max((3.21 - 0.68 * math.log(beff)) / 2.12, lim[0]); SRV = max((2.31 - 0.41 * math.log(beff)) / 1.65, lim[1])
    SRA0 = (3.21 - 0.68 * math.log(c["BETA_I"])) / 2.12; SRV0 = (2.31 - 0.41 * math.log(c["BETA_I"])) / 1.65
    return b0, k, beff, min(SRA, SRA0), min(SRV, SRV0)

def demanda_adrs(c, fac, SRA=1.0, SRV=1.0, n=600):
    T = np.linspace(0.02, 4.0, n); Sa = espectro(c, fac, T); meseta = espectro(c, fac, [c["TP"]])[0]
    Sa = np.minimum(np.where(T < 0.2 * c["TP"], Sa * SRA, SRA * meseta), SRV * Sa)
    return T, Sa * g * T ** 2 / (4 * math.pi ** 2), Sa

def interseccion(Sd_c, Sa_c, Sd_d, Sa_d):
    s = Sa_c - np.interp(Sd_c, Sd_d, Sa_d)
    for i in range(1, len(s)):
        if s[i - 1] < 0 <= s[i] or s[i - 1] > 0 >= s[i]:
            t = s[i - 1] / (s[i - 1] - s[i]); return Sd_c[i - 1] + t * (Sd_c[i] - Sd_c[i - 1])
    return None

def punto_desempeno(R, c, fac, tol=0.01):
    Sd, Sa = capacidad(R); Ke = R["bil"]["Ke"] / R["W"] / R["alfa"] * R["PF"]
    T, Sd5, Sa5 = demanda_adrs(c, fac); dpi = interseccion(Sd, Sa, Sd5, Sa5)
    if dpi is None:
        Te = 2 * math.pi * math.sqrt(1 / (Ke * g)); dpi = min(espectro(c, fac, Te)[0] * g * Te ** 2 / (4 * math.pi ** 2), Sd[-1])
    hist = []; proc = "A"
    for it in range(60):
        dy, ay, api = bilineal_atc(Sd, Sa, dpi, Ke); b0, k, beff, SRA, SRV = amortiguamiento(c, dy, ay, dpi, api)
        _, Sdr, Sar = demanda_adrs(c, fac, SRA, SRV); dp = interseccion(Sd, Sa, Sdr, Sar); hist.append((dpi, dp, beff))
        if dp is None: return dict(ok=False, motivo="la demanda reducida no corta la capacidad antes del estado último", hist=hist, beff=beff)
        if abs(dp - dpi) <= tol * dpi: break
        dpi = 0.5 * dpi + 0.5 * dp
    else:
        # Sin convergencia (la iteración oscila entre la rama elástica y la inelástica de la bilineal): procedimiento B.
        proc = "B"; malla = np.linspace(Sd[1], Sd[-1], 600); prev = None; dp = None
        for d_ in malla:
            dy, ay, api = bilineal_atc(Sd, Sa, d_, Ke); b0, k, beff, SRA, SRV = amortiguamiento(c, dy, ay, d_, api)
            _, Sdr, Sar = demanda_adrs(c, fac, SRA, SRV); o = np.argsort(Sdr); f_ = np.interp(d_, Sdr[o], Sar[o]) - api
            if prev is not None and prev[1] > 0 >= f_:
                d0, f0 = prev; dp = d0 + (d_ - d0) * f0 / (f0 - f_); hist.append((d_, dp, beff)); break
            prev = (d_, f_)
        if dp is None: return dict(ok=False, motivo="sin convergencia del procedimiento ATC-40", hist=hist, beff=beff)
    ap = np.interp(dp, Sd, Sa); Teff = 2 * math.pi * math.sqrt(dp / (ap * g)); droof = dp * R["PF"]
    return dict(ok=True, dp=dp, ap=ap, droof=droof, V=float(np.interp(droof, R["curva"][:, 0], R["curva"][:, 1])),
                beff=beff, b0=b0, kappa=k, SRA=SRA, SRV=SRV, Teff=Teff, dy=dy, ay=ay, hist=hist, procedimiento=proc)

# ------------------------------------------------------------------ derivas y rótulas
def paso_de(R, droof):
    i = int(np.searchsorted(R["curva"][:, 0], droof)); return min(max(i, 1), R["iu"])

def derivas(R, i, tipo="estructural"):
    """Deriva de entrepiso en el paso i. 'estructural' descuenta la traslación media de la base y el cabeceo rígido de la planta;
    'total' es relativa al terreno."""
    z = [0.0] + [R["Z"][p] for p in R["NIV"][1:]]
    if tipo == "total": ub, th = 0.0, 0.0
    else:
        ub = R["base_u0"][i]; w = np.asarray(R["base_w0"][i]); y = np.asarray(R["base_y0"])
        th = float(np.polyfit(y - y.mean(), w, 1)[0]) if len(y) > 1 and np.ptp(y) > 0 else 0.0
    u = np.r_[ub, R["pisos"][i]]
    return [(u[k + 1] - u[k]) / (z[k + 1] - z[k]) + th for k in range(len(z) - 1)]

def criterios(R, r, c):
    m = R["MON"][r["sec"]]; ey = R["mat"]["ey"]
    if r["tipo"] == "VIGA": return dict(c["VIGA"], phiy=1.70 * ey / m["h"])
    fce, fyt = R["mat"]["fce"], R["mat"]["fyte"]
    nu = r["N"] / (m["A"] * fce * 10); rt = m["rt"]; VVo = R["mat"]["VVo"]
    a = max(0.042 - 0.043 * nu + 0.63 * rt - 0.023 * VVo, 0.0)
    b = max(0.5 / (5 + nu / 0.8 / rt * fce / fyt) - 0.01, a)
    return dict(IO=min(0.15 * a, 0.005), LS=0.5 * b, CP=0.7 * b, phiy=2.10 * ey / m["h"], a=a, b=b, nu=nu, rt=rt)

def estados(R, i, c):
    """Estado de cada rótula en el paso i: 0 elástico, 1 fluencia (< IO), 2 IO–LS, 3 LS–CP, 4 > CP (o εcu / ε acero 0.05)."""
    from .modelo2d import _hinge_tp
    st = R["rot"][i]; out = []; thp = []; ey = R["mat"]["ey"]
    for k, r in enumerate(R["rotulas"]):
        if "hinge" in r:
            h = r["hinge"]; tp = _hinge_tp(r, st[k, 2], st[k, 3])
            e = 0 if tp <= 1e-6 else 1 if tp < h["IO"] else 2 if tp < h["LS"] else 3 if tp < h["CP"] else 4
            if tp >= h["b"]: e = 4
            out.append(e); thp.append(tp); continue
        cr = criterios(R, r, c); es, ec, th = st[k, 0], st[k, 1], abs(st[k, 2])
        tp = max(th - cr["phiy"] * r["lp"], 0.0) if es >= ey else 0.0
        if ec >= 1.0 or es >= 0.05 or tp >= cr["CP"]: e = 4
        elif tp >= cr["LS"]: e = 3
        elif tp >= cr["IO"]: e = 2
        elif es >= ey: e = 1
        else: e = 0
        out.append(e); thp.append(tp)
    return np.array(out), np.array(thp)

MAPA_ELEM = {0: 0, 1: 0, 2: 1, 3: 3, 4: 4}     # estado de la rótula más dañada -> nivel ATC-40

def derivas_inelasticas(R, i):
    iy = paso_de(R, R["bil"]["Vy"] / R["bil"]["Ke"])
    dt = np.array(derivas(R, i)); dyl = np.array(derivas(R, iy))
    return dt, np.maximum(dt - dyl, 0.0), dyl

def nivel_global(dt, di, V, W):
    """ATC-40, Tabla 11-2, con la deriva total y la deriva inelástica."""
    dmax, imax = float(np.max(dt)), float(np.max(di))
    if dmax <= 0.01 and imax <= 0.005: return 0
    if dmax <= 0.02 and imax <= 0.015: return 1
    if dmax <= 0.02: return 2
    if dmax <= 0.33 * V / W: return 3
    return 4

def evaluar_en(R, c, droof, V):
    i = paso_de(R, droof); dt, di, dyl = derivas_inelasticas(R, i); est, thp = estados(R, i, c)
    ng = nivel_global(dt, di, V, R["W"]); ne = MAPA_ELEM[int(est.max())]
    return dict(paso=i, derivas=dt.tolist(), der_inel=di.tolist(), dmax=float(dt.max()), dinel=float(di.max()), nivel_global=ng,
                nivel_elem=ne, n_estado=[int((est == k).sum()) for k in range(5)], estados=est.tolist(),
                thp_max=float(np.max(thp)) if len(thp) else 0.0)

# ------------------------------------------------------------------ los tres métodos
def atc40(R, c, fac):
    pp = punto_desempeno(R, c, fac)
    if not pp["ok"]: return dict(ok=False, metodo="ATC-40", motivo=pp["motivo"], nivel=4, nivel_txt=NIVELES[4])
    ev = evaluar_en(R, c, pp["droof"], pp["V"]); niv = max(ev["nivel_global"], ev["nivel_elem"])
    return dict(ok=True, metodo="ATC-40", **{k: pp[k] for k in ("droof", "V", "Teff", "beff", "b0", "kappa", "SRA", "SRV", "dp", "ap",
                                                                 "dy", "ay", "procedimiento")}, it=len(pp["hist"]), **ev, nivel=niv,
                nivel_txt=NIVELES[niv])

def fema440_coef(mu, T0, beta0):
    """FEMA 440, ecs. 6-5 a 6-10 (coeficientes para cualquier curva de capacidad)."""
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
    return 4.0 / (5.6 - math.log(beff))           # FEMA 440, ec. 6-11 (β en %)

def fema440(R, c, fac, tol=0.005):
    Sd, Sa = capacidad(R); Ke = R["bil"]["Ke"] / R["W"] / R["alfa"] * R["PF"]
    T0 = 2 * math.pi * math.sqrt(1 / (Ke * g))
    d = min(espectro(c, fac, T0)[0] * g * T0 ** 2 / (4 * math.pi ** 2), Sd[-1]); hist = []
    for it in range(80):
        dy, ay, api = bilineal_atc(Sd, Sa, d, Ke)
        mu = max(d / dy, 1.0)
        beff, Teff = fema440_coef(mu, T0, c["BETA_I"]) if mu > 1.0 else (c["BETA_I"], T0)
        B = B_fema(beff); dn = espectro(c, fac, Teff)[0] / B * g * Teff ** 2 / (4 * math.pi ** 2); hist.append((d, dn, mu, beff, Teff))
        if dn > Sd[-1] * 1.0001 and it > 5:
            return dict(ok=False, metodo="FEMA 440", motivo="la demanda supera la capacidad última", nivel=4, nivel_txt=NIVELES[4])
        if abs(dn - d) <= tol * d: d = dn; break
        d = 0.5 * d + 0.5 * min(dn, Sd[-1])
    droof = d * R["PF"]; V = float(np.interp(droof, R["curva"][:, 0], R["curva"][:, 1]))
    ev = evaluar_en(R, c, droof, V); niv = max(ev["nivel_global"], ev["nivel_elem"])
    return dict(ok=True, metodo="FEMA 440", droof=droof, V=V, dp=d, mu=mu, T0=T0, Teff=Teff, beff=beff, B=B, dy=dy, ay=ay,
                it=len(hist), **ev, nivel=niv, nivel_txt=NIVELES[niv])

def asce41(R, c, fac):
    cu = R["curva"]; bl = R["bil"]; W = R["W"]; n = R["n"]; Ti = R["T"][0]
    k0 = np.polyfit(cu[1:4, 0], cu[1:4, 1], 1)[0]
    Te = Ti * math.sqrt(k0 / bl["Ke"])                                       # ec. 7-28
    Sa = espectro(c, fac, Te)[0] * B_fema(5.0) / B_fema(c["BETA_I"])
    Cm = 1.0 if (n <= 2 or Te > 1.0) else 0.9                                # Tabla 7-4 (pórticos de concreto)
    mu_s = Sa / (bl["Vy"] / W) * Cm                                          # ec. 7-32
    C0 = R["PF"]; Tc = min(max(Te, 0.2), 1.0)
    C1 = 1.0 if Te > 1.0 else 1 + (mu_s - 1) / (c["SITE_A"] * Tc ** 2)        # ec. 7-30
    C2 = 1.0 if Te > 0.7 else 1 + ((mu_s - 1) / Te) ** 2 / 800                 # ec. 7-31
    dt = C0 * C1 * C2 * Sa * Te ** 2 * g / (4 * math.pi ** 2)                 # ec. 7-29
    if dt > cu[R["iu"], 0]:
        return dict(ok=False, metodo="ASCE 41-23", motivo="δt supera el desplazamiento último", droof=dt, C0=C0, C1=C1, C2=C2, Te=Te,
                    Sa=Sa, mu=mu_s, nivel=4, nivel_txt=NIVELES[4])
    V = float(np.interp(dt, cu[:, 0], cu[:, 1])); ev = evaluar_en(R, c, dt, V); niv = max(ev["nivel_global"], ev["nivel_elem"])
    return dict(ok=True, metodo="ASCE 41-23", droof=dt, V=V, Ti=Ti, Te=Te, k0=k0, Ke=bl["Ke"], Vy=bl["Vy"], Sa=Sa, Cm=Cm, mu=mu_s,
                C0=C0, C1=C1, C2=C2, **ev, nivel=niv, nivel_txt=NIVELES[niv])

METODOS = {"ATC-40": atc40, "FEMA 440": fema440, "ASCE 41-23": asce41}

def evaluar(R, c):
    """{sismo: {método: resultado}} para SE, DE y ME."""
    return {s: {m: f(R, c, fac) for m, f in METODOS.items()} for s, fac in c["SISMOS"].items()}

def tabla(resultados):
    """Tabla resumen (pandas) de varios casos: {etiqueta: evaluar(...)}."""
    import pandas as pd
    filas = []
    for tag, E in resultados.items():
        for s, d in E.items():
            for m, e in d.items():
                filas.append(dict(Caso=tag, Sismo=s, Método=m, **({"δ techo (cm)": 100 * e["droof"], "V (tf)": e["V"],
                                  "Deriva máx. (%)": 100 * e["dmax"], "Deriva inelástica (%)": 100 * e["dinel"],
                                  "Rótulas IO-LS": e["n_estado"][2], "Rótulas LS-CP": e["n_estado"][3], "Rótulas > CP": e["n_estado"][4]}
                                  if e["ok"] else {"δ techo (cm)": None}), Nivel=e["nivel_txt"]))
    return pd.DataFrame(filas)
