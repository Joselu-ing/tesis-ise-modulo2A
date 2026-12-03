# -*- coding: utf-8 -*-
"""
Objetivo c): desempeño sísmico con el método del espectro de capacidad de ATC-40 (procedimiento A, iterativo),
para los sismos de servicio (SE), diseño (DE) y máximo (ME), y estado de las rótulas con los criterios de
aceptación de la ASCE 41 (Tablas 10-7 y 10-8). Usa los resultados del pushover 2D (res2d/*.pkl).
"""
import math, pickle, json, glob
import numpy as np

g = 9.80665
SITIO = dict(Z=0.25, U=1.0, S=1.30, TP=0.60, TL=2.00)          # E.030-2026, suelo S2 (Vs30 = 350 m/s)
SISMOS = {"SE": 0.5, "DE": 1.0, "ME": 1.25}                     # ATC-40 (1996), sec. 4.2
NOMBRE_SISMO = {"SE": "Sismo de servicio", "DE": "Sismo de diseño", "ME": "Sismo máximo"}
TIPO = "B"                                                      # comportamiento estructural ATC-40, Tabla 8-4
ey = 4200 * 1.25 / 2.0394e6
fce = 210 * 1.5; fyt = 4200 * 1.25

BETA_I = 5.0          # amortiguamiento inherente del sistema (%); con ISE puede ser menor (NIST, 2012)

def C_e030(T, TP, TL):
    if T < 0.2 * TP: return 1 + 7.5 * T / TP
    if T < TP: return 2.5
    if T < TL: return 2.5 * TP / T
    return 2.5 * TP * TL / T ** 2

def espectro(fac, T):
    p = SITIO; return np.array([fac * p["Z"] * p["U"] * C_e030(t, p["TP"], p["TL"]) * p["S"] for t in np.atleast_1d(T)])   # Sa/g

# ------------------------------------------------------------------ espectro de capacidad
def capacidad(R):
    c = R["curva"][: R["iu"] + 1]; W = R["W"]
    Sa = c[:, 1] / W / R["alfa"]; Sd = c[:, 0] / R["PF"]
    return Sd, Sa

def bilineal_atc(Sd, Sa, dpi, Ke):
    """Bilineal ATC-40: rama inicial con Ke, áreas iguales hasta (dpi, api)."""
    api = np.interp(dpi, Sd, Sa); m = Sd <= dpi
    x = np.r_[Sd[m], dpi]; y = np.r_[Sa[m], api]; A = np.trapezoid(y, x)
    # A = 0.5 ay dy + 0.5 (ay + api)(dpi − dy), con ay = Ke dy
    a, b, c = -0.5 * Ke, Ke * dpi, 0.5 * api * dpi - A       # (0.5Ke dy² ... ) despejando dy
    # A = 0.5 Ke dy dpi + 0.5 api dpi − 0.5 api dy  -> dy = (A − 0.5 api dpi) / (0.5 Ke dpi − 0.5 api)
    dy = (A - 0.5 * api * dpi) / (0.5 * Ke * dpi - 0.5 * api)
    dy = min(max(dy, 1e-6), dpi); ay = Ke * dy
    if ay > api:
        # La bilineal de áreas iguales exige ay <= api (rama posterior sin pendiente negativa). Si la igualdad de áreas
        # no tiene solución con esa condición, se usa la bilineal elastoplástica que pasa por (dpi, api): ay = api y
        # dy = api / Ke, que es el límite continuo de la solución de áreas iguales. Si dy >= dpi, el punto es elástico.
        ay = api; dy = min(api / Ke, dpi)
    return dy, ay, api

def amortiguamiento(dy, ay, dpi, api):
    b0 = 63.7 * (ay * dpi - dy * api) / (api * dpi) if dpi > dy else 0.0
    f = (ay * dpi - dy * api) / (api * dpi)
    if TIPO == "A": k = 1.0 if b0 <= 16.25 else 1.13 - 0.51 * f
    elif TIPO == "B": k = 0.67 if b0 <= 25 else 0.845 - 0.446 * f
    else: k = 0.33
    beff = k * b0 + BETA_I
    lim = {"A": (0.33, 0.50), "B": (0.44, 0.56), "C": (0.56, 0.67)}[TIPO]
    SRA = max((3.21 - 0.68 * math.log(beff)) / 2.12, lim[0]); SRV = max((2.31 - 0.41 * math.log(beff)) / 1.65, lim[1])
    # tope: el espectro con el amortiguamiento inherente (1.0 si BETA_I = 5 %; > 1 si el sistema tiene menos)
    SRA0 = (3.21 - 0.68 * math.log(BETA_I)) / 2.12; SRV0 = (2.31 - 0.41 * math.log(BETA_I)) / 1.65
    return b0, k, beff, min(SRA, SRA0), min(SRV, SRV0)

def demanda_adrs(fac, SRA=1.0, SRV=1.0, n=600):
    T = np.linspace(0.02, 4.0, n); Sa = espectro(fac, T)
    # ATC-40: meseta reducida con SRA y rama descendente con SRV; la esquina se corre a TP·SRV/SRA
    meseta = espectro(fac, [SITIO["TP"]])[0]
    Sa = np.minimum(np.where(T < 0.2 * SITIO["TP"], Sa * SRA, SRA * meseta), SRV * Sa)
    Sd = Sa * g * T ** 2 / (4 * math.pi ** 2)
    return T, Sd, Sa

def interseccion(Sd_c, Sa_c, Sd_d, Sa_d):
    """Primer cruce de la capacidad con la demanda (ambas en ADRS)."""
    Sa_dc = np.interp(Sd_c, Sd_d, Sa_d)
    s = Sa_c - Sa_dc
    for i in range(1, len(s)):
        if s[i - 1] < 0 <= s[i] or s[i - 1] > 0 >= s[i]:
            t = s[i - 1] / (s[i - 1] - s[i]); return Sd_c[i - 1] + t * (Sd_c[i] - Sd_c[i - 1])
    return None

def punto_desempeno(R, fac, tol=0.01):
    Sd, Sa = capacidad(R); Ke = R["bil"]["Ke"] / R["W"] / R["alfa"] * R["PF"]     # rigidez efectiva en ADRS (g/m)
    T, Sd5, Sa5 = demanda_adrs(fac)
    dpi = interseccion(Sd, Sa, Sd5, Sa5)
    if dpi is None:                           # la demanda elástica supera la capacidad: se inicia en el desplazamiento igual
        Te = 2 * math.pi * math.sqrt(1 / (Ke * g)); dpi = min(espectro(fac, Te)[0] * g * Te ** 2 / (4 * math.pi ** 2), Sd[-1])
    hist = []
    for it in range(60):
        dy, ay, api = bilineal_atc(Sd, Sa, dpi, Ke)
        b0, k, beff, SRA, SRV = amortiguamiento(dy, ay, dpi, api)
        _, Sdr, Sar = demanda_adrs(fac, SRA, SRV)
        dp = interseccion(Sd, Sa, Sdr, Sar)
        hist.append((dpi, dp, beff))
        if dp is None: return dict(ok=False, motivo="la demanda reducida no corta la capacidad antes del estado último", hist=hist, beff=beff)
        if abs(dp - dpi) <= tol * dpi: break
        dpi = 0.5 * dpi + 0.5 * dp
    else:
        # Sin convergencia: la iteración oscila entre la rama elástica de la bilineal (dy >= dpi, sin amortiguamiento
        # histerético) y la inelástica. Se aplica el procedimiento B de ATC-40: para cada desplazamiento de prueba se
        # reduce la demanda con el amortiguamiento de la bilineal en ese punto y se toma la ordenada de la demanda
        # reducida en ese mismo desplazamiento; el punto de desempeño es el cruce de ese lugar geométrico con la capacidad.
        malla = np.linspace(Sd[1], Sd[-1], 600); prev = None; dp = None
        for d_ in malla:
            dy, ay, api = bilineal_atc(Sd, Sa, d_, Ke); b0, k, beff, SRA, SRV = amortiguamiento(dy, ay, d_, api)
            _, Sdr, Sar = demanda_adrs(fac, SRA, SRV)
            orden = np.argsort(Sdr); Ld = np.interp(d_, Sdr[orden], Sar[orden]); f_ = Ld - api
            if prev is not None and prev[1] > 0 >= f_:
                d0, f0 = prev; dp = d0 + (d_ - d0) * f0 / (f0 - f_); hist.append((d_, dp, beff)); break
            prev = (d_, f_)
        if dp is None:
            return dict(ok=False, motivo="sin convergencia del procedimiento ATC-40", hist=hist, beff=beff)
    ap = np.interp(dp, Sd, Sa); Teff = 2 * math.pi * math.sqrt(dp / (ap * g))
    droof = dp * R["PF"]; i = int(np.searchsorted(R["curva"][:, 0], droof)); i = min(max(i, 1), R["iu"])
    return dict(ok=True, dp=dp, ap=ap, droof=droof, V=float(np.interp(droof, R["curva"][:, 0], R["curva"][:, 1])), paso=i,
                beff=beff, b0=b0, kappa=k, SRA=SRA, SRV=SRV, Teff=Teff, dy=dy, ay=ay, hist=hist)

# ------------------------------------------------------------------ derivas y rótulas
def derivas(R, i, tipo="estructural"):
    """Deriva de entrepiso en el paso i.
    'estructural': descuenta la traslación media de la base de las columnas y el cabeceo rígido de la planta
                   (pendiente de los desplazamientos verticales de la base), como en el tiempo-historia (ise_dinamico.derivas).
    'total':       relativa al terreno (incluye traslación y giro de la cimentación)."""
    z = [0.0] + [R["Z"][p] for p in R["NIV"][1:]]
    if tipo == "total" or "base_w0" not in R:
        ub = 0.0 if tipo == "total" else (np.mean(R["base_u"][i]) if np.ndim(R["base_u"]) else R["base_u"][i]); th = 0.0
    else:
        ub = R["base_u0"][i]; w = np.asarray(R["base_w0"][i]); y = np.asarray(R["base_y0"])
        th = float(np.polyfit(y - y.mean(), w, 1)[0]) if len(y) > 1 and np.ptp(y) > 0 else 0.0
    u = np.r_[ub, R["pisos"][i]]
    return [(u[k + 1] - u[k]) / (z[k + 1] - z[k]) + th for k in range(len(z) - 1)]

def criterios(r, MON):
    m = MON[r["sec"]]
    if r["tipo"] == "VIGA":
        return dict(IO=0.010, LS=0.025, CP=0.050, phiy=1.70 * ey / m["h"])
    nu = r["N"] / (m["A"] * fce * 10); rt = 2 * 0.71e-4 / (m["bw"] * 0.125); VVo = 0.6
    a = max(0.042 - 0.043 * nu + 0.63 * rt - 0.023 * VVo, 0.0)
    b = max(0.5 / (5 + nu / 0.8 / rt * fce / fyt) - 0.01, a)
    return dict(IO=min(0.15 * a, 0.005), LS=0.5 * b, CP=0.7 * b, phiy=2.10 * ey / m["h"], a=a, b=b, nu=nu, rt=rt)

def estados(R, i):
    """0 = elástico, 1 = fluencia (< IO), 2 = IO–LS, 3 = LS–CP, 4 = > CP o εcu alcanzado."""
    st = R["rot"][i]; out = []; thp = []
    if R.get("modelo") == "rotulas":
        import rotulas_etabs as RE
        des, cur, tp = RE.estados_etabs(R, st)
        m = {"A-B": 0, "B-IO": 1, "IO-LS": 2, "LS-CP": 3, ">CP": 4}
        est = np.array([max(m[d], 4 if c in ("D-E", ">E") else 0) for d, c in zip(des, cur)])
        return est, tp
    for k, r in enumerate(R["rotulas"]):
        if "hinge" in r:                                   # híbrido: rótula concentrada de viga (ASCE 41 Tabla 10-7)
            import rotulas_etabs as RE
            h = r["hinge"]; th, M = st[k, 2], st[k, 3]
            tp = max(abs(th) - RE.TH1, 0.0) if abs(M) >= 0.999 * (h["Mp"] if th > 0 else h["Mm"]) or abs(th) > 2 * RE.TH1 else 0.0
            e = 0 if tp <= 1e-6 else 1 if tp < h["IO"] else 2 if tp < h["LS"] else 3 if tp < h["CP"] else 4
            if tp >= h["b"]: e = 4
            out.append(e); thp.append(tp); continue
        c = criterios(r, R["MON"]); es, ec, th = st[k, 0], st[k, 1], abs(st[k, 2])
        tp = max(th - c["phiy"] * r["lp"], 0.0) if es >= ey else 0.0
        if ec >= 1.0 or es >= 0.05 or tp >= c["CP"]: e = 4
        elif tp >= c["LS"]: e = 3
        elif tp >= c["IO"]: e = 2
        elif es >= ey: e = 1
        else: e = 0
        out.append(e); thp.append(tp)
    return np.array(out), np.array(thp)

NIVELES = ["Ocupación inmediata", "Control de daño", "Seguridad de vida", "Estabilidad estructural", "Inestable (más allá de la estabilidad estructural)"]
def nivel_global(dmax, V, W):
    if dmax <= 0.01: return 0
    if dmax <= 0.02: return 1         # control de daño (cumple también seguridad de vida)
    if dmax <= 0.33 * V / W: return 3
    return 4

MAPA_ELEM = {0: 0, 1: 0, 2: 1, 3: 3, 4: 4}     # estado de la rótula más dañada -> nivel ATC-40
def nivel_elementos(est):
    return MAPA_ELEM[int(est.max())]

def evaluar(R):
    out = {}
    for s, fac in SISMOS.items():
        pp = punto_desempeno(R, fac)
        if not pp["ok"]:
            out[s] = dict(pp, nivel=4, nivel_txt=NIVELES[4]); continue
        i = pp["paso"]; d = derivas(R, i); est, thp = estados(R, i)
        ng = nivel_global(max(d), pp["V"], R["W"]); ne = nivel_elementos(est)
        nivel = max(ng, ne)
        out[s] = dict(pp, derivas=d, dmax=max(d), nivel_global=ng, nivel_elem=ne, nivel=nivel, nivel_txt=NIVELES[nivel],
                      n_estado=[int((est == k).sum()) for k in range(5)], estados=est.tolist(), thp=thp.tolist())
    return out

if __name__ == "__main__":
    for f in sorted(glob.glob("res2d/C[1-4]_[XY].pkl")):
        R = pickle.load(open(f, "rb")); E = evaluar(R)
        for s, e in E.items():
            if e["ok"]:
                print(f.split("/")[-1][:-4], s, f"dp={100*e['droof']:.1f} cm V={e['V']:.0f} βeff={e['beff']:.1f} Teff={e['Teff']:.2f} dmax={e['dmax']:.4f} {e['nivel_txt']} rótulas={e['n_estado']}")
            else:
                print(f.split("/")[-1][:-4], s, "SIN PUNTO DE DESEMPEÑO", e["motivo"])
