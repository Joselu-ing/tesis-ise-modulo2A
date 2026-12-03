# -*- coding: utf-8 -*-
"""Tratamiento de registros sísmicos reales para el análisis tiempo-historia (E.030-2026, Arts. 46-49).

Pasos (cada uno queda documentado en el diccionario del registro y en las figuras):
  1. Lectura del archivo crudo (CISMID/REDACIS, IGP, PEER .AT2, una o varias columnas) y conversión a m/s².
  2. Remuestreo a dt = 0.01 s si el paso original es otro (interpolación de Fourier, sin aliasing).
  3. Corrección de línea base: se resta la media del tramo pre-evento y una tendencia lineal.
  4. Filtrado pasa banda Butterworth de orden 4, acausal (fase cero), con relleno de ceros y ventana coseno.
     Esquinas por defecto 0.10 Hz y 25 Hz (las del CISMID: 0.04 s - 10 s); la esquina baja se sube si el
     cociente señal/ruido de Fourier lo exige.
  5. Corrección final de línea base en desplazamiento (polinomio de orden 3) para que v y d terminen en cero.
  6. Recorte a la duración útil: de t(0.1 % Arias) - 2 s a t(98 % Arias) + 5 s.
  7. Parámetros: PGA, PGV, PGD, intensidad de Arias, duración significativa D5-95, periodo medio Tm,
     espectro de respuesta (5 %).
  8. Escalamiento E.030-2026 Art. 47.5: espectro SRSS de las dos componentes, un mismo factor para ambas;
     en 0.2T-1.5T el promedio de los SRSS escalados no debe ser menor que el espectro de diseño con R = 1.
     Procedimiento en dos etapas: (a) cada par se normaliza a la forma espectral (mínimos cuadrados en
     logaritmos en el rango), (b) un factor común lleva el promedio por encima del objetivo en todo el rango.
"""
import os, re, json, glob, numpy as np
from scipy.signal import butter, sosfiltfilt
import ise_dinamico as D, desempeno as DS

g = 9.81
DT = D.DT_S
CARPETA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "registros")
TT = np.logspace(np.log10(0.02), np.log10(4.0), 90)           # periodos de los espectros

# ------------------------------------------------------------------ 1. lectura
UNIDADES = [(r"\bcm\s*/\s*s\s*\*?\*?\s*2|\bcm/s2|\bgal\b|cm/seg", 0.01), (r"\bm\s*/\s*s\s*\*?\*?\s*2|\bm/s2", 1.0),
            (r"\bmm\s*/\s*s", 0.001), (r"units?\s+of\s+g|\bin\s+g\b|\(g\)|\bg\b", g)]

def _numeros(linea):
    try: return [float(v.replace("D", "E")) for v in linea.replace(",", " ").split()]
    except ValueError: return None

def leer(ruta, unidad=None, dt=None):
    """Devuelve dict(componentes={nombre: acc m/s²}, dt, cabecera, formato). Detecta formato, dt y unidades."""
    txt = open(ruta, errors="replace").read(); lineas = txt.splitlines()
    cab = []; datos = []; i0 = None
    for i, l in enumerate(lineas):
        v = _numeros(l)
        if v and len(v) >= 1 and i0 is None:
            # bloque numérico: al menos 20 líneas seguidas con el mismo número de columnas
            nxt = [_numeros(x) for x in lineas[i:i + 20]]
            if all(x and len(x) == len(v) for x in nxt) and len(nxt) == 20: i0 = i
        if i0 is None: cab.append(l)
    if i0 is None: raise ValueError(f"no se encontró un bloque numérico en {ruta}")
    for l in lineas[i0:]:
        v = _numeros(l)
        if v is None or not v: break
        datos.append(v)
    A = np.array([r for r in datos if len(r) == len(datos[0])])
    cabtxt = "\n".join(cab); low = cabtxt.lower()
    fmt = "columnas"
    # PEER .AT2: NPTS, DT en la cabecera, 5 valores por línea en g
    m = re.search(r"npts\s*=\s*(\d+)\s*,?\s*dt\s*=\s*([\d.Ee+-]+)", low)
    if m:
        fmt = "PEER AT2"; dt = dt or float(m.group(2)); serie = A.ravel()[: int(m.group(1))]
        comps = {os.path.splitext(os.path.basename(ruta))[0]: serie * g}
        return dict(componentes=comps, dt=dt, cabecera=cabtxt, formato=fmt, unidad="g")
    # paso de tiempo desde la cabecera
    if dt is None:
        m = re.search(r"(muestreo|sampling|frecuencia)[^\n\d]*([\d.]+)\s*(hz|sps|m/s)", low)
        if m: dt = 1.0 / float(m.group(2))
        m2 = re.search(r"(intervalo|delta|dt|paso)[^\n\d]*([\d.]+(?:e[-+]?\d+)?)\s*(s|seg)?", low)
        if dt is None and m2 and 0.001 <= float(m2.group(2)) <= 0.05: dt = float(m2.group(2))
    cols = A.T
    # columna de tiempo: monótona con paso constante
    if cols.shape[0] >= 2:
        d0 = np.diff(cols[0])
        if np.all(d0 > 0) and np.std(d0) < 1e-3 * np.mean(d0):
            dt = dt or float(np.mean(d0)); cols = cols[1:]
    if dt is None: raise ValueError(f"no se pudo determinar dt en {ruta}; indíquelo con dt=")
    # unidades
    if unidad is None:
        for pat, f in UNIDADES:
            if re.search(pat, low): unidad = f; break
    if unidad is None:      # heurística por magnitud del pico
        pk = np.abs(cols).max(); unidad = 0.01 if pk > 20 else (g if pk < 3 else 1.0)
    # nombres de componentes
    nombres = None
    for l in cab[::-1]:
        tok = re.findall(r"\b(EW|E-W|EO|E-O|NS|N-S|UD|U-D|V|Z|N\d{2}[EW]|S\d{2}[EW]|L|T|HNE|HNN|HNZ)\b", l.upper())
        if len(tok) >= cols.shape[0]: nombres = tok[-cols.shape[0]:]; break
    nombres = nombres or [f"C{k+1}" for k in range(cols.shape[0])]
    comps = {n: c * unidad for n, c in zip(nombres, cols)}
    return dict(componentes=comps, dt=dt, cabecera=cabtxt, formato=fmt, unidad={0.01: "cm/s²", 1.0: "m/s²", g: "g", 0.001: "mm/s²"}.get(unidad, str(unidad)))

def es_vertical(nombre):
    return nombre.upper().replace("-", "") in ("UD", "V", "Z", "HNZ")

# ------------------------------------------------------------------ 2-6. procesamiento
def remuestrear(acc, dt, dt_new=DT):
    if abs(dt - dt_new) < 1e-9: return acc
    n = len(acc); n2 = int(round(n * dt / dt_new))
    F = np.fft.rfft(acc); m = n2 // 2 + 1
    F2 = np.zeros(m, complex); k = min(m, len(F)); F2[:k] = F[:k]
    return np.fft.irfft(F2, n=n2) * n2 / n

def arias(acc, dt):
    Ia = np.pi / (2 * g) * np.cumsum(acc ** 2) * dt
    return Ia

def fourier(acc, dt):
    f = np.fft.rfftfreq(len(acc), dt); A = np.abs(np.fft.rfft(acc)) * dt
    return f, A

def snr_esquina(acc, dt, n_pre, f_min=0.05, f_def=0.10):
    """Esquina baja por cociente señal/ruido (ruido = tramo pre-evento): menor f con SNR > 3 sostenido."""
    if n_pre < int(5 / dt): return f_def        # sin pre-evento (registros digitalizados): esquina por defecto
    ruido = acc[:n_pre]; f_s, A_s = fourier(acc, dt); f_r, A_r = fourier(ruido, dt)
    A_r = np.interp(f_s, f_r, A_r) * np.sqrt(len(acc) / n_pre)
    ok = (A_s > 3 * A_r)
    for i in np.where(f_s >= f_min)[0]:
        if ok[i:i + 20].all(): return min(max(f_def, f_s[i]), 0.25)      # tope 0.25 Hz (T = 4 s)
    return f_def

def procesar(acc_crudo, dt, f1=None, f2=25.0, n_pre=None):
    """Devuelve dict con cada etapa (para las figuras) y la aceleración final en m/s² con dt = DT."""
    et = {"crudo": acc_crudo.copy(), "dt_orig": dt}
    a = remuestrear(acc_crudo, dt); et["remuestreado"] = a.copy()
    # pre-evento: hasta que se alcanza el 0.05 % de Arias (o 2 s)
    Ia = arias(a, DT); i_pre = int(np.searchsorted(Ia, 5e-4 * Ia[-1]))
    n_pre = n_pre if n_pre is not None else max(int(1.0 / DT), i_pre - int(1.0 / DT))
    a = a - (a[:n_pre].mean() if n_pre > 10 else a.mean())
    t = np.arange(len(a)) * DT; p = np.polyfit(t, a, 1); a = a - np.polyval(p, t)
    et["linea_base"] = a.copy(); et["n_pre"] = n_pre
    f1 = f1 or snr_esquina(a, DT, n_pre)
    # filtro acausal con relleno de ceros (Boore, 2005) y ventana coseno de 1 s en los extremos
    w = np.ones(len(a)); nt = int(1.0 / DT); c = 0.5 * (1 - np.cos(np.linspace(0, np.pi, nt)))
    w[:nt] = c; w[-nt:] = c[::-1]
    npad = int(1.5 * 4 / f1 / DT)
    ap = np.r_[np.zeros(npad), a * w, np.zeros(npad)]
    sos = butter(4, [f1, min(f2, 0.45 / DT)], btype="band", fs=1 / DT, output="sos")
    af = sosfiltfilt(sos, ap)[npad:-npad]
    et["filtrado"] = af.copy(); et["f1"] = f1; et["f2"] = f2
    af = D.corregir_linea_base(af, DT); et["corregido"] = af.copy()
    Ia = arias(af, DT); i0 = max(0, int(np.searchsorted(Ia, 1e-3 * Ia[-1])) - int(2 / DT))
    i1 = min(len(af), int(np.searchsorted(Ia, 0.98 * Ia[-1])) + int(5 / DT))
    af = af[i0:i1]; af = af * np.r_[np.ones(len(af) - int(1 / DT)), np.linspace(1, 0, int(1 / DT))]
    af = linea_base_polinomio(af, DT)
    et["final"] = af; et["recorte"] = (i0 * DT, i1 * DT)
    return et

def linea_base_polinomio(acc, dt, orden=6):
    """Paso 5b: ajusta d(t) = sum_{k=2..orden} c_k t^k (sin términos 0 y 1: el registro parte del reposo) por mínimos
    cuadrados y resta su segunda derivada a la aceleración; la velocidad y el desplazamiento finales quedan ~0."""
    t = np.arange(len(acc)) * dt; tn = t / t[-1]
    d = np.cumsum(np.cumsum(acc) * dt) * dt
    v = np.cumsum(acc) * dt; ks = range(2, orden + 1)
    X = np.vstack([tn ** k for k in ks]).T
    # condiciones finales impuestas con peso alto: d(T) y v(T) del polinomio iguales a las del registro
    w = 1e3 * np.sqrt(len(t))
    Xf = np.vstack([[w * 1.0 for k in ks], [w * k / t[-1] for k in ks]])
    c, *_ = np.linalg.lstsq(np.vstack([X, Xf]), np.r_[d, w * d[-1], w * v[-1]], rcond=None)
    corr = sum(ck * k * (k - 1) * tn ** (k - 2) for ck, k in zip(c, range(2, orden + 1))) / t[-1] ** 2
    return acc - corr

def parametros(acc, dt=DT):
    v = np.cumsum(acc) * dt; d = np.cumsum(v) * dt; Ia = arias(acc, dt)
    t5, t95 = np.searchsorted(Ia, 0.05 * Ia[-1]) * dt, np.searchsorted(Ia, 0.95 * Ia[-1]) * dt
    f, A = fourier(acc, dt); m = (f >= 0.25) & (f <= 20)
    Tm = np.sum(A[m] ** 2 / f[m]) / np.sum(A[m] ** 2)
    return dict(PGA=float(abs(acc).max() / g), PGV=float(abs(v).max() * 100), PGD=float(abs(d).max() * 100),
                Ia=float(Ia[-1]), D595=float(t95 - t5), Tm=float(Tm), dur=float(len(acc) * dt))

# ------------------------------------------------------------------ 8. escalamiento E.030-2026 Art. 47.5
def objetivo(T, U=1.0):
    return DS.espectro(1.0, T) * U          # Sa/g con R = 1 (SITIO: Z = 0.25, S2); U = 1.5 para la verificación normativa

def escalar(pares, Tmin, Tmax, U=1.0, T=TT):
    """pares: lista de dict(Sa1, Sa2) en g sobre T. Devuelve factores, promedio SRSS escalado y objetivo."""
    m = (T >= Tmin - 1e-9) & (T <= Tmax + 1e-9); obj = objetivo(T, U)
    srss = [np.sqrt(p["Sa1"] ** 2 + p["Sa2"] ** 2) for p in pares]
    f_ind = [float(np.exp(np.mean(np.log(obj[m] / s[m])))) for s in srss]           # etapa (a)
    prom = np.mean([f * s for f, s in zip(f_ind, srss)], axis=0)
    f_com = max(1.0, float(np.max(obj[m] / prom[m])))                               # etapa (b)
    fac = [f * f_com for f in f_ind]
    prom = np.mean([f * s for f, s in zip(fac, srss)], axis=0)
    return dict(fac=fac, f_ind=f_ind, f_com=f_com, srss=srss, prom=prom, obj=obj, Tmin=Tmin, Tmax=Tmax, U=U,
                min_ratio=float(np.min(prom[m] / obj[m])))

# ------------------------------------------------------------------ conjunto completo
def cargar_conjunto(carpeta=CARPETA, catalogo="catalogo.json"):
    """catalogo.json: lista de dict(id, sismo, fecha, Mw, estacion, archivo(s), [componentes], [dt], [unidad])."""
    cat = json.load(open(os.path.join(carpeta, catalogo)))
    out = []
    for c in cat:
        archivos = c["archivos"] if isinstance(c.get("archivos"), list) else [c["archivo"]]
        comps = {}; info = {}
        for a in archivos:
            r = leer(os.path.join(carpeta, a), unidad=c.get("unidad"), dt=c.get("dt"))
            for k, v in r["componentes"].items():
                if not es_vertical(k): comps[k if len(archivos) == 1 else f"{k}"] = (v, r["dt"])
            info = r
        elegidas = c.get("componentes") or list(comps)[:2]
        assert len(elegidas) == 2, f"{c['id']}: se requieren 2 componentes horizontales, hay {list(comps)}"
        reg = dict(c, formato=info["formato"], unidad_orig=info["unidad"], comp={})
        for k in elegidas:
            a, dt = comps[k]; et = procesar(a, dt, f1=c.get("f1"))
            reg["comp"][k] = dict(etapas=et, acc=et["final"], par=parametros(et["final"]),
                                  par_crudo=parametros(remuestrear(a, dt)), Sa=D.espectro_resp(et["final"], DT, TT) / g)
        out.append(reg)
    return out

def guardar(conj, esc, ruta=os.path.join(CARPETA, "procesados.npz")):
    d = {}
    for r, f in zip(conj, esc["fac"]):
        for j, (k, c) in enumerate(r["comp"].items()):
            d[f"{r['id']}_{j+1}"] = c["acc"] * f
    np.savez_compressed(ruta, **d)
    meta = [dict({k: v for k, v in r.items() if k != "comp"}, fac=f, componentes=list(r["comp"]),
                 par={k: c["par"] for k, c in r["comp"].items()}, f1={k: c["etapas"]["f1"] for k, c in r["comp"].items()})
            for r, f in zip(conj, esc["fac"])]
    json.dump(dict(registros=meta, Tmin=esc["Tmin"], Tmax=esc["Tmax"], U=esc["U"], f_com=esc["f_com"], min_ratio=esc["min_ratio"]),
              open(ruta.replace(".npz", ".json"), "w"), indent=1, default=float)
