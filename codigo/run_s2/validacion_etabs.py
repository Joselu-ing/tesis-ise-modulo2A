# =====================================================================================
#  VALIDACIÓN (VERIFICACIÓN CRUZADA) ETABS vs OpenSees — Módulo 2A EPIC-UNSCH
# -------------------------------------------------------------------------------------
#  Lee las tablas exportadas de ETABS (Display > Show Tables > Export to Excel), extrae
#  los resultados por piso/modo y los compara con el modelo AUTÓNOMO de OpenSees.
#
#  Referencia de error:  e = (OpenSees − ETABS) / ETABS × 100   (ETABS = referencia)
#  Criterios de aceptación: ADOPTADOS (no hay tolerancias normativas); se pueden editar
#  en CRITERIOS y se declaran en la tabla de resultados.
#
#  Los datos de ETABS se leen sin modificar. Si una tabla falta o un caso de carga es
#  inconsistente, se informa en revisar_etabs() y la comparación afectada se omite.
# =====================================================================================
import math, re
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import figuras_tesis as ft

CRITERIOS = {            # tolerancias adoptadas para el estado CUMPLE / REVISAR
    "masa (%)": 5.0, "periodo (%)": 5.0, "masa participativa (pts)": 5.0, "MAC (mín)": 0.90,
    "CM (m)": 0.25, "CR (m)": 0.50, "cortante (%)": 10.0, "deriva (%)": 10.0,
    "desplazamiento (%)": 10.0, "rigidez (%)": 10.0, "torsión (%)": 5.0,
}
ESTILO_ETABS = dict(color="black", marker="^", ls="-", mfc="white", label="ETABS")


def estilo_opensees(clave):
    st = dict(ft.ESTILO_MODELO[clave]); st["label"] = "OpenSees"; st["ls"] = "--"; return st


# =====================================================================================
# 1. LECTURA DE LAS TABLAS DE ETABS
# =====================================================================================
def leer_etabs(ruta):
    """Devuelve {nombre_tabla: (DataFrame, unidades)}. Formato de exportación de ETABS:
    fila 0 = 'TABLE: …', fila 1 = encabezados, fila 2 = unidades."""
    x = pd.ExcelFile(ruta); T = {}
    for h in x.sheet_names:
        raw = pd.read_excel(x, h, header=None)
        if raw.shape[0] < 3: continue
        enc = raw.iloc[1].astype(str).tolist(); uni = raw.iloc[2].tolist()
        df = raw.iloc[3:].copy(); df.columns = enc; df = df.reset_index(drop=True)
        for c in df.columns:
            v = pd.to_numeric(df[c], errors="coerce")
            if v.notna().sum() >= max(1, 0.8 * df[c].notna().sum()): df[c] = v
        T[h.strip()] = (df, dict(zip(enc, uni)))
    return T


def identificar_modelo(ruta):
    """Número de pisos del modelo ETABS según la tabla Centers Of Mass And Rigidity (o Story Drifts)."""
    try:
        x = pd.ExcelFile(ruta)
        for h in ("Centers Of Mass And Rigidity", "Story Drifts", "Story Forces"):
            if h in x.sheet_names:
                df = pd.read_excel(x, h, header=1).iloc[1:]
                n = df["Story"].dropna().map(_num_piso).dropna()
                return int(n.max()) if len(n) else None
    except Exception:
        return None
    return None


def huella_etabs(ruta):
    """Datos para reconocer QUÉ versión del modelo contiene un Excel: fecha del análisis y cortante basal estático."""
    T = leer_etabs(ruta); out = {"Archivo": ruta, "Pisos": identificar_modelo(ruta)}
    am, _ = _tabla(T, "Analysis Messages")
    out["Fecha del análisis ETABS"] = str(am.iloc[0, 0]) if am is not None and len(am) else "—"
    try:
        E = resultados_etabs(T)
        for D in "XY":
            est = E.get("estatico", {}).get(D)
            out[f"V basal estático {D} (tf)"] = est["pasos"][sorted(est["pasos"])[0]]["V"][0] if est else np.nan
        out["Centro de rigidez"] = "sí" if E["pisos"][["XCR (m)", "YCR (m)"]].notna().all().all() else "NO"
        out["Caso Modal en nudos"] = "sí" if E.get("modos_nudo") else "NO"
    except Exception as ex:
        out["Error"] = str(ex)
    return out


def guardar_subidos(subidos, carpeta_base="etabs_subidos"):
    """Escribe los archivos recién subidos (bytes de files.upload) en una carpeta NUEVA y única.
    Así se usan exactamente esos archivos y nunca una copia anterior con el mismo nombre."""
    import os, time
    carpeta = os.path.join(carpeta_base, time.strftime("%Y%m%d_%H%M%S")); os.makedirs(carpeta, exist_ok=True)
    rutas = []
    for nombre, contenido in subidos.items():
        r = os.path.join(carpeta, os.path.basename(nombre))
        with open(r, "wb") as f: f.write(contenido)
        rutas.append(r)
    return rutas


def buscar_tablas_etabs(carpeta=".", nombres=None):
    """Asigna cada Excel de ETABS a su modelo ('2N', '3N') por el número de pisos, no por el nombre del archivo."""
    import glob, os
    rutas = nombres or sorted(glob.glob(os.path.join(carpeta, "*.xlsx")))
    out = {}
    for r in rutas:
        if not os.path.exists(r): continue
        n = identificar_modelo(r)
        if n in (2, 3):
            out.setdefault(f"{n}N", r)
    return out


def _tabla(T, nombre):
    for k in T:
        if k.lower() == nombre.lower(): return T[k]
    return None, None


def _factor_long(u):
    return {"mm": 1e-3, "cm": 1e-2, "m": 1.0, "in": 0.0254, "ft": 0.3048}.get(str(u).strip(), np.nan)


def _num_piso(s):
    m = re.search(r"(\d+)", str(s)); return int(m.group(1)) if m else None


def detectar_casos(T):
    """Identifica los casos sísmicos estático y dinámico en X e Y por el cortante que producen."""
    sf, _ = _tabla(T, "Story Forces")
    casos = {"estatico": {}, "dinamico": {}}
    if sf is None: return casos
    for caso, g in sf.groupby("Output Case"):
        tipo = str(g["Case Type"].iloc[0])
        vx, vy = g["VX"].abs().max(), g["VY"].abs().max()
        if max(vx, vy) == 0 or str(caso).lower() in ("dead", "live", "modal"): continue
        D = "X" if vx >= vy else "Y"
        if "RespSpec" in tipo: casos["dinamico"].setdefault(D, caso)
        elif tipo == "LinStatic": casos["estatico"].setdefault(D, caso)
    return casos


def resultados_etabs(T, casos=None):
    """Extrae los resultados de ETABS en un formato común (pisos de abajo hacia arriba)."""
    casos = casos or detectar_casos(T); E = {"casos": casos, "obs": []}
    # --- modal
    mp, _ = _tabla(T, "Modal Participating Mass Ratios")
    if mp is not None:
        mp = mp[mp["Case"].astype(str).str.lower() == "modal"].copy()
        M = pd.DataFrame({"T (s)": mp["Period"].to_numpy(float), "UX (%)": 100 * mp["UX"].to_numpy(float),
                          "UY (%)": 100 * mp["UY"].to_numpy(float), "RZ (%)": 100 * mp["RZ"].to_numpy(float),
                          "ΣUX (%)": 100 * mp["SumUX"].to_numpy(float), "ΣUY (%)": 100 * mp["SumUY"].to_numpy(float),
                          "ΣRZ (%)": 100 * mp["SumRZ"].to_numpy(float)}, index=mp["Mode"].astype(int).to_numpy())
        M.index.name = "Modo"
        M["Tipo"] = [["Traslación X", "Traslación Y", "Torsión"][int(np.argmax(r))] for r in M[["UX (%)", "UY (%)", "RZ (%)"]].to_numpy()]
        E["modal"] = M
    pf, _ = _tabla(T, "Modal Periods And Frequencies")
    if pf is not None and "modal" in E:     # periodo con más decimales desde el autovalor (λ = ω²)
        pf = pf[pf["Case"].astype(str).str.lower() == "modal"]
        E["modal"]["T (s)"] = (2 * np.pi / np.sqrt(pf["Eigenvalue"].to_numpy(float)))[:len(E["modal"])]
    # --- pisos
    cm, ucm = _tabla(T, "Centers Of Mass And Rigidity")
    sd, _ = _tabla(T, "Story Drifts")
    if cm is None or sd is None:
        E["obs"].append(("Falta tabla", "Centers Of Mass And Rigidity / Story Drifts", "No se pueden armar los pisos.")); return E
    cm = cm.assign(n=cm["Story"].map(_num_piso)).sort_values("n")
    z = sd.assign(n=sd["Story"].map(_num_piso)).groupby("n")["Z"].max()
    fz = _factor_long(_tabla(T, "Story Drifts")[1].get("Z", "m"))
    P = pd.DataFrame(index=[f"Piso {n}" for n in cm["n"]])
    P["z (m)"] = z.loc[cm["n"]].to_numpy(float) * fz; P["h (m)"] = np.diff(np.r_[0.0, P["z (m)"]])
    P["Masa (t)"] = cm["Mass X"].to_numpy(float)
    for c in ("XCM", "YCM", "XCR", "YCR"):
        P[f"{c} (m)"] = cm[c].to_numpy(float) * _factor_long(ucm.get(c, "m"))
    sf, usf = _tabla(T, "Story Forces"); mo, umo = _tabla(T, "Story Max Over Avg Drifts")
    for D in "XY":
        cd = casos["dinamico"].get(D)
        if cd is not None:
            g = sd[(sd["Output Case"] == cd) & (sd["Direction"] == D)].assign(n=lambda d: d["Story"].map(_num_piso))
            P[f"Δel din {D}"] = g.groupby("n")["Drift"].max().reindex(cm["n"]).to_numpy(float)
            if sf is not None:
                g = sf[(sf["Output Case"] == cd) & (sf["Location"] == "Bottom")].assign(n=lambda d: d["Story"].map(_num_piso))
                P[f"V din {D} (tf)"] = g.groupby("n")[f"V{D}"].max().abs().reindex(cm["n"]).to_numpy(float)
            if mo is not None:
                g = mo[(mo["Output Case"] == cd) & (mo["Direction"] == D)].assign(n=lambda d: d["Story"].map(_num_piso))
                P[f"Δmáx/Δprom din {D}"] = g.groupby("n")["Ratio"].max().reindex(cm["n"]).to_numpy(float)
        ce = casos["estatico"].get(D)
        if ce is not None and sf is not None and mo is not None:
            pasos = sorted(sf.loc[sf["Output Case"] == ce, "Step Number"].dropna().unique())
            est = {}
            for s in pasos or [np.nan]:
                gf = sf[(sf["Output Case"] == ce) & (sf["Location"] == "Bottom") & ((sf["Step Number"] == s) if s == s else True)]
                gf = gf.assign(n=gf["Story"].map(_num_piso)).set_index("n").reindex(cm["n"])
                gm = mo[(mo["Output Case"] == ce) & (mo["Direction"] == D) & ((mo["Step Number"] == s) if s == s else True)]
                gm = gm.assign(n=gm["Story"].map(_num_piso)).set_index("n").reindex(cm["n"])
                fl = _factor_long(umo.get("Max Drift", "mm"))
                est[s] = dict(V=gf[f"V{D}"].abs().to_numpy(float), T=gf["T"].to_numpy(float),
                              dmax=gm["Max Drift"].to_numpy(float) * fl, dprom=gm["Avg Drift"].to_numpy(float) * fl,
                              ratio=gm["Ratio"].to_numpy(float))
            E.setdefault("estatico", {})[D] = dict(caso=ce, pasos=est)
    E["pisos"] = P
    # --- formas modales por nudo (para MAC)
    jd, ujd = _tabla(T, "Joint Displacements"); jo, ujo = _tabla(T, "Objects and Elements - Joints")
    if jd is not None and jo is not None:
        fj = _factor_long(ujo.get("Global X", "m")); fu = _factor_long(ujd.get("Ux", "mm"))
        coord = {int(r["Element Name"]): (round(r["Global X"] * fj, 2), round(r["Global Y"] * fj, 2), round(r["Global Z"] * fj, 2))
                 for _, r in jo.iterrows() if str(r.get("Object Type", "Joint")).lower() == "joint"}
        jm = jd[jd["Output Case"].astype(str).str.lower() == "modal"]
        E["modos_nudo"] = {}
        for _, r in jm.iterrows():
            c = coord.get(int(r["Unique Name"]))
            if c is not None and c[2] > 0:
                E["modos_nudo"].setdefault(int(r["Step Number"]), {})[c] = (r["Ux"] * fu, r["Uy"] * fu)
        if not E["modos_nudo"]:
            del E["modos_nudo"]
            E["obs"].append(("Dato faltante", "Joint Displacements", "La tabla no incluye el caso «Modal» (no se seleccionó al "
                             "exportar). Sin formas modales de ETABS no se calcula el MAC. Para incluirlo: Display > Show Tables > "
                             "Select Load Cases → marcar Modal, y volver a exportar."))
    return E


# =====================================================================================
# 2. REVISIÓN DE LOS DATOS DE ETABS (se informa, no se corrige)
# =====================================================================================
def revisar_etabs(E, p=None):
    obs = list(E.get("obs", []))
    for tipo in ("estatico", "dinamico"):
        for D in "XY":
            if D not in E["casos"][tipo]:
                obs.append(("Caso no encontrado", f"{tipo} {D}", "Las comparaciones de ese caso se omiten."))
    for D, est in E.get("estatico", {}).items():
        paso0 = est["pasos"][sorted(est["pasos"])[0]]; V = paso0["V"]
        sin = [i + 1 for i, v in enumerate(V) if v == 0]
        if sin:
            obs.append(("Inconsistencia", f"{est['caso']}", f"Cortante nulo en el piso {sin}: la carga sísmica estática no se aplicó "
                        f"a esos niveles (revisar TOPSTORY del patrón sísmico). Cortante basal = {V[0]:.2f} tf."))
        if p is not None and "pisos" in E:
            Pt = E["pisos"]["Masa (t)"].sum(); C = 2.5   # T < TP en este edificio; se verifica abajo
            T1 = E["modal"]["T (s)"].max() if "modal" in E else np.nan
            C = 2.5 if T1 < p["TP"] else 2.5 * p["TP"] / T1
            coef = p["Z"] * p["U"] * max(C / p["R"], 0.11) * p["S"]
            Vesp = coef * Pt
            if abs(V[0] / Vesp - 1) > 0.02:
                obs.append(("Inconsistencia", f"{est['caso']}", f"V basal ETABS = {V[0]:.2f} tf; con los parámetros E.030 "
                            f"(ZUCS/R = {coef:.4f}) y el peso sísmico de ETABS ({Pt:.2f} t) se esperaba {Vesp:.2f} tf "
                            f"({100*(V[0]/Vesp-1):+.1f} %)."))
    P = E.get("pisos")
    if P is not None and P[["XCR (m)", "YCR (m)"]].isna().any().any():
        obs.append(("Dato faltante", "Centers Of Mass And Rigidity", "ETABS no calculó el centro de rigidez (XCR/YCR vacíos). "
                    "Activar en ETABS: Analyze > Set Load Cases to Run… / opción «Calculate Diaphragm Centers of Rigidity» y "
                    "volver a exportar. La comparación del CR se omite."))
    if "modos_nudo" in E:
        v = np.array([u for m in E["modos_nudo"].values() for uu in m.values() for u in uu])
        dec = np.abs(v[np.abs(v) > 0]);
        if len(dec) and np.median(dec) < 1e-4:
            obs.append(("Nota", "Joint Displacements (Modal)", "Desplazamientos modales exportados con pocas cifras "
                        "significativas (~3 decimales en mm). El MAC se calcula con todos los nudos para reducir el efecto del redondeo."))
    return pd.DataFrame(obs, columns=["Tipo", "Dónde", "Detalle"])


# =====================================================================================
# 3. RESULTADOS EQUIVALENTES EN OpenSees (con las MISMAS cargas que ETABS)
# =====================================================================================
def _derivas_desp(M, U, d):
    """Desplazamiento relativo de entrepiso (m) en todos los nudos: máx, mín y promedio de extremos."""
    import e030_ops as e
    dn = e.derivas_nudos(M, U, d); out = []
    for i, dd in enumerate(dn):
        v = np.abs(np.array(list(dd.values()))) * M["h"][i]
        out.append((v.max(), v.min()))
    return np.array(out)


def opensees_estatico_cargas_etabs(M, E, D):
    """Aplica en OpenSees las fuerzas de piso del caso estático de ETABS (mismo valor, en el CM) y,
    para los pasos con excentricidad, el mismo momento torsor de piso. Devuelve, por paso,
    Δmáx, Δprom (m), relación y rigidez V/Δprom (tf/m), igual que la tabla Story Stiffness de ETABS."""
    import e030_ops as e
    est = E["estatico"][D]; d = "XY".index(D); res = {}
    pasos = sorted(est["pasos"]); base = est["pasos"][pasos[0]]
    for s in pasos:
        ps = est["pasos"][s]; V = ps["V"]; F = V - np.r_[V[1:], 0]
        dT = ps["T"] - base["T"]; Mt = dT - np.r_[dT[1:], 0]           # torsor añadido por la excentricidad
        cargas = {}
        for i, m in enumerate(M["maestros"]):
            cargas[m] = (F[i], 0, Mt[i]) if d == 0 else (0, F[i], Mt[i])
        U = e.resolver(M, cargas); dd = _derivas_desp(M, U, d)
        dmax, dmin = dd[:, 0], dd[:, 1]; dprom = (dmax + dmin) / 2
        res[s] = dict(V=V, dmax=dmax, dprom=dprom, ratio=dmax / dprom,
                      K=np.where(V > 0, V / dprom, np.nan))
    return res


def opensees_torsion_dinamica(M, d):
    """Δmáx/Δprom con las derivas espectrales (CQC) de los nudos, como ETABS en los casos espectrales."""
    out = []
    for dd in M["din"][d]["deriva_nudos"]:
        v = np.abs(np.array(list(dd.values()))); out.append(v.max() / ((v.max() + v.min()) / 2))
    return np.array(out)


def mac_nudos(E, M, n=6):
    """MAC entre modos de ETABS y OpenSees con los desplazamientos (ux, uy) de los nudos comunes."""
    if not E.get("modos_nudo"): return None, 0
    xyz = {(round(c[0], 2), round(c[1], 2), round(c[2], 2)): nd for nd, c in M["xyz"].items() if nd < 900000 and c[2] > 0}
    comunes = sorted(set(E["modos_nudo"][1]) & set(xyz))
    n = min(n, len(E["modos_nudo"]), len(M["T"]))
    def vec_e(k): return np.ravel([E["modos_nudo"][k][c] for c in comunes])
    def vec_o(k): return np.ravel([M["phi_nudo"][xyz[c]][k - 1] for c in comunes])
    mac = lambda a, b: (a @ b) ** 2 / ((a @ a) * (b @ b))
    return np.array([[mac(vec_e(i), vec_o(j)) for j in range(1, n + 1)] for i in range(1, n + 1)]), len(comunes)


# =====================================================================================
# 4. TABLA DE VALIDACIÓN
# =====================================================================================
def _fila(magnitud, nivel, unidad, etabs, ops_, criterio, tipo="%"):
    if tipo != "mac" and (etabs is None or etabs != etabs):          # ETABS no entregó ese valor
        return dict(Magnitud=magnitud, Nivel=nivel, Unidad=unidad, ETABS=np.nan, OpenSees=ops_, Error=np.nan,
                    **{"Tipo de error": {"%": "%", "pts": "puntos", "abs": unidad}[tipo]},
                    Criterio=f"± {CRITERIOS[criterio]:g}", Estado="SIN DATO ETABS")
    if tipo == "%":
        err = 100 * (ops_ / etabs - 1) if etabs not in (0, None) and etabs == etabs else np.nan
        ok = abs(err) <= CRITERIOS[criterio] if err == err else None
    elif tipo == "pts":
        err = ops_ - etabs; ok = abs(err) <= CRITERIOS[criterio]
    elif tipo == "abs":
        err = ops_ - etabs; ok = abs(err) <= CRITERIOS[criterio]
    else:                                           # MAC
        err = np.nan; ok = ops_ >= CRITERIOS[criterio]
    lim = CRITERIOS[criterio]
    return dict(Magnitud=magnitud, Nivel=nivel, Unidad=unidad, ETABS=etabs, OpenSees=ops_,
                Error=err, **{"Tipo de error": {"%": "%", "pts": "puntos", "abs": unidad, "mac": "—"}[tipo]},
                Criterio=(f"≥ {lim:.2f}" if tipo == "mac" else f"± {lim:g}"),
                Estado=("CUMPLE" if ok else "REVISAR") if ok is not None else "—")


def comparar(E, M, p, n_modos=None):
    """Construye la tabla de validación y los datos para las figuras."""
    import e030_ops as e
    filas = []; C = {"E": E, "M": M, "p": p}
    P = E["pisos"]; n = min(len(P), len(M["pisos"]))
    # masas y centros
    for i in range(n):
        filas.append(_fila("Masa sísmica", P.index[i], "t", P["Masa (t)"].iloc[i], M["P"][i], "masa (%)"))
    filas.append(_fila("Masa sísmica", "Total", "t", P["Masa (t)"].sum(), M["P"].sum(), "masa (%)"))
    for i in range(n):
        for j, c in enumerate(("XCM", "YCM")):
            filas.append(_fila(f"{c}", P.index[i], "m", P[f"{c} (m)"].iloc[i], M["CM"][i][j], "CM (m)", "abs"))
        for j, c in enumerate(("XCR", "YCR")):
            filas.append(_fila(f"{c}", P.index[i], "m", P[f"{c} (m)"].iloc[i], M["CR"][i][j], "CR (m)", "abs"))
    # modal
    tm = e.tabla_modal(M); Em = E["modal"]; nm = min(n_modos or 99, len(Em), len(tm))   # por defecto: todos los modos comunes
    for k in range(1, nm + 1):
        filas.append(_fila("Periodo", f"Modo {k}", "s", Em.loc[k, "T (s)"], tm.loc[k, "T (s)"], "periodo (%)"))
    for k in range(1, nm + 1):
        c = max(("UX (%)", "UY (%)", "RZ (%)"), key=lambda c: Em.loc[k, c])
        filas.append(_fila(f"Masa participativa {c[:2]}", f"Modo {k}", "%", Em.loc[k, c], tm.loc[k, c], "masa participativa (pts)", "pts"))
    mac, ncom = mac_nudos(E, M, nm); C["MAC"] = mac; C["MAC_nudos"] = ncom
    if mac is not None:
        for k in range(len(mac)):
            filas.append(_fila("MAC ETABS–OpenSees", f"Modo {k+1}", "—", np.nan, mac[k, k], "MAC (mín)", "mac"))
    # dinámico
    f = p["fac_deriva"] * p["R"]
    for D in "XY":
        d = "XY".index(D)
        if f"Δel din {D}" in P:
            for i in range(n):
                filas.append(_fila(f"Deriva inelástica dinámica {D}", P.index[i], "—", f * P[f"Δel din {D}"].iloc[i],
                                   f * M["din"][d]["deriva"][i], "deriva (%)"))
        if f"V din {D} (tf)" in P:
            for i in range(n):
                filas.append(_fila(f"Cortante dinámico {D}", P.index[i], "tf", P[f"V din {D} (tf)"].iloc[i], M["din"][d]["V"][i], "cortante (%)"))
        if f"Δmáx/Δprom din {D}" in P:
            td = opensees_torsion_dinamica(M, d); C[f"torsion_din_{D}"] = td
            for i in range(n):
                filas.append(_fila(f"Δmáx/Δprom dinámico {D}", P.index[i], "—", P[f"Δmáx/Δprom din {D}"].iloc[i], td[i], "torsión (%)"))
    # estático con las mismas cargas
    for D in E.get("estatico", {}):
        r = opensees_estatico_cargas_etabs(M, E, D); C[f"estatico_{D}"] = r
        est = E["estatico"][D]["pasos"]; s0 = sorted(est)[0]
        for i in range(n):
            filas.append(_fila(f"Despl. relativo promedio estático {D}", P.index[i], "mm", 1e3 * est[s0]["dprom"][i],
                               1e3 * r[s0]["dprom"][i], "desplazamiento (%)"))
        for i in range(n):
            if est[s0]["V"][i] > 0:
                filas.append(_fila(f"Rigidez de entrepiso {D}", P.index[i], "tf/m", est[s0]["V"][i] / est[s0]["dprom"][i],
                                   r[s0]["K"][i], "rigidez (%)"))
        for i in range(n):
            re_ = max(est[s]["ratio"][i] for s in est); ro = max(r[s]["ratio"][i] for s in r)
            filas.append(_fila(f"Δmáx/Δprom estático ±e {D}", P.index[i], "—", re_, ro, "torsión (%)"))
    C["tabla"] = pd.DataFrame(filas)
    return C


def resumen_validacion(C):
    t = C["tabla"].copy()
    g = t.groupby("Magnitud", sort=False).agg(N=("Estado", "size"), Cumple=("Estado", lambda s: (s == "CUMPLE").sum()),
                                             **{"|Error| máx": ("Error", lambda s: np.nanmax(np.abs(s)) if s.notna().any() else np.nan)},
                                             Criterio=("Criterio", "first"), Unidad=("Tipo de error", "first"))
    sd = t.groupby("Magnitud", sort=False)["Estado"].apply(lambda s: (s == "SIN DATO ETABS").all())
    g["Estado"] = np.where(sd, "SIN DATO ETABS", np.where(g["Cumple"] == g["N"], "CUMPLE", "REVISAR"))
    return g


# =====================================================================================
# 5. FIGURAS (misma identidad visual que figuras_tesis)
# =====================================================================================
def _leyenda(fig, clave, extra=()):
    so = estilo_opensees(clave)
    hs = [Line2D([], [], color=ESTILO_ETABS["color"], ls=ESTILO_ETABS["ls"], marker=ESTILO_ETABS["marker"], mfc="white", label="ETABS"),
          Line2D([], [], color=so["color"], ls=so["ls"], marker=so["marker"], mfc=so["mfc"], label="OpenSees")] + list(extra)
    fig.legend(handles=hs, loc="outside lower center", ncol=len(hs))


def fig_val_periodos(C, clave, n=None):
    import e030_ops as e
    Em = C["E"]["modal"]; tm = e.tabla_modal(C["M"]); n = min(n or 99, len(Em), len(tm)); so = estilo_opensees(clave)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(ft.ANCHO["completo"], 6.4 * ft.CM), gridspec_kw=dict(width_ratios=[1.4, 1]))
    x = np.arange(1, n + 1); w = 0.38
    a1.bar(x - w / 2, Em["T (s)"].iloc[:n], w, color="white", edgecolor="black", lw=1.0, hatch="////", label="ETABS")
    a1.bar(x + w / 2, tm["T (s)"].iloc[:n], w, color=so["color"], edgecolor=so["color"], lw=1.0, label="OpenSees")
    a1.set_xticks(x); a1.set_xlabel("Modo de vibración"); a1.set_ylabel(r"Periodo, $T$ (s)")
    a1.set_ylim(0, ft._techo(max(Em["T (s)"].max(), tm["T (s)"].max()) * 1.1)); ft._rejilla_menor(a1, x=False)
    a1.grid(axis="x", which="both", visible=False); a1.legend(loc="upper right"); ft.etiqueta_panel(a1, "a", "Periodos naturales")
    err = 100 * (tm["T (s)"].iloc[:n].to_numpy() / Em["T (s)"].iloc[:n].to_numpy() - 1); lim = CRITERIOS["periodo (%)"]
    a2.axhspan(-lim, lim, color="#EDEDED", lw=0, zorder=0)
    a2.axhline(0, color="black", lw=0.6)
    a2.plot(x, err, ls="none", marker=so["marker"], color=so["color"], mfc=so["mfc"], ms=6)
    for xi, ei in zip(x, err):
        a2.annotate(f"{ei:+.1f}", (xi, ei), xytext=(0, 6 if ei >= 0 else -7), textcoords="offset points", ha="center",
                    va="bottom" if ei >= 0 else "top", fontsize=ft._fs(2))
    m = max(lim * 1.6, np.abs(err).max() * 1.3); a2.set_ylim(-m, m); a2.set_xticks(x); a2.set_xlim(0.4, n + 0.6)
    a2.set_xlabel("Modo de vibración"); a2.set_ylabel(r"Error, $(T_{OS}-T_{ETABS})/T_{ETABS}$ (%)")
    a2.text(0.98, 0.97, f"Banda gris: criterio ±{lim:g} %", transform=a2.transAxes, ha="right", va="top", fontsize=ft._fs(2))
    ft._rejilla_menor(a2, x=False); a2.grid(axis="x", which="both", visible=False); ft.etiqueta_panel(a2, "b", "Diferencia relativa")
    return fig


def fig_val_masa(C, clave, n=None):
    import e030_ops as e
    Em = C["E"]["modal"]; tm = e.tabla_modal(C["M"]); n = min(n or 99, len(Em), len(tm)); so = estilo_opensees(clave)
    fig, axs = plt.subplots(1, 3, figsize=(ft.ANCHO["completo"], 6.0 * ft.CM), sharey=True)
    x = np.arange(1, n + 1)
    for ax, c, l in zip(axs, ("UX (%)", "UY (%)", "RZ (%)"), "abc"):
        ax.vlines(x, 0, 100, color="#F2F2F2", lw=6, zorder=0)
        ax.plot(x - 0.12, Em[c].iloc[:n], ls="none", marker="^", color="black", mfc="white", ms=6)
        ax.plot(x + 0.12, tm[c].iloc[:n], ls="none", marker=so["marker"], color=so["color"], mfc=so["mfc"], ms=5.5)
        ax.set_xticks(x); ax.set_xlabel("Modo"); ax.set_ylim(0, 100); ax.grid(axis="x", visible=False)
        lab = {"UX (%)": "$U_X$", "UY (%)": "$U_Y$", "RZ (%)": "$R_Z$"}[c]; ft.etiqueta_panel(ax, l, f"Masa participativa {lab}")
        ft._rejilla_menor(ax, x=False)
    axs[0].set_ylabel("Masa participativa (%)"); _leyenda(fig, clave)
    return fig


def fig_val_mac(C):
    mac = C.get("MAC")
    if mac is None: return None
    n = mac.shape[0]
    fig, ax = plt.subplots(figsize=(ft.ANCHO["completo"] * 0.55, 7.2 * ft.CM))
    import seaborn as sns
    sns.heatmap(mac, vmin=0, vmax=1, cmap="Blues", annot=True, fmt=".2f", square=True, linewidths=1.2, linecolor="white",
                cbar_kws=dict(label="MAC", shrink=0.85), ax=ax, annot_kws=dict(fontsize=ft._fs(2)))
    ax.set_xticklabels(range(1, n + 1)); ax.set_yticklabels(range(1, n + 1), rotation=0)
    ax.set_xlabel("Modo, OpenSees"); ax.set_ylabel("Modo, ETABS"); ax.grid(False)
    # sin título interno: el título va en el pie de figura (APA)
    return fig


def _perfil(ax, ye, xe, yo, xo, so, etiqueta_max=True, fmt="{:.4f}"):
    ax.plot(xe, ye, color="black", ls="-", marker="^", mfc="white", ms=6)
    ax.plot(xo, yo, color=so["color"], ls=so["ls"], marker=so["marker"], mfc=so["mfc"], ms=5)
    if etiqueta_max:
        lados = ft._lados([np.nanmax(xe), np.nanmax(xo)])
        for (x, y, c), lado in zip(((xe, ye, "black"), (xo, yo, so["color"])), lados):
            j = int(np.nanargmax(x)); ft._texto_max(ax, x[j], y[j], fmt.format(x[j]), c, dx=8, lado=lado)


def fig_val_derivas(C, clave):
    E, M, p = C["E"], C["M"], C["p"]; P = E["pisos"]; f = p["fac_deriva"] * p["R"]; so = estilo_opensees(clave)
    if "Δel din X" not in P: return None
    n = len(P); y = np.arange(1, n + 1)
    xmax = ft._techo(max(p.get("lim_deriva", 0), f * P[["Δel din X", "Δel din Y"]].to_numpy().max(),
                         f * max(max(M["din"][d]["deriva"]) for d in (0, 1))) * 1.2, 0.001)
    fig, axs = plt.subplots(1, 2, figsize=(ft.ANCHO["completo"], 6.4 * ft.CM), sharey=True)
    for ax, D, l in zip(axs, "XY", "ab"):
        d = "XY".index(D); xe = f * P[f"Δel din {D}"].to_numpy(float); xo = f * np.array(M["din"][d]["deriva"][:n])
        _perfil(ax, y, xe, y, xo, so)
        for yi, a, b in zip(y, xe, xo):
            ax.text(1.02, yi, f"{100*(b/a-1):+.1f} %", transform=ax.get_yaxis_transform(), ha="left", va="center",
                    fontsize=ft._fs(2), color=ft.PALETA["gris"], clip_on=False)
        ax.text(1.02, n + 0.5, "Error", transform=ax.get_yaxis_transform(), ha="left", va="top", fontsize=ft._fs(2),
                color=ft.PALETA["gris"], fontweight="bold")
        if "lim_deriva" in p:
            ax.axvline(p["lim_deriva"], **ft.ESTILO_NORMA)
            ax.text(p["lim_deriva"], 1.0, f" {p['lim_deriva']:.3f}", transform=ax.get_xaxis_transform(), va="top", fontsize=ft._fs(1.5))
        ax.set_xlim(0, xmax); ax.set_ylim(0.5, n + 0.5); ax.set_yticks(y); ax.set_yticklabels([f"Piso {i}" for i in y])
        ax.set_xlabel(r"Deriva inelástica, $\Delta_i/h_i$ (–)"); ft._rejilla_menor(ax, y=False)
        ft.etiqueta_panel(ax, l, f"Sismo dinámico en {D}")
    extra = [Line2D([], [], **ft.ESTILO_NORMA, label=f"Límite E.030 ({p['lim_deriva']:.3f})")] if "lim_deriva" in p else []
    extra.append(Line2D([], [], color="none", label=f"Deriva inelástica = {f:g}·Δ elástica"))
    _leyenda(fig, clave, extra); return fig


def fig_val_cortantes(C, clave):
    E, M = C["E"], C["M"]; P = E["pisos"]; so = estilo_opensees(clave)
    if "V din X (tf)" not in P: return None
    n = len(P)
    vmax = max(ft.fuerza(P[[f"V din {D} (tf)" for D in "XY"]].to_numpy()).max(), ft.fuerza(max(M["din"][d]["V"].max() for d in (0, 1))))
    fig, axs = plt.subplots(1, 2, figsize=(ft.ANCHO["completo"], 6.4 * ft.CM), sharey=True)
    for ax, D, l in zip(axs, "XY", "ab"):
        d = "XY".index(D); ve = ft.fuerza(P[f"V din {D} (tf)"].to_numpy(float)); vo = ft.fuerza(M["din"][d]["V"][:n])
        ys = np.ravel([[i, i + 1] for i in range(n)])
        ax.plot(np.repeat(ve, 2), ys, color="black", lw=1.4); ax.plot(np.repeat(vo, 2), ys, color=so["color"], ls="--", lw=1.4)
        ax.plot(ve, np.arange(n) + 0.5, ls="none", marker="^", color="black", mfc="white")
        ax.plot(vo, np.arange(n) + 0.5, ls="none", marker=so["marker"], color=so["color"], mfc=so["mfc"])
        for i in range(n):
            ax.text(1.02, i + 0.5, f"{100*(vo[i]/ve[i]-1):+.1f} %", transform=ax.get_yaxis_transform(), ha="left", va="center",
                    fontsize=ft._fs(2), color=ft.PALETA["gris"], clip_on=False)
        ax.text(1.02, n, "Error", transform=ax.get_yaxis_transform(), ha="left", va="top", fontsize=ft._fs(2),
                color=ft.PALETA["gris"], fontweight="bold")
        ax.set_xlim(0, ft._techo(vmax * 1.25)); ax.set_ylim(0, n); ax.set_yticks(range(n + 1))
        ax.set_yticklabels(["Base"] + [f"N{i}" for i in range(1, n + 1)]); ft._rejilla_menor(ax, y=False)
        ax.set_xlabel(f"Cortante dinámico, $V_{D}$ ({ft.u_fuerza()})"); ft.etiqueta_panel(ax, l, f"Sismo dinámico en {D}")
    axs[0].set_ylabel("Nivel"); _leyenda(fig, clave, [Line2D([], [], color="none", label="Combinación CQC, sin escalar")])
    return fig


def fig_val_cm_cr(C, clave):
    E, M = C["E"], C["M"]; P = E["pisos"]; so = estilo_opensees(clave); n = min(len(P), len(M["pisos"]))
    fig, axs = plt.subplots(1, 2, figsize=(ft.ANCHO["completo"], 7.0 * ft.CM))
    for ax, (cx, cy, mk, lab), l in zip(axs, (("XCM", "YCM", "o", "Centro de masa"), ("XCR", "YCR", "D", "Centro de rigidez")), "ab"):
        j = 0 if cx == "XCM" else 1
        oe = np.c_[P[f"{cx} (m)"], P[f"{cy} (m)"]][:n]; oo = np.array((M["CM"] if j == 0 else M["CR"])[:n])
        if np.isnan(oe).all():                                   # ETABS no entregó este centro
            for i in range(n):
                ax.plot(*oo[i], marker=mk, color=so["color"], ms=5, ls="none")
                ax.annotate(f"P{i+1}", oo[i], xytext=(8, 0), textcoords="offset points", va="center", fontsize=ft._fs(2))
            c0 = oo.mean(0); r = max(np.ptp(oo, 0).max() * 0.75, 0.6)
            ax.set_xlim(c0[0] - r * 1.3, c0[0] + r * 1.3); ax.set_ylim(c0[1] - r, c0[1] + r); ax.set_aspect("equal")
            ax.text(0.5, 0.06, "ETABS no reporta este valor", transform=ax.transAxes, ha="center", fontsize=ft._fs(1.5),
                    color=ft.PALETA["gris"], style="italic")
            ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)"); ft._rejilla_menor(ax); ft.etiqueta_panel(ax, l, lab); continue
        for i in range(n):
            ax.annotate("", xy=oo[i], xytext=oe[i], arrowprops=dict(arrowstyle="-", color=ft.PALETA["gris_claro"], lw=0.8))
            ax.plot(*oe[i], marker=mk, color="black", mfc="white", ms=7, mew=1.1, ls="none")
            ax.plot(*oo[i], marker=mk, color=so["color"], mfc=so["color"], ms=5, ls="none")
            dd = np.hypot(*(oo[i] - oe[i]))
            dx, dy, ha = [(9, 5, "left"), (9, -7, "left"), (-9, 0, "right")][i % 3]
            ax.annotate(f"P{i+1} ({100*dd:.0f} cm)", oe[i], xytext=(dx, dy), textcoords="offset points", va="center",
                        ha=ha, fontsize=ft._fs(2))
        allp = np.r_[oe, oo]; c0 = allp.mean(0); r = max(np.ptp(allp, 0).max() * 0.75, 0.6)
        ax.set_xlim(c0[0] - r * 1.3, c0[0] + r * 1.3); ax.set_ylim(c0[1] - r, c0[1] + r); ax.set_aspect("equal")
        ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)"); ft._rejilla_menor(ax); ft.etiqueta_panel(ax, l, lab)
    hs = [Line2D([], [], marker="o", color="black", mfc="white", ls="none", label="ETABS"),
          Line2D([], [], marker="o", color=so["color"], ls="none", label="OpenSees"),
          Line2D([], [], color="none", label="(cm): distancia entre ambos")]
    fig.legend(handles=hs, loc="outside lower center", ncol=3)
    return fig


def fig_val_estatico(C, clave):
    E = C["E"]; so = estilo_opensees(clave)
    dirs = [D for D in "XY" if f"estatico_{D}" in C]
    if not dirs: return None
    n = len(E["pisos"]); y = np.arange(1, n + 1)
    fig, axs = plt.subplots(1, 3, figsize=(ft.ANCHO["completo"], 6.4 * ft.CM), sharey=True)
    # (a) desplazamiento relativo promedio de entrepiso, paso centrado
    for D, ls_ in zip(dirs, ("-", ":")):
        est = E["estatico"][D]["pasos"]; s0 = sorted(est)[0]; r = C[f"estatico_{D}"]
        axs[0].plot(1e3 * est[s0]["dprom"], y, color="black", ls=ls_, marker="^", mfc="white")
        axs[0].plot(1e3 * r[s0]["dprom"], y, color=so["color"], ls=ls_, marker=so["marker"], mfc=so["mfc"])
        K_e = est[s0]["V"] / est[s0]["dprom"]; K_o = r[s0]["K"]; ok = est[s0]["V"] > 0
        axs[1].plot(ft.fuerza(K_e[ok]) / 1e3, y[ok], color="black", ls=ls_, marker="^", mfc="white")
        axs[1].plot(ft.fuerza(K_o[ok]) / 1e3, y[ok], color=so["color"], ls=ls_, marker=so["marker"], mfc=so["mfc"])
        re_ = np.max([est[s]["ratio"] for s in est], 0); ro = np.max([r[s]["ratio"] for s in r], 0)
        axs[2].plot(re_, y, color="black", ls=ls_, marker="^", mfc="white")
        axs[2].plot(ro, y, color=so["color"], ls=ls_, marker=so["marker"], mfc=so["mfc"])
    axs[0].set_xlabel(r"$\Delta_{prom}$ de entrepiso (mm)"); axs[0].set_xlim(0, None)
    axs[1].set_xlabel(f"Rigidez $V/\\Delta_{{prom}}$ (×10³ {ft.u_rigidez()})"); axs[1].set_xlim(0, None)
    axs[2].set_xlabel(r"$\Delta_{máx}/\Delta_{prom}$ (±5 % exc.)"); axs[2].set_xlim(1.0, None)
    if "lim_torsion" in C["p"]: axs[2].axvline(C["p"]["lim_torsion"], **ft.ESTILO_NORMA)
    for ax, l, t in zip(axs, "abc", ("Desplazamiento relativo", "Rigidez de entrepiso", "Torsión")):
        ax.set_yticks(y); ax.set_yticklabels([f"Piso {i}" for i in y]); ax.set_ylim(0.5, n + 0.5); ft._rejilla_menor(ax, y=False)
        ft.etiqueta_panel(ax, l, t)
    hs = [Line2D([], [], color="black", marker="^", mfc="white", ls="none", label="ETABS"),
          Line2D([], [], color=so["color"], marker=so["marker"], mfc=so["mfc"], ls="none", label="OpenSees"),
          Line2D([], [], color="gray", ls="-", label="Dirección X"), Line2D([], [], color="gray", ls=":", label="Dirección Y")]
    if "lim_torsion" in C["p"]:
        hs.append(Line2D([], [], **ft.ESTILO_NORMA, label=f"Torsión E.030 ({C['p']['lim_torsion']:.2f})"))
    fig.legend(handles=hs, loc="outside lower center", ncol=len(hs))


    return fig


def fig_val_resumen(C):
    """Error de cada comparación frente a su criterio (diagrama de puntos)."""
    t = C["tabla"]; t = t[t["Error"].notna()].copy()
    if t.empty: return None
    grupos = list(dict.fromkeys(t["Magnitud"]))
    fig, ax = plt.subplots(figsize=(ft.ANCHO["completo"], (2.2 + 0.42 * len(grupos)) * ft.CM))
    for i, g in enumerate(grupos):
        s = t[t["Magnitud"] == g]; lim = float(re.sub(r"[^0-9.]", "", s["Criterio"].iloc[0]))
        rel = s["Error"].to_numpy(float) / lim                           # error normalizado por su tolerancia
        ok = np.abs(rel) <= 1
        ax.plot(rel[ok], np.full(ok.sum(), i), ls="none", marker="o", color=ft.PALETA["azul"], ms=4.5, alpha=0.9)
        ax.plot(rel[~ok], np.full((~ok).sum(), i), ls="none", marker="X", color=ft.PALETA["bermellon"], ms=6)
        ax.text(1.02, i, f"{s['Tipo de error'].iloc[0]} · ±{lim:g}", transform=ax.get_yaxis_transform(), va="center",
                fontsize=ft._fs(2), color=ft.PALETA["gris"])
    ax.axvspan(-1, 1, color="#EEF4FA", lw=0, zorder=0); ax.axvline(0, color="black", lw=0.6)
    for v in (-1, 1): ax.axvline(v, **ft.ESTILO_NORMA)
    m = max(1.5, np.nanmax(np.abs(t["Error"].to_numpy(float) / t["Criterio"].str.replace(r"[^0-9.]", "", regex=True).astype(float))) * 1.1)
    ax.set_xlim(-m, m); ax.set_yticks(range(len(grupos))); ax.set_yticklabels(grupos); ax.invert_yaxis(); ax.grid(axis="y", visible=False)
    ax.set_xlabel("Error / tolerancia adoptada (–)   ·   |valor| ≤ 1 → CUMPLE"); ft._rejilla_menor(ax, y=False)
    hs = [Line2D([], [], marker="o", ls="none", color=ft.PALETA["azul"], label="Dentro de la tolerancia"),
          Line2D([], [], marker="X", ls="none", color=ft.PALETA["bermellon"], label="Fuera de la tolerancia"),
          Line2D([], [], **ft.ESTILO_NORMA, label="Tolerancia")]
    fig.legend(handles=hs, loc="outside lower center", ncol=3)
    return fig


def fig_val_dispersion(C, clave):
    """Gráficos 1:1 OpenSees vs ETABS con banda de tolerancia."""
    t = C["tabla"]; so = estilo_opensees(clave)
    grupos = [("Periodo", "Periodo (s)", "periodo (%)"), ("Deriva inelástica dinámica", "Deriva inelástica (–)", "deriva (%)"),
              ("Cortante dinámico", "Cortante (tf)", "cortante (%)"), ("Masa sísmica", "Masa (t)", "masa (%)")]
    fig, axs = plt.subplots(1, 4, figsize=(ft.ANCHO["completo"], 5.2 * ft.CM))
    for ax, (g, lab, crit), l in zip(axs, grupos, "abcd"):
        s = t[t["Magnitud"].str.startswith(g)]
        if g == "Masa sísmica": s = s[s["Nivel"] != "Total"]
        if s.empty: ax.set_visible(False); continue
        e, o = s["ETABS"].to_numpy(float), s["OpenSees"].to_numpy(float); hi = ft._techo(max(e.max(), o.max()) * 1.08)
        xx = np.array([0, hi]); tol = CRITERIOS[crit] / 100
        ax.fill_between(xx, xx * (1 - tol), xx * (1 + tol), color="#EDEDED", lw=0)
        ax.plot(xx, xx, color="black", lw=0.8)
        ax.plot(e, o, ls="none", marker=so["marker"], color=so["color"], mfc=so["mfc"], ms=4.5)
        ax.set_xlim(0, hi); ax.set_ylim(0, hi); ax.set_aspect("equal"); ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(3))
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(3)); ax.tick_params(labelsize=ft._fs(2))
        ax.set_xlabel("ETABS", fontsize=ft._fs(1)); ax.set_ylabel("OpenSees" if l == "a" else "", fontsize=ft._fs(1))
        ax.set_title(f"({l})  {lab}", loc="left", fontsize=ft._fs(1), fontweight="bold")
    hs = [Line2D([], [], color="black", lw=0.8, label="Línea 1:1"),
          mpl.patches.Patch(color="#EDEDED", label="Banda de tolerancia (±5 % / ±10 %)")]
    fig.legend(handles=hs, loc="outside lower center", ncol=2)
    return fig


def figuras_validacion(C, clave):
    return [(fig_val_periodos, f"validacion_{clave}_periodos", "Periodos ETABS vs OpenSees y error"),
            (fig_val_masa, f"validacion_{clave}_masa_participativa", "Masa participativa por modo"),
            (lambda C, k: fig_val_mac(C), f"validacion_{clave}_MAC", "MAC entre modos ETABS y OpenSees"),
            (fig_val_derivas, f"validacion_{clave}_derivas_dinamicas", "Derivas inelásticas del análisis espectral"),
            (fig_val_cortantes, f"validacion_{clave}_cortantes_dinamicos", "Cortantes de entrepiso espectrales"),
            (fig_val_cm_cr, f"validacion_{clave}_CM_CR", "Centros de masa y de rigidez"),
            (fig_val_estatico, f"validacion_{clave}_estatico_mismas_cargas", "Respuesta estática con las mismas cargas"),
            (fig_val_dispersion, f"validacion_{clave}_dispersion_1a1", "Gráficos 1:1 OpenSees vs ETABS"),
            (lambda C, k: fig_val_resumen(C), f"validacion_{clave}_resumen_errores", "Errores normalizados por tolerancia")]


def generar_validacion(C, clave, carpeta="figuras_validacion", mostrar=False, protegidos=()):
    ft.estilo_tesis(); ex = ft.Exportador(carpeta, prefijo="Val", protegidos=protegidos); om = []
    for fn, nombre, desc in figuras_validacion(C, clave):
        fig = fn(C, clave)
        if fig is None: om.append(nombre); continue
        ex.guardar(fig, nombre, desc); plt.show() if mostrar else plt.close(fig)
    return ex.indice(), om


def exportar_validacion(C, ruta, revision=None):
    """Excel con la tabla de validación, el resumen y los datos de ETABS leídos (nunca sobrescribe)."""
    ruta = ft._ruta_libre(ruta)
    with pd.ExcelWriter(ruta) as w:
        resumen_validacion(C).to_excel(w, sheet_name="Resumen")
        C["tabla"].to_excel(w, sheet_name="Comparacion", index=False)
        pd.Series(CRITERIOS, name="tolerancia").to_excel(w, sheet_name="Criterios")
        C["E"]["pisos"].to_excel(w, sheet_name="ETABS pisos"); C["E"]["modal"].to_excel(w, sheet_name="ETABS modal")
        if C.get("MAC") is not None:
            n = C["MAC"].shape[0]
            pd.DataFrame(C["MAC"], index=[f"ETABS {i}" for i in range(1, n + 1)],
                         columns=[f"OpenSees {i}" for i in range(1, n + 1)]).to_excel(w, sheet_name="MAC")
        if revision is not None and len(revision): revision.to_excel(w, sheet_name="Revision datos", index=False)
    return ruta
