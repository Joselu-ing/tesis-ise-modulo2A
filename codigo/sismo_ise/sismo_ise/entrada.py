# -*- coding: utf-8 -*-
"""
entrada.py — Lectura, validación y escritura de los datos de un edificio.

Todo lo que cambia de un edificio a otro está en UN archivo Excel (plantilla) con una hoja por tema.
Este módulo:
  · leer_excel(ruta)            -> datos (dict) listos para modelo3d.construir() y e030.parametros()
  · validar(datos)              -> lista de errores y advertencias (se detiene antes de modelar si hay errores)
  · escribir_excel(datos, ruta) -> crea la plantilla llena (sirve para exportar un ejemplo o una plantilla vacía)
  · desde_script(ruta_py)       -> lee los datos de un script autónomo antiguo (bloque "A. DATOS DE ENTRADA")

Unidades en toda la herramienta: tf, m, s (f'c en kg/cm²).
"""
import math
import pandas as pd

# ------------------------------------------------------------------ definición de las hojas
# Para cada hoja: columnas (nombre en el Excel) y una explicación que se escribe en la hoja LEEME.
HOJAS = {
    "General": (["Parámetro", "Valor", "Descripción"],
                "Materiales y opciones del modelo (una fila por parámetro)."),
    "Pisos": (["Piso", "Altura (m)"],
              "Entrepisos de abajo hacia arriba. 'Altura' es la altura de ESE entrepiso, no la cota."),
    "Puntos": (["Punto", "X (m)", "Y (m)"],
               "Puntos en planta (ejes). Las columnas y vigas se definen entre puntos."),
    "Secciones": (["Sección", "Tipo", "b (m)", "h (m)", "Inicio", "Fin", "mod A", "mod I2", "mod I3", "mod J"],
                  "Tipo = rect (b, h), poli (rectángulos en la hoja Rectangulos) o variable (de 'Inicio' a 'Fin'). "
                  "En columnas: eje 2 = X global, eje 3 = Y global; h va a lo largo del eje 2. mod = modificador de rigidez (vacío = 1)."),
    "Rectangulos": (["Sección", "x2 mín (m)", "x3 mín (m)", "x2 máx (m)", "x3 máx (m)"],
                    "Rectángulos que forman las secciones 'poli' (columnas en T, L, etc.), en coordenadas locales (2 = X, 3 = Y)."),
    "Columnas": (["Columna", "Punto", "Piso", "Sección", "Zona rígida"],
                 "Una fila por columna y por piso. 'Piso' = piso en cuyo techo termina la columna. Zona rígida: factor 0 a 1."),
    "Vigas": (["Viga", "Punto i", "Punto j", "Piso", "Sección", "Zona rígida", "Xm curva (m)", "Ym curva (m)"],
              "Una fila por viga y por piso. Para vigas curvas, dar un punto intermedio del arco (Xm, Ym); si es recta, vacío."),
    "Apoyos": (["Punto"],
               "Puntos con columna que llegan a la base (empotrados en el modelo lineal)."),
    "Losas": (["Losa", "Contorno", "Dirección", "Piso", "CM (tf/m²)", "CV (tf/m²)", "CV AZOTEA (tf/m²)"],
              "Una fila por losa y por piso. Contorno = puntos separados por comas, en orden. Dirección = X o Y "
              "(aligerado en una dirección: dirección de las viguetas) o 2D. Las cargas NO incluyen el peso propio de vigas y columnas."),
    "E030": (["Parámetro", "Valor", "Descripción"],
             "Parámetros sísmicos de la Norma E.030-2026."),
}

# Hojas de las etapas 2 y 3 (opcionales: sin ellas el Excel sirve igual para la etapa 1)
HOJAS_NL = {
    "No_lineal": (["Parámetro", "Valor", "Descripción"],
                  "Etapa 2: materiales esperados, opciones del modelo 2D, del pushover y del desempeño."),
    "Armado_columnas": (["Sección", "Piso", "Barras", "Estribo", "s (m)", "Ramas X", "Ramas Y"],
                        "Etapa 2: armado de columnas como en el plano (p. ej. 6Ø3/4+11Ø5/8). Piso vacío = todos los pisos. "
                        "Las barras se reparten en el perímetro; para su posición exacta use la hoja Barras_columnas."),
    "Barras_columnas": (["Sección", "Piso", "x2 (m)", "x3 (m)", "Ø", "Área (cm²)"],
                        "Etapa 2 (opcional): posición de cada barra en los ejes de la sección (los mismos de la hoja Rectangulos). "
                        "Si una sección y piso tienen filas aquí, se usan en lugar del reparto automático. Área vacía = la del Ø."),
    "Armado_vigas": (["Viga o sección", "Piso", "Sup apoyo", "Inf apoyo", "Sup centro", "Inf centro", "Estribo", "s (m)"],
                     "Etapa 2: acero de vigas por nombre de viga (prioridad) o por sección. Varias capas: separe con ';' "
                     "(1.ª capa = la exterior), p. ej. 3Ø5/8+2Ø3/4; 3Ø3/4. Piso vacío = todos."),
    "Suelo": (["Parámetro", "Valor", "Descripción"],
              "Etapas 2 y 3: propiedades del suelo para los resortes de la ISE y la verificación de zapatas."),
    "Zapatas": (["Punto", "Bx (m)", "By (m)", "H (m)", "Recubrimiento (m)", "Acero X", "Acero Y",
                 "kh X (tf/m)", "kr X (tf·m/rad)", "kh Y (tf/m)", "kr Y (tf·m/rad)", "kv (tf/m)"],
                "Etapas 2 y 3: zapata de cada apoyo. Acero = Ø@separación (p. ej. 5/8@0.175). Las rigideces son opcionales: "
                "si las da (p. ej. de un modelo de elementos finitos del suelo), reemplazan a las de la ASCE 41-23."),
}

GENERAL = [  # (parámetro, valor por defecto, descripción)
    ("FC", 210.0, "f'c del concreto (kg/cm²); Ec = 15 000 √f'c"),
    ("NU", 0.20, "Coeficiente de Poisson del concreto"),
    ("GAMMA", 2.4, "Peso específico del concreto (tf/m³)"),
    ("TRAMOS", 4, "Tramos rectos para vigas curvas y vigas de sección variable"),
    ("MASA_CM", 1.00, "Fracción de CM en el peso sísmico (E.030: 1.00)"),
    ("MASA_CV", 0.50, "Fracción de CV en el peso sísmico (E.030: 0.50 cat. A y B, 0.25 cat. C)"),
    ("MASA_CV_AZOTEA", 0.25, "Fracción de CV de azotea en el peso sísmico (E.030: 0.25)"),
    ("ELEMENTO", "Timoshenko", "Timoshenko (flexión + cortante, como ETABS) o Euler-Bernoulli"),
    ("MASA_VIGAS", "extremos", "Inercia rotacional del peso propio de vigas: extremos (como ETABS) o centro"),
    ("PESO_VIGAS", "luz libre", "Longitud para el peso propio de vigas: luz libre (como ETABS) o eje a eje"),
    ("MASA_LOSA", "apoyos", "Masa de losas en una dirección: apoyos (repartida en sus vigas) o nudos (criterio ETABS)"),
]

E030 = [
    ("Z", 0.25, "Factor de zona"),
    ("U", 1.5, "Factor de uso (A2 esencial = 1.5)"),
    ("S", 1.30, "Factor de suelo"),
    ("TP", 0.60, "Periodo TP (s)"),
    ("TL", 2.00, "Periodo TL (s)"),
    ("R0", 8.0, "Coeficiente básico de reducción (pórticos de concreto armado = 8)"),
    ("Ia", 1.00, "Factor de irregularidad en altura (1 si es regular). Ver la salida 'verificaciones' y corregir"),
    ("Ip", 1.00, "Factor de irregularidad en planta (1 si es regular). Ver la salida 'verificaciones' y corregir"),
    ("ecc", 0.05, "Excentricidad accidental (fracción de la dimensión perpendicular)"),
    ("ecc_din", "sí", "¿Sumar la excentricidad accidental en el análisis dinámico? (art. 45: sí)"),
    ("ortogonal", 0.30, "Fracción del sismo en la dirección ortogonal (100 % + 30 %)"),
    ("amort", 0.05, "Amortiguamiento para la combinación CQC"),
    ("Vmin", 0.80, "V dinámico mínimo / V estático (0.80 regular, 0.90 irregular)"),
    ("fac_deriva", 0.75, "Factor para derivas inelásticas: 0.75 regular, 0.85 irregular (× R)"),
    ("lim_deriva", 0.007, "Deriva límite (concreto armado = 0.007)"),
    ("lim_piso_blando", 0.70, "Límite de rigidez Ki/Ki+1 para piso blando"),
    ("lim_torsion", 1.30, "Límite Δmáx/Δprom para irregularidad torsional"),
]

def _num(v, defecto=None):
    if v is None or (isinstance(v, float) and math.isnan(v)) or (isinstance(v, str) and v.strip() == ""): return defecto
    return v

def _txt(v):
    v = _num(v, "")
    if isinstance(v, float) and v.is_integer(): v = int(v)
    return str(v).strip()

# ------------------------------------------------------------------ lectura
def leer_excel(ruta):
    """Lee la plantilla y devuelve el diccionario de datos del edificio (mismas claves que el bloque A de los scripts)."""
    x = pd.read_excel(ruta, sheet_name=None, dtype=object)
    faltan = [h for h in HOJAS if h not in x]
    if faltan: raise ValueError(f"Faltan hojas en {ruta}: {faltan}")
    d = {}
    g = {_txt(r["Parámetro"]): r["Valor"] for _, r in x["General"].iterrows() if _txt(r["Parámetro"])}
    for k, v0, _ in GENERAL:
        v = _num(g.get(k), v0); d[k] = type(v0)(v) if not isinstance(v0, str) else str(v)
    d["TRAMOS"] = int(d["TRAMOS"])
    d["FUENTE_MASA"] = {"CM": d.pop("MASA_CM"), "CV": d.pop("MASA_CV"), "CV AZOTEA": d.pop("MASA_CV_AZOTEA")}
    d["PISOS"] = [(_txt(r["Piso"]), float(r["Altura (m)"])) for _, r in x["Pisos"].iterrows() if _txt(r["Piso"])]
    d["PUNTOS"] = {_txt(r["Punto"]): (float(r["X (m)"]), float(r["Y (m)"])) for _, r in x["Puntos"].iterrows() if _txt(r["Punto"])}
    rects = {}
    for _, r in x["Rectangulos"].iterrows():
        if _txt(r["Sección"]):
            rects.setdefault(_txt(r["Sección"]), []).append(tuple(float(r[c]) for c in HOJAS["Rectangulos"][0][1:]))
    d["SECCIONES"] = {}
    for _, r in x["Secciones"].iterrows():
        n = _txt(r["Sección"])
        if not n: continue
        t = _txt(r["Tipo"]).lower()
        mod = {k: float(_num(r[c])) for k, c in (("A", "mod A"), ("I2", "mod I2"), ("I3", "mod I3"), ("J", "mod J")) if _num(r[c]) is not None}
        if t == "rect": s = dict(tipo="rect", b=float(r["b (m)"]), h=float(r["h (m)"]))
        elif t == "poli": s = dict(tipo="poli", rects=rects.get(n, []))
        elif t == "variable": s = dict(tipo="variable", inicio=_txt(r["Inicio"]), fin=_txt(r["Fin"]))
        else: raise ValueError(f"Sección {n}: tipo '{t}' no reconocido (rect, poli o variable)")
        if mod: s["mod"] = mod
        d["SECCIONES"][n] = s
    d["COLUMNAS"] = [(_txt(r["Columna"]), _txt(r["Punto"]), _txt(r["Piso"]), _txt(r["Sección"]), float(_num(r["Zona rígida"], 0.0)))
                     for _, r in x["Columnas"].iterrows() if _txt(r["Columna"])]
    d["VIGAS"] = []
    for _, r in x["Vigas"].iterrows():
        if not _txt(r["Viga"]): continue
        xm, ym = _num(r["Xm curva (m)"]), _num(r["Ym curva (m)"])
        d["VIGAS"].append((_txt(r["Viga"]), _txt(r["Punto i"]), _txt(r["Punto j"]), _txt(r["Piso"]), _txt(r["Sección"]),
                           float(_num(r["Zona rígida"], 0.0)), (float(xm), float(ym)) if xm is not None else None))
    d["APOYOS"] = [_txt(r["Punto"]) for _, r in x["Apoyos"].iterrows() if _txt(r["Punto"])]
    losas, direc = {}, {}
    for _, r in x["Losas"].iterrows():
        n = _txt(r["Losa"])
        if not n: continue
        cont = [c.strip() for c in _txt(r["Contorno"]).split(",") if c.strip()]
        if n not in losas: losas[n] = (cont, {})
        direc[n] = _txt(r["Dirección"]).upper() or "2D"
        q = {lc: float(_num(r[f"{lc} (tf/m²)"], 0.0)) for lc in ("CM", "CV", "CV AZOTEA") if _num(r[f"{lc} (tf/m²)"]) not in (None, 0, 0.0)}
        losas[n][1][_txt(r["Piso"])] = q
    d["LOSAS"] = [(n, c, q) for n, (c, q) in losas.items()]
    d["DIRECCION_LOSA"] = direc
    e = {_txt(r["Parámetro"]): r["Valor"] for _, r in x["E030"].iterrows() if _txt(r["Parámetro"])}
    p = {}
    for k, v0, _ in E030:
        v = _num(e.get(k), v0)
        p[k] = (str(v).strip().lower() in ("sí", "si", "s", "true", "1", "yes")) if k == "ecc_din" else float(v)
    d["E030"] = p
    d["NOMBRE"] = _txt(g.get("NOMBRE", "")) or str(ruta).rsplit("/", 1)[-1].rsplit(".", 1)[0]
    leer_nl(x, d)
    return d

def _param(x, hoja, tabla):
    from . import nolineal as NL
    vals = {k: v for k, v, _ in tabla}
    if hoja in x:
        e = {_txt(r["Parámetro"]): r["Valor"] for _, r in x[hoja].iterrows() if _txt(r["Parámetro"])}
        for k, v0, _ in tabla:
            v = _num(e.get(k), v0)
            vals[k] = (str(v).strip() if v is not None else "") if isinstance(v0, str) else (int(v) if isinstance(v0, int) else float(v))
    return vals

def leer_nl(x, d):
    """Lee las hojas de las etapas 2 y 3 si existen (d['NL'], d['ARM_COL'], d['BARRAS_COL'], d['ARM_VIG'], d['SUELO'], d['ZAPATAS'])."""
    from . import nolineal as NL
    d["NL"] = _param(x, "No_lineal", NL.NO_LINEAL); d["SUELO"] = _param(x, "Suelo", NL.SUELO)
    d["NL"]["EXCLUIR_SECCIONES"] = [s.strip() for s in str(d["NL"]["EXCLUIR_SECCIONES"]).split(",") if s.strip()]
    d["ARM_COL"], d["BARRAS_COL"], d["ARM_VIG"], d["ZAPATAS"] = [], {}, [], {}
    if "Armado_columnas" in x:
        for _, r in x["Armado_columnas"].iterrows():
            if not _txt(r["Sección"]): continue
            d["ARM_COL"].append(dict(seccion=_txt(r["Sección"]), piso=_txt(r["Piso"]), barras=_txt(r["Barras"]),
                                     estribo=_txt(r["Estribo"]) or "3/8", s=float(_num(r["s (m)"], 0.10)),
                                     ramas=(int(_num(r["Ramas X"], 2)), int(_num(r["Ramas Y"], 2)))))
    if "Barras_columnas" in x:
        for _, r in x["Barras_columnas"].iterrows():
            if not _txt(r["Sección"]): continue
            db = _txt(r["Ø"]); A = _num(r["Área (cm²)"])
            A = float(A) * 1e-4 if A is not None else NL.AB[db]
            d["BARRAS_COL"].setdefault((_txt(r["Sección"]), _txt(r["Piso"])), []).append((float(r["x2 (m)"]), float(r["x3 (m)"]), A, db))
    if "Armado_vigas" in x:
        for _, r in x["Armado_vigas"].iterrows():
            if not _txt(r["Viga o sección"]): continue
            d["ARM_VIG"].append(dict(clave=_txt(r["Viga o sección"]), piso=_txt(r["Piso"]),
                                     sup_a=_txt(r["Sup apoyo"]), inf_a=_txt(r["Inf apoyo"]),
                                     sup_c=_txt(r["Sup centro"]) or _txt(r["Sup apoyo"]), inf_c=_txt(r["Inf centro"]) or _txt(r["Inf apoyo"]),
                                     estribo=_txt(r["Estribo"]) or "3/8", s=float(_num(r["s (m)"], 0.10))))
    if "Zapatas" in x:
        for _, r in x["Zapatas"].iterrows():
            p = _txt(r["Punto"])
            if not p: continue
            k = {}
            for c, n in (("kh X (tf/m)", "kh_X"), ("kr X (tf·m/rad)", "kr_X"), ("kh Y (tf/m)", "kh_Y"), ("kr Y (tf·m/rad)", "kr_Y"), ("kv (tf/m)", "kv")):
                if c in r and _num(r[c]) is not None: k[n] = float(r[c])
            d["ZAPATAS"][p] = dict(Bx=float(r["Bx (m)"]), By=float(r["By (m)"]), H=float(_num(r["H (m)"], 0.60)),
                                   rec=float(_num(r["Recubrimiento (m)"], 0.075)), acero_x=_txt(r["Acero X"]) or "5/8@0.20",
                                   acero_y=_txt(r["Acero Y"]) or _txt(r["Acero X"]) or "5/8@0.20", k=k)
    return d

def armado_columna(d, seccion, piso):
    """Armado de una columna: la fila con su sección y piso, o la de la sección con piso vacío."""
    filas = [a for a in d["ARM_COL"] if a["seccion"] == seccion and a["piso"] in (piso, "")]
    if not filas: return None
    return sorted(filas, key=lambda a: a["piso"] == "")[0]

def barras_columna(d, seccion, piso):
    return d["BARRAS_COL"].get((seccion, piso)) or d["BARRAS_COL"].get((seccion, ""))

def armado_viga(d, viga, seccion, piso):
    """Por nombre de viga (prioridad) y luego por sección; dentro de cada uno, el piso exacto antes que el vacío."""
    for clave in (viga, seccion):
        filas = [a for a in d["ARM_VIG"] if a["clave"] == clave and a["piso"] in (piso, "")]
        if filas: return sorted(filas, key=lambda a: a["piso"] == "")[0]
    return None

def validar_nl(d, etapa=2):
    """Revisa que estén los datos de la etapa 2 (armado, zapatas, suelo) y la etapa 3. Devuelve (errores, advertencias)."""
    from . import nolineal as NL
    E, W = [], []
    nl = d["NL"]
    if nl["MODELO"] not in ("fibras", "hibrido"): E.append("No_lineal: MODELO debe ser fibras o hibrido.")
    if nl["PATRON"] not in ("modal", "uniforme"): E.append("No_lineal: PATRON debe ser modal o uniforme.")
    if nl["TIPO_ATC"] not in ("A", "B", "C"): E.append("No_lineal: TIPO_ATC debe ser A, B o C.")
    for nom, p, piso, sec, rz in d["COLUMNAS"]:
        a = armado_columna(d, sec, piso)
        if a is None and not barras_columna(d, sec, piso):
            E.append(f"Armado_columnas: falta el armado de la sección '{sec}' (columna {nom}, {piso}).")
            continue
        try:
            if a and a["barras"]: NL.barras_txt(a["barras"])
            if a and a["estribo"] not in NL.AB: E.append(f"Armado_columnas: estribo '{a['estribo']}' no reconocido.")
        except ValueError as e: E.append(f"Armado_columnas: {e}")
    excl = set(nl["EXCLUIR_SECCIONES"])
    for nom, pi, pj, piso, sec, rz, pm in d["VIGAS"]:
        if sec in excl or pm is not None or d["SECCIONES"][sec]["tipo"] == "variable": continue
        a = armado_viga(d, nom, sec, piso)
        if a is None: E.append(f"Armado_vigas: falta el armado de la viga {nom} ({sec}, {piso}); dé el armado o excluya su sección."); continue
        for k in ("sup_a", "inf_a", "sup_c", "inf_c"):
            try:
                for c in str(a[k]).split(";"):
                    if c.strip(): NL.barras_txt(c)
            except ValueError as e: E.append(f"Armado_vigas ({nom}): {e}")
        if not a["sup_a"] or not a["inf_a"]: E.append(f"Armado_vigas: la viga {nom} necesita acero superior e inferior en el apoyo.")
    for p in d["APOYOS"]:
        if p not in d["ZAPATAS"]: (E if etapa >= 3 else W).append(f"Zapatas: falta la zapata del apoyo {p}" +
                                                                   (" (sin ella, ese apoyo no tendrá ISE)." if etapa < 3 else "."))
    for p, z in d["ZAPATAS"].items():
        if p not in d["APOYOS"]: W.append(f"Zapatas: el punto {p} no está en Apoyos; su zapata no se usa.")
        if not (z["Bx"] > 0 and z["By"] > 0 and z["H"] > 0): E.append(f"Zapatas: dimensiones no positivas en el punto {p}.")
        for k in ("acero_x", "acero_y"):
            try: _malla(z[k])
            except ValueError as e: E.append(f"Zapatas ({p}): {e}")
    s = d["SUELO"]
    for k in ("VS0", "GAMMA_S", "QADM", "DF"):
        if not s[k] > 0: E.append(f"Suelo: {k} debe ser > 0.")
    if not 0 < s["G_G0"] <= 1: E.append("Suelo: G_G0 debe estar entre 0 y 1.")
    return E, W

def _malla(txt):
    """'5/8@0.175' -> (diámetro, separación)."""
    from . import nolineal as NL
    t = str(txt).replace("Ø", "").replace(" ", "")
    if "@" not in t: raise ValueError(f"acero '{txt}' sin formato Ø@separación (p. ej. 5/8@0.175)")
    db, s = t.split("@")
    if db not in NL.AB: raise ValueError(f"diámetro '{db}' no reconocido en '{txt}'")
    return db, float(s)

# ------------------------------------------------------------------ validación
def validar(d):
    """Revisa la coherencia de los datos. Devuelve (errores, advertencias); con errores no se debe modelar."""
    E, W = [], []
    pisos = [p for p, _ in d["PISOS"]]; P = d["PUNTOS"]; S = d["SECCIONES"]
    if len(set(pisos)) != len(pisos): E.append("Hay pisos repetidos en la hoja Pisos.")
    for p, h in d["PISOS"]:
        if not h > 0: E.append(f"Pisos: el entrepiso {p} tiene altura {h} (debe ser > 0).")
    for n, s in S.items():
        if s["tipo"] == "poli" and not s["rects"]: E.append(f"Secciones: '{n}' es poli pero no tiene rectángulos en la hoja Rectangulos.")
        if s["tipo"] == "rect" and not (s["b"] > 0 and s["h"] > 0): E.append(f"Secciones: '{n}' tiene b o h no positivos.")
        if s["tipo"] == "variable":
            for k in ("inicio", "fin"):
                if s[k] not in S or S[s[k]]["tipo"] == "variable": E.append(f"Secciones: '{n}' usa {k} = '{s[k]}', que no existe o no es rect/poli.")
        for (a, b, c, e_) in s.get("rects", []):
            if not (c > a and e_ > b): E.append(f"Rectangulos: un rectángulo de '{n}' tiene mín ≥ máx.")
    vistos = set()
    for nom, pt, piso, sec, rz in d["COLUMNAS"]:
        if pt not in P: E.append(f"Columnas: {nom} usa el punto '{pt}', que no está en Puntos.")
        if piso not in pisos: E.append(f"Columnas: {nom} usa el piso '{piso}', que no está en Pisos.")
        if sec not in S: E.append(f"Columnas: {nom} usa la sección '{sec}', que no está en Secciones.")
        if not 0 <= rz <= 1: E.append(f"Columnas: {nom} tiene zona rígida {rz} (debe estar entre 0 y 1).")
        if (pt, piso) in vistos: E.append(f"Columnas: hay dos columnas en el punto {pt}, piso {piso}.")
        vistos.add((pt, piso))
    col_en = vistos
    for pt, piso in col_en:     # continuidad: una columna debe arrancar en la base o sobre otra columna
        i = pisos.index(piso) if piso in pisos else -1
        if i > 0 and (pt, pisos[i - 1]) not in col_en: W.append(f"Columnas: la columna del punto {pt} en {piso} no tiene columna debajo (arranca sobre viga).")
        if i == 0 and pt not in d["APOYOS"]: E.append(f"Apoyos: el punto {pt} tiene columna en el primer piso pero no está en Apoyos.")
    for a in d["APOYOS"]:
        if (a, pisos[0]) not in col_en: W.append(f"Apoyos: el punto {a} no tiene columna en el primer piso (el apoyo no se usará).")
    for nom, pi, pj, piso, sec, rz, pm in d["VIGAS"]:
        for q in (pi, pj):
            if q not in P: E.append(f"Vigas: {nom} usa el punto '{q}', que no está en Puntos.")
        if piso not in pisos: E.append(f"Vigas: {nom} ({piso}) usa un piso que no está en Pisos.")
        if sec not in S: E.append(f"Vigas: {nom} usa la sección '{sec}', que no está en Secciones.")
        if pi == pj: E.append(f"Vigas: {nom} empieza y termina en el mismo punto.")
    for n, cont, q in d["LOSAS"]:
        for c in cont:
            if c not in P: E.append(f"Losas: {n} usa el punto '{c}', que no está en Puntos.")
        if len(cont) < 3: E.append(f"Losas: {n} tiene menos de 3 puntos en el contorno.")
        for piso in q:
            if piso not in pisos: E.append(f"Losas: {n} tiene cargas en el piso '{piso}', que no está en Pisos.")
        if d["DIRECCION_LOSA"].get(n, "2D") not in ("X", "Y", "2D"): E.append(f"Losas: {n} tiene dirección no válida (X, Y o 2D).")
    p = d["E030"]
    for k in ("Z", "U", "S", "TP", "TL", "R0", "Ia", "Ip"):
        if not p[k] > 0: E.append(f"E030: {k} debe ser > 0.")
    if p["Ia"] < 1 or p["Ip"] < 1:
        if not (0 < p["Ia"] <= 1 and 0 < p["Ip"] <= 1): E.append("E030: Ia e Ip deben estar entre 0 y 1.")
    if p["Ia"] * p["Ip"] < 1 and (p["Vmin"] < 0.9 or p["fac_deriva"] < 0.85):
        W.append("E030: la estructura se declaró irregular (Ia·Ip < 1) pero Vmin < 0.90 o fac_deriva < 0.85 (art. 44 y 50).")
    return E, W

# ------------------------------------------------------------------ escritura de la plantilla
def escribir_excel(d, ruta, vacia=False):
    """Escribe los datos en la plantilla Excel (con hoja LEEME y formato). vacia=True deja solo encabezados y una fila de ejemplo."""
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.utils import get_column_letter
    wb = Workbook(); ws = wb.active; ws.title = "LEEME"
    filas = {h: [] for h in HOJAS}
    gen = dict(FC=d["FC"], NU=d["NU"], GAMMA=d["GAMMA"], TRAMOS=d["TRAMOS"], MASA_CM=d["FUENTE_MASA"]["CM"],
               MASA_CV=d["FUENTE_MASA"]["CV"], MASA_CV_AZOTEA=d["FUENTE_MASA"]["CV AZOTEA"], ELEMENTO=d["ELEMENTO"],
               MASA_VIGAS=d["MASA_VIGAS"], PESO_VIGAS=d["PESO_VIGAS"], MASA_LOSA=d["MASA_LOSA"])
    filas["General"] = [("NOMBRE", d.get("NOMBRE", ""), "Nombre del edificio o del caso (aparece en tablas y gráficos)")] + \
                       [(k, gen[k], txt) for k, _, txt in GENERAL]
    filas["Pisos"] = [list(t) for t in d["PISOS"]]
    filas["Puntos"] = [(k, x, y) for k, (x, y) in d["PUNTOS"].items()]
    for n, s in d["SECCIONES"].items():
        m = s.get("mod", {})
        filas["Secciones"].append((n, s["tipo"], s.get("b"), s.get("h"), s.get("inicio"), s.get("fin"), m.get("A"), m.get("I2"), m.get("I3"), m.get("J")))
        for r in s.get("rects", []): filas["Rectangulos"].append((n, *r))
    filas["Columnas"] = [list(c) for c in d["COLUMNAS"]]
    filas["Vigas"] = [(n, a, b, p, s, rz, *(pm if pm else (None, None))) for n, a, b, p, s, rz, pm in d["VIGAS"]]
    filas["Apoyos"] = [(a,) for a in d["APOYOS"]]
    for n, cont, q in d["LOSAS"]:
        for piso, c in q.items():
            filas["Losas"].append((n, ", ".join(cont), d["DIRECCION_LOSA"].get(n, "2D"), piso, c.get("CM"), c.get("CV"), c.get("CV AZOTEA")))
    pe = d.get("E030", {k: v for k, v, _ in E030})
    filas["E030"] = [(k, ("sí" if pe[k] else "no") if k == "ecc_din" else pe[k], txt) for k, _, txt in E030]
    from . import nolineal as NL
    TODAS = dict(HOJAS)
    if "NL" in d or vacia:
        TODAS.update(HOJAS_NL)
        nl = d.get("NL", NL.por_defecto(NL.NO_LINEAL)); su = d.get("SUELO", NL.por_defecto(NL.SUELO))
        filas["No_lineal"] = [(k, ", ".join(nl[k]) if isinstance(nl[k], list) else nl[k], txt) for k, _, txt in NL.NO_LINEAL]
        filas["Suelo"] = [(k, su[k], txt) for k, _, txt in NL.SUELO]
        filas["Armado_columnas"] = [(a["seccion"], a["piso"], a["barras"], a["estribo"], a["s"], *a["ramas"]) for a in d.get("ARM_COL", [])]
        filas["Barras_columnas"] = [(s_, p_, x, y, db, round(A * 1e4, 4)) for (s_, p_), bs in d.get("BARRAS_COL", {}).items() for x, y, A, db in bs]
        filas["Armado_vigas"] = [(a["clave"], a["piso"], a["sup_a"], a["inf_a"], a["sup_c"], a["inf_c"], a["estribo"], a["s"]) for a in d.get("ARM_VIG", [])]
        filas["Zapatas"] = [(p_, z["Bx"], z["By"], z["H"], z["rec"], z["acero_x"], z["acero_y"],
                             *(z["k"].get(k) for k in ("kh_X", "kr_X", "kh_Y", "kr_Y", "kv"))) for p_, z in d.get("ZAPATAS", {}).items()]
        if vacia and not filas["Armado_columnas"]:
            filas["Armado_columnas"] = [("C30x60", "", "8Ø5/8", "3/8", 0.10, 2, 2)]
            filas["Armado_vigas"] = [("V30x50", "", "3Ø5/8; 2Ø1/2", "3Ø5/8", "2Ø5/8", "3Ø5/8", "3/8", 0.10)]
            filas["Zapatas"] = [("1", 1.80, 1.80, 0.60, 0.075, "5/8@0.20", "5/8@0.20")]
    if vacia:
        for h in TODAS:
            if h not in ("General", "E030", "No_lineal", "Suelo") and h in filas and len(filas[h]) > 1: filas[h] = filas[h][:1]
    azul, gris = Font(color="0000FF", name="Arial"), PatternFill("solid", fgColor="E8EEF7")
    neg = Font(bold=True, name="Arial", color="FFFFFF"); cab = PatternFill("solid", fgColor="2A5D9F")
    ws["A1"] = "Plantilla de datos del edificio — herramienta sismo_ise"; ws["A1"].font = Font(bold=True, size=14, name="Arial")
    ws["A2"] = "Unidades: tf, m, s (f'c en kg/cm²). Llene las celdas en azul. No cambie los nombres de las hojas ni de las columnas."
    ws["A3"] = "Después de llenar: en Python, datos = entrada.leer_excel('archivo.xlsx'); errores, avisos = entrada.validar(datos)."
    ws["A5"] = "Hoja"; ws["B5"] = "Qué contiene"
    for c in ("A5", "B5"): ws[c].font = neg; ws[c].fill = cab
    for i, (h, (cols, txt)) in enumerate(TODAS.items(), 6):
        ws.cell(i, 1, h).font = Font(bold=True, name="Arial"); ws.cell(i, 2, txt).alignment = Alignment(wrap_text=True, vertical="top")
    ws.column_dimensions["A"].width = 16; ws.column_dimensions["B"].width = 120
    for h, (cols, txt) in TODAS.items():
        s = wb.create_sheet(h); s.append(cols)
        for j in range(1, len(cols) + 1):
            c = s.cell(1, j); c.font = neg; c.fill = cab; c.alignment = Alignment(wrap_text=True, vertical="center")
        for r in filas[h]: s.append([None if (isinstance(v, float) and math.isnan(v)) else v for v in r])
        for row in s.iter_rows(min_row=2):
            for c in row:
                editable = not (h in ("General", "E030", "No_lineal", "Suelo") and c.column in (1, 3))
                c.font = azul if editable else Font(name="Arial")
                if not editable: c.fill = gris
        for j, col in enumerate(cols, 1):
            ancho = max([len(str(col))] + [len(str(r[j - 1])) for r in filas[h] if j - 1 < len(r) and r[j - 1] is not None][:200])
            s.column_dimensions[get_column_letter(j)].width = min(max(10, ancho + 2), 70)
        s.freeze_panes = "A2"
    wb.save(ruta); return ruta

# ------------------------------------------------------------------ migración desde los scripts antiguos
def desde_script(ruta_py, nombre=None):
    """Ejecuta solo el bloque de datos (A) de un script autónomo y devuelve el diccionario de datos."""
    txt = open(ruta_py, encoding="utf-8").read()
    a = txt.index("#  A. DATOS DE ENTRADA"); b = txt.index("#  B. CONSTRUCCIÓN")
    ns = {}; exec(txt[a:b], ns)
    d = {k: ns[k] for k in ("FC", "NU", "GAMMA", "TRAMOS", "FUENTE_MASA", "ELEMENTO", "MASA_VIGAS", "PESO_VIGAS", "MASA_LOSA",
                            "PISOS", "PUNTOS", "SECCIONES", "COLUMNAS", "VIGAS", "APOYOS", "LOSAS", "DIRECCION_LOSA")}
    d["PUNTOS"] = {k: (float(x), float(y)) for k, (x, y) in d["PUNTOS"].items()}
    d["NOMBRE"] = nombre or ruta_py.rsplit("/", 1)[-1].rsplit(".", 1)[0]
    d["E030"] = {k: v for k, v, _ in E030}
    return d
