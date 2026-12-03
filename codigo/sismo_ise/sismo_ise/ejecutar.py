# -*- coding: utf-8 -*-
"""
ejecutar.py — Corre las etapas completas para un edificio.

  etapa1: datos -> validación -> modelo 3D -> E.030 -> Excel y figuras
  etapa2: pushover 2D en X e Y, con base empotrada y con ISE -> curvas, bilineales, variaciones por la ISE y desempeño
          (ATC-40, FEMA 440, ASCE 41-23) -> Excel y figuras
  etapa3: reacciones 3D -> verificación de zapatas (E.050, E.060) -> cabeceo y giros (ASCE 41-23) -> Excel y figuras

Desde Python / Colab:
    from sismo_ise import ejecutar
    M = ejecutar.etapa1("mi_edificio.xlsx", "resultados")
    P = ejecutar.etapa2("mi_edificio.xlsx", "resultados")
    Z = ejecutar.etapa3("mi_edificio.xlsx", "resultados", P)
Desde la terminal:
    python -m sismo_ise.ejecutar mi_edificio.xlsx resultados [1|2|3|todo]
"""
import os, sys
import pandas as pd
from . import entrada, e030

def exportar_excel(M, p, ruta):
    """Escribe las tablas de resultados (una hoja por tabla)."""
    with pd.ExcelWriter(ruta, engine="openpyxl") as xw:
        e030.verificaciones(M, p).to_excel(xw, sheet_name="Verificaciones")
        e030.tabla_modal(M).to_excel(xw, sheet_name="Modal")
        e030.tabla_pisos(M, p).T.to_excel(xw, sheet_name="Pisos")
        e030.tabla_derivas(M, p).to_excel(xw, sheet_name="Derivas")
        for d, D in ((0, "X"), (1, "Y")):
            e030.reparto_cortante(M, d).to_excel(xw, sheet_name=f"Cortante columnas {D}", index=False)
        pd.DataFrame([(k, v) for k, v in p.items()], columns=["Parámetro", "Valor"]).to_excel(xw, sheet_name="Parámetros E030", index=False)
    return ruta

def figuras(M, p, carpeta):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from . import graficos as G
    figs = {"modelo_3d": G.fig_modelo_3d(M), "modos_3d": G.fig_modos_3d(M), "planta_CM_CR": G.fig_planta(M),
            "espectro": G.fig_espectro(p), "deriva_X": G.fig_deriva_estilo([M], p, 0), "deriva_Y": G.fig_deriva_estilo([M], p, 1),
            "reparto_cortante_X": G.fig_reparto_cortante(M, 0), "reparto_cortante_Y": G.fig_reparto_cortante(M, 1)}
    os.makedirs(carpeta, exist_ok=True); rutas = []
    for k, f in figs.items():
        r = os.path.join(carpeta, f"{k}.png"); f.savefig(r, dpi=150, bbox_inches="tight"); plt.close(f); rutas.append(r)
    return rutas

def etapa1(ruta_excel, carpeta="resultados", con_figuras=True):
    """Lee y valida los datos, arma el modelo, hace el análisis E.030 y guarda tablas y figuras en 'carpeta'."""
    os.makedirs(carpeta, exist_ok=True)
    datos = entrada.leer_excel(ruta_excel)
    errores, avisos = entrada.validar(datos)
    for a in avisos: print("AVISO:", a)
    if errores:
        for e in errores: print("ERROR:", e)
        raise ValueError(f"{len(errores)} errores en los datos: corríjalos en el Excel y vuelva a ejecutar.")
    p = e030.parametros(datos)
    M = e030.analisis_E030(datos, p)
    nombre = datos["NOMBRE"]
    print(f"\n=== {nombre} ===   R = R0·Ia·Ip = {p['R0']:g}·{p['Ia']:g}·{p['Ip']:g} = {p['R']:g}")
    print(e030.tabla_modal(M).head(6).round(3).to_string())
    print(e030.verificaciones(M, p).to_string())
    ruta = exportar_excel(M, p, os.path.join(carpeta, "resultados_E030.xlsx")); print("\nTablas:", ruta)
    if con_figuras: print("Figuras:", len(figuras(M, p, carpeta)), "en", carpeta)
    return M

def _leer(ruta_excel, etapa):
    datos = entrada.leer_excel(ruta_excel)
    E, W = entrada.validar(datos); E2, W2 = entrada.validar_nl(datos, etapa); E += E2; W += W2
    for a in W: print("AVISO:", a)
    if E:
        for e in E: print("ERROR:", e)
        raise ValueError(f"{len(E)} errores en los datos: corríjalos en el Excel y vuelva a ejecutar.")
    return datos

def _guardar(fig, carpeta, nombre):
    import matplotlib.pyplot as plt
    r = os.path.join(carpeta, nombre + ".png"); fig.savefig(r, dpi=150, bbox_inches="tight"); plt.close(fig); return r

ETQ = {"rigida": "base empotrada", "ise": "con ISE"}

def etapa2(ruta_excel, carpeta="resultados", direcciones=("X", "Y"), bases=("rigida", "ise"), con_figuras=True):
    """Pushover 2D en cada dirección con base empotrada y con ISE, bilineal, variación por la ISE y desempeño por tres métodos.
    Devuelve {(dirección, base): dict(R=pushover, E=desempeño)}."""
    import pickle, numpy as np
    import matplotlib; matplotlib.use("Agg")
    from . import modelo2d as M2, desempeno as DS, graficos_nl as GN
    os.makedirs(carpeta, exist_ok=True); datos = _leer(ruta_excel, 2); c = DS.config(datos)
    print(f"\n=== {datos['NOMBRE']} — etapa 2: pushover y desempeño (modelo {datos['NL']['MODELO']}) ===")
    D3 = M2.datos_3d(datos); out = {}
    for d in direcciones:
        marcos, ais = M2.porticos(datos, d)
        print(f"Dirección {d}: pórticos {', '.join(m['nombre'] for m in marcos)}" + (f"; columnas aisladas {', '.join(ais)}" if ais else ""))
        for b in bases:
            R = M2.caso(datos, d, b, D3=D3); E = DS.evaluar(R, c); out[(d, b)] = dict(R=R, E=E)
    pickle.dump(out, open(os.path.join(carpeta, "etapa2.pkl"), "wb"))
    nom = {"rigida": "Base empotrada", "ise": "Con ISE"}
    filas, var, curvas = [], [], {}
    for (d, b), v in out.items():
        bl = v["R"]["bil"]; filas.append({"Dirección": d, "Base": nom[b], "T1 (s)": v["R"]["T"][0], "Ke (tf/m)": bl["Ke"], "Vy (tf)": bl["Vy"],
                                          "Vmax (tf)": bl["Vmax"], "du (cm)": 100 * bl["du"], "μ": bl["mu"], "Estado último": bl["causa"],
                                          "Error axial (%)": 100 * v["R"]["err_axial"]})
        curvas[f"{d} {nom[b]}"] = pd.DataFrame({"Desplazamiento techo (m)": v["R"]["curva"][:, 0], "Cortante basal (tf)": v["R"]["curva"][:, 1]})
    for d in direcciones:
        if (d, "rigida") in out and (d, "ise") in out:
            a, i = out[(d, "rigida")]["R"], out[(d, "ise")]["R"]
            for k, lab in (("Ke", "Rigidez inicial Ke"), ("Vy", "Fluencia Vy"), ("Vmax", "Resistencia máxima Vmax"), ("du", "Desplazamiento último du"), ("mu", "Ductilidad μ")):
                var.append({"Dirección": d, "Indicador": lab, "Base empotrada": a["bil"][k], "Con ISE": i["bil"][k],
                            "Variación (%)": 100 * (i["bil"][k] / a["bil"][k] - 1)})
            var.append({"Dirección": d, "Indicador": "Periodo T1 (s)", "Base empotrada": a["T"][0], "Con ISE": i["T"][0], "Variación (%)": 100 * (i["T"][0] / a["T"][0] - 1)})
    des = DS.tabla({f"{d} {nom[b]}": v["E"] for (d, b), v in out.items()})
    ruta = os.path.join(carpeta, "resultados_pushover_desempeno.xlsx")
    with pd.ExcelWriter(ruta, engine="openpyxl") as xw:
        pd.DataFrame(filas).to_excel(xw, sheet_name="Bilineales", index=False)
        if var: pd.DataFrame(var).to_excel(xw, sheet_name="Variación por ISE", index=False)
        des.to_excel(xw, sheet_name="Desempeño", index=False)
        for k, t in curvas.items(): t.to_excel(xw, sheet_name=f"Curva {k}"[:31], index=False)
        pd.DataFrame([(k, v) for k, v in {**c, "SISMOS": str(c["SISMOS"]), "VIGA": str(c["VIGA"])}.items()], columns=["Parámetro", "Valor"]).to_excel(xw, sheet_name="Parámetros", index=False)
    print(pd.DataFrame(filas).round(3).to_string(index=False)); print("\nTablas:", ruta)
    if con_figuras:
        n = 0
        for d in direcciones:
            cs = {nom[b]: out[(d, b)]["R"] for b in bases if (d, b) in out}
            _guardar(GN.fig_curvas(cs, f"Curvas de capacidad, dirección {d}"), carpeta, f"curvas_capacidad_{d}"); n += 1
            for b in bases:
                if (d, b) not in out: continue
                R, E = out[(d, b)]["R"], out[(d, b)]["E"]
                _guardar(GN.fig_adrs(R, c, E, f"Espectro de capacidad, {d}, {ETQ[b]}"), carpeta, f"espectro_capacidad_{d}_{b}")
                _guardar(GN.fig_derivas(R, E, titulo=f"Derivas, {d}, {ETQ[b]}"), carpeta, f"derivas_{d}_{b}")
                e = E["DE"]["ATC-40"]
                if e["ok"]: _guardar(GN.fig_rotulas(R, c, e["paso"], f"Rótulas en el sismo de diseño (ATC-40), {d}, {ETQ[b]}"), carpeta, f"rotulas_DE_{d}_{b}")
                n += 3
        print("Figuras:", n, "en", carpeta)
    return out

def etapa3(ruta_excel, carpeta="resultados", P=None, direcciones=("X", "Y"), con_figuras=True):
    """Verificación de zapatas: E.050 y E.060 con las reacciones 3D, cabeceo (Mc) con el pushover con ISE y giros con el pushover
    sobre lecho de Winkler. P = resultado de etapa2 (si no se da, se lee etapa2.pkl de la carpeta o se calcula)."""
    import pickle
    import matplotlib; matplotlib.use("Agg")
    from . import modelo2d as M2, desempeno as DS, zapatas as ZP, graficos_nl as GN
    os.makedirs(carpeta, exist_ok=True); datos = _leer(ruta_excel, 3); c = DS.config(datos)
    print(f"\n=== {datos['NOMBRE']} — etapa 3: verificación de zapatas ===")
    reac = ZP.reacciones(datos); filas = ZP.verificar(datos, reac); T = ZP.tabla(datos, filas)
    f2 = os.path.join(carpeta, "etapa2.pkl")
    if P is None and os.path.exists(f2): P = pickle.load(open(f2, "rb"))
    D3 = M2.datos_3d(datos); CAB, GIR = {}, {}
    for d in direcciones:
        R = P[(d, "ise")]["R"] if P and (d, "ise") in P else M2.caso(datos, d, "ise", D3=D3)
        CAB[d] = ZP.cabeceo(datos, R, c)
        Rw = M2.caso(datos, d, "ise", D3=D3, winkler=True); GIR[d] = ZP.giros(datos, Rw, c)
    pickle.dump(dict(reac=reac, filas=filas, cabeceo=CAB, giros=GIR), open(os.path.join(carpeta, "etapa3.pkl"), "wb"))
    ruta = os.path.join(carpeta, "resultados_zapatas.xlsx")
    with pd.ExcelWriter(ruta, engine="openpyxl") as xw:
        T.to_excel(xw, sheet_name="E.050 y E.060")
        for d in direcciones:
            for s in ("DE", "ME"):
                if CAB[d][s]: pd.DataFrame(CAB[d][s]["zapatas"]).T.to_excel(xw, sheet_name=f"Cabeceo Mc {d} {s}")
                if GIR[d][s]: pd.DataFrame(GIR[d][s]["zapatas"]).T.to_excel(xw, sheet_name=f"Giros 8-8 {d} {s}")
        filas_r = [{"Punto": p, "Caso": lc, "Fx": v[0], "Fy": v[1], "Fz": v[2], "Mx": v[3], "My": v[4]} for lc, G in reac["grav"].items() for p, v in G.items()]
        filas_r += [{"Punto": p, "Caso": f"Sismo {D}", "Fx": v[0], "Fy": v[1], "Fz": v[2], "Mx": v[3], "My": v[4]} for D, S in reac["sismo"].items() for p, v in S["R"].items()]
        pd.DataFrame(filas_r).to_excel(xw, sheet_name="Reacciones 3D", index=False)
    pd.set_option("display.width", 250)
    print(T.round(2).to_string())
    for d in direcciones:
        for s in ("DE", "ME"):
            g = GIR[d][s]
            if g:
                niv = [z["nivel"] for z in g["zapatas"].values()]
                print(f"Giros {d} {s}: " + ", ".join(f"{k} {niv.count(k)}" for k in ("IO", "LS", "CP", ">CP")))
            else:
                print(f"Giros {d} {s}: sin punto de desempeño (la demanda de la ASCE 41-23 supera el desplazamiento último del pushover)")
    print("\nTablas:", ruta)
    if con_figuras:
        _guardar(GN.fig_zapatas(T, "Zapatas: relaciones demanda/capacidad"), carpeta, "zapatas_demanda_capacidad")
        _guardar(GN.fig_planta_zapatas(datos, T, "Planta de cimentación: verificación E.050 y E.060"), carpeta, "zapatas_planta")
        for d in direcciones:
            for s in ("DE", "ME"):
                if GIR[d][s]: _guardar(GN.fig_giros(GIR[d][s]["zapatas"], f"Giros de cabeceo, {d}, {s} (ASCE 41-23, Tabla 8-8)"), carpeta, f"zapatas_giros_{d}_{s}")
        print("Figuras de zapatas en", carpeta)
    return dict(tabla=T, cabeceo=CAB, giros=GIR, reac=reac)

def todo(ruta_excel, carpeta="resultados"):
    M = etapa1(ruta_excel, carpeta); P = etapa2(ruta_excel, carpeta); Z = etapa3(ruta_excel, carpeta, P)
    return M, P, Z

if __name__ == "__main__":
    if len(sys.argv) < 2: print(__doc__); sys.exit(1)
    ruta, carpeta = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "resultados")
    et = sys.argv[3] if len(sys.argv) > 3 else "1"
    {"1": lambda: etapa1(ruta, carpeta), "2": lambda: etapa2(ruta, carpeta), "3": lambda: etapa3(ruta, carpeta), "todo": lambda: todo(ruta, carpeta)}[et]()
