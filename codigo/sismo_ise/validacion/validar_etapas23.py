# -*- coding: utf-8 -*-
"""
Valida las etapas 2 y 3 contra los resultados de la tesis (Módulo 2A, 2 y 3 niveles):
pushover 2D (T1, Ke, Vy, Vmax, du, μ), desempeño (desplazamiento del techo por ATC-40, FEMA 440 y ASCE 41-23),
verificación de zapatas (presiones, deslizamiento, resistencia) y giros de cabeceo (Tabla 8-8 de la ASCE 41-23).
Escribe validacion_etapas23.json y validacion_etapas23.md.   Uso: python validacion/validar_etapas23.py   (unos 10 minutos)
"""
import os, sys, io, json, contextlib, numpy as np
AQUI = os.path.dirname(os.path.abspath(__file__)); RAIZ = os.path.dirname(AQUI); sys.path.insert(0, RAIZ)
from sismo_ise import entrada, modelo2d as M2, desempeno as DS, zapatas as ZP

ref = json.load(open(os.path.join(AQUI, "referencia_tesis_etapas23.json")))
res, lineas = {}, ["# Validación de las etapas 2 y 3 contra la tesis", "",
                   "Diferencia relativa = (herramienta − tesis) / tesis. Datos: ejemplos/Modulo2A/Modulo2A_2N.xlsx y _3N.xlsx.", ""]
for n in ("2N", "3N"):
    d = entrada.leer_excel(os.path.join(RAIZ, "ejemplos", "Modulo2A", f"Modulo2A_{n}.xlsx")); c = DS.config(d); r = ref[n]
    with contextlib.redirect_stdout(io.StringIO()): D3 = M2.datos_3d(d)
    out = {"pushover": {}, "desempeno": {}, "zapatas": {}, "giros": {}}
    lineas += [f"## {n}", "", "### Pushover", "", "| Caso | T1 | Ke | Vy | Vmax | du | μ |", "|---|---|---|---|---|---|---|"]
    RR = {}
    for k, v in r["pushover"].items():
        dr, b = k.split("_"); R = M2.caso(d, dr, b, D3=D3, verbose=False); RR[k] = R; bl = R["bil"]
        h = dict(T1=R["T"][0], Ke=bl["Ke"], Vy=bl["Vy"], Vmax=bl["Vmax"], du=bl["du"], mu=bl["mu"]); out["pushover"][k] = h
        lineas.append(f"| {k} | " + " | ".join(f"{h[q]:.3g} / {v[q]:.3g} ({100 * (h[q] / v[q] - 1):+.1f} %)" for q in ("T1", "Ke", "Vy", "Vmax", "du", "mu")) + " |")
    lineas += ["", "### Desempeño (dirección Y): desplazamiento del techo en cm, herramienta / tesis", "",
               "| Caso | Sismo | ATC-40 | FEMA 440 | ASCE 41-23 | Nivel (ATC-40) |", "|---|---|---|---|---|---|"]
    for k, v in r["desempeno"].items():
        E = DS.evaluar(RR[k], c); out["desempeno"][k] = {s: {m: dict(droof=e.get("droof"), nivel=e["nivel_txt"]) for m, e in E[s].items()} for s in E}
        for s in ("SE", "DE", "ME"):
            lineas.append(f"| {k} | {s} | " + " | ".join(f"{100 * E[s][m]['droof']:.2f} / {100 * v[s][m]['droof']:.2f}" for m in ("ATC-40", "FEMA 440", "ASCE 41-23"))
                          + f" | {E[s]['ATC-40']['nivel_txt']} / {v[s]['ATC-40']['nivel']} |")
    with contextlib.redirect_stdout(io.StringIO()): reac = ZP.reacciones(d)
    d["SUELO"]["COMBOS_E060"] = "gravedad"
    F = {x["punto"]: x for x in ZP.verificar(d, reac)}
    lineas += ["", "### Zapatas (E.050 y E.060): máxima diferencia en las 16 zapatas", ""]
    dif = {q: max(abs(F[p][q] / v[q] - 1) for p, v in r["zapatas"].items() if v[q]) for q in ("q_serv", "FS_desl")}
    dif["q_sis"] = max(abs(F[p]["q_sis"] / v["q_sis"] - 1) for p, v in r["zapatas"].items() if v["q_sis"] > 0)
    dif["DC_grav"] = max(abs(max(F[p]["DC_punz"], F[p]["DC_corte"], F[p]["DC_flex"]) / v["DC_grav"] - 1) for p, v in r["zapatas"].items())
    est = sum(F[p]["estado_sis"] == v["estado_sis"] for p, v in r["zapatas"].items())
    lineas += [f"- Presión en servicio: {100 * dif['q_serv']:.2f} %; presión con sismo: {100 * dif['q_sis']:.2f} %; "
               f"FS de deslizamiento: {100 * dif['FS_desl']:.2f} %; D/C de resistencia: {100 * dif['DC_grav']:.2f} %.",
               f"- Posición de la resultante con sismo igual a la de la tesis en {est} de 16 zapatas."]
    out["zapatas"] = dict(dif=dif, estado_igual=est)
    lineas += ["", "### Giros de cabeceo (Tabla 8-8): nivel por zapata", "", "| Caso | Coinciden | Diferencias |", "|---|---|---|"]
    for dr in "XY":
        with contextlib.redirect_stdout(io.StringIO()): Rw = M2.caso(d, dr, "ise", D3=D3, winkler=True, verbose=False)
        G = ZP.giros(d, Rw, c)
        for s in ("DE", "ME"):
            k = f"{dr}_{s}"; v = r["giros"][k]; z = G[s]["zapatas"]
            igual = [p for p in v if z[p]["nivel"] == v[p]["nivel"]]
            dist = [f"zapata {p}: {z[p]['nivel']} (θ = {1e3 * z[p]['theta']:.1f} mrad) / {v[p]['nivel']} (θ = {1e3 * v[p]['theta']:.1f} mrad)" for p in v if p not in igual]
            out["giros"][k] = dict(coinciden=len(igual), total=len(v), dif_theta=max(abs(z[p]["theta"] / v[p]["theta"] - 1) for p in v))
            lineas.append(f"| {k} | {len(igual)} de {len(v)} | {'; '.join(dist) or '—'} |")
    lineas.append(""); res[n] = out; print(n, "listo", flush=True)
lineas += ["## Por qué no es idéntico", "",
           "La carga axial de gravedad de cada columna, a la que se iguala el modelo 2D, sale del modelo 3D elástico de la etapa 1;",
           "en la tesis salió del modelo 3D de fibras. Difieren hasta un 6 % por columna, lo que cambia poco el pushover y algo más",
           "los giros de las zapatas con poca carga axial, cuyo límite de la Tabla 8-8 depende de Ac/Af."]
json.dump(res, open(os.path.join(AQUI, "validacion_etapas23.json"), "w"), indent=1, default=float)
open(os.path.join(AQUI, "validacion_etapas23.md"), "w", encoding="utf-8").write("\n".join(lineas))
print("\n".join(lineas))
