# -*- coding: utf-8 -*-
"""
Verifica que la instalación reproduce los resultados de la tesis (Módulo 2A): etapa 1 (E.030 con R = 4.5, 2 y 3 niveles)
y, en unos dos minutos más, las etapas 2 y 3 en el caso de 3 niveles con ISE, dirección Y.
Uso:  python validacion/verificar_instalacion.py      (desde la carpeta principal del paquete)
"""
import os, sys, io, json, contextlib, numpy as np
AQUI = os.path.dirname(os.path.abspath(__file__)); RAIZ = os.path.dirname(AQUI); sys.path.insert(0, RAIZ)
from sismo_ise import entrada, e030
ref = json.load(open(os.path.join(AQUI, "referencia_tesis_etapa1.json")))
ok = True
for n in ("2N", "3N"):
    with contextlib.redirect_stdout(io.StringIO()):
        d = entrada.leer_excel(os.path.join(RAIZ, "ejemplos", "Modulo2A", f"Modulo2A_{n}.xlsx")); p = e030.parametros(d)
        M = e030.analisis_E030(d, p)
    f = p["fac_deriva"] * p["R"]
    calc = {"T": M["T"][:6], "P": M["P"], **{f"Vest_{D}": M["est"][k]["V"] for k, D in ((0, "X"), (1, "Y"))},
            **{f"Vdin_{D}": M["din"][k]["V"] for k, D in ((0, "X"), (1, "Y"))},
            **{f"deriva_{D}": f * np.array(M["din"][k]["deriva"]) for k, D in ((0, "X"), (1, "Y"))},
            **{f"torsion_{D}": M["torsion"][k] for k, D in ((0, "X"), (1, "Y"))}}
    for k, v in calc.items():
        e = float(np.max(np.abs(np.array(v, float) - np.array(ref[n][k], float)) / np.maximum(np.abs(np.array(ref[n][k], float)), 1e-9)))
        estado = "OK" if e < 1e-4 else "DIFERENTE"; ok &= e < 1e-4
        print(f"{n} {k:10s} error relativo {e:.1e}  {estado}")
# ---------- etapas 2 y 3 (3 niveles, con ISE, dirección Y): tolerancia 2 %
from sismo_ise import modelo2d as M2, desempeno as DS, zapatas as ZP
r23 = json.load(open(os.path.join(AQUI, "referencia_tesis_etapas23.json")))["3N"]
with contextlib.redirect_stdout(io.StringIO()):
    d = entrada.leer_excel(os.path.join(RAIZ, "ejemplos", "Modulo2A", "Modulo2A_3N.xlsx")); c = DS.config(d)
    R = M2.caso(d, "Y", "ise", verbose=False); E = DS.evaluar(R, c)
    F = {x["punto"]: x for x in ZP.verificar(d, ZP.reacciones(d))}
pares = [(f"pushover {k}", R["bil"][k] if k != "T1" else R["T"][0], r23["pushover"]["Y_ise"][k]) for k in ("T1", "Ke", "Vy", "Vmax", "mu")]
pares += [(f"desempeño {s} {m}", E[s][m]["droof"], r23["desempeno"]["Y_ise"][s][m]["droof"]) for s in ("DE", "ME") for m in ("ATC-40", "FEMA 440", "ASCE 41-23")]
pares += [(f"zapata {p} q servicio", F[p]["q_serv"], v["q_serv"]) for p, v in list(r23["zapatas"].items())[:4]]
for nom, a, b in pares:
    e = abs(a / b - 1); estado = "OK" if e < 0.02 else "DIFERENTE"; ok &= e < 0.02
    print(f"3N {nom:28s} error relativo {e:.1e}  {estado}")

print("\nRESULTADO:", "la instalación reproduce la tesis" if ok else "hay diferencias: revise la versión de OpenSeesPy y los datos")
