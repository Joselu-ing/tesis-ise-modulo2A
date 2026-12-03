# -*- coding: utf-8 -*-
"""
Agrega a los Excel del ejemplo Módulo 2A (2 y 3 niveles) los datos de las etapas 2 y 3, tal como se usaron en la tesis:
  · armado de columnas con la posición de cada barra (planos del expediente técnico de liquidación, UNSCH 2018),
  · armado de vigas por tipo de pórtico (cortes de las láminas de vigas), estribos Ø3/8",
  · zapatas Z-1, Z-2, Z-3 (lámina de cimentación) y parámetros del suelo del estudio de mecánica de suelos.
Necesita los scripts de la tesis (carpeta codigo/ise del anexo digital): ruta en la variable RUTA_ISE o ../../ise.
Uso:  python validacion/crear_ejemplo_modulo2A_nl.py
"""
import os, sys
AQUI = os.path.dirname(os.path.abspath(__file__)); RAIZ = os.path.dirname(AQUI); sys.path.insert(0, RAIZ)
RUTA_ISE = os.environ.get("RUTA_ISE", os.path.join(RAIZ, "..", "ise"))
sys.path.insert(0, RUTA_ISE)
from sismo_ise import entrada, nolineal as NL
import armado as ARM                      # de la tesis: barras leídas de los planos

ZAP_TIPO = {"Z-1": (1.90, 1.60), "Z-2": (1.60, 1.30), "Z-3": (1.40, 1.20), "Z-1G": (1.60, 1.90)}
ZAP_EN = {"11": "Z-1", "5": "Z-1", "6": "Z-1", "7": "Z-1", "8": "Z-1", "12": "Z-1", "16": "Z-1G",
          "13": "Z-2", "14": "Z-2", "15": "Z-2", "1": "Z-2", "3": "Z-2", "4": "Z-2", "9": "Z-3", "2": "Z-3", "10": "Z-3"}
TIPO_Y = {0.0: "Y_ACF", 8.4: "Y_ACF", 21.0: "Y_ACF", 4.2: "Y_BDE", 12.6: "Y_BDE", 16.8: "Y_BDE"}

def texto(lista):
    return "; ".join(t for t, capa in sorted(lista, key=lambda q: q[1]))

for n in ("2N", "3N"):
    ruta = os.path.join(RAIZ, "ejemplos", "Modulo2A", f"Modulo2A_{n}.xlsx")
    d = entrada.leer_excel(ruta)
    NIV = ["Base"] + [p for p, _ in d["PISOS"]]
    nl = NL.por_defecto(NL.NO_LINEAL); nl["EXCLUIR_SECCIONES"] = ["V(15x30)"]; d["NL"] = nl
    d["SUELO"] = NL.por_defecto(NL.SUELO); d["SUELO"]["COMBOS_E060"] = "gravedad"      # como en la tesis
    d["ARM_COL"], d["BARRAS_COL"], d["ARM_VIG"], d["ZAPATAS"] = [], {}, [], {}
    vistos = set()
    for nom, p, piso, sec, rz in d["COLUMNAS"]:
        if (sec, piso) in vistos: continue
        vistos.add((sec, piso)); niv = NIV.index(piso)
        rects = NL.rects_de(d["SECCIONES"][sec])
        bs = ARM.barras_columna(sec, rects, niv)
        d["BARRAS_COL"][(sec, piso)] = [(round(x, 5), round(y, 5), A, db) for x, y, A, db in bs]
        celda = ARM._D[f"{ARM.CELDA[sec[:2].upper()]}_{1 if niv <= 1 else 2}"]
        d["ARM_COL"].append(dict(seccion=sec, piso=piso, barras=celda["rotulo"].replace('"', ""), estribo="3/8", s=0.125, ramas=(2, 2)))
    for nom, pi, pj, piso, sec, rz, pm in d["VIGAS"]:
        if sec in nl["EXCLUIR_SECCIONES"] or pm is not None or d["SECCIONES"][sec]["tipo"] == "variable": continue
        (x1, y1), (x2, y2) = d["PUNTOS"][pi], d["PUNTOS"][pj]
        if abs(y1 - y2) < 1e-6: tipo = "X"
        elif abs(x1 - x2) < 1e-6 and round(x1, 3) in TIPO_Y: tipo = TIPO_Y[round(x1, 3)]
        else: continue
        if any(a["clave"] == nom for a in d["ARM_VIG"]): continue
        v = ARM.VIGAS[tipo]
        d["ARM_VIG"].append(dict(clave=nom, piso="", sup_a=texto(v["apoyo_sup"]), inf_a=texto(v["apoyo_inf"]),
                                 sup_c=texto(v["centro_sup"]), inf_c=texto(v["centro_inf"]), estribo="3/8", s=v["s"]))
    for p in d["APOYOS"]:
        Bx, By = ZAP_TIPO[ZAP_EN[p]]
        d["ZAPATAS"][p] = dict(Bx=Bx, By=By, H=0.60, rec=0.070, acero_x="5/8@0.175", acero_y="5/8@0.175", k={})
    entrada.escribir_excel(d, ruta)
    print("escrito:", ruta, len(d["ARM_COL"]), "armados de columna,", len(d["ARM_VIG"]), "vigas,", len(d["ZAPATAS"]), "zapatas")
