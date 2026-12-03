# Edificio de prueba distinto al Módulo 2A: 4 pisos, 3 x 2 vanos (5 m x 6 m), columnas 40x40, vigas 30x55, losa 2D
import os, sys
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, RAIZ)
from sismo_ise import entrada, nolineal as NL
xs, ys = [0, 5, 10, 15], [0, 6, 12]
P = {f"{i}{j}": (float(x), float(y)) for i, x in enumerate(xs) for j, y in enumerate(ys)}
pisos = [("P1", 3.5), ("P2", 3.0), ("P3", 3.0), ("P4", 3.0)]
d = dict(NOMBRE="Edificio de prueba - 4 pisos", FC=280.0, NU=0.2, GAMMA=2.4, TRAMOS=4,
         FUENTE_MASA={"CM": 1.0, "CV": 0.5, "CV AZOTEA": 0.25}, ELEMENTO="Timoshenko", MASA_VIGAS="extremos",
         PESO_VIGAS="luz libre", MASA_LOSA="apoyos", PISOS=pisos, PUNTOS=P,
         SECCIONES={"C40x40": dict(tipo="rect", b=0.40, h=0.40), "V30x55": dict(tipo="rect", b=0.30, h=0.55)},
         COLUMNAS=[(f"C{k}", k, p, "C40x40", 0.0 if p == "P1" else 0.5) for p, _ in pisos for k in P],
         VIGAS=[], APOYOS=list(P), LOSAS=[], DIRECCION_LOSA={})
for p, _ in pisos:
    for i in range(len(xs)):
        for j in range(len(ys) - 1): d["VIGAS"].append((f"VY{i}{j}", f"{i}{j}", f"{i}{j+1}", p, "V30x55", 0.5, None))
    for j in range(len(ys)):
        for i in range(len(xs) - 1): d["VIGAS"].append((f"VX{i}{j}", f"{i}{j}", f"{i+1}{j}", p, "V30x55", 0.5, None))
for i in range(len(xs) - 1):
    for j in range(len(ys) - 1):
        n = f"L{i}{j}"; cont = [f"{i}{j}", f"{i+1}{j}", f"{i+1}{j+1}", f"{i}{j+1}"]
        q = {p: ({"CM": 0.40, "CV AZOTEA": 0.10} if p == "P4" else {"CM": 0.50, "CV": 0.25}) for p, _ in pisos}
        d["LOSAS"].append((n, cont, q)); d["DIRECCION_LOSA"][n] = "2D"
d["E030"] = {k: v for k, v, _ in entrada.E030}
d["E030"].update(Z=0.45, U=1.0, S=1.05, TP=0.6, TL=2.0, R0=8.0, Ia=1.0, Ip=1.0, Vmin=0.80, fac_deriva=0.75)
# etapas 2 y 3: armado supuesto, zapatas cuadradas y suelo genérico (edificio de prueba, no es un caso real)
d["NL"] = NL.por_defecto(NL.NO_LINEAL); d["NL"]["EXCLUIR_SECCIONES"] = []
d["SUELO"] = NL.por_defecto(NL.SUELO); d["SUELO"].update(VS0=250.0, GAMMA_S=1.80, DF=1.80, QADM=30.0, FRICCION=30.0)
d["ARM_COL"] = [dict(seccion="C40x40", piso="", barras="8Ø3/4", estribo="3/8", s=0.10, ramas=(2, 2))]
d["BARRAS_COL"] = {}
d["ARM_VIG"] = [dict(clave="V30x55", piso="", sup_a="3Ø3/4+1Ø5/8", inf_a="3Ø5/8", sup_c="2Ø5/8", inf_c="3Ø5/8", estribo="3/8", s=0.15)]
d["ZAPATAS"] = {k: dict(Bx=2.0 if k[0] in "03" or k[1] in "02" else 2.4, By=2.0 if k[0] in "03" or k[1] in "02" else 2.4, H=0.60,
                        rec=0.075, acero_x="5/8@0.15", acero_y="5/8@0.15", k={}) for k in P}
entrada.escribir_excel(d, os.path.join(RAIZ, "ejemplos", "Edificio_prueba", "Edificio_prueba_4P.xlsx"))
# metrado manual del peso sísmico del piso típico (P2) para comparar
A = 15 * 12; losa = A * (0.50 + 0.5 * 0.25)
col = 12 * 0.4 * 0.4 * 2.4 * (3.0 / 2 + 3.0 / 2)                  # mitad de la columna de arriba y de abajo
Lv = 4 * 2 * (6 - 0.4) + 3 * 3 * (5 - 0.4)                          # luz libre: 8 vanos de 6 m y 9 de 5 m
vig = Lv * 0.30 * 0.55 * 2.4
print(f"Metrado manual piso P2: losa {losa:.2f} + columnas {col:.2f} + vigas {vig:.2f} = {losa+col+vig:.2f} tf")
