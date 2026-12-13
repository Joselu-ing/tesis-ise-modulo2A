# -*- coding: utf-8 -*-
"""
Pabellón Módulo 2A EPIC-UNSCH — con el nivel añadido (3 niveles)
MODELO AUTÓNOMO EN OPENSEESPY (validación del modelo de ETABS)
  · Parte A: SOLO datos de entrada (como se leen de los planos): materiales, pisos, ejes, dimensiones de secciones,
    columnas, vigas y cargas de losa.
  · Parte B: el script calcula por sí mismo A, I, J, zonas rígidas, peso propio, peso sísmico, centro de masa,
    inercia rotacional y arma el modelo (diafragma rígido por piso).
Unidades: tf, m, s.   Generado: 18/11/2026
"""

# =====================================================================================
#  A. DATOS DE ENTRADA
# =====================================================================================
FC = 210.0            # f'c (kg/cm²)
NU = 0.20             # Poisson
GAMMA = 2.4           # peso específico del concreto (tf/m³)
TRAMOS = 4            # tramos para vigas curvas y vigas de sección variable
FUENTE_MASA = {"CM": 1.00, "CV": 0.50, "CV AZOTEA": 0.25}   # P = 100 % CM + 50 % CV + 25 % CV techo (E.030)
ELEMENTO = "Timoshenko"        # "Timoshenko" (flexión + cortante, como ETABS; zonas rígidas como brazos) o "Euler-Bernoulli" (solo flexión; sensibilidad)
MASA_VIGAS = "extremos"   # peso propio de vigas: "extremos" (a sus nudos, como ETABS) o "centro"
PESO_VIGAS = "luz libre"  # longitud para el peso propio de vigas: "luz libre" (cara a cara, como ETABS) o "eje a eje"
MASA_LOSA = "apoyos"      # losas en una dirección: "apoyos" = masa repartida a lo largo de sus vigas de apoyo (modelo base);
                          # "nudos" = masa concentrada en los nudos de esas vigas (criterio de ETABS; solo sensibilidad)

PISOS = [  # (nombre, altura de entrepiso en m), de abajo hacia arriba
    ("Story1", 5.40),
    ("Story2", 3.20),
    ("Story3", 3.20),
]

PUNTOS = {  # punto: (X, Y) en m

    "1": (4.2, 11.2),
    "2": (8.4, 11.2),
    "3": (12.6, 11.2),
    "4": (16.8, 11.2),
    "5": (4.2, 3),
    "6": (8.4, 3),
    "7": (12.6, 3),
    "8": (16.8, 3),
    "9": (0, 11.2),
    "10": (21, 11.2),
    "11": (0, 3),
    "12": (21, 3),
    "13": (0, 7.1),
    "14": (8.4, 7.1),
    "15": (21, 7.1),
    "16": (23, 3),
    "17": (0, 0),
    "18": (4.2, 0),
    "19": (8.4, 0),
    "20": (12.6, 0),
    "21": (16.8, 0),
    "22": (21, 0),
    "23": (23, 0),
    "24": (25.925, 0),
    "25": (25.925, 3),
    "26": (21.812, 9.99977),
    "27": (22.4457, 8.69654),
    "30": (22.8883, 7.31665),
    "31": (23.1307, 5.88796),
    "51": (23.1682, 4.43932),
}

# Secciones: rect -> b (ancho, eje 3) y h (peralte, eje 2); poli -> rectángulos (x2_min, x3_min, x2_max, x3_max)
# En columnas: eje 2 = X global, eje 3 = Y global.  mod = modificadores de rigidez del .e2k
SECCIONES = {
    "CL (75x30) INFERIOR DERECHO 1 PISO": dict(tipo="poli", rects=[(0.075, -0.375, 0.375, 0.375), (-0.375, -0.375, 0.075, -0.075)]),
    "CL (75x30) SUPERIOR DERECHO 1 PISO": dict(tipo="poli", rects=[(-0.375, -0.375, 0.375, -0.075), (-0.375, -0.075, -0.075, 0.375)]),
    "CL (75x30) SUPERIOR IZQUIERDO 1 PISO": dict(tipo="poli", rects=[(-0.375, -0.375, -0.075, 0.375), (-0.075, 0.075, 0.375, 0.375)]),
    "CL (75x30)INFERIOR IZQUIERDO 1 PISO": dict(tipo="poli", rects=[(-0.375, 0.075, 0.375, 0.375), (0.075, -0.375, 0.375, 0.075)]),
    "CR(30X75)": dict(tipo="rect", b=0.75, h=0.3),
    "CT(75x50-30x30) SUPERIOR": dict(tipo="poli", rects=[(-0.375, -0.25, 0.375, 0.05), (-0.15, 0.05, 0.15, 0.25)]),
    "CT(75x50-30x30)INFERIOR": dict(tipo="poli", rects=[(-0.375, -0.05, 0.375, 0.25), (-0.15, -0.25, 0.15, -0.05)]),
    "V(15x30)": dict(tipo="rect", b=0.15, h=0.3),
    "V(30x50)": dict(tipo="rect", b=0.3, h=0.5, mod={'J': 1e-05}),
    "V(30x60)": dict(tipo="rect", b=0.3, h=0.6, mod={'J': 1e-05}),
    "VTR(30x60--30x30)": dict(tipo="variable", inicio="V(30x30)", fin="V(30x60)"),
    "V(30x30)": dict(tipo="rect", b=0.3, h=0.3),
}

COLUMNAS = [  # (nombre, punto, piso, sección, factor de zona rígida)
    ("C1", "1", "Story1", "CT(75x50-30x30) SUPERIOR", 0.0),
    ("C10", "10", "Story1", "CL (75x30) SUPERIOR DERECHO 1 PISO", 0.0),
    ("C11", "11", "Story1", "CL (75x30)INFERIOR IZQUIERDO 1 PISO", 0.0),
    ("C12", "12", "Story1", "CL (75x30) INFERIOR DERECHO 1 PISO", 0.0),
    ("C13", "13", "Story1", "CR(30X75)", 0.0),
    ("C14", "14", "Story1", "CR(30X75)", 0.0),
    ("C15", "15", "Story1", "CR(30X75)", 0.0),
    ("C16", "16", "Story1", "CR(30X75)", 0.0),
    ("C2", "2", "Story1", "CT(75x50-30x30) SUPERIOR", 0.0),
    ("C3", "3", "Story1", "CT(75x50-30x30) SUPERIOR", 0.0),
    ("C4", "4", "Story1", "CT(75x50-30x30) SUPERIOR", 0.0),
    ("C5", "5", "Story1", "CT(75x50-30x30)INFERIOR", 0.0),
    ("C6", "6", "Story1", "CT(75x50-30x30)INFERIOR", 0.0),
    ("C7", "7", "Story1", "CT(75x50-30x30)INFERIOR", 0.0),
    ("C8", "8", "Story1", "CT(75x50-30x30)INFERIOR", 0.0),
    ("C9", "9", "Story1", "CL (75x30) SUPERIOR IZQUIERDO 1 PISO", 0.0),
    ("C1", "1", "Story2", "CT(75x50-30x30) SUPERIOR", 0.5),
    ("C10", "10", "Story2", "CL (75x30) SUPERIOR DERECHO 1 PISO", 0.5),
    ("C11", "11", "Story2", "CL (75x30)INFERIOR IZQUIERDO 1 PISO", 0.5),
    ("C12", "12", "Story2", "CL (75x30) INFERIOR DERECHO 1 PISO", 0.5),
    ("C13", "13", "Story2", "CR(30X75)", 0.5),
    ("C14", "14", "Story2", "CR(30X75)", 0.5),
    ("C15", "15", "Story2", "CR(30X75)", 0.5),
    ("C16", "16", "Story2", "CR(30X75)", 0.5),
    ("C2", "2", "Story2", "CT(75x50-30x30) SUPERIOR", 0.5),
    ("C3", "3", "Story2", "CT(75x50-30x30) SUPERIOR", 0.5),
    ("C4", "4", "Story2", "CT(75x50-30x30) SUPERIOR", 0.5),
    ("C5", "5", "Story2", "CT(75x50-30x30)INFERIOR", 0.5),
    ("C6", "6", "Story2", "CT(75x50-30x30)INFERIOR", 0.5),
    ("C7", "7", "Story2", "CT(75x50-30x30)INFERIOR", 0.5),
    ("C8", "8", "Story2", "CT(75x50-30x30)INFERIOR", 0.5),
    ("C9", "9", "Story2", "CL (75x30) SUPERIOR IZQUIERDO 1 PISO", 0.5),
    ("C1", "1", "Story3", "CT(75x50-30x30) SUPERIOR", 0.5),
    ("C10", "10", "Story3", "CL (75x30) SUPERIOR DERECHO 1 PISO", 0.5),
    ("C11", "11", "Story3", "CL (75x30)INFERIOR IZQUIERDO 1 PISO", 0.5),
    ("C12", "12", "Story3", "CL (75x30) INFERIOR DERECHO 1 PISO", 0.5),
    ("C13", "13", "Story3", "CR(30X75)", 0.5),
    ("C14", "14", "Story3", "CR(30X75)", 0.5),
    ("C15", "15", "Story3", "CR(30X75)", 0.5),
    ("C16", "16", "Story3", "CR(30X75)", 0.5),
    ("C2", "2", "Story3", "CT(75x50-30x30) SUPERIOR", 0.5),
    ("C3", "3", "Story3", "CT(75x50-30x30) SUPERIOR", 0.5),
    ("C4", "4", "Story3", "CT(75x50-30x30) SUPERIOR", 0.5),
    ("C5", "5", "Story3", "CT(75x50-30x30)INFERIOR", 0.5),
    ("C6", "6", "Story3", "CT(75x50-30x30)INFERIOR", 0.5),
    ("C7", "7", "Story3", "CT(75x50-30x30)INFERIOR", 0.5),
    ("C8", "8", "Story3", "CT(75x50-30x30)INFERIOR", 0.5),
    ("C9", "9", "Story3", "CL (75x30) SUPERIOR IZQUIERDO 1 PISO", 0.5),
]

VIGAS = [  # (nombre, punto i, punto j, piso, sección, factor de zona rígida, punto medio si es curva)
    ("B1", "9", "1", "Story1", "V(30x50)", 0.5, None),
    ("B10", "8", "12", "Story1", "V(30x50)", 0.5, None),
    ("B11", "12", "16", "Story1", "V(30x50)", 0.5, None),
    ("B12", "11", "13", "Story1", "V(30x60)", 0.5, None),
    ("B13", "13", "9", "Story1", "V(30x60)", 0.5, None),
    ("B14", "6", "14", "Story1", "V(30x60)", 0.5, None),
    ("B15", "14", "2", "Story1", "V(30x60)", 0.5, None),
    ("B16", "12", "15", "Story1", "V(30x60)", 0.5, None),
    ("B17", "15", "10", "Story1", "V(30x60)", 0.5, None),
    ("B18", "5", "1", "Story1", "V(30x60)", 0.5, None),
    ("B19", "7", "3", "Story1", "V(30x60)", 0.5, None),
    ("B2", "1", "2", "Story1", "V(30x50)", 0.5, None),
    ("B20", "8", "4", "Story1", "V(30x60)", 0.5, None),
    ("B21", "17", "11", "Story1", "VTR(30x60--30x30)", 0.5, None),
    ("B22", "18", "5", "Story1", "VTR(30x60--30x30)", 0.5, None),
    ("B23", "19", "6", "Story1", "VTR(30x60--30x30)", 0.5, None),
    ("B24", "20", "7", "Story1", "VTR(30x60--30x30)", 0.5, None),
    ("B25", "21", "8", "Story1", "VTR(30x60--30x30)", 0.5, None),
    ("B26", "22", "12", "Story1", "VTR(30x60--30x30)", 0.5, None),
    ("B27", "17", "18", "Story1", "V(15x30)", 0.5, None),
    ("B28", "18", "19", "Story1", "V(15x30)", 0.5, None),
    ("B29", "19", "20", "Story1", "V(15x30)", 0.5, None),
    ("B3", "2", "3", "Story1", "V(30x50)", 0.5, None),
    ("B30", "20", "21", "Story1", "V(15x30)", 0.5, None),
    ("B31", "21", "22", "Story1", "V(15x30)", 0.5, None),
    ("B32", "22", "23", "Story1", "V(15x30)", 0.5, None),
    ("B33", "23", "24", "Story1", "V(15x30)", 0.5, None),
    ("B34", "16", "25", "Story1", "V(15x30)", 0.5, None),
    ("B35", "24", "25", "Story1", "V(15x30)", 0.5, None),
    ("B36", "23", "16", "Story1", "VTR(30x60--30x30)", 0.5, None),
    ("B4", "3", "4", "Story1", "V(30x50)", 0.5, None),
    ("B5", "4", "10", "Story1", "V(30x50)", 0.5, None),
    ("B58", "10", "26", "Story1", "V(30x60)", 0.0, (21.4274, 10.6143)),
    ("B59", "26", "27", "Story1", "V(30x60)", 0.0, (22.152, 9.35942)),
    ("B6", "11", "5", "Story1", "V(30x50)", 0.5, None),
    ("B60", "27", "30", "Story1", "V(30x60)", 0.0, (22.6915, 8.01447)),
    ("B61", "30", "31", "Story1", "V(30x60)", 0.0, (23.0349, 6.60662)),
    ("B62", "31", "51", "Story1", "V(30x60)", 0.0, (23.1753, 5.16431)),
    ("B63", "16", "51", "Story1", "V(30x60)", 0.0, (23.1097, 3.71667)),
    ("B7", "5", "6", "Story1", "V(30x50)", 0.5, None),
    ("B8", "6", "7", "Story1", "V(30x50)", 0.5, None),
    ("B9", "7", "8", "Story1", "V(30x50)", 0.5, None),
    ("B1", "9", "1", "Story2", "V(30x50)", 0.5, None),
    ("B10", "8", "12", "Story2", "V(30x50)", 0.5, None),
    ("B11", "12", "16", "Story2", "V(30x50)", 0.5, None),
    ("B12", "11", "13", "Story2", "V(30x60)", 0.5, None),
    ("B13", "13", "9", "Story2", "V(30x60)", 0.5, None),
    ("B14", "6", "14", "Story2", "V(30x60)", 0.5, None),
    ("B15", "14", "2", "Story2", "V(30x60)", 0.5, None),
    ("B16", "12", "15", "Story2", "V(30x60)", 0.5, None),
    ("B17", "15", "10", "Story2", "V(30x60)", 0.5, None),
    ("B18", "5", "1", "Story2", "V(30x60)", 0.5, None),
    ("B19", "7", "3", "Story2", "V(30x60)", 0.5, None),
    ("B2", "1", "2", "Story2", "V(30x50)", 0.5, None),
    ("B20", "8", "4", "Story2", "V(30x60)", 0.5, None),
    ("B21", "17", "11", "Story2", "VTR(30x60--30x30)", 0.5, None),
    ("B22", "18", "5", "Story2", "VTR(30x60--30x30)", 0.5, None),
    ("B23", "19", "6", "Story2", "VTR(30x60--30x30)", 0.5, None),
    ("B24", "20", "7", "Story2", "VTR(30x60--30x30)", 0.5, None),
    ("B25", "21", "8", "Story2", "VTR(30x60--30x30)", 0.5, None),
    ("B26", "22", "12", "Story2", "VTR(30x60--30x30)", 0.5, None),
    ("B27", "17", "18", "Story2", "V(15x30)", 0.5, None),
    ("B28", "18", "19", "Story2", "V(15x30)", 0.5, None),
    ("B29", "19", "20", "Story2", "V(15x30)", 0.5, None),
    ("B3", "2", "3", "Story2", "V(30x50)", 0.5, None),
    ("B30", "20", "21", "Story2", "V(15x30)", 0.5, None),
    ("B31", "21", "22", "Story2", "V(15x30)", 0.5, None),
    ("B32", "22", "23", "Story2", "V(15x30)", 0.5, None),
    ("B33", "23", "24", "Story2", "V(15x30)", 0.5, None),
    ("B34", "16", "25", "Story2", "V(15x30)", 0.5, None),
    ("B35", "24", "25", "Story2", "V(15x30)", 0.5, None),
    ("B36", "23", "16", "Story2", "VTR(30x60--30x30)", 0.5, None),
    ("B4", "3", "4", "Story2", "V(30x50)", 0.5, None),
    ("B5", "4", "10", "Story2", "V(30x50)", 0.5, None),
    ("B58", "10", "26", "Story2", "V(30x60)", 0.0, (21.4274, 10.6143)),
    ("B59", "26", "27", "Story2", "V(30x60)", 0.0, (22.152, 9.35942)),
    ("B6", "11", "5", "Story2", "V(30x50)", 0.5, None),
    ("B60", "27", "30", "Story2", "V(30x60)", 0.0, (22.6915, 8.01447)),
    ("B61", "30", "31", "Story2", "V(30x60)", 0.0, (23.0349, 6.60662)),
    ("B62", "31", "51", "Story2", "V(30x60)", 0.0, (23.1753, 5.16431)),
    ("B63", "16", "51", "Story2", "V(30x60)", 0.0, (23.1097, 3.71667)),
    ("B7", "5", "6", "Story2", "V(30x50)", 0.5, None),
    ("B8", "6", "7", "Story2", "V(30x50)", 0.5, None),
    ("B9", "7", "8", "Story2", "V(30x50)", 0.5, None),
    ("B1", "9", "1", "Story3", "V(30x50)", 0.5, None),
    ("B10", "8", "12", "Story3", "V(30x50)", 0.5, None),
    ("B11", "12", "16", "Story3", "V(30x50)", 0.5, None),
    ("B12", "11", "13", "Story3", "V(30x60)", 0.5, None),
    ("B13", "13", "9", "Story3", "V(30x60)", 0.5, None),
    ("B14", "6", "14", "Story3", "V(30x60)", 0.5, None),
    ("B15", "14", "2", "Story3", "V(30x60)", 0.5, None),
    ("B16", "12", "15", "Story3", "V(30x60)", 0.5, None),
    ("B17", "15", "10", "Story3", "V(30x60)", 0.5, None),
    ("B18", "5", "1", "Story3", "V(30x60)", 0.5, None),
    ("B19", "7", "3", "Story3", "V(30x60)", 0.5, None),
    ("B2", "1", "2", "Story3", "V(30x50)", 0.5, None),
    ("B20", "8", "4", "Story3", "V(30x60)", 0.5, None),
    ("B3", "2", "3", "Story3", "V(30x50)", 0.5, None),
    ("B4", "3", "4", "Story3", "V(30x50)", 0.5, None),
    ("B5", "4", "10", "Story3", "V(30x50)", 0.5, None),
    ("B58", "10", "26", "Story3", "V(30x60)", 0.0, (21.4274, 10.6143)),
    ("B59", "26", "27", "Story3", "V(30x60)", 0.0, (22.152, 9.35942)),
    ("B6", "11", "5", "Story3", "V(30x50)", 0.5, None),
    ("B60", "27", "30", "Story3", "V(30x60)", 0.0, (22.6915, 8.01447)),
    ("B61", "30", "31", "Story3", "V(30x60)", 0.0, (23.0349, 6.60662)),
    ("B62", "31", "51", "Story3", "V(30x60)", 0.0, (23.1753, 5.16431)),
    ("B63", "16", "51", "Story3", "V(30x60)", 0.0, (23.1097, 3.71667)),
    ("B7", "5", "6", "Story3", "V(30x50)", 0.5, None),
    ("B8", "6", "7", "Story3", "V(30x50)", 0.5, None),
    ("B9", "7", "8", "Story3", "V(30x50)", 0.5, None),
]

APOYOS = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16"]   # empotrados en la base

LOSAS = [  # (nombre, puntos del contorno, {piso: {patrón: carga en tf/m²}})
    ("F4", ['11', '5', '1', '9'], {'Story1': {'CM': 0.5, 'CV': 0.25}, 'Story2': {'CM': 0.5, 'CV': 0.25}, 'Story3': {'CV AZOTEA': 0.1, 'CM': 0.4}}),
    ("F5", ['5', '6', '2', '1'], {'Story1': {'CM': 0.5, 'CV': 0.25}, 'Story2': {'CM': 0.5, 'CV': 0.25}, 'Story3': {'CV AZOTEA': 0.1, 'CM': 0.4}}),
    ("F6", ['6', '7', '3', '2'], {'Story1': {'CM': 0.5, 'CV': 0.25}, 'Story2': {'CM': 0.5, 'CV': 0.25}, 'Story3': {'CV AZOTEA': 0.1, 'CM': 0.4}}),
    ("F7", ['7', '8', '4', '3'], {'Story1': {'CM': 0.5, 'CV': 0.25}, 'Story2': {'CM': 0.5, 'CV': 0.25}, 'Story3': {'CV AZOTEA': 0.1, 'CM': 0.4}}),
    ("F8", ['8', '12', '10', '4'], {'Story1': {'CM': 0.5, 'CV': 0.25}, 'Story2': {'CM': 0.5, 'CV': 0.25}, 'Story3': {'CV AZOTEA': 0.1, 'CM': 0.4}}),
    ("F9", ['17', '18', '5', '11'], {'Story1': {'CM': 0.35, 'CV': 0.4}, 'Story2': {'CM': 0.35, 'CV': 0.4}}),
    ("F10", ['18', '19', '6', '5'], {'Story1': {'CM': 0.35, 'CV': 0.4}, 'Story2': {'CM': 0.35, 'CV': 0.4}}),
    ("F11", ['19', '20', '7', '6'], {'Story1': {'CM': 0.35, 'CV': 0.4}, 'Story2': {'CM': 0.35, 'CV': 0.4}}),
    ("F12", ['20', '21', '8', '7'], {'Story1': {'CM': 0.35, 'CV': 0.4}, 'Story2': {'CM': 0.35, 'CV': 0.4}}),
    ("F14", ['22', '23', '16', '12'], {'Story1': {'CM': 0.35, 'CV': 0.4}, 'Story2': {'CM': 0.35, 'CV': 0.4}}),
    ("F15", ['23', '24', '25', '16'], {'Story1': {'CM': 0.35, 'CV': 0.4}, 'Story2': {'CM': 0.35, 'CV': 0.4}}),
    ("F17", ['12', '16', '51', '31', '30', '27', '26', '10'], {'Story2': {'CV': 0.25, 'CM': 0.5}, 'Story1': {'CV': 0.25, 'CM': 0.5}, 'Story3': {'CV AZOTEA': 0.1, 'CM': 0.4}}),
    ("F1", ['21', '22', '12', '8'], {'Story1': {'CM': 0.35, 'CV': 0.4}, 'Story2': {'CM': 0.35, 'CV': 0.4}}),
]

# Dirección de trabajo de cada losa: 'X' o 'Y' = aligerado en una dirección (viguetas en X o en Y); '2D' = en dos direcciones
DIRECCION_LOSA = {   # leído del .e2k (ONEWAYLOADDIST de la sección asignada y ángulo del eje local)
    "F4": "X",   # sección LN MENBRANEE
    "F5": "X",   # sección LN MENBRANEE
    "F6": "X",   # sección LN MENBRANEE
    "F7": "X",   # sección LN MENBRANEE
    "F8": "X",   # sección LN MENBRANEE
    "F9": "X",   # sección LN MENBRANEE
    "F10": "X",   # sección LN MENBRANEE
    "F11": "X",   # sección LN MENBRANEE
    "F12": "X",   # sección LN MENBRANEE
    "F14": "X",   # sección LN MENBRANEE
    "F15": "X",   # sección LN MENBRANEE
    "F17": "X",   # sección LN MENBRANEE
    "F1": "X",   # sección LN MENBRANEE
}

# =====================================================================================
#  B. CONSTRUCCIÓN DEL MODELO (todo se calcula aquí a partir de los datos de entrada)
# =====================================================================================
import math
import openseespy.opensees as ops

g = 9.80665
Ec = 15000 * math.sqrt(FC) * 10          # E.060: Ec = 15 000 √f'c  [kg/cm²]  ->  tf/m²
Gc = Ec / (2 * (1 + NU))

# ---------- B1. Propiedades geométricas de las secciones -----------------------------

# --- encamisado: pisos ['Story1', 'Story2', 'Story3'], espesor 0.15 m por lado ---
_ENC_PISOS, _ENC_E = ['Story1', 'Story2', 'Story3'], 0.15
for _n in [c[3] for c in COLUMNAS if c[2] in _ENC_PISOS]:
    _s = SECCIONES[_n]; _k = "ENC " + _n
    if _k in SECCIONES: continue
    if _s["tipo"] == "rect": SECCIONES[_k] = dict(tipo="rect", b=_s["b"] + 2*_ENC_E, h=_s["h"] + 2*_ENC_E)
    else:
        from shapely.geometry import box as _box; from shapely.ops import unary_union as _uu
        _g = _uu([_box(*r) for r in _s["rects"]]).buffer(_ENC_E, join_style=2)
        _xs = sorted(set(round(x, 6) for x, y in _g.exterior.coords)); _nr = []
        for _a, _b in zip(_xs[:-1], _xs[1:]):
            _i = _g.intersection(_box(_a, -9, _b, 9))
            for _p in getattr(_i, "geoms", [_i]):
                if _p.area > 1e-9: _q = _p.bounds; _nr.append((_q[0], _q[1], _q[2], _q[3]))
        SECCIONES[_k] = dict(tipo="poli", rects=_nr)
COLUMNAS = [(c[0], c[1], c[2], ("ENC " + c[3]) if c[2] in _ENC_PISOS else c[3], c[4]) for c in COLUMNAS]

def _poligono(P):
    """A, centroide e inercias de un polígono (x2, x3) por el teorema de Green."""
    A = S2 = S3 = I22 = I33 = 0.0
    for i in range(len(P)):
        (a, b), (c, d) = P[i], P[(i + 1) % len(P)]
        k = a * d - c * b
        A += k / 2; S2 += (a + c) * k / 6; S3 += (b + d) * k / 6
        I33 += (a * a + a * c + c * c) * k / 12      # ∫ x2²  (flexión que resiste el eje 2)
        I22 += (b * b + b * d + d * d) * k / 12      # ∫ x3²
    return A, S2, S3, I33, I22

def _J_rect(a, b):
    a, b = max(a, b), min(a, b)
    return a * b ** 3 * (1 / 3 - 0.21 * (b / a) * (1 - b ** 4 / (12 * a ** 4)))

def propiedades(nombre):
    """Devuelve dict(A, I22, I33, J, vert) con vértices relativos al centroide en ejes (2, 3)."""
    s = SECCIONES[nombre]
    if s["tipo"] == "rect":
        b, h = s["b"], s["h"]                    # h a lo largo del eje 2, b a lo largo del eje 3
        rects = [(-h / 2, -b / 2, h / 2, b / 2)]
    else:
        rects = s["rects"]                       # (x2_min, x3_min, x2_max, x3_max)
    A = S2 = S3 = I33 = I22 = 0.0
    for x0, y0, x1, y1 in rects:
        a, s2, s3, i33, i22 = _poligono([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
        A += a; S2 += s2; S3 += s3; I33 += i33; I22 += i22
    c2, c3 = S2 / A, S3 / A
    I33 -= A * c2 ** 2; I22 -= A * c3 ** 2
    J = sum(_J_rect(x1 - x0, y1 - y0) for x0, y0, x1, y1 in rects)
    vert = [(x - c2, y - c3) for x0, y0, x1, y1 in rects for x, y in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))]
    # Áreas de cortante (Timoshenko): cada rectángulo aporta 5/6 de su área en la dirección de su lado mayor
    # y una fracción (lado paralelo / lado perpendicular) en la otra. Rectangular: As2 = As3 = 5/6·A.
    As2 = 5 / 6 * sum((x1 - x0) * (y1 - y0) * min(1.0, (x1 - x0) / (y1 - y0)) for x0, y0, x1, y1 in rects)
    As3 = 5 / 6 * sum((x1 - x0) * (y1 - y0) * min(1.0, (y1 - y0) / (x1 - x0)) for x0, y0, x1, y1 in rects)
    m = s.get("mod", {})
    return dict(A=A * m.get("A", 1), I22=I22 * m.get("I2", 1), I33=I33 * m.get("I3", 1), J=J * m.get("J", 1),
                As2=As2 * m.get("As2", 1), As3=As3 * m.get("As3", 1),
                vert=vert, h=max(v[0] for v in vert) - min(v[0] for v in vert))

PROP = {n: propiedades(n) for n, s in SECCIONES.items() if s["tipo"] != "variable"}

def prop_variable(nombre, xi):
    """Sección variable (VTR): A, J lineales; I con variación LINEAL (como en ETABS)."""
    s = SECCIONES[nombre]; a, b = PROP[s["inicio"]], PROP[s["fin"]]
    return {k: a[k] * (1 - xi) + b[k] * xi for k in ("A", "I22", "I33", "J", "h", "As2", "As3")}

# ---------- B2. Cotas de piso ------------------------------------------------------
Z = {"Base": 0.0}; z = 0.0
for nombre, h in PISOS:
    z += h; Z[nombre] = z
NIV = ["Base"] + [p for p, _ in PISOS]

# ---------- B3. Nudos ----------------------------------------------------------------
ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
NUDO, XYZ = {}, {}
def nudo(punto, piso, xy=None):
    if (punto, piso) not in NUDO:
        t = len(NUDO) + 1; x, y = xy if xy else PUNTOS[punto]
        ops.node(t, x, y, Z[piso]); NUDO[(punto, piso)] = t; XYZ[t] = (x, y, Z[piso])
    return NUDO[(punto, piso)]

def arco(p1, p2, pm, n):
    """n tramos rectos sobre la circunferencia que pasa por p1, pm (punto medio) y p2."""
    (x1, y1), (x2, y2), (x3, y3) = p1, p2, pm
    d = 2 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))
    ux = ((x1**2 + y1**2) * (y2 - y3) + (x2**2 + y2**2) * (y3 - y1) + (x3**2 + y3**2) * (y1 - y2)) / d
    uy = ((x1**2 + y1**2) * (x3 - x2) + (x2**2 + y2**2) * (x1 - x3) + (x3**2 + y3**2) * (x2 - x1)) / d
    r = math.hypot(x1 - ux, y1 - uy); a1, a2, a3 = (math.atan2(y - uy, x - ux) for x, y in (p1, p2, pm))
    da = (a2 - a1) % (2 * math.pi)
    if not ((a3 - a1) % (2 * math.pi) <= da): da -= 2 * math.pi
    return [(ux + r * math.cos(a1 + da * i / n), uy + r * math.sin(a1 + da * i / n)) for i in range(n + 1)]

# ---------- B4. Zonas rígidas (calculadas con la geometría de columnas y vigas) ---------------
COL_EN, PERALTE_EN = {}, {}
for nom, punto, piso, sec, rz in COLUMNAS:
    abajo = NIV[NIV.index(piso) - 1]
    for k in ((punto, piso), (punto, abajo)): COL_EN.setdefault(k, []).append(sec)
for nom, pi, pj, piso, sec, rz, pm in VIGAS:
    h = PROP[sec]["h"] if sec in PROP else max(PROP[SECCIONES[sec]["inicio"]]["h"], PROP[SECCIONES[sec]["fin"]]["h"])
    for p in (pi, pj): PERALTE_EN[(p, piso)] = max(PERALTE_EN.get((p, piso), 0), h)

def borde_columna(punto, piso, ux, uy):
    """Distancia del eje de la columna a su cara en la dirección (ux, uy) de la viga (eje 2 = X, eje 3 = Y)."""
    return max([max(v[0] * ux + v[1] * uy for v in PROP[s]["vert"]) for s in COL_EN.get((punto, piso), [])] or [0.0])

# ---------- B5. Elementos ----------------------------------------------------------
ELEM = []; PESO = {p: [] for p in NIV}   # PESO[piso] = [(W, x, y, Ip_propio, es_peso_propio)]
tt = [0]; ZONA_RIGIDA = {}; BRAZOS = []      # BRAZOS: [(elemento, nudo del nudo estructural, nudo extremo)]
def transf(vecxz, dI=(0, 0, 0), dJ=(0, 0, 0)):
    """Transformación con zonas rígidas. Euler-Bernoulli: -jntOffset. Timoshenko: ElasticTimoshenkoBeam NO aplica
    bien -jntOffset (acorta el elemento pero ignora el brazo rígido), así que las zonas rígidas se modelan como brazos."""
    tt[0] += 1
    if ELEMENTO == "Timoshenko":
        ops.geomTransf("Linear", tt[0], *vecxz); ZONA_RIGIDA[tt[0]] = (vecxz, dI, dJ)
    elif any(abs(v) > 1e-12 for v in (*dI, *dJ)): ops.geomTransf("Linear", tt[0], *vecxz, "-jntOffset", *dI, *dJ)
    else: ops.geomTransf("Linear", tt[0], *vecxz)
    return tt[0]

def brazo_rigido(n0, d, vecxz):
    """Brazo prácticamente rígido (A = I = J = 1 m⁴, 10·Ec) desde el nudo n0 hasta n0 + d. Devuelve el nudo extremo."""
    if all(abs(v) < 1e-12 for v in d): return n0
    tt[0] += 1; ops.geomTransf("Linear", tt[0], *vecxz)
    m = 800001 + len(BRAZOS); x, y, z = ops.nodeCoord(n0); ops.node(m, x + d[0], y + d[1], z + d[2])
    ops.element("elasticBeamColumn", m, n0, m, 1.0, 10 * Ec, 10 * Gc, 1.0, 1.0, 1.0, tt[0])
    BRAZOS.append((m, n0, m)); return m

def elemento(e, ni, nj, P, t):
    """Euler-Bernoulli (solo flexión) o Timoshenko (flexión + cortante, como ETABS por defecto)."""
    if ELEMENTO == "Timoshenko":
        vecxz, dI, dJ = ZONA_RIGIDA[t]
        a, b = brazo_rigido(ni, dI, vecxz), brazo_rigido(nj, dJ, vecxz)
        ops.element("ElasticTimoshenkoBeam", e, a, b, Ec, Gc, P["A"], P["J"], P["I22"], P["I33"], P["As2"], P["As3"], t)
    else:
        ops.element("elasticBeamColumn", e, ni, nj, P["A"], Ec, Gc, P["J"], P["I22"], P["I33"], t)

for nom, punto, piso, sec, rz in COLUMNAS:
    abajo = NIV[NIV.index(piso) - 1]; P = PROP[sec]
    ni, nj = nudo(punto, abajo), nudo(punto, piso)
    t = transf((0, 1, 0), (0, 0, 0), (0, 0, -rz * PERALTE_EN.get((punto, piso), 0)))   # zona rígida superior
    e = len(ELEM) + 1
    elemento(e, ni, nj, P, t)
    ELEM.append((e, ni, nj, "COL", nom, piso, sec, P["A"]))
    W = GAMMA * P["A"] * (Z[piso] - Z[abajo]); x, y = PUNTOS[punto]
    PESO[piso].append((W / 2, x, y, 0, True)); PESO[abajo].append((W / 2, x, y, 0, True))

for nom, pi, pj, piso, sec, rz, pm in VIGAS:
    if pm is not None: xy = arco(PUNTOS[pi], PUNTOS[pj], pm, TRAMOS)
    elif SECCIONES[sec]["tipo"] == "variable":
        (x1, y1), (x2, y2) = PUNTOS[pi], PUNTOS[pj]; xy = [(x1 + (x2 - x1) * k / TRAMOS, y1 + (y2 - y1) * k / TRAMOS) for k in range(TRAMOS + 1)]
    else: xy = [PUNTOS[pi], PUNTOS[pj]]
    ns = [nudo(pi, piso)] + [nudo(f"{nom}~{k}", piso, q) for k, q in enumerate(xy[1:-1], 1)] + [nudo(pj, piso)]
    Ltot = sum(math.dist(xy[k], xy[k + 1]) for k in range(len(xy) - 1)); s = 0.0
    for k in range(len(xy) - 1):
        (xa, ya), (xb, yb) = xy[k], xy[k + 1]; L = math.dist(xy[k], xy[k + 1]); ux, uy = (xb - xa) / L, (yb - ya) / L
        P = prop_variable(sec, (s + L / 2) / Ltot) if SECCIONES[sec]["tipo"] == "variable" else PROP[sec]
        ra = rz * borde_columna(pi, piso, ux, uy) if k == 0 else 0.0
        rb = rz * borde_columna(pj, piso, -ux, -uy) if k == len(xy) - 2 else 0.0
        t = transf((uy, -ux, 0), (ra * ux, ra * uy, 0), (-rb * ux, -rb * uy, 0))
        e = len(ELEM) + 1
        elemento(e, ns[k], ns[k + 1], P, t)
        ELEM.append((e, ns[k], ns[k + 1], "VIGA", nom, piso, sec, P["A"]))
        # peso propio en la LUZ LIBRE (de cara a cara de columna): el volumen del nudo ya está en la columna
        fa = borde_columna(pi, piso, ux, uy) if (k == 0 and PESO_VIGAS == "luz libre") else 0.0
        fb = borde_columna(pj, piso, -ux, -uy) if (k == len(xy) - 2 and PESO_VIGAS == "luz libre") else 0.0
        Lc = max(L - fa - fb, 0.0); xm, ym = xa + (fa + Lc / 2) * ux, ya + (fa + Lc / 2) * uy
        W = GAMMA * P["A"] * Lc     # inercia propia W·Lc²/4 si va a sus extremos (como ETABS), 0 si al centro
        PESO[piso].append((W, xm, ym, W * Lc * Lc / 4 if MASA_VIGAS == "extremos" else 0.0, True)); s += L

# ---------- B6. Apoyos ---------------------------------------------------------------
for punto in APOYOS:
    if (punto, "Base") in NUDO: ops.fix(NUDO[(punto, "Base")], 1, 1, 1, 1, 1, 1)

# ---------- B7. Cargas de losa -> peso sísmico, centro de masa e inercia rotacional ---------
def area_poligono(P):
    A = cx = cy = Ixx = Iyy = 0.0
    for i in range(len(P)):
        (x0, y0), (x1, y1) = P[i], P[(i + 1) % len(P)]; c = x0 * y1 - x1 * y0
        A += c / 2; cx += (x0 + x1) * c / 6; cy += (y0 + y1) * c / 6
        Iyy += (x0 * x0 + x0 * x1 + x1 * x1) * c / 12; Ixx += (y0 * y0 + y0 * y1 + y1 * y1) * c / 12
    cx /= A; cy /= A
    return abs(A), cx, cy, abs(Ixx - A * cy * cy + Iyy - A * cx * cx)   # Ip propio por unidad de carga

def ip_losa(P, direccion):
    """Inercia polar propia por unidad de carga. '2D': masa repartida en el paño.
    'X' / 'Y': losa en una dirección (aligerado); la masa va a los dos bordes de apoyo perpendiculares a las viguetas."""
    A, cx, cy, Ip1 = area_poligono(P)
    if direccion not in ("X", "Y"): return A, cx, cy, Ip1
    i, j = (0, 1) if direccion == "X" else (1, 0)          # i: dirección de las viguetas
    Ajj = 0.0
    for k in range(len(P)):
        a, b = P[k], P[(k + 1) % len(P)]; c = a[0] * b[1] - b[0] * a[1]
        Ajj += (a[j] * a[j] + a[j] * b[j] + b[j] * b[j]) * c / 12
    cj = (cx, cy)[j]; ci = (cx, cy)[i]
    Ijj = abs(abs(Ajj) - A * cj * cj)                       # parte perpendicular a las viguetas: igual que el paño
    v = [p[i] for p in P]; v0, v1 = min(v), max(v)
    f0 = (v1 - ci) / (v1 - v0); f1 = 1 - f0                  # reparto a los dos apoyos por equilibrio
    return A, cx, cy, Ijj + A * (f0 * (v0 - ci) ** 2 + f1 * (v1 - ci) ** 2)

def masa_a_nudos(P, direccion, piso):
    """Losa membrana en una dirección (como ETABS): la carga va a las dos vigas de apoyo y su masa se concentra en los
    nudos del modelo que están sobre esas vigas (esquinas y nudos intermedios), por longitud tributaria."""
    A, cx, cy, _ = area_poligono(P)
    i, j = (0, 1) if direccion == "X" else (1, 0)
    v = [p[i] for p in P]; v0, v1 = min(v), max(v); f0 = (v1 - (cx, cy)[i]) / (v1 - v0)
    out = []
    for borde in (v0, v1):                            # paño sin viga recta en un extremo (p. ej. borde curvo): no aplica
        tramo = [p[j] for p in P if abs(p[i] - borde) < 1e-6]
        if max(tramo) - min(tramo) < 1e-6: return None
    for borde, frac in ((v0, f0), (v1, 1 - f0)):
        tramo = [p[j] for p in P if abs(p[i] - borde) < 1e-6]; a, b = min(tramo), max(tramo)
        nod = sorted({PUNTOS[pt][j] for (pt, st) in NUDO if st == piso and "~" not in pt and pt in PUNTOS
                      and abs(PUNTOS[pt][i] - borde) < 1e-6 and a - 1e-6 <= PUNTOS[pt][j] <= b + 1e-6})
        if len(nod) < 2: nod = [a, b]
        for k, c in enumerate(nod):
            L = ((nod[k + 1] - c) if k + 1 < len(nod) else 0) / 2 + ((c - nod[k - 1]) if k > 0 else 0) / 2
            xy = (borde, c) if i == 0 else (c, borde)
            out.append((A * frac * L / (b - a), xy[0], xy[1]))
    return out

for nom, puntos, cargas in LOSAS:
    P_ = [PUNTOS[p] for p in puntos]; dl = DIRECCION_LOSA.get(nom, "2D")
    A, cx, cy, Ip1 = ip_losa(P_, dl)
    for piso, q in cargas.items():
        w = sum(FUENTE_MASA[lc] * v for lc, v in q.items())          # tf/m² que aportan masa
        mn = masa_a_nudos(P_, dl, piso) if MASA_LOSA == "nudos" and dl in ("X", "Y") else None
        if mn:
            for a_, x_, y_ in mn: PESO[piso].append((w * a_, x_, y_, 0.0, False))
        else:
            PESO[piso].append((w * A, cx, cy, w * Ip1, False))

PESO_PROPIO = FUENTE_MASA["CM"]       # el peso propio entra con el patrón CM
MAESTRO, W_PISO, CM, IP = {}, {}, {}, {}
for i, piso in enumerate(NIV[1:], 1):
    datos = [(w * (PESO_PROPIO if pp else 1), x, y, ip) for w, x, y, ip, pp in PESO[piso]]
    W = sum(d[0] for d in datos); xc = sum(d[0] * d[1] for d in datos) / W; yc = sum(d[0] * d[2] for d in datos) / W
    Ip = sum(d[0] * ((d[1] - xc) ** 2 + (d[2] - yc) ** 2) + d[3] for d in datos) / g
    m = 900000 + i
    ops.node(m, xc, yc, Z[piso]); ops.fix(m, 0, 0, 1, 1, 1, 0); XYZ[m] = (xc, yc, Z[piso])
    esclavos = [n for (p, st), n in NUDO.items() if st == piso]
    ops.rigidDiaphragm(3, m, *esclavos)
    ops.mass(m, W / g, W / g, 0, 0, 0, Ip)
    MAESTRO[piso], W_PISO[piso], CM[piso], IP[piso] = m, W, (xc, yc), Ip

# ---------- B8. Patrones de carga de gravedad (CM incluye peso propio) -------------------
def reparto(P):
    A, cx, cy, _ = area_poligono(P); w = [0.0] * len(P)
    for i in range(len(P)):
        (x0, y0), (x1, y1) = P[i], P[(i + 1) % len(P)]
        a = abs((x0 - cx) * (y1 - cy) - (x1 - cx) * (y0 - cy)) / 2; w[i] += a / 2; w[(i + 1) % len(P)] += a / 2
    return w
for k, lc in enumerate(FUENTE_MASA, 1):
    ops.timeSeries("Linear", k); ops.pattern("Plain", k, k)
    if lc == "CM":
        for e, ni, nj, tp, nom, piso, sec, A in ELEM:
            w = GAMMA * A
            if tp == "COL": ops.eleLoad("-ele", e, "-type", "-beamUniform", 0.0, 0.0, -w)
            else: ops.eleLoad("-ele", e, "-type", "-beamUniform", -w, 0.0)
    for nom, puntos, cargas in LOSAS:
        for piso, q in cargas.items():
            if q.get(lc, 0) and all((p, piso) in NUDO for p in puntos):
                for p, a in zip(puntos, reparto([PUNTOS[p] for p in puntos])):
                    ops.load(NUDO[(p, piso)], 0, 0, -q[lc] * a, 0, 0, 0)

def resumen():
    print(f"Ec = {Ec:,.1f} tf/m²   ·   nudos = {len(XYZ)}   ·   elementos = {len(ELEM)}")
    print("Sección                                   A (m²)     I33 (m⁴)    I22 (m⁴)")
    for n, P in PROP.items(): print(f"  {n:38s} {P['A']:8.4f}  {P['I33']:10.6f}  {P['I22']:10.6f}")
    print("Piso      Peso sísmico (tf)   XCM (m)   YCM (m)")
    for p in NIV[1:]: print(f"  {p:8s} {W_PISO[p]:12.2f}   {CM[p][0]:8.3f}  {CM[p][1]:8.3f}")
    print(f"  Total    {sum(W_PISO.values()):12.2f}")

if __name__ == "__main__":
    resumen()
    lam = ops.eigen("-fullGenLapack", 3 * len(PISOS))
    for i, l in enumerate(lam, 1): print(f"Modo {i}: T = {2 * math.pi / math.sqrt(l):.4f} s")
