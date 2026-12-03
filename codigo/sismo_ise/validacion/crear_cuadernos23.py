# Genera los cuadernos 02 (pushover y desempeño) y 03 (zapatas). Uso: python validacion/crear_cuadernos23.py
import os, sys
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import nbformat as nbf

INICIO = """# !pip install openseespy openpyxl shapely          # en Colab
import sys, os
sys.path.insert(0, os.path.abspath(".."))   # carpeta que contiene sismo_ise/
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from sismo_ise import entrada, modelo2d as M2, desempeno as DS, zapatas as ZP, graficos_nl as GN
pd.set_option("display.precision", 3); pd.set_option("display.width", 200)
EXCEL = "../ejemplos/Modulo2A/Modulo2A_3N.xlsx"      # cambie aquí el archivo de su edificio"""

# ------------------------------------------------------------------ cuaderno 2
nb = nbf.v4.new_notebook(); C = []
md = lambda s: C.append(nbf.v4.new_markdown_cell(s)); py = lambda s: C.append(nbf.v4.new_code_cell(s))
md(r"""# Cuaderno 2 — Interacción suelo–estructura, pushover y desempeño
**Herramienta `sismo_ise` · Etapa 2**

1. Datos no lineales: armado, zapatas y suelo (hojas nuevas del Excel)
2. Pórticos que reconoce la herramienta en cada dirección
3. Resortes de cimentación (ASCE 41-23, Figura 8-2, con corrección por desplante)
4. Modelo 2D de fibras y pushover con base empotrada y con ISE
5. Bilineal y variación de la capacidad por la ISE
6. Desempeño por tres métodos: ATC-40, FEMA 440 y ASCE 41-23
7. Rótulas y derivas en el punto de desempeño

Ejemplo: **Pabellón Módulo 2A, 3 niveles (con el nivel añadido)**, dirección Y. Unidades: tf, m, s.""")
md("## 0. Preparación")
py(INICIO)
md(r"""## 1. Datos de la etapa 2
Además de las hojas de la etapa 1, el Excel tiene seis hojas nuevas (todas opcionales para la etapa 1):

| Hoja | Qué contiene |
|---|---|
| No_lineal | resistencias esperadas, tipo de modelo (fibras o híbrido), opciones del pushover y del desempeño |
| Armado_columnas | armado como en el plano (`6Ø3/4+11Ø5/8`), estribo y separación |
| Barras_columnas | (opcional) posición exacta de cada barra |
| Armado_vigas | acero superior e inferior en apoyo y centro, por viga o por sección; capas separadas con `;` |
| Suelo | Vs, γ, ν, G/G0, desplante, qadm, fricción |
| Zapatas | dimensiones, peralte y acero de cada zapata; rigideces propias opcionales |""")
py("""datos = entrada.leer_excel(EXCEL)
errores, avisos = entrada.validar(datos); e2, a2 = entrada.validar_nl(datos, etapa=2)
print("Errores:", errores + e2); print("Avisos:", avisos + a2)
pd.DataFrame([(k, v) for k, v in datos["NL"].items()], columns=["Parámetro", "Valor"]).head(12)""")
md("## 2. Pórticos de cada dirección\nUna línea de vigas rectas es pórtico si al menos una viga une dos columnas. Las demás columnas trabajan aisladas.")
py("""for d in ("X", "Y"):
    marcos, aisladas = M2.porticos(datos, d)
    print(d, "->", [m["nombre"] for m in marcos], "| columnas aisladas:", aisladas)""")
md(r"""## 3. Resortes de cimentación
ASCE 41-23, Figura 8-2 (Pais y Kausel, 1988), con $G = (G/G_0)\,\gamma V_s^2/g$ y los factores de desplante (Gazetas, 1991).""")
py("""from sismo_ise import nolineal as NL
filas = []
for p, z in datos["ZAPATAS"].items():
    k = NL.resortes_zapata(z["Bx"], z["By"], "Y", datos["SUELO"])
    filas.append(dict(Punto=p, Bx=z["Bx"], By=z["By"], **{c: k[c] for c in ("kh", "kv", "kr", "beta_z", "beta_h")}))
pd.DataFrame(filas).set_index("Punto").round(1)""")
md("## 4. Pushover con base empotrada y con ISE\nPrimero se toman del modelo 3D de la etapa 1 la masa por nivel y la carga axial de gravedad de cada columna.")
py("""D3 = M2.datos_3d(datos)
R_emp = M2.caso(datos, "Y", "rigida", D3=D3)
R_ise = M2.caso(datos, "Y", "ise", D3=D3)""")
py("""fig = GN.fig_curvas({"Base empotrada": R_emp, "Con ISE": R_ise}, "Curvas de capacidad, dirección Y")""")
md("## 5. Variación de la capacidad por la ISE")
py("""pd.DataFrame({k: [R_emp["bil"][k], R_ise["bil"][k], 100 * (R_ise["bil"][k] / R_emp["bil"][k] - 1)] for k in ("Ke", "Vy", "Vmax", "du", "mu")},
             index=["Base empotrada", "Con ISE", "Variación (%)"]).round(3)""")
md(r"""## 6. Desempeño por tres métodos
Espectro E.030-2026 elástico con $U$ = `U_DES` (1.0 por defecto) para los sismos de servicio (0.5), diseño (1.0) y máximo (1.25).""")
py("""c = DS.config(datos)
E_emp, E_ise = DS.evaluar(R_emp, c), DS.evaluar(R_ise, c)
DS.tabla({"Y base empotrada": E_emp, "Y con ISE": E_ise}).round(2)""")
py("""fig = GN.fig_adrs(R_ise, c, E_ise, "Espectro de capacidad, Y, con ISE")""")
md("## 7. Rótulas y derivas en el sismo de diseño")
py("""e = E_ise["DE"]["ATC-40"]
fig = GN.fig_rotulas(R_ise, c, e["paso"], "Rótulas en el sismo de diseño (ATC-40), Y, con ISE")
fig = GN.fig_derivas(R_ise, E_ise, titulo="Derivas, Y, con ISE")""")
md("""## 8. Todo de una vez
`ejecutar.etapa2` hace lo anterior en X e Y y guarda tablas (Excel) y figuras:
```python
from sismo_ise import ejecutar
P = ejecutar.etapa2(EXCEL, "resultados")
```""")
nb["cells"] = C
os.makedirs(os.path.join(RAIZ, "cuadernos"), exist_ok=True)
nbf.write(nb, os.path.join(RAIZ, "cuadernos", "02_pushover_y_desempeno.ipynb"))

# ------------------------------------------------------------------ cuaderno 3
nb = nbf.v4.new_notebook(); C = []
md(r"""# Cuaderno 3 — Verificación de zapatas
**Herramienta `sismo_ise` · Etapa 3**

1. Reacciones del modelo 3D: gravedad y sismo espectral E.030
2. Verificación con la E.050 (presiones, volteo, deslizamiento) y la E.060 (punzonamiento, cortante, flexión)
3. Cabeceo según la ASCE 41-23: capacidad de momento $M_c$
4. Pushover con zapatas sobre lecho de Winkler sin tracción y giros frente a la Tabla 8-8""")
md("## 0. Preparación")
py(INICIO)
md("## 1. Reacciones del modelo 3D")
py("""datos = entrada.leer_excel(EXCEL); c = DS.config(datos)
reac = ZP.reacciones(datos)
print({D: (round(v["Vdin"], 1), round(v["Vest"], 1), round(v["escala"], 3)) for D, v in reac["sismo"].items()})""")
md(r"""## 2. E.050 y E.060
Servicio $D + L$; sismo $D + L \pm 0.8E$ frente a $1.3\,q_{adm}$; deslizamiento con $\mu = \tan\phi$; resistencia con presiones netas últimas.
Con `COMBOS_E060 = todas` se revisan también $1.25(D+L) \pm E$ y $0.9D \pm E$; si la resultante sale de la base, esa verificación no aplica.""")
py("""T = ZP.tabla(datos, ZP.verificar(datos, reac))
T.round(2)""")
py("""fig = GN.fig_planta_zapatas(datos, T, "Planta de cimentación: verificación E.050 y E.060")""")
md(r"""## 3. Cabeceo: $M_c = \frac{L\,P}{2}\left(1 - \frac{q}{q_c}\right)$, con $q_c$ = FACTOR_QC · qadm""")
py("""D3 = M2.datos_3d(datos)
R_ise = M2.caso(datos, "Y", "ise", D3=D3)
cab = ZP.cabeceo(datos, R_ise, c)
pd.DataFrame(cab["DE"]["zapatas"]).T.round(2)""")
md("## 4. Giros de cabeceo frente a la Tabla 8-8 de la ASCE 41-23")
py("""R_w = M2.caso(datos, "Y", "ise", D3=D3, winkler=True)
gir = ZP.giros(datos, R_w, c)
fig = GN.fig_giros(gir["DE"]["zapatas"], "Giros de cabeceo, Y, sismo de diseño")
pd.DataFrame(gir["DE"]["zapatas"]).T[["N", "Ac_Af", "b_Lc", "theta", "lim_IO", "lim_LS", "lim_CP", "nivel"]]""")
md("""## 5. Todo de una vez
```python
from sismo_ise import ejecutar
Z = ejecutar.etapa3(EXCEL, "resultados")
```""")
nb["cells"] = C
nbf.write(nb, os.path.join(RAIZ, "cuadernos", "03_zapatas.ipynb"))
print("cuadernos 02 y 03 escritos")
