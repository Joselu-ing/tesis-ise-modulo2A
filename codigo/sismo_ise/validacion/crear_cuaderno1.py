import os, sys
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, RAIZ)
RUTA_S2 = os.environ.get("RUTA_S2", os.path.join(RAIZ, "..", "run_s2"))
import nbformat as nbf
nb = nbf.v4.new_notebook(); C = []
md = lambda s: C.append(nbf.v4.new_markdown_cell(s)); py = lambda s: C.append(nbf.v4.new_code_cell(s))
md(r"""# Cuaderno 1 — Modelo 3D y análisis sísmico E.030
**Herramienta `sismo_ise` · Etapa 1**

Este cuaderno lleva de la mano por el análisis lineal de un edificio aporticado de concreto armado:

1. Llenar y leer los datos (plantilla Excel)
2. Validar los datos
3. Construir el modelo 3D en OpenSees
4. Análisis modal
5. Sismo estático (E.030, art. 28)
6. Análisis espectral (E.030, art. 29)
7. Verificaciones: cortante mínimo, derivas e irregularidades
8. Guardar tablas y figuras

El ejemplo resuelto es el **Pabellón Módulo 2A de la EPIC-UNSCH** (2 niveles). Para otro edificio basta con cambiar el archivo Excel.
Unidades: **tf, m, s** (f'c en kg/cm²).""")
md("## 0. Instalación\nEn Google Colab, ejecute esta celda una vez. Sube la carpeta `sismo_ise` y el Excel, o clone el repositorio.")
py("""# !pip install openseespy openpyxl            # en Colab
# !git clone https://github.com/<usuario>/sismo_ise.git && cd sismo_ise   # si el código está en GitHub
import sys, os
sys.path.insert(0, os.path.abspath(".."))   # carpeta que contiene sismo_ise/
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from sismo_ise import entrada, modelo3d, e030, graficos as G
pd.set_option("display.precision", 3)""")
md("""## 1. Datos del edificio
Todo lo que cambia de un edificio a otro está en **un solo archivo Excel** con una hoja por tema:

| Hoja | Qué contiene |
|---|---|
| General | f'c, Poisson, peso específico, fuente de masa y opciones del modelo |
| Pisos | alturas de entrepiso, de abajo hacia arriba |
| Puntos | coordenadas en planta de columnas y nudos de vigas |
| Secciones / Rectangulos | secciones rectangulares, compuestas (T, L) y variables |
| Columnas / Vigas | una fila por elemento y por piso; vigas curvas con un punto intermedio |
| Apoyos | puntos empotrados en la base |
| Losas | contorno, dirección del aligerado y cargas por piso (CM, CV, CV de azotea) |
| E030 | Z, U, S, TP, TL, R0, Ia, Ip y criterios de verificación |

Use `ejemplos/plantilla_vacia.xlsx` para un edificio nuevo; las celdas en azul son las que se llenan.""")
py("""ARCHIVO = "../ejemplos/Modulo2A/Modulo2A_2N.xlsx"      # <- cambie aquí por su edificio
datos = entrada.leer_excel(ARCHIVO)
print(datos["NOMBRE"]); print("Pisos:", datos["PISOS"])
print(len(datos["PUNTOS"]), "puntos ·", len(datos["COLUMNAS"]), "columnas ·", len(datos["VIGAS"]), "vigas ·", len(datos["LOSAS"]), "losas")""")
md("## 2. Validación\nAntes de modelar se revisa que todo sea coherente: puntos, pisos y secciones que existen, columnas continuas, apoyos, contornos de losa y parámetros sísmicos. **Si hay errores, corríjalos en el Excel y vuelva a leerlo.**")
py("""errores, avisos = entrada.validar(datos)
print("Errores:", errores or "ninguno"); print("Avisos:", avisos or "ninguno")""")
md(r"""## 3. Modelo 3D en OpenSees
`modelo3d.construir(datos)` arma el modelo calculando todo a partir de los datos:

- **Secciones:** área, inercias y torsión por el teorema de Green, también para secciones en T y L; áreas de cortante para Timoshenko.
- **Elementos:** `ElasticTimoshenkoBeam` (flexión + cortante, como ETABS), con **zonas rígidas** calculadas con la geometría real de columnas y vigas.
- **Masa:** peso propio + losas con la fuente de masa de la E.030 ($P = CM + 0.5\,CV + 0.25\,CV_{techo}$ en categoría A); se concentra en el **centro de masa** de cada piso con su **inercia rotacional**.
- **Diafragma rígido** por piso y base empotrada.

Compare el peso sísmico por piso con su metrado manual: es la primera verificación del modelo.""")
py("""M = e030.preparar(datos)
modelo3d.resumen(M["mod"])
G.fig_modelo_3d(M); plt.show()""")
md(r"""## 4. Análisis modal
Se resuelve $\left(\mathbf{K} - \omega^2 \mathbf{M}\right)\boldsymbol{\phi} = 0$. Para cada modo se calcula la **masa participativa**
$M_r = \Gamma^2 / M_{total}$, con $\Gamma = \boldsymbol{\phi}^T \mathbf{M}\,\mathbf{r}$.
La E.030 pide considerar los modos cuya suma alcance al menos el **90 %** de la masa en cada dirección.""")
py("""e030.modal(M); e030.centro_rigidez(M)
display(e030.tabla_modal(M).head(6))
G.fig_modos_3d(M); plt.show()
G.fig_planta(M); plt.show()""")
md(r"""## 5. Sismo estático (art. 28)
$$V = \frac{Z\,U\,C\,S}{R}\,P, \qquad \frac{C}{R} \ge 0.11, \qquad F_i = \frac{P_i\,h_i^k}{\sum P_j\,h_j^k}\,V$$
con $k = 1$ si $T \le 0.5$ s y $k = 0.75 + 0.5\,T \le 2$ si $T > 0.5$ s. El coeficiente de reducción es $R = R_0\,I_a\,I_p$ (hoja E030).
La excentricidad accidental (5 % de la dimensión perpendicular) se aplica como momento torsor en cada piso.""")
py("""p = e030.parametros(datos); print(f"R = {p['R0']:g} × {p['Ia']:g} × {p['Ip']:g} = {p['R']:g}")
M["est"] = {d: e030.estatico(M, p, d) for d in (0, 1)}
for d, D in ((0, "X"), (1, "Y")):
    e = M["est"][d]; print(f"{D}: T = {e['T']:.3f} s, C = {e['C']:.2f}, k = {e['k']:.2f}, ZUCS/R = {e['coef']:.4f}, V = {e['V']:.2f} tf")
G.fig_espectro(p); plt.show()""")
md(r"""## 6. Análisis espectral (art. 29)
$$S_a = \frac{Z\,U\,C\,S}{R}\,g$$
Las respuestas modales se combinan con **CQC** (5 % de amortiguamiento). En cada dirección se suma el **30 %** de la dirección ortogonal y, como pide el art. 45, el efecto de la excentricidad accidental.""")
py("""M["din"] = {d: e030.espectral(M, p, d) for d in (0, 1)}
for d, D in ((0, "X"), (1, "Y")): print(f"{D}: V dinámico basal = {M['din'][d]['V'][0]:.2f} tf")""")
md(r"""## 7. Verificaciones
- **Cortante mínimo (art. 44):** $V_{din} \ge 0.80\,V_{est}$ (regular) o $0.90\,V_{est}$ (irregular); si no, se escalan las fuerzas (no los desplazamientos).
- **Derivas (art. 31 y 32):** $\Delta_{inel} = 0.75R\,\Delta_{el}$ (regular) o $0.85R\,\Delta_{el}$ (irregular) $\le 0.007$.
- **Irregularidades:** piso blando ($K_i/K_{i+1} < 0.70$), torsional ($\Delta_{máx}/\Delta_{prom} > 1.3$), masa ($P_i/P_{i+1} > 1.5$).

**Importante:** si aparece una irregularidad, ponga los factores $I_a$, $I_p$ que correspondan en la hoja E030 (y `Vmin = 0.90`, `fac_deriva = 0.85`) y **vuelva a correr**: el análisis depende de $R$.""")
py("""M = e030.analisis_E030(datos, p)          # todo de una vez (modal, estático, espectral, escala, rigidez, torsión)
display(e030.verificaciones(M, p))
display(e030.tabla_derivas(M, p))
G.fig_deriva_estilo([M], p, 0); G.fig_deriva_estilo([M], p, 1); plt.show()""")
md("## 8. Guardar resultados\nTablas en Excel (una hoja por tabla) y figuras en PNG.")
py("""from sismo_ise import ejecutar
ejecutar.exportar_excel(M, p, "resultados_E030.xlsx")
ejecutar.figuras(M, p, "figuras_E030")
print("Listo")""")
md("""## Comparar dos configuraciones (objetivo a de la tesis)
Si analiza el edificio antes y después de una modificación (por ejemplo, añadir un nivel), compare periodos, formas modales (MAC) y rigidez:""")
py("""B = e030.analisis_E030(entrada.leer_excel("../ejemplos/Modulo2A/Modulo2A_3N.xlsx"))
display(e030.comparar_periodos(M, B, 6))
for h in e030.hallazgos(M, B, p): print("·", h)
G.fig_objetivo_a(M, B); plt.show()""")
nb["cells"] = C
nbf.write(nb, RAIZ + "/cuadernos/01_modelo_y_E030.ipynb")
