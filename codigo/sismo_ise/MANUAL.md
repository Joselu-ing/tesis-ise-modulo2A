---
title: "sismo_ise — Manual de usuario"
subtitle: "Evaluación sísmica de edificios aporticados de concreto armado con OpenSeesPy (versión 1.0)"
author: "Herramienta desarrollada para la tesis de J. L. Gomez Huamani (UNSCH)"
lang: es
---

# 1. Qué hace la herramienta

`sismo_ise` analiza un edificio aporticado de concreto armado a partir de **un solo archivo Excel**. Tiene tres etapas:

| Etapa | Qué calcula | Normas y métodos |
|---|---|---|
| 1 | Modelo 3D lineal; análisis modal, estático y espectral; derivas, irregularidades, cortante mínimo | E.030-2026 |
| 2 | Resortes de cimentación; pushover 2D con base empotrada y con interacción suelo–estructura (ISE); bilineal; desempeño | ASCE/SEI 41-23 (Fig. 8-2, Tablas 10-7 y 10-8); ATC-40; FEMA 440; ASCE 41-23 (método de coeficientes) |
| 3 | Reacciones del modelo 3D; verificación de zapatas; cabeceo y giros de las zapatas | E.050; E.060; ASCE/SEI 41-23 (cap. 8, Tabla 8-8) |

Unidades en toda la herramienta: **tf, m, s**; f'c y fy en kg/cm².

La herramienta automatiza el procedimiento de la tesis *«Influencia de la interacción suelo–estructura en el desempeño sísmico del Pabellón de Aulas Módulo 2A EPIC-UNSCH al añadir un nivel»*. El ejemplo resuelto es ese pabellón, y la carpeta `validacion/` muestra que la herramienta reproduce los resultados de la tesis (sección 8).

# 2. Instalación

Se necesita Python 3.9 o superior.

```bash
pip install -r requirements.txt
python validacion/verificar_instalacion.py
```

El segundo comando debe terminar con «la instalación reproduce la tesis». En Google Colab, suba la carpeta completa y ejecute `!pip install openseespy openpyxl shapely`.

# 3. Flujo de trabajo

1. Copie `ejemplos/plantilla_vacia.xlsx` o uno de los ejemplos, y llene las hojas con los datos de su edificio.
2. Corra las etapas desde la terminal (carpeta principal del paquete):

```bash
python -m sismo_ise.ejecutar mi_edificio.xlsx resultados 1      # etapa 1
python -m sismo_ise.ejecutar mi_edificio.xlsx resultados 2      # etapa 2
python -m sismo_ise.ejecutar mi_edificio.xlsx resultados 3      # etapa 3
python -m sismo_ise.ejecutar mi_edificio.xlsx resultados todo   # las tres
```

   o desde Python / Jupyter / Colab:

```python
from sismo_ise import ejecutar
M = ejecutar.etapa1("mi_edificio.xlsx", "resultados")
P = ejecutar.etapa2("mi_edificio.xlsx", "resultados")
Z = ejecutar.etapa3("mi_edificio.xlsx", "resultados", P)
```

3. Antes de modelar, cada etapa valida los datos. Si hay errores, los lista con la hoja y la fila que hay que corregir y se detiene.
4. Revise las tablas (Excel) y las figuras (PNG) de la carpeta de resultados.

Los cuadernos `cuadernos/01_modelo_y_E030.ipynb`, `02_pushover_y_desempeno.ipynb` y `03_zapatas.ipynb` explican cada paso con el ejemplo resuelto.

Tiempos aproximados en un computador de escritorio: etapa 1, menos de un minuto; etapa 2 (4 pushover), de 2 a 5 minutos; etapa 3, de 3 a 6 minutos.

# 4. La plantilla Excel

Celdas en azul: datos que llena el usuario. No cambie los nombres de las hojas ni de las columnas.

## 4.1 Hojas de la etapa 1

| Hoja | Contenido |
|---|---|
| General | f'c, Poisson, peso específico, fuente de masa (CM, CV, CV de azotea) y opciones del modelo 3D |
| Pisos | Altura de cada entrepiso, de abajo hacia arriba |
| Puntos | Coordenadas en planta de los ejes |
| Secciones | `rect` (b, h), `poli` (rectángulos en la hoja Rectangulos: T, L…) o `variable` (de una sección a otra) |
| Rectangulos | Rectángulos que forman las secciones `poli`, en los ejes locales 2 = X y 3 = Y |
| Columnas | Una fila por columna y por piso (el piso en cuyo techo termina) |
| Vigas | Una fila por viga y por piso; vigas curvas con un punto intermedio del arco |
| Apoyos | Puntos con columna que llegan a la base |
| Losas | Contorno, dirección (X, Y o 2D) y cargas CM, CV y CV de azotea por piso |
| E030 | Z, U, S, TP, TL, R0, Ia, Ip y opciones del análisis sísmico |

## 4.2 Hojas de las etapas 2 y 3

**No_lineal** (parámetro, valor):

| Parámetro | Por defecto | Significado |
|---|---|---|
| FY, FYH | 4200 | fy del refuerzo longitudinal y de los estribos (kg/cm²) |
| K_FC, K_FY | 1.50, 1.25 | Factores de resistencia esperada (ASCE 41-17, Tabla 10-1) |
| RECUB_COL, RECUB_VIGA | 0.04 | Recubrimiento libre (m) |
| MODELO | fibras | `fibras` o `hibrido` (columnas de fibras y vigas con rótulas ASCE 41) |
| NSUB | 4 | Subelementos por barra |
| PATRON | modal | Patrón lateral del pushover: `modal` o `uniforme` |
| DERIVA_MAX, DU | 0.03, 0.002 | Deriva de techo máxima e incremento por paso (m) |
| CV_GRAV | 0.25 | Fracción de CV en la gravedad del pushover |
| EXCLUIR_SECCIONES | (vacío) | Secciones de viga que no entran al modelo 2D, p. ej. vigas de borde de volados |
| U_DES | 1.0 | Factor de uso para el desempeño |
| SISMO_SE, _DE, _ME | 0.5, 1.0, 1.25 | Fracciones del espectro E.030 para los tres sismos |
| BETA_I | 5 | Amortiguamiento inherente (%) |
| TIPO_ATC | B | Comportamiento estructural ATC-40 (A, B o C) |
| SITE_A | 60 | Coeficiente *a* de la ec. 7-30 de la ASCE 41-23 (130 A/B, 110 BC, 90 C, 75 CD, 60 D a F) |
| VVO | 0.6 | V/Vo de columnas en la Tabla 10-8 |
| VIGA_a … VIGA_CP | 0.025, 0.05, 0.2, 0.010, 0.025, 0.050 | Parámetros y criterios de las vigas (Tabla 10-7 de la ASCE 41-17; en la edición 2023 están en la ACI 369.1). **Revise la fila que corresponde a sus vigas.** |

**Armado_columnas**: sección, piso (vacío = todos), barras como en el plano (`6Ø3/4+11Ø5/8`), estribo (`3/8`), separación s (m) y número de ramas en X y en Y. Las barras se reparten en el perímetro.

**Barras_columnas** (opcional): posición x2, x3 de cada barra en los ejes de la sección y su diámetro. Si una sección tiene filas aquí, se usan en lugar del reparto automático.

**Armado_vigas**: nombre de la viga (prioridad) o de la sección; acero superior e inferior en el apoyo y al centro. Varias capas se separan con `;` (primero la capa exterior), p. ej. `3Ø5/8+2Ø3/4; 3Ø3/4`.

**Suelo**: VS0, GAMMA_S, NU_S, G_G0 (Tabla 8-1 de la ASCE 41-23, según la clase de sitio y S_XS/2.5), DF, QADM (tf/m²), FACTOR_QC (qc = 3 qadm), FRICCION, FS_DESL, FACTOR_SISMO_QADM (1.3), GAMMA_C, EMPUJE_PASIVO (fracción del pasivo de Rankine que se suma al deslizamiento) y COMBOS_E060 (`gravedad` o `todas`).

**Zapatas**: punto, Bx, By, peralte H, recubrimiento, acero en X y en Y (`5/8@0.175`). Las columnas de rigidez (kh, kr en X e Y, kv) son opcionales: si se llenan, por ejemplo con resultados de un modelo de elementos finitos del suelo, reemplazan a las de la ASCE 41-23.

Diámetros reconocidos: 6mm, 8mm, 3/8, 12mm, 1/2, 5/8, 3/4, 1 y 1 3/8.

# 5. Métodos y supuestos

## 5.1 Modelo 2D (etapa 2)

- **Pórticos.** La herramienta reconoce sola los pórticos de cada dirección. Una línea de vigas rectas paralelas a la dirección es pórtico si al menos una viga une dos columnas. Las columnas que no están en ningún pórtico de esa dirección entran como columnas aisladas.
- **Pórticos en serie.** Todos los pórticos de una dirección se colocan en un mismo plano y se enlazan por nivel con un diafragma (equalDOF horizontal a un nudo maestro).
- **Masa y cargas.** La masa de cada nivel es la del modelo 3D de la etapa 1. La gravedad es CM + CV_GRAV·CV. La carga axial de cada columna se iguala a la del modelo 3D con cargas nodales de corrección; la herramienta informa el error que queda.
- **Elementos.** `dispBeamColumn` de fibras: concreto de Mander confinado y no confinado (`Concrete04`) y acero `Steel02`, con resistencias esperadas. Los subelementos extremos miden lo que la rótula plástica (0.5 h). El cortante se agrega como un resorte elástico G·As.
- **Lo que no entra al modelo 2D.** Las vigas curvas y las secciones listadas en EXCLUIR_SECCIONES. Los volados de sección variable entran como elementos elásticos.
- **ISE.** Resortes lineales horizontal, vertical y de cabeceo en cada zapata (ASCE 41-23, Fig. 8-2), con la corrección por desplante sin contacto lateral.
- **Estado último.** Lo primero que ocurra entre: deformación del acero 0.05, deformación del núcleo confinado igual a εcu de Mander, rótula de viga en el punto C (modelo híbrido) o caída al 80 % de Vmax.
- **Bilineal.** Rama inicial secante al 60 % de Vy y áreas iguales hasta el desplazamiento último (para comparar capacidades). La ASCE 41-23 (7.4.3.2.5) iguala las áreas solo hasta el desplazamiento objetivo o el de la resistencia máxima; con ese criterio el desplazamiento objetivo del método de coeficientes resulta menor, de modo que el de la herramienta es conservador.

## 5.2 Desempeño (etapa 2)

- **ATC-40.** Procedimiento A (iterativo). Si no converge, procedimiento B.
- **FEMA 440.** Linealización equivalente mejorada.
- **ASCE 41-23.** Método de coeficientes (C0, C1, C2).
- **Demanda.** Los tres métodos usan el mismo espectro E.030 elástico.
- **Nivel de desempeño.** Es el más desfavorable entre el nivel global de ATC-40 (Tabla 11-2, con la deriva total y la deriva inelástica) y el estado de la rótula más dañada (ASCE 41-23, Tablas 10-7 y 10-8).
- **Derivas.** Son «estructurales»: se descuenta la traslación y el giro rígido de la cimentación.

## 5.3 Zapatas (etapa 3)

- **Reacciones.** Salen del modelo 3D: gravedad por patrón y sismo espectral (CQC, componente ortogonal, escala al cortante mínimo y torsión accidental).
- **E.050.**
  - Presión en servicio frente a qadm.
  - Presión con sismo (D + L ± 0.8E) frente a 1.3 qadm; si hay despegue, área efectiva de Meyerhof.
  - Posición de la resultante: en el núcleo, despegue parcial o fuera de la base.
  - Deslizamiento con μ = tan φ, más el pasivo si se indica.
- **E.060.**
  - Punzonamiento en el perímetro real de la columna (T, L o rectangular).
  - Cortante en una dirección y flexión desde la cara de la columna, con la presión máxima.
  - La zapata se supone centrada en el rectángulo que envuelve la columna.
- **Cabeceo.** Mc = L·P/2·(1 − q/qc), frente al momento en la base en el punto de desempeño de la ASCE 41-23.
- **Giros.** Pushover con cada zapata sobre un lecho de resortes verticales sin tracción y con techo qc (ASCE 41-23, cap. 8, método 2). El giro máximo hasta el punto de desempeño se compara con los límites IO, LS y CP de la Tabla 8-8. Esos límites se interpolan en b/Lc y Ac/Af con los valores que reproduce FEMA P-2208 (Apéndice D).

# 6. Resultados

- **Etapa 1**
  - `resultados_E030.xlsx`: verificaciones, modal, pisos, derivas y reparto de cortante.
  - Figuras PNG del modelo, los modos, la planta, el espectro y las derivas.
- **Etapa 2**
  - `resultados_pushover_desempeno.xlsx`: bilineales, variación por la ISE, desempeño (3 métodos × 3 sismos) y curvas.
  - `curvas_capacidad_*.png`, `espectro_capacidad_*.png`, `derivas_*.png` y `rotulas_DE_*.png`.
  - `etapa2.pkl`: resultados completos para seguir trabajando en Python (la etapa 3 los reutiliza).
- **Etapa 3**
  - `resultados_zapatas.xlsx`: E.050 y E.060, cabeceo Mc y giros por dirección y sismo, y reacciones 3D.
  - `zapatas_*.png`: demanda/capacidad, planta (cumple / no cumple) y giros.

# 7. Limitaciones

- **Alcance.** Pórticos de concreto armado con diafragma rígido. No hay muros de corte ni rigidez de tabiques.
- **Pushover.** Es en dos dimensiones, por dirección. Los efectos de torsión no se incluyen en el pushover; quedan en el análisis 3D de la etapa 1.
- **ISE.** Usa resortes lineales independientes por zapata; el cabeceo con despegue solo se considera en la evaluación de giros. No hay interacción cinemática ni amortiguamiento de radiación. Para eso use un modelo del suelo como el de la tesis (FreeFEM) y cargue sus rigideces en la hoja Zapatas.
- **Vigas y columnas.** Los parámetros son los de las Tablas 10-7 y 10-8 de la ASCE 41-17. La ASCE 41-23 remite el concreto a la ACI 369.1, que no se usó. Los de vigas se dan en la hoja No_lineal; no se eligen solos según la cuantía y el cortante.
- **Responsabilidad.** La herramienta no reemplaza el criterio del ingeniero. Revise los datos, las advertencias de la validación y los supuestos de esta sección.

# 8. Validación

La carpeta `validacion/` reproduce con la herramienta los resultados de la versión final de la tesis (Módulo 2A, 2 y 3 niveles; Df = 2.40 m y módulo de elasticidad esperado en los modelos no lineales). La referencia se genera con `validacion/crear_referencia_etapas23.py`:

- **Etapa 1:** `validar_etapa1.py` y `verificar_instalacion.py`. Periodos, pesos, cortantes, derivas e irregularidades con error relativo menor a 10⁻⁴.
- **Etapas 2 y 3:** `validar_etapas23.py`. El informe completo está en `validacion_etapas23.md`.

| Resultado (2 y 3 niveles, con y sin ISE) | Diferencia máxima con la tesis |
|---|---|
| Pushover: T1, Ke, Vy, Vmax, du, μ (8 curvas) | 1.7 % (μ); T1, Vmax y du ≤ 0.1 % |
| Desplazamiento de desempeño, ATC-40 / FEMA 440 / ASCE 41-23 | ≤ 0.05 cm; mismo nivel de desempeño en todos los casos |
| Zapatas: presión en servicio y con sismo, deslizamiento, posición de la resultante | 0.00 %; 16 de 16 iguales |
| Zapatas: relación demanda/capacidad de resistencia (gravedad) | 0.5 % |
| Giros de cabeceo frente a la Tabla 8-8 (16 zapatas × 8 casos) | 127 de 128 niveles iguales; la zapata 14 (2 niveles, Y, sismo de diseño) queda en el límite: θ/θIO = 1.01 con la herramienta y 0.99 en la tesis |

La pequeña diferencia viene de la carga axial de gravedad a la que se iguala el modelo 2D. La herramienta la toma del modelo 3D elástico de la etapa 1, y la tesis la tomó de un modelo 3D de fibras (hasta 6 % de diferencia por columna). Para comparar con la tesis, el ejemplo usa COMBOS_E060 = gravedad, como en la tesis.

El edificio de prueba de 4 pisos (`ejemplos/Edificio_prueba`) comprueba que la herramienta funciona con un edificio distinto: otra geometría, losas en dos direcciones y armado escrito como texto.
