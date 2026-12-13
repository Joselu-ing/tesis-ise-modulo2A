> La licencia MIT cubre el código escrito por el autor. Los registros sísmicos (CISMID), los planos del expediente técnico (UNSCH) y los estudios citados conservan los derechos de sus autores.

# Anexo digital — Pabellón de Aulas Módulo 2A EPIC-UNSCH

Tesis: *«Influencia de la interacción suelo–estructura en el desempeño sísmico del Pabellón de Aulas Módulo 2A
EPIC-UNSCH al añadir un nivel: análisis pushover comparativo»*. Bach. Jose Luis Gomez Huamani, UNSCH.

Esta carpeta contiene los modelos, códigos y resultados con los que se obtuvieron las tablas y figuras de la tesis.
Unidades: tf, m, s (salvo que el archivo indique otra cosa).

## 1. Estructura

```
modelos_ETABS/        modelos .e2k de ETABS elaborados por el autor: MODELO_FINAL_2_PISOS y MODELO_FINAL_3_PISOS (Tabla 3.5),
                      y sus tablas de resultados exportadas (TABLAS_2P.xlsx, TABLAS.xlsx). Para ver los resultados en ETABS:
                      File > Import > ETABS .e2k y Analyze > Run Analysis.
codigo/
  run_s2/             análisis sísmico E.030-2026 en OpenSees y validación con ETABS
  ise/                interacción suelo–estructura, pushover, desempeño, tiempo-historia, sensibilidad y refuerzo
    opensees/         modelos 3D autónomos del edificio (2N y 3N) que usan los demás scripts
    registros/        registros sísmicos reales sin procesar y su catálogo
    res2d/ res2d_hib/ res2d_rot/ res3d/ res_ise/ freefem/   resultados guardados (JSON, CSV, NPZ)
  FreeFEM/            modelos FreeFEM del suelo (2D y 3D); ver su propio LEEME.md
  zap/                verificación de zapatas (E.050, E.060) y cabeceo con la ASCE/SEI 41-23
  acero/              lectura del armado de los planos del expediente técnico de liquidación (UNSCH, 2018)
  sismo_ise/          herramienta general (v1.0): cualquier edificio aporticado desde un Excel; E.030, pushover con ISE,
                      desempeño y zapatas; ver su LEEME.md y MANUAL.pdf
```

`CODIGO_FUENTE_COMPLETO.pdf`: todo el código impreso (266 páginas), con índice por carpeta y archivo, para revisarlo sin instalar nada.

## 2. Instalación

Python 3.10 o superior. Paquetes:

```bash
pip install openseespy numpy scipy matplotlib pandas openpyxl nbformat ezdxf
```

FreeFEM 4.x solo es necesario para la carpeta `codigo/FreeFEM` (https://freefem.org).

**Regla general:** cada script se ejecuta *desde su propia carpeta*, porque lee y escribe archivos con rutas relativas:

```bash
cd codigo/ise
python ise_teoria.py
```

## 3. Correspondencia entre la tesis y los códigos

| Sección de la tesis (capítulo III) | Script(s) | Carpeta | Resultado guardado |
|---|---|---|---|
| Modelamiento independiente en OpenSees (2 y 3 niveles) | `Modulo2A_2N_autonomo.py`, `Modulo2A_3N_autonomo.py` | `run_s2/` (copia en `ise/opensees/`) | — |
| Análisis sísmico según la Norma E.030 | `e030_ops.py`, `run.py`, `run2.py`, `run_ecc.py`, `figs.py`, `figs_irreg.py` | `run_s2/` | `Modulo2A_resultados_S2.xlsx` |
| Verificación y validación del modelo numérico | `validacion_etabs.py`, `mac.py`, `figuras_tesis.py` | `run_s2/` | `TABLAS.xlsx`, `TABLAS_2P.xlsx` (salidas de ETABS) |
| Propiedades dinámicas antes y después de añadir un nivel | `run.py`, `mac.py` | `run_s2/` | `Modulo2A_resultados_S2.xlsx` |
| Curvas de capacidad, paso 1: modelos constitutivos | `calibracion.py`, `armado.py` | `ise/` | `calibracion.json` |
| Paso 2: modelo bidimensional | `edificio2d.py` | `ise/` | — |
| Paso 3: resortes de cimentación | `fig_resortes.py` | `ise/` | `resortes_paso.json` |
| Pasos 4 y 5: pushover y variaciones por la ISE | `run_2d.py`, `fig_po2d.py`, `pushover2d.py` | `ise/` | `res2d/`, `resumen_2d.json` |
| Paso 6: rótulas concentradas, como en ETABS | `rotulas_etabs.py`, `run_2d_rot.py`, `etabs_salidas.py`, `fig_eventos.py`, `fig_rotulas.py` | `ise/` | `res2d_rot/`, `rotulas_*.json`, `eventos*.json` |
| Modelo híbrido (columnas de fibras + vigas con rótulas) | `run_hib.py`, `_fig_hib.py` | `ise/` | `res2d_hib/` |
| Pushover global 3D (verificación) | `global3d.py`, `run_g3d.py`, `fig_g3d.py`, `ax3d.py` | `ise/` | `res3d/`, `ax3d.json` |
| Desempeño sísmico (ATC-40) | `desempeno.py`, `fig_desempeno.py` | `ise/` | `desempeno_2d.json` |
| ISE dinámica: suelo como medio continuo | `ise_teoria.py`, `ise_continuo.py`, `ise_dinamico.py`, `ise_post.py`, `ise_po_continuo.py`, `fig_gazetas_vs_mef.py` | `ise/` | `ise_teoria.json`, `ise_post.json`, `res_ise/` |
| Afinamiento del modelo del suelo con FreeFEM | `codigo/FreeFEM/*.edp`; luego `ise_freefem.py`, `fig_freefem.py`, `fig_ff_respuesta.py`, `_res_ff.py` | `FreeFEM/`, `ise/` | `freefem/`, `res_ise/ff_*.json` |
| Sensibilidad a los parámetros del suelo | `sensibilidad.py`, `_po_todo.py`, `_po_sens_g165.py`, `fig_sens_refuerzo.py` | `ise/` | `res_ise/` |
| Propuesta de reforzamiento (3 niveles) | `refuerzo.py`, `_e123.py`, `fig_sens_refuerzo.py` | `ise/` | `res_ise/refuerzo/` |
| Desempeño por tres métodos (ATC-40, FEMA 440, ASCE 41-23) | `desempeno_metodos.py`, `_metodos_g165.py`, `fig_metodos.py` | `ise/` | `res_ise/metodos/` |
| Tiempo-historia con registros reales | `registros.py`, `procesar_registros.py`, `th_registros.py`, `fig_registros.py`, `fig_th_registros.py`, `_th_est.py` | `ise/` | `registros/`, `res_ise/` |
| Criterios de aceptación de la ASCE/SEI 41-23 (elementos) | `_asce_hib.py`, `fig_rotulas.py` | `ise/` | `res2d_hib/asce41_comparacion.json` |
| Verificación de la cimentación (E.050, E.060) | `reacciones.py`, `verificar.py`, `ajuste_2N.py`, `fig_zapatas.py`, `fig_zapatas_planta.py`, `fig_ajuste_2N.py` | `zap/` | `reacciones.json`, `verificacion.json`, `ajuste_2N*.json` |
| Cabeceo de las zapatas (ASCE/SEI 41-23) | `reac_pushover.py`, `asce41_zap.py`, `run_cabeceo.py`, `eval_cabeceo.py`, `fig_cabeceo.py` | `zap/` | `reac_pushover.json`, `asce41_zapatas.json`, `cabeceo_*N.json` |
| Giros de las zapatas frente a los criterios de aceptación | `asce41_giros.py`, `fig_giros_asce41.py` | `zap/` | `asce41_giros.json` |
| Armado de columnas y vigas (expediente técnico de liquidación) | `armado_dwg.py`, `fig_armado.py`, `fig_elev.py` | `acero/` | `ise/columnas_modulo2A.json` |
| Diagrama de flujo de la metodología | `fig_flujo.py` | `ise/` | — |

Los scripts que empiezan con guion bajo (`_`) son de postproceso: repiten un grupo de casos o arman una tabla a partir de
los resultados ya guardados.

## 4. Herramienta general `sismo_ise`

Los scripts de la sección 3 están hechos para el Módulo 2A. `codigo/sismo_ise` reúne los mismos procedimientos en una
herramienta que lee cualquier edificio aporticado desde un archivo Excel:
- **Etapa 1:** E.030.
- **Etapa 2:** resortes ASCE 41-23, pushover 2D con y sin ISE, y desempeño con ATC-40, FEMA 440 y ASCE 41-23.
- **Etapa 3:** zapatas con la E.050, la E.060 y la ASCE 41-23.

Con los datos del Módulo 2A reproduce los resultados de la tesis (`codigo/sismo_ise/validacion/validacion_etapas23.md`).
Para comprobar la instalación:

```bash
cd codigo/sismo_ise
pip install -r requirements.txt
python validacion/verificar_instalacion.py
```

## 5. Archivos auxiliares

- `ise/gen_nb_*.py` generan cuadernos Jupyter/Colab didácticos a partir de los scripts.
- `ise/t4.py`, `t5.py`, `t6.py` y `t_rot.py` son pruebas de convergencia y de discretización (número de subelementos,
  paso de desplazamiento). No producen resultados de la tesis.
- `acero/find.py`, `render.py`, `win.py` y `col_ext.py` sirven para leer los planos del expediente en formato DXF.
  Los planos no se incluyen; el armado ya leído está en `ise/columnas_modulo2A.json`.

## 6. Tiempos de ejecución aproximados

En un computador de escritorio:
- Verificaciones de zapatas, figuras y teoría de la ISE: segundos a pocos minutos.
- Pushover 2D: unos 6 s por caso; los 16 casos de `ise/run_2d.py`, unos 3 min.
- Medio continuo, tiempo-historia y sensibilidad: de varios minutos a horas.

Todos los resultados ya están guardados, así que las figuras se pueden regenerar sin repetir los análisis.

## 7. Comprobación de reproducibilidad

Se ejecutaron `zap/asce41_giros.py` y `ise/ise_teoria.py` sobre una copia limpia de esta carpeta. Ambos reprodujeron
exactamente los archivos `asce41_giros.json` e `ise_teoria.json` usados en la tesis. `sismo_ise/validacion/verificar_instalacion.py`
pasó también en una copia limpia de la carpeta.

## 8. Análisis complementarios (revisión)

La carpeta `analisis_complementarios/` contiene la verificación por cortante, las figuras de rótulas de 2 y 3 niveles,
las figuras de cortante y el análisis del perfil de suelo estratificado. Usa `codigo/sismo_ise` y `codigo/ise` con rutas
relativas. Para correr todo: `cd analisis_complementarios` y `python ejecutar_todo.py` (unos 10 a 30 minutos); el
detalle de cada paso está en su `LEEME.md`. Se ejecutó sobre una copia limpia del anexo: las cifras de cortante
coincidieron exactamente con las de la tesis y las figuras regeneradas son idénticas a las publicadas.

Tras las observaciones del revisor (diciembre de 2026) se añadieron:
- `sismo_maximo_15.py`: desempeño con el sismo máximo de 1.25 y 1.5 veces el de diseño (Tabla 4.x «sismo máximo»).
- `prueba_pareada.py`: prueba t pareada y de Wilcoxon del efecto de la ISE con los siete registros.
- `elementos_io.py`: elementos que superan IO en los puntos de desempeño.
- `graficos_efecto_ise.py`, `graficos_perfil_vs.py`, `graficos_antecedentes.py`: figuras del efecto de la ISE, del perfil
  de Vs con la profundidad de desplante y de la comparación con los antecedentes.

También se corrigió en `codigo/ise/desempeno.py` y en `codigo/sismo_ise/sismo_ise/desempeno.py` la bilineal de ATC-40
cuando el punto de prueba cae en la fluencia: si la igualdad de áreas no tiene solución con a_y <= a_pi, se usa la
bilineal elastoplástica que pasa por el punto de prueba. Se eliminaron las corridas anteriores (`res_ise/v1`,
`res_ise/*_old`) y los archivos de registro. El anexo D de la tesis incluye el inventario de qué archivo produce cada
figura y cada tabla.

## 9. Actualización de diciembre de 2026: $D_f$ = 2.40 m y módulo de elasticidad esperado

Todos los análisis se repitieron con la profundidad de desplante de 2.40 m y, en los modelos no lineales, con el
módulo de elasticidad esperado $E_{cE} = 15\,000\sqrt{f'_{ce}} = 15\,000\sqrt{315}$ kg/cm² (ASCE/SEI 41-23). El modelo
lineal de la Norma E.030 conserva $E_c = 15\,000\sqrt{210}$ kg/cm². Los resultados guardados de este anexo
corresponden a esa versión de la tesis.

| Cambio o análisis nuevo | Script(s) | Carpeta |
|---|---|---|
| Profundidad de desplante 2.40 m y $E_{cE}$ en los modelos no lineales | `edificio2d.py`, `pushover2d.py`; hoja *Suelo* de los ejemplos de `sismo_ise` | `ise/`, `sismo_ise/` |
| Recalibración del espesor equivalente del medio continuo ($t_{eq}$ = 29.3 m) | `ise_continuo.py` | `ise/` (`ise_calibracion_Y.json`) |
| Resistencias mínimas (×0.75) y patrón de cargas uniforme | `_po_minunif.py` | `ise/` (`res2d_minunif/`) |
| Resistencias máximas (×1.25) | `_po_max.py` | `ise/` (`res2d_max/`) |
| Módulo de corte reducido $G/G_0$ = 0.60 | `_po_gg060.py` | `ise/` (`res2d_gg060/`) |
| Resortes con contacto lateral ($d$ = 0.60 m) | `_po_d60.py` | `ise/` |
| Tablas de los tres métodos por sismo (Figura 4.38) | `fig_metodos_tablas.py` | `ise/` |
| Rótulas concentradas con el formato de las figuras de fibras (Figuras 4.10 y 4.11) | `etabs_deformada_v2.py` | `ise/` |
| Verificación lineal E.030 del encamisado (E1, E12, E123) | `encam/gen.py`, `encam/run.py` | `run_s2/` |
| Referencia de validación de `sismo_ise` con los resultados actuales | `validacion/crear_referencia_etapas23.py` | `sismo_ise/` |
| PDF con el código fuente completo (`CODIGO_FUENTE_COMPLETO.pdf`) | `generar_codigo_pdf.py` (desde la raíz: `python codigo/generar_codigo_pdf.py`) | `codigo/` |

Estilo de las figuras: `estilo_div/` combina el estilo común con la división en paneles, y `solo_color/` cambia solo
los colores (azul oscuro y rojo oscuro) sin modificar tipografía, tamaño ni composición. En la tesis se usó el estilo
original con los colores nuevos únicamente en las Figuras 3.9 a 3.12, 3.14, 3.15, 3.21, 4.1, 4.4 a 4.7, 4.12, 4.14
y 4.28. Ejemplo:

```bash
cd codigo/run_s2
FIG_SIN_ESTILO=1 PYTHONPATH=../solo_color python figuras_cap3.py
```

## Planos del expediente

La carpeta `planos_expediente/` contiene las láminas estructurales E-02-01 (cimentación), E-02-02 (columnas),
E-02-03 (vigas) y E-02-05 (losas aligeradas) del expediente técnico, de las que se tomaron la geometría y el
armado de los modelos. Están también en el anexo F de la tesis.

## Estilo de las figuras

`codigo/estilo/` contiene el estilo común de las figuras (tipografía Latin Modern, rótulos de al menos 7 pt
impresos, paleta negro, grises, azul oscuro y rojo oscuro) y `regenerar_figuras.sh`, que regenera las figuras
con ese estilo.
