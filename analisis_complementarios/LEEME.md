# Análisis complementarios

Scripts de los análisis agregados en la revisión: verificación por cortante, figuras de rótulas
(2 y 3 niveles) y de cortante, y perfil de suelo estratificado. Todas las rutas son relativas a
esta carpeta: funcionan en cualquier computadora con la estructura del anexo digital
(`codigo/sismo_ise` y `codigo/ise`) y las dependencias de `codigo/sismo_ise/requirements.txt`.

Para correr todo: `python ejecutar_todo.py` (unos 20 a 30 minutos). Las salidas quedan en `resultados/`.

| Paso | Script | Qué hace | Salida | Dónde está en la tesis |
|---|---|---|---|---|
| 1 | `pushovers.py` | Corre los 8 pushover (2N/3N, X/Y, rígida/ISE) con `sismo_ise`, registra deformada, rótulas y cortantes, y evalúa el desempeño | `pushover.pkl` | Base de los pasos 2 a 4 |
| 2 | `cortante.py` | Demanda/capacidad por cortante (ASCE 41-17 ec. 10-3 y E.060) y Vy/Vo | `cortante.json`, `tabla_cortante.tex` | Cap. III, «Verificación por cortante», Tabla 3.39 |
| 3 | `graficos_rotulas.py` | Rótulas en los puntos de desempeño, base rígida frente a ISE | `rotulas_ise_{2N,3N}_{X,Y}.pdf` | Cap. III, «Mecanismos de falla» |
| 4 | `graficos_cortante.py` | Relación demanda/capacidad por cortante en elevación | `cortante_3N_{X,Y}.pdf` | Cap. III, Figuras 3.57 y 3.58 |
| 5 | `sitio1d.py` | Función de transferencia 1D: estrato uniforme frente a tres estratos (MASW-04) | `sitio1d.json` | Cap. III, «Perfil de suelo estratificado» |
| 6 | `ratios_estratos.py` | Cociente de los resortes de grupo (tres estratos / uniforme) a partir de las matrices 3D de FreeFEM | `ratios_grupo_Y.json` | Ídem |
| 7 | `correr_estratos.py po` / `th` | Pushover ATC-40 o tiempo-historia con los resortes estratificados | pantalla y `codigo/ise/res_ise/sensibilidad/` | Ídem |

Notas:
- `comun.py` define las rutas; `etiquetas.py` da el nombre de cada elemento según los ejes.
- El paso 6 usa las matrices de FreeFEM ya calculadas (`codigo/ise/freefem/m3d/K3d_rellenoZ_{unif,estratos}_h050.txt`).
  Para recalcularlas: `cd codigo/ise/freefem` y `FreeFem++ -nw _est3d_unif.edp`, luego `FreeFem++ -nw _est3d_estr.edp`.
- El paso 7 guarda sus resultados en `codigo/ise/res_ise/sensibilidad/`; si ya existen, los lee. Bórrelos
  (`*estratos*`) para recalcular.
