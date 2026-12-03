# Modelos FreeFEM del suelo – Pabellón Módulo 2A EPIC-UNSCH

Estos son los códigos FreeFEM con los que se calcularon las rigideces e impedancias de la cimentación. Están en tf, m y s, con los parámetros corregidos (γ = 1.65 t/m³, G = 0.8·G0 = 5170.9 tf/m², E = 13 444 tf/m², ν = 0.30).

## 1. Instalar FreeFEM

1. Descargue el instalador de https://freefem.org (Windows: `FreeFEM-4.x-win64.exe`) e instálelo con las opciones por defecto.
2. Con eso queda instalado el editor **FreeFem++-CS**, o puede usar la consola (`FreeFem++ archivo.edp`).
3. Los plugins `gmsh` y `MUMPS_seq`, que usa el modelo 3D, vienen incluidos en el instalador.

## 2. Contenido

| Archivo | Qué hace | Tiempo aproximado |
|---|---|---|
| `2D/param2d.idp` | Parámetros del suelo y geometría del corte 2D (lo leen los dos .edp 2D) | – |
| `2D/01_estatico2d.edp` | Rigidez estática de las 3 filas de zapatas (matriz 9×9) con malla adaptativa | ~1 min |
| `2D/run2d.idp` | Opciones del análisis dinámico: frecuencias, tipo de borde | – |
| `2D/02_dinamico2d.edp` | Impedancias dinámicas K(ω) e interacción cinemática (onda SV vertical) | 10–20 min |
| `3D/run3d.idp` | Malla, módulo E, centros de zapata y rigidez del relleno | – |
| `3D/03_estatico3d.edp` | Rigidez estática 3D de las 16 zapatas (matriz 96×96) | 5–15 min (unos 145 000 GDL; 8 GB de RAM recomendados) |
| `3D/mallas/` | Mallas Gmsh usadas en la tesis: con relleno compactado (caso principal) y estrato sin relleno | – |
| `generadores_malla/` | Scripts Python (gmsh) que generaron las mallas. Solo hacen falta para cambiar la geometría | – |

## 3. Cómo correrlos

1. Abra el `.edp` en FreeFem++-CS y pulse **Run**, o en consola, dentro de la carpeta del archivo:

   ```
   cd 2D
   FreeFem++ 01_estatico2d.edp
   ```

2. Cada script corre desde **su propia carpeta**, porque lee los `.idp` y las mallas con rutas relativas.
3. Se abren ventanas con la malla y algunos campos. Pulse una tecla (o Enter) para avanzar. Para correr sin ventanas, use `FreeFem++ -nw archivo.edp`.

## 4. Cómo leer los resultados

**Grados de libertad.**
- En 2D, cada fila tiene 3 GDL, en este orden: u horizontal, w vertical y θ giro, respecto del centro del fondo de la zapata.
- En 3D, cada zapata tiene 6 GDL: ux, uy, uz, θx, θy, θz.

**Archivos de salida.**
- `estatico2d_conv.txt`: una línea por iteración de adaptación con `it nv ndof K11 K12 … K99`. La última línea es la malla final.
- `din_per_frec.txt`: una línea por frecuencia con `f`, el campo libre (u, w; parte real e imaginaria), la matriz K 9×9 compleja (real, imag) y las fuerzas de arrastre R.
- `K3d_*.txt`: la matriz 96×96 de rigidez 3D.

**Rigidez de la rebanada 2D.** El modelo 2D da la rigidez de una rebanada de 1 m de espesor. En la tesis se multiplicó por el espesor equivalente calibrado, t_eq = 29.0 m (sección del medio continuo).

## 5. Qué cambiar para otro edificio

- **Suelo:** cambie `Ey`, `nu`, `rho`, `Vs`, `Vp` y `xi` en `param2d.idp` y `run3d.idp`. Use E = 2(1+ν)G y ρ = γ/9.81.
- **Geometría 2D:** el polígono `PX`, `PY`, las posiciones `sF` y los anchos `BF` de las filas, y el número de segmentos `NN`. `generadores_malla/geom2d.py` arma estas listas.
- **Geometría 3D:** regenere la malla con `malla3d.py` o `malla3d_relleno.py` (requiere `pip install gmsh`). Después actualice `XC`, `YC` y `LZ` en `run3d.idp` con el `.json` que se genera junto a la malla.

**Nota:** el 2D estático se verificó aquí con FreeFEM 4.13. Da K_uu = 9082 tf/m por metro para la fila 1. El 3D y el dinámico se probaron hasta el arranque del cálculo.
