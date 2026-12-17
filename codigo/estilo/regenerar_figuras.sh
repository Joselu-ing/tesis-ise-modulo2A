#!/bin/bash
# Regenera todas las figuras de la tesis con el estilo común (tipografía Latin Modern, rótulos de 7 pt o más,
# paleta en negro, grises, azul oscuro y rojo oscuro) y separa en paneles las figuras compuestas.
# Uso: bash codigo/estilo/regenerar_figuras.sh   (desde la raíz del anexo digital)
R=$(cd "$(dirname "$0")/../.." && pwd)
export PYTHONPATH="$R/codigo/estilo/paneles"
export FIG_DIVIDIR="armado_vigas_elevaciones,fig_ajuste_2N,fig_cabeceo_2N,fig_cabeceo_3N,fig_ff_impedancias_2d,fig_ff_malla_2d,fig_ff_respuesta,fig_giros_asce41,fig_hibrido_asce41,fig_ise_bulbo_3N,fig_ise_cinematica_3N,fig_ise_columna_suelo,fig_ise_envolventes,fig_ise_impedancias,fig_ise_inercial,fig_ise_malla_continuo,fig_ise_pushover_continuo,fig_ise_respuesta_3N,fig_metodos_comparacion,fig_refuerzo,fig_reg_R6_NS,fig_reg_conjunto,fig_reg_escalamiento,fig_sensibilidad,fig_th_registros,fig_zapatas_planta_2N,fig_zapatas_planta_3N,pushover_eventos,pushover_eventos_X"
export FIG_ANCHO_CM_mac_2n_3n=9 FIG_ANCHO_CM_val_3n_mac=9 FIG_ANCHO_CM_fig_perfil_vs_masw04=8.3
export FIG_ANCHO_CM_flujo_pushover=14.3 FIG_ANCHO_CM_derivas_desempeno=14.3 FIG_ANCHO_CM_fig_momento_curvatura=13.8
export FIG_ANCHO_CM_fig_comparacion_antecedentes=13.5
for n in atc40 fema440 asce41 derivas; do export FIG_ANCHO_CM_fig_metodo_${n}_ff3d_3N_DE=12.8; done
correr() { (cd "$R/$1" && echo "== $1/$2" && timeout 1800 python3 $2 "${@:3}" > "/tmp/fig_$2.log" 2>&1; echo "   salida $?"; grep "aviso estilo" "/tmp/fig_$2.log"); }
correr codigo/run_s2 figuras_cap3.py
correr codigo/acero fig_armado.py
correr codigo/acero fig_elev.py
for s in calibracion.py fig_resortes.py etabs_salidas.py fig_eventos.py fig_desempeno.py fig_po2d.py fig_flujo.py \
         fig_registros.py fig_sens_refuerzo.py fig_th_registros.py fig_metodos.py _fig_hib.py fig_freefem.py \
         fig_ff_respuesta.py ise_teoria.py; do correr codigo/ise $s; done
correr codigo/ise ise_post.py malla bulbo campo cin iner env po
for s in fig_ajuste_2N.py fig_cabeceo.py fig_giros_asce41.py fig_zapatas_planta.py; do correr codigo/zap $s; done
for s in graficos_rotulas.py graficos_cortante.py graficos_efecto_ise.py graficos_perfil_vs.py graficos_antecedentes.py; do
  correr analisis_complementarios $s; done
correr codigo/ise fig_eventos.py X
correr codigo/zap fig_cabeceo.py 3
correr codigo/zap fig_zapatas_planta.py 2N
correr codigo/ise fig_metodos_tablas.py
