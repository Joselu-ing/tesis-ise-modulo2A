cd "$(dirname "$0")"; L=logs24
for n in 3 2; do for e in "ffm relleno50" "fim relleno50" "ffm relleno" "ffm vacio"; do python3 ise_freefem.py th $n $e; done; done > $L/ff_th.log 2>&1
python3 sensibilidad.py 3 base > $L/sens_th.log 2>&1
echo FIN > $L/art1.fin
