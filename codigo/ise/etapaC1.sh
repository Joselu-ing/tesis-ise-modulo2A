cd "$(dirname "$0")"; L=logs24
while [ ! -f $L/A.fin ] || [ ! -f $L/B.fin ]; do sleep 20; done
python3 th_registros.py trabajador 0 2 > $L/th_w0.log 2>&1
for n in 3 2; do for e in "ffm relleno50" "fim relleno50" "ffm relleno" "ffm vacio"; do python3 ise_freefem.py th $n $e >> $L/ff_th.log 2>&1; done; done
for n in 2 3; do for c in empotrado resortes; do python3 ise_dinamico.py $c $n >> $L/th_art.log 2>&1; done; done
python3 sensibilidad.py 3 base > $L/sens_th.log 2>&1
python3 refuerzo.py original:3:ff3d:th,original:3:ff3d:thN,E1:3:ff3d:thN,E12:3:ff3d:thN,E123:3:ff3d:thN,E123g:3:ff3d:thN > $L/refuerzo_th.log 2>&1
echo FIN > $L/C1.fin
