cd "$(dirname "$0")"; L=logs24
while [ ! -f $L/A.fin ] || [ ! -f $L/B.fin ]; do sleep 20; done
python3 th_registros.py trabajador 1 2 > $L/th_w1.log 2>&1
timeout 9000 python3 ise_dinamico.py continuo 3 > $L/th_cont3.log 2>&1
timeout 9000 python3 ise_dinamico.py continuo 2 > $L/th_cont2.log 2>&1
echo FIN > $L/C2.fin
