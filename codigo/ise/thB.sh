cd "$(dirname "$0")"; L=logs24
python3 th_registros.py trabajador 1 2 > $L/th_w1.log 2>&1
timeout 9000 python3 ise_dinamico.py continuo 2 > $L/th_cont2.log 2>&1
echo FIN > $L/thB.fin
