cd "$(dirname "$0")"; L=logs24
python3 th_registros.py trabajador 0 2 > $L/th_w0.log 2>&1
timeout 9000 python3 ise_dinamico.py continuo 3 > $L/th_cont3.log 2>&1
echo FIN > $L/thA.fin
