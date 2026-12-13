cd "$(dirname "$0")"; L=logs24; mkdir -p $L
while pgrep -f "ff24.py" >/dev/null; do sleep 15; done
python3 calibracion.py > $L/calibracion.log 2>&1
python3 fig_resortes.py > $L/fig_resortes.log 2>&1
python3 run_2d.py 0 1 > $L/run_2d.log 2>&1
python3 desempeno.py > $L/desempeno.log 2>&1
python3 run_2d_rot.py 0 1 > $L/run_2d_rot.log 2>&1
python3 run_hib.py 0 1 > $L/run_hib.log 2>&1
python3 _asce_hib.py > $L/asce_hib.log 2>&1
python3 _po_d60.py > $L/po_d60.log 2>&1
python3 run_g3d.py 0 1 > $L/run_g3d.log 2>&1
echo FIN > $L/A.fin
