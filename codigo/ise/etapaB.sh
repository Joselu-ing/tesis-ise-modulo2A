cd "$(dirname "$0")"; L=logs24; mkdir -p $L
while [ ! -f freefem/log24_etapa1.txt ]; do sleep 15; done
python3 ise_freefem.py periodos > $L/ff_periodos.log 2>&1
for n in 3 2; do for c in relleno50 vacio; do python3 ise_freefem.py pushover $n $c >> $L/ff_po.log 2>&1; done; done
python3 _metodos_g165.py > $L/metodos.log 2>&1
python3 _po_todo.py > $L/po_todo.log 2>&1
python3 _po_sens_g165.py > $L/po_sens.log 2>&1
python3 refuerzo.py original:3:ff3d:po,E1:3:ff3d:po,E12:3:ff3d:po,E123:3:ff3d:po,E123g:3:ff3d:po > $L/refuerzo_po.log 2>&1
python3 ise_teoria.py > $L/ise_teoria.log 2>&1
python3 ise_po_continuo.py 3 > $L/po_cont3.log 2>&1
python3 ise_po_continuo.py 2 > $L/po_cont2.log 2>&1
echo FIN > $L/B.fin
