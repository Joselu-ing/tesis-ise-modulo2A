#!/bin/bash
cd /home/claude/run24/ise; export PYTHONPATH=/home/claude/run24/ise:/home/claude/run24/estilo; L=logs24
(timeout 9000 python3 ise_dinamico.py continuo 3 > $L/th_cont3_r.log 2>&1; touch $L/c3r.fin) &
(timeout 9000 python3 ise_dinamico.py continuo 2 > $L/th_cont2_r.log 2>&1; touch $L/c2r.fin) &
wait
python3 ise_po_continuo.py 3 > $L/po_cont3_r.log 2>&1
python3 ise_po_continuo.py 2 > $L/po_cont2_r.log 2>&1
python3 ise_teoria.py > $L/ise_teoria_r.log 2>&1
touch $L/recal.fin
