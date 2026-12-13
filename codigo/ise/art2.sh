cd "$(dirname "$0")"; L=logs24
for n in 2 3; do for c in empotrado resortes; do python3 ise_dinamico.py $c $n; done; done > $L/th_art.log 2>&1
python3 refuerzo.py original:3:ff3d:th,original:3:ff3d:thN,E1:3:ff3d:thN,E12:3:ff3d:thN,E123:3:ff3d:thN,E123g:3:ff3d:thN > $L/refuerzo_th.log 2>&1
cd /home/claude/R24/analisis_complementarios && python3 correr_estratos.py th > /home/claude/run24/ise/$L/estratos_th.log 2>&1
echo FIN > /home/claude/run24/ise/$L/art2.fin
