cd "$(dirname "$0")/.."
timeout 7000 python3 ise_dinamico.py continuo 3 > res_ise/th_continuo_3N.log 2>&1 &
timeout 7000 python3 ise_dinamico.py continuo 2 > res_ise/th_continuo_2N.log 2>&1
for c in empotrado resortes; do timeout 3000 python3 ise_dinamico.py $c 2 > res_ise/th_${c}_2N.log 2>&1; done
wait
for c in empotrado resortes; do timeout 3000 python3 ise_dinamico.py $c 3 > res_ise/th_${c}_3N.log 2>&1; done
echo FIN > res_ise/FIN.txt
