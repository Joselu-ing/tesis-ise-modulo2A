cd "$(dirname "$0")/zap"; L=../ise/logs24
for s in verificar ajuste_2N; do echo "== $s"; python3 $s.py; done > $L/zap2.log 2>&1
for n in 2 3; do for d in X Y; do echo "== cab $n $d"; python3 run_cabeceo.py $n $d; done; done >> $L/zap2.log 2>&1
for s in eval_cabeceo asce41_giros; do echo "== $s"; python3 $s.py; done >> $L/zap2.log 2>&1
echo FIN > $L/zap2.fin
