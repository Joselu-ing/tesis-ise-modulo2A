cd "$(dirname "$0")/zap"; L=../ise/logs24
rm -f cab_2N_X.pkl cab_2N_Y.pkl cab_3N_X.pkl cab_3N_Y.pkl
for s in reacciones verificar ajuste_2N reac_pushover asce41_zap run_cabeceo eval_cabeceo asce41_giros; do echo "== $s"; python3 $s.py; done > $L/zap.log 2>&1
echo FIN > $L/zap.fin
