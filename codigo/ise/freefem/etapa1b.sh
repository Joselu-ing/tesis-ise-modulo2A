cd "$(dirname "$0")"
while pgrep -f "ff24.py correr" >/dev/null; do sleep 10; done
python3 -c "
import ff24
for h in (30,20,14,10): ff24.correr(f'm3d/aislada_D00_h{h:03d}.msh', f'm3d/K_aislada_D00_h{h:03d}.txt', 1.0)
" > log24_d00.txt 2>&1
python3 conv3d.py > log24_conv3d.txt 2>&1
python3 corre2d.py 0 > log24_dinper.txt 2>&1 &
python3 corre2d.py 1 > log24_dinlys.txt 2>&1
wait
timeout 3000 FreeFem++-nw -v 0 estatico2d.edp > log24_est2d.txt 2>&1
echo FIN > log24_etapa1.txt
