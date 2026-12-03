"""Corre en orden todos los análisis complementarios y deja las salidas en resultados/."""
import subprocess, sys
from pathlib import Path
AQUI = Path(__file__).resolve().parent
for paso in (["pushovers.py"], ["cortante.py"], ["graficos_rotulas.py"], ["graficos_cortante.py"], ["graficos_efecto_ise.py"], ["elementos_io.py"],
             ["sismo_maximo_15.py"], ["prueba_pareada.py"], ["graficos_perfil_vs.py"], ["graficos_antecedentes.py"],
             ["sitio1d.py"], ["ratios_estratos.py"], ["correr_estratos.py", "po"]):
    print("\n=== ", " ".join(paso), flush=True)
    subprocess.run([sys.executable, str(AQUI / paso[0])] + paso[1:], check=True, cwd=AQUI)
print("\nListo: revise la carpeta resultados/")
