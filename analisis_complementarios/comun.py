"""Rutas comunes: todo es relativo a la carpeta del anexo digital."""
import sys
from pathlib import Path
AQUI = Path(__file__).resolve().parent
ANEXO = AQUI.parent
SISMO = ANEXO / "codigo" / "sismo_ise"          # herramienta sismo_ise v1.0
ISE = ANEXO / "codigo" / "ise"                  # modelos de ISE (medio continuo y FreeFEM)
SAL = AQUI / "resultados"; SAL.mkdir(exist_ok=True)
sys.path.insert(0, str(SISMO))

def excel(n):
    """Archivo de datos del Módulo 2A: n = '2N' o '3N'."""
    return str(SISMO / "ejemplos" / "Modulo2A" / f"Modulo2A_{n}.xlsx")
