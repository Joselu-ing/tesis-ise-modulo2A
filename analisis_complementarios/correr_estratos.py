"""Paso 7. Respuesta del edificio con los resortes de grupo estratificados: pushover ATC-40 ('po') o
tiempo-historia con el registro artificial de comparación ('th'). Requiere resultados/ratios_grupo_Y.json.
Uso: python correr_estratos.py po    |    python correr_estratos.py th"""
import sys, os, json
import comun
sys.path.insert(0, str(comun.ISE)); os.chdir(comun.ISE)
import ise_freefem as F, sensibilidad as S

RAT = json.load(open(comun.SAL / "ratios_grupo_Y.json"))
_orig = F.resortes3d
def r3(caso="relleno"):
    if caso != "estratos": return _orig(caso)
    out = _orig("relleno50")
    for p, v in out.items():
        r = RAT[p]; v["kh"] *= r["kh"]; v["kv"] *= r["kv"]; v["kr"] *= r["kr"]; v["d"] += r["d"]
    return out
F.resortes3d = r3
S.VAR.append(("estratos", "perfil del suelo", "MASW-04 en tres estratos", "estratos", 1.0, 1.0))
modo = sys.argv[1] if len(sys.argv) > 1 else "po"
for n in (3, 2):
    for nm in ("base", "estratos"):
        if modo == "po":
            r = S.po(nm, n)
            print(nm, f"{n}N", f"T = {r['T']:.3f} s", {s: e.get('nivel_txt') for s, e in r['niveles'].items()}, flush=True)
        else:
            r = S.correr(nm, n)
            print(nm, f"{n}N", f"T = {r['T']:.3f} s  u = {100*r['u']:.2f} cm  deriva estructura = {[round(100*x, 3) for x in r['drift_est']]} %", flush=True)
