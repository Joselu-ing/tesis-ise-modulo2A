"""Paso 6. Cociente de rigideces de los resortes de grupo, tres estratos / estrato uniforme, por zapata.
Usa las matrices de rigidez 3D de FreeFEM calculadas en la misma malla (codigo/ise/freefem/m3d):
  K3d_rellenoZ_unif_h050.txt      (G uniforme, relleno 0.5G)      <- _est3d_unif.edp
  K3d_rellenoZ_estratos_h050.txt  (G según los tres estratos)     <- _est3d_estr.edp
Para recalcularlas: cd codigo/ise/freefem && FreeFem++ -nw _est3d_unif.edp && FreeFem++ -nw _est3d_estr.edp
(unos 10 minutos cada una; no correrlas a la vez si hay menos de 8 GB de memoria).
Salida: resultados/ratios_grupo_Y.json."""
import json, sys, os, numpy as np
import comun
FF = comun.ISE / "freefem"; sys.path.insert(0, str(FF)); sys.path.insert(0, str(comun.ISE)); os.chdir(FF)
import post_estatico3d as P3

info = json.load(open("m3d/rellenoZ_h050.json"))
def resortes(f):
    K = np.loadtxt(f); K = 0.5 * (K + K.T)
    return {r["p"]: r for r in P3.resortes_acoplados(info, K, 0.0)}
u = resortes("m3d/K3d_rellenoZ_unif_h050.txt"); e = resortes("m3d/K3d_rellenoZ_estratos_h050.txt")
rat = {p: dict(kh=e[p]["kh"] / u[p]["kh"], kv=e[p]["kv"] / u[p]["kv"], kr=e[p]["kr"] / u[p]["kr"], d=e[p]["d"] - u[p]["d"]) for p in u}
for k in ("kh", "kv", "kr"):
    v = np.array([r[k] for r in rat.values()]); print(f"{k}: mín {v.min():.3f}  mediana {np.median(v):.3f}  máx {v.max():.3f}")
json.dump(rat, open(comun.SAL / "ratios_grupo_Y.json", "w"), indent=1)
