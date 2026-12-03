import warnings; warnings.filterwarnings("ignore")
import pushover2d as P, numpy as np, openseespy.opensees as ops
info=P.construir(2,"C","rigida"); P.gravedad(info); T=P.modal(info,1)
cur,der=P.pushover(info,"modal",0.04,0.002)
np.set_printoptions(suppress=True, precision=4)
print(len(cur)); print(cur[::10]); print(der[-1])
# esfuerzos en columnas
for e,ni,nj,nom,piso in info["elems"]["COL"]:
    print(nom,piso, np.round(ops.eleResponse(e,"basicForce"),2), np.round(ops.eleResponse(e,"basicDeformation"),5))
