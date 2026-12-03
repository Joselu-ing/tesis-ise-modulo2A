import warnings; warnings.filterwarnings("ignore")
import pushover2d as P, numpy as np, openseespy.opensees as ops
info=P.construir(2,"C","rigida"); P.gravedad(info); T=P.modal(info,1)
cur,der=P.pushover(info,"modal",0.04,0.002)
for e,ni,nj,nom,piso in info["elems"]["COL"][:3]:
    for ip in (1,5):
        d = ops.eleResponse(e,"section",ip,"deformation"); f=ops.eleResponse(e,"section",ip,"force")
        print(nom,piso,"ip",ip,"def",np.round(d,5),"force",np.round(f,1))
for e,ni,nj,nom,piso in info["elems"]["VIGA"]:
    d1 = ops.eleResponse(e,"section",1,"deformation"); d2=ops.eleResponse(e,"section",6,"deformation")
    print("viga",nom,piso,e,np.round(d1,5),np.round(d2,5))
