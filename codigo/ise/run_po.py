import warnings, json, sys, time; warnings.filterwarnings("ignore")
import pushover2d as P, numpy as np
casos = [("C1",2,"rigida",1.0),("C2",2,"ise",1.0),("C3",3,"rigida",1.0),("C4",3,"ise",1.0),
         ("C2-LI",2,"ise",0.5),("C2-LS",2,"ise",2.0),("C4-LI",3,"ise",0.5),("C4-LS",3,"ise",2.0)]
import os
R=json.load(open("resultados_po_C.json")) if os.path.exists("resultados_po_C.json") else {}
for nom,n,base,fk in casos:
    for patron in (("modal","uniforme") if "-" not in nom else ("modal",)):
        if f"{nom}|{patron}" in R: continue
        t0=time.time()
        info=P.construir(n,"C",base,factor_k=fk); P.gravedad(info); T=P.modal(info,1)
        cur,der=P.pushover(info,patron,deriva_techo=0.04,du=0.002)
        dfm=info["deform"]; iu,causa=P.estado_ultimo(cur,dfm); b=P.bilineal(cur,iu=iu); b["causa"]=causa
        W=sum(info["M_nodal"].values())
        R[f"{nom}|{patron}"]=dict(T=T[0],W=W,H=info["H"],curva=cur.tolist(),der=der.tolist(),bil=b,deform=dfm.tolist(),
                                   resortes={k:{kk:float(vv) for kk,vv in v.items()} for k,v in info["resortes"].items()})
        print(nom,patron,f"T={T[0]:.3f} pts={len(cur)} dfin={cur[-1,0]:.3f} Vmax={b['Vmax']:.1f} Ke={b['Ke']:.0f} Vy={b['Vy']:.1f} du={b['du']:.3f} mu={b['mu']:.2f} ({causa}) t={time.time()-t0:.0f}s", flush=True)
        json.dump(R,open("resultados_po_C.json","w"))
