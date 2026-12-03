import warnings, time; warnings.filterwarnings("ignore")
import pushover2d as P, numpy as np, re
src=open("pushover2d.py").read()
for ns in (4,6,8):
    import importlib; importlib.reload(P)
    exec_src = src.replace("etag = [0]; NSUB = 4", f"etag = [0]; NSUB = {ns}")
    ns_={}; exec(compile(exec_src,"p2d","exec"), ns_)
    t0=time.time(); info=ns_["construir"](2,"C","rigida"); ns_["gravedad"](info); T=ns_["modal"](info,1)
    cur,der=ns_["pushover"](info,"modal",0.03,0.002)
    print(ns, "T",round(T[0],4), "V@0.05,0.1,0.2:", [round(float(np.interp(x,cur[:,0],cur[:,1])),1) for x in (0.05,0.1,0.2)], "t",round(time.time()-t0,1), flush=True)
