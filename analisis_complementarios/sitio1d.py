"""Paso 5. Respuesta 1D del sitio: estrato uniforme frente a los tres estratos del MASW-04
(Vílchez y Retamozo, 2020). Función de transferencia superficie/afloramiento (Kramer, 1996).
Salida: resultados/sitio1d.json."""
import numpy as np, json
import comun
g=9.80665
def tf2(capas, Vr=760., gr=2.2, xi=0.03, f=np.linspace(0.05,15,3000)):
    H=[]
    for fr in f:
        w=2*np.pi*fr
        A,B=1.0+0j,1.0+0j      # superficie: A=B (esfuerzo nulo)
        props=[(h,Vs*np.sqrt(1+2j*xi),gam/g) for h,Vs,gam in capas]+[(0,Vr+0j,gr/g)]
        for m in range(len(capas)):
            h,Vc,rho=props[m]; Vn,rn=props[m+1][1],props[m+1][2]
            k=w/Vc; a=(rho*Vc)/(rn*Vn)
            e1=np.exp(1j*k*h); e2=np.exp(-1j*k*h)
            A,B=0.5*A*(1+a)*e1+0.5*B*(1-a)*e2, 0.5*A*(1-a)*e1+0.5*B*(1+a)*e2
        H.append(2/(2*A))     # sup = A0+B0 = 2 ; afloramiento = 2*A_roca
    return f,np.abs(np.array(H))
r=np.sqrt(0.8)
uni=[(30.0,196*r,1.65)]
est=[(0.3,173*r,1.65),(5.6,196*r,1.65),(24.1,479*r,1.65)]
res={}
for nom,c in (("uniforme",uni),("estratos",est)):
    f,H=tf2(c); i=np.argmax(H[:len(H)//2]); 
    # primer pico
    from scipy.signal import find_peaks
    p,_=find_peaks(H); f1=f[p[0]]
    T4=4*sum(h/v for h,v,_ in c)
    res[nom]=dict(f1=float(f1),T1=float(1/f1),A1=float(H[p[0]]),T4H=float(T4))
    # amplificación promedio en el rango de periodos de la estructura (0.35-0.75 s)
    m=(1/f>=0.35)&(1/f<=0.75); res[nom]["Amed_035_075"]=float(H[m].mean())
    res[nom]["curva"]=[f.tolist(),H.tolist()]
    print(nom,{k:round(v,3) for k,v in res[nom].items() if k!='curva'})
json.dump(res,open(comun.SAL/'sitio1d.json','w'))
