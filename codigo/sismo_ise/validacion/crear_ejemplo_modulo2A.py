# Crea las plantillas Excel del Módulo 2A a partir de los scripts autónomos usados en la tesis
import os, sys
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, RAIZ)
RUTA_S2 = os.environ.get("RUTA_S2", os.path.join(RAIZ, "..", "run_s2"))

from sismo_ise import entrada
for n, nom in ((2, "Módulo 2A - 2 niveles (actual)"), (3, "Módulo 2A - 3 niveles (+1 nivel)")):
    d = entrada.desde_script(f"{RUTA_S2}/Modulo2A_{n}N_autonomo.py", nom)
    d["E030"].update(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R0=8.0, Ia=0.75, Ip=0.75, ecc=0.05, ecc_din=True, ortogonal=0.30,
                     amort=0.05, Vmin=0.90, fac_deriva=0.85, lim_deriva=0.007)
    entrada.escribir_excel(d, f"{RAIZ}/ejemplos/Modulo2A/Modulo2A_{n}N.xlsx")
    d2 = entrada.leer_excel(f"{RAIZ}/ejemplos/Modulo2A/Modulo2A_{n}N.xlsx")
    for k in d:
        a, b = d[k], d2[k]
        if k == "LOSAS": a, b = sorted((x[0], tuple(x[1]), sorted((p, tuple(sorted(q.items()))) for p, q in x[2].items())) for x in a), \
                              sorted((x[0], tuple(x[1]), sorted((p, tuple(sorted(q.items()))) for p, q in x[2].items())) for x in b)
        if k == "DIRECCION_LOSA": a = {kk: v for kk, v in a.items()}
        if a != b: print(n, "DIFERENCIA en", k); 
    print(n, "N: ida y vuelta Excel OK;", "validación:", entrada.validar(d2))
d0 = entrada.desde_script(RUTA_S2 + "/Modulo2A_2N_autonomo.py", "Edificio nuevo")
entrada.escribir_excel(d0, RAIZ + "/ejemplos/plantilla_vacia.xlsx", vacia=True)
