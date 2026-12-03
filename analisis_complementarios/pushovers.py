"""Paso 1. Corre los 8 pushover de fibras (2N/3N, X/Y, base rígida/ISE) con la herramienta sismo_ise,
registra la deformada, el estado de las rótulas y el cortante de cada viga y columna en cada paso,
y evalúa el desempeño (ATC-40, FEMA 440, ASCE 41-23). Guarda resultados/pushover.pkl.
Tiempo aproximado: 10 a 20 minutos."""
import pickle, numpy as np
import comun
import openseespy.opensees as ops
from sismo_ise import entrada, modelo2d as M2, desempeno as DS

CORTE = []
_orig = M2._estado_rotulas
def _estado(info):                       # se llama en cada paso del pushover
    st = _orig(info)
    CORTE.append([abs(ops.eleResponse(r["e"], "localForce")[1]) for r in info["rotulas"]])
    return st
M2._estado_rotulas = _estado

if __name__ == "__main__":
    out = {}
    for n in ("2N", "3N"):
        d = entrada.leer_excel(comun.excel(n)); c = DS.config(d); D3 = M2.datos_3d(d)
        for dr in "XY":
            for b in ("rigida", "ise"):
                CORTE.clear(); M2.silenciar()
                R = M2.caso(d, dr, b, D3=D3, registrar=True, verbose=False)
                V = np.array([[0.0] * len(R["rotulas"])] + CORTE)    # fila 0: gravedad
                out[(n, dr, b)] = dict(R=R, E=DS.evaluar(R, c), V=V)
                print(n, dr, b, "listo", flush=True)
    pickle.dump(out, open(comun.SAL / "pushover.pkl", "wb"))
    print("guardado", comun.SAL / "pushover.pkl")
