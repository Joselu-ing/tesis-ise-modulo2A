"""Sismo máximo con 1.25 y 1.5 veces el de diseño (observación de la revisión).
Evalúa los pushover de fibras de codigo/ise/res2d con ATC-40 y los siete casos de codigo/ise/res_ise/metodos con
los tres métodos. Deja resultados/sismo_maximo_15.json."""
import os, sys, json, glob, pickle
import comun
sys.path.insert(0, str(comun.ISE)); os.chdir(comun.ISE)
import desempeno as DS, desempeno_metodos as DM
out = {"atc40": {}, "metodos": {}}
DS.SISMOS = {"ME125": 1.25, "ME15": 1.5}
for f in sorted(glob.glob("res2d/C[1-4]_[XY].pkl")):
    R = pickle.load(open(f, "rb")); c = os.path.basename(f)[:-4]
    out["atc40"][c] = {s: dict(droof=e["droof"], dmax=e["dmax"], nivel=e["nivel_txt"], rotulas=e["n_estado"])
                       for s, e in DS.evaluar(R).items() if e["ok"]}
DS.SISMOS = {"ME15": 1.5}
for tag in ["empotrado_2N", "gazetas_2N", "ff3d_2N", "empotrado_3N", "gazetas_3N", "ff3d_3N", "ff3d_E12_3N"]:
    R = pickle.load(open(os.path.join(DM.RES, f"R_{tag}.pkl"), "rb"))
    out["metodos"][tag] = {m: dict(droof=e["droof"], dmax=e["dmax"], nivel=e["nivel_txt"], rotulas=e["n_estado"])
                           for m, e in DM.evaluar_todo(R)["ME15"].items() if e["ok"]}
    for m, e in out["metodos"][tag].items():
        print(tag, m, f"{e['droof']*100:.1f} cm  {e['dmax']*100:.2f} %  {e['nivel']}  {e['rotulas']}")
json.dump(out, open(comun.SAL / "sismo_maximo_15.json", "w"), indent=1, default=float)
