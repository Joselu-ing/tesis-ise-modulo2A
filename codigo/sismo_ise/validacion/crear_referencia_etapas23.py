"""Crea referencia_tesis_etapas23.json a partir de los resultados de la tesis (Df = 2.40 m, EcE = 15000·√f'ce).
Se ejecuta desde codigo/ise: python ../sismo_ise/validacion/crear_referencia_etapas23.py"""
import os, sys, json, pickle, contextlib, io
sys.path.insert(0, os.getcwd()); sys.path.insert(0, os.path.join(os.getcwd(), "opensees"))
import desempeno as DS, desempeno_metodos as DM
AQUI = os.path.dirname(os.path.abspath(__file__)); ZAP = os.path.join(os.getcwd(), "..", "zap")
CASOS = {"2N": {"X_rigida": "C1_X", "X_ise": "C2_X", "Y_rigida": "C1_Y", "Y_ise": "C2_Y"},
         "3N": {"X_rigida": "C3_X", "X_ise": "C4_X", "Y_rigida": "C3_Y", "Y_ise": "C4_Y"}}
ref = {}
V = json.load(open(os.path.join(ZAP, "verificacion.json"))); G = json.load(open(os.path.join(ZAP, "asce41_giros.json")))
for n, cs in CASOS.items():
    r = ref[n] = {"pushover": {}, "desempeno": {}, "zapatas": {}, "giros": {}}
    for k, f in cs.items():
        R = pickle.load(open(f"res2d/{f}.pkl", "rb")); b = R["bil"]
        r["pushover"][k] = dict(T1=float(R["T"][0]), Ke=float(b["Ke"]), Vy=float(b["Vy"]), Vmax=float(b["Vmax"]), du=float(b["du"]), mu=float(b["mu"]))
        if k.startswith("Y"):
            R.setdefault("n", R.get("n_niv"))
            r["desempeno"][k] = {}
            for s, fac in DS.SISMOS.items():
                with contextlib.redirect_stdout(io.StringIO()):
                    res = {m: f_(R, fac) for m, f_ in DM.METODOS.items()}
                r["desempeno"][k][s] = {m: dict(droof=float(v["droof"]), nivel=v["nivel_txt"]) for m, v in res.items()}
    for z in V[n]:
        dc = [z["Vu_p"] / z["phiVc_p"]] + [d["Vu"] / d["phiVc"] for d in z["dir"]] + [d["Mu"] / d["phiMn"] for d in z["dir"]]
        r["zapatas"][z["punto"]] = dict(q_serv=z["q_serv"], q_sis=z["q_sis"], estado_sis=z["estado_sis"], FS_desl=z["FS_desl"], DC_grav=max(dc))
    for c in ("X_DE", "X_ME", "Y_DE", "Y_ME"):
        r["giros"][c] = {p: dict(theta=v["theta"], nivel=v["nivel"]) for p, v in G[f"{n}_{c}"].items()}
json.dump(ref, open(os.path.join(AQUI, "referencia_tesis_etapas23.json"), "w"), indent=1)
print("referencia escrita")
