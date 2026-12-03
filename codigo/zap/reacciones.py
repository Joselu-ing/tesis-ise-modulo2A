# Reacciones por zapata del modelo 3D validado (OpenSees): gravedad (CM, CV, CV AZOTEA) y sismo espectral E.030-2026
import sys, json, math, runpy, numpy as np, openseespy.opensees as ops
sys.path.insert(0, "../run_s2")
import e030_ops as E
g = 9.80665
P = dict(Z=0.25, U=1.5, S=1.30, TP=0.60, TL=2.00, R=4.5, ecc=0.05, ortogonal=0.30, amort=0.05, Vmin=0.90)

def cargar(n, dejar=None):
    ns = runpy.run_path(f"../run_s2/Modulo2A_{n}N_autonomo.py", run_name="modelo")
    for k in range(1, 50):
        if dejar is not None and k == dejar: continue
        try: ops.remove("loadPattern", k)
        except Exception: pass
    return ns

def apoyos(ns):
    return {p: ns["NUDO"][(p, "Base")] for (p, piso) in ns["NUDO"] if piso == "Base"}

def reac(nodos):
    ops.reactions(); return {p: np.array(ops.nodeReaction(nd)[:5]) for p, nd in nodos.items()}   # Fx Fy Fz Mx My

out = {}
for n in (2, 3):
    R = {}
    for k, lc in enumerate(("CM", "CV", "CV AZOTEA"), 1):
        ns = cargar(n, dejar=k); A = apoyos(ns)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
        ops.test("NormDispIncr", 1e-10, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0)
        ops.analysis("Static"); ops.analyze(1)
        R[lc] = {p: v.tolist() for p, v in reac(A).items()}; ops.wipe()
    # sismo: modelo sin cargas, modal, reacciones por modo
    M = E.cargar_modelo(f"../run_s2/Modulo2A_{n}N_autonomo.py", f"{n}N"); ns = M["ns"]; A = apoyos(ns)
    E.modal(M); nm = len(M["T"])
    def resolver_reac(cargas):
        ops.timeSeries("Constant", 777); ops.pattern("Plain", 777, 777)
        for nd, (fx, fy, mz) in cargas.items(): ops.load(nd, fx, fy, 0, 0, 0, mz)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
        ops.test("NormDispIncr", 1e-12, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0)
        ops.analysis("Static"); ops.analyze(1); r = reac(A)
        ops.remove("loadPattern", 777); ops.wipeAnalysis(); ops.setTime(0.0); ops.remove("timeSeries", 777)
        return r
    # reacciones modales unitarias (por unidad de Γ·Sa)
    Rm = []
    for j in range(nm):
        F = M["Mv"] * M["phi"][:, j]
        Rm.append(resolver_reac({m: (F[3 * i], F[3 * i + 1], F[3 * i + 2]) for i, m in enumerate(M["maestros"])}))
    pts = sorted(A, key=lambda s: int(s))
    SIS = {}
    for d, D in ((0, "X"), (1, "Y")):
        tot = {p: np.zeros(5) for p in pts}; Vb = 0.0
        for dc, fac in [(d, 1.0), (1 - d, P["ortogonal"])]:
            sa = np.array([E.Sa(T, P) for T in M["T"]]) * fac; amp = M["Gamma"][:, dc] * sa
            for p in pts:
                Rp = np.array([Rm[j][p] * amp[j] for j in range(nm)])          # nm x 5
                tot[p] += E.cqc(Rp, M["w"], P["amort"]) ** 2
            if dc == d:
                Vm = np.array([sum(Rm[j][p][d] for p in pts) * amp[j] for j in range(nm)])
                Vb = float(E.cqc(Vm, M["w"], P["amort"]))
        tot = {p: np.sqrt(v) for p, v in tot.items()}
        # escala al 90 % del cortante estático (estructura irregular) y torsión accidental (suma en valor absoluto)
        est = E.estatico(M, P, d); Vest = est["V"]; esc = max(1.0, P["Vmin"] * Vest / Vb)
        Fpiso = est["F"] * (Vb / Vest)             # forma estática escalada al cortante dinámico
        L = M["Ly"] if d == 0 else M["Lx"]
        rt = resolver_reac({m: (0, 0, P["ecc"] * L * Fpiso[i]) for i, m in enumerate(M["maestros"])})
        SIS[D] = dict(Vdin=Vb, Vest=Vest, escala=esc, R={p: ((tot[p] + np.abs(rt[p])) * esc).tolist() for p in pts})
    out[f"{n}N"] = dict(grav=R, sismo=SIS)
    print(n, "N:", {D: (round(SIS[D]["Vdin"], 1), round(SIS[D]["Vest"], 1), round(SIS[D]["escala"], 3)) for D in SIS},
          "ΣFz CM/CV/CVaz:", [round(sum(v[2] for v in R[lc].values()), 1) for lc in R])
    ops.wipe()
json.dump(out, open("../zap/reacciones.json", "w"), indent=1)
