import pickle, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
J = json.load(open("res2d_hib/asce41_comparacion.json"))
COL = {"fibras": "#2a78d6", "hibrido": "#1baf7a", "rotulas": "#eda100"}
LAB = {"fibras": "Fibras (vigas y columnas)", "hibrido": "Híbrido: columnas de fibras + vigas con rótulas ASCE 41", "rotulas": "Rótulas ASCE 41 en todo"}
fig, ax = plt.subplots(2, 2, figsize=(12, 8.2), sharey="row")
for j, d in enumerate(("Y", "X")):
    for i, (c, tit) in enumerate((("C3", "3 niveles, base rígida"), ("C4", "3 niveles, con ISE"))):
        a = ax[j, i]
        for mod, carp in (("fibras", "res2d"), ("hibrido", "res2d_hib"), ("rotulas", "res2d_rot")):
            R = pickle.load(open(f"{carp}/{c}_{d}.pkl", "rb")); cv = np.asarray(R["curva"]); iu = R["iu"]
            a.plot(cv[:iu + 1, 0] * 100, cv[:iu + 1, 1], color=COL[mod], lw=2, label=LAB[mod])
            a.plot(cv[iu, 0] * 100, cv[iu, 1], "x", color=COL[mod], ms=8, mew=2)
            e = J[f"{mod}|{c}|{d}"]["DE"]
            if e.get("ok"):
                v = np.interp(e["dt"], cv[:, 0], cv[:, 1]); a.plot(e["dt"] * 100, v, "o", color=COL[mod], ms=7, mec="k", mew=0.7)
        a.set_title(f"({'abcd'[2*j+i]}) {tit}, dirección {d}", fontsize=10, loc="left"); a.grid(alpha=0.3)
        a.set_xlabel("desplazamiento de techo (cm)"); a.set_xlim(0, 30)
        if i == 0: a.set_ylabel("cortante basal (tf)")
ax[0, 0].legend(fontsize=8, loc="lower right")
fig.suptitle("Curvas de capacidad con tres formulaciones; ● desplazamiento objetivo ASCE 41-23 (sismo de diseño), × estado último", fontsize=10.5)
fig.tight_layout(); fig.savefig("fig_hibrido_asce41.pdf", bbox_inches="tight"); fig.savefig("fig_hibrido_asce41.png", dpi=110, bbox_inches="tight")
