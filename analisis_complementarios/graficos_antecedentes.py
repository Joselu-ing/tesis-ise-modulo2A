import comun
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","font.serif":["TeX Gyre Termes","Times New Roman","DejaVu Serif"],"font.size":9,
  "axes.linewidth":0.6,"axes.edgecolor":"#333333","xtick.major.width":0.6,"ytick.major.width":0.6})
d=[("Cruz y Huaraca (2021)\nHuamanga, Barkan, lineal",0.33,0.33),
   ("Teymur et al. (2026)\n3 niveles, suelo blando",1,12.5),
   ("Garro (2021)\n2 niveles, muros",29,40),
   ("Esta tesis\nmodelo 2D, resortes",29,38),
   ("Esta tesis\nmedio continuo, Y",36,38),
   ("Romero (2024)\nsegún el modelo",2,127),
   ("Caychihua (2025)\nsuelo blando",121,121)]
fig,ax=plt.subplots(figsize=(15/2.54,7.2/2.54))
for i,(lab,a,b) in enumerate(d):
    prop="Esta tesis" in lab; c="#1f3a68" if prop else "#4d4d4d"
    if a==b: ax.plot(a,i,"o",ms=5,color=c,mfc=c if prop else "white",mew=1)
    else: ax.plot([a,b],[i,i],"-",lw=4 if prop else 2.2,color=c,solid_capstyle="butt")
ax.set_yticks(range(len(d))); ax.set_yticklabels([x[0] for x in d],fontsize=8)
ax.set_xscale("symlog",linthresh=1); ax.set_xlim(0,200)
ax.set_xticks([0,1,2,5,10,20,50,100,200]); ax.set_xticklabels(["0","1","2","5","10","20","50","100","200"])
ax.set_xlabel("Alargamiento del periodo por la ISE (%)")
ax.invert_yaxis(); ax.grid(axis="x",color="#cccccc",lw=0.5); ax.set_axisbelow(True)
for s in ("top","right"): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(comun.SAL / "fig_comparacion_antecedentes.pdf")
