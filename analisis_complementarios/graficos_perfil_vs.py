import comun
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","font.serif":["TeX Gyre Termes","Times New Roman","DejaVu Serif"],"font.size":9,"axes.linewidth":0.6})
z=[0,0.3,0.3,5.9,5.9,12]; v=[173,173,196,196,479,479]
fig,ax=plt.subplots(figsize=(9/2.54,8.5/2.54))
ax.axhspan(0,2.70,color="#e6e6e6",lw=0)
ax.plot(v,z,color="black",lw=1.4)
ax.axhline(2.30,color="#1f3a68",lw=1.0,ls="--")
ax.annotate("Fondo de las zapatas, 2.30 m",xy=(196,2.30),xytext=(260,1.2),fontsize=8,color="#1f3a68",arrowprops=dict(arrowstyle="-",color="#1f3a68",lw=0.6))
ax.text(260,3.6,"Zona gris: profundidad explorada\npor las calicatas (hasta 2.70 m)",fontsize=8,color="#4d4d4d")
ax.text(205,4.6,"196 m/s",fontsize=8); ax.text(205,0.55,"173 m/s (0 a 0.3 m)",fontsize=8,va="center")
ax.text(487,9.0,"479 m/s\n(hasta 30 m)",fontsize=8)
ax.set_ylim(12,0); ax.set_xlim(100,600)
ax.set_xlabel("Velocidad de ondas de corte $V_s$ (m/s)"); ax.set_ylabel("Profundidad (m)")
ax.set_yticks([0,2,4,5.9,8,10,12]); ax.set_yticklabels(["0","2","4","5.9","8","10","12"])
ax.grid(color="#cccccc",lw=0.4); ax.set_axisbelow(True)
for s in ("top","right"): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(comun.SAL / "fig_perfil_vs_masw04.pdf")
