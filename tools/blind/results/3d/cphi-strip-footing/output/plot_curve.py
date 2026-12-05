import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
q=[0,10,100,160,190,205,213.1]; s=[0,2.25,17.43,34.46,45.50,52.36,56.94]
fig,ax=plt.subplots(figsize=(6,4))
ax.plot(s,q,"o-",color="#2a6fb0",label="Tellus3D, h = 0.15 m, staged")
ax.axhline(213.1,ls="--",color="#888",lw=1); ax.text(1,216,"collapse 213.1 kPa",color="#555")
ax.set_xlabel("Settlement under footing centre (mm)"); ax.set_ylabel("Footing pressure q (kPa)")
ax.set_ylim(0,240); ax.grid(alpha=.3); ax.legend(loc="lower right")
fig.tight_layout(); fig.savefig("load_settlement.png",dpi=130)
