import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
cu=40
rough=[(0.019,4.0,'converged'),(0.032,5.0,'converged'),(0.058,5.8,'converged'),(0.071,6.01,'limit'),(0.077,6.125,'limit'),(0.083,6.5,'limit'),(0.065,6.125,'limit fine')]
flex=[(0.0434,5.16,'limit'),(0.044,5.21,'limit'),(0.0337,4.85,'limit'),(0.0363,4.86,'limit fine'),(0.0369,4.875,'limit fine')]
fig,ax=plt.subplots(figsize=(6.4,4.2))
for d,lab,c,m in [(rough,'rigid rough disc','#1f5fa8','o'),(flex,'smooth uniform pressure (flexible)','#c8642a','s')]:
    ax.scatter([a*1000 for a,b,_ in d],[b*cu for a,b,_ in d],c=c,marker=m,label=lab)
ax.axhline(245,color='#1f5fa8',ls='--',lw=1); ax.axhline(220,color='#555',ls=':',lw=1); ax.axhline(195,color='#c8642a',ls='--',lw=1)
ax.text(2,247,'q_ult rough = 245 kPa',fontsize=8); ax.text(2,222,'q_ult smooth (estimate) = 220 kPa',fontsize=8); ax.text(2,197,'flexible smooth = 195 kPa',fontsize=8)
ax.set_xlabel('settlement of footing centre at end of stage [mm]'); ax.set_ylabel('average bearing pressure [kPa]')
ax.set_xlim(0,100); ax.set_ylim(140,270); ax.legend(loc='lower right',fontsize=8,frameon=False); ax.grid(alpha=.3)
plt.tight_layout(); plt.savefig('load_settlement.png',dpi=150)
