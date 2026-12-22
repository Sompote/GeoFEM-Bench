from solver3d import *
import time, pickle, numpy as np
prob=load_problem(); m=Model3D(prob, level='medium')
t0=time.time()
res,failed=m.run(max_lift=8,consolidate=True,verbose=True,nload=2,ntime=1,max_iter=20)
print('TOTAL',time.time()-t0,'failed',failed)
for r in res:
    print(f"{r['stage']:12s} H={r['H']:.1f} set={r['settlement']:.5f} pnorm={float(r['pnorm']):.3g} t={r['time']:.1f}", flush=True)
with open('run3d_medium_h4.pkl','wb') as f:
    pickle.dump(dict(res=res,failed=failed,u=m.u_committed,p=m.p_committed,
                     sig_soil=m.sig_soil,pc_soil=m.pc_soil,sig_fill=m.sig_fill),f)
