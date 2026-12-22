from solver2d import *
import time, numpy as np, sys
level=sys.argv[1] if len(sys.argv)>1 else 'fine'
bbar=(len(sys.argv)>2 and sys.argv[2]=='bbar')
prob=load_problem(); m=Model2D(prob,level=level,bbar=bbar)
t0=time.time()
active_fill=[]
m.center_node=int(np.argmin(m.nodes[:,0]**2+m.nodes[:,1]**2)); cn=m.center_node
for idx in range(1,5):
    le=list(np.where((m.kind=='fill')&(m.lift==idx))[0])
    active_fill += le
    for j in range(1,5):
        ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=30,verbose=False,new_fill_elems=le,new_fill_factor=j/4)
        if not ok: print('fail base',idx,j,rn); sys.exit()
        m.commit(info,x)
    for jt in range(4):
        ok,x,info,rn=m.solve_stage(active_fill,8.75/4,False,max_iter=30,verbose=False)
        if not ok: print('fail base consol',idx,jt,rn); sys.exit()
        m.commit(info,x)
print('reached H2 t',round(time.time()-t0,1),'set',-m.u_committed[2*cn+1], flush=True)
for idx in range(5,15):
    le=list(np.where((m.kind=='fill')&(m.lift==idx))[0])
    active_fill += le
    f=0.0; df=0.25
    t1=time.time()
    while f < 1.0-1e-9:
        fnew=min(1.0,f+df)
        ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=30,verbose=False,new_fill_elems=le,new_fill_factor=fnew)
        if ok:
            m.commit(info,x); f=fnew
            setl=-m.u_committed[2*cn+1]
            print(f'  H={0.5*(idx-1)+0.5*f:.3f} lift{idx} f={f:.3f} set={setl:.4f} rn={rn:.1e} t={time.time()-t1:.1f}', flush=True)
            df=min(0.25,df*1.5)
        else:
            print(f'  FAIL attempt lift{idx} f={fnew:.3f} rn={rn:.2e}', flush=True)
            df*=0.5
            if df<0.002:
                print('  GAVE UP at H',0.5*(idx-1)+0.5*f, flush=True); sys.exit()
    # consolidation 2 substeps
    for jt in range(2):
        ok,x,info,rn=m.solve_stage(active_fill,8.75/2,False,max_iter=30,verbose=False)
        if not ok:
            print('FAIL consolidation lift',idx,jt,rn, flush=True); sys.exit()
        m.commit(info,x)
    print(f'  after consol H={0.5*idx:.2f} set={-m.u_committed[2*cn+1]:.4f} t={time.time()-t0:.1f}', flush=True)
