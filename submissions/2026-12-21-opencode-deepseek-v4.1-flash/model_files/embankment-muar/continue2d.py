from solver2d import *
import time, numpy as np, sys
level=sys.argv[1] if len(sys.argv)>1 else 'fine'
bbar=(len(sys.argv)>2 and sys.argv[2]=='bbar')
prob=load_problem(); m=Model2D(prob,level=level,bbar=bbar)
t0=time.time()
# run to lift10
active_fill=[]
for idx in range(1,11):
    le=list(np.where((m.kind=='fill')&(m.lift==idx))[0])
    active_fill += le
    for j in range(1,5):
        ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=30,verbose=False,
                                   new_fill_elems=le,new_fill_factor=j/4)
        if not ok:
            print('fail base plastic',idx,j,rn); sys.exit()
        m.commit(info,x)
    for jt in range(4):
        ok,x,info,rn=m.solve_stage(active_fill,8.75/4,False,max_iter=30,verbose=False)
        if not ok:
            print('fail base consol',idx,jt,rn); sys.exit()
        m.commit(info,x)
m.center_node=int(np.argmin(m.nodes[:,0]**2+m.nodes[:,1]**2))
cn=m.center_node
print('reached H5 t',round(time.time()-t0,1),'set',-m.u_committed[2*cn+1])
# continue lift11 with small incremental load fractions
le=list(np.where((m.kind=='fill')&(m.lift==11))[0])
active2=active_fill+le
f=0.0
df=0.1
t1=time.time()
while f < 1.0-1e-9:
    fnew=min(1.0,f+df)
    ok,x,info,rn=m.solve_stage(active2,0.0,True,max_iter=30,verbose=False,
                               new_fill_elems=le,new_fill_factor=fnew)
    if ok:
        m.commit(info,x); f=fnew
        setl=-m.u_committed[2*cn+1]
        print(f'  H={5.0+0.5*f:.3f} f={f:.3f} set={setl:.4f} rn={rn:.2e} t={time.time()-t1:.1f}')
        df=min(0.1,df*1.5)
    else:
        print(f'  FAIL attempt f={fnew:.3f} rn={rn:.2e}, reducing step')
        df*=0.5
        if df<1e-4:
            print('  GAVE UP at f',f); break
