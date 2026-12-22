from solver2d import *
import numpy as np, time, pickle
prob=load_problem(); m=Model2D(prob,level='fine',bbar=False)
m.center_node=int(np.argmin(m.nodes[:,0]**2+m.nodes[:,1]**2)); cn=m.center_node
active_fill=[]
for idx in range(1,11):
    le=list(np.where((m.kind=='fill')&(m.lift==idx))[0]); active_fill+=le
    for j in range(1,5):
        ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=30,verbose=False,new_fill_elems=le,new_fill_factor=j/4); m.commit(info,x)
    for jt in range(4):
        ok,x,info,rn=m.solve_stage(active_fill,8.75/4,False,max_iter=30,verbose=False); m.commit(info,x)
le=list(np.where((m.kind=='fill')&(m.lift==11))[0]); active_fill+=le
for f in [0.25,0.5,0.75,0.875,0.9375,0.96875,1.0]:
    ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=30,verbose=False,new_fill_elems=le,new_fill_factor=f)
    print('f',f,'ok',ok,'rn',rn,'set',-(m.u_committed[2*cn+1]+ (m.unpack(x)[0][2*cn+1] if ok else 0)), flush=True)
    if ok: m.commit(info,x)
    else: break
# save full state at committed
state=dict(sig=m.sig_soil.copy(),pc=m.pc_soil.copy(),sigf=m.sig_fill.copy(),p=m.p_committed.copy(),u=m.u_committed.copy())
with open('state_h55.pkl','wb') as fh: pickle.dump(state,fh)
print('committed H',5+(f if ok else 0),'set',-m.u_committed[2*cn+1])
def restore():
    m.sig_soil=state['sig'].copy(); m.pc_soil=state['pc'].copy(); m.sig_fill=state['sigf'].copy()
    m.p_committed=state['p'].copy(); m.u_committed=state['u'].copy()
# test consolidation substeps from committed state
for ndt in [1,4,16]:
    restore(); okall=True
    for jt in range(ndt):
        ok,x,info,rn=m.solve_stage(active_fill,8.75/ndt,False,max_iter=30,verbose=False)
        if not ok: okall=False; print('ndt',ndt,'fail at',jt,'rn',rn); break
        m.commit(info,x)
    print('ndt',ndt,'ok',okall,'set',-m.u_committed[2*cn+1])
# verbose first attempt dt=8.75/16
restore()
ok,x,info,rn=m.solve_stage(active_fill,8.75/16,False,max_iter=12,verbose=True)
print('verbose ok',ok,rn)
