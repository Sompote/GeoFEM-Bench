from solver2d import *
import time, numpy as np, pickle
prob=load_problem(); m=Model2D(prob,level='fine',bbar=False)
m.center_node=int(np.argmin(m.nodes[:,0]**2+m.nodes[:,1]**2)); cn=m.center_node
active_fill=[]
for idx in range(1,11):
    le=list(np.where((m.kind=='fill')&(m.lift==idx))[0]); active_fill+=le
    for j in range(1,5):
        ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=30,verbose=False,new_fill_elems=le,new_fill_factor=j/4)
        assert ok
        m.commit(info,x)
    for jt in range(4):
        ok,x,info,rn=m.solve_stage(active_fill,8.75/4,False,max_iter=30,verbose=False)
        assert ok
        m.commit(info,x)
print('at H5 set',-m.u_committed[2*cn+1])
le=list(np.where((m.kind=='fill')&(m.lift==11))[0]); active_fill+=le
for f in [0.25,0.5,0.75,1.0]:
    ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=30,verbose=False,new_fill_elems=le,new_fill_factor=f)
    print('plastic f',f,ok,rn,-(m.unpack(x)[0][2*cn+1]+m.u_committed[2*cn+1]))
    if ok: m.commit(info,x)
print('H5.5 plastic set',-m.u_committed[2*cn+1])
# try consolidation substeps starting from this committed state
for ndt in [1,2,4,8,16]:
    # clone state arrays
    sig_bak=m.sig_soil.copy(); pc_bak=m.pc_soil.copy(); sigf_bak=m.sig_fill.copy()
    p_bak=m.p_committed.copy(); u_bak=m.u_committed.copy()
    okall=True
    for jt in range(ndt):
        ok,x,info,rn=m.solve_stage(active_fill,8.75/ndt,False,max_iter=30,verbose=False)
        if not ok:
            okall=False; print('ndt',ndt,'fail at substep',jt,'rn',rn); break
        m.commit(info,x)
    print('ndt',ndt,'ok',okall,'final set',-m.u_committed[2*cn+1])
    # restore for next ndt
    m.sig_soil=sig_bak.copy(); m.pc_soil=pc_bak.copy(); m.sig_fill=sigf_bak.copy(); m.p_committed=p_bak.copy(); m.u_committed=u_bak.copy()
