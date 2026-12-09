import numpy as np, sys
def q2R(q):
    x,y,z,w=q.T; return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],-1),np.stack([2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],-1),np.stack([2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],-1)],1)
def load(rd):
    st=np.genfromtxt(rd+"/states.csv",delimiter=",",invalid_raise=False); return st[np.isfinite(st[:,109])]
# C0: Ppre/Ppost rot diag (pre 61+3.. ; post 84+3..)
for seq in ("Beltway1","ParkingGarage1"):
    for r in (1,2,3):
        st=load(f"step1/C0_base/{seq}/rep{r}")
        pre=st[:,61+3:61+6]; post=st[:,84+3:84+6]
        print(seq,r,"Ppost/Ppre rot med",np.round(np.median(post/pre,0),4),"Ppre rot med deg",np.round(np.degrees(np.sqrt(np.median(pre,0))),4))
# W5_reg: residual regression
rd="e1-v2/W5_reg"; st=load(rd); dg=np.loadtxt(rd+"/vag_diag.csv",delimiter=",")
t=st[:,1]; idx=np.searchsorted(dg[:,0],t); ok=(idx<len(dg))&(np.abs(dg[np.minimum(idx,len(dg)-1),0]-t)<1e-6); st=st[ok]; dg=dg[idx[ok]]
Rpre=q2R(st[:,12:16]); g0=dg[:,0]*0
print("gate mean",dg[dg[:,1]==1,2].mean().round(3), "median", np.median(dg[dg[:,1]==1,2]).round(3))
