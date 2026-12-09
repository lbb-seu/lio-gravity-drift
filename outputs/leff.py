import sys, numpy as np
def q2R(q):
    x,y,z,w=q.T; return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],-1),np.stack([2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],-1),np.stack([2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],-1)],1)
for rd in sys.argv[1:]:
    st=np.genfromtxt(rd+"/states.csv",delimiter=",",invalid_raise=False); st=st[np.isfinite(st[:,109])]
    R=q2R(st[:,38:42]); dpw=st[:,35:38]-st[:,9:12]; dpb=np.einsum("nji,nj->ni",R,dpw)
    dr=st[:,107:110]
    # is covariance_delta the rotation update? compare with quaternion difference
    Rpre=q2R(st[:,12:16]); dR=np.einsum("nji,njk->nik",Rpre,R)
    rv=np.stack([dR[:,2,1]-dR[:,1,2],dR[:,0,2]-dR[:,2,0],dR[:,1,0]-dR[:,0,1]],-1)/2
    c=[np.corrcoef(rv[:,i],dr[:,i])[0,1] for i in range(3)]
    s=[np.polyfit(dr[:,i],rv[:,i],1)[0] for i in range(3)]
    out=[]
    for a,b in ((1,0),(0,1)):  # dp_by vs drot_x (roll), dp_bx vs drot_y (pitch)
        k=np.polyfit(rv[:,a if False else b],dpb[:,a],1)[0]; r=np.corrcoef(rv[:,b],dpb[:,a])[0,1]
        out.append(f"dp_b{'xy'[a]}/drot_{'xy'[b]}={k:+.2f}m r={r:+.2f}")
    print(rd.split('/')[-3:], "cov_delta~drot corr", np.round(c,3), "slope", np.round(s,3), "|", " ".join(out), "mean|drot| deg", np.degrees(np.abs(rv[:,:2])).mean(0).round(4), "T", np.median(np.diff(st[:,1])).round(4))
