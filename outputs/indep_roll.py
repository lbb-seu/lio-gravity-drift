import sys, numpy as np
def welch(x, fs, n):
    h=n//2; w=np.hanning(n); s=[x[i:i+n]-x[i:i+n].mean() for i in range(0,len(x)-n,h)]
    return np.fft.rfftfreq(n,1/fs), np.mean([np.abs(np.fft.rfft(q*w))**2 for q in s],0)
def prom(f,P):
    t=(f>=2.15)&(f<=2.38); b=((f>=1.65)&(f<=1.95))|((f>=2.55)&(f<=2.85))
    return P[t].max()/np.median(P[b]), P[t].min()/np.median(P[b])
seq=sys.argv[1]
imu=np.loadtxt(seq+"/m300/imu.txt", usecols=(0,8,9,15))
mov=np.abs(np.convolve(imu[:,2],np.ones(250)/250,"same"))>-1  # whole seq
for j,name in ((1,"gyr_x"),(2,"gyr_y"),(3,"acc_y")):
    f,P=welch(imu[:,j],250,2048); print(seq.split("/")[-1],name,"prom %.2f"%prom(f,P)[0])
# scan-averaged 10 Hz acc_y
n=len(imu)//25*25; a=imu[:n,3].reshape(-1,25).mean(1); f,P=welch(a,10,256); print("fb_y 10Hz prom %.2f"%prom(f,P)[0])
for rd in sys.argv[2:]:
    Ps=[]
    for r in rd.split(","):
        st=np.genfromtxt(r+"/states.csv",delimiter=",",invalid_raise=False); st=st[np.isfinite(st[:,109])]
        f,P=welch(np.degrees(st[:,107]),10,256); Ps.append(P)
    P=np.mean(Ps,0); pk,dip=prom(f,P); print(rd.split("/")[-2] if "," in rd else rd, "roll drot raw: peak-prom %.2f dip-ratio %.2f"%(pk,dip))
