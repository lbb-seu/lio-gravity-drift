import sys, numpy as np
for rd in sys.argv[1:]:
    st = np.genfromtxt(rd + "/states.csv", delimiter=",", invalid_raise=False); st = st[np.isfinite(st[:, 109])]
    dt = np.median(np.diff(st[:, 1])); out = []
    for j in range(3):
        x = np.degrees(st[:, 107 + j]); x = x - x.mean()
        F = np.abs(np.fft.rfft(x * np.hanning(len(x)))) ** 2; f = np.fft.rfftfreq(len(x), dt); tot = f > 0.05
        b = (f >= 1.5) & (f <= 3.0)
        out.append(f"ax{j}: {F[b].sum()/F[tot].sum()*100:4.1f}% pk {f[tot][np.argmax(F[tot])]:.2f}Hz")
    print(rd, " | ".join(out))
