"""Independent check: Welch PSD of per-scan roll/pitch updates, ratio vs C0, list local maxima 0.5-4.8 Hz."""
import sys, numpy as np
def load(rd):
    st = np.genfromtxt(rd + "/states.csv", delimiter=",", invalid_raise=False); st = st[np.isfinite(st[:, 109])]
    return np.degrees(st[:, 107:109]), np.median(np.diff(st[:, 1]))
def welch(x, dt, n=256):
    hop = n // 2; w = np.hanning(n); segs = [x[i:i+n] - x[i:i+n].mean() for i in range(0, len(x) - n, hop)]
    P = np.mean([np.abs(np.fft.rfft(s * w))**2 for s in segs], 0); return np.fft.rfftfreq(n, dt), P
c0, dt = load(sys.argv[1])
for rd in sys.argv[2:]:
    x, _ = load(rd); out = []
    for j, name in ((0, "roll"), (1, "pitch")):
        f, Pc = welch(c0[:, j], dt); _, Pw = welch(x[:, j], dt)
        R = Pw / Pc; m = (f > 0.5) & (f < 4.8); fi, Ri = f[m], R[m]
        loc = [i for i in range(1, len(Ri) - 1) if Ri[i] > Ri[i-1] and Ri[i] > Ri[i+1]]
        top = sorted(loc, key=lambda i: -Ri[i])[:3]
        out.append(name + ": " + ", ".join(f"{fi[i]:.2f}Hz x{Ri[i]:.0f}" for i in top))
    print(rd.split("/")[-1], " | ".join(out))
