"""Per-scan attitude-update spectrum of a FAST-LIO2/VAG run (states.csv covariance_delta columns 107-109).

Reports, per rotation axis, the share of power in 1.5-3 Hz and the peak frequency, plus mean |drot|,
mean |dp_upd| (posterior minus prior position) and mean effective feature count.
Usage: python3 rot_update_spectrum.py <run_dir> [<run_dir> ...]
"""
import sys
import numpy as np


def load(rd):
    st = np.genfromtxt(rd + "/states.csv", delimiter=",", invalid_raise=False)
    return st[np.isfinite(st[:, 109])]


for rd in sys.argv[1:]:
    st = load(rd)
    dt = np.median(np.diff(st[:, 1]))
    parts = []
    for j in range(3):
        x = np.degrees(st[:, 107 + j])
        x = x - x.mean()
        F = np.abs(np.fft.rfft(x * np.hanning(len(x)))) ** 2
        f = np.fft.rfftfreq(len(x), dt)
        tot, band = f > 0.05, (f >= 1.5) & (f <= 3.0)
        parts.append(f"ax{j} {F[band].sum() / F[tot].sum() * 100:4.1f}% pk {f[tot][np.argmax(F[tot])]:.2f}Hz")
    d = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
    dp = np.linalg.norm(st[:, 35:38] - st[:, 9:12], axis=1)
    print(f"{rd}: {' | '.join(parts)} | mean|drot| {d.mean():.4f} deg max {d.max():.3f} | "
          f"mean|dp_upd| {dp.mean():.4f} m | eff {st[:, 7].mean():.0f}")
