"""Post-hoc E1-v2: is the ~2.2 Hz excitation rigid-body vehicle motion or m300-only vibration? Author: Claude.
Rigid motion => same angular rate at both IMUs (m300, refsys RLG) and same specific force up to lever arm => high coherence.
m300 mount vibration => feature only in m300, low coherence."""
import sys, json, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import roll_mode_check as R
def grid(imu, t0, t1, fs):
    n = int((t1 - t0) * fs); idx = np.floor((imu["t_s"] - t0) * fs).astype(int); ok = (idx >= 0) & (idx < n)
    out = {}
    for k in ("gyr", "acc"):
        s = np.zeros((n, 3)); c = np.zeros(n)
        np.add.at(s, idx[ok], imu[k][ok]); np.add.at(c, idx[ok], 1)
        g = s / np.maximum(c, 1)[:, None]; bad = c == 0
        for j in range(3): g[bad, j] = np.interp(np.flatnonzero(bad), np.flatnonzero(~bad), g[~bad, j])
        out[k] = g
    return out
def segs(x, n):
    w = np.hanning(n); return np.array([np.fft.rfft((x[i:i+n] - x[i:i+n].mean()) * w) for i in range(0, len(x) - n + 1, n // 2)])
def spec(x, y, n, fs):
    X, Y = segs(x, n), segs(y, n); f = np.fft.rfftfreq(n, 1 / fs)
    Pxx, Pyy, Pxy = (np.abs(X)**2).mean(0), (np.abs(Y)**2).mean(0), (X.conj() * Y).mean(0)
    return f, Pxx, Pyy, np.abs(Pxy)**2 / (Pxx * Pyy), np.abs(Pxy) / Pxx
TB = (1.9, 2.4); REFB = [(0.5, 1.5), (3.0, 4.0)]
def prom(f, P):
    m = (f >= TB[0]) & (f <= TB[1]); s = ((f >= 1.2) & (f <= 1.7)) | ((f >= 2.6) & (f <= 3.1)); return P[m].max() / np.median(P[s]), f[m][np.argmax(P[m])]
bm = lambda f, a, b: a[(f >= b[0]) & (f <= b[1])].mean()
OUT = {}
for seq in ("Beltway1", "ParkingGarage1"):
    sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
    m3, rf = R.load_imu_txt(sd / "m300/imu.txt"), R.load_imu_txt(sd / "refsys/imu.txt")
    t0, t1 = max(m3["t_s"][0], rf["t_s"][0]) + 1, min(m3["t_s"][-1], rf["t_s"][-1]) - 1
    FS = 100.0; A, B = grid(m3, t0, t1, FS), grid(rf, t0, t1, FS)
    # time offset (gyro norm, high-passed) and rotation m300->refsys (Kabsch on 1 s-smoothed gyro)
    hp = lambda x: x - np.convolve(x, np.ones(101) / 101, "same")
    a, b = hp(np.linalg.norm(A["gyr"], axis=1)), hp(np.linalg.norm(B["gyr"], axis=1))
    lags = np.arange(-20, 21); cc = [np.dot(a[20 + l:len(a) - 20 + l], b[20:len(b) - 20]) for l in lags]; lag = int(lags[np.argmax(cc)])
    A = {k: np.roll(v, -lag, 0) for k, v in A.items()}
    sm = lambda x: np.stack([np.convolve(x[:, j], np.ones(100) / 100, "same") for j in range(3)], 1)
    H = sm(A["gyr"]).T @ sm(B["gyr"]); U, _, Vt = np.linalg.svd(H); Rm = Vt.T @ np.diag([1, 1, np.linalg.det(Vt.T @ U.T)]) @ U.T
    A = {k: v @ Rm.T for k, v in A.items()}
    ang = np.degrees(np.arccos((np.trace(Rm) - 1) / 2))
    res = {"time_lag_ms": lag * 10, "rot_m300_to_refsys_deg": round(float(ang), 2)}
    print(f"{seq}: time lag {lag*10} ms, m300->refsys rotation {ang:.2f} deg")
    for nm, key, j in (("gyr_x(roll rate)", "gyr", 0), ("gyr_y(pitch rate)", "gyr", 1), ("acc_x(long.)", "acc", 0), ("acc_y(lat.)", "acc", 1), ("acc_z", "acc", 2)):
        f, Pm, Pr, C, Hm = spec(A[key][:, j], B[key][:, j], 1024, FS)
        pm, fm = prom(f, Pm); pr, fr = prom(f, Pr)
        row = dict(prom_m300=round(float(pm), 2), pk_m300=round(float(fm), 2), prom_ref=round(float(pr), 2), pk_ref=round(float(fr), 2),
                   coh_band=round(float(bm(f, C, TB)), 2), coh_ref_bands=[round(float(bm(f, C, rb)), 2) for rb in REFB],
                   psd_ratio_m300_over_ref_band=round(float(bm(f, Pm, TB) / bm(f, Pr, TB)), 2))
        res[nm] = row
        print(f"  {nm:18s} prom m300 {pm:.2f}@{fm:.2f} ref {pr:.2f}@{fr:.2f} | coh 2.2Hz {row['coh_band']} (0.5-1.5: {row['coh_ref_bands'][0]}, 3-4: {row['coh_ref_bands'][1]}) | PSD m300/ref {row['psd_ratio_m300_over_ref_band']}")
    # scan-level (10 Hz block mean) specific force, the quantity VAG actually uses
    for nm, j in (("scan f_x", 0), ("scan f_y", 1)):
        a10 = A["acc"][: len(A["acc"]) // 10 * 10, j].reshape(-1, 10).mean(1); b10 = B["acc"][: len(B["acc"]) // 10 * 10, j].reshape(-1, 10).mean(1)
        f, Pm, Pr, C, _ = spec(a10, b10, 256, 10.0); pm, fm = prom(f, Pm); pr, fr = prom(f, Pr)
        res[nm] = dict(prom_m300=round(float(pm), 2), prom_ref=round(float(pr), 2), coh_band=round(float(bm(f, C, TB)), 2), psd_ratio=round(float(bm(f, Pm, TB) / bm(f, Pr, TB)), 2))
        print(f"  {nm:18s} prom m300 {pm:.2f}@{fm:.2f} ref {pr:.2f}@{fr:.2f} | coh 2.2Hz {res[nm]['coh_band']} | PSD m300/ref {res[nm]['psd_ratio']}")
    OUT[seq] = res
json.dump(OUT, open("/project/experiments/e1-v2/src22_imu_numbers.json", "w"), indent=1)
# Lever-arm test: rigid body => a_m300 - a_ref = dw x r + w x (w x r). Fit r by LS on 1-4 Hz band-passed signals.
def bandpass(x, fs, lo, hi):
    X = np.fft.rfft(x, axis=0); f = np.fft.rfftfreq(len(x), 1 / fs); X[(f < lo) | (f > hi)] = 0; return np.fft.irfft(X, len(x), axis=0)
for seq in ("Beltway1", "ParkingGarage1"):
    sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
    m3, rf = R.load_imu_txt(sd / "m300/imu.txt"), R.load_imu_txt(sd / "refsys/imu.txt")
    t0, t1 = max(m3["t_s"][0], rf["t_s"][0]) + 1, min(m3["t_s"][-1], rf["t_s"][-1]) - 1
    FS = 100.0; A, B = grid(m3, t0, t1, FS), grid(rf, t0, t1, FS)
    sm = lambda x: np.stack([np.convolve(x[:, j], np.ones(100) / 100, "same") for j in range(3)], 1)
    H = sm(A["gyr"]).T @ sm(B["gyr"]); U, _, Vt = np.linalg.svd(H); Rm = Vt.T @ np.diag([1, 1, np.linalg.det(Vt.T @ U.T)]) @ U.T
    am = A["acc"] @ Rm.T; w = B["gyr"]; dw = np.gradient(w, 1 / FS, axis=0)
    d = am - B["acc"]
    def M(i):  # rows mapping r -> dw x r + w x (w x r)
        sk = lambda v: np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
        return sk(dw[i]) + sk(w[i]) @ sk(w[i])
    # build band-passed regression: band-pass each column of the design matrix
    cols = []
    for k in range(3):
        e = np.zeros(3); e[k] = 1
        cols.append(np.cross(dw, e) + np.cross(w, np.cross(w, e)))
    Xb = [bandpass(c, FS, 1.5, 3.0) for c in cols]; db = bandpass(d, FS, 1.5, 3.0)
    Xmat = np.stack([x.reshape(-1) for x in Xb], 1); y = db.reshape(-1)
    r, *_ = np.linalg.lstsq(Xmat, y, rcond=None); pred = Xmat @ r
    ev = 1 - np.var(y - pred) / np.var(y)
    ab = bandpass(am, FS, 1.5, 3.0); bb = bandpass(B["acc"], FS, 1.5, 3.0); lev = (Xmat @ r).reshape(-1, 3)
    share = [float(np.var(lev[:, j]) / np.var(ab[:, j])) for j in range(3)]
    print(f"{seq}: lever arm r(m300 - refsys, refsys frame) = {np.round(r, 2)} m, |r| {np.linalg.norm(r):.2f} m; 1.5-3 Hz variance of (a_m300 - a_ref) explained by rigid lever arm: {ev*100:.0f}%; "
          f"lever-arm term share of m300 band variance x/y/z: {np.round(share, 2)}")
    OUT[seq]["lever_arm_fit"] = dict(r_m=np.round(r, 3).tolist(), explained_pct=round(float(ev * 100), 1), lever_share_of_m300_band_var=np.round(share, 3).tolist())
json.dump(OUT, open("/project/experiments/e1-v2/src22_imu_numbers.json", "w"), indent=1)
