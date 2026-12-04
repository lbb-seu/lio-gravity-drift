#!/usr/bin/env python3
"""Odometry-free audit of the rigid pitch offset between Odyssey ground truth and the Ouster point frame (gate 0, T1).

Three independent checks, none of which uses any LiDAR/LIO odometry:
  ground  : per raw scan, 3D RANSAC ground planes in front/back azimuth sectors and range rings.
            A car drives on the road, so the GT velocity must lie in the LiDAR ground plane:
            delta = -asin(n_W . v_W_hat), n_W = R_gt n_L (avg of front/back sectors cancels beam cone distortion).
            cone  = (alpha_f - alpha_b)/2 per ring separates beam-cone distortion (range independent) from
            vertical road curvature (grows with range). Frames on vertical curves are rejected using GT.
  static  : specific-force direction of m300 (spec: calibrated to Ouster < 0.06 deg) vs refsys at standstill.
  gyro    : rotation-axis hand-eye (Kabsch) between m300 and refsys angular rates during turns -> roll/pitch of R_ref_m300.
Usage:
  gt_pitch_offset.py ground <seq_dir> <out_csv> [--stride 2] [--vmin 3] [--rings 5,12,20,30]
  gt_pitch_offset.py summary <csv> [--boot 2000]
  gt_pitch_offset.py imu <seq_dir>
Sign: delta > 0 means the LiDAR sees the travel direction tilted up relative to the GT body frame.
Dev-set only (ADR-0001). Needs numpy only.
"""
import argparse
import os
import pathlib
import sys
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
from scan_io import load_scan  # noqa: E402  (Odyssey bins and Boreas-RT views)

rng = np.random.default_rng(0)


def load_gt(seq):
    ts = np.loadtxt(f"{seq}/metadata/lidar_timestamps.txt", dtype=np.int64)
    T = np.loadtxt(f"{seq}/refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
    assert len(T) == len(ts), (len(T), len(ts))
    return ts, T[:, :, :3], T[:, :, 3]


def fit_plane(P, thr=0.04, iters=150):
    """RANSAC + PCA refine. Returns (normal with nz>0, inlier ratio, rms) or None."""
    if len(P) < 150:
        return None
    best, bestn = None, 0
    for _ in range(iters):
        a, b, c = P[rng.choice(len(P), 3, replace=False)]
        nrm = np.cross(b - a, c - a)
        L = np.linalg.norm(nrm)
        if L < 1e-9:
            continue
        nrm /= L
        if abs(nrm[2]) < np.cos(np.radians(15)):
            continue
        inl = np.abs((P - a) @ nrm) < thr
        if inl.sum() > bestn:
            bestn, best = inl.sum(), inl
    if best is None or bestn < 100 or bestn / len(P) < 0.5:
        return None
    Q = P[best]
    c = Q.mean(0)
    w, V = np.linalg.eigh((Q - c).T @ (Q - c))
    n = V[:, 0] if V[2, 0] > 0 else -V[:, 0]
    return n, bestn / len(P), np.sqrt(w[0] / len(Q))


def cmd_ground(a):
    seq = a.seq_dir
    ts, R, p = load_gt(seq)
    t = ts * 1e-9
    k = 5  # +-0.5 s central differences
    rings = [float(x) for x in a.rings.split(",")]
    rows = []
    for i in range(2 * k, len(t) - 2 * k, a.stride):
        dt = t[i + k] - t[i - k]
        v_w = (p[i + k] - p[i - k]) / dt
        sp = np.linalg.norm(v_w)
        if sp < a.vmin:
            continue
        vh = v_w / sp
        v_b = R[i].T @ v_w
        a_w = ((p[i + k] - p[i]) / (t[i + k] - t[i]) - (p[i] - p[i - k]) / (t[i] - t[i - k])) / (dt / 2)
        a_lon = a_w @ vh
        Rr = R[i - k].T @ R[i + k]
        yaw_rate = np.degrees(np.arctan2(Rr[1, 0], Rr[0, 0])) / dt
        # vertical curvature of the GT path in its own frame: change of path pitch per metre (rad/m)
        def path_pitch(j):
            v = p[j + k] - p[j - k]
            return np.arctan2(v[2], np.linalg.norm(v[:2]))
        s_len = np.linalg.norm(p[i + k] - p[i - k])
        kappa = (path_pitch(i + k) - path_pitch(i - k)) / max(s_len, 1e-3)
        fpG = np.degrees(np.arctan2(v_b[2], np.linalg.norm(v_b[:2])))
        pc = load_scan(seq, int(ts[i]))[:, :3].astype(np.float64)
        pc = pc[np.isfinite(pc).all(1)]
        hd = v_b[:2] / np.linalg.norm(v_b[:2])
        Rz = np.array([[hd[0], hd[1], 0], [-hd[1], hd[0], 0], [0, 0, 1]])  # LiDAR -> travel-aligned (about z)
        q = pc @ Rz.T
        az = np.degrees(np.arctan2(q[:, 1], q[:, 0]))
        rr = np.hypot(q[:, 0], q[:, 1])
        low = q[:, 2] < -0.5
        out = [t[i] - t[0], sp, a_lon, yaw_rate, kappa, fpG]
        nsum = np.zeros(3)
        okall = True
        for lo, hi in zip(rings[:-1], rings[1:]):
            for sec, m_az in (("f", np.abs(az) < a.az), ("b", np.abs(np.abs(az) - 180) < a.az)):
                P = q[m_az & low & (rr >= lo) & (rr < hi)]
                if len(P) > 5000:
                    P = P[rng.choice(len(P), 5000, replace=False)]
                r = fit_plane(P)
                if r is None:
                    out += [np.nan, np.nan]
                    okall = False
                    continue
                n_t = r[0]
                out += [np.degrees(np.arctan2(-n_t[0], n_t[2])), r[2]]  # slope along travel (+ = rises ahead)
                nsum += Rz.T @ n_t  # back to LiDAR frame
        if not okall:
            continue
        n_L = nsum / np.linalg.norm(nsum)
        n_W = R[i] @ n_L
        delta = -np.degrees(np.arcsin(n_W @ vh))
        out.append(delta)
        rows.append(out)
    hdr = ["t", "speed", "a_lon", "yaw_rate_dps", "kappa_radpm", "fpG_deg"]
    for lo, hi in zip(rings[:-1], rings[1:]):
        for sec in ("f", "b"):
            hdr += [f"alpha_{sec}_{lo:g}_{hi:g}", f"rms_{sec}_{lo:g}_{hi:g}"]
    hdr.append("delta_deg")
    np.savetxt(a.out_csv, np.array(rows), delimiter=",", header=",".join(hdr), comments="", fmt="%.6f")
    print(f"{os.path.basename(seq.rstrip('/'))}: {len(rows)} frames -> {a.out_csv}")


def block_boot(x, blk, nboot):
    """Mean and 95% CI by block bootstrap over contiguous blocks (blk: block id per sample)."""
    ub = np.unique(blk)
    means = np.array([x[blk == u].mean() for u in ub])
    bs = [rng.choice(means, len(means)).mean() for _ in range(nboot)]
    return means.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5), len(ub)


def cmd_summary(a):
    d = np.genfromtxt(a.csv, delimiter=",", names=True)
    rings = sorted({tuple(n.split("_")[2:4]) for n in d.dtype.names if n.startswith("alpha_f_")}, key=lambda r: float(r[0]))
    rms_ok = np.all([d[f"rms_{s}_{lo}_{hi}"] < 0.03 for lo, hi in rings for s in "fb"], axis=0)
    cruise = rms_ok & (np.abs(d["a_lon"]) < 0.25) & (np.abs(d["yaw_rate_dps"]) < 2) & (np.abs(d["kappa_radpm"]) < 5e-4)
    print(f"== {a.csv}: frames {len(d)}, good-fit {rms_ok.sum()}, cruise+low-curvature {cruise.sum()}")
    for lab, m in (("good-fit", rms_ok), ("cruise", cruise)):
        if m.sum() < 5:
            print(f" [{lab}] too few frames")
            continue
        x = d["delta_deg"][m]
        mu, lo, hi, nb = block_boot(x, np.floor(d["t"][m] / 10), a.boot)
        print(f" [{lab}] delta = {mu:+.3f} deg  95% CI [{lo:+.3f}, {hi:+.3f}]  (median {np.median(x):+.3f}, n {m.sum()}, 10 s blocks {nb})")
        for r0, r1 in rings:
            af, ab = d[f"alpha_f_{r0}_{r1}"][m], d[f"alpha_b_{r0}_{r1}"][m]
            cone = (af - ab) / 2
            print(f"   ring {r0}-{r1} m: cone (af-ab)/2 median {np.median(cone):+.3f}  | sector mean slope median {np.median((af + ab) / 2):+.3f}")
    m = rms_ok
    X = np.c_[np.ones(m.sum()), d["a_lon"][m], d["speed"][m] ** 2 / 100, d["kappa_radpm"][m] * 1e3]
    c, *_ = np.linalg.lstsq(X, d["delta_deg"][m], rcond=None)
    print(f" regression delta ~ {c[0]:+.3f} {c[1]:+.3f}*a_lon {c[2]:+.3f}*(v^2/100) {c[3]:+.3f}*kappa[mrad/m]  (deg; intercept = offset)")
    idx = np.where(cruise)[0]
    for part in np.array_split(idx, 3):
        if len(part):
            print(f"   t {d['t'][part[0]]:.0f}-{d['t'][part[-1]]:.0f} s: delta median {np.median(d['delta_deg'][part]):+.3f} (n {len(part)})")


def cmd_imu(a):
    seq = a.seq_dir
    ts, R, p = load_gt(seq)
    t = ts * 1e-9
    sp = np.r_[0, np.linalg.norm(np.diff(p, axis=0), axis=1) / np.diff(t)]
    still = np.convolve(sp < 0.02, np.ones(11), "same") == 11
    imu = {n: np.loadtxt(f"{seq}/{n}/imu.txt") for n in ("refsys", "m300")}
    # static specific force direction (deg; pitch_nose_down>0 means +x points below horizon)
    tst = t[still]
    dirs = {}
    for n, A in imu.items():
        ti = A[:, 0] * 1e-9
        j = np.clip(np.searchsorted(tst, ti), 1, max(len(tst) - 1, 1))
        near = np.minimum(np.abs(tst[j] - ti), np.abs(tst[j - 1] - ti)) < 0.06 if len(tst) > 1 else np.zeros(len(ti), bool)
        f = A[near, 14:17].mean(0)
        dirs[n] = f / np.linalg.norm(f)
        print(f" static {n}: samples {near.sum()}, f_dir {np.round(dirs[n], 5)}")
    def pr(u):
        return np.degrees(np.arctan2(-u[0], u[2])), np.degrees(np.arctan2(u[1], u[2]))
    dp = pr(dirs["m300"])[0] - pr(dirs["refsys"])[0]
    dr = pr(dirs["m300"])[1] - pr(dirs["refsys"])[1]
    print(f" static m300 - refsys: d(atan2(-fx,fz)) {dp:+.3f} deg, d(roll) {dr:+.3f} deg  (static GT frames {still.sum()})")
    # gyro rotation-axis hand-eye: w_ref = R w_m300 during turns
    A, B = imu["refsys"], imu["m300"]
    tb = B[:, 0] * 1e-9
    w_m = np.stack([np.interp(A[:, 0] * 1e-9, tb, B[:, c]) for c in (8, 9, 10)], 1)
    w_r = A[:, 8:11]
    # 0.5 s moving average to suppress noise/vibration and small time offsets
    ker = np.ones(100) / 100
    sm = lambda W: np.stack([np.convolve(W[:, c], ker, "same") for c in range(3)], 1)
    w_r, w_m = sm(w_r), sm(w_m)
    turn = np.linalg.norm(w_r, axis=1) > np.radians(3)
    H = w_m[turn].T @ w_r[turn]
    U, S, Vt = np.linalg.svd(H)
    Rk = Vt.T @ np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))]) @ U.T  # w_r ~ Rk w_m
    ez = Rk @ np.array([0, 0, 1.0])  # m300 z axis expressed in refsys
    print(f" gyro hand-eye (turn samples {turn.sum()}): m300 z-axis in refsys frame tilt about y {np.degrees(np.arctan2(ez[0], ez[2])):+.3f} deg, about x {np.degrees(np.arctan2(-ez[1], ez[2])):+.3f} deg")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("ground")
    g.add_argument("seq_dir"); g.add_argument("out_csv")
    g.add_argument("--stride", type=int, default=2); g.add_argument("--vmin", type=float, default=3.0)
    g.add_argument("--rings", default="5,12,20,30"); g.add_argument("--az", type=float, default=20.0)
    s = sub.add_parser("summary"); s.add_argument("csv"); s.add_argument("--boot", type=int, default=2000)
    m = sub.add_parser("imu"); m.add_argument("seq_dir")
    a = ap.parse_args()
    {"ground": cmd_ground, "summary": cmd_summary, "imu": cmd_imu}[a.cmd](a)


if __name__ == "__main__":
    main()
