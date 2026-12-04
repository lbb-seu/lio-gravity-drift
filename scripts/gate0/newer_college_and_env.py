#!/usr/bin/env python3
"""Audit existing Newer College results (SE3 vs yaw-only Z RMSE & roll/pitch drift) + check disk & MulRan URLs."""
import glob
import json
import math
import pathlib
import subprocess
import urllib.request
import numpy as np

OUT_DIR = pathlib.Path("/workspace/work/paper-gate0/map-scale-and-controls")
OUT_DIR.mkdir(parents=True, exist_ok=True)
NC_GT_DIR = pathlib.Path("/mnt/sata/datasets/newer-college/2021-ouster-os0-128-alphasense/collection 1 - newer college/ground_truth")


def quat_to_rot(q):
    x, y, z, w = q
    n = math.sqrt(x*x + y*y + z*z + w*w)
    x, y, z, w = x/n, y/n, z/n, w/n
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ], dtype=float)


def rot_to_zyx(R):
    sy = max(-1.0, min(1.0, -R[2, 0]))
    pitch = math.asin(sy)
    roll = math.atan2(R[2, 1], R[2, 2]) if abs(math.cos(pitch)) > 1e-9 else math.atan2(-R[1, 2], R[1, 1])
    yaw = math.atan2(R[1, 0], R[0, 0]) if abs(math.cos(pitch)) > 1e-9 else 0.0
    return roll, pitch, yaw


def associate(est_t, gt_t, max_dt=0.05):
    idx = np.searchsorted(gt_t, est_t)
    pairs = []
    for i, t in enumerate(est_t):
        bj, bdt = None, max_dt + 1.0
        for c in (idx[i] - 1, idx[i]):
            if 0 <= c < len(gt_t):
                dt = abs(gt_t[c] - t)
                if dt < bdt:
                    bdt, bj = dt, c
        if bj is not None and bdt <= max_dt:
            pairs.append((bdt, i, bj))
    pairs.sort()
    ui, uj, m = set(), set(), []
    for _, i, j in pairs:
        if i not in ui and j not in uj:
            ui.add(i); uj.add(j); m.append((i, j))
    m.sort()
    return np.array([x[0] for x in m], dtype=int), np.array([x[1] for x in m], dtype=int)


def eval_pair(est, gt):
    ei, gi = associate(est[:, 0], gt[:, 0], 0.05)
    if len(ei) < 10:
        return None
    P = est[ei, 1:4]
    Q = gt[gi, 1:4]
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H2 = Pc[:, :2].T @ Qc[:, :2]
    U, _, Vt = np.linalg.svd(H2)
    R2 = Vt.T @ U.T
    if np.linalg.det(R2) < 0:
        Vt[-1, :] *= -1
        R2 = Vt.T @ U.T
    Py = np.empty_like(P)
    Py[:, :2] = (R2 @ Pc[:, :2].T).T + Q[:, :2].mean(axis=0)
    Py[:, 2] = Pc[:, 2] + Q[:, 2].mean()
    dy = Py - Q
    H3 = Pc.T @ Qc
    U3, _, Vt3 = np.linalg.svd(H3)
    R3 = Vt3.T @ U3.T
    if np.linalg.det(R3) < 0:
        Vt3[-1, :] *= -1
        R3 = Vt3.T @ U3.T
    Ps = (R3 @ Pc.T).T + Q.mean(axis=0)
    ate = np.linalg.norm(Ps - Q, axis=1)
    # Tilt angle of SE3 rotation matrix R3 relative to vertical Z
    se3_tilt_deg = math.degrees(math.acos(max(-1.0, min(1.0, R3[2, 2]))))
    path_m = float(np.sum(np.linalg.norm(np.diff(Q, axis=0), axis=1)))
    return {
        "matched": int(len(ei)),
        "path_m": path_m,
        "se3_ate_m": float(np.sqrt(np.mean(ate**2))),
        "se3_tilt_deg": se3_tilt_deg,
        "yaw_h_rmse_m": float(np.sqrt(np.mean(np.sum(dy[:, :2]**2, axis=1)))),
        "yaw_z_rmse_m": float(np.sqrt(np.mean(dy[:, 2]**2))),
        "z_end_minus_start_err_m": float((P[-1, 2] - P[0, 2]) - (Q[-1, 2] - Q[0, 2])),
    }


def main():
    # Discover any Newer College GT .tum or summary JSONs anywhere under /mnt or /workspace/results
    gt_files = sorted(
        glob.glob("/mnt/**/*ground_truth*/*.tum", recursive=True)
        + glob.glob("/workspace/results/**/ground_truth*/*.tum", recursive=True)
    )
    seq_map = {}
    for gf in gt_files:
        name = pathlib.Path(gf).stem.lower()
        for key in ("quad-easy", "quad-medium", "quad-hard", "stairs"):
            if key in name or key.replace("-", "_") in name:
                seq_map[key] = gf

    results = {"gt_files": seq_map, "newer_college": {}, "existing_summaries": {}}
    for alg in ("fastlio2", "dlio", "bievr-lio", "kiss-icp"):
        alg_dir = pathlib.Path(f"/workspace/results/{alg}")
        if not alg_dir.exists():
            continue
        sum_p = alg_dir / "SUMMARY.json"
        if sum_p.exists():
            try:
                results["existing_summaries"][alg] = json.loads(sum_p.read_text())
            except Exception as e:
                results["existing_summaries"][alg] = {"error": repr(e)}
        results["newer_college"][alg] = {}
        tums = sorted(alg_dir.rglob("trajectory.tum"))
        for seq, gf in seq_map.items():
            matches = [t for t in tums if (seq in str(t).lower() or seq.replace("-", "_") in str(t).lower()) and "smoke" not in str(t).lower()]
            if not matches:
                continue
            gt = np.loadtxt(gf, dtype=float)
            est = np.loadtxt(matches[-1], dtype=float)
            res = eval_pair(est, gt)
            if res:
                res["trajectory"] = str(matches[-1])
                results["newer_college"][alg][seq] = res

    # Disk space
    df_out = subprocess.check_output(["df", "-h", "/mnt/nvme", "/mnt/sata", "/workspace"], text=True)
    results["disk_df"] = df_out

    # Quick MulRan URL check (HEAD only, short timeout)
    mulran_urls = [
        "https://sites.google.com/view/mulran-pr/download",
        "https://rpm.kaist.ac.kr/",
    ]
    url_status = {}
    for u in mulran_urls:
        try:
            req = urllib.request.Request(u, method="HEAD")
            with urllib.request.urlopen(req, timeout=8) as resp:
                url_status[u] = {"status": resp.status}
        except Exception as e:
            url_status[u] = {"error": repr(e)}
    results["mulran_check"] = url_status

    (OUT_DIR / "newer_college_audit.json").write_text(json.dumps(results, indent=2) + "\n")
    print("[newer_college_and_env] DONE", flush=True)


if __name__ == "__main__":
    main()
