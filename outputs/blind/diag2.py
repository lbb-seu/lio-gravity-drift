import sys, pathlib, numpy as np, yaml, csv
sys.path.insert(0, "scripts/blind")
import judge_blind as J
M = yaml.safe_load(open("configs/blind/matrix.yaml"))
seqs = {s["seq_id"]: s for s in M["sequences"]}
sid, t_list = sys.argv[1], [float(x) for x in sys.argv[2].split(",")]
s = seqs[sid]; ds = M["datasets"][s["dataset"]]
gt = J.load_gt_cache_generic(s, ds, J.resolve_extrinsic_for_sequence(s, ds, pathlib.Path("outputs/blind/judge/calib")))
print(sid, "gt_cal", gt["gt_cal"])
for mode in ["C0", "IEV2"]:
    rd = pathlib.Path(f"outputs/blind/{sid}/{mode}/rep1")
    tum = np.loadtxt(rd / "trajectory.tum")
    R_est = J.quat_xyzw_to_R(tum[:, 4:8])
    ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
    R_e = R_est[ie]; dR = gt["dR_cal"]
    if dR is not None: R_e = np.einsum("nij,jk->nik", R_e, dR)
    t_st, g_st = J.extract_grav_traj(rd)
    g0 = g_st[0]; up = -g0 if g0[2] < 0 else g0
    Rl = J.align_vec_to_z(up / np.linalg.norm(up))
    R_e_lvl = np.einsum("ij,njk->nik", Rl, R_e)
    R_g = gt["R_lvl"][ig]
    R_al = np.einsum("ij,njk->nik", R_g[0] @ R_e_lvl[0].T, R_e_lvl)
    ang = lambda A: np.degrees(np.arccos(np.clip(np.sum(R_g[:, 2, :] * A[:, 2, :], 1), -1, 1)))
    t_al, t_abs = ang(R_al), ang(R_e_lvl)
    tr = gt["gt_t"][ig] - gt["t0"]
    th = None
    if (rd / "ie_diag.csv").exists():
        D = np.genfromtxt(rd / "ie_diag.csv", delimiter=",", names=True)
        th = (D["t_end"] - gt["t0"], np.degrees(np.hypot(D["theta_x"], D["theta_y"])), D["ready"])
    row = []
    for t in t_list:
        k = np.argmin(abs(tr - t))
        x = f"{t:.0f}s:al{t_al[k]:.2f}/abs{t_abs[k]:.2f}"
        if th is not None:
            j = np.argmin(abs(th[0] - t)); x += f"/Θ{th[1][j]:.2f}"
        row.append(x)
    print(mode, "  ".join(row))
