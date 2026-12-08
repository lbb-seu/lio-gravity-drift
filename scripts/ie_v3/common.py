"""IEV3-D1 公共工具：GT 载入、绝对倾角、ie_diag 读取。容器内 /project 运行。"""
import sys, pathlib, json, math
import numpy as np, yaml

sys.path.insert(0, "/project/scripts/blind")
import judge_blind as J  # noqa: E402

ROOT = pathlib.Path("/project")
M = yaml.safe_load(open(ROOT / "configs/blind/matrix.yaml"))
SEQS = {s["seq_id"]: s for s in M["sequences"]}
CALIB = ROOT / "outputs/blind/judge/calib"
DIAG = ROOT / "outputs/ie_v3/diag"
BLIND7 = ["Boreas_freeway", "Boreas_skyway", "CountryRoad1", "ForestRoad1", "Highway1", "InnerCity1", "Suburb1"]
FORBID = ("HighwayTunnel2", "boreas-2024-12-04-14-28")
DPH = 180 / math.pi * 3600
D2R = math.pi / 180
_gt_cache = {}


def gt_of(sid):
    assert sid in BLIND7, sid
    if sid not in _gt_cache:
        s = SEQS[sid]
        assert not any(f in s["seq"] for f in FORBID)
        ds = M["datasets"][s["dataset"]]
        ext = J.resolve_extrinsic_for_sequence(s, ds, CALIB)
        _gt_cache[sid] = J.load_gt_cache_generic(s, ds, ext)
    return _gt_cache[sid]


def run_dir(sid, mode, rep=1, root=None):
    return (root or ROOT / "outputs/blind") / sid / mode / f"rep{rep}"


def iev2_mode(sid):
    return "IEV2_cold" if sid == "Suburb1" else "IEV2"


def load_diag(rd):
    return np.genfromtxt(rd / "ie_diag.csv", delimiter=",", names=True)


def abs_tilt(rd, gt, use_cal=True):
    """绝对倾角误差（°）：估计体轴上的世界 up 与 GT 的夹角；IE 世界系本身重力对齐。
    返回 (t_abs[s], tilt_abs_deg, tilt_t0aligned_deg, idx_est, idx_gt)。"""
    tum = np.loadtxt(rd / "trajectory.tum")
    R_est = J.quat_xyzw_to_R(tum[:, 4:8])
    ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
    R_e = R_est[ie]
    dR = gt["dR_cal"] if use_cal else None
    if dR is not None:
        R_e = np.einsum("nij,jk->nik", R_e, dR)
    t_st, g_st = J.extract_grav_traj(rd)
    if g_st is not None:
        g0 = g_st[0]; up = -g0 if g0[2] < 0 else g0
        Rl = J.align_vec_to_z(up / np.linalg.norm(up))
    else:
        Rl = np.eye(3)
    R_e_lvl = np.einsum("ij,njk->nik", Rl, R_e)
    R_g = gt["R_lvl"][ig]
    R_al = np.einsum("ij,njk->nik", R_g[0] @ R_e_lvl[0].T, R_e_lvl)
    ang = lambda A: np.degrees(np.arccos(np.clip(np.sum(R_g[:, 2, :] * A[:, 2, :], 1), -1, 1)))
    return tum[ie, 0], ang(R_e_lvl), ang(R_al), ie, ig


def tilt_vec_err(rd, gt):
    """二维倾角误差向量（世界水平面，rad）：e = up_est_in_world - up_gt_in_world 的小角近似。"""
    tum = np.loadtxt(rd / "trajectory.tum")
    R_est = J.quat_xyzw_to_R(tum[:, 4:8])
    ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
    R_e = R_est[ie]
    if gt["dR_cal"] is not None:
        R_e = np.einsum("nij,jk->nik", R_e, gt["dR_cal"])
    R_g = gt["R_lvl"][ig]
    # GT 体 z 轴在估计世界系中的方向，横向分量即倾角误差（rad）
    u = np.einsum("nij,njk,k->ni", R_e, np.transpose(R_g, (0, 2, 1)), np.array([0, 0, 1.0]))
    return tum[ie, 0], u[:, :2]


def write_json(name, obj):
    p = DIAG / name
    p.write_text(json.dumps(obj, indent=1, ensure_ascii=False, default=float))
    return p
