"""Count tilt excursions and how much horizontal error accrues inside them (read-only diagnosis).
Usage: python3 excursions.py <seq_dir> <base_run> <vag_run>"""
import sys, pathlib
import numpy as np
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R, align_yaw_xyz

seq = pathlib.Path(sys.argv[1])
gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(seq)
for name, rd in (("base", sys.argv[2]), ("vag", sys.argv[3])):
    rd = pathlib.Path(rd)
    tum = np.loadtxt(rd / "trajectory.tum")
    ie, ig = associate(tum[:, 0], gt_t, 0.06)
    pe, Re, pg = tum[ie, 1:4], quat_xyzw_to_R(tum[ie, 4:8]), p_lvl[ig]
    # tilt error that does not depend on alignment: angle between est and GT body-frame gravity directions,
    # using each trajectory's own world vertical (est world z = its initial gravity frame is not leveled; use relative
    # attitude change instead: tilt of R_e[0]^T R_e[k] vs R_g[0]^T R_g[k] applied to the GT up vector)
    Rg = R_lvl[ig]
    up0 = Rg[0].T @ np.array([0, 0, 1.0])            # GT up in body frame at start
    ue = np.einsum("nji,j->ni", np.einsum("ij,njk->nik", Re[0].T, Re).transpose(0, 1, 2), up0)  # placeholder
    Rrel_e = np.einsum("ji,njk->nik", Re[0], Re)
    Rrel_g = np.einsum("ji,njk->nik", Rg[0], Rg)
    # est up in its own body frame assuming initial tilt equals GT's (tilt_drift definition)
    ue = np.einsum("nji,j->ni", Rrel_e, up0)
    ug = np.einsum("nji,j->ni", Rrel_g, up0)
    tilt = np.degrees(np.arccos(np.clip(np.sum(ue * ug, 1), -1, 1)))
    # horizontal error growth per frame under 4-DoF alignment
    try:
        Ra, ta, _ = align_yaw_xyz(pe, pg)
        pe2 = (Ra @ pe.T).T + ta
    except Exception:
        pe2 = pe
    eh = np.linalg.norm((pe2 - pg)[:, :2], axis=1)
    t = gt_t[ig] - gt_t[ig][0]
    exc = tilt > 3.0
    # contiguous excursions
    edges = np.flatnonzero(np.diff(np.r_[0, exc.astype(int), 0]))
    segs = list(zip(edges[::2], edges[1::2]))
    print(f"== {name} {rd.name}: frames {len(t)}, tilt_drift p50/p95/max {np.percentile(tilt,50):.2f}/{np.percentile(tilt,95):.2f}/{tilt.max():.2f} deg, "
          f"time with tilt>3deg {exc.mean()*100:.1f}%, excursions {len(segs)}, 4DoF XY rmse {np.sqrt(np.mean(eh**2)):.2f}")
    for s, e in segs[:12]:
        print(f"   t {t[s]:7.1f}-{t[e-1]:7.1f}s  max tilt {tilt[s:e].max():5.1f}  XY err {eh[max(s-1,0)]:7.2f} -> {eh[min(e+20,len(eh)-1)]:7.2f}")
