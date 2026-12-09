import sys, pathlib, numpy as np, yaml
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "scripts/blind")
import judge_blind as J
M = yaml.safe_load(open("configs/blind/matrix.yaml"))
seqs = {s["seq_id"]: s for s in M["sequences"]}
SIDS = ["Boreas_freeway", "Boreas_skyway", "Highway1", "CountryRoad1", "Suburb1", "ForestRoad1", "InnerCity1"]
STY = {"C0": ("C0 (FAST-LIO2)", "tab:red", "-"), "IEV2": ("IE-v2", "tab:blue", "-"),
       "IEV2_noTheta": ("IE-v2 noTheta", "tab:orange", "-."), "IEV2_cold": ("IE-v2 cold", "tab:blue", "-")}
out = pathlib.Path("outputs/paper/blind_figs"); out.mkdir(parents=True, exist_ok=True)
fig, axs = plt.subplots(2, 4, figsize=(22, 9)); axs = axs.ravel()
for ax, sid in zip(axs, SIDS):
    s = seqs[sid]; ds = M["datasets"][s["dataset"]]
    gt = J.load_gt_cache_generic(s, ds, J.resolve_extrinsic_for_sequence(s, ds, pathlib.Path("outputs/blind/judge/calib")))
    modes = ["C0", "IEV2_cold"] if sid == "Suburb1" else ["C0", "IEV2_noTheta", "IEV2"]
    first = True
    for m in modes:
        rd = pathlib.Path(f"outputs/blind/{sid}/{m}/rep1")
        tum = np.loadtxt(rd / "trajectory.tum")
        ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
        p_e = tum[ie, 1:4]; p_g = gt["p_lvl"][ig]
        t_st, g_st = J.extract_grav_traj(rd)
        up = -g_st[0] if g_st[0][2] < 0 else g_st[0]
        Rl = J.align_vec_to_z(up / np.linalg.norm(up))
        p_e = (Rl @ p_e.T).T
        R, t, _ = J.align_yaw_xyz(p_e, p_g)
        p_a = (R @ p_e.T).T + t
        d = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(p_g, axis=0), axis=1))]) / 1000
        if first:
            ax.plot(d, p_g[:, 2] - p_g[0, 2], "k--", lw=2, label="GT"); first = False
        lab, c, ls = STY[m]
        rmse = np.sqrt(np.mean((p_a[:, 2] - p_g[:, 2]) ** 2))
        ax.plot(d, p_a[:, 2] - p_g[0, 2], color=c, ls=ls, lw=1.4, label=f"{lab} (Z RMSE {rmse:.1f} m)")
    ax.set_title(f"{sid} ({d[-1]:.1f} km)"); ax.set_xlabel("distance (km)"); ax.set_ylabel("relative height (m)")
    ax.grid(alpha=.3); ax.legend(fontsize=8)
    # zoomed inset-friendly: limit y if C0 is extreme
    zg = p_g[:, 2] - p_g[0, 2]
    if sid in ("Boreas_freeway",):
        ax.set_title(f"{sid} ({d[-1]:.1f} km) — full range")
axs[-1].axis("off")
fig.suptitle("Absolute height vs ground truth (4-DoF aligned, rep1)", fontsize=14)
fig.tight_layout(); fig.savefig(out / "fig_height_vs_gt.png", dpi=110)
# zoomed version: y-limits from GT +- margin
for ax in axs[:-1]:
    lines = ax.get_lines(); zg = lines[0].get_ydata()
    span = max(zg.max() - zg.min(), 5); ax.set_ylim(zg.min() - 0.4 * span, zg.max() + 0.4 * span)
fig.suptitle("Absolute height vs ground truth — zoomed to GT range (4-DoF aligned, rep1)", fontsize=14)
fig.savefig(out / "fig_height_vs_gt_zoom.png", dpi=110)
print("ok")
