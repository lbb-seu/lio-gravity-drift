import json
import sys

import numpy as np

sys.path.insert(0, "scripts/ie_v2")
import t0e_init_ablation as M  # noqa: E402

OUT = "outputs/ie_v2/t0e/t0e_results.json"
CAL = {"ParkingGarage1": 0.4528 / 0.4658, "Beltway1": 0.3313 / 0.3323}
TH = {"ParkingGarage1": 0.3412, "Beltway1": 0.3921}

res = {}
for seq, t_cut in [("ParkingGarage1", 5.0), ("Beltway1", 0.0)]:
    b = M.load_sequence_bundle(seq, src_tag="IE2")
    el = np.asarray(b["d_diag"]["elapsed_s"])
    warm = None
    if seq == "ParkingGarage1":
        g = [c[3] for c, e in zip(b["chunks"], el) if 111.0 <= e <= 118.0 and len(c[3]) > 0]
        warm = np.concatenate(g).mean(axis=0)
        res["pg1_warm_bg_dph"] = (warm * M.DPH).round(3).tolist()
    res[seq] = {}
    for cfg in ["N0", "S0", "S1", "S2", "S3"]:
        out = M.run_offline_ekf(b["d_diag"], b["R_M_seq"], b["t_M_seq"], b["chunks"], cfg,
                                sigma_lidar_deg=0.015, warm_bg=warm)
        ev = M.evaluate_run(seq, cfg, out, b["d_diag"], b["R_M_seq"], b["t_M_seq"], b["gt"], b["rlg"],
                            b["R_rlg_exact"], b["w_E_gtW"], b["b_sens_true_dph"], t_cut_s=t_cut)
        bg = ev.get("bg_err_eff_t7", {})
        segs = ev.get("seg_details") or []
        r = {
            "rpe": ev["rpe_100m_m"],
            "cal_rpe": round(ev["rpe_100m_m"] * CAL[seq], 4),
            "z": ev["z_rmse_m"],
            "tilt_p90": ev.get("tilt_rlg_exact_mov_p90_deg"),
            "bg_p90": bg.get("p90_dph"),
            "bg_max": bg.get("max_dph"),
            "seg2_bend": segs[2]["bend_z_m"] if len(segs) > 2 else None,
        }
        if seq == "ParkingGarage1":
            r["pass"] = bool(r["cal_rpe"] <= TH[seq] and abs(r["seg2_bend"]) <= 0.20 and r["bg_max"] < 150)
        else:
            r["pass"] = bool(r["cal_rpe"] <= TH[seq] and r["tilt_p90"] <= 0.25)
        res[seq][cfg] = r
        print(seq, cfg, r, flush=True)

json.dump(res, open(OUT, "w"), indent=1)
