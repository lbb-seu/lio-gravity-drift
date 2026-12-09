import json
for s in ("Beltway1", "ParkingGarage1"):
    R = json.load(open("/project/experiments/e2-common-mode/verdict_%s.json" % s)); print("=====", s)
    print("sigma2_GT_upper", {k: "%.2e" % v for k, v in R["sigma2_GT_upper"].items()})
    print("CTRL_SYN pass", R["CTRL_SYN_pass"], {k: (round(R["CTRL_SYN"][k]["gamma2000"], 2), [round(x, 2) for x in R["CTRL_SYN"][k]["ci"]], R["CTRL_SYN"][k]["n_frames"]) for k in ("roll", "pitch")})
    print("CTRL_POS pass", R["CTRL_POS_pass"], [{k: round(x[k]["rel_err"], 3) for k in ("roll", "pitch")} for x in R["CTRL_POS"]])
    for k in ("roll", "pitch"):
        p = R["primary"][k]
        print(f" {k}: gamma2000 {p['gamma2000']:.1f} CI [{p['ci'][0]:.1f},{p['ci'][1]:.1f}] | no-GT-sub {R['primary_no_gt_subtraction'][k]:.1f} | b {p['b']:.2e} b_diff {p['b_diff']:.2e} a {p['a']:.2e} a_rob {p['a_robust']:.2e} | N_eff {p['N_eff']} medN {p['median_N']:.0f} n {p['n_frames']} | A2 {p['A2_gammaN_top_minus_bottom']:.1f} {p['A2_ci']}")
        print("   ladder b:", {v: ("%.1e" % d["b"], "rob %.1e" % d["b_robust"]) for v, d in R["partitions"][k].items() if v in ("RAND_half", "COMB", "COMB_OE", "COMB2", "COMB2_OE", "SPLIT_LR", "SPLIT_NF", "SPLIT_TB")})
        print("   split:", {v: (round(d["gamma_split"], 2), [round(x, 2) for x in d["ci"]]) for v, d in R["A5_split"][k].items()}, "| A4 uncorr/corr", round(R["A4_b_uncorr_over_corr"][k], 2))
