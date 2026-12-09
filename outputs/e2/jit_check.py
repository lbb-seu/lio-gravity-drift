import csv, numpy as np
for s in ("Beltway1", "ParkingGarage1"):
    print(s)
    for name, f, cx, cy in (("Neon", "/project/outputs/e2/%s/gt_jitter/gt_jitter.csv" % s, "diff_roll_rad", "diff_pitch_rad"),
                            ("Hydrogen", "/project/outputs/e2/%s/gt_jitter_hydrogen.csv" % s, "r_x", "r_y")):
        try: J = list(csv.DictReader(open(f)))
        except FileNotFoundError: print("  ", name, "missing"); continue
        ok = [r for r in J if not (436 <= int(r["frame_idx"]) <= 442 or 483 <= int(r["frame_idx"]) <= 489)]
        x = np.array([float(r[cx]) for r in ok]); y = np.array([float(r[cy]) for r in ok]); m = np.isfinite(x) & np.isfinite(y)
        sd = lambda v: np.degrees(np.sqrt(np.var(v) / 2)); rb = lambda v: np.degrees(1.4826 * np.median(np.abs(v - np.median(v))) / np.sqrt(2))
        print("   %-8s n=%d sigma_GT_upper roll %.5f pitch %.5f deg | robust %.5f / %.5f" % (name, m.sum(), sd(x[m]), sd(y[m]), rb(x[m]), rb(y[m])))
