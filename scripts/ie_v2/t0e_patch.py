p = "scripts/ie_v2/t0e_init_ablation.py"
s = open(p).read()


def rep(old, new):
    global s
    assert s.count(old) == 1, old[:60]
    s = s.replace(old, new, 1)


rep('''    q_theta_zero_until_s: float = -1.0,
) -> Dict[str, object]:''', '''    q_theta_zero_until_s: float = -1.0,
    warm_bg=None,
    warm_sigma_dph: float = 15.0,
) -> Dict[str, object]:''')

rep('''    assert config in {"N0", "N1", "N2", "N3"}
    use_narrow = config in {"N1", "N2", "N3"}
    use_wE = config in {"N2", "N3"}
    use_static_init = config == "N3"''', '''    assert config in {"N0", "N1", "N2", "N3", "S0", "S1", "S2", "S3"}
    use_narrow = config in {"N1", "N2", "N3", "S2", "S3"}
    use_wE = config in {"N2", "N3", "S1", "S3"}
    use_static_init = config in {"N3", "S0", "S1", "S2", "S3"}''')

rep('''    P = 0.5 * (P + P.T)

    # Projection matrix Pi''', '''    P = 0.5 * (P + P.T)
    if warm_bg is not None and config.startswith("S"):
        bg = np.array(warm_bg, dtype=np.float64).copy()
        oth = [i for i in range(dim) if i not in (3, 4, 5)]
        P[np.ix_([3, 4, 5], oth)] = 0.0
        P[np.ix_(oth, [3, 4, 5])] = 0.0
        P[3:6, 3:6] = ((warm_sigma_dph / DPH) ** 2) * np.eye(3)
        P = 0.5 * (P + P.T)

    # Projection matrix Pi''')

rep('''            if use_static_init and static_confirmed and (not static_locked_off) and static_gyr_count > 0:
                w_mean = static_gyr_sum / float(static_gyr_count)''', '''            if use_static_init and (not use_wE) and static_confirmed and (not static_locked_off) and static_gyr_count > 0:
                t_stat = max(1.0, static_T_dur)
                bg = static_gyr_sum / float(static_gyr_count)
                p_eta = P22_INF_CARE + GYR_COV / t_stat
                oth = [i for i in range(dim) if i not in (3, 4, 5)]
                P[np.ix_([3, 4, 5], oth)] = 0.0
                P[np.ix_(oth, [3, 4, 5])] = 0.0
                P[3:6, 3:6] = p_eta * np.eye(3)
                P = 0.5 * (P + P.T)
            if use_static_init and use_wE and static_confirmed and (not static_locked_off) and static_gyr_count > 0:
                w_mean = static_gyr_sum / float(static_gyr_count)''')

open(p, "w").write(s)
print("patched")
