p = "scripts/ie_v2/t0e_init_ablation.py"
s = open(p).read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (old[:70], s.count(old))
    s = s.replace(old, new)
rep('{"N0", "N1", "N2", "N3", "S0", "S1", "S2", "S3"}', '{"N0", "N1", "N2", "N3", "S0", "S1", "S2", "S3", "S4"}')
rep('use_narrow = config in {"N1", "N2", "N3", "S2", "S3"}', 'use_narrow = config in {"N1", "N2", "N3", "S2", "S3", "S4"}')
rep('use_wE = config in {"N2", "N3", "S1", "S3"}', 'use_wE = config in {"N2", "N3", "S1", "S3", "S4"}', 2)
rep('use_static_init = config in {"N3", "S0", "S1", "S2", "S3"}', 'use_static_init = config in {"N3", "S0", "S1", "S2", "S3", "S4"}')
rep('''                K_L = P @ H_M.T @ np.linalg.inv(S_L)
                K_tilde = Pi @ K_L''', '''                K_L = P @ H_M.T @ np.linalg.inv(S_L)
                K_tilde = Pi @ K_L
                if config == "S4":
                    u = R_W.T @ np.array([0.0, 0.0, 1.0])
                    Pt = np.zeros((dim, dim)); Pn = np.zeros((dim, dim))
                    Pt[0:3, 0:3] = np.eye(3) - np.outer(u, u)
                    Pn[0:3, 0:3] = np.outer(u, u)
                    Pt[9:11, 9:11] = np.eye(2)
                    Pn[6:9, 6:9] = np.eye(3)
                    Pt_ = Pt @ P @ Pt + Pn @ P @ Pn
                    K_tilde = Pt_ @ H_M.T @ np.linalg.inv(H_M @ Pt_ @ H_M.T + R_lidar)''')
open(p, "w").write(s); print("patched2")
