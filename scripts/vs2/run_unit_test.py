#!/usr/bin/env python3
"""Offline C++ vs Python unit test for VS-2 matched kernel and init_from_meas."""
import json
import pathlib
import subprocess
import sys

import numpy as np

sys.path.insert(0, "/project/scripts/vsm")
from eval_matched_kernel import exp_so3, matched_kernel_weights  # noqa: E402

REPO = pathlib.Path("/project")
CPP_SRC = REPO / "scripts/vs2/test_matched_kernel.cpp"
CPP_BIN = REPO / "scripts/vs2/test_matched_kernel"
INC_VAG = REPO / "wt_vs2/algorithms/vag-fast-lio2/FAST_LIO/include"


def py_compute_matched(t_win: np.ndarray, f_win: np.ndarray, dR_win: np.ndarray):
    W = len(t_win)
    half = W // 2
    w_k = matched_kernel_weights(t_win)
    f_rot_sum = w_k[half] * f_win[half]

    R_rel = np.eye(3)
    for step in range(1, half + 1):
        k = half + step
        R_rel = R_rel @ dR_win[k]
        f_rot_sum = f_rot_sum + w_k[k] * (R_rel @ f_win[k])

    R_rel = np.eye(3)
    for step in range(1, half + 1):
        k = half - step
        R_rel = dR_win[k + 1] @ R_rel
        f_rot_sum = f_rot_sum + w_k[k] * (R_rel.T @ f_win[k])
    return w_k, f_rot_sum


def main():
    # Compile standalone unit test binary
    cmd = [
        "g++", "-O2", "-std=c++14",
        f"-I{INC_VAG}",
        "-I/usr/include/eigen3",
        "-I/opt/ros/noetic/include",
        str(CPP_SRC),
        "-o", str(CPP_BIN),
    ]
    subprocess.run(cmd, check=True)

    rng = np.random.default_rng(20261206)
    cases = []
    for W in [3, 5, 7, 9]:
        # 1) Uniform dt = 0.1
        for rep in range(3):
            t_win = 100.0 + np.arange(W, dtype=np.float64) * 0.1
            f_win = rng.normal(0.0, 2.0, size=(W, 3)) + np.array([0.0, 0.0, 9.81])
            w_rot = rng.normal(0.0, 0.15, size=(W, 3))
            cases.append((f"W{W}_uniform_{rep}", t_win, f_win, w_rot))
        # 2) Non-uniform dt in [0.05, 0.18]
        for rep in range(3):
            dts = rng.uniform(0.05, 0.18, size=W - 1)
            t_win = 100.0 + np.concatenate([[0.0], np.cumsum(dts)])
            f_win = rng.normal(0.0, 3.0, size=(W, 3)) + np.array([0.0, 0.0, 9.81])
            w_rot = rng.normal(0.0, 0.25, size=(W, 3))
            cases.append((f"W{W}_nonuniform_{rep}", t_win, f_win, w_rot))

    lines = [str(len(cases))]
    for _name, t_win, f_win, w_rot in cases:
        W = len(t_win)
        lines.append(str(W))
        for i in range(W):
            lines.append(
                f"{t_win[i]:.17g} "
                f"{f_win[i,0]:.17g} {f_win[i,1]:.17g} {f_win[i,2]:.17g} "
                f"{w_rot[i,0]:.17g} {w_rot[i,1]:.17g} {w_rot[i,2]:.17g}"
            )
    stdin_text = "\n".join(lines) + "\n"

    proc = subprocess.run(
        [str(CPP_BIN)],
        input=stdin_text,
        text=True,
        capture_output=True,
        check=True,
    )

    max_w_diff = 0.0
    max_f_diff = 0.0
    init_res = None

    for line in proc.stdout.strip().splitlines():
        parts = line.split()
        if parts[0] == "CASE":
            idx = int(parts[1])
            W = int(parts[2])
            cpp_w = np.array([float(x) for x in parts[3 : 3 + W]], dtype=np.float64)
            cpp_f = np.array([float(x) for x in parts[3 + W : 6 + W]], dtype=np.float64)
            _name, t_win, f_win, w_rot = cases[idx]
            dR_win = np.array([exp_so3(w_rot[i]) for i in range(W)], dtype=np.float64)
            py_w, py_f = py_compute_matched(t_win, f_win, dR_win)
            max_w_diff = max(max_w_diff, float(np.max(np.abs(cpp_w - py_w))))
            max_f_diff = max(max_f_diff, float(np.max(np.abs(cpp_f - py_f))))
        elif parts[0] == "INIT_TEST":
            init_res = {
                "ready_during_init": int(parts[1]),
                "ready_after_init": int(parts[2]),
                "lock_during_init": int(parts[3]),
                "lock_after_init": int(parts[4]),
                "init_meas_cnt": int(parts[5]),
                "err_u_ref": float(parts[6]),
                "err_g_init": float(parts[7]),
            }

    ok = (
        max_w_diff < 1e-9
        and max_f_diff < 1e-9
        and init_res is not None
        and init_res["ready_during_init"] == 0
        and init_res["ready_after_init"] == 1
        and init_res["lock_during_init"] == 0
        and init_res["lock_after_init"] == 1
        and 35 <= init_res["init_meas_cnt"] <= 42
        and init_res["err_u_ref"] < 1e-9
        and init_res["err_g_init"] < 1e-9
    )
    summary = {
        "n_cases": len(cases),
        "max_weight_abs_diff": max_w_diff,
        "max_f_matched_abs_diff": max_f_diff,
        "init_from_meas_test": init_res,
        "pass": ok,
    }
    out_json = REPO / "outputs/vs2/unit_test_result.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
