#!/usr/bin/env python3
"""Generate VS-2 YAML configs under /project/configs/vs2/ from step1 L050 template.

Host: 9950x (container lio-lab, /project).
Matches locked PRELOCK_VS2.md (sha256 3de1520aa47161a5bd051632af50f5d80a123f2ebef40eefc5e132f2ee694577).
"""
import pathlib
import re

REPO = pathlib.Path("/project")
TPL_L050 = REPO / "configs/step1/L050.yaml"
CFG_DIR = REPO / "configs/vs2"
OUT_ROOT = REPO / "outputs/vs2"

# (name, seq, reps, vag_overrides)
MATRIX_SPEC = [
    ("OFF",      "Beltway1",       1, {"gyro_comp_alpha": 0.05, "matched_kernel": False, "init_from_meas": False}),
    ("V2",       "Beltway1",       3, {"gyro_comp_alpha": 0.05, "matched_kernel": True,  "init_from_meas": True,  "init_meas_T": 5.0}),
    ("V2_PG",    "ParkingGarage1", 3, {"gyro_comp_alpha": 0.05, "matched_kernel": True,  "init_from_meas": True,  "init_meas_T": 5.0}),
    ("MK",       "Beltway1",       3, {"gyro_comp_alpha": 0.05, "matched_kernel": True,  "init_from_meas": False}),
    ("MK_PG",    "ParkingGarage1", 1, {"gyro_comp_alpha": 0.05, "matched_kernel": True,  "init_from_meas": False}),
    ("INIT_PG",  "ParkingGarage1", 1, {"gyro_comp_alpha": 0.05, "matched_kernel": False, "init_from_meas": True,  "init_meas_T": 5.0}),
    ("X2_W3",    "Beltway1",       3, {"gyro_comp_alpha": 0.05, "matched_kernel": True,  "init_from_meas": True,  "init_meas_T": 5.0, "vel_window": 3}),
    ("X2_PG_W3", "ParkingGarage1", 3, {"gyro_comp_alpha": 0.05, "matched_kernel": True,  "init_from_meas": True,  "init_meas_T": 5.0, "vel_window": 3}),
    ("X2_A15",   "Beltway1",       1, {"gyro_comp_alpha": 0.15, "matched_kernel": True,  "init_from_meas": True,  "init_meas_T": 5.0}),
    ("X2_A25",   "Beltway1",       1, {"gyro_comp_alpha": 0.25, "matched_kernel": True,  "init_from_meas": True,  "init_meas_T": 5.0}),
]


def render_yaml(base_text: str, overrides: dict, diag_log_file: str) -> str:
    text = base_text
    if "gyro_comp_alpha" in overrides:
        val = overrides["gyro_comp_alpha"]
        text, n = re.subn(
            r"(?m)^(\s*gyro_comp_alpha:\s*).*$",
            f"\\g<1>{val:.2f}",
            text,
        )
        if n != 1:
            raise RuntimeError(f"Expected 1 gyro_comp_alpha line, matched {n}")

    extra_lines = []
    if "vel_window" in overrides:
        extra_lines.append(f"    vel_window: {int(overrides['vel_window'])}")
    extra_lines.append(f"    matched_kernel: {'true' if overrides.get('matched_kernel', False) else 'false'}")
    extra_lines.append(f"    init_from_meas: {'true' if overrides.get('init_from_meas', False) else 'false'}")
    if "init_meas_T" in overrides:
        extra_lines.append(f"    init_meas_T: {float(overrides['init_meas_T']):.1f}")
    extra_lines.append(f'    diag_log_file: "{diag_log_file}"')

    insert_block = "\n".join(extra_lines)
    text, n = re.subn(
        r"(?m)^(\s*grav_weight_ratio:\s*.*)$",
        lambda m: m.group(1) + "\n" + insert_block,
        text,
    )
    if n != 1:
        raise RuntimeError(f"Expected 1 grav_weight_ratio line, matched {n}")
    return text


def main():
    CFG_DIR.mkdir(parents=True, exist_ok=True)
    l050_text = TPL_L050.read_text(encoding="utf-8")
    count = 0
    for name, _seq, reps, overrides in MATRIX_SPEC:
        for k in range(1, reps + 1):
            cfg_path = CFG_DIR / f"{name}_rep{k}.yaml"
            diag_path = str(OUT_ROOT / name / f"rep{k}" / "vag_diag.csv")
            content = render_yaml(l050_text, overrides, diag_path)
            cfg_path.write_text(content, encoding="utf-8")
            count += 1
    print(f"Generated {count} config files in {CFG_DIR}")


if __name__ == "__main__":
    main()
