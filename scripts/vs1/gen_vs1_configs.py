#!/usr/bin/env python3
"""Generate VS-1 YAML configs under /project/configs/vs1/ from step1 templates.

Host: 9950x (container lio-lab, /project).
Matches locked PRELOCK_VS.md (sha256 bf1be71a01db6258947e12b97d57cf3d68b53424067538c0755ce252de20e876).
Only modifies parameters specified in PRELOCK_VS.md plus per-run vag/diag_log_file.
"""
import pathlib
import re

REPO = pathlib.Path("/project")
TPL_C0 = REPO / "configs/step1/C0_base.yaml"
TPL_L050 = REPO / "configs/step1/L050.yaml"
CFG_DIR = REPO / "configs/vs1"
OUT_ROOT = REPO / "outputs/vs1"

# (name, seq, template_kind, reps, vag_overrides)
MATRIX_SPEC = [
    ("C0",      "Beltway1",       "C0",   3, {}),
    ("V15",     "Beltway1",       "L050", 3, {}),
    ("V05",     "Beltway1",       "L050", 3, {"gyro_comp_alpha": 0.05}),
    ("V05_PG",  "ParkingGarage1", "L050", 3, {"gyro_comp_alpha": 0.05}),
    ("C0_PG",   "ParkingGarage1", "C0",   3, {}),
    ("X_W3",    "Beltway1",       "L050", 3, {"gyro_comp_alpha": 0.05, "vel_window": 3}),
    ("X_PG_W3", "ParkingGarage1", "L050", 3, {"gyro_comp_alpha": 0.05, "vel_window": 3}),
    ("X_A10",   "Beltway1",       "L050", 1, {"gyro_comp_alpha": 0.10}),
    ("X_A20",   "Beltway1",       "L050", 1, {"gyro_comp_alpha": 0.20}),
    ("X_A25",   "Beltway1",       "L050", 1, {"gyro_comp_alpha": 0.25}),
]


def render_l050_yaml(base_text: str, overrides: dict, diag_log_file: str) -> str:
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
    c0_text = TPL_C0.read_text()
    l050_text = TPL_L050.read_text()

    count = 0
    for name, _seq, tpl, reps, overrides in MATRIX_SPEC:
        for k in range(1, reps + 1):
            cfg_path = CFG_DIR / f"{name}_rep{k}.yaml"
            if tpl == "C0":
                content = c0_text
            else:
                diag_path = str(OUT_ROOT / name / f"rep{k}" / "vag_diag.csv")
                content = render_l050_yaml(l050_text, overrides, diag_path)
            cfg_path.write_text(content)
            count += 1
    print(f"Generated {count} config files in {CFG_DIR}")


if __name__ == "__main__":
    main()
