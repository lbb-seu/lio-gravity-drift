#!/usr/bin/env python3
"""Generate VS-2D configs in /project/configs/vs2d/ from locked step1 / VS-1 / VS-2 configs.

Host: 9950x (container lio-lab, /project).
Only updates diag_log_file to point to /project/outputs/vs2d/<group>/rep<k>/vag_diag.csv.
"""
import pathlib
import re

REPO = pathlib.Path("/project")
CFG_DIR = REPO / "configs/vs2d"
OUT_DIR = REPO / "outputs/vs2d"

SOURCES = {
    "C0":  REPO / "configs/step1/C0_base.yaml",
    "V05": REPO / "configs/vs1/V05_rep1.yaml",
    "OFF": REPO / "configs/vs2/OFF_rep1.yaml",
    "V2":  REPO / "configs/vs2/V2_rep1.yaml",
}


def main():
    CFG_DIR.mkdir(parents=True, exist_ok=True)
    for name, src in SOURCES.items():
        text = src.read_text()
        for rep in (1, 2, 3):
            if name == "C0":
                out_text = text
            else:
                target_diag = str(OUT_DIR / name / f"rep{rep}" / "vag_diag.csv")
                out_text, n = re.subn(
                    r'(diag_log_file:\s*)"[^"]+"',
                    rf'\1"{target_diag}"',
                    text,
                )
                assert n == 1, f"Expected 1 diag_log_file in {src}, found {n}"
            dst = CFG_DIR / f"{name}_rep{rep}.yaml"
            dst.write_text(out_text)
            print(f"Wrote {dst} (from {src})")


if __name__ == "__main__":
    main()
