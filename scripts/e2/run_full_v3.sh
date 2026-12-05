#!/usr/bin/env bash
# E2 v3 full runs (Claude). Usage: run_full_v3.sh <seq> <end_frame> <dt_ms> <roll> <pitch> <yaw>
set -euo pipefail
S=$1; END=$2; DT=$3; R=$4; P=$5; Y=$6
COR=(--use-extrinsic --dt-ms "$DT" --ext-roll-deg "$R" --ext-pitch-deg "$P" --ext-yaw-deg "$Y")
C=(--seq "$S" --start-frame 300 --end-frame "$END" --seed 42 --threads 8)
run() { python3 /project/scripts/e2/run_e2.py run "$@"; }
run --condition CTRL_POS_002_v3 --data-mode ctrl_pos_002 --map-pose-source gt "${COR[@]}" "${C[@]}" --step 5
run --condition CTRL_POS_005_v3 --data-mode ctrl_pos_005 --map-pose-source gt "${COR[@]}" "${C[@]}" --step 5
run --condition CTRL_SYN_v3 --data-mode ctrl_syn --map-pose-source gt "${COR[@]}" "${C[@]}" --step 1
run --condition M_GT_v3 --data-mode real --map-pose-source gt "${COR[@]}" "${C[@]}" --step 5
run --condition M_GT_uncorr_v3 --data-mode real --map-pose-source gt "${C[@]}" --step 5
run --condition M_LIO_v3 --data-mode real --map-pose-source lio "${C[@]}" --step 5
echo ALLDONE
