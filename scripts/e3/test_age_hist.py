#!/usr/bin/env python3
"""Synthetic unit test for F3 age_hist encoding & parsing."""
import random
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from run_e3_batch import parse_age_hist, summarize_age_hist


def encode_age_hist_cpp_equiv(neighbor_births_per_pt, cur_scan_idx: int) -> str:
    """Exact Python mirror of laserMapping.cpp F3 age_hist computation."""
    counts = [0] * 2001
    for births in neighbor_births_per_pt:
        if not births:
            continue
        ages = [max(0, cur_scan_idx - b) for b in births[:5]]
        # C++ std::lround (round half away from zero)
        mean_age = sum(ages) / len(ages)
        age_int = int(mean_age + 0.5)
        age_int = max(0, min(2000, age_int))
        counts[age_int] += 1
    return ";".join(f"{a}:{c}" for a, c in enumerate(counts) if c > 0)


def test_known_distribution():
    cur_scan = 500
    # Known exact age distribution:
    # 10 pts of age 1, 25 pts of age 15, 5 pts of age 120, 3 pts clamped at 2000 (birth=-2500 -> age=3000 -> 2000)
    neighbors = []
    neighbors.extend([[cur_scan - 1] * 5 for _ in range(10)])
    neighbors.extend([[cur_scan - 15] * 5 for _ in range(25)])
    neighbors.extend([[cur_scan - 120] * 5 for _ in range(5)])
    neighbors.extend([[cur_scan - 2500] * 5 for _ in range(3)])
    # Mixed 5-neighbor ages: [10, 10, 12, 14, 14] -> mean = 12.0 -> age 12 (7 pts)
    neighbors.extend([[cur_scan - a for a in (10, 10, 12, 14, 14)] for _ in range(7)])

    hist_str = encode_age_hist_cpp_equiv(neighbors, cur_scan)
    parsed = parse_age_hist(hist_str)
    expected = {1: 10, 12: 7, 15: 25, 120: 5, 2000: 3}
    assert parsed == expected, f"Mismatch: {parsed} != {expected}"
    summ = summarize_age_hist(parsed)
    assert summ["total"] == 50
    assert summ["median"] == 15
    assert summ["max"] == 2000
    print(f"[PASS] test_known_distribution: {hist_str} -> {summ}")


def test_random_multinomial_roundtrip():
    rng = random.Random(20261205)
    true_dist = {0: 12, 1: 44, 3: 89, 17: 63, 250: 19, 1999: 4, 2000: 2}
    cur_scan = 2500
    neighbors = []
    for age, cnt in true_dist.items():
        for _ in range(cnt):
            neighbors.append([cur_scan - age] * 5)
    rng.shuffle(neighbors)
    hist_str = encode_age_hist_cpp_equiv(neighbors, cur_scan)
    parsed = parse_age_hist(hist_str)
    assert parsed == true_dist, f"Roundtrip mismatch: {parsed} != {true_dist}"
    assert parse_age_hist("") == {}
    print(f"[PASS] test_random_multinomial_roundtrip (total={sum(parsed.values())}, bins={len(parsed)})")


if __name__ == "__main__":
    test_known_distribution()
    test_random_multinomial_roundtrip()
    print("ALL AGE_HIST UNIT TESTS PASSED")
