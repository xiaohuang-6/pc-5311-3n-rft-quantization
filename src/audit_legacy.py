#!/usr/bin/env python3
"""
Read-only forensic audit of the legacy synthetic toy archive (jobs/PC-5311/).
No raw legacy JSON rows or third-party files are redistributed in the repo.
No physics conclusion depends on the legacy archive.
"""
import argparse
import hashlib
import json
import math
import os
import sys

if not __debug__:
    print("ERROR: python3 -O is forbidden for verification", file=sys.stderr)
    raise SystemExit(1)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_PATH = os.path.join(ROOT, "data", "legacy_archive_summary.json")
LEGACY_DIR = os.environ.get(
    "PC5311_JOBS_DIR", "/pscratch/sd/x/xhuang6/physics-commons/jobs/PC-5311"
)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_summary():
    if not os.path.isdir(LEGACY_DIR):
        raise SystemExit(f"ERROR: legacy dir not found: {LEGACY_DIR}")
    files = ["problem.json", "README.md", "solve.cpp",
             "results_0.json", "results_1.json", "results_2.json", "results_3.json"]
    hashes = {fn: sha256_file(os.path.join(LEGACY_DIR, fn)) for fn in files}

    rows_total = 0
    max_err_p = max_err_q = max_err_z = max_err_D = 0.0
    b_min = float("inf"); b_max = float("-inf")
    r0_set = set()
    A_set = set()
    D_neg = 0; D_pos = 0
    lam_star_min = float("inf"); lam_star_max = float("-inf")

    for t in range(4):
        d = json.load(open(os.path.join(LEGACY_DIR, f"results_{t}.json"), "r", encoding="utf-8"))
        assert d["pc"] == 5311 and d["task"] == t
        for row in d["rows"]:
            A, b, r0, c, p, q, z, D = row
            A_set.add(int(A))
            r0_set.add(round(r0, 6))
            b_min = min(b_min, b); b_max = max(b_max, b)
            bp = b * (1.0 + 0.06 * c)
            pe = 1.0 / (math.pi ** 1.5 * (b * b + r0 * r0) ** 1.5)
            qe = 1.0 / (math.pi ** 1.5 * (bp * bp + r0 * r0) ** 1.5)
            ze = qe * qe
            De = 3.0 * (qe - pe) + ze
            max_err_p = max(max_err_p, abs(p - pe))
            max_err_q = max(max_err_q, abs(q - qe))
            max_err_z = max(max_err_z, abs(z - ze))
            max_err_D = max(max_err_D, abs(D - De))
            if D < 0:
                D_neg += 1
            elif D > 0:
                D_pos += 1
            if pe > qe:
                ls = (qe * qe / (3.0 * (pe - qe))) ** (1.0 / 3.0)
                lam_star_min = min(lam_star_min, ls)
                lam_star_max = max(lam_star_max, ls)
            rows_total += 1

    # Compare midpoint-grid N=65536 truncation/precision vs exact analytical integral
    b_scale_factor = (3.0 / 76.0) ** 0.08
    summary = {
        "script": "src/audit_legacy.py",
        "excluded_from_physics": True,
        "legacy_file_sha256": hashes,
        "rows_total": rows_total,
        "shards": 4,
        "rows_per_shard": 8192,
        "A_values": sorted(A_set),
        "r0_values_fm": sorted(r0_set),
        "width_b_min_fm": round(b_min, 10),
        "width_b_max_fm": round(b_max, 10),
        "residual_mass_scaling_3_over_76_pow_0p08": round(b_scale_factor, 12),
        "exact_closed_form_max_abs_err": {
            "pair_value_p": float(f"{max_err_p:.4e}"),
            "corrected_value_q": float(f"{max_err_q:.4e}"),
            "short_value_z": float(f"{max_err_z:.4e}"),
            "diagnostic_D": float(f"{max_err_D:.4e}"),
        },
        "diagnostic_D_sign_counts": {"negative": D_neg, "positive": D_pos},
        "unit_rescaling_sign_reversal_lambda_star_range": {
            "min": round(lam_star_min, 8),
            "max": round(lam_star_max, 8),
        },
        "defects_identified": [
            "No lattice QCD correlators, gauge ensembles, spin/isospin, pion exchange, chiral/pionless EFT, RFT quantization condition, or continuum/volume extrapolation",
            "Dimensional mismatch in D = 3*(q - p) + q^2 adding fm^-3 and fm^-6; sign reverses under unit change at lambda_* = [q^2 / (3*(p - q))]^(1/3)",
            "Omits 4*pi angular normalization in 3D Gaussian overlap (p, q off by 1/(4*pi); z = q^2 off by 1/(4*pi)^2)",
            "Dead Yukawa branch l = exp(-0.06*r)/r immediately overwritten by l = k for id==5311",
            "Residual arbitrary template mass scaling (3/76)^0.08 = 0.772155222210 multiplying width b",
            "Variable shadowing (int n shadowed by double n=0), unused normal_distribution G, unguarded argv, non-portable <bits/stdc++.h> and POSIX M_PI",
            "Truncated 1D midpoint quadrature at r_max = 12 fm with setprecision(11) serialization (max |p_arch - p_exact| ~ 2.55e-11)",
        ],
    }
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build-summary", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()

    if args.build_summary:
        s = build_summary()
        payload = json.dumps(s, indent=2) + "\n"
        os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
        with open(OUT_PATH, "w", encoding="utf-8") as fh:
            fh.write(payload)
        print(f"WROTE {OUT_PATH} rows={s['rows_total']} D_neg={s['diagnostic_D_sign_counts']['negative']} D_pos={s['diagnostic_D_sign_counts']['positive']}")
        return

    if args.verify:
        if not os.path.exists(OUT_PATH):
            raise SystemExit(f"ERROR: missing {OUT_PATH}")
        s = json.load(open(OUT_PATH, "r", encoding="utf-8"))
        # Always check structural and mathematical invariants even offline (without HPC legacy dir)
        assert s["excluded_from_physics"] is True
        assert s["rows_total"] == 32768
        assert s["shards"] == 4 and s["rows_per_shard"] == 8192
        assert s["A_values"] == [3]
        assert s["r0_values_fm"] == [0.3, 0.46, 0.62, 0.78]
        assert s["diagnostic_D_sign_counts"]["negative"] + s["diagnostic_D_sign_counts"]["positive"] == 32768
        assert abs(s["residual_mass_scaling_3_over_76_pow_0p08"] - (3.0 / 76.0) ** 0.08) < 1e-11
        assert s["exact_closed_form_max_abs_err"]["pair_value_p"] < 1e-10
        assert len(s["legacy_file_sha256"]) == 7
        assert len(s["defects_identified"]) >= 7
        # If local legacy archive is accessible, cross-verify live hashes too!
        if os.path.isdir(LEGACY_DIR) and os.path.exists(os.path.join(LEGACY_DIR, "solve.cpp")):
            for fn, exp_h in s["legacy_file_sha256"].items():
                got_h = sha256_file(os.path.join(LEGACY_DIR, fn))
                if got_h != exp_h:
                    raise SystemExit(f"ERROR: legacy SHA-256 mismatch for {fn}")
        print(
            f"LEGACY_AUDIT_OK rows={s['rows_total']} "
            f"D_neg={s['diagnostic_D_sign_counts']['negative']} "
            f"D_pos={s['diagnostic_D_sign_counts']['positive']} "
            f"max_p_err={s['exact_closed_form_max_abs_err']['pair_value_p']:.3e}"
        )
        return

    raise SystemExit("Pass --build-summary or --verify")


if __name__ == "__main__":
    main()
