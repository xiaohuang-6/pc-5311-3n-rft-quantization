#!/usr/bin/env python3
"""
24-test adversarial tamper suite for PC-5311.
Copies the repo into a temporary directory, injects 24 distinct physics/math/data/manifest
corruptions (one at a time), and verifies that the corresponding verifier REJECTS every single one.
Never modifies the live repository.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    print("ERROR: python3 -O is forbidden for verification", file=sys.stderr)
    raise SystemExit(1)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def run_cmd(cmd, cwd):
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONHASHSEED"] = "0"
    env["PC5311_JOBS_DIR"] = "/nonexistent_offline_check"
    res = subprocess.run(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return res.returncode


def mutate_json(path, fn):
    d = json.load(open(path, "r", encoding="utf-8"))
    fn(d)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(d, fh, indent=2)
        fh.write("\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if not args.verify:
        raise SystemExit("Pass --verify")

    tests = []

    def add(tid, desc, mutator, check_cmd):
        tests.append((tid, desc, mutator, check_cmd))

    # --- 1. Manifest & file-integrity tamper tests (1..4) ---
    add("T01", "Flip 1 hex char in manifest SHA-256",
        lambda tmp: mutate_json(os.path.join(tmp, "manifest.json"),
            lambda d: d["files"]["src/arb_certify.py"].__setitem__(
                "sha256", ("0" if d["files"]["src/arb_certify.py"]["sha256"][0] != "0" else "1")
                + d["files"]["src/arb_certify.py"]["sha256"][1:])),
        [sys.executable, "-B", "src/build_manifest.py", "--verify"])

    add("T02", "Inject untracked rogue file not listed in manifest",
        lambda tmp: open(os.path.join(tmp, "data", "rogue.json"), "w").write("{}\n"),
        [sys.executable, "-B", "src/build_manifest.py", "--verify"])

    add("T03", "Delete tracked data file listed in manifest",
        lambda tmp: os.remove(os.path.join(tmp, "data", "legacy_archive_summary.json")),
        [sys.executable, "-B", "src/build_manifest.py", "--verify"])

    add("T04", "Tamper file byte count in manifest.json",
        lambda tmp: mutate_json(os.path.join(tmp, "manifest.json"),
            lambda d: d["files"]["src/audit_legacy.py"].__setitem__("bytes", 1)),
        [sys.executable, "-B", "src/build_manifest.py", "--verify"])

    # --- 2. SymPy symbolic proof tamper tests (5..9) ---
    add("T05", "Perturb SYM-04 F1/F2 PT residual away from 0",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "symbolic_proofs.json"),
            lambda d: d["checks"][3].__setitem__("residual", "1")),
        [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"])

    add("T06", "Flip SYM-07 Pauli no-go is_zero flag to False",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "symbolic_proofs.json"),
            lambda d: d["checks"][6].__setitem__("is_zero", False)),
        [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"])

    add("T07", "Alter SYM-10 PNM trace title claim",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "symbolic_proofs.json"),
            lambda d: d["checks"][9].__setitem__("details", "corrupted")),
        [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"])

    add("T08", "Alter SYM-13 BMR mu-independence residual",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "symbolic_proofs.json"),
            lambda d: d["checks"][12].__setitem__("residual", "2*log(mu)")),
        [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"])

    add("T09", "Corrupt SYM-16 Doi et al. parity-odd decoupling proof",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "symbolic_proofs.json"),
            lambda d: d["checks"][15].__setitem__("is_zero", False)),
        [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"])

    # --- 3. Arb/mpmath/Fisher/PNM/continuum tamper tests (10..15) ---
    add("T10", "Corrupt 80-dps lattice sum I",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "arb_cert_results.json"),
            lambda d: d["lattice_sums_80dps"].__setitem__("I", "-8.9136")),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    add("T11", "Corrupt Eq. (5.1) scattering length a0",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "arb_cert_results.json"),
            lambda d: d["schaaf_sharpe_eq51_table4_cert"].__setitem__("eq51_a0_fm", -18.9)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    add("T12", "Corrupt Fisher condition number for all frames",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "arb_cert_results.json"),
            lambda d: d["fisher_by_frames_phys"]["nP2_012345_sig5"].__setitem__("cond_number", 1.0)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    add("T13", "Corrupt illustrative bare-Kdf3 HF sensitivity at saturation density n0",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "arb_cert_results.json"),
            lambda d: d["pnm_illustrative_hf_sensitivity"]["all_frames_L20_sig5MeV_phys"]["1p0_n0"].__setitem__("sigma_E_PNM_MeV", 0.01)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    add("T14", "Corrupt O(a^2) continuum slope D251 vs C48P29",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "arb_cert_results.json"),
            lambda d: d["continuum_a2_bound"].__setitem__("O_a2_slope_MeV_per_fm2", 999.0)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    add("T15", "Inject broken rank_KA != 2 into rft_3n_results.json",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "rft_3n_results.json"),
            lambda d: d["self_tests"]["frames_checked"][0].__setitem__("rank_KA", 3)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    # --- 4. RFT physics input tamper tests (16..18) ---
    add("T16", "Break F1 == F2 degeneracy tolerance in rft_3n_results.json",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "rft_3n_results.json"),
            lambda d: d["benchmark_2512_24508"].__setitem__("max_F1_F2_degeneracy_diff", 1e-4)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    add("T17", "Break little-group invariance error bound in rft_3n_results.json",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "rft_3n_results.json"),
            lambda d: d["self_tests"].__setitem__("max_little_group_inv_err", 0.05)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    add("T18", "Alter BaSc J250 central G1 shift in rft_3n_results.json",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "rft_3n_results.json"),
            lambda d: [r.__setitem__("G1_shift_MeV", 0.0) for r in d["physical_and_lqcd_predictions"] if r["label"] == "basc_J250_S0_central"]),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    # --- 5. Primary-source & legacy audit tamper tests (19..22) ---
    add("T19", "Flip CALC-1 Table 4 discrepancy status to match",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "primary_source_audit.json"),
            lambda d: d["checked_by_calculation"][0].__setitem__("status", "match")),
        [sys.executable, "-B", "src/audit_primary_sources.py", "--verify"])

    add("T20", "Flip CALC-2 Eq. (5.1) scattering-length discrepancy to match",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "primary_source_audit.json"),
            lambda d: d["checked_by_calculation"][1].__setitem__("status", "match")),
        [sys.executable, "-B", "src/audit_primary_sources.py", "--verify"])

    add("T21", "Flip legacy excluded_from_physics flag to False",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "legacy_archive_summary.json"),
            lambda d: d.__setitem__("excluded_from_physics", False)),
        [sys.executable, "-B", "src/audit_legacy.py", "--verify"])

    add("T22", "Alter legacy residual mass scaling constant",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "legacy_archive_summary.json"),
            lambda d: d.__setitem__("residual_mass_scaling_3_over_76_pow_0p08", 1.0)),
        [sys.executable, "-B", "src/audit_legacy.py", "--verify"])

    add("T23", "Corrupt Table 17 G[0] energy away from 3.0708 in rft_3n_results.json",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "rft_3n_results.json"),
            lambda d: d["benchmark_2512_24508"]["nP2_2_L20_G_lab"].__setitem__(0, 3.0696)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    add("T24", "Corrupt G1(1) weak-coupling free-limit slope in arb_cert_results.json",
        lambda tmp: mutate_json(os.path.join(tmp, "data", "arb_cert_results.json"),
            lambda d: d["eq22_L3_normalization_audit"].__setitem__("G1_1_free_limit_phys_MN", -1.142e-8)),
        [sys.executable, "-B", "src/arb_certify.py", "--verify"])

    rejected = 0
    for tid, desc, mutator, cmd in tests:
        tmp = tempfile.mkdtemp(prefix=f"pc5311_{tid}_")
        try:
            for sub in ("src", "data", "trace"):
                src_sub = os.path.join(ROOT, sub)
                if os.path.isdir(src_sub):
                    shutil.copytree(src_sub, os.path.join(tmp, sub),
                                    ignore=shutil.ignore_patterns("*.pyc", "*.pyo", "rft_3n_solver"))
            for fn in ("manifest.json", "LICENSE"):
                p = os.path.join(ROOT, fn)
                if os.path.exists(p):
                    shutil.copy2(p, os.path.join(tmp, fn))
            mutator(tmp)
            rc = run_cmd(cmd, tmp)
            if rc == 0:
                raise SystemExit(f"TAMPER TEST FAILED TO REJECT: {tid} ({desc})")
            rejected += 1
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")


if __name__ == "__main__":
    main()
