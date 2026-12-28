#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# 1. Refuse python3 -O and PYTHONOPTIMIZE=1 on every verification script
for s in src/exact_symbolic_proofs.py src/arb_certify.py src/audit_legacy.py src/audit_primary_sources.py src/tamper_suite.py src/build_manifest.py; do
  if python3 -O -B "$s" --verify >/dev/null 2>&1; then
    echo "ERROR: python3 -O was not refused by $s" >&2
    exit 1
  fi
  if PYTHONOPTIMIZE=1 python3 -B "$s" --verify >/dev/null 2>&1; then
    echo "ERROR: PYTHONOPTIMIZE=1 was not refused by $s" >&2
    exit 1
  fi
done
echo "PY_O_REFUSED=True"
echo "PYTHONOPTIMIZE_REFUSED=True"

# 2. Zero bytecode before running
PYC_BEFORE="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith((".pyc",".pyo"))))')"
echo "PYC_COUNT_BEFORE=${PYC_BEFORE}"
test "$PYC_BEFORE" -eq 0

# 3. Verify manifest SHA-256
python3 -B src/build_manifest.py --verify

# 4. Zero-warning ISO C++17 build and live byte-identical replay check
TMP_JSON="$(mktemp)"
trap 'rm -f "$TMP_JSON"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/rft_3n_solver.cpp -o src/rft_3n_solver
echo "CPP17_ZERO_WARNING_BUILD=OK"
./src/rft_3n_solver "$TMP_JSON" >/dev/null
cmp -s "$TMP_JSON" data/rft_3n_results.json
echo "CPP17_REPLAY_BYTE_IDENTICAL=YES"

# 5. Live SymPy symbolic proofs
python3 -B src/exact_symbolic_proofs.py --verify

# 6. Live 80-dps mpmath / 50-digit Arb certification + RFT Fisher/PNM/continuum cross-check
python3 -B src/arb_certify.py --verify

# 7. Read-only legacy synthetic archive audit check
python3 -B src/audit_legacy.py --verify

# 8. Computed primary-source audit check
python3 -B src/audit_primary_sources.py --verify

# 9. Real math/physics + manifest tamper tests rejected
python3 -B src/tamper_suite.py --verify

# 10. Secret/path/forbidden-file leak scan (never echo private paths)
LEAK_HITS="$(python3 -B -c '
import os, re
pats = [r"ghp" + r"_[A-Za-z0-9]{20,}", r"gho" + r"_[A-Za-z0-9]{20,}", r"sk" + r"-[A-Za-z0-9]{20,}", r"answer_" + r"keys/", r"/au" + r"dit/", r"BEGIN [A-Z ]*" + r"PRIVATE KEY"]
rx = re.compile("|".join(pats))
forbidden = (".pdf", ".tex", ".bib")
hits = 0
for r, ds, fs in os.walk("."):
    if ".git" in r.split(os.sep): continue
    for f in fs:
        if f.endswith(forbidden):
            hits += 1
            continue
        if f == "rft_3n_solver": continue
        p = os.path.join(r, f)
        try:
            txt = open(p, "r", encoding="utf-8", errors="ignore").read()
        except Exception:
            continue
        if rx.search(txt):
            hits += 1
print(hits)
')"
echo "LEAK_HITS=${LEAK_HITS}"
test "$LEAK_HITS" -eq 0

# 11. Zero bytecode after running
PYC_AFTER="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith((".pyc",".pyo"))))')"
echo "PYC_COUNT_AFTER=${PYC_AFTER}"
test "$PYC_AFTER" -eq 0

echo "ALL_CHECKS_PASSED"
