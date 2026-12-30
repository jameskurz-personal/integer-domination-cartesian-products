#!/usr/bin/env bash
# verify_all.sh: End-to-end verification for Integer Domination in Cartesian Products of Graphs.
#
# Default mode runs the k = 2 exact-integer certificate verifiers:
#   1. Independent C++20 replay (cert/verify_bhk2_exact.cpp) under BOTH -ftrapv and
#      -fsanitize=undefined, asserting byte-identical ACCEPT outputs.
#   2. Negative controls (cert/controls.py) confirming corrupted certificates fail.
#   3. Optional bonus exact replay for 44601/50000 = 0.89202 (cert/extra_89202.cpp).
#   4. Exact Bernstein polynomial check for the 13/5 partial-cover bound (cert/verify_slope_13_5.py).
#   5. Independent Python exact-integer verifier (cert/verify_bhk2_upgrade.py).
#
# Pass --lean to ALSO run all 5 Lean 4.37.0 verification gates (or --lean-only):
#   Gate 1: Toolchain & source hygiene (module headers, zero sorry/admit/native_decide/axiom)
#   Gate 2: Strict build (lake build --wfail Vizing PalomarSolution Audit)
#   Gate 3: Independent kernel replay (leanchecker on every project module)
#   Gate 4: Axiom audit (#print axioms + full reachable-constant AxiomSweep)
#   Gate 5: Kernel statement comparator (PalomarChallenge vs PalomarSolution)

set -euo pipefail

RUN_CERT=1
RUN_CPP=1
RUN_LEAN=0
THREADS=4

usage() {
  cat <<'EOF'
Usage: ./verify_all.sh [--python-only | --lean | --lean-only] [--threads N] [--help]

  (default)      Run C++20 (-ftrapv + UBSan + controls + 0.89202), slope 13/5, and Python exact verifiers.
  --python-only  Run only the pure-Python exact verifiers (slope 13/5 + verify_bhk2_upgrade.py) and YAML checks.
  --lean         Run both the k = 2 certificate suite and all 5 Lean 4.37.0 gates.
  --lean-only    Run only the 5 Lean 4.37.0 gates.
  --threads N    Thread/process count for OpenMP and Python (default: 4).
  -h, --help     Show this message.
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --python-only) RUN_CERT=1; RUN_CPP=0; RUN_LEAN=0 ;;
    --lean) RUN_LEAN=1 ;;
    --lean-only) RUN_CERT=0; RUN_CPP=0; RUN_LEAN=1 ;;
    --threads) shift; THREADS="${1:-4}" ;;
    --threads=*) THREADS="${1#--threads=}" ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
  esac
  shift
done

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PATH="$HOME/.elan/bin:$PATH"
export OMP_NUM_THREADS="$THREADS"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

if [[ "$RUN_CERT" -eq 1 ]]; then
  echo "================================================================================"
  echo "PART 1: k = 2 Exact-Integer Certificate Verification (223/250 = 0.892)"
  echo "================================================================================"
  WORK="$(mktemp -d)"
  trap 'rm -rf "$WORK"' EXIT

  CERT="$ROOT/cert/cert_892.json"

  if [[ "$RUN_CPP" -eq 1 ]]; then
    CXX_BIN="${CXX:-}"
    if [[ -z "$CXX_BIN" ]]; then
      for cand in g++-15 g++-14 g++-13 g++-12 g++; do
        if command -v "$cand" >/dev/null 2>&1 && printf 'int main(){return 0;}\n' | "$cand" -x c++ -std=c++20 -fopenmp - -o "$WORK/omp_probe" >/dev/null 2>&1; then
          CXX_BIN="$cand"
          break
        fi
      done
      CXX_BIN="${CXX_BIN:-g++}"
    fi

    echo "[1/5] Compiling and running C++20 exact verifier (-ftrapv) with $CXX_BIN..."
    "$CXX_BIN" -std=c++20 -O3 -fopenmp -ftrapv "$ROOT/cert/verify_bhk2_exact.cpp" -o "$WORK/verify_bhk2_ftrapv"
    "$WORK/verify_bhk2_ftrapv" "$CERT" > "$WORK/out_ftrapv.txt"
    cat "$WORK/out_ftrapv.txt"

    echo "[2/5] Compiling and running C++20 exact verifier (-fsanitize=undefined)..."
    "$CXX_BIN" -std=c++20 -O2 -g -fopenmp -fsanitize=undefined -fno-sanitize-recover=all \
      "$ROOT/cert/verify_bhk2_exact.cpp" -o "$WORK/verify_bhk2_ubsan"
    "$WORK/verify_bhk2_ubsan" "$CERT" > "$WORK/out_ubsan.txt"
    cmp -s "$WORK/out_ftrapv.txt" "$WORK/out_ubsan.txt"
    echo "  PASS: -ftrapv and UBSan outputs are byte-identical."

    echo "[3/5] Running negative controls (4 corruptions must fail)..."
    (cd "$WORK" && python3 "$ROOT/cert/controls.py" "$CERT" "$WORK/verify_bhk2_ftrapv")

    echo "[4/5] Running bonus 44601/50000 = 0.89202 exact replay (UBSan) and slope 13/5 check..."
    "$CXX_BIN" -std=c++20 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all \
      "$ROOT/cert/extra_89202.cpp" -o "$WORK/extra_89202"
    "$WORK/extra_89202" "$CERT"
  else
    echo "[1/3] Running slope 13/5 exact Bernstein verifier (Python)..."
  fi
  python3 "$ROOT/cert/verify_slope_13_5.py"

  if [[ "$RUN_CPP" -eq 1 ]]; then
    echo "[5/5] Running independent Python exact-integer verifier (verify_bhk2_upgrade.py)..."
  else
    echo "[2/3] Running independent Python exact-integer verifier (verify_bhk2_upgrade.py)..."
  fi
  python3 "$ROOT/cert/verify_bhk2_upgrade.py" "$CERT" "$THREADS"

  if [[ "$RUN_CPP" -eq 0 ]]; then
    echo "[3/3] Validating CITATION.cff and lean/formalization.yaml..."
    ruby -ryaml -e 'YAML.load_file(ARGV[0]); YAML.load_file(ARGV[1])' "$ROOT/CITATION.cff" "$ROOT/lean/formalization.yaml"
    echo "  PASS: CITATION.cff and lean/formalization.yaml parsed cleanly."
  fi

  echo "PART 1 PASSED."
fi

if [[ "$RUN_LEAN" -eq 1 ]]; then
  echo "================================================================================"
  echo "PART 2: Lean 4.37.0 5-Gate Verification (k >= 3 & Lean k = 2 Theorems)"
  echo "================================================================================"
  cd "$ROOT/lean"
  mkdir -p .lake/verify

  echo "[Gate 1/5] Toolchain & source hygiene..."
  lean --version
  for f in Vizing.lean Vizing/*.lean PalomarChallenge.lean PalomarSolution.lean Audit.lean tools/*.lean; do
    if [[ "$(head -n 1 "$f")" != "module" ]]; then
      echo "ERROR: Missing 'module' header in $f" >&2
      exit 1
    fi
  done
  python3 - <<'PY'
import glob, pathlib, re, sys
files = ["Vizing.lean", "PalomarSolution.lean", "Audit.lean"] + sorted(glob.glob("Vizing/*.lean"))
pat = re.compile(r"\b(?:sorry|admit|native_decide)\b|^\s*axiom\b", re.M)
bad = []
for f in files:
    txt = pathlib.Path(f).read_text()
    txt = re.sub(r"/-.*?-/", "", txt, flags=re.S)
    txt = re.sub(r"--[^\n]*", "", txt)
    if pat.search(txt):
        bad.append(f)
assert not bad, f"Forbidden token found in: {bad}"
print(f"  PASS: {len(files)} library/solution modules checked; all have 'module' headers; zero sorry/admit/native_decide/axiom.")
PY

  echo "[Gate 2/5] Strict build (lake build --wfail Vizing PalomarSolution Audit)..."
  lake build --wfail Vizing PalomarSolution Audit
  echo "  PASS: Zero warnings, zero errors."

  echo "[Gate 3/5] Independent kernel replay (leanchecker)..."
  LEAN_NUM_THREADS=1 lake env leanchecker -v Vizing PalomarSolution Audit > .lake/verify/leanchecker.log 2>&1
  python3 - <<'PY'
import glob, re
log = open(".lake/verify/leanchecker.log").read()
replayed = set(re.findall(r"^replaying (\S+)", log, flags=re.M))
expected = {"Vizing", "PalomarSolution", "Audit"}
for p in glob.glob("Vizing/*.lean"):
    expected.add("Vizing." + p.split("/")[-1][:-5])
missing = sorted(expected - replayed)
assert not missing, f"Modules not replayed: {missing}"
print(f"  PASS: {len(expected)}/{len(expected)} project modules accepted by leanchecker.")
PY

  echo "[Gate 4/5] Axiom audit (#print axioms + reachable-constant AxiomSweep)..."
  lake env lean Audit.lean > .lake/verify/audit.log 2>&1
  python3 - <<'PY'
import re
txt = open(".lake/verify/audit.log").read()
assert not re.search(r"(?m)(^|\s)(warning|error)(\([^)]*\))?:|sorryAx", txt), "warning/error/sorryAx in Audit.lean"
allowed = {"propext", "Classical.choice", "Quot.sound"}
found = {n: {a.strip() for a in ax.split(",") if a.strip()}
         for n, ax in re.findall(r"'(\S+)'\s+depends\s+on\s+axioms:\s*\[([^\]]*)\]", txt)}
assert found, "No axiom reports found"
for n, ax in found.items():
    assert ax <= allowed, f"{n} uses disallowed axioms {sorted(ax - allowed)}"
print(f"  PASS: {len(found)} audited declarations depend strictly on {sorted(allowed)}.")
PY
  lake env lean --run tools/AxiomSweep.lean Vizing PalomarSolution Audit

  echo "[Gate 5/5] Kernel statement comparator (PalomarChallenge vs PalomarSolution)..."
  lake build PalomarChallenge
  lake env lean --run tools/KernelCompare.lean comparator.json

  echo "PART 2 PASSED (ALL 5 LEAN GATES)."
fi

echo "ALL REQUESTED VERIFICATIONS PASSED."
