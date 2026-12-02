#!/usr/bin/env bash
# Test suite: runs every case in tests/cases.txt with short Vegas settings and compares Result and Error with
# tests/reference.txt. Vegas amplifies last-digit differences of libm or compilers, the error estimate (a difference
# of sums of squares) more than the result, so the relative tolerances are 1e-8 for the result and 1e-6 for the
# error. With the default flags (-ffp-contract=off) and the same compiler the results are identical.
#
#   tests/run_tests.sh [-j N] [--generate] [path/to/dis.ex]
#
# --generate writes tests/reference.txt from the current build instead of comparing.
# Needs the LHAPDF set NNPDF40_nnlo_pch_as_01180_nf_3.
set -uo pipefail

# settings shared by all cases; a case that sets one of these flags itself overrides it
common=(-pdf NNPDF40_nnlo_pch_as_01180_nf_3 -alphas_from_pdf 1 -mc 1.5 -myQ2 25 -myxbj 0.01 -ecoll 300
        -Q2min 0 -withCKM 1 -imode_with_as 0 -vegasIt0 2 -vegasNc0 500 -vegasIt1 3 -vegasNc1 1000)

# one case (called by xargs below): --case workdir exe name args...
if [[ "${1:-}" == --case ]]; then
  work="$2"; exe="$3"; name="$4"; shift 4
  args=" $* "
  extra=()
  for ((i = 0; i < ${#common[@]}; i += 2)); do
    [[ "${args}" == *" ${common[i]} "* ]] || extra+=("${common[i]}" "${common[i+1]}")
  done
  (cd "${work}" && "${exe}" ${extra[@]+"${extra[@]}"} "$@" > "${name}.log" 2>&1)
  LC_ALL=C awk -v n="${name}" '/# Result:/{r=$3} /# Error:/{e=$3} END{print n, (r==""?"FAILED":r), (e==""?"-":e)}' \
    "${work}/${name}.log" > "${work}/${name}.res"
  exit 0
fi

here="$(cd "$(dirname "$0")" && pwd)"
exe="${here}/../dis.ex"
jobs=4
generate=0
TOL=1e-8
TOL_ERR=1e-6
while [[ $# -gt 0 ]]; do
  case "$1" in
    -j) jobs="$2"; shift 2 ;;
    --generate) generate=1; shift ;;
    *) exe="$1"; shift ;;
  esac
done
exe="$(cd "$(dirname "${exe}")" && pwd)/$(basename "${exe}")"
[[ -x "${exe}" ]] || { echo "no executable ${exe} (build first)"; exit 2; }

work="$(mktemp -d)"
trap 'rm -rf "${work}"' EXIT

grep -v '^[[:space:]]*#' "${here}/cases.txt" | grep -v '^[[:space:]]*$' | tr '\n' '\0' \
  | xargs -0 -n 1 -P "${jobs}" bash -c 'bash "$0" --case "$1" "$2" $3' "$0" "${work}" "${exe}"
results="${work}/results.txt"
cat "${work}"/*.res | sort > "${results}"

if [[ ${generate} -eq 1 ]]; then
  { echo "# name result error  (generated $(date +%F) by ${exe})"; cat "${results}"; } > "${here}/reference.txt"
  echo "wrote ${here}/reference.txt ($(wc -l < "${results}") cases)"
  exit 0
fi

python3 - "${here}/reference.txt" "${results}" "${TOL}" "${TOL_ERR}" <<'EOF'
import sys
ref = {l.split()[0]: l.split()[1:] for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')}
new = {l.split()[0]: l.split()[1:] for l in open(sys.argv[2]) if l.strip()}
tol, tol_err = float(sys.argv[3]), float(sys.argv[4])
def close(a, b, t):
    a, b = float(a), float(b)
    return a == b or abs(a - b) <= t * max(abs(a), abs(b))
fails = 0
for name in sorted(ref):
    r = ref[name]; n = new.get(name, ['missing', '-'])
    ok = n[0] not in ('missing', 'FAILED') and close(r[0], n[0], tol) and close(r[1], n[1], tol_err)
    if not ok:
        fails += 1
    dev = abs(float(n[0]) / float(r[0]) - 1) if ok and float(r[0]) != 0 else 0.0
    print('%-20s %s  ref %-24s new %-24s %s' % (name, 'PASS' if ok else 'FAIL', r[0], n[0], '' if ok else '<--'))
print('\n%d of %d cases passed' % (len(ref) - fails, len(ref)))
sys.exit(1 if fails else 0)
EOF
