#!/usr/bin/env bash
# Reproduces the coefficient-function figures of arXiv:2606.21702 (F2, FL and xF3 per channel compared with the
# leading-power approximation, and the scale-variation figure) from scratch with dis.ex.
#
#   paper_plots/reproduce_paper_plots.sh [-j N] [--data-only | --plots-only] [--exe PATH] [--out DIR]
#
#   -j N          number of dis.ex runs in parallel (default 4)
#   --data-only   only compute the data tables
#   --plots-only  only make the figures from existing tables
#   --exe PATH    dis.ex to use (default: the one in the repository root)
#   --out DIR     output directory (default: paper_plots/output)
#
# Needs dis.ex (./configure and make first) and the LHAPDF set NNPDF40_nnlo_pch_as_01180_nf_3; the figures also
# need gnuplot (cairolatex terminal) and pdflatex.
# The data step is about 45,000 dis.ex runs, roughly 35 CPU hours (12 minutes on 110 cores, plus the nsq tables). It can be interrupted and restarted: finished
# runs are kept. Tables go to OUT/data/{lo,nlo,nnlo,scales}, figures to OUT/plots.
#
# The figures in arXiv:2606.21702 were made before the threshold fix of the NNLO non-singlet quark coefficient
# function, so the NNLO 1m+3m nsq and scale-variation figures differ from the published ones. The Vegas integrator has also been
# improved since, so individual points agree with the published tables within their errors, not digit by digit.
# The alpha_s/(2 pi) values used to normalise the scale-variation figure are set in plot_macro_scales.gpl (for the
# PDF set above at mu = 2.5, 5 and 10 GeV).
set -eu

here="$(cd "$(dirname "$0")" && pwd)"
exe="${here}/../dis.ex"
out="${here}/output"
jobs=4
stage=all

# ------------------------------------------------------------------ one dis.ex run (called by xargs below)
if [[ "${1:-}" == --point ]]; then
  out="$2"; exe="$3"; name="$4"; shift 4
  log="${out}/logs/${name}.log"
  if [[ -f "${log}" ]] && LC_ALL=C grep -aq '# Result:' "${log}"; then exit 0; fi
  work="$(mktemp -d "${out}/work/XXXXXX")"
  if (cd "${work}" && "${exe}" "$@" > "${log}.tmp" 2>&1); then
    mv "${log}.tmp" "${log}"
  else
    echo "FAILED: ${name} (see ${log}.tmp)" >&2
  fi
  rm -rf "${work}"
  exit 0
fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    -j) jobs="$2"; shift 2 ;;
    --data-only) stage=data; shift ;;
    --plots-only) stage=plots; shift ;;
    --exe) exe="$2"; shift 2 ;;
    --out) out="$2"; shift 2 ;;
    *) sed -n '2,22p' "$0"; exit 1 ;;
  esac
done
exe="$(cd "$(dirname "${exe}")" && pwd)/$(basename "${exe}")"
mkdir -p "${out}"
out="$(cd "${out}" && pwd)"

# ------------------------------------------------------------------ Vegas settings
# Those of the published runs, except for the NNLO 1m nsq and Bluemlein nsq/nsqb tables (published: 9 2000 9 10000
# and the STD setting). In 1m + 3m, 1m and 3m cancel to about 1/4 of 1m at large Q2, so the published 1m errors gave
# errors of up to 5% on the sum, and the Bluemlein errors reached 1.5%; both now are a few per mille or less.
COMMON="-withCKM 1 -pdf NNPDF40_nnlo_pch_as_01180_nf_3 -alphas_from_pdf 1 -ecoll 20000.0 -Q2min 0.0 -mc 1.5"
COMMON="${COMMON} -imode_with_as 0"
VEGAS_STD="-vegasIt0 6 -vegasNc0 500 -vegasIt1 8 -vegasNc1 1500"       # channel tables, except:
VEGAS_NSQ="-vegasIt0 9 -vegasNc0 2000 -vegasIt1 9 -vegasNc1 160000"    #   NNLO 1m nsq
VEGAS_BLM="-vegasIt0 9 -vegasNc0 2000 -vegasIt1 9 -vegasNc1 40000"     #   NNLO Bluemlein nsq and nsqb
VEGAS_HIGH="-vegasIt0 9 -vegasNc0 2000 -vegasIt1 11 -vegasNc1 15000"   #   NNLO 3m, NLO 1m F2/F3 quark
VEGAS_SC1="-vegasIt0 4 -vegasNc0 1000 -vegasIt1 6 -vegasNc1 2000"      # scale variation, LO and NLO
VEGAS_SC2="-vegasIt0 7 -vegasNc0 2000 -vegasIt1 8 -vegasNc1 5000"      # scale variation, NNLO, except:
VEGAS_SC0="-vegasIt0 10 -vegasNc0 5000 -vegasIt1 12 -vegasNc1 50000"   #   NNLO 0m
Q2_ALL="10 25 100 500 750 1000 10000"
Q2_NSQ="25 100 1000 10000"
OBS="F2 FL F3"

# channel tables: directory process-number order channel Q2-list Vegas-setting [observable:setting ...]
# (process numbers as in the stored table names: 1 = 0m, 2 = lp_1m3m, 3 = lp_0m2m, 4 = 1m, 5 = 2m, 6 = 3m)
TABLES="
lo   2 lo   quark ALL STD
lo   4 lo   quark ALL STD
nlo  2 nlo  quark ALL STD
nlo  2 nlo  gluon ALL STD
nlo  4 nlo  quark ALL STD F2:HIGH F3:HIGH
nlo  4 nlo  gluon ALL STD
nnlo 1 nnlo gluon ALL STD
nnlo 1 nnlo quark ALL STD
nnlo 2 nnlo nsq   ALL BLM
nnlo 2 nnlo nsqb  ALL BLM
nnlo 2 nnlo ps    ALL STD
nnlo 2 nnlo gluon ALL STD
nnlo 2 nnlo quark ALL STD
nnlo 3 nlo  quark ALL STD
nnlo 3 nnlo gluon ALL STD
nnlo 3 nnlo quark ALL STD
nnlo 4 nnlo nsq   NSQ NSQ
nnlo 4 nnlo nsqb  ALL STD
nnlo 4 nnlo ps    ALL STD
nnlo 4 nnlo gluon ALL STD
nnlo 4 nnlo quark ALL STD
nnlo 5 nnlo quark ALL STD
nnlo 6 nnlo quark ALL HIGH
"
# scale-variation tables (Q2 = 25, all channels, mu = Q/2, Q, 2Q): proc order
SCALES="1 nnlo  4 lo  4 nlo  4 nnlo  5 lo  5 nlo  5 nnlo  6 lo  6 nlo  6 nnlo"

# dis.ex -process names of the process numbers used in the table names
process_of() { case "$1" in 1) echo 0m ;; 2) echo lp_1m3m ;; 3) echo lp_0m2m ;; 4) echo 1m ;; 5) echo 2m ;; 6) echo 3m ;; esac; }
q2list() { if [[ "$1" == ALL ]]; then echo "${Q2_ALL}"; else echo "${Q2_NSQ}"; fi; }
vegas_of() { eval echo "\${VEGAS_$1}"; }

# 80 points, log-uniform in x from 1e-4 to 10^-0.05, written as awk prints them (%.6g), as in the published tables
XGRID="$(awk 'BEGIN{for (i = 0; i < 80; i++) print 10^(-4.0 + i*((-0.05+4.0)/79.0))}')"

# ------------------------------------------------------------------ data
make_joblist() {
  local d p ord ch q2s vg extra obs q2 x proc vegas xmu o
  echo "${TABLES}" | while read -r d p ord ch q2s vg extra; do
    [[ -z "${d}" ]] && continue
    proc=$(process_of "${p}"); q2s=$(q2list "${q2s}")
    for obs in ${OBS}; do
      vegas=$(vegas_of "${vg}")
      for o in ${extra}; do [[ "${o%%:*}" == "${obs}" ]] && vegas=$(vegas_of "${o#*:}"); done
      for q2 in ${q2s}; do for x in ${XGRID}; do
      echo "pt_proc${p}_${ord}_${obs}_${ch}_Q2_${q2}_xbj_${x} -process ${proc} -corr ${ord} -observable ${obs}" \
           "${COMMON} -myQ2 ${q2} -myxbj ${x} -isolate_channel ${ch} ${vegas}"
      done; done
    done
  done
  set -- ${SCALES}
  while [[ $# -gt 0 ]]; do
    p=$1; ord=$2; shift 2
    proc=$(process_of "${p}")
    if [[ "${ord}" != nnlo ]]; then vegas="${VEGAS_SC1}"; elif [[ "${p}" == 1 ]]; then vegas="${VEGAS_SC0}"
    else vegas="${VEGAS_SC2}"; fi
    for obs in ${OBS}; do for x in ${XGRID}; do for xmu in 0.5 1.0 2.0; do
      echo "sc_proc${p}_${ord}_${obs}_Q2_25_xbj_${x}_xmu_${xmu} -process ${proc} -corr ${ord} -observable ${obs}" \
           "${COMMON} -myQ2 25 -myxbj ${x} -isolate_channel all -xmuR ${xmu} -xmuF ${xmu} ${vegas}"
    done; done; done
  done
}

triplet() {     # result error chi2 of a run (nan if missing)
  local log="${out}/logs/$1.log"
  if [[ -f "${log}" ]]; then
    LC_ALL=C awk '/# Result:/{r=$3} /# Error:/{e=$3} /# Chi2\/Iteration:/{c=$3} END{print r, e, c}' "${log}"
  else
    echo "missing: $1" >&2
    echo nan nan nan
  fi
}

assemble_tables() {
  local d p ord ch q2s vg obs q2 x f r e c r1 e1 c1 r2 e2 c2 r3 e3 c3
  mkdir -p "${out}"/data/{lo,nlo,nnlo,scales}
  echo "${TABLES}" | while read -r d p ord ch q2s vg extra; do
    [[ -z "${d}" ]] && continue
    for obs in ${OBS}; do
      f="${out}/data/${d}/coeff_proc${p}_${ord}_${obs}_${ch}_all.dat"
      echo "# proc corr obs channel color Q2 xbj result error chi2" > "${f}"
      for q2 in $(q2list "${q2s}"); do for x in ${XGRID}; do
        read -r r e c <<< "$(triplet "pt_proc${p}_${ord}_${obs}_${ch}_Q2_${q2}_xbj_${x}")"
        printf "%s %s %s %s %s %.12g %.12g %.16e %.16e %.16e\n" "${p}" "${ord}" "${obs}" "${ch}" all "${q2}" "${x}" \
               "${r}" "${e}" "${c}" >> "${f}"
      done; done
    done
  done
  set -- ${SCALES}
  while [[ $# -gt 0 ]]; do
    p=$1; ord=$2; shift 2
    for obs in ${OBS}; do
      f="${out}/data/scales/coeff_proc${p}_${ord}_${obs}_all_scales.dat"
      echo "# proc corr obs color Q2 xbj r_mu0p5 e_mu0p5 r_mu1 e_mu1 r_mu2 e_mu2 c2_mu0p5 c2_mu1 c2_mu2" > "${f}"
      for x in ${XGRID}; do
        read -r r1 e1 c1 <<< "$(triplet "sc_proc${p}_${ord}_${obs}_Q2_25_xbj_${x}_xmu_0.5")"
        read -r r2 e2 c2 <<< "$(triplet "sc_proc${p}_${ord}_${obs}_Q2_25_xbj_${x}_xmu_1.0")"
        read -r r3 e3 c3 <<< "$(triplet "sc_proc${p}_${ord}_${obs}_Q2_25_xbj_${x}_xmu_2.0")"
        echo "${p} ${ord} ${obs} all 25 ${x} ${r1} ${e1} ${r2} ${e2} ${r3} ${e3} ${c1} ${c2} ${c3}" >> "${f}"
      done
    done
  done
}

if [[ "${stage}" != plots ]]; then
  [[ -x "${exe}" ]] || { echo "no executable ${exe}: run ./configure and make first"; exit 1; }
  mkdir -p "${out}/logs" "${out}/work"
  make_joblist > "${out}/joblist.txt"
  echo "$(wc -l < "${out}/joblist.txt" | tr -d ' ') dis.ex runs, ${jobs} in parallel (finished runs are skipped)"
  # one line per run; the line is split into words by the shell of each worker
  tr '\n' '\0' < "${out}/joblist.txt" | xargs -0 -n 1 -P "${jobs}" bash -c 'bash "$0" --point "$1" "$2" $3' "$0" "${out}" "${exe}"
  assemble_tables
  echo "tables in ${out}/data"
fi

# ------------------------------------------------------------------ figures
# for each Q2 of the first existing table: paste the x-sorted rows of all tables at that Q2 side by side into
# base_Q2_<Q2>.dat (the tables need not have the same Q2 values; a missing table gives empty columns)
merge_split() {   # base Q2-column file...
  local base="$1" col="$2" q f i parts first=""
  shift 2
  for f in "$@"; do [[ -z "${first}" && -f "${f}" ]] && first="${f}"; done
  for q in $(grep -v '^#' "${first}" | awk -v c="${col}" '{print $c}' | sort -gu); do
    parts=""
    i=0
    for f in "$@"; do
      i=$((i+1))
      if [[ -f "${f}" ]]; then
        grep -v '^#' "${f}" | awk -v c="${col}" -v q="${q}" '$c == q' | sort -g -k$((col+1)),$((col+1)) \
          > "${base}.part${i}"
      else
        : > "${base}.part${i}"
      fi
      parts="${parts} ${base}.part${i}"
    done
    paste ${parts} > "${base}_Q2_${q}.dat"
    rm -f ${parts}
  done
}

make_plot() {   # comparison order observable channel label gnuplot-settings
  local cmp="$1" ord="$2" Fi="$3" ch="$4" label="$5" other="$6"
  local D="${out}/data/${ord}" tex="split_${ord}_${Fi}_${ch}" n gp
  case "${cmp}" in
    4vs2)   tex="${tex}_n1";   n=2
            merge_split "${Fi}_${ord}_${ch}" 6 "${D}/coeff_proc4_${ord}_${Fi}_${ch}_all.dat" \
              "${D}/coeff_proc2_${ord}_${Fi}_${ch}_all.dat" ;;
    1vs3)   tex="${tex}_n0";   n=2
            merge_split "${Fi}_${ord}_${ch}" 6 "${D}/coeff_proc1_${ord}_${Fi}_${ch}_all.dat" \
              "${D}/coeff_proc3_${ord}_${Fi}_${ch}_all.dat" ;;
    4p6vs2) tex="${tex}_n1n3"; n=3
            merge_split "${Fi}_${ord}_${ch}" 6 "${D}/coeff_proc4_${ord}_${Fi}_${ch}_all.dat" \
              "${D}/coeff_proc6_${ord}_${Fi}_quark_all.dat" "${D}/coeff_proc2_${ord}_${Fi}_${ch}_all.dat" ;;
    1p5vs3) tex="${tex}_n0n2"; n=3
            merge_split "${Fi}_${ord}_${ch}" 6 "${D}/coeff_proc1_${ord}_${Fi}_${ch}_all.dat" \
              "${D}/coeff_proc5_${ord}_${Fi}_${ch}_all.dat" "${D}/coeff_proc3_${ord}_${Fi}_${ch}_all.dat" ;;
  esac
  gp="ord='${ord}'; Fi='${Fi}'; ch='${ch}'; outfile='${tex}.tex'; numcomp=${n}; ${other}"
  if [[ "${Fi}" == F2 ]]; then
    gp="${gp}; set ylabel '\\large ${label}' offset -2; set lmargin at screen 0.19; set rmargin at screen 0.97"
  else
    gp="${gp}; set ylabel ''; set lmargin at screen 0.13; set rmargin at screen 0.91"
  fi
  gnuplot -e "${gp}" "${here}/plot_macro_split.gpl"
  pdflatex -interaction=batchmode "${tex}.tex" > /dev/null
  rm -f "${tex}.tex" "${tex}.aux" "${tex}.log" "${tex}-inc.pdf" "${Fi}_${ord}_${ch}"_Q2_*.dat
  echo "  ${tex}.pdf"
}

make_plot_scales() {   # observable Q2   (there are no proc 1 tables at LO and NLO: those columns stay empty)
  local Fi="$1" Q2="$2" ord S="${out}/data/scales"
  for ord in lo nlo nnlo; do
    merge_split "out_tmp_${ord}" 5 "${S}/coeff_proc1_${ord}_${Fi}_all_scales.dat" \
      "${S}/coeff_proc4_${ord}_${Fi}_all_scales.dat" "${S}/coeff_proc5_${ord}_${Fi}_all_scales.dat" \
      "${S}/coeff_proc6_${ord}_${Fi}_all_scales.dat"
  done
  paste "out_tmp_lo_Q2_${Q2}.dat" "out_tmp_nlo_Q2_${Q2}.dat" "out_tmp_nnlo_Q2_${Q2}.dat" \
    > "out_${Fi}_all_scales_Q2_${Q2}.dat"
  gnuplot -e "Fi = '${Fi}'; Q2 = '${Q2}'; putalpha = 'yes'" "${here}/plot_macro_scales.gpl"
  pdflatex -interaction=batchmode test.tex > /dev/null
  mv test.pdf "res_scales_${Fi}.pdf"
  rm -f test.tex test-inc.pdf test.aux test.log out_tmp_*.dat "out_${Fi}_"*.dat
  echo "  res_scales_${Fi}.pdf"
}

if [[ "${stage}" != data ]]; then
  command -v gnuplot > /dev/null || { echo "gnuplot not found (needed for the figures)"; exit 1; }
  command -v pdflatex > /dev/null || { echo "pdflatex not found (needed for the figures)"; exit 1; }
  mkdir -p "${out}/plots"
  cd "${out}/plots"
  echo "figures in ${out}/plots:"
  br="key_pos='bottom right Left reverse'; key_coord='0.9, 0.05'"
  make_plot 4vs2   lo   F2 quark "Quark 1\$m\$" ""
  make_plot 4vs2   lo   FL quark "Quark 1\$m\$" "set yrange [-0.38:0.5]"
  make_plot 4vs2   lo   F3 quark "Quark 1\$m\$" ""
  make_plot 4vs2   nlo  F2 quark "Quark 1\$m\$" "${br}"
  make_plot 4vs2   nlo  FL quark "Quark 1\$m\$" ""
  make_plot 4vs2   nlo  F3 quark "Quark 1\$m\$" "${br}"
  make_plot 4vs2   nlo  F2 gluon "Gluon 1\$m\$" ""
  make_plot 4vs2   nlo  FL gluon "Gluon 1\$m\$" ""
  make_plot 4vs2   nlo  F3 gluon "Gluon 1\$m\$" "${br}"
  make_plot 4p6vs2 nnlo F2 nsq   "NS Quark 1\$m\$ + 3\$m\$" "${br}"
  make_plot 4p6vs2 nnlo FL nsq   "NS Quark 1\$m\$ + 3\$m\$" ""
  make_plot 4p6vs2 nnlo F3 nsq   "NS Quark 1\$m\$ + 3\$m\$" "${br}"
  make_plot 4vs2   nnlo F2 nsqb  "NS Anti-Quark 1\$m\$" "${br}"
  make_plot 4vs2   nnlo FL nsqb  "NS Anti-Quark 1\$m\$" "${br}"
  make_plot 4vs2   nnlo F3 nsqb  "NS Anti-Quark 1\$m\$" "${br}"
  make_plot 1p5vs3 nnlo F2 quark "NS Quark 0\$m\$ + 2\$m\$" "${br}"
  make_plot 1p5vs3 nnlo FL quark "NS Quark 0\$m\$ + 2\$m\$" "${br}"
  make_plot 1p5vs3 nnlo F3 quark "NS Quark 0\$m\$ + 2\$m\$" "key_pos='bottom left Left reverse'; key_coord='0.05, 0.05'"
  make_plot 4vs2   nnlo F2 ps    "PS Quark 1\$m\$" "${br}"
  make_plot 4vs2   nnlo FL ps    "PS Quark 1\$m\$" "${br}"
  make_plot 4vs2   nnlo F3 ps    "PS Quark 1\$m\$" ""
  make_plot 1vs3   nnlo F2 gluon "Gluon 0\$m\$" ""
  make_plot 1vs3   nnlo FL gluon "Gluon 0\$m\$" "${br}"
  make_plot 4vs2   nnlo F2 gluon "Gluon 1\$m\$" "key_coord='0.9,0.98'"
  make_plot 4vs2   nnlo FL gluon "Gluon 1\$m\$" ""
  make_plot 4vs2   nnlo F3 gluon "Gluon 1\$m\$" "${br}"
  make_plot_scales F2 25
  make_plot_scales FL 25
  make_plot_scales F3 25
fi
