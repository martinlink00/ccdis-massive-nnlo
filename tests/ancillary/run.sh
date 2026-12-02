#!/usr/bin/env bash
# Checks every coefficient-function routine against the arXiv:2606.21702 ancillary files: builds coeff_eval against
# the objects of the built repository (./configure and make first), evaluates the points of points.txt and compares
# with reference.txt (30-digit values from the ancillary files, see README.md). No Mathematica needed.
set -eu
here="$(cd "$(dirname "$0")" && pwd)"; top="${here}/../.."
get() { sed -n "s/^$1 *= *//p" "${top}/makefile.inc"; }
FC=$(get FC); FFLAGS=$(get FFLAGS)
objs=""
for n in kinds parser params vegas mod_polylogs_real mod_polylog_diff mod_sqrtmast_classical mod_tg1_series \
  mod_tq1_series mod_xgpl_classical mod_xgpl_series mod_hpl mod_zgpl mod_gpls mod_nsq_threshold mod_cis_lo_1 mod_cis_nlo_1 \
  mod_cis_nnlo_0 mod_cis_nnlo_1 mod_3mexp mod_cis_nnlo_2 mod_cis_nnlo_3; do objs="${objs} ${top}/obj/${n}.o"; done
work="$(mktemp -d)"; trap 'rm -rf "${work}"' EXIT
${FC} ${FFLAGS} -I"${top}/obj" -J "${work}" "${here}/coeff_eval.f90" ${objs} -o "${work}/coeff_eval"
"${work}/coeff_eval" "${here}/points.txt" > "${work}/code.txt"
python3 "${here}/compare.py" "${work}/code.txt" "${here}/reference.txt"
