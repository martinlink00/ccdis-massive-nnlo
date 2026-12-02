# Check against the arXiv:2606.21702 ancillary files

`run.sh` evaluates every coefficient-function routine (LO, NLO quark and gluon; NNLO 0m, 1m non-singlet quark,
non-singlet antiquark, pure singlet, gluon, 2m, 3m) at the points of `points.txt` and at LL = 0, ±log 4, separately
for the delta, plus and regular parts of c2, cL and c3, and compares with `reference.txt`. The NNLO 1m routines are
also called through the single-channel path (`-isolate_channel`). Build the code first (`./configure`, `make`).

    tests/ancillary/run.sh

`reference.txt` holds 30-digit values computed directly from the ancillary files (`generate_reference.wls`:
Mathematica, with the GPLs evaluated by GiNaC's ginsh at 50 digits; GPLs of an imaginary argument, which occur for 0m
at z > 1/4, by numerical integration). To regenerate it:

    wolframscript -file tests/ancillary/generate_reference.wls ANC_DIR tests/ancillary/points.txt tests/ancillary/reference.txt

where ANC_DIR holds the ancillary files of arXiv:2606.21702.

Points (242): xr from 1e-4 to 1 - 1e-6 at z = mc^2/Q2 for Q2 = 3 ... 1e4 GeV2 (mc = 1.5) and at z = 1.5, 3, 10, 30,
100 (Q2 below mq^2), z from 0.2 to 1 across the 0m threshold z = 1/4, and yr/z (z < 1) or yr*z (z > 1) from 0.02
to 0.4 and beyond, across the switches to the non-singlet threshold expansions.

Tolerances (relative, against the typical size of the coefficient at that z, see `compare.py`): 1e-12 to 1e-8 for
most routines. Two are limited by double precision itself: the 1m non-singlet antiquark coefficient (cL) and the 2m
coefficient at small xr, where the analytic expressions amplify the rounding of their functions by ~1/xr^2 (1e-5 and
8e-7 at xr = 1e-4). 3m is checked where the code uses the two series of the ancillary files (xr3 < 3/4 and
xr3 > 1 - z^2) and for z <= 0.09; in between the code uses a further expansion in yr that is not in the ancillary
files.
