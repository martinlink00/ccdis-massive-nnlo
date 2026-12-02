"""Compare the coefficient functions of the code (coeff_eval output) with the arXiv:2606.21702 ancillary files
(reference.txt from generate_reference.wls).   python3 compare.py code.txt reference.txt

Conventions: the code's c3 carries an extra 1/(1 + n^2 z) (n = number of masses; none for 0m); the references are
coefficients of LL^0, LL^1, LL^2 and are combined at the code's LL.
Error of a value: |code - ref| / max(|ref|, 1e-3 S), S = max |ref| of that routine, coefficient (c2, cL, c3) and
component (delta, plus, regular) over all xr at the same z, so values that are small by cancellation (at threshold,
or where a coefficient crosses zero) are measured against the typical size.
3m: the ancillary files give two series, small-mass (used by the code for xr3 < 3/4) and threshold + small-mass
(used for xr3 > 1 - z^2). In between the code uses a third (yr) expansion that is not in the ancillary files, so
that region is not checked; 3m is also checked only for z <= 0.09 (Q >= 5 GeV at mc = 1.5), its stated range."""
import sys, math, collections

# tolerance per routine; the comments give the limiting effect
TOL = {
    'LO_q1': 1e-12, 'NLO_q1': 1e-9, 'NLO_g1': 1e-11, 'NNLO_q0': 1e-10, 'NNLO_g0': 1e-10,
    'NNLO_q1_ns': 1e-10, 'NNLO_q1_ps': 1e-8, 'NNLO_g1': 1e-8,
    'NNLO_q1_nsb': 1e-4,   # small xr: the analytic form amplifies double-precision rounding by ~1/xr^2 (1e-5 at 1e-4)
    'NNLO_q2': 1e-5,       # small xr and small z (8e-7 at xr = 1e-4, z = 2e-4), same reason
    'NNLO_q3': 1e-6,       # the series as truncated in the code vs the ancillary files (1e-7)
}
NM = {'LO_q1': 1, 'NLO_q1': 1, 'NLO_g1': 1, 'NNLO_q0': 0, 'NNLO_g0': 0, 'NNLO_q1_ns': 1, 'NNLO_q1_nsb': 1,
      'NNLO_q1_ps': 1, 'NNLO_g1': 1, 'NNLO_q2': 2, 'NNLO_q3sm': 3, 'NNLO_q3thsm': 3}
OBS, COMP = ['c2', 'cL', 'c3'], ['delta', 'plus', 'regular']
ref = {}
for l in open(sys.argv[2]):
    w = l.split()
    ref[(w[0], float(w[1]), float(w[2]))] = [float(v) for v in w[3:]]
rows = []
for l in open(sys.argv[1]):
    w = l.split()
    lab = w[0]; base = lab.replace('_split', '')
    xr, z, LL = map(float, w[1:4]); f = [float(v) for v in w[4:]]
    if base == 'NNLO_q3':
        if z > 0.09 or 0.75 <= xr <= 1 - z*z: continue
        key = ('NNLO_q3sm' if xr < 0.75 else 'NNLO_q3thsm', xr, z)
    else:
        key = (base, xr, z)
    if key not in ref: continue
    r = ref[key]
    for o in range(3):
        fac = 1/(1 + NM[key[0]]**2*z) if (o == 2 and NM[key[0]] > 0) else 1.0
        for c in range(3):
            i = 9*o + 3*c
            rows.append((lab, base, xr, z, LL, o, c, f[3*o + c], fac*(r[i] + r[i+1]*LL + r[i+2]*LL*LL)))
scale = collections.defaultdict(float)
for lab, base, xr, z, LL, o, c, fv, rv in rows:
    scale[(lab, z, o, c)] = max(scale[(lab, z, o, c)], abs(rv))
worst = collections.defaultdict(lambda: (0.0, None)); nfail = collections.Counter(); ntot = collections.Counter()
for lab, base, xr, z, LL, o, c, fv, rv in rows:
    e = abs(fv - rv)/max(abs(rv), 1e-3*scale[(lab, z, o, c)], 1e-300)
    if math.isnan(fv): e = math.inf
    ntot[lab] += 1
    if e > TOL[base]: nfail[lab] += 1
    if e >= worst[lab][0]: worst[lab] = (e, (xr, z, LL, OBS[o], COMP[c], fv, rv))
print('%-18s %6s %5s %9s %9s  worst at (xr, z, LL, coefficient)' % ('routine', 'values', 'fail', 'max err', 'tolerance'))
for lab in sorted(ntot):
    e, wv = worst[lab]
    print('%-18s %6d %5d %9.1e %9.0e  (%.6g, %.4g, %+.2f, %s %s): code %.10g ref %.10g'
          % (lab, ntot[lab], nfail[lab], e, TOL[lab.replace('_split', '')], *wv))
nf = sum(nfail.values())
print('PASS' if nf == 0 else 'FAIL (%d values)' % nf)
sys.exit(1 if nf else 0)
