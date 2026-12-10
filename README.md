# ccdis-massive-nnlo

Monte Carlo (Vegas) code for charged-current deep-inelastic scattering with a massive quark in the final state,
up to NNLO in QCD, i.e. charm production in neutrino and antineutrino DIS. It uses the analytic NNLO massive coefficient functions of

> F. Caola, G. Gambuti, M. Link, *Analytic results for heavy-quark contributions to charged-current DIS at NNLO*,
> arXiv:2606.21702.

Please cite that paper if you use this code.

Authors: Fabrizio Caola, Giulio Gambuti, Martin Link.

## Requirements

- A Fortran compiler (gfortran)
- [LHAPDF 6](https://lhapdf.hepforge.org)

## Build and test

```
cp nsc-mc.cfg my.cfg        # set the compiler and the LHAPDF installation prefix
./configure --cfg=my.cfg
make -j 8
tests/run_tests.sh -j 8     # needs the LHAPDF set NNPDF40_nnlo_pch_as_01180_nf_3
```

`nsc-mc-macos.cfg` is an example for macOS/arm64 with Homebrew gfortran. `make clean` removes the build.

The test suite runs 42 short integrations and compares them with `tests/reference.txt`. They cover processes 1–6,
all orders, observables and channels, scale variations, full phase-space integration and the main options. With the
default flags (`-ffp-contract=off`) and the same compiler the results are identical to the reference. Other
compilers or libm versions can differ in the last digits, which Vegas amplifies; the relative tolerance is 1e-8
for the result and 1e-6 for the error estimate.

`tests/ancillary/run.sh` checks every coefficient-function routine pointwise against 30-digit values computed from
the arXiv:2606.21702 ancillary files (delta, plus and regular parts of c2, cL, c3 at 135 points and three scales; see
`tests/ancillary/README.md`). It takes a few seconds and needs no Mathematica.

## Run

`dis.ex` is driven by command-line flags (`-flag value`). `./dis.ex --help` prints every flag with its default.
Unknown flags are an error. An example, the NNLO correction to the reduced cross section at one (x, Q²) point:

```
./dis.ex -process 1m -corr nnlo -observable xsec -myxbj 0.1446 -myQ2 20 -ecoll 16.632 -mc 1.51 \
         -pdf CT14nnlo_NF3 -alphas_from_pdf 1 -scale_choice 0 -withCKM 1 -units pb
```

- `-process` selects what is computed. The labels count the massive quark lines, as in the paper:
  - `1m`: one massive quark, nu N -> c + X (nubar N -> cbar + X) with nf = 3; the main process and the default.
  - `0m`: the massive-quark virtual correction to massless CC DIS (nf = 4).
  - `2m`, `3m`: the NNLO two-mass and three-mass contributions.
  - `lp_1m3m`, `lp_0m2m`: Bluemlein's leading-power NNLO coefficients (H-type and L-type), the small-mass
    approximations of 1m + 3m and of 0m + 2m.
- `-corr lo|nlo|nnlo` returns the correction of that order alone, not the cumulative sum.
- `-observable F2|FL|F3|xsec`: F2, F_L, F3 or the reduced cross section.
- `-beam nu|nubar`: incoming neutrino (W+ exchange, the default) or antineutrino (W- exchange), for every process.
  For the antineutrino the PDFs are charge-conjugated (q <-> qbar; gluon and pure-singlet luminosities are
  unchanged) and F3 changes sign, F3^{W-} = -F3^{W+}(q <-> qbar), Eqs. (6.4)-(6.10) of arXiv:2606.21702. The
  reduced cross section has -y(2-y) x F3 for the antineutrino, Eq. (2.13).
- The old numeric forms `-proc_id 1..6` and `-imode 1..4` are still accepted.
- `-myxbj`/`-myxr` and `-myQ2` fix a kinematic point. Without them the full (x, Q²) phase space is integrated,
  with Q² ≥ `-Q2min` (default 1 GeV²); a fixed `-myQ2` is not subject to `-Q2min`.
- `-ecoll` is the true hadronic sqrt(s) = sqrt(m_p² + m_e² + 2 m_p E).
- `-isolate_channel all|nsq|nsqb|ps|gluon|quark` selects partonic channels.
- The result is printed at the end of the output (`# Result:`, `# Error:`, `# Chi2/Iteration:`). At LO at a fixed
  point the integrand is constant and the error is 0.
- Flag values (e.g. `-pdf` set names) may be up to 200 characters; longer values are an error.

## Reproducing the figures of arXiv:2606.21702

```
paper_plots/reproduce_paper_plots.sh -j 16
```

This computes every point of the coefficient-function figures from scratch: F2, F_L and xF3 per channel compared
with the leading-power approximation, and the scale-variation figure. It writes the data tables to
`paper_plots/output/data` and the figures to `paper_plots/output/plots`.
- The data step is about 45,000 short runs, roughly 110 CPU hours. It can be interrupted and restarted.
- `--data-only` and `--plots-only` run one of the two steps.
- The figures need gnuplot (cairolatex terminal) and pdflatex.

Two differences from the published figures are expected:
- The NNLO non-singlet quark coefficient function has since received a threshold fix. The published NNLO
  non-singlet-quark figures (1m + 3m) and the NNLO scale-variation figure were made before it and change.
- The Vegas integrator has been improved, so points agree with the published values within their errors, not
  digit by digit.

## Code layout

```
src/main.f90         program: reads the flags, initialises LHAPDF, runs Vegas, prints the result
src/params.f90       all flags (with the --help text) and derived parameters
src/integrand.f90    the integrand: Q2 and x sampling, scales, PDFs and luminosities, alpha_s, and the
                     coefficient functions combined into F2/FL/F3 or the reduced cross section
src/coeff/           the coefficient functions; mod_coeff_fcts.f90 dispatches on order, process and channel
src/vegas.f90        Vegas integrator
src/parser.f90       command-line parser
src/kinds.f90        kind, constants, is_nan
tests/               test suite
paper_plots/         reproduction of the paper's figures
```

## Numerical implementation

The NNLO coefficient functions are evaluated from their analytic form, with no external polylogarithm library. The
five square-root master structures (ancillary file `sqrtmast.m` of the paper) use an analytic Li3/Li2/log form with real arguments. Near threshold, T_g1 and T_q1 vanish like u² and every closed
form cancels in double precision, so there they come from power series. The series coefficients are built once per
z = m²/Q² from the exact derivative.

The 61 GPLs of the partonic variable t = 1 - y_r in the 1m fillers (weights 1-3; letters 0, ±1, 1+z, 1+1/z,
-(1+z)/z, 1+2z) do not use HandyG either. Each is written in Li3, Li2 and log of real arguments, fitted at the
level of the symbol, with every term vanishing at t = 0 and when the letters that grow with z (1+1/z, -(1+z)/z at
small z; 1+z, 1+2z at large z) go to infinity; where a term cannot vanish by itself it enters as a difference
Li_n(f) - Li_n(f_limit), evaluated stably. Nine words have one form for z < 1 and one for z >= 1. Only at the
singular point t = 0, where a word vanishes like t^k and no closed form can avoid a relative cancellation of order
t^(k-1), are power series in t used (t <= 0.2). The closed forms are not tuned beyond z = 1e3 (Q2 < m^2/1000, outside the scope of this code).

Against 30-digit references the GPLs are accurate to ≤ 8e-10 for 1e-4 ≤ z ≤ 10, ≤ 2e-8 for z = 1e-5 and ≤ 2e-7
for 10 < z ≤ 1e3 (HandyG: up to ~1e-5). In the coefficient functions they are far more accurate than HandyG close to
threshold (1 - x ≤ 1e-7), where HandyG makes the nsqb and ps coefficients wrong by O(1) or more. A 1m NNLO point
is 6-22 times faster than with HandyG.

Near threshold the exact NNLO 1m non-singlet quark coefficient loses digits (cancellations between terms with
1/z^3, 1/z^4). For y_r < z/4 (z ≤ 1) its regular term comes from a threshold series instead,
sum_{k≤24} sum_j d_kj(z) (y_r/z)^k log^j(y_r), generated from the ancillary file (`mod_nsq_threshold`; coefficients
computed once per z). It converges like (y_r/z)^k and equals the exact expression to ≤ 1e-12 for y_r ≤ z/4. For
z > 1 an order-3 expansion is used for y_r < 1e-3 (≤ 4e-11 there).

Q² < m² (z > 1) is supported: terms with a branch cut at z = 1 are evaluated at z + i0 in complex arithmetic and
their real part is taken. All coefficient functions except 3m (whose series cover Q ≳ 5 GeV) are checked against
the ancillary files up to z = 100 (`tests/ancillary`).

The 0m coefficients contain sqrt(1-4z); for z ≥ 1/4 (Q² ≤ 4m²) it is imaginary and the quark delta term is evaluated
in complex arithmetic (its total is real).

The Bluemlein and 0m coefficients use harmonic polylogarithms (letters 0, ±1) of weight ≤ 3 from `mod_hpl`
(closed forms, series at t ≤ 0.2; accurate to ≤ 4e-12), the 2m and 3m ones only Li2 and Li3.

The GPLs of z alone (letters 0, ±1, -1/2, weights 1-4, computed once per z; `mod_zgpl`) come from a power series
with log z terms at |z| ≤ 0.1, continued to z by Taylor series of dG(a,w;z)/dz = G(w;z)/(z-a), each step within 0.3
of the distance to the nearest singular point. For z > 1 the path passes above z = 1, which gives z + i0; the 0m GPLs
of sqrt(1-4z) (imaginary for z > 1/4) are continued along the imaginary axis. Against 30-digit references they are
accurate to ≤ 3e-13 for 1e-6 ≤ z ≤ 1e3.

The modules `src/coeff/mod_sqrtmast_classical.f90`, `mod_tg1_series.f90`, `mod_tq1_series.f90`,
`mod_xgpl_classical.f90`, `mod_xgpl_series.f90`, `mod_hpl.f90`, `mod_nsq_threshold.f90` and `mod_polylogs_real.f90` are generated; do not edit them by hand.

**Accuracy:** checked against 40–50-digit references at 216 points, with partonic x down to 1 − 1e-8 and z from
2e-4 to 1e3:
- T_g1 is accurate to ≤ 2e-9 and T_q1 to ≤ 4e-13.
- RV, RR and T_q2 are accurate to ≤ 1e-9 for 1 − x ≥ 1e-4. Their accuracy degrades very close to threshold.

## Version history

**v1.4.1** (2026-12-10): input fixes reported by Juan Rojo.
- `-pdf`: set names were truncated to 30 characters without a warning, which could silently load a different set
  (e.g. `NNPDF40_nnlo_pch_as_01180_nf_3_<suffix>` loaded `NNPDF40_nnlo_pch_as_01180_nf_3`). Flag values now take up
  to 200 characters, and a longer value (command line or `-f` file) stops with an error.
- `-Q2min` (default lowered from 4 to 1 GeV²) is only the lower limit of the Q² integration. With a fixed `-myQ2`
  below it the result was silently 0; now the point is computed.
- Exact results get error 0: at LO with fixed Q² and x the integrand is constant, and Vegas printed |result|/sqrt(It)
  as the error. With `-myQ2` and `-myxr` at LO (no integration variable) the integrand is evaluated once.
- Results are unchanged, except for Q²-integrated runs that relied on the old default `-Q2min 4` (pass `-Q2min 4`
  to reproduce them). `tests/reference.txt`: error 0 for the LO fixed-point cases, two new cases.

**v1.4.0** (2026-12-10): antineutrino beams.
- `-beam nu|nubar`: antineutrino beams (W- exchange) for all processes and observables (see Run). The default
  `-beam nu` is unchanged bit for bit; with `-gridfile auto` antineutrino grids get the suffix `_nubar`.
- `tests/cases.txt`: antineutrino cases.

**v1.3.0** (2026-12-02): no external polylogarithm library; LHAPDF is the only dependency.
- No external polylogarithm library: the GPLs of z alone (formerly HandyG) come from `mod_zgpl` (series at small z,
  Taylor continuation along a path; ≤ 3e-13, HandyG was off by up to 7e-10 at small z). LHAPDF is the only
  dependency; drop the HANDYG line from existing configuration files (it is ignored). Results change by ≤ 7e-13;
  `tests/reference.txt` is regenerated.
- 3m: at exactly x_r3 = 3/4 the threshold series was used instead of the y_r expansion (a single point).
- `mod_nsq_threshold.f90` is compiled with -O1 (seconds instead of minutes; results unchanged).
- `tests/ancillary` also covers Q² < m² (z = 1.5 ... 100) and the threshold region on both sides of the switches.

## License

GPL-3.0-or-later, see `LICENSE`.
