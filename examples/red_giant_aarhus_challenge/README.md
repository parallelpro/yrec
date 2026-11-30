# The Aarhus Red Giants Challenge with YREC

The Aarhus Red Giants Challenge compared nine stellar evolution codes on red-giant-branch models computed with
the same input physics and constants, at fixed mass and radius:

- **Paper I**, Silva Aguirre et al. 2020, A&A 635, A164: tracks and structure.
- **Paper II**, Christensen-Dalsgaard et al. 2020, A&A 635, A165: oscillation frequencies.
- The technical note and all the codes' files: https://github.com/vaguirrebkoch/aarhus_RG_challenge.

YREC took part with its 2017 version (the files tagged `YRE`). This example runs the challenge again with the
current YREC and redraws the two papers' comparison figures: the other eight codes in grey, YREC's 2017 entry
in blue, this run in orange.

## Results (YREC 3fa1aaea, 2026-11-29)

**This YREC lands inside the spread of the nine codes** in luminosity, effective temperature, age, helium-core
mass and surface [C/N] at all eight comparison points, and in Δν_fit, ν_max, ΔΠ₁ and Δν_as for the
solar-calibrated giants (one Δν_as sits on the lower edge). Every model meets the challenge's convergence
criterion: the largest value is 2.7e-5, against the limit 2e-4.

| Calibration | this run | YREC 2017 | nine codes, lowest to highest |
|---|---|---|---|
| Solar radius: α_MLT | 2.0634 | 2.0388 | 1.950 to 2.074 |
| Solar radius: L/L☉, T_eff | 1.1961, 6044 K | 1.2073, 6058 K | 1.186 to 1.219, 6032 to 6073 K |
| RGB, 1.0 / 1.5 / 2.0 / 2.5 M☉: α_MLT | 2.0763 / 2.0765 / 2.0771 / 2.0636 | | |
| RGB: T_eff reached (K) | 4722.1 / 4914.1 / 4908.1 / 5041.0 | | targets 4722 / 4914 / 4908 / 5041 |

Solar-calibrated models (ages from X_c = 0.69, as in Paper I):

| Model | L/L☉: this run (2017), codes | T_eff (K) | Age (Gyr) |
|---|---|---|---|
| 1.0 M☉, 1 R☉ | 1.114 (1.124), 1.102 to 1.125 | 5937 (5951), 5922 to 5952 | 5.244 (5.307), 5.194 to 5.471 |
| 1.0 M☉, X_c = 1e-5 | 1.669 (1.713), 1.645 to 1.738 | 5933 (5947), 5921 to 5957 | 8.997 (9.136), 8.892 to 9.236 |
| 1.0 M☉, 7 R☉ | 21.70 (21.78), 21.17 to 22.21 | 4715 (4719), 4686 to 4742 | 11.541 (11.588), 11.491 to 11.750 |
| 1.0 M☉, 12 R☉ | 53.05 (53.23), 51.80 to 54.19 | 4503 (4507), 4476 to 4527 | 11.618 (11.666), 11.568 to 11.838 |
| 1.5 M☉, 7 R☉ | 25.45 (25.53), 24.95 to 26.05 | 4907 (4910), 4882 to 4935 | 2.612 (2.601), 2.563 to 2.634 |
| 1.5 M☉, 12 R☉ | 61.64 (61.81), 60.35 to 63.01 | 4675 (4678), 4650 to 4701 | 2.669 (2.659), 2.621 to 2.692 |
| 2.0 M☉, 10 R☉ | 51.67 (51.97), 50.63 to 52.79 | 4900 (4907), 4875 to 4926 | 0.971 (0.966), 0.927 to 0.974 |
| 2.5 M☉, 10 R☉ | 57.87 (58.16), 56.67 to 59.10 | 5041 (5047), 5014 to 5067 | 0.504 (0.501), 0.483 to 0.507 |

Seismic quantities of the solar-calibrated giants:

| Model | Δν_fit (μHz): this run (2017), codes | ΔΠ₁ (s) | Radial modes, rms difference from ASTEC |
|---|---|---|---|
| 1.0 M☉, 7 R☉ | 7.084 (7.090), 7.077 to 7.100 | 72.33 (73.14), 72.02 to 76.70 | 2.5e-4 (5.6e-4) |
| 1.0 M☉, 12 R☉ | 3.128 (3.131), 3.124 to 3.137 | 58.35 (58.96), 57.99 to 60.90 | 2.6e-4 (5.6e-4) |
| 1.5 M☉, 7 R☉ | 8.774 (8.785), 8.762 to 8.799 | 70.22 (71.05), 69.84 to 74.48 | 2.3e-4 (5.0e-4) |
| 1.5 M☉, 12 R☉ | 3.873 (3.876), 3.869 to 3.884 | 57.22 (57.89), 56.93 to 59.46 | 2.1e-4 (3.6e-4) |
| 2.0 M☉, 10 R☉ | 5.945 (5.948), 5.938 to 5.958 | 79.71 (79.01), 76.97 to 82.16 | 2.7e-4 (0.8e-4) |
| 2.5 M☉, 10 R☉ | 6.734 (6.738), 6.726 to 6.746 | 123.44 (123.31), 121.48 to 125.52 | 2.7e-4 (1.3e-4) |

`figures/summary.md` has every quantity against the nine codes; `figures/tables.md` is the papers' tables
with a column for this run.

**What changed since the 2017 YREC models.**
- **Period spacing.** At 1.0 and 1.5 M☉, ΔΠ₁ is 1.1% smaller than in 2017 and now 0.0 to 0.5% from ASTEC
  (2017: 1.0 to 1.6%).
- **First dredge-up.** Surface [C/N] at 1.0 and 1.5 M☉ is −0.216 and −0.433, 0.07 dex below the 2017
  values (−0.149, −0.368) and with GARSTEC, LPCODE, MESA, MONSTAR and YaPSI.
- **The centre.** The 2017 models had U = d ln m/d ln r above 3 at the innermost points (Paper II, Fig. A.5).
  The models now have U = 3 exactly at the innermost shell and below 3 from the second on: better, still not
  right at the first (see "Frequencies").
- **Luminosity and temperature** are 0.3 to 2.6% and 3 to 14 K lower at fixed radius, with a larger
  mixing length (2.063 against 2.039).

**Where this run is at the edge.**
- **The 1 M☉ main sequence is short.** The turn-off age, 8.997 Gyr, lies between ASTEC's (8.892) and the
  other eight codes' (9.055 to 9.236); the 2017 YREC gave 9.136. In Paper I's Fig. 3 this run's central
  hydrogen falls almost as fast as ASTEC's. On the giant branch the 1 M☉ ages are 0.4% above ASTEC's, at
  the young end of the codes; at 1.5 to 2.5 M☉ they are in the middle or upper half.
- **The correction factor f_Δν** is at or just below the lowest code's in five of the twelve giants, by up
  to 5e-4. The giants' Δν_fit is on the low side of the codes (0.1% below the median), while the
  solar-calibration model's, which f_Δν divides by, is at the median (135.92 μHz).

## Running it

```sh
make -C ../../src                      # build yrec
export GYRE_DIR=/path/to/gyre          # tested with GYRE 9.1.1; without it the frequencies are skipped
python3 run_challenge.py               # models and frequencies, about 20 minutes on a 12-core laptop
python3 make_figures.py                # the figures and tables (numpy, matplotlib)
```

- `run_challenge.py` needs only the Python standard library, and gfortran once, to make an EOS table.

- `run_challenge.py` has four stages, `--stage suncal solarcal teffcal gyre`; `--mass 100 150` limits the
  science cases; `--to-tip` continues each track up the giant branch after its last comparison point.
- `make_figures.py` needs the challenge's files. It clones the repository above into `data/` (765 MB) unless
  `--data` names a copy. It first recomputes a sample of the papers' published numbers from those files and
  prints the largest difference (see "The definitions are tested").
- Everything is written to `output/` (or `--out`):
  - `suncal/`, `solar_calibrated/`, `RGB_calibrated/`: tracks (`.track`), models (`.fgong`, and YREC's own
    `.profile`) and frequencies (`.fobs`) in the challenge's formats and names, with the code tag `YRN`;
  - `results.json`: the calibrations and every model's convergence;
  - `figures/`, `tables.md` (the papers' tables with a column for this run) and `summary.md`;
  - `work/`: every YREC and GYRE run's directory (1.5 GB; safe to delete afterwards).

## The input physics

`aarhus_inlist.template` is the deck. The technical note's section 2.1 against what this YREC can do:

| The note asks for | This run | |
|---|---|---|
| NACRE reaction rates (Angulo et al. 1999) | YREC's S-factor laws with S(0), S′(0), S″(0) fitted to NACRE's analytic rates: within 0.5% over 6–30 MK (pp chains) and 10–45 MK (CNO). `fit_nacre_rates.py` makes the values. | approximated |
| OPAL equation of state, 2005 | The OPAL 2005 tables (`use_opal2006_eos`) at the run's Z. The Z = 0.01715 table is made with the generator shipped in `input/eos/opal2006/base`. | as asked |
| OPAL opacities, GN93 mixture | `input/opacity/atomic/opal/GN93hz`. Below log T = 4.0–4.1: Ferguson et al. (2005), of which YREC ships only the GS98 mixture. | low-T mixture differs |
| Conductive opacities of Cassisi et al. (2007) | `condall06.d` | as asked |
| Grevesse & Noels (1993) mixture | C, N and O fractions of Z set to GN93's on the starting model (`mixture_change_mode = 1`, `'CUS'`); isotope ratios are the starting model's. | as asked |
| Mixing-length convection, Schwarzschild criterion | YREC's mixing-length theory; no overshoot, no semiconvection. | as asked |
| No diffusion, no mass loss | Both off; no rotation. | as asked |
| Eddington T(τ) atmosphere | `atm_choice = 0` | as asked |
| Start at the zero-age main sequence | From the deuterium-birthline starting model, rescaled; the track starts where X_c has fallen 0.0015 below its initial value. | see below |
| M☉, R☉, L☉, G of the note's section 1 | `solar_mass_cgs`, `solar_radius_cgs`, `solar_luminosity_cgs`, `G_cgs` | as asked |

Not fixed by the note: neutrino losses are Itoh et al. (1996); screening is YREC's weak and intermediate
screening; helium burning is Caughlan & Fowler (1988), which YREC cannot change. Numerical settings (solver
tolerances, zoning, timesteps) are those of the standard solar decks in `examples/run_standard_solar_model`.

## How the models are made

1. **Zero age.** Each star starts from a deuterium-birthline model (`startmodels/dbl`) rescaled to its mass and
   composition, with the GN93 mixture set, and is evolved through the pre-main sequence. The track starts at the
   model where X_c = X_0 − 0.0015. Ages in the files count from the birthline; the papers set their zero where
   X_c = 0.69, and the figures do the same for every code.
2. **Solar calibration.** A secant in α until R = 6.95508e10 cm (to 1e-5) at 4.57 Gyr after zero age, for
   1 M☉, X = 0.7, Z = 0.01715. The luminosity is not matched: the note fixes the composition instead.
3. **Models at the comparison points.** A model "at 7 R☉" must be a converged model, and the challenge
   requires |1 − (GM/R³)/(GM/R³)_target| ≤ 2e-4. YREC stops on age exactly but not on radius, so:
   - the track is run in segments, each stopping (on `log_g_lower_limit`) a little short of a comparison
     radius and storing its last model;
   - from that model the run is repeated with its end age moved, by a secant, until the last model's radius
     is within 1e-5 of the target (X_c = 1e-5 to 0.5% for the turn-off model). That model is written as FGONG.
4. **RGB calibration.** For each mass a secant in α, each trial a full track from zero age, until the model
   at the calibration radius has the note's T_eff to 0.2 K.

Two things in the driver work around YREC's behaviour on a restart:

- **A failed model stops YREC.** Now and then a model on the giant branch fails to converge, and YREC has no
  retry. The same step usually converges when the run is restarted from the last stored model, so the driver
  does that. When the restart fails at once, it runs five models with the convergence tolerances ten times
  looser and then returns to the standard ones (`Star.evolve`; the log counts both).
- **Timestep limits.** YREC drops its structure-based timestep limits once the centre is hot and L_grav < 0,
  which happens before the main sequence. A run restarted on the giant branch would keep them for good and
  take steps 25 times shorter, so restarts set `lstruct_time = .FALSE.`, the state the continuous run is in.

## Frequencies: GYRE in place of ADIPLS

Paper II computed every code's frequencies with ADIPLS. `frequencies.py` uses GYRE the same way: the model is
cut in the atmosphere at the paper's height (r/R = 1.0020, 1.0014, 1.0013 by mass; 1.00035 for the solar
calibration model), the outer boundary condition and the dependent variables are ADIPLS's (GYRE's `'JCD'`
for both), G is the model's, and GYRE's inertia is divided by 4π to match the challenge's definition.

How far that is from the paper's ADIPLS numbers was measured by running GYRE on other codes' FGONG files,
as written, and comparing with their published `fobs` files (`frequencies.validate_against_adipls`; radial
modes, 42 models of seven codes):

| Models | GYRE − ADIPLS, rms relative |
|---|---|
| after the bump (12 R☉), 14 models | 9e-7 to 4e-5 |
| before the bump (7 and 10 R☉), 26 of 28 models | 1e-6 to 6e-4; 16 of the 28 at 1e-4 or more |
| two YaPSI models before the bump | 8e-3, 2e-2 |

- **The two codes agree to a few 1e-5 or better where the model leaves nothing to interpretation.**
  GYRE's own error on this run's models is a few 1e-6 (its two formulations of the equations differ by 2e-6
  to 4e-6; fourth- against sixth-order scheme and a mesh five times finer, 3e-7).
- **Before the bump the frequencies depend on how the model is prepared**, at the level of the
  differences Paper II plots. Those models carry the composition jump of the first dredge-up, often inside
  one mesh interval, and at 2.0 and 2.5 M☉ the uneven profile the convective core left. ADIPLS's preparation
  resets the buoyancy term A = r N²/g at spikes and rebuilds it from the density at jumps (Paper II, appendix
  A.1); GYRE takes the file's A. In the 2017 YREC 1.5 M☉ file, ∫A d ln r across the jump is 0.127 where the
  density gives 0.051.

So this run's files are repaired before they go to GYRE, in three ways, each recorded in `results.json`
and in the `fobs` headers:

- **The composition jump is made sharp.** YREC's mesh holds the jump in one interval (2% in radius at
  standard zoning). The file's A is a centred density difference in radiative shells but the convective
  gradient in convective ones, so when the jump sits at the base of the convective envelope half of it is
  missing from A (the 1.5 M☉, 7 R☉ model). `sharpen_discontinuities` replaces the interval by a true
  discontinuity (two points at one radius, each side extrapolated from its own side), which GYRE treats with
  jump conditions. Test: with zoning and timesteps halved, the radial frequencies of that model moved by
  4.5e-4 as written and move by 1e-5 once repaired. (The test covers 1.0 and 1.5 M☉ only.)
- **A flat centre is dropped.** YREC's innermost shell is a uniform sphere, U = d ln m/d ln r = 3 exactly,
  and the FGONG file carries 30 more points inside it at the same density (`docs/bug_sweep.md` M416). U
  should approach 3 from below, as it does from the second shell on. Paper II (appendix A.4, Fig. A.5) found
  U > 3 at the centre of the 2017 YREC models and reset it; this is the milder remnant. The flat points are
  dropped and GYRE adds its own centre point; radial frequencies change by 4e-9.
- **Dipole orders are counted again.** GYRE counts an l = 1 mode's nodes from the inner turning point, and
  for a red giant's several hundred core nodes its count is a small even number too high for many modes (a
  fifth to three fifths of them on these models); all modes are found. Orders are set consecutively in
  frequency, anchored on GYRE's most common label. On the ASTEC model that gives ADIPLS's orders.

## The definitions are tested

`aarhus_analysis.py` computes every plotted quantity from the files, for all codes alike. Run on the
challenge's own files it reproduces the papers' tables:

| Quantity | Largest relative difference from the published value |
|---|---|
| L, T_eff, age | 6e-5, 2e-4, 9e-5 |
| m(He) | 7e-4 |
| Δν_fit, f_Δν, ν_max | 7e-5, 5e-5, 1e-4 |
| Δν_as, ΔΠ₁ | 7e-5, 2e-4 |

(Ten models of ASTEC and YREC 2017, `python3 make_figures.py --check`; the published values have four or
five digits. ΔΠ₁ over all 54 entries of Paper II's table 4: 1e-4 rms, 1.2e-3 at most.)

Two definitions needed care to get there:

- **Δν_fit.** Paper II's eq. A.6 prints the weight squared; the weight itself, Σ w (ν_fit − ν)², reproduces its
  tables 1 and B.1 to the last digit for all nine codes, and w² is 5e-3 off.
- **ΔΠ₁.** The buoyancy integral runs over the whole radiative core, and the part inside the innermost mesh
  point must be taken analytically (N ∝ r): some files carry a point at r = 1e-50 cm, and ∫N d ln r over it
  changes ΔΠ₁ by 20–40%.

## Figures

All thirty-three are in `figures/`, with `figures/captions.md`. Paper I: `p1_fig1` to `p1_fig10` and
`p1_figB1`. Paper II: `p2_fig1` to `p2_fig12`, `p2_figA4`, `p2_figA5`, `p2_figB1` to `p2_figB5`, `p2_figC1`,
`p2_figC2`, `p2_figD1`. Marker shapes are the papers'; the blue pentagon is the 2017 YREC, the orange star
this run.

| | |
|---|---|
| ![](figures/p1_fig1.png) Paper I, Fig. 1: the solar-calibrated tracks. | ![](figures/p1_fig2.png) Paper I, Fig. 2: T_eff and age against ASTEC, 1 M☉. |
| ![](figures/p1_fig4.png) Paper I, Fig. 4: hydrogen profile and surface [C/N] at 1 M☉, 7 R☉. | ![](figures/p1_fig7.png) Paper I, Fig. 7: T_eff and age against ASTEC, 1.5 to 2.5 M☉. |
| ![](figures/p2_fig3.png) Paper II, Fig. 3: rms differences of radial-mode frequencies. | ![](figures/p2_fig8.png) Paper II, Fig. 8: asymptotic period spacing. |
| ![](figures/p2_fig11.png) Paper II, Fig. 11: mixed-mode frequencies at shifted order. | ![](figures/p2_figA5.png) Paper II, Fig. A.5: U near the centre. |

Not redrawn: Paper II's Figs. A.1 to A.3 (ADIPLS's mesh and numerical precision), D.2, E.1, E.2 and F.1 to
F.4 (case studies of earlier MESA, GARSTEC and LPCODE models), and Paper I's quantity Λ (its eq. 2 and the
last column of its tables C.2 to C.4).

Three figures are not drawn exactly as printed:

- **Paper I, Figs. 5 and 9 (colour-magnitude panels).** The papers transformed every track with BaSTI's
  bolometric corrections. This run's M_V and B − V come from a surface in (log T_eff, log L) fitted to the
  other codes' colour files; the fit's residual is printed in `captions.md` (about 0.001 mag).
- **Paper II, Figs. 9 to 11.** The paper shows MESA against ASTEC. Here that pair is drawn in grey, the 2017
  YREC against ASTEC in blue (both from the paper's ADIPLS files) and this run against ASTEC in orange (both
  with GYRE).
- **Paper II, Fig. A.4.** The weight function is in a panel of its own instead of on a second axis.

## Limits

- **NACRE is approximated.** The S-factor fits follow NACRE's analytic rates to 0.5%, not NACRE's tables;
  the rates outside YREC's S-factor laws (Be7 + p, pep, hep, the N15 + p branching) keep YREC's defaults.
- **Low-temperature opacities are for the GS98 mixture**, not GN93. They act below 12,600 K, in the outer
  envelope, where they bear on T_eff.
- **No helium flash.** The comparison stops on the red-giant branch. YREC does not pass the flash, so
  there are no clump models, and the challenge's tip models (log L_He = 2) are not made. A 1 M☉ test with
  `--to-tip` ran on to log L/L☉ = 3.388, core mass 0.460 M☉, where L_He passes 100 L☉ and the next model
  fails; the challenge's MESA and MONSTAR tip models are at 3.388 and 3.392, 0.463 and 0.462 M☉.
- **The solar calibration's zero age is a choice**: 4.57 Gyr counts from X_c = X_0 − 0.0015 on a track that
  includes the pre-main sequence. The codes differ here by tens of Myr; the mixing length absorbs it.
- **Convergence needed help on the giant branch.** Three of the eight tracks had models fail on
  the way up (1.0 M☉ at 5.7 to 6.6 R☉, 1.5 M☉ at 3.0, 4.4 and 6.0 R☉) and were restarted, two, three and four
  times. One, the RGB-calibrated 1 M☉ track, also needed five models at ten times the standard tolerances
  near 5.7 R☉; its 7 R☉ model was computed with the standard ones.
- **Numerical resolution.** With the zoning tolerances and timestep limits halved (`--fine`,
  1.0 and 1.5 M☉): L changes by up to 2.6e-4 (8e-4 at the turn-off), T_eff by 0.3 K, age by 6e-4, ΔΠ₁ by
  4e-4, Δν_fit by 1.5e-4, the radial frequencies by 7e-6 to 9e-5 rms. That is small against the spread of
  the codes, but 9e-5 is a third of this run's distance from ASTEC in Paper II's Fig. 3.
- **Frequencies are GYRE's, the other codes' are ADIPLS's**, with the repairs described above.
- **Defects of YREC seen on the way** (none changes a result here; none is fixed here; `docs/bug_sweep.md`
  has them):
  - M416: the innermost shell is a uniform sphere, U = 3 exactly, and the FGONG centre points continue it
    (the 2017 files had U > 3);
  - M417: the FGONG A of a convective shell ignores a composition jump at its edge;
  - M414: models on the giant branch of 1.0 and 1.5 M☉ fail to converge, and YREC does not retry. Seen here
    with `report_solver_diagnostics`: the Newton iteration alternates between two states ±1.9e-6 apart in
    log T at one shell of the helium core, four times the tolerance, until it runs out of iterations;
  - M418: a restart from a giant-branch model keeps the pre-main-sequence timestep limits for good, because
    the switch that drops them needs L_grav < 0.

## Files

| File | What it is |
|---|---|
| `aarhus_inlist.template` | The deck, with tokens the driver fills. |
| `run_challenge.py` | The calibrations, tracks and comparison models. |
| `frequencies.py` | GYRE on the models; the test against ADIPLS. |
| `fit_nacre_rates.py` | The S-factors that reproduce NACRE's rates. |
| `aarhus_analysis.py` | Readers and definitions; the test against the papers' tables. |
| `make_figures.py` | The papers' figures and tables. |
| `figures/` | The figures, captions, `summary.md` and `tables.md` of the run described above. |
