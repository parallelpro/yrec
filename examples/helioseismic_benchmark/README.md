# Helioseismic benchmark of the standard solar model

This example tests YREC's calibrated standard solar model against helioseismology, the way standard-solar-model
papers do (e.g. Bahcall, Serenelli & Basu 2005; Serenelli et al. 2009). One script runs the model to the solar
age, computes its oscillation modes with GYRE, and compares them with the Sun:

1. **The global quantities.** L, R, Teff and the surface Z/X are the calibration's targets. The surface helium
   abundance Y_s and the depth of the convection zone R_cz/R are predictions, set against their helioseismic
   values.
2. **The sound speed c(r) and the density ρ(r)** against the inversion of BiSON-13 frequencies (Basu et al. 2009,
   table 3), shown as (sun − model)/model. The sound speed is also compared with the older SOHO/MDI inversion
   (Rhodes et al. 1997).
3. **The low-degree frequencies** (l = 0–3, 81 BiSON modes):
   - first raw;
   - then after the Ball & Gizon (2014) two-term correction for the near-surface layers, which no 1D model gets
     right.
4. **The separation ratios r01, r10 and r02** (Roxburgh & Vorontsov 2003). They are nearly insensitive to those
   layers and probe the core and the base of the convection zone.
5. **Optionally, Christensen-Dalsgaard et al.'s (1996) Model S** as a reference curve.

`--figure12` instead redraws **Figure 12 of the YREC release paper** with the current code. That figure shows the
sound-speed differences of the eleven testsuite solar models against the same Basu et al. (2009) data (see below).

The benchmark runs three models:

| Name | Deck | What |
|---|---|---|
| `gs` | `examples/run_standard_solar_model/Test_solar_GS_norot_gray_OPALSCV_SF2_GS98_OP_CF10` | **The calibrated standard solar model.** GS98 mixture, OPAL + SCV EOS, OP opacities, gray atmosphere, settling of helium and metals (Thoul et al.). The deck sets `use_diffusion_z = .FALSE.`, but its `diffuse_lithium = .TRUE.` turns metal settling on (`src/io/derived_controls.f90`): surface Z falls from 0.0188 to 0.0169. Calibrated to \|Δlog L\|, \|Δlog R\| < 3e-5 and Z/X = 0.02292. |
| `dif` | `testsuite/Test_solarGS98_dif.inlist` | The physics validation tier's solar model: the same settling, plus core overshoot. Its timestep controls are 4× finer, its residual test 1000× looser (round 3C's M358 tightened only the example decks), and it includes Itoh et al. neutrino losses. Calibrated earlier: L is now 1.5e-4 off. |
| `nogs` | `examples/run_standard_solar_model/Test_solar_noGS_norot` | The same calibration without diffusion, for contrast. |

## Running it

```sh
make -C ../../src                        # build yrec
export GYRE_DIR=/path/to/gyre            # tested with GYRE 9.1.1; without it the frequencies and ratios are skipped
python3 run_benchmark.py --jobs 3        # the three models, about 5 minutes
python3 run_benchmark.py --deck gs       # the calibrated model only
python3 run_benchmark.py --model-s fgong.l5bi.d.15   # with Model S
python3 run_benchmark.py --figure12 --jobs 6         # the release paper's Figure 12, about 10 minutes
```

- **Model S is not shipped.** Its FGONG file is at
  https://users-phys.au.dk/jcd/solar_models/fgong.l5bi.d.15; that page calls it the corrected version.
- **Requirements:** the computation needs only the Python standard library; it reuses
  `src/tools/validate_model.py`. The figures need matplotlib and are skipped without it.
- **Output, in `output/`** (`output/figure12/` with `--figure12`):
  - `summary.txt` and `results.json`;
  - per model: `structure.txt`, `frequencies.txt` and `ratios.txt`;
  - the figures.
- **The figures:**
  - the benchmark draws `sound_speed.png`, `density.png`, `sound_speed_mdi.png`, `frequencies.png` and
    `ratios.png`;
  - `--figure12` draws `figure12.png`, plus `figure12_density.png` and `figure12_mdi.png` (the same panels for
    the density, and for the MDI inversion).

## Results (YREC 3fa1aaea, 2026-11-29)

The full tables are `figures/summary_3fa1aaea.txt` and `figures/summary_figure12_3fa1aaea.txt`. The figures below
were made on the same runs.

| | Calibrated SSM (`gs`) | Testsuite SSM (`dif`) | No diffusion | The Sun |
|---|---|---|---|---|
| L/L☉ − 1, R/R☉ − 1 | +4.2e-5, −1.3e-5 | +1.5e-4, −1.7e-4 | −4.2e-5, −9.4e-6 | (IAU 2015 nominal) |
| Teff (K) | 5772.1 | 5772.7 | 5771.9 | 5772 |
| Surface Z/X | 0.02292 | 0.02289 | 0.02292 | 0.02292 (GS98) |
| **Surface Y** | **0.2436** (−1.4σ) | 0.2434 (−1.5σ) | 0.2638 (+4.4σ) | 0.2485 ± 0.0035 |
| **R_cz/R** | **0.7127** (−0.3σ) | 0.7127 (−0.3σ) | 0.7267 (+13.7σ) | 0.713 ± 0.001 |
| **δc/c rms, 0.1–0.95 R (BiSON-13)** | **8.8e-4** | 8.7e-4 | 4.2e-3 | (Model S: 8.0e-4) |
| max \|δc/c\|, 0.1–0.95 R | 2.0e-3 | 2.0e-3 | 8.7e-3 | |
| **δρ/ρ rms, 0.1–0.95 R (BiSON-13)** | **3.8e-3** | 3.2e-3 | 4.4e-2 | (Model S: 6.1e-3) |
| δc/c rms, 0.1–0.95 R (MDI 1997) | 9.1e-4 | 8.9e-4 | 4.2e-3 | (Model S: 7.3e-4) |
| ν(l = 0, n = 6–10), model/obs − 1 | +1e-4 to +6e-4 | +4e-4 to +1.0e-3 | −1.6e-3 to −1.0e-3 | |
| ν obs − model rms (μHz): raw, after the surface term | 8.4, 0.92 | 9.2, 1.44 | 6.1, 1.78 | |
| r02, model − obs (mean) | +4.4e-4 | +2.1e-4 | +2.3e-3 | |
| r01, r10, model − obs (mean) | +4.4e-4, +3.2e-4 | +3.4e-4, +2.2e-4 | +1.1e-3, +9.4e-4 | |

Published standard solar models with the GS98 mixture give R_cz/R = 0.713 and 0.7138, Y_s = 0.2423 and 0.243,
and δc/c rms = 0.0010 and 0.00097: Serenelli et al. 2009, and Bahcall, Serenelli & Basu 2005, BS05(OP).

**What this says.**
- **The calibrated model behaves like a standard solar model with the GS98 mixture.**
  - The convection zone is at the helioseismic depth.
  - The surface helium is 1.4σ low, as in the published models.
  - The sound speed agrees with the Sun to 0.09% rms, and the density to 0.4% rms.
  - It shows the familiar bump just below the convection zone: δc/c ≈ +0.2% at 0.68 R.
- **Without diffusion, every helioseismic test fails.** The convection zone is too shallow and the surface helium
  is the initial one. The sound speed is off by up to 0.9% and the density by 7.5% in the convection zone, and
  the ratios are off by several times more.
- **The frequencies' raw offset is the near-surface effect.** It grows to about 18 μHz at 4000 μHz. The two-term
  correction removes it to 0.9 μHz rms.
- **The ratios agree closely with BiSON.** The models' r02 matches to 4e-4, against the 2e-3 offset without
  diffusion. The ratios' χ² is still well above 1: their errors are tiny, and neighbouring ratios share modes.

![sound speed](figures/sound_speed.png)
![density](figures/density.png)
![frequencies](figures/frequencies.png)
![ratios](figures/ratios.png)

## The release paper's Figure 12, with the current code

Figure 12 of the YREC release paper (`YREC_Public_Data_Release_Paper_revised.pdf`, page 21) shows δc/c of the
testsuite solar models against Basu et al. (2009). `--figure12` runs the same eleven decks and draws the same four
panels, legends and line styles:

1. no diffusion ("base"), diffusion, diffusion + rotation;
2. SF3 rates, the Yale EOS, Allard and Kurucz atmospheres (all without diffusion);
3. the GS98, AAG21 and M22M mixtures (with diffusion);
4. the three rotating models.

![Figure 12, current code](figures/figure12.png)

**Against the published figure** (read by eye from the paper):
- **Below the convection zone (r < 0.72 R) the curves are the paper's.** The same shapes and amplitudes appear
  to the precision of the published plot:
  - no diffusion peaks at +0.0087 at 0.66 R;
  - with diffusion: about +0.0012 at 0.06 R, −0.0009 at 0.18 R and +0.0017 at 0.68 R;
  - SF3 is higher in the core, AAG21 peaks at +0.0055, and fast rotation has a +0.0014 bump at 0.65 R;
  - the Yale EOS rises in the envelope to +0.0075 at 0.957 R (paper: about +0.0085).
- **In the convection zone the curves differ from the paper's by up to about 2.5e-3, in both directions.**
  - The GS98 models are lower. In the paper the "diff." model stays near +0.0003 from 0.75 to 0.9 R and ends at
    about −0.0012 at 0.957 R; here it falls from −0.0002 to −0.0037. The no-diffusion model ends at −0.0030
    (paper about −0.002).
  - AAG21, M22M and the rotating models end higher: −0.0044, −0.0035 and about −0.003, against the paper's about
    −0.006, −0.0055 and −0.003 to −0.004.
  - The differences lie in the partial-ionization layers, where the EOS matters most.
  - The equations of state changed since the release. For example, round 1B's M128 (SCV's H⁺ fraction) moved 55
    of the 56 comparison decks, and the convergence round's M356/M357 removed the blended EOS's jumps. These are
    candidates, not traced.
- **The global quantities** of the eleven models are in `figures/summary_figure12_3fa1aaea.txt`.
  - Most are still close to the Sun's L and R (within 5e-4), but **`Test_solarGS98_yaleeos` is now 3.1e-3 off in
    L** (and 6.7e-4 in R). Its calibration no longer holds.
  - With diffusion, R_cz/R is 0.7127 to 0.7146, except AAG21's 0.7199 (+6.9σ). Y_s is 0.2434 to 0.2465, except
    AAG21's 0.2350.

`figures/figure12_density.png` shows the same models' δρ/ρ against Basu et al.'s density inversion; the paper did
not plot it.

## Notes

- **The observed data** are in `validation/solar/`. Each file's header gives its source and how it was checked
  against the paper (`validation/README.md`):
  - `sound_speed_density_basu2009.txt`: Basu et al. 2009, table 3, c and ρ at 37 radii each, 0.06–0.96 R.
  - `sound_speed_mdi.txt`: the MDI inversion, 79 radii, 0.09–0.99 R. Between 0.4 and 0.86 R the two inversions'
    c agree within 6e-5; at 0.1 R Basu et al.'s is 1.5e-3 higher, and the MDI table reaches further out.
  - `bison_l0_3.txt`: BiSON's l = 0–3 frequencies. Below 2000 μHz they are Davies et al. 2014's, above it
    Broomhall et al. 2009's quiet-Sun table 3.
- **Conventions:**
  - δc/c is (c_sun − c_model)/c_model at the inversion's radii, with the model interpolated in r/R (ρ in log ρ).
  - The rms over 0.1–0.95 R is the physics validation tier's measure (`test_validation_solar.py`, which checks
    the `dif` model against the MDI inversion with looser bands).
- **The surface term** is the Ball & Gizon (2014) form: ν_obs − ν_model = (a₋₁ (ν/ν_ac)⁻¹ + a₃ (ν/ν_ac)³)/E.
  - E is GYRE's normalized mode inertia (`E_norm`).
  - It is fitted to all 81 modes and weighted by BiSON's errors.
  - The weighted χ² after the correction is large (thousands per degree of freedom). BiSON's errors (0.002 to
    0.3 μHz) are far below any solar model's systematic error, so that is expected. The rms in μHz is the
    readable number.
- **The ratios' errors** are BiSON's errors propagated linearly, as if independent.
- **The age** is 4.568 Gyr, the decks' (meteoritic).
