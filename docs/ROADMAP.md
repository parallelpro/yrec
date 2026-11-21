# YREC modernization roadmap -- remaining work

> File paths in this document are relative to `src/` unless they start with `docs/` (moved here from `src/` in 2026-10).

This file lists what is NOT done yet. Completed campaigns are
documented in the git history of this file and in the commit
messages; the one-line summary:

- Phase 1: every COMMON block -> modules/derived types.
- Phase 2: per-domain facades (eos_get/kap_get/atm_get), domain
  folder reorganization, misplaced-file relocations.
- Phase 3 stages 1-4: public/private boundary closed + boundary
  checker; per-domain libraries + standalone byte-pinned tests;
  ierr-not-stop across the libraries; named-index result arrays;
  facades merged to one public query each (eos_get/kap_get).
- Phase 4/5: the star layer (one type(star_info) `star`), run_yrec/
  evolve_step drivers, star_job + evolve_state, re-entrancy
  (yrec_reset; second in-process run byte-identical), CI.
- Phase 6: state taxonomy finished; physics purity (eos/kap/net
  star-blind); wind reclassified star-layer.
- Legacy campaigns: 504 numbered DOs -> block DO; 249 blanket saves
  -> 10 annotated INTENTIONAL; 698 gotos -> 0. All byte-gated.
- libyrec + pyyrec: embeddable engine (yrec_capi, make lib), ctypes
  binding, CLI-oracle acceptance test; `make yrec_libs` layout check.
- MESA conventions: star%job/star%ctrl nested, everything else flat
  on MESA vocabulary; controls -> star% campaign complete
  (generated controls_state/sync from the reader-internal buffer).
- Inlist revamp: &control/&physics (named &star_job/&controls from
  2026-08 to 2026-10) with readable names (registry-driven, defaults/*.defaults generated), converter + byte-identity
  tests. ALL 1163 legacy deck pairs migrated to single inlists
  (the 4 solar pairs remain as legacy-reader fixtures); stray
  fort.* writers retired.
- Readability: double negatives, named indices, dead F77 deleted,
  giant procedures decomposed; core/ driver program restructured.
- Stitched-model restructure: one authoritative full-star assembly
  per step (stitched_model_lib); writers are pure readers; turnover
  is an observable; profile gradT/grada swap bug fixed.
- Build correctness: generated deps.mk with real .mod prerequisites
  (stale-ABI segfault class eliminated); make clean purges *.mod.
- MESA-style output: ONE output path (use_legacy_output retired);
  history/profiles/pulse (GYRE/FGONG/GSM behind USE_HDF5=1) over the
  full extended model; io/yrec_output split into coordinator +
  output_columns + history_output + profile_output;
  defaults/{history,profile}_columns.list are the AUTHORITY on the
  default column selection (compiled in via gen_default_columns.py,
  make regenerates on edit).
- Seismic observables: nu_max + delta_nu_rho (scaling relations, with
  nu_max_sun/delta_nu_sun/Teff_sun controls), delta_nu (sound-travel
  integral) + delta_Pg (Brunt integral over the innermost cavity) --
  opt-in history columns; MESA-style structure-limit stops
  (log_L/Teff/log_g/nu_max upper+lower, per kind card, &control).
- Numbering/constants: fresh start-model loads reset the model
  counter (set_initial_model_number, default 1; <=0 keeps the stored
  counter); solar_mass_cgs + G_cgs are controls (G sentinel keeps the
  historical log10 G bit-for-bit); registry-default doc bugs fixed
  (lfirst is .true., niter3 is 2).
- Reproducibility (2026-08-30): math/math_lib.f90 with intrinsic and
  crmath backends (USE_CRMATH=1; MESA SDK is a prerequisite),
  -ffp-contract=off everywhere, all real-exponent ** -> pow()/exp10(),
  contract enforced by check_boundaries; ~35% cost, drift 1e-11.
  src/install script (prereq checks + build + env report).

Standing verification: the tiered policy in GUIDELINES.md
("Verification tiers") -- gate1 per commit, owning suite for the
touched subsystem, full battery only for type-layout/output-format/
cross-cutting changes, with the deliberate reseed ritual for
intentional output changes. Never run two batteries/builds
concurrently in the tree.

---

## 1. ierr-not-stop -- DONE 2026-08-30

Every optional-ierr fallback is gone: ierr is REQUIRED on all 16
library entries (module procedures, so the compiler enforces every
caller), the eos_get dispatch collapsed, and the integrand-callback
protocol (bsstep/mmid/atmosphere_derivs/envelope_derivs) carries
ierr -- resolving envelope_derivs' documented residual. New error
paths reach the drivers through compute_scale_height ->
overshoot_boundaries -> find_convection_zones, massloss/mdot,
burn_mix_extrapolated, turnover, and the opal92 interpolation chain
(whose EXTRAPOLATION/X-GRID stops are now ierr).

Remaining stops, all deliberate: core/main.f90 (the CLI exit),
numerics_lib x5 (ludcmp/tridia/rational-interp singular-matrix
stops -- a separate hardening if ever needed), condopacp x3
(conductive-table setup; init-time).

## 2. envint purity split -- DONE 2026-08-30

Phase A: the per-point side channel (star%pulse's q* scratch +
star%current_*) moved out of star_info into core/point_scratch_lib
(pt_scr; yrec_reset snapshots it) -- clearing the long-standing
"pulse q* residue" note. Phase B: core/envint_kernel.f90 hosts the
star-blind integrate_envelope_atmosphere (surface boundary, gray
atmosphere, envelope integration; atmo_struct/env_struct are its
product), configured by an envint_config the driver builds;
core/envint_lib's atm_get is now a 98-line driver applying the
star-state consequences (pphot, Allard gray fallback). Enforced by
check_boundaries' STAR_BLIND_FILES rule. atm_get's remaining 21
arguments are all genuinely per-call (each caller computes its own
L/g/Teff; the triangle-vertex protocol; the fixed integrand-callback
tail) -- no de-tramp forced.

## 3. De-tramp queue -- DONE 2026-08-30 (mhdst1 deferred)

All byte-gated (gate1 + 19-case config matrix per commit):
- henyey_eliminate 39 -> 3: star% arrays read directly; the 30
  per-shell equation terms are two henyey_shell_terms records
  (prev/cur, "prev = cur" replaces the 15-line copy block); module
  procedure, relocated setup/ -> core/.
- secular_transport 37 -> 15 and mid_timestep_model 29 -> 16: the 13
  midpoint-in-time structure arrays moved into rot_scr (they are the
  seculr/midmod pipeline workspace; yrec_reset already snapshots
  it); seculr's 10 star-model args read from star directly; both are
  module procedures; midmod relocated setup/ -> rotation/.
- engeb 35 -> 20: the 15 trailing reaction-rate arrays (vestigial
  COMMON relay) written to star%reaction_rate_* directly; knock-on:
  timestep_limit_hburn keeps them as locals (real rates->eqburn flow
  at one zone), hburn/heburn/compute_timestep drop the relay.
- microdiff pipeline: mte 33 -> 15, run 27 -> 13, coefficients
  13 -> 9 via a microdiff_grid record (eq/eq_mid instances); pinned
  by the cm_settle_he* matrix cases.
- temperature_gradients 33 -> 19: merged with its _r result-array
  wrapper (named-index values unpacked into locals at entry); all
  callers now use the plain name. Per the recorded constraint, no
  star% absorption -- it is on the star-blind kernel's integrand
  path, and the module header now says so.

DEFERRED: mhdst1 (36). Analysis done: its 13 trailing args
(log10t_down..mass_fraction_up) are the same caller scratch at all 8
call sites and would become locals (36 -> 23); but the MHD path has
ZERO runtime coverage (no tables ship -- item 6), so a byte-gate
passes trivially and verifies nothing. Do it together with the MHD
table acquisition in item 6.

The eos engines (eos_eval/eqstat, 30-31) are documented internals --
judged not worth touching.

## 4. Log verbosity + terminal output -- DONE 2026-08-31

Most of this had already landed with the MESA-style run log
(b38ec9c: compact progress line on terminal + run.log,
terminal_interval, report_solver_diagnostics, run.log default
location, inlist_used; the .short config echo was retired with the
one-output-path change). The 2026-08-31 close-out:

- Verbosity sweep: the settling ITERATION trace, the per-rezone
  TOTAL J / K.E. bookkeeping, and the per-model settling-suspension
  messages were still unconditional -- the GS_rot solar log was 8586
  lines, now 39. Forensics behind report_solver_diagnostics;
  suspension messages print once per suspension (reset-covered
  latch star%settling_suspended_reported) + SETTLING RESUMED.
- End-of-run summary: 'run finished: <reason>' + final model/age to
  terminal and run log (star%termination_reason, set by
  init_stop_conditions default 'model budget exhausted' and
  overridden by the age / central-abundance / structure-limit stops
  and the calibration verdicts); wall-clock line terminal-only so
  the run log stays byte-pinnable.
- Banner: single-inlist runs print 'inlist : <file>' instead of the
  phantom legacy 'PHYSICS namelist : yrec8.nml2'.

NOT done (judged out of scope): MESA-style retry/backup lines on
timestep cuts; a header-reprint cadence beyond the existing
per-card + every-10-lines reprints.

## 5. Reproducibility follow-ups

- Cross-platform acceptance: same inlist under USE_CRMATH=1 on
  macOS-arm64 and Linux-x86_64, byte-compare (user runs on the HPC;
  needs the MESA SDK there and the same gfortran major -- ideally
  the SDK's own gfortran on both ends).
- Decide the default backend (intrinsic = fast, crmath = provenance;
  flipping the default is one Makefile line + one rebaseline).
- Optional: a CORE-MATH backend under math_lib (correctly rounded at
  near-libm speed) to shrink the ~35% cost; contained to one file +
  link flags.
- Algorithmic (helps both backends): cache linear+log forms in the
  EOS/opacity interpolation hot paths to cut exp10/log round-trips.

## 6. Blocked / small / optional

- MHD table data: no tables ship with the repo; obtaining them is
  the only way to pin the MHD path (starin bug fix and the
  hsubp/sconvec/massloss MHD extension remain unverified).
- FGONG glob(6) mixing-length alpha and the central d2P/drho2
  globals are zero -- fill if a consumer needs them.
- other/ hook system (MESA-style null-default procedure pointers):
  lowest value; only if a concrete A/B use case appears.
- Domain test binaries write test_X.short files in cwd (legacy
  naming leftover).
- PRE-EXISTING RUN FAILURE (found 2026-08-31 during the verbosity
  rebaseline, reproduced identically on 249b60d): run_from_zahb_to_
  tahb/Solar_m1p0feh+0p0_GN93_MESA_TAHB dies with a NaN in the MLT
  cubic (tpgrad sqrt-of-negative -> ierr stop) near model 950. Not
  part of the standing battery; needs its own investigation.

---

# 2026-08-31 full-codebase audit -- next roadmap

Folder-by-folder sweep (all 235 .f90, cross-cutting greps, -Wall
harvest) after the pulse-physics fixes (exact Brunt N2, kap/eps
derivative factors, GSM version, atmosphere radii). Items ordered
bugs -> design -> validation; each carries its verification tier.

## 7. Correctness bugs found -- items 1-5 DONE 2026-08-31

Done (commits fb28dac, 212a652, d853a29): rezone flag_point guarded
appends + ceiling(); the inherited radiative_zone_bounds(1,2)=M typo
(convec.f) fixed alongside; ierr on ludcmp/polint/tridiag_gs/ctridi/
tridia + the condopacp/cinterp3 range stops, threaded through the
microdiff, seculr, alsurfp and rotation_shape_factors chains;
eqstat's dead SCV-derivative branch deleted; the 19 e-notation
single-precision constants in burn/net/turnover converted to
d-notation (solar drift at the 9th significant digit; net baseline
reseeded). Also done from section 8: the ipul_* named pulse-column
indices (008b12e) and the controls sanity checker (b57c1a3, warns
terminal-only on inert combinations). Float-equality audit and
read_starting_model's ideal-gas core extension remain below.

## 7-remaining. Correctness bugs still open

(2026-09-03 audit of this list: the rezone flag_point overflow, the
library stops in condopacp/ludcmp/tridia/polint, the rezone
mod(dp,dp) ceiling idiom and the eqstat dead SCV derivative branch
were all already fixed in earlier passes and are dropped from here;
the single-precision literal item is DONE in Batch 3.)

- **read_starting_model core extension** uses an ideal-gas
  logRho = logP - logT - offset ("MHP 4/12 replaced broken eqstat
  call") for the shells it adds inside the first original shell.
  Reviewed 2026-09-03: it is an initial guess that the first Henyey
  solve relaxes, calibrated on the first original shell, so the
  error is second order over a few shells -- not a correctness bug.
  eos_get could replace it for consistency (Tier 2); low value.
- **Float-equality guards on physics values**: burn_lib
  hydrogen_fraction.eq.0.0d0 (skip the pp/CNO block in a hydrogen-
  free zone), microdiff_coefficients species .eq.0.0d0 (skip Thoul
  where the species is absent in this and the next zone). Reviewed
  2026-09-03: both are exact-zero "absent" sentinels; a tiny nonzero
  value takes the full path to the same answer. Leave as is.

## 8. Design debt

- **Silently-static local arrays** (24 x -Wsurprising): gfortran moved
  large locals (light_element_save, compute_seismic_columns' work
  arrays, henyey solve buffers, ...) to static storage -- implicit
  shared state that undercuts the yrec_reset re-entrancy guarantee and
  forbids threading libyrec. Convert to allocatable locals or owned
  module workspace; then the warning class becomes a boundary-checker
  assertion (zero tolerated). Tier 2 (reentry suite owns it).
- **Blanket save + manual reset lists** (evolve_step, run_yrec):
  adding a local silently leaks state across in-process runs unless
  the author remembers the reset block. Replace with a derived-type
  state (default initializers; reset = default-init assignment) so
  forgetting is impossible. Tier 2 (test_reentry).
- **-finit-local-zero masks uninitialized-variable bugs** (it made
  them deterministic zeros instead of crashes). Add a CI/dev lane
  building with -Wmaybe-uninitialized (+ GNU_DEV_FFLAGS run of the
  solar case), fix what it finds, then decide whether prod keeps the
  flag as belt-and-braces. Tier 2.
- **Numerical Recipes provenance** in numerics_lib (SPLINE, SPLINT,
  LUDCMP, LUBKSB, POLINT, HUNT, LOCATE, MMID, bsstep lineage --
  self-documented in the headers): NR's license does not permit source redistribution, and
  this repo is public. Replace: LAPACK (already an SDK dependency)
  for LU; independently-licensed spline + Bulirsch-Stoer, or
  clean-room rewrites. Byte-rebaseline per replacement. The single
  highest-liability item in the repo. Tier 3.
- **Pulse column magic numbers**: build_pulse_points fills pts(35,*)
  by bare index; every consumer (FGONG/GSM/GYRE-ext writers) indexes
  numerically. This audit had to reverse-engineer the map to fix
  N2/kap/eps. Add named indices (ipul_r=1, ..., ipul_N2=8, ...) in
  stitched_model_lib and use them everywhere. Tier 0/1.
- **Duplicate physics site -- DONE (86b3fa63, 2026-10-29: the
  interval file is the stitched model's interior points, written by the
  one GYRE text writer; bug_sweep M78)**: io/write_gyre_pulse.f90 (the
  pulse_gyre_interval path) recomputes its columns independently of
  build_pulse_points -- that duplication is exactly why the N2 bug had
  to be fixed twice. Either make it consume the interior slice of
  stx_pulse, or retire the interval path outright (the profile-coupled
  pulse stream has superseded it). While there: its dummy
  `log_luminosity` actually receives LINEAR L/Lsun -- rename. Tier 2.
- **Controls sanity checker**: the template shipped
  overshoot_alpha_envelope = 0.5 with envelope_overshoot_active unset
  -- silently inert physics for years. Add a startup pass that warns
  on inconsistent combinations (alpha>0 with its active flag off,
  lovmax with betac=0 [caps overshoot to zero], rotation_active with
  omega=0 [exists], diffusion+rotation exclusive flags, ...). The
  registry gives the list a natural home. Tier 1.
- **Unused variables** (54, hotspot read_starting_model with 24) and
  unused dummies (7): delete; gets the -Wall build to (near) silence
  so new warnings are visible. Tier 0.
- **Rotation naming unification**: the alias table in
  secular_transport's header (QWRMAX/HRU/COD2/... each with 2-3 names
  across callees) is debt the de-tramp left; one name per quantity.
  Tier 1.
- **json = 5000 static sizing** (69 arrays in star_info alone):
  acceptable footprint (~75 MB RSS measured), but it is a hard zone
  cap and static state. Long-term: allocatable star arrays. Low
  urgency; pairs naturally with the threading item. Tier 3.
- **dlog/dexp/dabs archaic intrinsics** (~330 across 27 files):
  mechanical modernization sweep, byte-identical. Tier 1.

## 9. Physics validation tier (new)

**Status (2026-11-17, branch valid-tier): built.** docs/PHYSICS_VALIDATION.md
has every check with its measured value, its tolerance and what sets
it, the defects the tier found (V1 to V12, none fixed there) and a
table of what it would have caught. The four items below are
`test_validation_contract.py` (in CI), `test_validation_mesa.py` with
`sample_cases/solar_vs_MESA`, `test_validation_rotation.py`
(docs/ROTATION_VALIDATION.md section 6) and `test_validation_gyre.py`;
`test_validation_solar.py` adds the Sun.

The N2 bug survived every byte-pin because pins freeze outputs, not
truth. Add a small validation layer that checks physics against
independent references:

- **Pulse-file contract test** (pytest): read a produced GSM file and
  independently re-derive N2 from rho/P/Gamma_1/r, check kap/eps
  derivative column magnitudes, monotonic r, version attr, column
  set. Directly encodes this week's four bugs against regression.
  Cheap; run in CI. Tier: owning suite.
- **Cross-code benchmark**: one (M, Z, alpha) track YREC vs MESA;
  compare Teff/L/R at matched central-hydrogen points and GYRE
  frequencies at matched Delta_nu. Documented tolerances, manual
  script under testsuite/. Would have caught the N2 bug on day one.
- **Rotation benchmark**: reproduce a published YREC solar spin-down
  or open-cluster omega evolution; pin the omega(r) profile at
  landmark ages. The rotation folder is the largest body of physics
  with no truth-level test.
- **Seismic-observable spot checks**: delta_nu (sound-travel) and
  delta_Pg (Brunt integral) audited clean this pass -- add them to the
  contract test against GYRE-derived values from the same model so
  they stay clean.

## 10. File-by-file bug sweep -- 2026-08-31

Eleven parallel domain reviews covered all 231 non-test .f90 files
(~58k lines); every finding carries F77 provenance against 6cd5673.
FULL PER-DOMAIN REPORTS: audit/bugsweep-2026-08-31/ (committed).
Summary below; "VERIFIED" = independently re-derived in the main
session, others are agent findings at the stated confidence.

### Fixed during the sweep

- rotation_shape_factors called with 10 args (missing the new
  required ierr) from henyey_iterate + rezone -- a 212a652
  regression (caller grep truncated by head); UB on every rotating
  run. Fixed + pushed (955a20d). Lesson: caller sweeps never through
  head; bare-external signature changes get a multiline-aware audit.

### VERIFIED high -- physics-affecting, fix candidates in order

1. FIXED afff605 (impact measured: p modes +0.10-0.72 uHz depending
   on nu_max, g-dominated modes untouched -- see the commit message).
   stitched_model.f90:529-530 (new-code): the PULSE builder swaps
   grad/grad_ad in the ENVELOPE region -- env_gradients order is
   (rad, ad, actual) per its own profile-writer comment, but the
   pulse block reads (2) as grad and (3) as grad_ad. Thermal N^2
   sign flips across the convective envelope of every GYRE/FGONG/GSM
   file. The profile-side twin of this exact swap was fixed; the
   pulse site was missed. FIX FIRST -- feeds the live science.
2. core/burn_lib.f90:1196 + :645 (inherited, engeb.f/deutrate.f):
   d(p,gamma)3He uses T9^(+2/3) where CF88 has T9^(-2/3) -- the
   code's own log-derivative (cc13*(-2)) proves the intent.
   Deuterium burning off by ~T9^(4/3): ~1e4 at 1e6 K. Affects
   pre-MS/birthline deuterium physics.
3. net/net_lib.f90:343 (inherited, sneut.f): tfac2 has
   `cvp*cvp - cap-cap` (parses as cvp^2 - 2*cap) where the Itoh/
   Timmes form is cvp^2 - cap^2 -- the classic sneut typo MESA
   fixed. Wrong flavor coefficient in pair/photo/brem neutrino
   losses (matters for late evolution / cores).
4. kap/conductive/condopacpint.f90:119 (inherited -- the F77's live
   line has the same copy-paste, correct formula commented out
   beside it): conductive dlnkap_dlnT is assembled from the RHO
   derivatives (dlnkap_dlnrho_*); the T derivatives are computed and
   discarded. Corrupts the Jacobian whenever Potekhin conduction is
   on.
5. io/model_to_equal.f90:125/232 (inherited, HCOMP(8,...)): the
   metal-diffusion ("MASS FRACTION OF METALS") run is built from
   composition(8,...) = N15 (~1e-8), and equal_to_model applies the
   result to slot 3 = Z. use_diffusion_z metal settling in the
   rotation path has been wrong since the COMMON era.
6. eos/opal/esac.f90:117-123 (modernization): the mass-fraction
   guard's GO TO 61 became a single-statement IF guarding only the
   first write; ierr=1+return run unconditionally on the first call
   -- every use_opal95_eos run dies at its first OPAL-regime EOS
   point (esac01/06 converted the same construct correctly).
7. numerics_lib intpt (:1864, modernization): the table-scan's
   GOTO-exit became `return` -- returns with outputs unset for any
   in-range temperature; breaks all 11 mhdpx2 call sites (entire MHD
   EOS path; zero coverage). Fix is `exit`.
8. util/timestep_limit_heburn + compute_timestep (modernization-
   aggravated; PROPOSED ROOT CAUSE of the known TAHB NaN): helium_dt
   is intent(inout) read-before-write on the "core Y below atime(1)"
   branch (documented in the file header); the caller's local lost
   the F77 SAVE carry, so it reads 0 under -finit-local-zero ->
   helium_dt = const*0 = 0 -> timestep collapses -> Inf/NaN -> the
   observed DELDEL=NaN in tpgrad at core-He exhaustion. Needs a
   reproduction run to confirm before fixing.
9. core_physics agent, VERIFIED reasoning, needs care:
   stitched_model's eps_eps_T/rho columns are DOUBLE-multiplied by
   eps -- engeb's accumulators are already eps*dlneps/dlnT, so the
   2026 "absolute derivative" pulse fix over-corrected (the kap half
   of that fix is right, the eps half wrong).

### High-confidence agent findings (spot-check before fixing)

- rebuild_envelope.f90:266 X/Z fitting-point interpolation sign
  reversed (inherited getnewenv.f; parallel branch correct);
  rebuild_envelope omega() read-before-set (comment claims a SAVE
  that does not exist).
- envelope_derivs.f90:94 dydx(3) multiplies by fp where dydx(1)
  divides -- rotating-envelope structure error ~fp^2 (inherited
  qenv.f).
- mid_timestep_model deuterium-rate arrays lost their F77 SAVE:
  mid-substep D-burning rates ~0 after the first substep
  (modernization; rotating runs).
- burn_mix_extrapolated lost cross-call SAVE state: BS extrapolation
  silently no-ops at order>=2 (modernization; rotation path).
- diffuse_composition missing `else i1=zone_end`: He4 rebalance over
  an undefined range when the unstable region's top is radiative
  (inherited mixcom.f).
- am_advection_diffusion_coeffs: shear/GSF eq-grid coefficients
  never assigned -> those mechanisms contribute ZERO in LDIFAD
  advection-diffusion mode (inherited).
- compute_quadrupole drho/dr uses rho(i) where rho(i-1) belongs
  (inherited copy-paste).
- trapzd interpolates rho/omega^2/eta2 at a loop-invariant offset
  (+slope*del) instead of at y (+slope*(y-b1)) -- the rotation <g>
  shape integrals converge to the wrong value (inherited).
- bsstep's step-underflow guard tests the pass-through hydrogen
  fraction instead of the independent variable (inherited NR-form
  deviation).
- map_user_inputs: qs0e/qqs0ee derivative scales for reactions 2-7
  divide by the PP S0 instead of each reaction's own (~1e-22
  factor); Seff derivative corrections effectively zeroed under
  use_new_nuclear_rates (inherited).
- Noerdlinger dlnLambda/dX settling correction added with the wrong
  sign (gravitational_settling_setup:379, inherited); grsett
  midpoint off-by-one + stale element 1; convergence tests missing
  abs() in both settling solvers (inherited).
- engeb Itoh branch: PET = PEP + DSNUDT copy-paste and log-vs-
  absolute derivative mixing (inherited).
- liburn/liburn2 radiative_frac = intended-1 (weights in [-1,0]) for
  zones leaving a retreating CZ -- pre-MS Li depletion (inherited).
- OPAL95 opacity ll95tbl slot collision (110/119 double-booked;
  X=0 tables clobbered for Z>0.04); getopal95 density_shifted read
  uninitialized on the low-X/low-T shortcut (modernization);
  alex06tab X-node(4)=1-Z regardless of index_x for Z>0.06.
- mhdpx1 out-of-range T returns ierr=0 with stale/zero output
  (inherited; MHD); eqstat ionization-cutoff blend adds raw Saha
  QDTT/QDTP instead of the differenced form (inherited, both eras);
  SCV ragged-edge unclamped reads (inherited);
  fully_ionized_eos Newton non-convergence returns unset outputs.
- read_controls:2317 lfirst(1)=.true. safety force hits a dead local
  (modernization; fixed 2026-10-29 in fb46cfe8, bug_sweep M47: card 1
  of ten shipped decks had evolved an empty model); output_columns
  append_column unbounded vs
  max_cols; read_starting_model core-extension overflow prints "RUN
  TERMINATED" but continues (inherited).
- atm: atm_get_surface_pt drops alsurfp's fatal ierr (modernization);
  surfp/kcsurfp high-gravity branch ignores the gmax index
  (splines over -999 sentinels; inherited); turnover_timescale
  spline_taucz_done never set on the innermost-point branch
  (goto-elimination regression) + core_cz_top_index read
  uninitialized for sun-like structures.
- matt_wind PMM path ignores wind_loss_active; check_angular_momentum
  reversal threshold 1.0 rad/s (dead guard) and cut-once logic;
  wind_spindown_matt gl-vs-cgl fcen ~1.5e7x (sharpened known item).
- rezone gradient-insertion has no json bound check (the audit fixed
  only flag_point).

### Medium/low + weak observations

See audit/bugsweep-2026-08-31/*.md -- ~35 medium/low findings and
~120 one-line weak observations, each with provenance. Also
recorded there: verified-clean lists (Henyey algebra, seismic
integrals, Thoul solver, FGONG slot map, mod-file symmetry,
controls adoption copies, conductive combination formula).

### Suggested fix order

Batch 1 (science-first, output-changing, one reseed): pulse
grad/grad_ad swap + eps double-multiplication + condopacpint
T-derivative + N15-vs-Z metal diffusion.
Batch 2 (physics constants, reseed): deuterium exponent, sneut
tfac2, engeb Itoh branch, liburn radiative_frac, Noerdlinger sign.
Batch 3 (crash/UB class, byte-safe or uncovered): esac guard, intpt
exit, heburn dt=0 (after reproducing the TAHB crash), dropped-SAVE
family (rebuild_envelope/mid_timestep_model/burn_mix_extrapolated/
massloss), read_starting_model overflow stop.
Every batch: verify the specific claim first (agents are good but
not infallible), fix, byte-gate or deliberately reseed per tiers.

## 11. Second independent bug sweep -- 2026-09-01

Twelve parallel reviews (A-L) on a partition cut along different
seams from section 10, with the section-10 findings deliberately
withheld from the reviewers so that overlap is corroboration rather
than echo. Same F77-provenance rule (6cd5673). One reviewer (C)
accidentally saw ~15 lines of section 10 mid-sweep and disclosed it;
its helium_dt finding is therefore counted as weakly corroborated
only. FULL REPORTS: audit/bugsweep-2026-09-01-pass2/ (committed;
INSTRUCTIONS.md records the protocol).

Totals: 10 high / 42 medium / 55 low + ~150 one-line weak items.
"VERIFIED" = re-derived in the main session against the code and
the F77.

### Concordance with section 10

Corroborated independently (pass 2 reached the same defect from the
code alone): sec-10 verified highs 2 (deuterium T9 exponent, B), 3
(sneut cap-cap, B), 4 (condopacpint dlnkap/dlnT from rho
derivatives, K), 5 (N15-as-Z metal diffusion, G -- rated latent),
6 (esac OPAL95 guard, I), 7 (intpt return-vs-exit, H AND J; J adds
the mechanism: zeros -> meqos 1/0 -> every lmhd run dies at its
first EOS call), 8 (helium_dt read-before-write, C, weak); and the
agent-level items rebuild_envelope omega read-before-set (A),
rebuild_envelope X/Z refit sign (D), mid_timestep_model D-rate SAVE
loss (E), burn_mix_extrapolated SAVE loss (E), diffuse_composition
missing else-i1 (F, now rated HIGH), shear/GSF coefficients never
assigned (F), compute_quadrupole rho(i) (F), trapzd offset (F, H),
bsstep guard (H), map_user_inputs S0 scaling (C), settling
convergence tests without abs (G), engeb Itoh copy-paste (B),
liburn radiative_frac (B), ll95tbl slot collision (K), getopal95
density_shifted (K), alex06tab X node (K), eqstat ramp blend (J),
mhdpx1 stale return (J), read_starting_model overflow-continues
(D), atm_get_surface_pt swallowed ierr (L), surfp/kcsurfp -999
sentinels (L -- now checked against the shipped tables: every
Castelli-Kurucz table's last row carries one, so atm_choice=5 above
~48 kK is silently garbage), matt_wind PMM gating (C),
check_angular_momentum 1 rad/s dead guard (F).

NOT corroborated -- verify before fixing: sec-10 item 9 (pulse
eps_eps_T/rho double-multiplied by eps; D read the same columns and
did not flag it); Noerdlinger settling sign (G instead found a
Coulomb-log double count at the same site, see below).

Disagreement resolved for section 10: envelope_derivs.f90:94
dydx(3)*fp vs dydx(1)/fp -- A rated the envelope ODEs clean, but
with x = log P the chain rule gives dlog r/dlog P = -rP/(G m rho
f_P), so both rows must carry 1/f_P whatever the f_P convention;
the inconsistency is real (inherited qenv.f:51/53), O(omega^2)
small for slow rotators.

### NEW in pass 2 -- VERIFIED

1. core/structure/structure_equations.f90:464 + stitched_model.f90:448-455,
   512-514 (new-code): pulse_mean_molecular_weight is filled from
   eos_res(i_gas_constant) = R/mu, and
   pulse_electron_mean_molecular_weight already holds 1/mu_e, so
   profile column 'mu' is ~1e8, 'mu_e_inv' and FGONG var(14) are
   mu_e (inverted), and the Ledoux column gradL takes dln(R/mu) =
   -dln mu (composition term wrong-signed) with a spurious spike at
   the interior/envelope junction where column 52 is 0 -> ln(1e-30).
   GYRE ignores var(14) for adiabatic modes, so NO frequency impact;
   every profile-file analysis of mu/gradL is wrong.
2. eos/opal/esac06.f90:406-411 + rhoofp06.f90:176 (inherited
   esac06.f:477; tolerance change 2025-10-10): on the deriv_order=1
   trial calls from rhoofp06 only eos(1) is re-interpolated, but the
   tail still rescales the cv slot (x moles*R/tmass ~1e2) from its
   stale value on every call, so cv compounds until the next
   full-order call resets it; harmless in production, but it is the
   "eos(5) growing without bound" that the 2025-10-10 loosening of
   the rho(P,T) inversion tolerance from 0.5e-7 to 1e-5 was papering
   over. Consequence today: every OPAL06 run carries ~1e-5 relative,
   non-smooth solver noise in rho(P,T), 200x worse than the 1995/
   2001 paths, with oeqos06's P-consistency check commented out.
   Fix order: guard the tail scalings by deriv_order (byte-safe),
   THEN restore 0.5e-7 (output-changing).
3. eos/scv/eqscve.f90:148,202 (inherited eqscve.f:78/126; eqscvg
   has no smoothing at all -- the "eqscvg same" first written here
   was wrong): the upward-neighbour smoothing weight is 0.5*d/tol
   (weight on the shifted stencil: 0 at the cell boundary, 0.5 at
   d=tol, then a jump to 0) where continuity requires 0.5*(1-d/tol)
   to mirror the downward branch's (d+tol)/(2tol). Instead of
   removing the stencil discontinuity it halves it and adds a second
   jump at d=tol, in both logT and logP, over 40% of every cell.
   Step noise in rho, cp, grad_ad for every SCV-EOS run (the
   run_from_start_to_dbl and giant_differential_rotation OPALSCV
   decks). Reseed on fix.
4. core/model/rezoning.f90:845-852 (inherited hpoint.f "MHP 6/00" block):
   the start-of-step osplin of eps/esum onto rot_scr%old_esum/
   old_eps passes star%log_mass as the table abscissa AFTER the
   transfer loop overwrote it with the new grid (old count, new
   abscissae) -- effectively "old eps at the same INDEX", so it is
   mis-registered wherever points were inserted/deleted below.
   Feeds mid_timestep_model:165,174 -> Eddington-Sweet velocities in
   rotation_stability_setup, every rotating timestep. Fix: move the
   two osplin calls above the transfer loop (they belong with the
   omega/j/fp/ft/r0/eta2 splines).
5. core/burn_lib.f90:1504,1519,1537 (inherited engeb.f:823/836/852):
   dlnrate_dlnT for C13(a,n), C12(a,g), N14(a,g) is dscreen +
   rho/rate*(dS/dlnT) with rate = 1.157e22*rho*exp(screen)*S, so the
   analytic part is divided by ~1e22 -- the Jacobian sees only the
   screening derivative (~0) where the true value is ~20-30. pp/CNO
   use the analytic form and are fine. Hits every He-burning core
   (Henyey convergence in exactly the regime of the TAHB NaN).
6. kap/opal95/ll95tbl.f90:80 sharpened (inherited, DATA
   NZ/...,100,109,118/): with the X=1-Z tables read last (ix=10),
   slot 110 (Z=0.08, X=0) and slot 119 (Z=0.10, X=0) are overwritten
   by the X=0.94/0.92 tables; kap_lib's HB branch (Z>0.1, logT>7)
   calls getopal95 at Z=0.1 exactly, so a He-burning core (X=0)
   gets kappa(X=0.92, Z=0.08) -- ~0.28 dex too high at electron-
   scattering temperatures. Third independent candidate for the
   TAHB NaN besides helium_dt=0 and item 5.
7. io/read_controls.f90 (new-code): 72 DATA statements plus
   initialized declarations make the legacy locals (kttau, clsun,
   wmax, awind, tdisk, tolerances, s0_*, alphac, ...) implicitly
   SAVEd, so a second in-process yrec_run inherits whatever the
   previous inlist set for any control the new inlist omits.
   Breaks the yrec_capi re-entrancy contract; test_reentry runs the
   same inlist twice and cannot see it. Fix: explicit reset block at
   entry (or move them into a derived type reset by yrec_reset).
8. rotation/seculr/zahn_coupling_factor.f90:62-66 (inherited
   getfc.f:44-45): the header defines alpha = 1/2 dln(r^2 Omega)/
   dln r and the variable is even named half_dlnj_dlnr, but the code
   omits the 1/2 -- the alpha*U term in Zahn's f_c is double-
   weighted.

### NEW in pass 2 -- high-confidence agent findings (spot-check)

- atmosphere_derivs.f90:61 (modernization): T(tau) integrand reads
  live star%job%atm_choice instead of the kernel's cfg; on an Allard
  table failure envint_kernel flips only cfg, so that integration
  mixes an HSRA T(tau) with an Eddington start point.
- henyey_iterate.f90:133 -> henyey_coefficients.f90:300
  (modernization): envelope_zone_index is a plain local set only by
  mix at level>2 but passed at every level; the accretion entropy
  correction is applied to every zone at levels 1-2.
- am_advection_diffusion_coeffs.f90:552-559 (modernization): the
  "CORRECTIONS TOO LARGE" GOTO 950 (timestep-cut block) became an
  `exit` of the innermost loop only; the rejected substep closes
  normally and a later converged substep resets the flag. LDIFAD.
- microdiff_coefficients.f90:113-118/184-189 (modernization):
  locals read after a `cycle` that skipped setting them (F77 SAVE);
  rescued only by -finit-local-zero. Li/Be diffusion every step.
- gravitational_settling_setup.f90:245,316-321,350 (inherited):
  variable Coulomb log both fed into every Thoul coulomb_log(i,j)
  and divided into the prefactor while the time unit already
  carries the 2.2 -- rate biased by 2.2/lnLambda (Thoul, non-fit,
  coulomb_log_choice 2|3).
- equal_to_model.f90 asymmetric X floor/cap (inherited): flagged as
  a candidate for the 0.8 Msun "UNABLE TO SOLVE FOR NEW ABUNDANCES
  IN SHELL 1" abort (medium confidence; that message prints
  zone_begin, i.e. the range starting at zone 1).
- burn_lib lirate88 mode 2 ignores its arguments, so "end-of-step"
  Li rates are never computed (both slots hold start-of-step; comment
  at evolve_step.f90:541 disagrees with the code); dburn/dburnm read
  total_shell_mass uninitialized on the single-zone accretion path
  (SAVE lost); Itoh branch also has a 0/0 NaN if TCUT(5) < 7.
- solve_composition.f90:60: composition is intent(out) but read for
  the Newton initial guess (works only because gfortran does not
  exploit undefined-on-entry).
- rescale_model.f90:372 (inherited rscale.f:343): the Z-ramp block
  scales CNO by (Zold-Zc)/Zold (the REMOVED fraction) where the main
  block uses Zc/Zold; negative CNO if Zc > Zold.
- mdot.f90:267 reads zone_mass_grams(0) for fully convective
  accretors; secular_transport.f90:270,289 apply the Matt torque
  without the use_wind_torque gate.
- SCV pressure search lacks max(1,jj): a first lookup at 4.0 <=
  logPgas < 4.2 reads index 0 (eqscve+eqscvg, inherited); SCV ion-
  fraction ramp blend is a no-op (Saha values overwritten first).
- esac.f90 (OPAL95) has no k3==nt guard (t6_grid(nt+1) at the
  coolest rows; 2001/2006 added it); 1995 radsub applies the unit
  revision to P and S but not E/cv; t6rinterp dix (comment claims a
  SAVE) is a plain local.
- condopacpint.f90:130-158: the log rho < -6 extrapolation branch
  flips the sign of log sigma and extrapolates the wrong way.
- alfilein.f90:81/132 tests an uninitialized local latmtptau100
  instead of allard_use_tau100 (inherited typo; the tau=100 guard
  for old NextGen files never works).
- shape.f90 Radau central seed 6 vs 6/7; solid_body_omega "dI/domega"
  is really a*dI/da; max_diffusion_iters unbounded vs 16/50-element
  history arrays; setups.f90:118 Avogadro digit transposition
  6.0222137e23 (only the Debye-Hueckel coefficient, ~2e-5); lir
  returns result_y unassigned on the degenerate-table path.

### Verified-clean (negative evidence, pass 2)

Henyey elimination/solve and all coefficient partials; surfbc
triangle; envelope+atmosphere ODEs (modulo the fp row above); MLT
cubic; turnover walker; seismic integrals; Thoul matrix + LU;
Lax-Wendroff fluxes/BCs; Saha and fully-ionized derivatives (non-DH);
composition Jacobian (kemcom); mass-weighted homogenization; all
convection-zone modes; Kawaler/Matt/Reimers mappings; all three
T(tau) relations; ~240 legacy->canonical control copies and the
legacy-vs-inlist equivalence; controls_sync (364 members each way);
ludcmp/lubksb/polint/mmid/ratext/qgauss/splines vs NR; Lagrange/
spline opacity machinery and the rad/cond blend; OPAL95
extrapolation; all bare-external call sites in every partition
(argument lists match everywhere).

### Revised fix order (supersedes section 10's)

Batch 0 (byte-safe or uncovered, do first): intpt exit; esac guard;
esac06 tail-scaling guard; rezone osplin ordering (rotating runs
only -- check the matrix); read_controls reset block; diffuse_
composition else-i1; microdiff_coefficients locals; heburn dt=0
(reproduce TAHB first); dropped-SAVE family.
Batch 1 (pulse/profile, output-changing, reseed mesa baselines):
mu/mu_e_inv/gradL columns; then adjudicate sec-10 item 9.
Batch 2 (physics, reseed): alpha-capture Jacobian; ll95tbl slots;
condopacpint derivatives; rhoofp06 tolerance restore; SCV weight;
deuterium exponent; sneut; engeb Itoh; liburn; N15-vs-Z; Zahn 1/2;
quadrupole; trapzd; envelope fp row.
Then re-run the TAHB case: items helium_dt / alpha-Jacobian /
ll95tbl are three independent candidates for that NaN; fix batch 0
first and see which survives.

**Batch 0 status -- 2026-09-02, DONE (byte-safe part).** Landed:
intpt exit (numerics_lib); esac first-call guard; esac/esac01/esac06
tail scaling gated on `eos_index_inverse(slot) <= deriv_order`;
read_controls DATA -> entry-time reset block (all 72 DATA statements
and 27 initialised declarations in read_input; values unchanged);
microdiff_coefficients explicit zeros at skipped zones; burn_mix_
extrapolated explicit SAVE for the seven step-state locals; massloss
seeds. Gates: gate1 IDENTICAL; config matrix (16) + 4 solar cases
byte-identical to standard/; MESA pins, test_eos pass. test_reentry
gained a two-inlist form (single-inlist style; A sets s0_pp, B omits
it; B must equal a fresh B) -- verified to FAIL on the pre-fix read_controls and pass
after. Deferred to a rotation-path reseed batch (all output-changing
for rotating cases -- difrot, 3Msolar_GS_rot, Test_solar_GS_rot, the
cm_rot_* matrix cases): rezone osplin ordering, diffuse_composition
else-i1, mid_timestep_model deuterium arrays, rebuild_envelope omega
read-before-set. heburn dt=0 still awaits the TAHB reproduction.

**Rotation-path batch -- 2026-09-02, DONE (0747603).** rezone osplin
ordering, diffuse_composition else-i1, mid_timestep_model deuterium
arrays -> rot_scr, rebuild_envelope -> star%omega. Only the three
testsuite difrotmix cases changed (first difference at model 2 from
the envelope omega seed; final calibrated models within 2e-5 in log
Teff, surface X within 0.2%); reseeded. Example GS_rot case and all
non-rotating pins byte-identical.

**sec-10 item 9 adjudicated -- NOT a bug. REVERSED 2026-10-10: it
was a bug (section 13).** GYRE's mesa_file_m reads eps_eps_T and
divides by eps to get eps_T = dln eps/dln T, and MESA writes
d_epsnuc_dlnT (= eps * dln eps/dln T) into that column. The premise
"pulse_dlneps_dlnt is the log-log derivative used in ql_dt" was
wrong: ql = cccql*eps, so ql_dt takes the ABSOLUTE d eps/dlnT, which
is what engeb returns and what the field held. eps_total*field was
eps times the right value.

**TAHB NaN -- 2026-09-02, ROOT CAUSE = heburn dt=0 (2be7c30).**
Reproduced on the post-batch-0 build: Solar_m1p0feh+0p0_GN93_MESA_TAHB
dies at model 977, the first model with Y_c < atime(1) = 0.002. With
the He-shell branch computing a fresh limit (time_dy_total /
time_dy_shell, previously dead controls) the case runs to its stop
condition at model 998. The alpha-capture Jacobian and ll95tbl slot
items stay in Batch 2 as physics fixes, not crash candidates.

**Batch 1 -- 2026-09-02, DONE.** pulse_mean_molecular_weight now
holds mu = R/eos_res(i_gas_constant); the electron slot was renamed
pulse_electron_mean_weight_inverse and is written straight to profile
column 53 and FGONG var(14); envelope/atmosphere points supply mu from
the gas-pressure identity (R rho T/(beta P), same as eqstat's
specific gas constant) and the envelope now also fills column 16
(beta); gradL drops its composition term where mu is unavailable
instead of taking log(1e-30). Checked on a 50-model solar MESA-mode
run with mu/mu_e_inv/beta/gradL/brunt_N2 enabled: mu 0.62 (centre)
to 1.28 (neutral atmosphere), continuous across the interior/envelope
junction; 1/mu_e 0.84 at the centre; gradL-grada bounded (max 0.046
in the H ionisation zone). No reseed needed: the default profile
column set and the GYRE pulse format do not carry these columns, so
the MESA pins are byte-identical.

**Batch 2 -- 2026-09-02, DONE.** All 14 physics items plus one
modernization regression found during the pre-fix review
(audit/batch2-review-2026-09-02.md has the derivations): alpha-
capture Jacobians (reactions 8/10/11: missing 1/S factor, missing
T9**-3/2 in the resonant terms, dr1 index), deuterium T9**-2/3 (both
deutrate and engeb), engeb Itoh branch (absolute derivatives, and
the T line no longer built from the rho line), liburn/liburn2
radiative_frac orientation, sneut cap*cap, eqscve upward smoothing
weight, rhoofp06 tolerance back to 0.5d-7 (+ bracket check, cap 30,
non-convergence written to the run log), condopacpint derivatives
(conductivity-weighted mean, T inputs), ll95tbl unpacked slot layout
(n_opal95_xz 130), secular_transport GETFC gate back to lvfc (94c7f45
had switched it to ldifad), Zahn alpha/2, quadrupole rho stencil
(zone-1), trapzd (y-b1) offsets, envelope dr/dlogP 1/f_P,
model_to_equal Z slot. 13 of 15 are inherited from the F77 source;
rhoofp06 (2025-10) and the lvfc gate (2026) are not. Reseeded every
pin. Drift: calibrated solar models end within 1.2e-5 in log Teff,
5.7e-5 in log L, 2.5e-4 in X_c, with ~25% fewer models (the
deuterium phase is shorter); the 12/22-model pre-MS matrix cases
move by 0.02-0.31 dex in log L at model 2 already (deuterium
luminosity), the 0.3 Msun start->D_bl case reaches its stop at
1.06e-3 instead of 5.6e-3 Gyr; dbl->ZAMS byte-identical.
expected_test_net.out (deutrate x5400, sneut pair/photo/brems tens
of %) and expected_test_eos.out (rho(P,T) at the 1e-7 level)
reseeded; test_kap and test_atm unchanged. Left open: reaction 11's
N14(a,g) polynomial coefficients (0.177/3.94 vs CF88), whether
rotation_stability_setup:482 wants a logarithmic dlneps/dlnT (resolved
2026-10-10: no -- it needs the absolute one, see section 13),
compute_quadrupole's 1/R^4 header vs 1/R^3 code, radsub06's 0/0 on
the priming call.

**Batch 3 -- 2026-09-03, DONE.** The Batch 2 leftovers plus the
single-precision literal item from section 7-remaining. N14(a,g)F18
linear coefficient 0.117 (both copies carried 0.177, a digit
transposition inherited from the F77; the 3.94 is correct -- it is
2 x 1.97 in the derivative). Every unsuffixed REAL literal in
burn_lib and net_lib (362 inexact, 570 total) converted to d0/d-n
form, the two `**(2./3.)` exponents included. compute_quadrupole
header fixed to say 1/R**3 (the code always used R**3). rhoofp06's
table-priming esac06 call passes radiation flag 0 like every other
call in the file (radsub06 was dividing by a zero cv on that call
-- harmless because discarded, but an -ffpe-trap=invalid hit).
New NaN guard: converged_model_is_nan (stop_conditions) checks
log_L, log_Teff, age/dt and the zone-by-zone logT/logRho/logP/logR/L
of every converged structure before it is written; a hit is a
positive-ierr error (exit 1) with the slot named in the terminal and
run log. Before it, a run that went non-finite kept "converging"
(every comparison against NaN is false) to the end of its model
budget and exited 0. Reseeded every pin. Drift: the 12 testsuite
solar runs end within 5e-6 in log Teff, 3.3e-5 in log L, 8.7e-5 in
X_c (one case 853->854 models); config matrix, standard-solar and
run_from_* cases byte-identical or unchanged in the printed
summary; the ZAHB->TAHB solar case ends at the same model 1108 with
the He-burning age changed by 2e-8 relative. expected_test_net.out
reseeded (5.5e-6 max relative change -- exponent coefficients
amplify the ~6e-8 literal rounding); test_eos/kap/atm unchanged.
Reviewed and closed without a change: rotation_stability_setup:482
is dimensionally consistent as written (engeb's derivatives are
absolute, d eps/d lnT, so f*deps/dlnT + eps*(1-f-chi_T) is fine);
the read_starting_model ideal-gas core extension and the exact-zero
"absent species" guards (see section 7-remaining). Still open and
by design: a negative-ierr numerics_termination (solution diverged)
exits 0; the envelope/atmosphere pulse rows of stitched_model leave
the mu_e_inv/kap_T/eps columns unfilled.


## 12. Readability / maintainability sweep -- 2026-09-03

Seven read-only per-domain reviews (every file read in full),
asking two questions: does the logic make sense on reading, and is
there a clearer way to write the same code. Reports and a
consolidated summary with cross-domain themes and a six-batch plan
(R1 comments/dead code, R2 named indices, R3 shared helpers, R4
explicit data flow, R5 derived-type de-duplication, R6 the
number-changing items with one reseed) are in
audit/readability-sweep-2026-09-03/ (SUMMARY.md first). Eleven bugs
found on the way and verified against the source are in its
section 1.1 -- among them a modernization regression
(read_starting_model:829 linear Lsun where log10 is needed, on a
branch no deck runs), the rhoofp01 twin of the Batch 3 rhoofp06
priming fix, and a one-way swap in envint_kernel's envelope
reversal.

R1-R5 were executed 2026-09-03..04 (7ef705c -> eece94b1, 75
commits, 225 files, +8309/-13186) in three waves of parallel
worktree agents; every commit class A, the 37-pin selection
byte-identical after every wave, aux battery 22/22, ZAHB->TAHB spot
check unchanged. Highlights: named species/rate/table indices
throughout, the henyey flag relays and kenv/katm gone, atm_get
takes an explicit step config, callees report decisions and the
drivers flip star%job%, one kap table-set type per family with two
instances (five clone files deleted), one OPAL-EOS vintage type
(quadeos01/06, t6rinteos*, eqbound*, gmass06 deleted), one envelope
refit helper, one rates vector, engeb returns a record. The
execution record with per-batch detail, the eleven-item list of
author decisions for R6, and the agents' corrections to the audit
is audit/readability-sweep-2026-09-03/EXECUTION.md; the seventeen
agent reports and their briefs are under its reports/. R6 is not
started.


## 13. Architecture audit -- 2026-10-10

Four newcomer tasks (an extra energy term, a new opacity/EOS option, a
rate update / new isotope, a new angular-momentum transport process)
were traced end to end; the findings and the proposed target
organization are docs/TARGET_ARCHITECTURE.md (Appendix B lists the
bugs). docs/GLOSSARY.md is the naming authority; docs/HOW_YREC_WORKS.md
now uses current names. Bugs found (origin noted per item):

- **ldifad dead path -- DONE.** The advective transport option reads
  equal-grid coefficients nothing computes (nor did F77); it is inert
  except in rotating runs with instability transport, where
  secular_transport now stops with ierr = 1 (test_error_exit.py
  test_advective_transport_rejected). No pinned output changes.
- **Pulse eps_eps_T / eps_eps_rho wrong by a factor eps -- DONE.** Not
  inherited: 2ed398ca (2026-08-30) multiplied engeb's absolute
  d eps/dln derivative by eps a second time, misled by the field names
  pulse_dlneps_* (section 11's sec-10 item 9 ruling, now reversed).
  The writers now copy the field; zone_dlnepsilon_*, pulse_dlneps_*
  and rot_scr%dlnepsilon_* are renamed *deps_*. The rotation use
  (rotation_stability_setup) was always right: there f*deps/dlnT is
  added to epsilm*(1-f-chi_T), consistent only for the absolute
  derivative -- this closes the open question in Batch 2's notes.
- **star%am_transport_convective_flag never assigned -- DONE.**
  Inherited: F77 main.f's LCZ(JSON) was a local passed only to
  CRRECT -> GETROT and never set, so the Omega(j) inversion that
  henyey_iterate runs on every Newton iteration (rotating runs) treated
  every zone as radiative instead of enforcing solid-body rotation over
  the AM-convective zones, as getw does. rezone computed the right
  flags but stored them in the write-only cz_flag_start;
  read_starting_model computed and discarded them. Both now write
  star%am_transport_convective_flag; cz_flag_start removed. Drift, all
  rotating cases only (byte-level: 9 legacy logs + the GS_rot MESA
  baseline; 26 non-rotating logs byte-identical): calibrated solar
  models at 4.568 Gyr |dlog L| <= 3e-5, |dlog R| <= 1.2e-5,
  |dX_c| <= 7e-5, log Teff unchanged to 6 digits; along the tracks
  (mostly the fully convective pre-MS) |dlog L| <= 0.0019,
  |dlog R| <= 9e-4. Reseeded.
- **Two d(p,g) rate copies differ by 0.68% -- DONE.** Inherited
  (deutrate.f vs engeb.f): deutrate turned CF88's N_A<sigma v> into a
  per-gram rate with 3.0115d23 = N_A/2, engeb with N_A/2.013553 (the
  deuteron mass, as in its isotope table) -- in the rate and in the
  convective-overturn cap. Now one burn_lib function, dpg_rate, plus
  the constants avogadro_dpg / deuteron_mass_amu, used by both; its
  arithmetic is engeb's token for token (bitwise-equal to the old
  expression at 16,441 (T, rho) points, rate and cap), so only the
  deuterium depletion rate moves (x 0.99327). Drift (32 of 35 legacy
  logs + both MESA baselines; byte-identical: cm_basic_composition and
  the m0030 seed->start and dbl->ZAMS runs): every run ends on the same
  stop; calibrated solar models at 4.568 Gyr |dlog L| <= 4.4e-5,
  |dlog R| <= 1.5e-5, |dlog Teff| <= 1e-5, |dX_c| <= 1.2e-4, models to
  solar age +-4; pre-MS config-matrix cases at model 12 (D burning)
  dlog L = +3.8e-4, dlog R = +2.0e-4; m0030 start->D_bl |dlog L| 1e-5.
  expected_test_net.out (deutrate line, x 0.99327) and all those pins
  reseeded; the GS_rot MESA case now writes 8 profiles instead of 9.

Not yet checked (reported by the audit agents): beta14 defined
differently on the Yale and OPAL/MHD paths; the opacity ramp's
derivative blending; max_delta_j_by_iter(16) overflow; the envelope
overshoot distance gated on envelope_overshoot_active in evolve_step
but on lovstm in evolve_angular_momentum. (All four were since
recorded in bug_sweep and fixed: beta14 in O18, the overflow in O14,
and in round 1B the ramp (O18) and the gate (O10).)

### Phase 1 (network) on yrec-next -- see docs/TARGET_ARCHITECTURE.md

- **Table-driven implicit burning -- DONE (6846ee78).** net/network_lib.f90:
  the network as species + reaction rows (rate row, rate law, change
  list); one implicit_burn_step builds the equations and Jacobian from
  the table. kemcom's hand-coded 7-species system is gone
  (solve_composition 423 -> 104 lines). Agrees with kemcom to 3e-14 on
  20,000 random cases.
- **Table self-check -- DONE (9c216c31).** emitted_mass per row; every
  row conserves baryon number; the table is printed and pinned in
  test_net.
- **One rate evaluation -- DONE (35db7fa5).** net_lib's
  nuclear_reaction_rates feeds both rates (composition) and engeb
  (energy, derivatives, fluxes); the duplicated block is gone.
  Bit-identical to both former copies on a 6,150-point grid.
- **S-factor derivative scales normalised per reaction -- DONE.**
  Inherited from F77 remap.f: the S'/S and S''/S scales of reactions
  2-7 were divided by pp's Solar Fusion I S0 (4e-22 keV b), making
  them ~1e-22 and deleting the q2..q5 terms of He3+He3, He3+He4,
  C12+p, C13+p, N14+p and O16+p (the deck S' values were ignored).
  Each now uses its own S0 (5.4e3, 0.53, 1.34, 7.6, 3.5, 9.4 keV b,
  from the F77 data line). With the deck defaults the scales become
  1.24, 1.14, 1.00, 1.004, 0.54, 2.0. Rate changes near the solar
  centre (log T 7.1): He3+He3 -1.9%, He3+He4 -1.3%, C12+p +5.9%,
  C13+p +0.1%, N14+p -4.9%, O16+p -14% (pp unchanged). Solar models
  at 4.568 Gyr: |dlog L| <= 1.4e-4, |dX_c| <= 3.8e-4, |dlog Teff|
  <= 6e-5, |dlog R| <= 2e-5; 16 solar-age pins reseeded, 19 short
  pre-MS/config pins byte-identical.
- **Exact T-derivative of reactions 1-7 -- DONE (89c1fa42).** The
  Jacobian term now carries the S'/S'' scales; test_net checks every
  slot's analytic dln(rate)/dlnT and dln(rate)/dln rho against centred
  differences (pinned). N14+p was off by 5.4e-4, O16+p by 7.7e-3.
- **rates takes the composition vector -- DONE (fb6ddfd6).**
- **Deuterium in the composition path's screening -- DONE (b3f5a322).**
- **LNEWNUC = .false. restored -- DONE (fff3deb5).** A 2026 regression
  (rename campaign dropped the SSTANDARD copy): the flag left every
  pp/CNO rate zero. New test_physics::test_legacy_cross_sections.
- **neutrino_flux_table cutoff guard -- DONE (9be2a129).**
- Deliberately left as special operators (documented in network_lib):
  deuterium (exponential sub-stepping with the overturn cap), Li/Be
  (liburn), eqburn's equilibrium mode, the Be7/N15 branchings. Making
  D an explicit network species changes the pp-chain model itself
  (p+p -> d no longer instantaneous), a physics decision, not a
  restructuring. The species count from the table (the literal 15 in
  ~45 declarations) moves to Phase 5 (state), where the arrays become
  allocatable.

### Network reorganization (yrec-next) -- burning code into net/

Rate rows into net_lib (d3b3d440); nuclear energy generation as the
side-effect-free net routine nuclear_energy with engeb as its adapter
(b8fb1ff7); eqburn into network_lib (5153a25e); deuterium (deutrate ->
deuterium_rate, dburn, dburnm) into net/light_elements.f90 with the
model state as arguments. All byte-identical. Bugs seen on the way,
left for a decision (physics changes):
- **dburnm adds grams to a dimensionless 1 -- FIXED (mass-weighted).** star%accreted_mass_fraction
  is the mass accreted this step in g (wind/mdot.f90); dburn mixes it
  mass-weighted (X*M + X_acc*M_acc)/(M + M_acc), dburnm as
  (X + X_acc*f*M_acc)/(1 + f*M_acc). Active only in rotating runs with
  mass accretion.
- **dburn's single-shell accretion branch uses total_shell_mass unset
  -- FIXED (both integrators set it from the shell's mass).**
  (zero only through -finit-local-zero), so a lone radiative surface
  shell under accretion takes the accreted deuterium and ignores its
  own.
- dburn and dburnm are otherwise one algorithm (units, rate source and
  the 1e-11 / 1e-14 thresholds differ): merge once the two points above
  are settled.
- **Li/Be burning never sees the end-of-step model -- FIXED (flags
  swapped at the three lirate88 calls).** lirate88 was
  called with flag 1 at the start of the step (current model = the
  start-of-step model, stored in star%rate_*) and flag 2 at the end
  (recomputed from star%*_start into star%rate_*_start), so liburn's
  start/end rate interpolation uses start-of-step rates throughout.
  Inherited from F77 (the flags were swapped). Now flag 2 at the start
  (start-of-step model -> star%rate_*_start) and flag 1 at the end (the
  converged model, or the mid-sub-step model in the rotation loop ->
  star%rate_*). Structure unchanged; surface Li7 at 4.568 Gyr -0.088 dex
  (noGS_norot) and -0.113 dex (GS_rot rotating), Be9 < 0.001 dex. A
  calibration that tunes mixing to the solar Li abundance shifts.

### Information flow (yrec-next) -- results through arguments, stages in order

- **compute_zone_energy returns everything -- DONE (f1585425).** The
  neutrino loss, alpha-capture and He3 energies, fluxes and Be7 came
  back through star% scalars; per-shell reaction rates and branchings
  were stored and never read (removed).
- **mix -> core/step/composition_step.f90 -- DONE (86fd404d).**
- **The composition step is called by evolve_step, not by the
  structure solver -- DONE.** henyey_iterate (crrect) refreshed the
  surface boundary condition, re-ran the composition step at levels
  >= 3, then iterated. It is now two calls, refresh_surface_bc and
  henyey_iterate, and solve_level runs the three stages in that order
  (surfbc reads the surface composition, so it must stay first).
- **Open: the accretion term of the entropy equation covers every zone
  at levels 1-2.** henyey_coefficients adds the accreted layer's T and P
  changes (rot_scr%delta_log_*) to zones at or above
  envelope_zone_index. That index is the composition step's envelope
  edge at levels >= 3, but at levels 1-2 it was an unset local of
  crrect, 0 through -finit-local-zero, so every zone gets the term
  there. Preserved explicitly in solve_level. Only runs with
  use_mass_accretion and mass_accretion_rate > 0; levels 1-2 are
  predictors, so the converged model is affected only through the
  starting point of levels 3-4. Likely unintended; fixing it changes
  accretion runs.
- **core/step/convection_geometry.f90 -- DONE.** The CZ-base interpolation
  (three copies: observables_lib, turnover_timescale, burn_step's
  locate_cz_base), the pressure scale height behind the envelope
  overshoot depth (evolve_step, evolve_angular_momentum) and the
  overshoot-edge search (twice in locate_cz_base) are now
  cz_base_fraction, pressure_scale_height and first_zone_above;
  locate_cz_base moved there as locate_surface_mixing_base. Each caller
  keeps its own gradients (plain or rotation-corrected) and its own
  overshoot switch (envelope_overshoot_active; since round 1B rotation's
  sub-steps take convection_lib's envelope_overshoot_depth, O10).
  Byte-identical.
- **The overshoot edge's zone width from one model -- DONE (round 1B,
  bug_sweep O10).** locate_surface_mixing_base found the end-of-step
  overshoot edge in the current radii but took the width of the zone
  above it from the start-of-step radius (logR_start), so cz_base_frac
  mixed two models; it now takes r(k) - r(k-1) from the current model
  (86b54640).
- **One trace-element integrator for deuterium and Li/Be -- DONE.**
  net/light_elements.f90: burn_exposure, surviving_fraction and
  accreted_survival (a species destroyed at a rate interpolated over the
  step, linearly in time for D or in log for Li/Be; closed form, plus a
  Simpson rule for steadily accreted gas). They replace dburn's
  sub-steps (which summed to the same integral without accretion) and
  liburn's sub-stepping plus rational extrapolation (which converged on
  it to 1e-6; checked against a replica of the old algorithm to 4e-8).
  average_li_be_over_cz no longer writes the adjusted CZ-base rate into
  star%rate_* (the rotation sub-steps carried it into the next
  sub-step's start rates) and lost its branch on star%log_rate_*_prev >
  0, which a natural log of a rate per second never is (the members are
  gone). A leftover write(*,...) that printed on every refinement under
  accretion is gone.
- **Open: surface Li7 has a noise floor of ~0.005 dex.** Found while
  measuring the integrator change: the deuterium closed form alone
  (mathematically the old sum, different only in roundoff) moves surface
  Li7 at 4.57 Gyr by +0.0053 dex in noGS_norot, because a marginal
  convective zone at the start-of-step CZ base flips in 46 of 348 models
  and the start-of-step CZ rate average uses that integer zone index (the
  end-of-step one is interpolated within its zone by cz_base_frac).
  Interpolating the start depth the same way would remove most of it.
- **rotmix burns on the rotation sub-step's own rates -- DONE.** The
  network burn in each rotation sub-step (mid_timestep_model -> rotmix)
  took its rates from rot_scr%reaction_rate_by_zone, a copy the last
  composition step left: the rates of the end-of-step structure from the
  previous iterate. Deuterium and Li/Be in the same sub-step already used
  the midpoint model; the network now does too (network_rates_of_model,
  passed to rotmix as an argument). The relay is gone, with rezone's
  regridding of it, which covered 7 of its 15 rows. Measured on
  GS_rot (the only shipped case with rotational mixing): |dlog L| 8.5e-5,
  |dlog Teff| 6e-6, |dX_c| 2.2e-4 (X_c lower), surface Li7 +1e-4 dex.
- **One name per index; Q-values in the reaction table -- DONE.** The
  rate vector's rows 1-13 had a second set of names (rr_*) for the r_*
  slots; the cross-section slots shared the s_ prefix of the network
  species (now xs_*). Each network-table row now carries its Q-value and
  chain, He3(He4,g) is split by Be7 branch, and nuclear_energy sums the
  energy and the chain shares from the table (reaction_energies) instead
  of a hand-written list of Q-values beside it. Adding a reaction is now
  its rate formula plus one table row. Byte-identical at print precision
  in solar noGS and the config matrix (roundoff only: f + (1-f) for the
  branches, and association order).

### Module naming (yrec-next, 2026-10) -- docs/GUIDELINES.md naming rules

- **Sweep -- DONE (cfd4b460, 166b30d2, 8d4bdcbb, 4766b8c0, bd754c07).**
  Every file is named after its module; _lib remains only on the domain
  facades (atm_lib, eos_lib, kap_lib, math_lib, net_lib, numerics_lib,
  wind_lib); every other module is a noun. Ten modules had carried _lib
  only because they contained a procedure of their own name; those
  procedures are now verbs (compute_nuclear_energy, advance_composition,
  advance_rotation_substep, apply_secular_transport,
  compute_temperature_gradients, run_microdiff, ...). In net/ every
  procedure follows the verb rule, and net_lib is a pure facade.
- **Open: the state modules.** star_info_lib, rotation_scratch_lib and
  point_scratch_lib keep their names until the Phase 5 state split
  (docs/TARGET_ARCHITECTURE.md section 4.2) replaces them.
- **Open: facade-only use for eos, kap, atm, numerics.** (Status
  2026-10-29: FACADE_ONLY_DOMAINS lists all seven star-free domains,
  and integration_parameters is gone since 97c00d5a; the text below is
  as written in 2026-10.) Only net/ is in
  check_boundaries' FACADE_ONLY_DOMAINS. The others are still entered
  through internal modules, mostly table state: read_controls and
  read_starting_model set yale_eos_tables, scv_eos_tables,
  opacity_tables and atm_tables directly; henyey_iteration and
  rebuild_envelope read yale_eos_tables (Debye-Hueckel); the envelope
  integrator and stitched_model use atm_tables, atmosphere_structure,
  envelope_structure and t_tau_relations; envelope_integration_kernel
  and read_controls use integration_parameters. Each needs its facade
  to expose an interface (setters for the table paths and flags, the
  structure profiles as types) before its domain joins the list.
- **Open: procedure names outside net/.** The verb rule was applied
  outside net/ only where a module clashed with its routine; the rest
  follow it as code is touched.

### net/ hygiene (yrec-next, 2026-10) -- the evaluation's six items

- **DONE, bitwise identical:** compute_nuclear_energy in explicit steps
  on one composition array (35e5f699); compute_reaction_rates in named
  steps (8f619439); the compiled-out Li/Be midpoint variant in its own
  file (9274053d); burn_step's five region loops as one burn_regions
  list, burn_step private, explicit imports (71a9bfb7).
- **DONE: test_net covers the solver, trace integrator, energy and
  table.** Closed forms for burn_implicitly, the integrator against
  closed forms and quadrature, eps at three reference points with
  derivative checks, and each table row's Q against AME2020 mass
  excesses.
- **FIXED (664c2fbc; see the 2026-10-11 follow-ups below): N14(a,g) ->
  O18 deposited too much.** q_mev = 5.815 implies a mean neutrino energy of 0.256 MeV.
  The F18 beta+ decay (endpoint 0.634 MeV, mean positron energy
  0.250 MeV) gives about 0.38 MeV, about 0.42 with the 3% electron
  capture branch. The inherited value looks like the mean positron
  energy was taken for the neutrino's. The fix is q_mev of about
  5.65 MeV; it changes helium-burning runs, so it needs a measured
  commit. Every other beta+ row (N13, O15, F17, Be7, B8) matches the
  literature to within a few keV.
- **Open: store_li_be_rates zeroes both rate sets past the first cool
  shell,** whichever set it is filling. Making each call clear only
  its own set changes surface Li slightly (measured earlier), so it
  needs a measured commit.

### net/ re-evaluation follow-ups (yrec-next, 2026-10-11)

All bitwise identical (test_net pins, gate1, config matrix, full run).
- **DONE: the mathematical constants are parameters** (529d3fb3). ln10,
  cc13, cc23, cpi and the rest were assigned by setups at run time, so
  net/ silently computed with zeros unless setups had run. Each
  compile-time value is bit-identical to the run-time one.
- **DONE: net_lib exports 35 names, not 62** (ad723f2a): only what the
  rest of the code uses. The individual rates, the table and the
  thermal-neutrino routines stay internal.
- **DONE: test_net pins the remaining pieces** (deaf3c55): the
  equilibrium burn, burn_deuterium_region (accretion included),
  compute_li_be_rates, the deuterium cap and the solar neutrino fluxes.
- **DONE: the equilibrium burn (eqburn) rewritten**, 201 lines to 90
  (6101fe95), and burn_deuterium_region in named steps (772c8220).
- **DONE: comments in current terms** (ff9b569b): no ALL-CAPS or
  "logic unchanged" boilerplate left in net/'s code, and one comparison
  style throughout.
- **DONE (ccd1918c, below): the level-1 equilibrium burn is dropped.**
- **Left as is: Timmes' sneut** (1,357 lines of external code with
  saved tables). It is why compute_nuclear_energy cannot be pure.
  (Pure since 78f58053, 2026-10-29: the saved tables are parameter
  arrays.)

### net/ to 9 (yrec-next, 2026-10-11)

- **DONE, bitwise identical: simeqc and burn_implicitly are pure**
  (ef4c50f1); in net/ only Timmes' neutrino routines and their callers
  are not (they are since 78f58053, 2026-10-29).
- **DONE, bitwise identical: net/ uses no star_info_lib** (d06db92b). The
  slot constants live in the constants-only modules composition_layout
  and neutrino_flux_layout (state/), which star_info_lib re-exports;
  check_boundaries forbids star_info_lib in net/. They cannot live in
  net/: numerics uses star_info_lib.
- **DONE, bitwise identical: each reaction's rate lives in its table
  row** (c2955bdd): rate law, S-factor fit, scale slot, screening
  constants, burning regime. Adding a reaction is one row plus its slot
  name. Two departures from TARGET_ARCHITECTURE 4.5(b): rate laws are
  integers dispatched in compute_screened_rate, not procedure pointers
  (the table stays a compile-time constant and everything stays pure);
  and each law applies the screening exponent inside its own formula,
  not the driver after a bare fit, because exp(a + b) and
  exp(a)*exp(b) differ in the last bit. Rate scale factors are still
  referred to by slot (scale_slot), not by name (by name since
  77dfc919, 2026-10-29: each row's scales are at its own reaction
  slot).
- **DONE, measured: the level-1 equilibrium burn is dropped** (ccd1918c).
  The predictor pass ran the implicit network and then overwrote X (and
  Z, C12, O16 in helium burning) with an explicit equilibrium-He3/CN
  estimate; both passes now burn the same way and the second copy of
  the burning equations is gone. The hydrogen-shell timestep limiter
  reads dX/dt from the table (compute_abundance_rates).
  logT_cutoffs(2) and (3) are now read and unused.
  Drift, full pin set: pre-MS, ZAMS and config-matrix cases
  byte-identical; the 16 solar-age cases move, most by 1e-6 to 2e-5 in
  log L at the solar age, but up to |dlog L| 3.8e-3 on the early main
  sequence (Test_solarGS98_dif) and |dX_c| 1.1e-3 at the solar age
  (Test_solar_GS_norot_gray). Root cause: time discretization. The
  composition step runs once per Newton level, on a structure the
  predictor influenced, so the result carries an operator-splitting
  error of the timestep. With Test_solarGS98_dif at a 4x finer timestep
  the two predictors agree to 8.5e-5 in log L (2.5e-7 at the solar age),
  while both standard-timestep runs sit 3.6-3.7e-3 from that solution,
  equally far: the predictor moves the answer inside the standard
  timestep's own error. (A 2% change in the convergence tolerance moves
  it by 1e-6, so this is not solver noise.) Reseeded: the 16 legacy logs
  and the two MESA baselines (same file sets); backup in the session's
  backup_pre_series4.
- **DONE, measured: N14(a,g) deposits 5.646 MeV** (664c2fbc; was 5.815,
  which implied the mean positron energy as the neutrino loss). No
  pinned case reaches helium burning; a horizontal-branch run moves by
  |dlog L| <= 4.2e-8 (its seed has already burned its N14).


### Phase 3: kap/ (yrec-next, 2026-10-11)

All bitwise identical (test_kap, gate1, test_net, config matrix).
- **DONE: kap is reached only through kap_lib** (ce886f00): the outside
  uses of opacity_tables were dead, as was the llaol switch.
- **DONE: test_kap pins every family** (a19e49a0): the production
  combination, OPAL92 and LAOL89 with two Z tables, Kurucz 1990 and
  Alexander 1994/95 (no deck uses the legacy families).
- **DONE: kap reads no star** (6e979f91): kap_settings_t, filled by the
  star layer's opacity_settings (setup/microphysics_settings.f90) and
  installed by kap_init; the readers open their files with newunit;
  the conductive table is read at kap_init from
  star%job%conductive_table_path (read_controls no longer opens it);
  the surface-mixture slots move to composition_layout.
- **DONE: one module per family** (fe63ec5c): 35 files, 32 of them bare
  routines, become 9 modules; routines named as verbs (legacy names in
  TARGET_ARCHITECTURE appendix A); the Kurucz lookup's alternate return
  becomes a logical in_table.
- **DONE: hygiene and comments** (f7107efd, f3b505c6): real(dp), private
  by default, explicit imports, one comparison style, comments in
  current terms; kap/README.md.
- **Open:** the readers still branch on end= labels; util's xrng4 is a
  bare routine kap calls without an interface; the unit-number controls
  (opal95_table_unit, icondopacp, ...) are still set by read_controls
  but read by nothing.

### Phase 3: eos/ (yrec-next, 2026-10-11)

All bitwise identical (test_eos, test_kap, test_atm, test_net, gate1,
config matrix) except where noted.
- **DONE: each OPAL vintage has its own table-loaded flag** (85f74924):
  the three readers shared one flag, so loading one vintage kept the
  next from reading its own table in the same process (a latent bug;
  no run loads two vintages).
- **DONE: test_eos pins every configuration** (8cd2d244): OPAL 1995 and
  2001, SCV only, Yale only, numerical derivatives, diffusion of Z and
  the Debye-Hueckel correction, besides the production SCV + OPAL 2006.
- **DONE: eos reads no star and is reached only through eos_lib**
  (c00a9a20): eos_settings_t, filled by the star layer's
  equation_of_state_settings and installed by eos_init; the OPAL table
  path comes from star%job%opal_eos_table_path and eos opens it; the
  Debye-Hueckel composition and the SCV envelope table are set through
  eos_lib.
- **DONE: alternate returns become in_table** (afbec93f): esac* and
  oeqos* report an OPAL miss through a logical, with identical control
  flow.
- **DONE: one module per family** (1ab2dc75): 42 bare routines become
  opal95_eos, opal2001_eos, opal2006_eos, mhd_eos, scv_eos, yale_eos and
  blended_eos; OPAL's and Daeppen's routines keep their names (legacy
  names in TARGET_ARCHITECTURE appendix A).
- **DONE: hygiene** (02edee58, a15d1dc7): real(dp), private by default,
  explicit imports, one comparison style, assumed-shape arrays (not in
  the vendored MHD readers), constants as parameters, seven procedures
  pure.
- **DONE: eos_init is a list of steps** (5cbfb7a0): each family reads its
  own tables; the Debye-Hueckel constants are parameters (bit-identical
  to the run-time values); a missing Fermi or SCV table returns ierr
  instead of crashing.
- **DONE: comments in current terms** (778208e2); eos/README.md.
- **Open:** the MHD path has no pin (its tables are not shipped).
  rhoofp01's density-edge table differs from opal01_density_index_edge
  at rows 78-80 (113 against 115), as in OPAL's code; making them one
  table would be a measured change. The three OPAL vintages are near
  copies of each other (esac*, rhoofp*, radsub*). beta14 still means
  different things on different paths (TARGET_ARCHITECTURE appendix B).
  The unit-number controls iopale, fermi_unit, iscvh/iscvhe/iscvz and
  unit_zams_*/unit_centre* are set by read_controls but read by nothing.
- **Fixed after the full battery** (841ff500): the module merge had
  renamed eqstat2 inside a message string too, so the 0.03 Msun
  dbl-to-ZAMS pin's log read "blend_eos: BETA is negative" where it
  read "EQSTAT2: ..." (numbers identical). The message keeps its text;
  merge_family no longer renames inside strings. The kap merge
  (fe63ec5c) renamed seven 2026-written error messages the same way;
  no pin reaches them and they now name the routine that prints them.

### Phase 3: atm/ (yrec-next, 2026-10-11)

All bitwise identical (test_atm, test_eos, test_kap, test_net, gate1,
config matrix, the testsuite's Allard and Kurucz solar models).
- **DONE: test_atm pins every path** (ecea0ce0): besides the Kurucz,
  Castelli/Kurucz and Allard NextGen 2 lookups, the Allard tables at
  tau = 100, the old NextGen 1 layout, a lookup outside the Allard
  tables, and the three T-tau relations. read_allard_tables now closes
  its unit, so the tables can be read twice in one process.
- **DONE: atm reads no star and is reached only through atm_lib**
  (85575e1b): atm_settings_t, built by the star layer's
  atmosphere_settings; tables opened with newunit; atm_get_surface_pt
  dispatches the tables itself and returns P and T as arguments, with
  the caller's current atm_choice (surfbc switches it); the atmosphere
  integration point and the envelope/atmosphere structure profiles
  move to core, which computes them.
- **DONE: one module per table family** (d9909c9f): kurucz_atmosphere
  and allard_atmosphere replace five bare-procedure files; atm_init is
  three steps.
- **DONE: hygiene and comments** (249b7a03, 3e5479cb): real(dp),
  private by default, explicit imports, one comparison style, eight
  procedures pure, comments in current terms; atm/README.md.
- **Open:** read_allard_tables's check that an old NextGen 1 file cannot
  give the tau = 100 point tests latmtptau100, a never-set misspelling
  of the allard_use_tau100 flag, so that misconfiguration reads unset
  tau = 100 tables instead of stopping. Fixing it changes no pinned
  output but is a behaviour change. The accretion branch of
  change_mass (formerly wind/massloss) reads the shared atmosphere point
  after an Allard lookup that may have failed (kept as it was). The atm_table_file_unit
  and allard_table_unit controls are no longer read.

### eos/ follow-up: interface, derivatives, solvers, OPAL (yrec-next, 2026-10-11)

From an evaluation of eos/ (readability ~6, maintainability ~5.5,
hygiene ~8.5 out of 10). All bitwise identical (domain tests, gate1,
config matrix, the testsuite's Allard and Kurucz solar models, the
Debye-Hueckel 0.03 Msun case) except where noted.
- **DONE: the derivative contract** (1c177c25, b96442be): test_eos
  checks every derivative against centred finite differences at six
  points per configuration; eos/README.md states what each one is. It
  found:
  - dlnrho_dlnp_dt was d(dln rho/dln T)/dln P (renamed dlnrho_dlnt_dp);
  - with an OPAL table, the six second derivatives are the Yale
    solution's while density and the first derivatives are OPAL's
    (off by 8-180%, one sign flip);
  - in the Saha-to-fully-ionized ramp the blend omits the ramp weight's
    T dependence (eqstat2.f's WT1 line is commented out) and blends
    QDTT/QDTP as fully + w*saha (it never forms the differences);
  - of eos_eval's inout arguments only the density (the fully ionized
    iteration's starting guess) and saha_state carry information in.
  use_numerical_derivatives agrees with finite differences to ~1e-6.
  All of these are recorded, not fixed: correcting them is a physics
  change (they feed the Newton Jacobian, so they should affect
  convergence rather than converged models, which is untested).
- **DONE: eos_result** (5d39f836): one named record replaces the 24
  slots and the 31-argument eos_eval. The families take it as r, so
  20-30 argument lists become 3-9. log T and log P are intent(in).
- **DONE: the Yale solvers as named steps** (cdda0898, 9e0169dd):
  compute_saha_eos (447 lines) and compute_fully_ionized_eos (288)
  become drivers over 4 and 6 steps, with records for the state the
  steps share. The Saha solver's hidden SAVE guesses are now module
  variables. Prather's symbols stay, with a notation key, rather than
  long names that would bloat the algebra.
- **DONE: the OPAL fold** (522fdf58): one compute_opal_eos for all
  vintages, one loop in blend_eos, and the 2001/2006 code merged into
  opal_eos with esac/readcoeos/t6rinteos folded, branching on the
  vintage only where they differ. The OPAL code drops from 3238 to
  2688 lines; rhoofp01/06 and radsub01/06 differ in algorithm and stay
  two, and the 1995 code keeps its own state layout.
- **Open:** the derivative findings above; the MHD path is still
  unpinned (it compiles against the new record); beta14's two
  definitions.

### wind/ dissolved: braking into rotation, mass change into core (yrec-next, 2026-10-11)

From an evaluation of wind/ (~4.5/10). Four files repeated one
sub-stepped loop and two solid-body forms. The structure factor
travelled through star%job. massloss and mdot took 21 and 25 star
fields as arguments, and the two halves of the domain shared nothing.
All bitwise identical: test_braking, domain tests, gate1, the config
matrix (cm_rot_kawaler and the two mass-loss decks among them), two
accreting variants of cm_massloss_const against the previous commit,
and the full battery.
- **DONE: test_braking pins every braking path** (8ac25953). It covers
  the convection-zone form, with:
  - the Matt law with and without Rossby or B-field scaling, saturated
    and sub-stepped;
  - the Kawaler law with and without tau_cz scaling, inactive, and on
    its error path.

  It also covers the solid-body form for both laws.
- **DONE: magnetic_braking** (be9f634d). rotation/magnetic_braking.f90
  replaces matt_wind, kawaler_wind, wind_spindown_matt, wind_spindown,
  matt_structure_factor and wind_lib with two entry points:
  - brake_convection_zone, one loop over a law-dependent domega;
  - compute_solid_body_braking, where the Kawaler form is the Matt one
    with f_cen = 1.

  The structure factor is a function result, so the
  star%job%structfactor control is gone. log10_radius_from_l_teff
  moves to physical_constants and also replaces observables's
  log_r_surface_cm, which was the same expression.
- **DONE: mass_change** (5e46b707). core/step/mass_change.f90's change_mass
  and apply_mass_change (formerly massloss and mdot) read the model
  from star, so they take 3 and 8 arguments. mdot's mu output, always
  overwritten before use, is a local.
- **DONE: the wind domain is gone.** wind/ and libwind.a are removed,
  and check_boundaries drops the domain.
- **Open (kept as they were, now each in one place):**
  - the solid-body Matt f_sun lacks 1/G (the gl item above);
  - the Matt law ignores wind_loss_active;
  - with B-field scaling but no Rossby scaling, the Matt convection-zone
    iteration scales Omega by a tau_cz that is only set with Rossby
    scaling. The torque is then zero, and test_braking shows the step
    removes no angular momentum. The 2026-08-31 sweep noted the read;
    the original read a stale SAVEd value instead. The solid-body form
    ignores B-field scaling without Rossby scaling;
  - change_mass resets the envelope entropy to zero, so accretion's
    R/P/T correction is a zero shift. It still rounds the radii through
    exp10/log10. The convection zone's new mean thermal energy is
    computed and never used.

### numerics/ revamp (yrec-next, 2026-10-11)

From an evaluation of numerics/ (~4.5/10). It was one 3012-line
numerics_lib with 38 procedures. About 1,300 of its lines were comments,
largely one repeated header. Four procedures carried one caller's
physics, eight read star_info_lib's json, six kept blanket SAVEs, and
there were duplicate families: three tridiagonal solvers and five
spline pairs. It had no test of its own. All bitwise identical (test_numerics,
test_rotation, test_eos, the domain tests, gate1, the config matrix,
the testsuite's Allard and Kurucz solar models, the Debye-Hueckel 0.03
Msun case, and the full battery) except three error messages.
- **DONE: test_numerics pins every routine** (94536a04), error paths
  included. Under gcov only unreachable lines go unexecuted.
- **DONE: single-caller routines move to their domains** (18f2b895,
  3d809025):
  - trapzd and qgauss (with the integrand func) become
    rotation/shape/shell_quadrature;
  - tridia becomes secular_transport's solve_angular_momentum_transport;
  - intpt becomes mhd_eos's interpolate_mhd_table.

  test_braking became test_rotation to pin the rotation pair, and
  test_eos pins intpt.
- **DONE: five topic modules behind numerics_lib** (b71ea887):
  cubic_spline, quadratic_spline, table_interpolation, linear_solvers,
  bulirsch_stoer. numerics is star-free and facade-only.
  - kspline/splinc became natural_spline; ksplint/splintd2 fold into
    splint; ctridi and tridiag_gs became solve_tridiagonal.
  - The saved state of bsstep, ratext, lir and intpol went (ratext's
    tableau is a record bsstep holds for one step), along with lir's
    unused resume-the-search option.
  - integration_parameters moved to state/.
- **DONE: bsstep integrates an ode_system** (278fa171). The envelope's
  twelve pass-through values became the kernel's envelope_equations,
  per the "physics never inside the numerics" principle (TARGET_ARCHITECTURE
  P2).
- **DONE: hygiene and a README** (8193b431).
- **Found, kept as they were (recorded, not fixed):**
  - bsstep's step-underflow test compares h with the hydrogen fraction
    (the F77 X+H.EQ.X, where X was the hydrogen-fraction argument, not
    the independent variable X0). bsstep now takes the reference as an
    argument, and the envelope passes X.
  - A step's error is the largest non-NaN scaled error, NaN only when
    every component is. This came from how the compiler handled
    max(0, |e|) and a NaN-skipping max, which Fortran leaves
    processor-dependent. Resizing bsstep's arrays changed the
    instructions chosen and turned the 0.03 Msun deck's clean stop
    (its atmosphere integration starts from NaN) into STOP 1. That
    behaviour is now written out explicitly and pinned. The gate1
    and config-matrix decks did not catch it; the Debye-Hueckel deck
    did.
  - The quadratic spline's knot cases 3 and 4, and its sign-flip
    guards, cannot be reached through osplin: slopes keeps every slope
    below twice both adjacent secants.
- **Open:** the Numerical Recipes routines (cspline, splint, polint,
  ludcmp/lubksb, hunt, locate, bsstep with mmid and ratext) remain a
  licensing liability
  (MODERNIZATION_CHANGES). Replacing them changes results at round-off.

### mixing/ split: convection/ and rotation's burn-settle-mix (yrec-next, 2026-10-11)

mixing/ held two unrelated things: convection physics, used by core
and rotation, and the burn-settle-mix sub-stepping, used only by
rotation. All bitwise identical (test_convection, test_rotation,
test_numerics, the domain tests, gate1, the config matrix with its
overshoot and semiconvection decks, the Allard, Kurucz and
Debye-Hueckel decks, and the full battery).
- **DONE: test_convection pins the convection physics** (1639147b):
  the gradient on every path, the zones with every kind of overshoot
  (Yale EOS scale heights), homogenization.
- **DONE: burn-settle-mix moves to rotation** (960e717e): rotmix (live)
  and the compiled-out Bulirsch-Stoer path (burn_settle_mix,
  burn_mix_extrapolated, burn_li_be_midpoint).
- **DONE: convection/ is a star-free domain behind convection_lib**
  (238a7be2):
  - modules temperature_gradients, convection_zones, semiconvection
    and convection_configuration;
  - settings installed every run card (mixing length, Lsun) plus a
    setter for zenvm;
  - the overshoot region (star%iov1/iov2) returned through arguments,
    and the gradient takes in_overshoot_region;
  - star%iovim and the always-zero star%alfmlt/phmlt/cmxmlt removed;
  - core and rotation now call convection through an explicit
    interface, which exposed am_convective_regions' intent(in)
    convective flag (element num_zones+1 is written).
- **Open:**
  - DONE 2026-10-11 (the author chose to comment it out): the
    Bulirsch-Stoer burn-plus-mix path (about 770 lines in rotation/) is
    now plain comments, its two call sites in evolve_angular_momentum
    commented out and their always-false switch folded away. Its
    burn_li_be_midpoint was that path's own variant of core's
    burn_li_be, not a live duplicate.
  - rotmix's name is misleading: it burns and settles helium, it does
    not mix. To be addressed in the rotation series.
  - Semiconvection has no standalone test (it needs the opacity
    tables); cm_semiconvection pins it.

### io/ revamp: the controls reader, the model files, the pulsation writers (yrec-next, 2026-10-11)

io/ held a 2,477-line controls reader (one routine, parmin's descendant)
and eight external procedures called through implicit interfaces. All
bitwise identical: test_controls compares every deck's star%ctrl and
star%job, and the quick check, test_reentry, test_inlist_convert,
test_mesa_output and the full battery compare the runs.
- **DONE: test_controls** (89b04418): reads all 313 decks in examples/
  and testsuite/ through read_controls and dumps every element of
  star%ctrl and star%job (generated dump code) against
  io/test/expected_controls/.
- **DONE: the generators run and are checked** (2b32c077, 384b3d73):
  gen_inlist had broken on a moved file; all five generators take
  --check, and test_generated_files runs them. sstandard is documented
  as a legacy-only control in the registry instead of by hand.
- **DONE: the reader split by job** (fe347c28, b10d37ff): controls_reader
  (read_controls, read_input), legacy_controls (the namelist variables),
  run_files, derived_controls and run_cards. The settling grid mapping
  moved to rotation/microdiff (4ce14a01).
- **DONE: the defaults in one routine** (a56aab9f): every legacy variable
  was zeroed and then defaulted on each read; set_legacy_defaults now
  assigns each once. The three binary-model units, never read, are gone.
- **DONE: derivations on the canonical names** (9364934f): the derived
  controls were computed on the legacy names after they had been copied,
  then copied again in three re-sync blocks (21 controls). They now work
  on the canonical names, and read_input reads as its sequence of steps.
- **DONE: model_files and pulsation_output modules** (f7d50b4c): the .mod
  writer and reader, the YREC7 and MODEL2 readers (26 arguments each),
  and the FGONG, GSM and two GYRE writers now have explicit interfaces.
- **DONE: controls.defaults documents the real defaults** (c3f40675): 188
  documented defaults were wrong (mostly "0.0 (implicit)"); gen_inlist
  now takes them from the code, and 69 registry descriptions that were
  migration notes describe their controls.
- **DONE: io/README.md and comments** (7ebca0e3, 064ca119): the COMMON-block
  history in controls_buffer and legacy_controls (about 900 lines) gave
  way to short headings.
- **DONE: I/O errors stop the run cleanly** (2026-10-11, after the
  entries above): every open and namelist read in io/ and every output
  writer's open checks its status; check_io reports "cannot <action>
  <path>: <reason>" and returns ierr. A missing starting model or a
  misspelled control used to end in a Fortran runtime error.
- **Open:**
  - DONE 2026-10-11 (the author chose "code is the source"): each
    control's default is written once. 50 legacy defaults that repeated
    their canonical twin's controls_buffer initializer now mirror it
    (alphac = overshoot_alpha_core), the registry's default column is
    gone, and gen_inlist stops if a live control has no default in the
    code. The legacy namelists are frozen: new controls are new-format
    only. Doing this found tscut's lost F77 default of 6.0 (restored).
    (Not yet true for 180 legacy names, whose literals in
    set_legacy_defaults disagreed with their canonical initializers;
    6085de4c, 2026-10-29, made the initializers the one source.)
  - read_yrec7 and read_model2 return 26 header values, most of which the
    caller discards; a header record would shorten both.
  - monte_carlo_file1_path and monte_carlo_file2_path are NUL-filled when
    a deck leaves them unset (pinned by test_controls).
  - Ten decks cannot start on their own: six class exercises name a
    relative startmodels/ directory, and four testsuite decks start from
    another run's output. They now stop with "cannot open the starting
    model"; test_controls records that.

### rotation/ series: element diffusion split out, modules, README (yrec-next, 2026-10-12)

All bitwise identical (the new tests, test_reentry, the quick check,
the solar GS decks rotating and not, the three testsuite
rotating-mixing decks, and the full battery).
- **DONE: pins first** (491adc36, 94c33ff4): test_diffusion (now
  test_element_diffusion) runs both settling routines on a synthetic
  solar-like model. No deck used the original gravitational_settling,
  which a deck gets whenever it turns on settling without LNEWDIF.
  test_rotation gains the rotating structure (moments of inertia,
  omega from j, the shape factors, viscos).
- **DONE: element_diffusion/ is its own domain** (f2d05f1e, bc215a7b,
  fb0aa9d6, ce7648e2): settling is not rotation physics (core settles
  non-rotating models through it). Topic modules behind
  element_diffusion_lib, whose diffuse_elements makes the
  original-or-newer choice both callers used to make; its own scratch,
  reset through the facade; a README.
- **DONE: rotation's procedures are module procedures** (6c08a206,
  b4ea1bd1, d380df08, 5e650c72): its 41 external-procedure files became
  topic modules (rotating_shape, moments_of_inertia, omega_profile,
  am_regions, viscosity, and in seculr am_transport_coefficients,
  circulation, rotational_mixing, am_grid, transport_checks; the driver
  is evolve_rotation). rotmix, which burned and settled but did not mix,
  is burn_and_settle in mid_timestep_model. Rotation stays facade-free
  (the author's decision, confirmed 2026-10-12); check_boundaries lists
  the six procedures core and setup call.
- **DONE: evolve_angular_momentum reads as its steps** (e7d66a5b).
- **DONE: comments and README** (rotation/README.md): the migration
  history, F77 banners and stale file references gave way to
  descriptions; rotation_scratch_lib's 32 "former common" groups have
  topical headings.
- Found: use_thoul_fit and use_thoul_diffusion act only in the original
  settling routines. rotmix declared the enclosed mass intent(in)
  although settling converts it in place (now inout).

Round two (2026-10-12), after a rating of rotation/ at 5.5/10; all
bitwise identical (the rotating solar deck, the three testsuite
rotating-mixing decks, the quick check with the config matrix at every
commit, and the full battery at 43f852c1):
- **DONE: the secular transport is pinned** (19f8ba45): test_rotation
  runs am_transport_grid -> am_diffusion_coeffs -> the solve -> the map
  back -> the composition mixing on a synthetic model, through the
  first and second iterations, the secular and dynamical shear bands, a
  mu-gradient band, the GSF modes, lvfc, constant background diffusion
  and no transport in the core.
- **DONE: the long routines read as their steps** (db16932a, f8efd576,
  2bcdc80a, 4f939ca0): apply_secular_transport, circulation_velocities,
  advance_rotation_substep, burn_and_settle, check_angular_momentum and
  am_transport_grid are hosts whose internal procedures are named steps;
  no two rotation procedures share a name.
- **DONE: the scratch holds only what rotation shares** (27d6e05a,
  58702a54): what nobody read went (the max_domega_dr loop, the
  always-zero mu-gradient velocity, fact1-6, fgsfj, the potential
  terms, two derivative copies), core's mass-change state moved to
  star, and the spline tables are the routines' locals. Names say what
  they hold: the interface structure (density_interface, ... for dm,
  pm, tm, hs3, delami, delmi, epsilm, qdtmi), mid_scr with the star%
  names it interpolates, the chi grid (eq_chi, num_eq_points).
- **DONE: layering** (65768aed): rotation_stability_setup left setup
  for rotation/seculr/stability_coefficients, its header giving the
  coefficients' equations; core imports rotation's scratch only where
  it uses it. shell_physics stays in core: every run calls it at the
  start, and rezone for envelope overshoot.
- **DONE: a settings record** (43f852c1): rotation_settings
  (rotation_configuration) holds the 54 controls rotation reads, named
  for what they do (walpcz is cz_rotation_law_exponent, constfactor
  wind_constant, ...); setup/rotation_settings_setup builds it and
  run_yrec installs it each run card. check_boundaries'
  CONTROLS_FREE_DIRS keeps rotation off star%ctrl/star%job.
- **DONE: comments** (7dabe3f8): the ALL-CAPS F77 comments became
  descriptions with equations and references; comments that
  contradicted the code now describe it (the mixing grid is in chi;
  convergence is on j; di_domega is (omega/2) dI/d omega; the "_mid"
  structure is at the sub-step's end, not its middle).
- Found:
  - mu_gradient_scale (fmu) has had no effect since the always-zero
    mu-gradient velocity went; the record leaves it out.
  - The reversal safeguard in check_angular_momentum enters only where
    omega exceeds 1 rad/s (as F77 checkj.f), so it practically never
    acts. checkj.f's authors made the first negative j stop the run
    (IREDO.GT.0 replacing .GT.3); the message's "3 attempts" is stale.
- **Decided (2026-10-12):**
  - Kept and documented (docs/HOW_YREC_WORKS.md section 4.6, the
    README, inhibit_by_mu_gradient): the mu gradient is counted twice
    in the Eddington-Sweet inhibition (inhibit_by_mu_gradient adds
    d ln mu/d ln P to a margin that already includes it), so mu
    gradients cut U_ES by at most a half. Inherited from F77 (setupv.f,
    vcirc.f); changing it would move every rotating model.
  - Fixed: apply_secular_transport returned without setting redo_flag
    when the model was stable on the first iteration, so after a redo
    the stale flag would rewind the clock again; it now starts false.
  - Commented out, like the Bulirsch-Stoer path: the advection-diffusion
    transport (LDIFAD: am_advection_diffusion_coeffs, banded_solver, the
    advection branches of the live routines, the theta term, some 40
    scratch arrays and henyey's derivative copies; a rotating run that
    sets the flag still stops), and mass_change's rotation-scaled solar
    wind (and its four star members).
- **Open (behaviour; each needs a decision and a measured commit):**
  - At a transport region's ends, the equal-grid zone sums take in a
    convection zone below (above) whenever the neighbouring zone is
    convective, but the change goes back into it only when the end
    zone itself is (am_grid and rotational_mixing alike).
  - check_composition checks species 5-11 on the last iteration,
    before secular_transport mixes them; 12-15 are never checked.
  - max_delta_j_by_iter has 16 slots; nothing caps max_diffusion_iters.
- **Open (structure):**
  - Settling converts star%m to Bahcall & Loeb units and back in
    place; the round trip can change its last bit every step. Working
    on a copy would fix it but changes results at round-off; it needs
    a measured commit. (Since O16's fix, c66901c9, only the original
    settling routines do; microdiff converts copies.)
  - Rotation calls core's shell_physics and the light-element burn;
    core's convection_geometry reads mid_scr.
  - burn_and_settle and core's composition_step each size the settling
    sub-steps from the helium settling timescale with near-identical
    code; element_diffusion could own it. DONE (997f64fa, 2026-11-10,
    round 1: element_diffusion's `plan_settling_substeps`, which both
    call).

### core/ Stage A: modules, layout, named steps, comments (yrec-next, 2026-10-12)

Readability without changing results: every commit byte-identical on the
quick check with the config matrix, the rotating solar and testsuite
decks, and three "core extras" no pinned deck covers (a TAHB deck that
rescales its model and burns helium, a solar deck writing the
neutrino-flux table, the accreting cm_massloss_const variant), compared
with a frozen 66d7788f binary; the step splits also on pulse output
(GYRE and FGONG, 84 files).
- **DONE: yrec_libs links again** (23779e3b): the per-domain archives
  missed math/ and element_diffusion/.
- **DONE: util/ dissolved** (91011457): core/step/timestep_control,
  core/run/yrec_version; xrng4 into kap's LAOL89, zero into the MHD EOS.
- **DONE: every procedure a module procedure** (8c9a69d3): the 23
  external procedures of core/ and setup/ in 16 topic modules; noun
  routine names became verbs (compute_surface_boundary for surfbc,
  compute_henyey_coefficients, prepare_run, set_up_constants_and_tables,
  ...). The compiler now checks every call; none needed a change.
- **DONE: core/ by stage** (f7789ad4): run/, step/, structure/,
  envelope/, model/ (with setup's rescaling, rezoning, shell
  boundaries), diagnostics/; setup/ keeps the settings builders.
- **DONE: the long routines in named steps** (442ea9b2, fef25296,
  aab69ed9, 5d7fbd0e, 102e7713): compute_henyey_coefficients,
  henyey_iterate, compute_surface_boundary, the envelope integrations,
  rebuild_envelope, read_starting_model's steps, rescale_model,
  map_user_inputs, rezone's steps, compute_timestep, the mass change,
  the turnover walker, the pulse points.
- **DONE: the math-lib contract per scope** (2ae7ee15): check_boundaries
  walks the scopes; refresh_surface_bc lacked math_lib (crmath builds
  only).
- **DONE: comments and core/README.md** (9337e932): 688 ALL-CAPS lines
  became descriptions with equations; henyey_solve's rows derived.
- **FIXED (behaviour, one path): the shallower envelope refit**
  (4f34e95f): read_starting_model's log R added Lsun in erg/s for log
  Lsun since the 2026-08 modernization (6e31b68d), so moving the
  fitting point outward failed in the envelope integration. No pinned
  deck takes the path.
- **Spot-checked (2026-10-12): all real.** The 0.03 Msun ZAMS pin
  (run_from_dbl_to_zams Test_m0030_feh0_noGS_ZAMS) was re-pinned for the
  refit fix: it used to stop in the envelope integration, now it refits
  and stops at its first evolution model (MODEL FAILED TO CONVERGE,
  OPAL06 density inversion in the degenerate interior) -- as it does
  with the refit switched off; this deck cannot evolve in the current
  code, a separate question.
  - **FIXED, group A (0d66503f): guards** that act only where the code
    misbehaved (overruns in rezone's X/Z insertion,
    extend_core_toward_center, convection_geometry, the turnover
    stencils; divisions by zero for a zero mass-change rate and a zero
    settling sub-step count; rescale_z = 0 zeroing Z; the senv = -1e-12
    reversal; the Allard-fallback integrand; the envelope shifts'
    convective flag; the burn locals below the cutoff in the pulse
    output; the mass change's debug print; the calibration's 14-cycle
    message).
  - **FIXED, group B (bc874267..3d065901, one measured commit each;
    all inherited, the HR-motion read from the 2025 ENTIME fix):**
    update_total_mass's m(0) (dm(1) from the center, as the rezone);
    the eps_grav partials' 1/chi (Newton path; every deck moves at the
    solver tolerance, |dlog L| peaks 1.5-1.8e-4 near the ZAMS as a
    ~1e4 yr timing shift, finals within 2e-5); the end-age floor, 1e-3
    of the age (only final dt's change); the HR-motion limit's start L,
    now star%surface_luminosity_lsun_start (nz_start goes; one
    testsuite deck moves within its own timestep sensitivity); the
    atmosphere's first slope with f_P (rotating decks, <= 1.9e-4 near
    the ZAMS); each triangle vertex's own Teff (spot decks, <= 3.2e-5).
  - **FIXED, group C (91a6b567..67d711a7; all inherited, each shown on
    a scratch deck, the 21 decks of the check byte-identical):** the
    wind removes dJ once (it removed dJ + <j>|dM|); the convection
    zone's law is omega ~ r^walpcz in mass_change and envelope_rebuild
    too; the Z ramp's CNO factor Z_new/Z_old (CNO/Z was 0.23 in the
    ramped core against 0.69); a reused model is rescaled once, and the
    relative species target no longer overwrites its control (Li7/X
    was 1e-12 after a second card, now 10^(value-12)); switching back
    from gray to a table starts a new triangle.
  - **Found while checking, open:** with -fcheck=all the decks tried
    (cm_base and the two mass-loss decks) stop at the start, in
    stitched_model's atmosphere_radius_cm, which reads
    env_log10_radius(num_env_points) with num_env_points = 0 when the
    starting model's stitched model is built (before any envelope is
    stored): the first stitched model's atmosphere radii come from
    memory outside the array. Output only. Also: three testsuite
    Allard decks (0.03, 0.05 and 0.1 Msun) stop with MODEL FAILED TO
    CONVERGE after 50-100 models, the same before this series.
- **The 0.03 Msun deck (e16b304a): a stop it can reach, and why it
  fails.** Its central-H stop never triggers in a brown dwarf, and
  every YREC version fails to converge (a Newton two-cycle) later in
  the contraction: the F77 original after 210 models (0.047 Gyr),
  370ae06d..b4673635 after 179, 0304e269 after 83, today after
  77. The unified deck's coarser mesh, tolerances, iteration levels,
  timestep limits and triangle made it fail on model 1; the deck now
  has the original's values and stops at 50 models (re-pinned).
  - Drift against the F77 original at equal age (original settings):
    dlog L -2.3e-3 at 0.006 Gyr, -2.0e-2 at 0.008, -8.4e-2 at 0.012;
    up to b4673635 it was below 2e-7. Bisected to Batch 2 (0304e269),
    and within it to item 2, the CF88 d(p,g)3He rate's T9**(-2/3)
    (was +2/3, about 5000x slower at 1e6 K): restoring the old power
    alone brings the drift to -9.4e-5. Deliberate physics; no fix.
  - The failure point is not one bug: on b4673635, Batch 2's eqscve
    blend fix alone moves it from 179 to 62 models (drift 1e-4),
    its rhoofp06 fix alone to 210 (drift 1e-9), the deuterium rate
    alone to 83; the other files leave it at 179. The solve is
    marginal here, and small changes move where it breaks. Open if
    the deck should evolve further: the two-cycle itself.

### core/ Stage B: kernels with unit tests, the star as an argument (yrec-next, 2026-10-13)

Every commit byte-identical on the check's 21 decks and the core extras
(and, where they apply, the Kurucz, Allard and Debye-Hueckel decks);
the full battery runs on the series' end.

- **DONE: the rule and the ratchet** (49cea924). GUIDELINES' star rule
  6: equations and algorithms live in star-blind kernels with strict
  intent and a unit test (STAR_BLIND_FILES); drivers gather from the
  star and store back. check_boundaries' STAR_ACCESS_BUDGET may only go
  down per directory.
- **DONE: four kernels with tests.**
  - The structure equations at one shell, `evaluate_shell_equations`
    (14c2215a): `test_structure` checks every partial against finite
    differences on a TAMS model (OPAL, tolerance 3e-3) and a birthline
    model (Yale EOS, 1e-4); with 18869257's 1/chi removed it fails.
  - The mass change's masses, wind angular momentum and accreted
    composition (a7349330): `test_mass_change`, conservation to
    round-off; fails with bc874267 or 91a6b567 reverted.
  - The rezone's regridding (2f0eb509): `test_regrid` pins the
    regridding's non-conservation (60-point model: J -1.3e-3, X +1.7e-4,
    Y -3.3e-4, falling as h^2).
  - The envelope triangle's geometry and fit (7d904caf):
    `test_triangle_fit`, exact planes, the inside test, the reflections.
  - Also star-free now: the envelope integrands (87348acc), and
    circulation_velocities' formulas (e9c00d7f; apply_secular_transport
    in named steps, fbc153a8).
- **DONE: state documented and tidied.** state/README.md and
  setup/README.md (4bea0c8b): every star member's meaning, unit,
  writers, readers and lifetime. 14 misleading members renamed, 4 dead
  ones removed, 1 made a local (b3a6675b).
- **DONE: the star as an argument** (802b3cdb). 81 core procedures take
  `type(star_info), intent(inout) :: s`; only run_yrec, yrec_reset, the
  C API and the tests name the global (core: 124 references, 2
  importers, from 3166 and 29). io/, rotation/, element_diffusion/ and
  setup/ still use the global.
- **Open, with proposed fixes (to decide later).** Found by the tests
  and the reviews of this series. Each entry says what the fix would
  change.
  1. **Triangle** (core/structure/triangle_fit.f90): reflect_until_inside
     never ends for a zero or negative tri_delta_teffl/tri_delta_logl, or
     a model file whose stored orientation disagrees with its vertices;
     the fit has no pivoting, so collinear fitting points, or two
     vertices at the same fitting-point log T, give Inf/NaN silently.
     The triangle is refitted only between iteration levels, so the
     Newton iteration itself always sees one linear boundary row.
     Proposed: check the two controls (> 0) at the read and the stored
     orientation at the model read; cap the walk (e.g. 1000 steps) with
     a clean error; stop with a message when the fitting points are
     near-collinear. Keep the arithmetic (pivoting would move every deck
     at round-off). Byte-identical for valid decks.
     **DONE** (d2ff6886): the walk gives up after 1000 reflections (the
     battery's decks need at most 11), the fit refuses a relative pivot
     below 1e-10 (the decks never go below 6e-3, on the 0.05 and 0.1
     Msun Allard decks), and the read refuses non-positive sizes. The
     model-read orientation check was left out: with the walk capped, a
     wrong orientation ends in the same clean error, and a stored
     triangle that the run discards would have been refused for
     nothing.
  2. **Rotation** (rotation/seculr): cz_moment_of_inertia is intent(out)
     but read before it is set (works because the caller set it); the
     dynamical-shear limit wmin in compute_shear_velocities comes from
     the plain difference quotient while its trigger uses the centred
     gradient, so it can overshoot omega(i-1) or go <= 0 (log NaN); the
     U_GSF correction picks its branch with wmin instead of omega(i-1).
     Proposed: intent(inout) (byte-identical); wmin from the same
     gradient as the trigger and the branch from omega(i-1), after
     measuring which decks reach that branch; one measured commit.
     **intent(inout) DONE** (2d62df76); the wmin fix remains.
  3. **Rezone** (core/model/rezoning.f90): the deuterium gate reads
     xa(h2, nz) with the pre-rezone nz; when it is false,
     deuterium_burning_rate_start stays in old-mesh order (read by
     mid_timestep_model). Proposed: read the new surface; regrid the
     rate unconditionally. Measured; expected drift at round-off or none.
  4. **Accretion mixing** (core/step/mass_change_kernel.f90): mixes as if
     the zone were uniform (X(jenv) M_cz); the step uses two definitions
     of M_cz; with jenv = 1 the zone compresses about m(1). Proposed: mix
     with the zone's true content, the sum of X dm, so species are
     conserved exactly; one definition of M_cz. Changes accreting runs
     only (no pinned deck accretes).
  5. **Jacobian** (core/structure/shell_equations.f90, eos/): the
     convective gradient's L dependence is not linearized; its P and T
     derivatives near the adiabat rest on the EOS's grad_ad derivatives
     (off by up to 72% of the entry, < 1% of qt); the OPAL tables' dln
     rho derivatives agree with finite differences to 2e-3. These change
     convergence, not converged results. Proposed: first run the 0.03
     Msun deck with numerical derivatives for these entries (item 8);
     fix them only if that cures the two-cycle.
  6. **State** (state/README.md section 5): about 19 members are written
     but never read; envelope_hydrogen_fraction is read by kap_init and
     the kind cards before the first card sets it; envelope_radius is
     written twice per model; check_star_contracts does not split
     statements at ';'. Proposed: remove the dead stores (the diagnostics
     stored but never written -- fxion_zone, scp, the two He3
     luminosities, pulse_dlnrho_dlnp -- and the always-zero MLT pulse
     arrays are removed, the author's decision of 2026-10-13); check whether
     kap_init uses the unset envelope X (likely overwritten before use)
     and set it first if it does. **Dead stores DONE** (c4f359c8,
     452101af), except dlnrho_dlnp and dlnrho_dlnt, which reach the next
     coefficient pass through an intent(out) dummy; the envelope X,
     envelope_radius and the ';' split remain.
  7. **Out-of-range read** (core/diagnostics/stitched_model.f90):
     atmosphere_radius_cm reads env_log10_radius(0) when the starting
     model's stitched model is built before any envelope is stored (it
     stops -fcheck builds at startup). Proposed: take the outer shell's
     radius as the photosphere when the envelope is empty (changes only
     the starting model's atmosphere radii in profile output); then add
     a -fcheck=all run of the config matrix to the battery.
  8. **Low-mass convergence** (one investigation): the 0.03 Msun Newton
     two-cycle and the 0.05 and 0.1 Msun Allard testsuite decks that
     stop converging. Proposed, on the 0.03 Msun deck: log the triangle
     fit's conditioning up to the failure (item 1), try numerical
     derivatives (item 5), and find where the corrections alternate
     (surface rows, convective interior, EOS table edges); a fix only
     once the cause is known.
  Proposed order: the byte-identical safety work (items 1 and 7's
  -fcheck run, 2's intent); the small measured fixes (3, 4, 2's limit,
  7's radius); 6 after the output decision; then the investigation (8,
  with 5).

### Scratch with a one-step lifetime; inlist group names (yrec-next, 2026-10-13)

Every commit byte-identical on the check's 21 decks, the core extras,
the Kurucz, Allard and Debye-Hueckel decks and test_reentry. The test
for scratch: poison a record with NaN at every step start; if every
deck stays byte-identical, nothing in it outlives a step.

- **DONE: the envelope integration's results are the star's.** The
  envelope and atmosphere points (s%env_points, s%atm_points,
  s%atm_point) go to the kernel as arguments (b7c5ef69); the
  integrands' point physics is the kernel's own variable (50bd4313).
- **DONE: the stitched model is the star's record, s%stitched**
  (1cc08918).
- **DONE: every surface EOS call passes its composition**; the
  Debye-Hueckel side channel (eos_set_debye_huckel_composition) is gone
  (fbdc6b97).
- **DONE: the central EOS call's Saha state is the star's** (9837d1a8).
- **DONE: inlist groups &control and &physics** (01931c03), the legacy
  YREC names, in place of &star_job and &controls; an inlist with the
  old names stops with the command that renames them
  (tools/upgrade_inlist.py DECK.inlist).
- **DONE: rotation** (0f2d50a9). moment_of_inertia_tolerance (the F77
  TOLERI, never set) is an optional argument of omega_from_j,
  enforce_rotation_profile and solid_body_omega; omega_mid, the
  solid-body iteration's first guess at the next step, is the star's;
  yrec_reset no longer restores rot_scr, mid_scr and circ_scr.
- **DONE: element diffusion** (a82ada96). The run log's "settling
  suspended" latch is the star's; reset_element_diffusion is gone.
- **Open, with proposed fixes.**
  1. **TOLERI is zero**, as in the F77, so solid_body_omega always takes
     its 20 Newton corrections except in the transport's loosened
     iterations. Proposed: a real tolerance (e.g. 1e-12), measured; it
     moves omega at round-off and saves time.
  2. **DONE (2d62df76): check_angular_momentum loosened
     rotation_settings%shape_tolerance** by writing the settings record
     and restoring it; the shape takes it as an argument now, as
     inertia_tolerance is passed.
  3. **Core writes rotation's scratch within a step**: the rezone stores
     the previous model's physics on the new mesh in rot_scr%old_* (and
     del_grad_diff_interface), and convection_geometry reads mid_scr's
     gradients. Proposed: the step driver owns that record and hands it
     to the rezone and the rotation driver as an argument, so
     rotation_scratch_lib is rotation's alone.

### rotation/ Stage B; element diffusion, setup and io take the star (yrec-next, 2026-10-13)

Every commit byte-identical on the check's 21 decks, the core extras,
the Kurucz, Allard and Debye-Hueckel decks, test_reentry and the unit
tests; the full battery runs on the series' end.

- **DONE: omega_profile is star-free** (25f04291): the disk-locking test
  takes the model's age (disk_gate_age_gyr) as an argument.
- **DONE: rotation's leaves are star-free** (ae031e5b): circulation's
  velocities and the Zahn factor are arguments; magnetic braking reads
  the solar units from the settings record and the step's tau_cz and
  P_phot from a wind_conditions record; viscos takes kappa and c_P and
  returns nu and K; the grids take L_sun from the settings record.
- **DONE: the drivers take s** (5241a1db); rotation names the global
  nowhere (budget (0, 0)).
- **DONE: core no longer writes rotation's scratch** (56aa2e6f). The
  start-of-step physics on the step's mesh is the star's step snapshot
  (s%old_gradT, ...); the rezone's store into
  rot_scr%del_grad_diff_interface was dead (poisoned after the rezone,
  every rotating deck byte-identical) and is gone; burn_li_be takes the
  gradients it locates the mixed region's base with. check_boundaries:
  rotation_scratch_lib and element_diffusion_scratch are their domains'
  alone.
- **DONE: eight rotation kernels are star-blind, with physics tests**
  (b98eb3bf). test_rotation_kernels: the spherical limits of I, fp and
  ft and their growth with omega (1 - fp as omega^2, 1 - ft as
  omega^4); omega_from_j gives each radiative zone and the convective
  envelope back their J; the AM diffusion conserves J (round-off), takes
  exactly the wind's surface term, keeps a solid body; the composition
  mixing conserves each species; the Kawaler exponents. The AM solve
  moved next to its system (am_transport_coefficients).
- **DONE: element diffusion is a star-free domain** (926f34ef): a
  settings record (diffusion_settings) installed per run card; the
  helium switch and the run log's latch come in through
  diffuse_elements. It joins STAR_FREE_DIRS.
- **DONE: setup takes s** (3c6b54fe): the settings builders read it
  intent(in); map_user_inputs writes it.
- **DONE: io takes s** (02c388b2): the 30 readers and writers that touch
  the star. solver_diagnostics() stays star-free (the run log's copy of
  the control, installed by the controls read), so its star-free callers
  are star-free in fact.
- Now only run_yrec, yrec_reset, controls_sync and the tests name the
  global star.
- **Open, with proposed fixes.** (Items 1-3 done 2026-10-28, apart
  from item 1's kernels and tests; see the next section.)
  1. **Rotation's module scratch.** secular_transport,
     mid_timestep_model, circulation, stability_coefficients, am_grid,
     equal_grid and rotational_mixing still share rot_scr, mid_scr and
     circ_scr, and so cannot be star-blind kernels yet. Proposed: per
     sub-step records passed explicitly, kernel by kernel, each with a
     check in test_rotation_kernels (the circulation and instability
     velocities against their limits: no shear velocity for a solid
     body, U_ES ~ omega^2 at fixed structure).
  2. **The controls read and the global.** read_controls(s) is handed
     the global star by run_yrec, while controls_sync's
     store_controls_to_star writes the global directly: the same object
     reached two ways inside one call. Proposed: controls_sync takes s
     (tools/gen_controls_state.py).
  3. **The global itself.** With every routine taking s, the star can
     become run_yrec's local (or a handle table), which the C API and a
     binary or multi-star driver would need (docs/TARGET_ARCHITECTURE.md
     section 4.2).

### No module-level state in the star layer; extra energy sources (yrec-next, 2026-10-28)

An overnight series. Every refactor commit is byte-identical on a
40-deck set (the config matrix, an accretion variant of
cm_massloss_const, the 12 testsuite pins, the four solar decks, the
m0030 chain, the two light-element decks, a ZAHB to TAHB run and the
3 Msun rotating TAMS deck) against a snapshot of bd56b718, and passes
the unit tests, test_reentry and (for the global star) test_pyyrec.

- **DONE: controls_sync takes s** (4dd2a637; the previous section's
  open item 2). The generator emits seed_controls_buffer(s) and
  store_controls_to_star(s); state/ is at (0, 0).
- **DONE: rotation's scratch records are arguments** (174a54a4; open
  item 1, the records part). evolve_angular_momentum allocates rot_scr,
  mid_scr and circ_scr for the step and passes them down;
  rotation_scratch_lib declares the types only, which the new
  SCRATCH_TYPES_ONLY rule in check_boundaries.py enforces. Filling the
  records with 0xff bytes, then zero bytes, at every allocation left
  every rotating deck byte-identical. Still open from item 1: the
  routines that take the records (circulation, stability_coefficients,
  am_grid, equal_grid, rotational_mixing) are not yet star-blind kernels
  with physics checks in test_rotation_kernels (no shear velocity for a
  solid body, U_ES ~ omega^2 at fixed structure); they still take json
  from star_info_lib.
- **DONE: element diffusion's scratch record is an argument**
  (7219c426), the same way: diffuse_elements allocates diff_scr.
- **DONE: no global star** (c35778aa; open item 3). run_yrec owns the
  run's star as an allocatable local; yrec_run_prologue copies a
  never-written static template into it (zero plus the declaration
  defaults, what the module variable was at process start), replacing
  the first-entry snapshot. The test programs declare their own star,
  with SAVE (8 MB overflows the stack otherwise; the first try
  segfaulted). Every directory's STAR_ACCESS_BUDGET is (0, 0).
- **DONE: extra energy sources** (6fc1a3f8; TARGET_ARCHITECTURE 4.5a,
  the Phase 2 exit criterion). core/structure/energy_sources.f90, a
  star-blind registry a program fills with add_energy_source before
  run_yrec; form_extra_energy_terms in the shell kernel; the
  i_lum_extra channel (n_lum_channels 9), counted by both
  renormalizations; history column lum_extra, profile column eps_extra;
  examples/other_energy (yrec_extra_heat, `make other_energy`);
  test_structure's 'extra' case and test_other_energy. Not yet: the
  built-in terms as list entries, the (lnP, lnT, lnR, L) partials of
  the design, and a warning for a source above the fitting point.
- **DONE: O23, the two dead EOS derivatives** (6252b537). dlnrho_dlnp and
  dlnrho_dlnt are locals of compute_henyey_coefficients; the star
  members and the arguments of henyey_iterate and read_starting_model
  are gone. Seeding the first shell's EOS with NaN left all 40 decks
  byte-identical, which confirmed that the seed was dead.
- **DONE: the aging flag replaces the negative dt** (88b32a90; a Phase 2
  item). solve_structure no longer negates s%dt for a model that is not
  aged: the first guess, the rates of change, the composition rerun,
  the light-element burn read evolve_model_flag, and the Henyey pass
  gets a zero step. The rotation step kept the step negated, so as to
  keep O24 (below) byte-identical until its own commit (2bdbfbad), which gives
  it a zero step too.
- **DONE: the binary's version line follows the commit** (31bbd69b).
  core/run/yrec_version.o depends on src/.git_hash_stamp, which make
  rewrites only when the hash changes; before, the main tree's binary
  reported e669801a long after that commit (the pinned logs carry it;
  every comparator skips the line).
- **Extra check.** 31 more decks, run with the bd56b718 binary and with
  88b32a90's, are byte-identical (outputs and terminal text): the 28
  ZAHB to TAHB decks (rescale-only cards, so the un-aged path) and the 3
  giant differential-rotation decks. Five of them fail the same way with
  both binaries, not investigated: the three giant decks stop at once
  ("LROT set to TRUE, but OMEGA(1) = 0": their shipped starting models
  carry no rotation), Solar_m1p0feh+0p0_PARSEC_TAHB stops while setting
  up its second card, and ZAHB_m0p7feh+0p0_TAHB goes NaN in the
  convection routine after about 190 s.
- **Found and FIXED: O24** (2bdbfbad; docs/bug_sweep.md). An un-aged
  rotating model without instability transport passed its negative step
  to the wind brake, which spun the surface convection zone up.
  Inherited from GETW. The rotation call now gets a zero step for a
  model not aged, and the no-transport branch applies the wind only over
  a positive step. No pinned deck reaches it (40 decks byte-identical);
  on a deck built to reach it (a rescale-only card at 0.1 Gyr, solid
  body, transport off) J no longer rises by 3.5% over the two un-aged
  models, and five models later J and Omega are 3% lower than before.
- **Method.** scratchpad check.py builds a worktree, runs the deck set
  in it in parallel, and byte-compares every output against the base
  snapshot and the main tree's pins (ignoring the version line);
  tests.sh builds the test programs (`make tests`; without them the
  domain tests skip) and runs every pytest file the tree has. The poison
  tests fill an allocated record through c_loc with 0xff or 0x00 bytes
  under YREC_POISON. A new deck under examples/ needs its controls hash
  (YREC_REGEN_CONTROLS=1 python3 -m pytest test_controls.py; check that
  only its line is added), and a new module or use statement needs
  `python3 tools/gen_makefile_deps.py`.

### rotation/ Stage C: tested kernels, a mechanism list, records by stage (yrec-next, 2026-10-28)

From the 2026-10-28 evaluation of rotation/ (readability 3.5, organization
2.5, maintainability 2.5, extensibility 2, out of 5): the drivers read as
named steps and the comments are good, but the three mechanisms were
hard-wired through about ten places, one 70-field scratch record coupled
seven modules, the velocities had no physics tests, and names misled.
Every commit is byte-identical on 56 decks: the 40-deck set, 15 variants
of `Test_solarGS98_difrotmixper18p4d1p0` stopped at 0.3 Gyr that switch
on the options no shipped deck uses (the Zahn factor, GSF inhibition
modes 0 and 2, solid-body modes 1 to 3 with a negative cz exponent,
walpcz = -0.5, no transport in the core, no background diffusion, the
basic composition, one iteration, no disk, the Kawaler law, no
transport), and a rescale-only rotating deck. The unit tests and the
MESA baselines pass on each.

- **DONE: hygiene** (effa1b10): the species ranges named
  (`last_mu_species`, `num_tracked_species()`); `solid_body_everywhere()`
  for the six copies of the solid-body test; the chi scales named
  settings (rotation no longer imports io's controls_buffer); the
  double-meaning `unstable_zone_found` split; `dlnomega_dlnr`, which held
  dω/d ln r, renamed; 17 never-written inout dummies made intent(in); the
  registry's descriptions of walpcz (an exponent, not a weight) and lvfc
  corrected.
- **DONE: tested kernels** (8c1a7f33): `instability_velocities` (the
  four velocity kernels, out of the 1043-line circulation.f90) and
  `transport_regions` (the region scan, which two routines had copied),
  both star-blind, with physics checks in `test_rotation_kernels`: ω²
  scalings, no shear term or GSF for a solid body, the μ factor between
  1/2 and 1, the shear's quadratic onset and its stabilization. Each
  check fails under a mutation of its kernel.
- **DONE: a mechanism list** (09d9c730): `state/transport_mechanism_layout`
  slots, `star%mechanism_velocity(n, json)`, per-mechanism
  `velocity_scale(:)` and `mixing_scale(:)`; the bookkeeping loops over
  the slots, and `mechanism_sum` reproduces both former sums bit for bit.
  Adding a mechanism is now five steps (rotation/README.md §4).
- **DONE: records by stage, one name per quantity** (f0e8b4b6): `rot_scr`
  split into `sub_model`, `stab` and `chi_grid` (with `sub_physics`, the
  former `mid_scr`, and `circ_scr`), each routine taking the records it
  uses; the `_mid` suffixes gone from the sub-step model; seven setup-only
  interface fields made locals; the secular_transport alias table
  emptied (`total_velocity`, `eq_*`, `diffusion_converged`).
- **DONE: tests of the transport grid and the map back** (d793d630):
  equally spaced chi points, grid masses that telescope to the region's,
  J conserved by the map back in a redistribution and a loss taken to
  its documented 1e-5, the convection zone below taking the region's
  first change.
- **DONE: the region's grid quantities in chi_grid** (78cb3b43): the six
  `eq_*` arrays and `single_interface` live in the grid record, so
  `am_transport_grid` (28 arguments to 20), the composition routines and
  `apply_secular_transport` stop passing them; `grid_spacing`, a copy of
  `eq_chi_spacing`, is gone.
- **Found: O25** (docs/bug_sweep.md): walpcz ≤ -2 (constant j) in a fully
  convective star gives ω ∝ r⁻² at the centre and NaN at the first model.
  Inherited from WCZ; needs the authors' choice of fix.
- **Seen: O13** in the grid test: with a radiative first zone the grid
  counts a convection zone below it and the map back leaves it alone.
- **Still open** (items 1, 4 and 5 done in Stage D, below):
  1. `apply_secular_transport` (558 lines): 16 internal procedures share
     about 20 host locals. Proposed: the per-region transport (grid,
     solve, map back, mixing) as a module procedure with explicit
     records, and the surface wind terms beside magnetic_braking.
  2. The sub-step re-burns, settles and burns deuterium on the
     interpolated model, calling back into core (rotation and core
     depend on each other). Proposed: a core service "advance the
     composition over an interval on a given model", which both the
     step and the sub-steps call.
  3. Argument lists of 15 to 26 remain where the drivers pass model
     arrays one by one to routines that tests call with synthetic
     arrays.
  4. `star%omega_mid` keeps the misleading `_mid` (it is the sub-step
     end's omega).
  5. Physics checks for `rotation_stability_setup`'s coefficients and
     `check_angular_momentum`.
- **Method.** scratchpad `decks/rv_*` (the variants) and `check.py --set
  rot|all`; `tighten.py` (every inout dummy flipped to intent(in),
  compiled, and the ones gfortran names as written put back, per
  procedure); each new check confirmed by a mutation of the code it
  covers.

### rotation/ Stage D: validated, restructured, the open rotation bugs fixed (yrec-next, 2026-10-28)

Asked for rotation/ to be "a really good module" (the re-evaluation
put it near 7 of 10), in six phases. Refactors were checked
byte-identical (the 56-deck set, or the 26 rotating decks with every
output file compared, and the test outputs); each results-changing fix
is its own commit, measured against the commit before on the rotating
decks (each run in its own directory, history.data compared column by
column; scratchpad measure.py, histcmp.py, cmp_runs.py) and, for the
settling fix, on the 50 self-contained decks of the set.

- **Phase 1, a safety net** (4e764df2): analytic and law checks in
  test_rotation_kernels (the stability coefficients against their
  formulas; the wind's spin-down against the saturated and unsaturated
  solutions, second order in the step; constant-D diffusion against its
  eigenmodes, h^2 and dt; the checks' contracts), each confirmed by a
  mutation; CI runs both rotation test programs; src/tools/coverage.py
  (gcov; rotation/ at 92.7%).
- **Phase 2, validation** (908b5501): docs/ROTATION_VALIDATION.md;
  sample_cases/rotation_vs_MESA (a solid body under J conservation
  against MESA 26.04.1: the main-sequence omega within 0.8% slow, 0.4%
  at omega/omega_crit = 0.25); src/tools/substep_convergence.py (first
  order in time_dw_mix). Found O26, O27, O28.
- **Phase 3, apply_secular_transport's steps as module procedures**
  (6dbf17b0): explicit arguments and intents for every step; the
  region's angular momentum diffusion (region_transport) and the outer
  point's wind terms (magnetic_braking's outer_point_wind_terms) as
  star-blind kernels with tests; the interface quantities in stab. O28
  fixed with it.
- **Phase 4, a mechanism interface** (8716c7e7):
  transport_mechanisms' compute_mechanism_velocity, slot by slot;
  the layout declares each mechanism's correction (the shear corrects
  the GSF) and controls; tests check the slots written and that the
  controls are the registry's and are copied.
- **Phase 5, the open rotation bugs**, one measured commit each:
  O26 J and E_rot of the model the step ends with (1add4edd; history
  columns only), O27 the surface region's implicit wind term
  (0ceb4632; one variant moves), O12 the Newton tolerance 1e-14
  (f1cbabae; all move at round-off, amplified to 2e-4 dex), O11 the
  dynamical-shear limit (42bd6b41; the five decks with dynamical
  shear), O17 the braking's 1/G, wind switch and tau_cz (920e6022,
  63b8325c, c5520bc0; the 14 Matt-law decks with surface transport for
  the first), O13 a region's end cell and write-back (ed8f7af6; no deck
  reaches it), O14 the late species checked, at most 16 iterations
  (a62b9741), O15 the safeguard removed (6574fd95), O25 constant j at
  the centre (8fb3c67b), max_diffusion_iters defaults to 10 (94755a59),
  O16 settling on copies and the MOD (c66901c9; the 23 settling decks,
  3e-5 dex in log L at 4.57 Gyr). The author questions on O13, O15 and
  O25 were answered with the bug list's proposed defaults; the bug list
  records them as revisable. Found O29 (open).
- **Phase 6, cleanup** (d51f2ea7, 13f9a1ba, 1ee8e6ed, 21d88db0,
  2f4a8f78): the commented-out code (830 lines) in rotation/retired;
  the thresholds as named parameters; the shear kernel pure (the
  dispatcher reports dynamical shear); star%omega_mid is
  star%omega_substep; rotation_messages (rotation_report to the terminal
  and the run log, rotation_note to the run log too with solver
  diagnostics).
- **Learned:** build with the default target (`make`, not `make yrec`):
  only the default adds -O3, and make does not rebuild objects when the
  flags change, so an unoptimized test build looked like a
  code-generation sensitivity until the flags were found. git's stash
  list is shared by every worktree. The machine-local MESA-format
  baseline of the rotating solar model pins history.data: reseed it
  after a fix that moves it.
- **Still open:**
  1. O29: the dynamical-shear limit takes the mean gravity's sign (only
     beyond break-up), and that run ends with exit status 0 after a
     BSSTEP error.
  2. The sub-step re-burns, settles and burns deuterium on the
     interpolated model through core (Stage C's item 2).
  3. Argument lists of 15 to 20 remain where drivers pass model arrays
     one by one (Stage C's item 3).
  4. The constant-j law (walpcz <= -2) spins a convection zone's base
     beyond break-up once a small radiative core forms (O25's variant
     stops at 1.67 Myr): physics for the authors.

### rotation/ Stage E: the Solberg-Hoiland instability (yrec-next, 2026-10-28)

Asked for the full list of hydrodynamic mechanisms against
Pinsonneault's thesis (section II.E: convection, Solberg-Hoiland and
the dynamical shear; Eddington-Sweet, GSF and the secular shear), the
2025 code lacked Solberg-Hoiland. Added as the fourth transport slot,
following the rotation README's recipe: the kernel
`compute_solberg_hoiland_velocity`, its dispatcher case, the controls
`solberg_hoiland_velocity_scale` (default 0, off) and
`solberg_hoiland_mixing_scale` (1), and the opt-in profile column v_sh.
With the shear's own N, its threshold is never below the
dynamical-shear limit, so it acts only where the dynamical shear does
(docs/ROTATION_VALIDATION.md section 5): off, the 50 self-contained
decks are byte-identical; on, 23 of the 26 rotating decks are, and the
three with the most dynamical shear move by at most 3.1e-4 dex in log
L. Seven kernel checks, each confirmed by a mutation (eight mutations,
all caught). The thesis's other exclusions stay out: ABCD and the triply
diffusive instability (no diffusion coefficient; YREC's GSF note equates
ABCD with the uninhibited GSF, its default), Schatzman's turbulent
diffusion, magnetic fields. The thesis's mu currents (eqs. 14-16) were
replaced by the Maeder & Zahn (1998) inhibition in 2002 (MHP 06/02).

### Module evaluation follow-up: eos, net, io, numerics, math, state, setup (yrec-next, 2026-10-29)

**Why.** After rotation/'s Stage D the owner asked for the other
modules to reach the standard rotation/ sets, on five criteria:
readability, organization, maintainability, extensibility (a newcomer
can add physics) and documentation that matches the code, and for the
bugs found on the way to be fixed. "Concise" meant the logic, never
fewer features or controls. Five read-only reviews scored the modules
first (908b983c, audit/module-evaluation-2026-10-29/SUMMARY.md; out of
5 relative to rotation/, for readability, organization,
maintainability, extensibility and docs): net 4/4/3/3/3, setup
4/3/3.5/3/3, math 4/3.5/3/3.5/2, numerics 3/4/2.5/3/3, eos 3/3/2/2/3,
io 2.5/2.5/2/2/3, state 2.5/2/2.5/2.5/2.5. The obstacles they named:
net's hand-kept index layouts; numerics' unchecked preconditions and
an ierr that reported success; io's controls pipeline (two default
sources that disagreed for 107 controls, the ctrl/job split kept in a
Python list); star_info in COMMON-block order with hand-kept member
tables; physical constants assigned at run time; tests that pinned
numbers and checked no physics; 5-10 false claims in every README.
Six bugs were confirmed by hand before any work began.

**How.** Six work packages, each in its own git worktree from
2c88d896 with the files it owned (NET: net/ and its builder; STATE:
star_info's layout and the state/setup READMEs; OUT: io's output, model
files, run cards and run files; NUM: numerics/, math/ and the
duplicated numerics in rotation/ and kap/; CTL: the controls pipeline;
EOS: eos/ and the physical constants). Each package kept a hand-off
note (its commits, bugs in this list's format, decisions with
revisable defaults, leftovers); bugs went into docs/bug_sweep.md
section 7 as M1-M34. Every commit was built, checked with
check_boundaries and the unit tests, and run on a deck set whose every
output file was byte-compared with a snapshot of 2c88d896 and whose
run logs were compared with the pins (scratchpad check.py): the quick
set (the configuration matrix, an accretion variant, a solar deck; 18
decks), the full set (40, with the testsuite and the pre-MS, ZAMS, ZAHB
and rotating TAMS decks) or all 56 (with the rotating variants). Each
results-changing fix is its own commit, measured against its parent
(history.data column by column, scratchpad histcmp.py). The packages
were merged onto one integration branch in order: the audit commit,
NET's 22 commits, STATE's 5, OUT's 17 with a regeneration of
state/README.md's tables (fb83611d), NUM's 23, CTL's 15, this
documentation, EOS's 27, and last STATE's member renames (a568e084). CTL's
s%job%-to-s%ctrl% rename was re-run as a script on the merged tree
rather than merged as a diff, and check_controls takes NUM's named
bsstep limits. On the merged tree: after NET and STATE all 56 decks
byte-identical; after OUT and NUM only the run logs' "stop conditions"
line differs (55 logs, M19); after CTL also the 23 rotating Matt-law
decks (9b58f6f6, below); after EOS every deck (M37-M39, below), and
the renames byte-identical. Unit tests at the end: 63 passed, 1
skipped (HDF5). The pins in standard/ were reseeded once, after the
series: pins reseeded at 2f84ae0e, the series' last code commit (the
previous pins are 2c88d896's outputs, which a build of it reproduces).

#### net/ (NET, 22 commits)

- **Layout** (2cba8030, 77dfc919, fa8cdec2): the chain energies are
  one array, eps_by_chain, which core loops over through
  luminosity_channel_of_chain and eps_channel_of_chain. One reaction
  layout in the new net_configuration: 11 reaction slots (the dead
  slots 9 and 13 gone, M6), the composition rows after them, the extra
  scales by name (xs_pep, xs_be7e, xs_be7p, xs_hep), per-slot
  derivative scales; star_info's scale arrays take their sizes from
  net_lib, and Monte Carlo and map_user_inputs address them by name.
  The builder is setup/net_settings_setup's pure (declared so since
  c96e6109; a function of an intent(in) star before)
  net_settings_from_star, installed by run_yrec with
  set_net_settings(..., ierr) after the table's self-check (every slot
  computed by exactly one row; the rate law, chain, branch, species
  known). net_settings_t's declared defaults are the controls'.
- **One job per routine** (78f58053, 61bbbd64, b5d5c721, f9d923c4,
  4ad0fce3, 3e9132bb, a1cf682b, a605b827): the thermal-neutrino chain
  is pure (its coefficients are parameter arrays), so GUIDELINES' net/
  purity exception went; nuclear_rates is filled in one place, the
  d(p,g) fit and the deuterium cap are written once; the energy sum
  only sums; every threshold and prefactor is a named parameter with
  its unit and source (true since a902a116, round 2: the deuterium
  threshold and the reference S0 values had copies); the screening is
  its own module; the network
  species are one table; a chain without a luminosity channel is
  skipped. One Sources text per file (ee5c6122), its contradictions
  resolved against the code, the F77 comments kept verbatim in
  net/retired/f77_rate_comments.txt.
- **Tests** (104f3b80, f2c6ebe6, bdad7653): test_net's ok/FAIL checks
  (the rates' and energy's derivatives against centred differences,
  both neutrino fits, deuterium burning with its cap, strong screening
  against Graboske's formula, the burn's non-convergence, the table's
  invariants), each confirmed by a mutation: 26 of 26 caught (two
  were not at first; the two later commits tightened those checks).
- **Bugs:** M1-M7. **Docs:** README to rotation's shape with recipes
  traced by adding a reaction (90d041e0), the glossary rows (7b0764af),
  coverage 90.6% of 1582 lines (4eed10cb).

#### state/ and setup/ (STATE, 5 commits)

- 49aa2d6b: star_info's 239 members in thirteen lifetime classes,
  longest-lived first, each class with a banner (what it holds, when
  it is valid) and each member on its own line under one comment in a
  fixed form (meaning, unit, writers, notes); history in a Sources
  section. 8ddbf6db: tools/gen_star_docs.py builds state/README.md's
  tables from those comments and the code; test_generated_files runs
  its --check, which also fails on a member without a comment, a wrong
  writer or a member nothing reads.
- f2558123: setup/README.md (each builder, where and when it is
  installed, the rules, recipes); 368078df: the solar calibration's
  four fixed derivatives are named parameters; 61e44415: setup/'s
  coverage, 95.2% of 252 lines.
- Prepared as a script: 62 member renames (one convention for earlier
  values, readable legacy names, the unit-suffix rule) and the stotal
  duplicate merged into log_total_mass, byte-identical over the 56
  decks on a scratch branch; applied after all merges (a568e084,
  below).

#### io/: output, model files, run cards, run files (OUT, 17 commits)

- **Bugs:** M18-M26, each its own commit (49e417d7, 34fc2988,
  8c80883a, b1e7ae2c with 30fae4e5, ba392477, e2335b37, 466b46ff,
  226fabae, 770f6ce2).
- **Structure, byte-identical:** the history and profile columns as
  named tables of (name, kind) with an index per column, checked by
  gen_default_columns.py and a sync test (770f6ce2); the output's state
  one record, output_state, that run_yrec owns (226fabae); run_cards
  with named card kinds and one echo (ccc50cca); model_files with each
  format's layout and one slot list (0103db35); declarations, messages
  through report_error, real(dp), use-only (b1f61cbc, 7bc6d4a6);
  stitched_model's comments and declarations (d8ae6c7b, 4d9b76d1).
- **Docs:** io/README.md with the recipes "add a history column", "add
  a profile column" and "add a field to the .mod model", traced on a
  copy; coverage 86.5% of 2065 lines (ed229bdb).

#### numerics/ and math/ (NUM, 23 commits)

- **Bugs:** M8-M17, each its own commit.
- **One error contract** (ecce23f0): numerics_status names the codes
  (singular, coincident points, bad input, step underflow, unsorted
  points, derivatives failed); the routines print nothing, and the
  callers that can meet a failure write the same messages to the same
  places; check_boundaries checks that numerics/ and math/ hold no I/O
  statement; numerics depends on nothing outside itself; the envelope's
  status is the kernel's envelope_termination (numerics_termination is
  kept for now).
- **One routine per job:** one natural cubic spline (4eaaaece); the
  tridiagonal solve in two halves that rotation's angular momentum
  solve reuses bit for bit (9c1c03b1); one 4-point Lagrange formula
  for numerics and rotation's three copies (f402d470); kap's hunt in
  numerics and LAOL's natural splines (a25ee9ca).
- **Readability:** quadratic_spline, lir and simeqc out of their F77
  shape (7ed8722a, 90475cd2, f1108365), bsstep, mmid and findex
  indented (61b0dfcb), the comments that named wrong callers
  (10fe4a65); every use of numerics_lib has an only-list, enforced
  (38ac9180).
- **Tests:** test_numerics keeps its pins and gains ok/FAIL property
  checks (exactness on polynomials, convergence orders, the error
  codes), each confirmed by numerics/test/mutate_numerics.py (55 of 55
  caught; 54bf5e79); test_math checks each math backend's contract
  (c2638e4b). math_lib's README, safe_divide_by_exp removed (023d5080).
  numerics/README.md with "which routine for what" and recipes; coverage
  91.1% of 827 lines (90619ab5); math 100%.

#### io/: the controls pipeline (CTL, 15 commits)

- **Bugs:** M27 (a0b4f434), M28 (af946c0c), M29 and M30 (db99ec9a).
- **One default source** (6085de4c): each control's default is its
  controls_buffer initializer (180 literals moved from
  set_legacy_defaults); test_controls checks that a deck setting
  nothing reads exactly controls_state().
- **One registry** (5f3835a3, 88b6c96f, 8398d475): the registry says
  each control's canonical member, its home (ctrl or job) and its use
  (run, read, none), with a row for every buffer member;
  gen_controls_state and gen_inlist check the declared types against
  it; the copies between the legacy and canonical names
  (adopt_canonical.inc, legacy_mirror.inc) are generated from it;
  controls_sync is generated into io/, private.
- **Homes** (97c00d5a, 937ada41, 96b1d4ab): the Bulirsch-Stoer
  controls are controls and envint_config fields
  (state/integration_parameters.f90 deleted), checked at read time
  against bsstep's limits (with nuse <= imax, 396bbb7c); the wind law's
  coefficients come from magnetic_braking's pure derive_wind_law,
  called by rotation_settings_from_star (ten pseudo-controls gone);
  star%job holds exactly the 36 controls that code outside the read
  assigns (34 moved to star%ctrl), and check_boundaries fails when the
  registry's home or use disagrees with the code.
- **Hygiene:** zsi and alex_mixture_x/z deleted, mu_gradient_scale
  retired (465bfc60); one validation module, controls_check, with
  check_controls, the warnings and report_control (db99ec9a); the
  modules' declarations, and io/read_controls.f90 renamed
  io/controls_reader.f90 after its module (7f111d37).
- **Docs:** the controls parts of io/, setup/ and state/README.md, with
  an "add a control" recipe traced end to end on a throwaway branch.

#### eos/ and the physical constants (EOS, 27 commits)

From 43e9b717 to 72de2124. From the first fix that moved every deck
(15af2ef3) on, deck identity was checked on 50 decks against the
previous commit's binary (every output file, and histcmp of
history.data), the quick set against a private baseline.

- **Bugs:** M35-M46, each its own commit. Results move with three:
  the Debye-Hueckel metals (15af2ef3, M37: every deck), the
  diffusion-of-Z atomic weights (3db309e9, M38: the 31 decks with
  diffusion of Z) and the Saha ramp's blend (f8114dca, M39: 49 of 50
  decks); the rest are byte-identical (MHD, which no deck uses; latent
  paths; tests).
- **Constants** (d6736788, d2c578ea, e78f6898): the physical constants
  of state/physical_constants (gas_constant, radiation_constant_over_3,
  cmkh, csig, csigl, cdelrl, cmixl2, cmixl3) are compile-time
  parameters, from CODATA 1986 with their sources, each checked
  bit-identical in hex against the run-time value; ca3l and cmkhn are
  gone. cgl (log10 G) depends on the control G_cgs, so it stays the one
  run-time value, set by run_setup from the pure log10_newton_g;
  convection reads it from its settings record
  (log10_gravitational_constant). test_eos and test_convection no
  longer boot a star. The two rotation-test commits before it made
  test_rotation_kernels and test_rotation set log10 sigma and a/3,
  which they had left at zero (the wind laws' radii had been 1/130 of
  the true ones, review_state_setup bug 3), so that the constants
  commit is byte-identical (the all set and the unit tests).
- **Tests** (c71c3ba0, fc15b3fd): test_eos builds the SCV envelope
  table as a run does (M46), and gains ok/FAIL checks of the physics
  (the ideal-gas limits with the first-order Fermi-Dirac correction,
  gas plus radiation, grad_ad -> 1/4, continuity at both ends of the
  Saha ramp and of the OPAL 2006 edge ramp, in_atmosphere, the
  envelope table after a composition change, the Debye-Hueckel
  mixture), each confirmed by a mutation; a FAIL exits 1.
- **Structure, byte-identical** (33d0dc45 to e87752bc): one table,
  opal_layout, of what tells the OPAL vintages apart (sizes, grids,
  slots, radiation constants, formats, windows), with one add_radiation
  for radsub01/06; MHD's table selector a family and an index;
  eos_init's 14 path arguments one eos_table_paths_t record, built in
  setup/ (equation_of_state_table_paths); the numerical derivatives'
  shifted evaluations trimmed; SCV's 4-point sums numerics' lagrange4;
  one opal_vintage setting (two selected is an error at eos_init);
  blend_eos as named steps (zone_mixture, the radiation, the gas, the
  selected table, through the generic adopt_table_result and
  blend_table_result); saha_state renamed saha_iterations, the counter
  it always was; eos_messages (eos_log to the run log, eos_report to
  both) for every message; beta14 one meaning, 4(1 - beta)/beta.
- **Docs** (6927b7ce): eos/README.md to the rotation standard (what
  lives where, the table of which source covers which log T, the two
  blends, conventions, every module-level state with its lifetime, the
  tests, recipes for a control, an EOS source and a blended region);
  the eos solvers in STAR_BLIND_FILES; coverage 85.1% of 3365 lines.
- **On the integration branch,** for decks the package did not run:
  the 0.03 Msun dbl-to-ZAMS deck, a marginal one, stops at a different
  age (final dlog L +6.9e-3 after 15af2ef3, +2.0e-3 after f8114dca),
  the 1 Msun ZAHB deck ends at dlog L -5.1e-4 and +5.9e-4 after the
  same two, and o24_rescale_rotating ends on its model budget at a
  different age; the refactors after f8114dca are byte-identical on
  all 56 decks.

#### The member renames (a568e084)

STATE's rename map applied after every package was merged, so that it
covers their code: 62 star members renamed (one convention for earlier
values, `<member>_start`, `<member>_prev`, `<member>_iteration_start`;
readable names for the legacy ones, jcz, iov1, senv, pphot, ...; the
unit suffix for the members not in CGS) and stotal merged into
log_total_mass. Only star accesses change, so output column names keep
their MESA spelling. Byte-identical: the 56 decks against the merged
tree's outputs before the renames, every per-deck file, and the unit
tests. The comments and documents that still named the old members
followed in a documentation commit (comments only: each changed source
compiles to the same object).

#### Results-changing commits

| Commit | Change | Moves |
|---|---|---|
| ee268284 | M1: eps_total includes the α captures | GYRE's eps in helium-burning cores only; no deck output of the set |
| 0ca5ff3e | M2: the capped deuterium rate's derivatives are zero | the Jacobian only; no deck |
| 85af8bef | M3: sneut's recombination derivative | no deck of the set; the 1 Msun ZAHB deck with the Itoh losses moves late in helium burning (final dlog L -2.9e-3, the runs parting near core-helium exhaustion) |
| 0c4fc520 | M4: triple α's z53 | no deck (none screens triple α strongly) |
| 4eaaaece | M11: one natural cubic spline | test_kap's OPAL92 and Kurucz 1990 pins only (<= 6.3e-16 relative; dlnkap/dlnT -0.32606 -> -0.35187 at OPAL92's top T node) |
| 49e417d7 | M18: the Monte Carlo model file keeps every run's model | only a calibrating Monte Carlo deck; none shipped |
| 34fc2988 | M19: the central-D stop label | the run logs' stop line (55 logs, 34 pinned) |
| 8c80883a | M20: a kind-3 card's stops | the run-plan line of 7 unpinned seed decks |
| af946c0c | M28: the settling latch per card | multi-card decks only; on a four-card deck built to reach it, at 1.5 Gyr dlog L +5.4e-5, dX_c -1.7e-4 |
| 9b58f6f6 | the controls' inexact single-precision defaults (sstandard, the CUS O fraction, the Matt law's solar constants, V13's m and c_2) are d0 | the 23 rotating Matt-law decks: at the logs' last line, \|dlog L\| <= 6.0e-5 (rv_sbm3), \|dlog Teff\| <= 2.7e-5, \|dX_c\| <= 5.6e-5 (rv_ref), model counts within 4; Test_solar_GS_rot final dlog L -1.2e-7 |
| d6736788, d2c578ea | test_rotation_kernels and test_rotation set log10 sigma and a/3, which they had left at zero | those tests' pins only (3 and 22 lines) |
| c71c3ba0 | M46: test_eos builds the SCV envelope table | test_eos's pins only (46 lines) |
| 15af2ef3 | M37: the Debye-Hueckel metals from eos's own mixture | every deck: the OPAL and SCV solar decks final \|dlog L\| <= 2.7e-5; the Yale-EOS solar deck +1.09e-3 (dX_c -7.9e-4); the 0.03 Msun dbl-to-ZAMS deck, a marginal one, +6.9e-3, stopping at another age; the ZAHB deck -5.1e-4 |
| 3db309e9 | M38: the diffusion-of-Z atomic weights | the 31 decks with diffusion of Z: final \|dlog L\| <= 3.0e-5, age-matched up to 3.5e-4 at 35-45 Myr |
| f8114dca | M39: the Saha ramp's blend | 49 of 50 decks: final \|dlog L\| <= 3.0e-5, age-matched up to 3.1e-4; the 0.03 Msun deck +2.0e-3, the ZAHB deck +5.9e-4 |

#### Still open

1. **M31:** use_structure_dt_limits is switched off for the rest of the
   run, and use_mass_accretion is the same kind of latch. Proposed: a
   star latch armed from the control at every card start, as M28.
2. **M32, M33, M34** and the read-time envelope Z: docs/bug_sweep.md
   section 7 and its "Decisions needed". The read-time Z (the run plan
   sets the envelope Z to the last card's positive rescale Z, which
   kap_init reads before the starting model sets it again; PARMIN did
   the same): proposed, move that assignment into prepare_run just
   before kap_init, so io stops reaching into eos (byte-identical).
   **Round 2:** the read-time Z and the EOS mixture moved to
   prepare_run (498cb8c7, byte-identical; which card's Z is meant is
   still the authors' question); M32 has four such controls (fo too),
   and M33 cannot be reached from a deck (derive_controls turns
   use_thoul_diffusion on with use_diffusion_z, as PARMIN did).
3. **net/:** the Caughlan & Fowler rates take no cross-section scale
   (M5; decided, revisable); sneut's bremsstrahlung derivative is good
   to 2e-6 of the total and was not investigated; the CF88 rates'
   resonant terms (above T9 ~ 1) have no check; the screening
   constants are literals per row (proposed: the charges Z1, Z2 in
   screening_t, so that the self-check can compute z_p); adding an
   isotope still means the literal 15 in about 40 declarations and the
   model format (Phase 5). **Round 2:** the screening constants follow
   from each row's two charges (68d01eec, measured: M63); the rest
   stands.
4. **state/ and setup/:** constants and copies on the star, each with
   a byte-identical plan in the STATE notes: solar_bolometric_magnitude
   (a parameter in physical_constants), hsra_log_t_offset
   (envelope_integration calls hsra_t_tau_offset),
   envelope_store_log_temperature and use_two_z_tables (computed where
   they are read). timestep_yr against dt/seconds_per_year is not
   byte-identical (the .mod header), and the cp, mu, dlnrho_dlnt pulse
   pairs are evaluations at different times, not duplicates: decisions
   with measured commits. The builders under one
   name, <domain>_settings_from_star, installed from one module
   (setup/settings_install.f90: per run, per Monte Carlo run, per card),
   with check_boundaries allowing the set_* calls only there.
   **Round 2:** done but for envelope_store_log_temperature and
   use_two_z_tables, which stay on the star: the two constants
   (08a876fd), the builders' one name and setup/settings_install.f90
   with its check (a51dc9b3).
5. **io/:** model_files' readers return 26 header values (a header
   record next); the card-kind constants are run_cards', while core
   still tests bare kinds (step_driver, calibration, starting_model;
   proposed, a constants-only module in state/); the history columns
   neut_diag_1/2 keep their opaque names (a rename is an output
   change); log_output_file could become a canonical control, so that
   the output takes its directory from star%ctrl; the namelist groups
   still read 99 controls into locals named after their inlist names
   and copy them through the legacy names (inlist_new_read.inc;
   binding the canonical names directly is a generator change touching
   every row). **Round 2:** the readers return one model_file_header
   record (641ce4c4); the rest stands.
6. **numerics/:** pure for splint, intpol, polint, ludcmp and
   solve_tridiagonal, now that they print nothing; ysplin, intpol,
   intrp2 and numerics_termination removed once their callers in kap/
   and element_diffusion/ move; descriptive names for the YREC-written
   routines (renames were outside this wave); lir onto interp's
   weights (results-changing: lir corrects the closest weight so the
   four sum to one). Rotation's solve_angular_momentum_transport still
   prints its own "singular matrix" line, against rotation's message
   rule; eos/scv's two splint calls no longer print splint's message
   (the EOS package's choice). **Round 2:** all done: pure (93977508;
   intpol is gone), the four removed (dadfb0e1), descriptive aliases
   beside the old names (38dbdeb9), lir on interp's weights (9b05b334;
   the weight it replaces is the first point's beyond the target, not
   the closest: be48e7e6), rotation's solve messages through
   rotation_report (2de142b0), scv's splint failures reported again
   (8ea4f7d2).
7. **eos/ and the constants:** cgl is still a run-time variable for
   core/, rotation/ and io/ (proposed: a log10_gravitational_constant
   field in rotation_settings and in the envelope kernel's cfg, from
   log10_newton_g, then cgl core-private). The Debye-Hueckel
   composition reaches the solver through yale_eos_tables' module
   variables (proposed: a dh_composition record built in eos_get and
   passed down). The Saha warm start is the previous call's solution,
   whoever made it (proposed: a caller-owned guess record; not
   byte-identical, so measured), and build_scv_envelope_table uses
   SCV's warm-start cell as loop scratch (proposed: locals; measured).
   A table-source descriptor for blend_eos (adopt_table_result and
   blend_table_result are its start); the OPAL tables are read once per
   process, so a rerun with another path keeps the first (proposed:
   record the path and re-read); rhoofp01 and rhoofp06 now differ only
   in data and could be one routine; in_atmosphere's one remaining
   effect, skipping the Saha second derivatives, costs 13 call sites
   outside eos to remove. Found, not fixed: R/mu jumps by 7e-4 at the
   Saha cutoff (the ramp's effective beta P/(rho T) against the
   composition's R(1/mu_ion + 1/mu_e); bug_sweep's "Decisions
   needed"), a point outside SCV's table falls back to Saha's result
   without a word, and a vintage switched on by set_eos_settings
   without eos_init would read unit 0 (test code only). **Round 2:**
   log10 G is a field of rotation's settings and of the envelope
   kernel's and the shell equations' records, and check_boundaries keeps
   the domains, rotation and the star-blind kernels off cgl (454014c0;
   core and io's pulsation writer still read it); the Debye-Hueckel
   composition is a record (8bcfb584); the Saha start is the caller's
   (be874f6c, measured: M76); the SCV builder no longer moves the
   lookups' cell (d8a034d8); one density search for 2001 and 2006
   (7bc47cd6); the unit-0 read is an error (771557ec, M75). Open: the
   table-source descriptor, the OPAL tables read once per process,
   in_atmosphere's call sites, the R/mu step and SCV's silent table
   edge (M88).

#### Learned

- check.py copies its extra decks (the accretion variant, rv_*, o24)
  into the worktree's examples/ while it runs, and test_controls reads
  every deck there: the unit tests run during a deck run fail
  test_controls falsely. Run one after the other.
- Load: five packages shared 12 cores, at load averages of 150-330; a
  full 56-deck run took 26-40 minutes. The packages grouped their
  verification (one rotating-set run covering several rotation
  refactors, the final full set on the last code commit, quick sets on
  copies of the tree while the worktree ran the long set), and each
  commit message says which run covers it.
- Generated files at merge: deps.mk, state/README.md (gen_star_docs),
  the controls' includes and dumps and the star contracts all follow
  the code, and a merge has to regenerate them. A test commit that
  did not regenerate deps.mk broke test_generated_files for every
  later commit of its package until a rebase fixed each one. A
  mechanical rename that other packages' files also need (s%job% to
  s%ctrl%) goes in as a script re-run on the merged tree, not as a
  diff; renames other packages would conflict with wait as a script.
- A mutation that a new check does not catch means the check is too
  weak, not that the mutation is harmless: NET's two misses (the
  strong-screening regime, a 5e-3 slip under a 5e-3 tolerance) each
  led to a sharper check.
- A commit message's "In the original F77?" is a claim to check
  against the import: M2's says the cap is not in the F77, and ENGEB
  has it.
- test_element_diffusion's stale metal coefficients (M33) make the
  unit tests fail now and then (3 in 100 runs at the base); a failure
  there alone, passing on a rerun, is that.

### Round 2: the re-evaluation's items (yrec-next, 2026-10-29/30)

**Why.** The five reviews of the module evaluation were repeated at
7aa138b2, the end of the module series above, on the same scale
(d4862175, audit/module-reevaluation-2026-10-29/SUMMARY.md; out of 5
relative to rotation/, for readability, organization, maintainability,
extensibility and docs): math 4.5/4.5/4/4.5/4.5 (average 4.4), net
4.5/4.5/4/3.5/3.5 (4.0), numerics 4/4/3.5/4/3.5 (3.8), setup
4/3.5/3.5/3.5/4 (3.7), state 3.5/3/3.5/3.5/3.5 (3.4), eos
3.5/3.5/3/3/3.5 (3.3), io 3.5/3/3/3.5/3.5 (3.3). Every module had
risen (io and state from 2.4, eos from 2.6). The owner asked for about
4.5 everywhere: every issue the reports list fixed, their "what would
raise each score by one point" items done, and their possible bugs
settled. Each report marked the first evaluation's findings fixed,
partly fixed or open, listed what the series had introduced (stale
comments after the merges and renames, a half-done rename in
star_info's Sources notes), and ranked new issues. Six claims were
checked by hand before any work began: card 1 of ten shipped decks
evolves an empty model (io/run_cards.f90:39 forced the legacy
variable after it had been copied into the control the run reads; a
one-line note in section 10 since August); meval's arcs after a point
on node n-1; eos/README's recipe step after OPAL, which blend_eos's
early returns skipped; the damaged Sources notes; O16(p,g)'s
single-precision reference S0; and log10 G without an initializer.

**How.** Six work packages again, each in its own git worktree from
7aa138b2 with the files it owned: NUM2 (numerics/, math/, and the
callers' handling of numerics' status in core/, rotation/, kap/, atm/
and element_diffusion/), STATE2 (state/, setup/, a new
setup/settings_install.f90, log10 G in the settings records, the star
contracts and the two star tools), NET2 (net/, its builder, the
channel sums and the burning gate in core/), CTL2 (the controls
pipeline in io/, defaults/, the generators and the registry, the
card-1 bug, the table paths end to end, map_user_inputs moved to io/),
OUT2 (io's writers, model files and run files, one io/README.md, an io
unit test, the stitched model's pulse points) and EOS2 (eos/, the
Debye-Hueckel leftovers in kap/, the read-time EOS mixture). Each kept
a hand-off note with the same sections as last time. Renames that
touch other packages' files were prepared as scripts and tested on a
scratch branch, not committed: STATE2's unit suffixes and `_prev`
rule, NET2's reaction-scale members, CTL2's 34 legacy-spelled control
code names, EOS2's Saha counter at eos_get's callers. Verification as
in round 1: every commit built and checked (check_boundaries, the star
contracts and docs, the generated files), the unit tests, and the
scratchpad check.py, which byte-compares every per-deck output file of
the 56-deck set with a snapshot of 7aa138b2 and the run logs with the
pins (which were 7aa138b2's outputs). Several decks of one directory
share history.data and inlist_used, a race under parallel runs, so
only per-deck files are compared. A results-changing fix is its own
commit, measured against its parent (history.data, scratchpad
histcmp.py); decks the sets do not hold were run on their own before
and after (the card-1 decks, a ZAHB-to-TAHB deck with GYRE files, a
solar deck with the default screening threshold, decks reading a .mod
or a YREC7 starting model).

The packages were merged onto one branch (mods2) in order: the audit
commit d4862175; NUM2's 22 commits; STATE2's 13; NET2's 23; CTL2's 17;
OUT2's 9 and 685f0d70 (CTL2's ready-to-paste controls text in OUT2's
merged io/README.md, and the other READMEs' pointers to its section
numbers); EOS2's 34; then the four rename scripts, each its own commit:
0197827c (STATE2's), 6882c0eb (NET2's), 692bc883 (CTL2's), 810a552c
(EOS2's). Checked on the merged tree after each segment, per-deck
files: after NUM2 and STATE2 all 56 decks identical to the snapshot;
after NET2 every per-deck file equal to NET2's own final outputs (its
first two fixes move every deck, below); after CTL2 only the run logs
differ, each gaining the controls warnings' lines (55 logs; one deck
identical); after OUT2 identical; EOS2 merged in segments, so that
each results-changing commit was measured on the merged code: 4a06cd08
moves two decks by at most 1e-8, the Debye-Hueckel metals (d3a4e8c1)
and its mass unit (bc1bb502) every deck, by the orders of magnitude
EOS2 measured (the Yale-EOS solar deck +1.73e-4 in final log L, the
0.03 Msun deck 3.9e-4 age-matched with a later ZAMS stop), the Saha
warm-start record (be874f6c) 12 decks (the settling solar decks by up
to 2.4e-5), every other EOS2 commit identical; each rename commit
byte-identical on all 56 decks. At the merge, test_structure's Yale pin
(NET2's two fixes and EOS2's metals both moved it) was regenerated on
the merged code; the state2 script missed one file (test_io declares
its star at module level, which its scope test did not take for the
star) and the integrator's copy covers it. Unit tests at 810a552c: 74
passed, 1 skipped (HDF5); 63 before the round. The card-1 fix was
checked on the merged binary on the nine decks it reaches, to a cap of
300 models. Bugs went into docs/bug_sweep.md section 8 as M47-M88. The
pins in standard/ were reseeded once, after the round: pins reseeded
at 810a552c, the round's last code commit (for NET2's two fixes, CTL2's run-log warnings and EOS2's
four moving fixes, below).

#### numerics/ and math/ (NUM2, 22 commits)

- **Bugs** (M53-M57): meval's unset tail arcs (6721d0b3: meval in three
  steps around one "arcs of interval i" record, checked exhaustively,
  every sorted subset of 16 candidate points against the points one at
  a time, bit for bit); osplin's NaN from a zero-width end interval
  (d367ecd0); simeqc's rank-deficient success (def22898, ludcmp's
  relative test; the smallest scaled pivot on five decks is 6.2e-7);
  the conductive opacity's undefined hunt guesses (4a814b28); bsstep's
  failure state (acb65d9d: y restored; the X + h == X test at X = 0
  documented, not changed).
- **Status codes reach a message:** every osplin call checks its ierr
  (rotation's nine through a new rotation_numerics_report, c7d8beff;
  the regridding through rezone, ed87d288); every caller that reports
  a numerics failure writes "<routine>: <numerics_status_text>", and
  the rotating shape's polint failure, silent since rotation's kernels
  stopped printing, is reported (d4bcaf27); compute_quadrupole's
  private Thomas solve is solve_tridiagonal, bit for bit, and
  rotation's three solve messages go through rotation_report
  (2de142b0).
- **One routine per job:** ysplin, intpol, intrp2 and
  numerics_termination removed, intrp2's 15 callers calling
  interp(..., x_eval=) bit for bit (dadfb0e1); findex is hunt with
  YCK's codes outside the grid (c6e3baf8); lir takes interp's weights
  and lagrange4's sum (9b05b334; unit-test pins move at round-off, no
  deck reaches lir).
- **Contracts:** cspline and natural_spline check n >= 2 and monotone
  abscissae through an optional ierr (75a98edc); splint, polint, ludcmp
  and solve_tridiagonal pure (93977508); the singular contract stated
  once (dense solvers relative, 1e-14 of the row; Thomas an exact
  zero); check_boundaries reads math_lib's shadowed functions from its
  public lines (hypot, expm1, log1p and log2 were missing from the
  hand-kept list) and rejects `stop` in numerics/ and math/
  (f062c956).
- **Readability:** hunt converted (4a814b28); polint, ludcmp and lubksb
  indented, their steps named (03976ee3); descriptive aliases beside the
  old names (lagrange3_weights, lagrange4_weights,
  equidistant_quadratic, interpolate_tabulated_functions,
  bracket_index; 38dbdeb9).
- **Tests:** simeqc on a pivoting matrix, a round-off pivot, a row
  scaled by 1e-30 and a NaN column; bsstep's large steps from their own
  derivatives, through every acceptance branch (fd8b0e1e); math's
  contract stated once, a real single-precision check and
  math/test/mutate_math.py (42048e86); the mutation scripts check their
  texts, run by the pytests (c184bfc0): 71 numerics and 17 math
  mutations, all caught.
- **Docs:** the comments that disagreed with the code, GUIDELINES'
  numerics rule and HOW_YREC_WORKS' failure rule (be48e7e6); both
  READMEs' recipes re-traced by adding a module on a throwaway branch,
  with the coverage of now (2cd53247; numerics 90.6% of 790 lines).

#### state/ and setup/ (STATE2, 13 commits)

- **log10 G** (454014c0, M81): cgl starts at its default; rotation's
  settings, the envelope kernel's configuration and the shell
  equations' structure_settings carry log10_gravitational_constant,
  which their kernels read; check_boundaries keeps the physics domains,
  rotation and the star-blind kernels off cgl; the rotation tests'
  hand-set -7.17571 went. 56225890: physical_constants is private and
  real(dp), and the version strings live in core/run/yrec_version.f90
  (a new commit hash rebuilds one file).
- **One install module** (a51dc9b3): setup/settings_install.f90 holds
  every star-layer installer call, one procedure per lifetime
  (install_run_settings, install_monte_carlo_settings,
  install_card_settings, install_surface_mixture_settings);
  check_boundaries' INSTALL_FILES rule allows the set_* calls only
  there; one builder name, `<domain>_settings_from_star`; the controls'
  slot names in state/control_slots.f90, so rotation's builder no longer
  imports io's buffer.
- **The star's contents:** be7_mass_fraction_zone and
  neutrino_flux_zone are locals of the neutrino table (M82),
  zahn_coupling rotation's scratch, envelope_specific_entropy a local of
  change_mass (33760aa0); solar_bolometric_magnitude a parameter and
  hsra_log_t_offset atm's pure function at the envelope kernel's
  configuration (08a876fd).
- **The checkers:** check_star_contracts keyed by module and host,
  resolving calls by scope and use, a read statement's target a write
  (f5a88324, M83); contracts on every core/run and core/step driver
  (10d42185); gen_star_docs' class rules (earlier values in the
  snapshot class and nothing else there; members one module uses in
  "Private to one module", which replaces "Scratch"; 737c00a1);
  check_settings_fields: every field of a domain's settings record is
  set by its builder (4f99f42c: the seven builders set all 143 fields).
- **Docs:** state's prose after the merges (eps_total since M1, the
  damaged Sources entries, README section 4 a table that gen_star_docs
  checks against the live members; b96337ee); the READMEs' three
  recipes traced by doing them on a throwaway branch (a star field, a
  settings field, a physics domain), and what they missed added
  (e17c33a7, de59b0da); setup/'s coverage 95.3% of 316 lines.
- **Renames** (0197827c, the script after the merges): the unit-suffix
  rule (h_shell_*_radius_fraction, fit_point_logP/logT/logR,
  neutrino_flux_total_e10_per_cm2_s), `_prev` only for the previous
  model (cz_base_radius_last_call, envelope_cz_base_zone_last_call),
  i_eps_3alpha, and the names at the star's edge (the envelope kernel's
  configuration, rotation's sub-step physics, two dummies) taking the
  members' names.

#### net/ (NET2, 23 commits)

- **Results-changing, each measured against its parent:** O16(p,g)'s
  reference S0 in double precision (efefc632, M58); one Avogadro number,
  N_A = 1/m_u, for every rate (dbb5f570, M59); the Itoh et al. losses'
  mixture, every nucleus plus the rest of Z as Ne20 (e1d89c2f, M60); the
  screening constants computed from each reaction's two charges
  (68d01eec, M63). Moves: the table below.
- **Organization:** network.f90 is the reaction and species tables and
  their readers; the self-check and set_net_settings are network_checks
  (which also checks that a slot's branch factors add up to 1;
  2ca3ce94); the per-reaction slots are state/reaction_layout, a
  constants-only module, so star_info uses no physics facade (ec2eaaf6,
  2094bf02); the energy path's rate floor goes by rate law, not slot
  range (fb771cfa); core's shell equations gate on the burn result's
  `burning` instead of their own copy of the cutoff (a8b59825); the hep
  factor is computed where the fluxes read it (23a134b7); the facade
  exports only what code outside net/ uses (2c485f8a);
  net_settings_from_star is pure (c96e6109).
- **One definition each** (a902a116, d5199a28): erg_per_mev, the
  deuteron mass, the deuterium threshold (three copies), and the
  reference S0 values that map_user_inputs repeated: a table row's
  reference S0 and reaction_rates' pep, Be7, hep and N15 values, beside
  the named multipliers they set.
- **Extensibility:** the luminosity channels summed by one loop that
  both renormalizations share (b2f0ece2); burn_network_region reads the
  network species at their slots in the full composition (3d4ce49b,
  M62), its arguments sized n_species_extended (72b28bfc); the species
  table names each species' screening isotope (10580145); a reaction's
  screening is its two charges.
- **Errors:** burn_implicitly names its two failures, and burn_step
  reports each through report_error (360944cf, M61).
- **Tests:** test_net's 25 checks (the builder and the install
  component by component, the Be7 branch fractions, every slot's rate
  positive at a hot point, the chains' sum against eps, the singular
  burn); compositions by slot name; a FAIL exits 1 (a4b42588,
  5d055e98); 14 more mutations, all caught (40 in all).
- **Docs:** net/README.md against the code, every user outside net/,
  the four recipes rewritten from a trace on a throwaway branch (a
  reaction with a new rate law, an S-factor reaction with its controls,
  a chain, Ne20 as a species: the trace stopped at the star layer's
  literal 15s and the 15-slot model formats); coverage 90.5% of 1611
  lines (90d39ba2).
- **Renames** (6882c0eb, the script): the star's qs0e_scale,
  qqs0ee_scale, be7p_qs0e_scale, be7p_qqs0ee_scale, o16_gamma_scale and
  c12_alpha_scale take the settings' names (s_prime_scale,
  s_double_prime_scale, be7p_s_prime_scale, be7p_s_double_prime_scale,
  n15_pg_scale, n15_pa_scale: the last two scale N15 + p's branches,
  not the reactions their old names said), and map_user_inputs'
  Solar Fusion I references follow.

#### io/: the controls pipeline (CTL2, 17 commits)

- **Bugs:** card 1 starts from the starting model whatever
  first_call_flag(1) says, as PARMIN forced (fb46cfe8, M47); num_runs
  outside 0 to max_runs stops the read (6730c3ae, M48); the copy of
  the deck goes to the run's output directory (34997232, M49); the
  Monte Carlo paths expanded under their canonical names (be059f10,
  M50); every read resets star%job too (957ec3da, M51); four table
  paths' registry descriptions (745af296, M52).
- **The read is one pipeline:** it opens no file of the run; run_yrec's
  open_run_files makes the output directory, copies the deck and opens
  the run's files after it, and the read's messages reach the run log
  in order when that opens, through io_units' pending lines (c5532dfe).
  A controls error now stops the run before the run log exists, so its
  message is on the terminal only.
- **Homes:** every table path is a control with a registry row (home
  ctrl) and reaches its domain in a paths record built in setup/ (kap,
  eos, atm); the hand-declared star_job paths, the table-path side
  channel and its load/store are gone, and the surface-mixture weights
  and kap's LAOL header mixture are locals (745af296). star%ctrl holds
  the 255 controls the run reads; the 76 input-only and unused ones
  stay in the read's buffer, registry home `buffer` (88b19e32). The 20
  dead unit-number controls are deleted, and the run's files get
  newunit units in io_units (6682d60c). The solar units are three
  controls copied to the star the same way (99ab5565); the OPAL EOS
  vintage is one derived control, which the eos builder copies, with a
  warning when two are selected (12faddeb).
- **The registry:** one status vocabulary (live, legacy, unused,
  derived) and an aliases column: six misleading inlist names replaced,
  the old ones still read (new_zone_omega_weight, alex95_table_z_list,
  kurucz_atm_table_file, kurucz_castelli_atm_table_file, ll_data_file,
  opal_eos_table_file); surface_composition_file accepted and ignored
  (1cd89324). Each limit and reference value written once, and the
  diffuse_lithium check that could not fire removed (e22cf809).
- **Messages:** one API in io_units (report_error, report_warning,
  report_note, log_line, beside check_io); a controls warning now
  reaches the run log too, as rotation's reports do (d694adf9: the run
  logs change, below).
- **Code style:** map_user_inputs moved to io/user_inputs.f90 with git
  mv (9cef61be), its parameters named and its derivative scales one
  function (ba210753); derived_controls and run_files import what they
  take from the buffer by only-list (7833983b).
- **Docs:** io/README.md's controls parts (pasted into OUT2's merged
  README by 685f0d70), with recipes for a control, a control core reads
  directly and a table path, traced with three dummies on a throwaway
  branch.
- **Renames** (692bc883, the script): the 34 controls whose code name
  was a legacy spelling (npenv, rsclzc, acfpft, atime, alpham, htoler,
  fcorr, fo, ies, imu, lvfc, tgcut, walpcz, ...) take readable code
  names, most of them the inlist name the decks already use; the decks
  read exactly as before.

#### io/: output, model files, io's own tests (OUT2, 9 commits)

- **Bugs:** GYRE's eps derivative columns are eps_nuc's, as its eps
  column is (9168a576, M77); the interior GYRE file is the stitched
  model's interior points, so N^2 has one formula (86b3fa63, M78); an
  empty starting model is a clean error (55cf35e5, M79); the profile's
  eps_ppI .. eps_he3 where the α captures burn, decided and documented
  (aca05304, M80).
- **Structure, byte-identical** (the quick set and eight paired decks
  that reach what the sets do not: GYRE, FGONG and isochrone files, a
  .mod and a YREC7 starting model, the two-run calibrated Monte Carlo
  model file): model_files names its layouts and record formats, and
  the three readers return one model_file_header record instead of up
  to 26 values (641ce4c4); the writers read s%stitched from the star
  (star rule 3) and name their formats (97d5370b); build_pulse_points'
  regions and species count named (64228e14).
- **Tests:** test_io, an ok/FAIL program for io's own procedures
  (expand_value, directory_of, pulse_format_code, parse_columns,
  nml_file_has_group, a bit-exact .mod round trip, synthetic YREC7 and
  MODEL2 files good and damaged, the column tables): 65 checks, each
  confirmed by a mutation (d4b2cb38).
- **Docs:** io/README.md one README in rotation's structure (74fda0d5,
  then CTL2's controls text in 685f0d70); io/'s coverage 94.0% of 2275
  lines (86.5% of 2065 in round 1).

#### eos/ (EOS2, 34 commits)

- **Bugs** (M64-M76): SCV's general path searched an unbuilt column
  (4a06cd08); under SCV, R/mu and 1/mu_e were Saha's (26751395); the
  Debye-Hueckel metals did not add up to the zone's Z (d3a4e8c1); the
  diffusion of Z divided by Z_env = 0 (c6efd005); the OPAL 1995 and 2001
  trial calls rewrote every slot (12c42467); read_scv_tables' stale
  envelope table, leaked unit and unchecked reads (835a923b);
  eos_set_mixture and eos_update_envelope_tables as a pair (debdb797);
  the Debye-Hueckel coefficient's transposed Avogadro digits
  (bc1bb502); eos_settings_t's defaults (65ca207c); errors that reached
  the run log only, and lir's and splint's dropped statuses (8ea4f7d2);
  blend_eos's early return after OPAL (2b671c3a); the Fermi-Dirac and
  OPAL readers without iostat, and a read of unit 0 (771557ec); the
  Saha solver's start from the last solve anywhere (be874f6c). Four
  more were found and not fixed (M85-M88).
- **io's bug 10:** the run plan's envelope Z and the EOS mixture moved
  from the controls read to prepare_run, unchanged (498cb8c7): io no
  longer reaches into eos.
- **Structure:** blend_eos's four steps are subroutines (zone_mixture,
  radiation_share, gas_eos, opal_step; 2b671c3a); one density search
  and one dispatch for OPAL 2001 and 2006, their instances an array,
  the edge ramps by layout (7bc47cd6), the 1995 code on its layout row
  (5f6a9cf8); one SCV cell search and one ionization step (4f70b867),
  and the builder no longer uses the lookups' warm-start cell as
  scratch (d8a034d8); the Saha solver's nests split (charge_balance,
  eliminate_helium) with named matrix terms (c7adcf24); the
  Debye-Hueckel composition a record eos_get builds and passes down
  (8bcfb584), and kap's LAOL reader keeps its header mixture to itself
  (dd7349be); one table of the composition terms' 1/A (e732612b); the
  constants from physical_constants (58c2525d); the envelope mixture's
  members named (inverse_atomic_weight, number_fractions; 3096b145);
  eos_lib exports eos_init, eos_get and eos_set_mixture only
  (64500ba9).
- **Tests:** test_eos's ok/FAIL checks from 27 to 49: continuity of
  every blended field, under SCV too, for any source (c2863a17); the
  derivative check judged where agreement is expected (da05c29f); the
  SCV, Fermi-Dirac and OPAL readers on missing and truncated tables;
  the settings' defaults and refusals; R/mu under SCV; the
  Debye-Hueckel record's metals adding up to Z (1fb891ca); the OPAL
  trial calls; lir's status. Each is confirmed by a mutation.
- **Docs:** eos/README.md rewritten against the code, with recipes for
  a source, an OPAL vintage, a blended region and a control; the source
  recipe traced by adding a throwaway source (9ce8e797); coverage 85.5%
  of 3262 lines.
- **Rename** (810a552c, the script): eos_get's Saha counter is
  saha_iterations at all 16 callers outside eos/ (it was saha_state,
  ksaha or saha_flag).

#### Results-changing commits

| Commit | Change | Moves |
|---|---|---|
| fb46cfe8 | M47: card 1 starts from the starting model | the ten card-1 decks, none in the sets: the nine that find their starting model stopped at model 1 and now run (to a 300-model cap: the 3 Msun decks to 0.34 Gyr, the TAHB decks through card 2; uncapped, RGp2diffrotI0 reaches central Y < 0.5 at model 2514 and the PARSEC TAHB deck central Y < 0.001) |
| 34997232 | M49: inlist_used in the output directory | the copy's location for the decks whose run log is not in {YREC_OUTPUT} (six class_exercises decks and about 190 sample_cases decks) |
| d694adf9 | controls warnings reach the run log (CTL2's D8) | the run logs of the decks that trip one (55 of 56: the envelope-overshoot warning in 54, the core-overshoot one in 25, the solar-wind one in 7); no other file |
| efefc632 | M58: O16(p,g)'s reference S0 is 9.4d0 | 35 of 56 decks; Test_solarGS98_base final dlog L +4.1e-6, dX_c +7.0e-5 (age-matched 1.0e-4 near the ZAMS, that deck's noise floor) |
| dbb5f570 | M59: one Avogadro number | all 56; the solar deck final dlog L -2.0e-5, dX_c +5.2e-5; the 3 Msun TAMS deck (testsuite, outside the set) -3.4e-4 in log L at fixed X_c late on the main sequence, a linear response to the pre-MS deuterium burning |
| e1d89c2f | M60: the Itoh et al. losses' mixture | no deck of the set; the 1 Msun ZAHB deck with the Itoh losses within 1e-6 at fixed Y_c down to Y_c 0.2, then parting at the breathing pulses (final dlog L +2.9e-3) |
| 68d01eec | M63: screening constants from the charges | no shipped deck (all screen weakly); with the default threshold 0.03 the solar deck final dlog L +4.2e-6 |
| 9b05b334 | lir on interp's weights | unit-test pins only (test_eos one line, <= 9e-16; two test_numerics pins, 1 ulp); no deck calls lir |
| 9168a576 | M77: GYRE's eps derivatives | GYRE and GSM files only, above log T 7.5 (no shipped deck writes them) |
| 86b3fa63 | M78: the interior GYRE file | its N2 column only (round-off, and its last point; no shipped deck writes it) |
| 55cf35e5 | M79: an empty starting model | an error path: exit 1 with a message instead of a runtime error |
| 4a06cd08 | M64: SCV's general path | 2 of 56 decks, by at most 1e-8 |
| d3a4e8c1 | M66: the Debye-Hueckel metals beyond O are Z less C, N and O | every deck: the configuration matrix 4e-9; the solar, rotation and pre-MS decks up to 2e-5 (age-matched up to 3e-4); the Yale-EOS solar deck +1.8e-4; the ZAHB deck +7e-5; o24_rescale_rotating +9e-4 (its last card ends 7% later); the 0.03 Msun deck 3.9e-4 age-matched (its ZAMS stop at 1.242e7 instead of 1.216e7 yr) |
| bc1bb502 | M71: the Debye-Hueckel mass unit | every deck: the configuration matrix and pre-MS decks 5e-13 to 6e-11; the solar and rotation decks 1e-9 to 4e-5 (age-matched up to 3e-4); the 0.03 Msun deck 4.5e-4 and o24_rescale_rotating 3.9e-4 age-matched |
| be874f6c | M76: the Saha solver's start | 14 of 56 decks in EOS2's measurement (12 on the merged tree): the settling solar decks by up to 1.5e-5 (2.4e-5 on the merged tree), rv_sbm2 8e-6, the rest below 3e-9 |

#### Still open

1. **numerics/:** rotation's log_lagrange4 still takes an assumed-size
   a(*) (a(:) changes the calling convention: a rotating-deck run);
   cspline's end slopes are not optional arguments; kap and atm pass
   numerics' codes up as their own ierr (revisable: kap-own codes);
   splint's, osplin's and lir's searches keep their own node
   conventions beside locate and hunt (folding them in is not
   byte-identical in principle); bsstep's underflow reference stays the
   hydrogen fraction, as in the F77 (revisable: the independent
   variable would end a failing X = 0 envelope step sooner). CI builds
   and runs test_math but neither test_numerics nor test_io (proposed:
   add both programs to the build line and their .py files to the
   pytest line).
2. **state/ and setup/:** check_settings_fields checks that every field
   is assigned, not that the right control feeds it (a registry column,
   control to settings field); star_job's members have no comments and
   gen_star_docs does not cover them; dlum_dx ... drad_dalpha stay on
   the star (M34's fix, one record) and star_mass and log_total_mass
   stay a pair (they advance by different arithmetic: not
   byte-identical). The registry's description of tolerance_fraction
   still names senv (log_fit_point_mass_fraction since a568e084).
3. **net/:** adding an isotope still means the literal 15 in about 40
   declarations outside net/ and the 15-slot model formats (Phase 5);
   the Caughlan & Fowler rates take no cross-section scale (M5,
   decided); test_net has no finite-difference check of the new
   eps_nuc derivatives that M77 writes (proposed: against
   total_energy_gen_rate - eps_neutrino_loss).
4. **io/, controls:** controls_buffer and legacy_controls are still
   public modules, imported whole by the read's own files (proposed:
   gen_inlist emits the only-list include); the namelist groups still
   read into locals named after the inlist names and copy through the
   legacy names (binding the canonical names directly changes every
   row's generated code; the aliases would carry over); the diffusion
   implications and the molecular-table precedence stay in
   derive_controls (core reads two of the switches they set); M31 and
   the use_mass_accretion latch; M84 (a sample deck's missing starting
   model).
5. **io/, output:** FGONG's var(9) is eps_total, where MESA writes
   eps_nuc + eps_grav (the owner's call); an α-capture profile column
   (M80) needs an eps_channels row; the history columns neut_diag_1/2
   keep their opaque names; open_run_files' `print *` lines; core still
   tests bare card kinds (step_driver, calibration, starting_model).
6. **eos/:** the R/mu step at the Saha cutoff (bug_sweep's "Decisions
   needed"); M85 and M86 (the EOS mixture after a later card's Z
   rescale, and before the first card's update_surface_mixture; both
   core/model, results-changing), M87 (a sharper Debye-Hueckel check),
   M88 (SCV's table edge a step); on a second eos_init an OPAL vintage
   keeps the table read first (proposed: open_opal_eos_table clears the
   vintage's loaded and first-call flags); SCV's search start (idtt,
   idp) is still module state (proposed: in eos_result, as the Saha
   start); a table-source descriptor for blend_eos (worth it at a third
   table source); OPAL's report_* keep ten per-vintage message branches;
   set_eos_settings stays public in eos_configuration (test_eos installs
   settings without eos_init); in_atmosphere's call sites outside eos
   were not audited.
7. **Comments and docs the renames left:** comments still name old
   code names or old homes (setup/net_settings_setup.f90's "run_yrec
   installs it", io/io_units.f90's "the files the controls read opens",
   state/control_slots.f90's `atime` and `lnewvars`, `atime(itime_*)` in
   core/step/timestep_control.f90 and core/model/shell_boundaries.f90),
   and docs/GLOSSARY.md names about 25 rotation files that no longer
   exist and HOW_YREC_WORKS section 4.1 the F77-era EOS file names
   (both stale before the round). A comments-only commit each, objects
   compared.

#### Learned

- Merging a results-changing package in segments, each with its own
  deck run on the merged code, keeps every move attributable to one
  commit: EOS2's three moving fixes were each measured again after the
  merge, and the commits between them shown identical.
- A rename script tested on its own branch can still miss code another
  package adds: STATE2's scope test did not take test_io's module-level
  star for the star. Running each script after all merges, as the last
  round did, caught it at the build.
- A deck's noise floor is worth measuring before a drift is read as a
  response: a 1e-10 relative change of N_A moves the solar deck by
  1e-4 in log L age-matched near the ZAMS, the size of NET2's first
  fix, while N_A x (1 + 1e-6) showed the 3 Msun deck's move to be a
  linear response, 140 times larger than that perturbation's.
- A fix measured before anything is built on it can be rewritten
  cheaply: EOS2's first Debye-Hueckel rule (Ne..Fe scaled by the zone's
  Z) moved the ZAHB deck by 6e-3, because a helium-burning core's C and
  O became Ne..Fe; the commit was rewritten before any later
  measurement.
- A log change can be proved to be nothing else: CTL2 compared each run
  log with the base and accepted only added " WARNING: " lines.
- Paired decks cover what the sets do not reach: OUT2 ran eight (GYRE,
  FGONG and isochrone files, .mod and YREC7 starting models, the
  two-run calibration) before and after each refactor of the writers
  and readers.
- Tracing a recipe by doing it finds what reading it does not: STATE2's
  traces found the math-lib rule, the Makefile's second list of test
  binaries and a gen_star_docs run missing from the steps; NET2's found
  the star layer's literal 15s.
- A package's "In the original F77?" is a claim to check against the
  import, again: the documentation pass changed five verdicts (meval's
  arcs and the conductive opacity's guesses are 2026 defects, not the
  F77's; GYRE's eps pair repeats the F77 pulse file's; the GYRE writer
  is 2026, not 2025; the F77's Debye-Hueckel metals were zone-blind
  too), and two figures (N_A m_u is 1.000143, not 1.000135; LowM_HB's
  missing model is all 28 decks', not one's).
- A mutation that loops forever hangs a mutation script, so both
  numerics scripts now time out at 120 s; an equivalent mutant (one the
  code overwrites later) says nothing about a check's strength.

### Third evaluation (yrec-next, 2026-10-30)

The five read-only reviews were repeated a third time at 6e058523,
after round 2, on the same scale (audit/module-evaluation-3-2026-10-30/
SUMMARY.md; out of 5 relative to rotation/, the average of
readability, organization, maintainability, extensibility and docs):

| Module | First evaluation | After round 1 (7aa138b2) | Now (6e058523) | Now: readability / organization / maintainability / extensibility / docs |
|---|---|---|---|---|
| math | 3.2 | 4.4 | 4.8 | 5 / 5 / 4.5 / 5 / 4.5 |
| numerics | 3.1 | 3.8 | 4.4 | 4.5 / 4.5 / 4 / 4.5 / 4.5 |
| net | 3.4 | 4.0 | 4.3 | 4.5 / 4.5 / 4.5 / 4 / 4 |
| setup | 3.3 | 3.7 | 4.1 | 4.5 / 4 / 4 / 4 / 4 |
| eos | 2.6 | 3.3 | 3.8 | 4 / 4 / 3.5 / 3.5 / 4 |
| io | 2.4 | 3.3 | 3.8 | 4 / 3.5 / 3.5 / 4 / 4 |
| state | 2.4 | 3.4 | 3.8 | 4 / 3.5 / 4 / 4 / 3.5 |

Math, numerics and net are at or near the 4.5 asked for, and setup at
4.1; eos, io and state stay at 3.8, and what holds them there is
structure more than bugs. io: a control still travels through three
copies, its inlist name (the namelist groups read into locals named
after it), its legacy name and its canonical name; controls_buffer and
legacy_controls declare about 700 module variables, public by default,
and the read's working state outlives the read in them; and the
physics domains import io for their messages (io_units and run_log, in
19 files of net, eos, kap, atm, convection, rotation and
element_diffusion). eos: the OPAL, Fermi-Dirac and MHD code keeps the
F77's shape (index arithmetic, module-level tables and search state),
and OPAL 1995 is a family of its own beside the 2001 and 2006 pair
(M94). state: derived and per-card values live in three homes,
the controls, the run's job and the star's own members with the
settings records copied from them, so one copy can go stale (M85,
M96); and star_job's Monte Carlo samples are outside the checks (no
member comments, not in gen_star_docs, their indices unchecked:
M115).

The defects the reviews found went into docs/bug_sweep.md section 9 as
M89-M125, all open: recorded, not fixed, each with its proposed fix and
whether it would change results. Ten would change results when fixed
(M89-M98: the deuterium burn's start-of-step X and He3, the
screening's missing metals, the S-factor law's 1973 Avogadro number,
SCV's NaN c_P before its table is built, ...), twenty are latent
defects and error paths, two tests that check less than they say,
four documentation traps, and one is CI, which has not run since
2026-09-04 and as configured would fail before any test. Each was
checked again in the code and against the F77 before its entry was
written; none was dropped.

### The controls follow the inlist groups (yrec-next, 2026-10-30)

The owner decided that the star's controls follow the inlist's namelist
groups, `&control` and `&physics` (YREC's own convention, already used by
all 1,027 shipped inlists), instead of MESA's controls/star_job split, and
that this is enforced throughout the code. Seven commits, every one
byte-identical in every per-deck output file (the 56 decks of the full
set, against the outputs of 6e058523) and in the unit tests (74 passed,
1 skipped):
1. d86d5dce: the 36 values the run changes (the run plan the calibrations
   rewrite, the stops init_stop_conditions disarms, the atmosphere and the
   latches the run switches, the Newton factor, the Monte-Carlo range) are
   star members of their own, each the run copy of a control (registry
   column `run_copy`; a generated `arm_run_copies`, called where star%job
   got its values); a new lifetime class "Run plan"; the Monte-Carlo
   samples a record `mc_samples`; the card cursor `current_card` (was nk).
   star%job is gone. The controls dumps hold the same values under the
   label map.
2. cbf9fbb2, dc457870, e8a05ec4: the controls records follow the groups,
   `star%control` (type `control_group_controls`) and `star%physics`
   (`physics_group_controls`), generated from the registry (home = group;
   the 15 derived rows took the group of their topic); the code and the
   test programs moved by a rename script; star%ctrl and controls_state
   removed; the dumps' labels changed on purpose (values identical for the
   pristine dump and all 314 decks).
3. 5ac2f634: the READMEs (state, io, setup, rotation, eos, net,
   element_diffusion), GLOSSARY, HOW_YREC_WORKS and GUIDELINES.
4. d1459318: check_boundaries enforces it: the old names stay gone (all of
   src/), only io/controls_sync.f90 assigns the two records, each control
   is in its group's record, rotation reads neither, and every copy of a
   control into a star member (the run copies, settling_active, the solar
   units) is declared, documented and set where its comment says; 17
   planted violations caught.
5. 9dabfccf: contract lists in canonical order; the add-a-control recipe
   re-traced with three dummy controls (one into rotation's settings, one
   read by core, one with a run copy).
The C interface exposes only yrec_run(control_nml, physics_nml), so no
caller sees a change. Known bugs behave as before (M95: the run copies,
like star%job's members, are not reset between Monte-Carlo runs). Found:
M126 (a second core extension in one run starts from the first one's
log-mass shift; F77). Open: docs/TARGET_ARCHITECTURE.md's controls section
predates the decision; the five derived controls with no deck input could
leave the buffer.

### Round 3: io and state to 9 (yrec-next, 2026-10-31/11-01)

**Why.** The fourth evaluation (at e8c847ba,
audit/module-evaluation-4-2026-10-31/SUMMARY.md, scored out of 10
against rotation/'s bar) put io at 7.5 (7.5 on all five criteria) and
state at 7.8 (8 / 7.5 / 8 / 8 / 7.5), the lowest after eos, and setup
at 8.2 (9 / 8 / 8 / 8 / 8), level with net. What held io back was
structure: a control still travelled through three copies (its inlist
name, its legacy name, its code name); controls_buffer and
legacy_controls declared about 700 module variables, public by
default, and the read's state outlived the read in them (the run's
file paths, the output directory, the solver-diagnostics gate); the
physics domains imported io for their messages (19 files); and the
read wrote eleven star members besides its two records. state and
setup were held back by a Monte Carlo record with misleading names,
run copies not re-armed between Monte Carlo runs (M95), a contract
check that covered only the procedures that opted in (M143), the
atmosphere choice in three homes (M140), and two builder naming
schemes. The owner asked for io and state (with setup) at 9: every
"what would raise" item of the two reports done, and the bugs their
lists name fixed (docs/bug_sweep.md sections 9-10).

**How.** Three work packages from f01bae96, each in its own git
worktree with the files it owned, as in rounds 1 and 2: READ3 (the
controls read: controls_buffer, legacy_controls, controls_reader,
derived_controls, controls_check, controls_sync, user_inputs,
run_cards, the generators and the registry, io_units' move), OUT3
(io's writers, the model files, the run log, run_files' opening half,
io/README.md, test_io, CI) and STATE3 (state/ but the controls'
members, setup/, the two star tools, the Monte Carlo re-arm, the
surface-mixture installs). Each kept a hand-off note: commits, bugs in
this list's format, decisions with revisable defaults, ROADMAP drafts,
and ready-to-paste text for the files another package owned (READ3's
controls sections of io/README.md and state/README.md). Renames across
packages were scripts run after the merges (STATE3's builder module
names, READ3's io_units split and its edits outside its files).
Verification as before: every commit built and checked
(check_boundaries, the star contracts and docs, the generated files),
the unit tests, and the scratchpad check.py, which byte-compares every
per-deck output file of the 56-deck set with a snapshot of f01bae96
(whose outputs the pins hold) and the run logs with the pins; a
results-changing fix is its own commit, measured on decks that reach
it. The controls dumps were allowed to change in labels and order,
with every value shown unchanged under the label map (scratchpad
dumpcmp.py: two test_controls binaries over the pristine defaults and
all 314 decks).

The packages were merged onto one branch (mods3) in order: OUT3's 6
commits, STATE3's 12, READ3's 14, then the cross-package steps:
06fd32b5 (STATE3's rename script over the merged tree: comments in io
only), e149a803 and ff74305d (READ3's ready-to-paste text in the two
READMEs, adjusted to the merged code), b475f0b6 (M155's last comment),
and this documentation. READ3's io_units split script was re-run at
its commit (509cd96d) and rewrote the use lines of OUT3's and STATE3's
new code too (nine files). The merge's own decisions are in the
commit messages: run_files keeps OUT3's order (the run log first) and
READ3's stateless design (every path from the star), so after a
controls error, when the records are not stored, the read itself opens
the run log alone from the deck's expanded path (b7348468); the
microphysics_settings split stays STATE3's, with READ3's edits on the
new builder files; star_info_lib keeps STATE3's classes in real(dp)
with READ3's members; and STATE3's run-copy recipe gains the dump
regeneration that READ3's dump of every run copy made necessary
(ff74305d).

#### The controls read (READ3, 14 commits)

- **One copy, the code name** (86061038, e311ee8e): every control the
  read uses has a code name in controls_buffer (the 32 live controls
  that had only a legacy name among them), and an inlist's groups bind
  the code names directly: a value is read straight into its code name
  for 342 of the 380 inlist controls (three copies before: inlist
  name, legacy name, code name), and copied once from a local for the
  38 whose inlist name differs. A legacy pair is read by
  read_legacy_deck through generated declarations, defaults and
  translation. M109: an alias counts where the deck sets it and not
  the new name, decided by reading the groups twice with different
  seeds.
- **The read writes only its records and the run copies**
  (3a44ae33, 63628c4a): the rate scales and the envelope's storage
  temperature are derived controls in star%physics (the two scales the
  Monte Carlo runs rescale with run copies, cross_section_scale_in_use
  and extra_cross_section_scale_in_use); atm_choice has one home
  (M140); the five no-input pseudo-controls are gone (M152). The
  read's star writes besides the two records and arm_run_copies: 11
  members before, 0 after.
- **The read's state ends with the read** (b7348468, 509cd96d): the
  run's file paths are controls the star holds, opened by
  open_run_files(s, ierr); the output directory is computed
  (output_directory(s)); io_units and the solver-diagnostics gate are
  state/run_messages.f90, a module every layer may use, and the run
  files' units run_files'. Physics files importing an io module: 19
  before, 0 after (check_physics_no_io keeps it so).
- **Paths, privacy, one description** (196f6397, 239913c4, 54b970f8,
  58f6648f, 14191a5d): a path control has the registry type `path`
  and expand_paths is generated (M149); controls_buffer and
  legacy_controls are private, with generated public lists and
  only-lists everywhere, enforced: default-public module variables
  700 before, 0 after; controls_buffer is laid out in &control and
  &physics sections with each member's description as the comment
  above it (the registry's description column moved there: M152,
  M154, M165, M113 in part); test_controls dumps the run copies and
  not two fields the read never set (M120); the stale headers and the
  format labels fixed.
- 67a92997 and 6988dd6f are STATE3's two hand-offs: the registry's
  types spell max_runs by name, read from control_slots, and the
  generated records spell real(dp). de2b5d96 closed the design
  document's controls items (4.6).

#### The output (OUT3, 6 commits)

- **Every write checked** (ffd5ce50, M110, M138): io/output_files.f90
  opens and closes the output's files, and iostat guards every write of
  the .mod, history, profile, FGONG, GYRE, GSM, isochrone and
  deck-copy writers. A full disk needed more: gfortran 15.2 reports
  nothing when a formatted write fills the disk (measured on a 2 MB
  disk image and under RLIMIT_FSIZE: every iostat 0, the file cut
  short, exit 0), so close_output_file compares the size on disk with
  what the unit wrote. Nine test_io checks and two test_error_exit
  cases; 15 mutations caught.
- **The run log first** (1a8a4155, M98; results-changing for failing
  runs only): the run log is the first file the run opens, and after a
  controls error it is opened alone, so a failed run leaves its reason
  in it. Measured: every shipped and pinned log unchanged (--set all,
  35 pins); a sample_cases/LowM_HB deck, whose starting model is
  missing, now leaves a run log with the header, the run plan and the
  ERROR line, where it left none.
- **FGONG's globals** (82bd89fc, M130; results-changing, FGONG files
  only): globals 4-6 are the run's initial Z and X (the first card's)
  and the mixing length, as MESA writes them. Measured on cm_base with
  FGONG every 2 models: glob(5) 0.719606 -> 0.71962, glob(6) 0 ->
  1.707575; on Test_solar_GS_norot (an FGONG at 3.5e7 yr): glob(4)
  0.0187993 -> 0.018804, glob(5) 0.708552 -> 0.708483 (the history
  header's initial_z and initial_x), glob(6) 0 -> 1.852729; every
  other value identical. No shipped deck writes FGONG.
- 70a47ab9: model_file_header's disk fields named for what they hold
  (M155); f66688ca: CI runs on yrec-next, fetches what its steps read
  (traced), builds the tests and runs 26 test files and the six
  generators' checks; both jobs replayed locally from a fresh sparse
  clone (80 passed, 1 skipped), the first GitHub run needs a push
  (M125); e251b6c4: io/README.md for the new code, coverage 93.1%.

#### state/ and setup/ (STATE3, 12 commits)

- **The Monte Carlo runs** (7a06885f, ecb084fd): a lifetime class of
  their own with honest sample names (M151) and a per-run hook,
  begin_monte_carlo_run, which re-arms every run copy at the start of
  every Monte Carlo run (M95; results-changing for multi-run Monte
  Carlo decks only, none shipped). Measured on three two-run decks: a
  solar calibration, identical; cm_monte_carlo with two identical
  samples and a central D stop, where run 2 failed in card 2 before
  (TPGRAD NaN, exit 1, after inheriting run 1's disarmed stop and
  switched-off timestep limits) and now repeats run 1 (to about 1e-15
  relative, M169); fixed timesteps with an age factor of 1.02, which
  compounded in run 2 before (2.0808e6 yr) and are 2.04e6 yr as in run
  1 now (run 2's calibrated alpha 1.7139 -> 1.7138). --set all
  identical. The merged code gives the same files on all three decks.
- **Contracts required** (d1d14a6b, 2c09e12b): the star tools see
  `case (k);` assignments, `real(dp) function` headers and an
  if-condition's reads (M116, M168), with mutation-checked self-tests;
  every star-taking procedure in core/run, core/step, setup and io
  declares its contract (M143; 95 contracts on STATE3's branch, 92 on
  the merged tree, where the read's procedures no longer take the star
  and open_run_files and output_directory do).
- **Declarations and docs** (e44a84cb, fd5aa722, 78262046, f8746f4a):
  real(dp) in star_info_lib; control_slots the one source of max_runs;
  state/README's opening in short paragraphs, complete class banners
  (M163); check_control_copies covers the read's own copies (M140's
  checker part).
- **setup** (bc9e2017, 74beeaba, db9c44e6, 28049c9c): every install of
  the state that follows the surface mixture goes through
  settings_install; the atm builder copies the deck's choice and the
  kap builder derives use_two_z_tables (M164); one builder module per
  domain, <x>_settings_builder, all ten pure; six recipes traced on a
  throwaway branch (M150).

**Verification of the merged tree** (b475f0b6, the last code commit):
make and the four checks pass at every merged commit; the unit tests
81 passed, 1 skipped (HDF5); check.py --set all, 56 decks: ALL
IDENTICAL against the snapshot of f01bae96, every pinned log OK (35),
on the second run; in the first, one deck (cm_settle_he_z) exited 1
because another deck of its directory had replaced the shared
history.data under it, which the new full-disk check reported (M174,
fixed after the merge in fa04ff45; alone, and in the rerun, it is
identical, and after the fix the full set at 8 jobs is ALL IDENTICAL twice); test_mesa_baselines passes;
STATE3's three Monte Carlo decks give byte-identical files with the
merged binary and with STATE3's own; coverage of io/ 93.4% of 2259
lines (nine decks, a legacy pair among them), state/run_messages.f90
100%. Bugs: sections 9 and 10 of docs/bug_sweep.md record what the
round fixed (M95, M98, M109, M110, M116, M120, M125 locally, M130,
M138, M140, M143, M149-M155, M163-M165; M113 in part); section 11
holds what it found, M166-M174 (three fixed in the round, M174 found
at the merge). No pins were reseeded: the round's three
results-changing commits move no pinned file.

**Still open.** The control-to-field mapping check (a registry column
naming each control's settings field; STATE3's design in setup/README
§6); the solver-diagnostics gate and the read's buffer as module state
(TARGET_ARCHITECTURE 4.6); M169 (rounding-level state outside the run
copies between Monte Carlo runs); the .mod and the isochrone file have
no size check, and the Monte Carlo summary and the neutrino-flux table
no error path (M173); M112's direct run-log writes; M170-M172
(kap/alex06's unchecked open, the run plan's I6, the profile header's
initial_z); M113's `used` column and M117's description;
CI's first real run, which needs a push; and the flat 265-member star
type (Phase 5's typed parts). (The cleanup round, below, closed the
mapping check, M169, M171-M173, M113's column, M117's description and
M112 in io.)

#### Learned

- A compiler can lose data without an error: gfortran's runtime drops
  the bytes a full disk refuses and returns iostat 0 on the write, the
  flush and the close. Only a measurement on a real full disk (a 2 MB
  disk image) showed it, and the defence is a check after the close,
  not more iostat. A check by path, though, also sees another
  process's file at that path (M174): the deck set's parallel runs,
  which share a history file, found it at the merge. The fix measures
  the file through the unit's own descriptor right after each flush
  (fa04ff45): gfortran's inquire-by-unit answers from its own byte
  count, not from the file, and a second open with status='replace'
  truncates the same inode, so neither inquire nor an inode comparison
  could have caught it.
- The environment changed under the round: Xcode was updated and its
  license left unaccepted, so /usr/bin/git, make's linker and clang
  exited 69 from about 21:30. Every later build, test and commit used
  DEVELOPER_DIR=/Library/Developer/CommandLineTools (and clang
  -isysroot of the CLT SDK); check.py's byte compares showed the
  Command Line Tools' linker gives the same results. A background job
  started without that variable failed at its first make.
- Two packages' good designs can conflict only in combination: OUT3's
  "log the controls error" needed state from the read that READ3 had
  just removed from run_files; the merge put the call where the state
  is (the read). Ready-to-paste text needed the same care: READ3's
  text described the run log opened after the models.
- A recipe traced on one package's branch can be made wrong by
  another's: STATE3's traced run-copy recipe said the dump generator
  was not needed, true until READ3 dumped every run copy.
- A helper one package removes and another imports breaks the
  intermediate merge commit, not the final tree (controls_registry's
  MAX_RUNS); bringing the later fix forward kept every merged commit
  building and checked.
- One generated list shared by two features pays off:
  begin_monte_carlo_run calls the generated arm_run_copies, so READ3's
  new run copies were re-armed per Monte Carlo run with no edit, and
  STATE3's decks gave identical files on the merged code.
- A make preprocessor rule reaches comments: `/*` in a Fortran comment
  opens a C comment under -cpp (M167), hit twice in one round, once in
  a generated description.

### Cleanup round: io and state/setup (yrec-next, 2026-11-01)

**Why.** The fifth evaluation (at 6a75b72f,
audit/module-evaluation-5-2026-11-01/SUMMARY.md, out of 10 against
rotation/'s bar) put io at 8.3 (8.5 / 8.5 / 8 / 8 / 8.5), state at 8.3
(8.5 / 8 / 8.5 / 8.5 / 8) and setup at 8.8 (9.5 / 9 / 8.5 / 9 / 8),
after round 3 had done its list almost item for item. What kept io and
state below 9: docs the round-3 merge left behind (setup/README
describing the read before READ3, controls_buffer's descriptions naming
controls and F77 routines that do not exist, generated headers sending
the reader to the wrong source); tests and checks that checked less
than they said (test_controls' whole-dump hashes, a read-twice test
that read one deck twice, check_max_runs comparing a value with itself,
57 of 149 star-taking procedures without a contract); open bugs in the
round's own goal (M108, M111, M112) and M117, M169, M171-M173; and a
new one, the gray-atmosphere latch outliving the restore of its run
copy (M175). The owner asked for 9: every "what would raise" item of
the two reports, those bugs fixed, and three results-changing fixes
allowed, each its own measured commit (the latch, M169 for Monte Carlo
runs only, M172 in the profile headers only).

**How.** Two packages from 3376bd0f, each in its own worktree with the
files it owned, as in round 3: CLEAN-IO (io/, defaults/, the controls
generators and the registry, test_controls, test_io and
test_generated_files, monte_carlo's and the neutrino table's writes)
and CLEAN-STATE (state/, setup/, the star tools, the contract lines in
core/, the latch and the Monte Carlo state in core/). Each kept a
hand-off note: commits, bugs in this list's format, decisions with
revisable defaults, a ROADMAP draft. CLEAN-STATE made CLEAN-IO's
hand-offs for state/ and traced its recipes on a trial merge of the
two. Every commit was built and checked (CLEAN-IO's in an exact copy
of the commit): check_boundaries, the star contracts and docs, the
generators' --check, the unit tests and the scratchpad check.py, which
byte-compares every per-deck output file with a snapshot of 3376bd0f's
outputs (whose values the pins hold) and the run logs with the pins;
the 56-deck set after each item that could move results, and at the
end.

The packages were cherry-picked onto one branch (mods4), CLEAN-IO's 16
commits then CLEAN-STATE's 9, without a conflict: the tree is the
three-way merge's, and each merged commit was built and passed make,
check_boundaries, check_star_contracts, gen_star_docs --check,
gen_makefile_deps --check and test_generated_files. The two bug_sweep
commits' messages, and bug_sweep's links, cite the mods4 hashes. After
the merge: M177's fix (d2fe96ec), test_monte_carlo in CI (a4d16b05),
TARGET_ARCHITECTURE 4.6 and two stale statements (a6cde814), and this
documentation.

#### io (CLEAN-IO, 16 commits)

- **Descriptions** (1bd2b554, a17400d3): the 49 controls_buffer
  comments that named controls that do not exist (cno_mixture_mode,
  isotope_mixture_mode, read_first_model) or F77 routines and legacy
  variables (rscale/setcal, tpgrad, hpoint, mdot, starin, shape/fpft,
  ...) say what the value means; M117 (fpft_average_weight is the shape
  iteration's tolerance); gen_inlist stops on a description that names
  what the code does not; the generated documents' headers say where
  the descriptions and defaults live. M113: envelope_print_points is
  used nowhere, and the read no longer normalizes it.
- **Tests that check what they say** (fbb6e382, bcfdedf1): test_controls
  hashes each deck's differences from the pristine dump, so a new
  control moves pristine.txt alone (the pristine dump arms the run
  copies, so a new run copy does too: M180); the read-twice test reads
  a rotating deck, then a non-rotating one, in both deck forms, and
  sees a leftover.
- **Bugs** (f620af59, 9bbeaf7c, 7fa5529d, 8ab987fb, e213c7ef, f36b4e55):
  M108 (a run_kind outside 1-3 is a deck error); M111 and M171 (the run
  plan's counts, the isochrone record and the interior GYRE name widen
  instead of overflowing; byte-identical where the number fits, and
  ZAHB_m1p0feh+0p0_TAHB's run log reads "evolve up to 1000000 models"
  for "******"); M112 (io's run-log writes through log_line); M173 (the
  Monte Carlo summary, the run log at each model, the .mod and the
  isochrone file checked on disk; the neutrino-flux table through
  log_line); M178 (run_description's NUL default, now blanks); M179 (a
  path that does not fit its control is an error naming it, and the
  output paths are never cut).
- **M172** (ea47d0c3; results-changing, the profile headers only): the
  profile header's initial_z is the run's initial Z, card_initial_z(1),
  as FGONG's glob(4). Measured with profiles on: the 8 profiles of
  Test_solar_GS_norot_gray_OPALSCV_SF2_GS98_OP_CF10 (whose deck sets
  card 1's composition three times) 0 -> 1.8804e-2 and nothing else;
  test_mesa_baselines' two cases and four configuration-matrix decks
  identical; history.data unchanged everywhere, so no drift.
- **Tools** (9906f760, ecaf66ff): one parser of controls_buffer for the
  three controls generators, which make reruns through a stamp (only
  changed files rewritten); the registry's settings column names each
  control's settings fields, and check_boundaries' check_settings_column
  holds it to the builders' copies (TARGET_ARCHITECTURE 4.6's first open
  item).
- **Docs and readability** (7b0fa203, 92acfa1d, fb7b6463): model_files'
  D exponents, run_files' last F77 shapes, assumed-shape arguments; io's
  recipes re-traced with make running the generators (six traces on
  throwaway branches); io/README's write paragraphs true after M173;
  bug_sweep's io entries.

#### state/ and setup/ (CLEAN-STATE, 9 commits)

- **Docs** (a43d1efa): setup/README describes the read as it is (the
  builders read the run copies of the cross-section scales,
  map_user_inputs is io's), state/README names run_messages and why it
  is in state/, control_slots' header and M161's slot-location comments
  are true, and no README paragraph is over 1,000 characters.
- **Checks that check** (462120b9, 9a63ed57): check_max_runs holds every
  per-run registry cell and every generated run-card size to
  control_slots' max_runs (10 mutations caught); check_settings_fields
  covers the three paths records and rejects a builder that is not
  pure; every star-taking procedure in core/, setup and io declares its
  contract (38 added, 132 of 151 overall; rotation's 16 optional; 5
  mutations caught).
- **Organization and the latch** (df491048, 2765341c; the latch
  measured): the values of one Monte Carlo run live in one class; the
  calibration cycles restore their latches from the controls; the
  gray-atmosphere latch is derived from its run copy (on_gray_fallback,
  M175), with the rule for a latch paired with a run copy in
  state/README §7. Measured with binaries before and after on nine
  Monte Carlo and calibrating decks: a two-run 3 Msun Kurucz deck whose
  run 1 ends on the gray fallback loses run 2's false "SWITCH BACK TO
  KURUCZ" line, with every output file identical; the other eight
  identical; the 56-deck set identical.
- **CLEAN-IO's hand-offs** (8ac4496c): the run's units start at
  error_unit, the value they had in practice (M112's initializer), and
  log_line's and flush_pending_log's writes take iostat (M173's last
  part); the READMEs say make reruns the generators and describe the
  settings column.
- **M169** (7ccd60be; results-changing, Monte Carlo runs 2 and later
  only): a bisection on a scratch branch found one member that carries
  from one run to the next, deuterium_burning_rate_start;
  begin_monte_carlo_run now clears it and the settling report flag
  (clear_previous_run_state), and test_monte_carlo.py requires two runs
  of identical samples to be one run. Measured: run 1 identical on
  every deck; with identical samples run 2 now equals run 1 row for
  row on five decks (12 to 1775 rows); run 2's drift on the solar decks
  at most |dlog L| 2.8e-8 (a two-run calibration), and on cm_rot_base's rotating
  pre-main-sequence seed a final age of 1.48e5 instead of 8.99e5 yr
  (run 2 had burned deuterium in its convective envelope at run 1's
  stale rates); the 56-deck set (single runs) identical.
- **Recipes and the record** (555ce08f, e601acb3): every recipe of
  state/README and setup/README traced on the merge with the io
  package, each ending with its checks passing; setup/ coverage 100% of
  226 lines; bug_sweep's state entries.

#### After the merge: M177

check.py at 8 jobs stopped a configuration-matrix deck twice in 0 s
with "cannot write output/inlist_used: the file on disk is shorter than
what was written to it (is the disk full?)": the decks of one directory
all copy themselves to that file as they start, and one deck's open
could truncate it between another's writes and its size check (M174's
remaining window, hit at every start). d2fe96ec writes every file io
writes in one go (the copy of the deck, the profiles, the GYRE and
FGONG files) under the run's own name, `<path>.<pid>.tmp`, checks it
there and renames it over the path: the path always holds one run's
whole file, the last to finish, and a file that fails is removed. The
files kept open for the run (history.data among them) keep M174's
measure right after each flush. test_io.py's two-writer test runs two
processes that copy their decks 2000 times each to one path; the code
before the fix failed it in six runs of six, within the first 81
copies; four mutations caught.

**Verification of the merged tree** (a6cde814, whose code is the final
tree's): make and the checks at every merged commit; the unit tests 87
passed, 1 skipped (HDF5), test_io.py's two-writer test and
test_monte_carlo.py among them; check.py --set all at 8 jobs, run
twice: both times 55 of the 56 decks identical in every per-deck file,
and the 56th, ZAHB_m1p0feh+0p0_TAHB, in all but its run log's run-plan
line (M171's intended "evolve up to 1000000 models" for "******"; the
deck has no pin), the 35 pinned logs OK, and no deck stopped on a
shared file (a third run, on d2fe96ec, gave the same);
test_mesa_baselines 2 passed. io coverage 93.4% of 2357 lines
(CLEAN-IO's measure with M177's 26 new lines, 24 of them run). No pins
were reseeded: no pinned file moved.

**Still open.** M176, the same stale deuterium rates between the cards
of one run (a calibration cycle, a later card that reads the starting
model): its fix moves Test_solarcal_noGS_norot's ages in the eighth
digit, so whether to reseed the pins for it is the owner's decision
(bug_sweep section 1); M112's direct run-log writes outside io (186 in
27 files); M174's microsecond window for the files kept open for the
run (a truncation between a flush and its measure); M85, M96, M97,
M115 and M126 (results-changing, or io's checks of the Monte Carlo
input); first_mc_run and last_mc_run as run copies; the
solver-diagnostics gate and the read's buffer as module state, and the
read's own open of the run log after an error (TARGET_ARCHITECTURE
4.6); run_files' fixed unit numbers as named parameters; rotation's 16
star-taking procedures without a contract; CI's first GitHub run,
which needs a push; and the flat star type (Phase 5's typed parts).

#### Learned

- A check that reads back a file is only as sound as the file is the
  run's own. The full-disk checks were right for each run's writes, and
  the files the decks of one directory share broke them twice (M174 at
  the history's end, M177 at every start). For a file written in one go
  the fix is to write it under the run's own name and rename it, the
  one step another run can see; for a file kept open, a measure right
  after the flush narrows the window but does not close it.
- A race needs a test that races: two processes writing one path 2000
  times each failed the old code within a hundred copies, every time,
  where a single run had hit it twice in many runs of the deck set.
- Cherry-picked commits get new hashes, so the hashes a package cites
  in its docs and messages must be mapped at the merge; a link checker
  that only asks whether a commit exists passes them, since the
  package branches are still in the repository. The merge checked that
  every cited commit is on the branch.
- Recipe traces on a trial merge find what neither package's own trace
  can: a builder whose copy moves from a control to its run copy must
  blank the control's settings cell, a rule that needed both packages'
  code.
- A bisection by lifetime class, then by member, turned M169's
  rounding-level difference into one member, and the same mechanism
  between cards (M176) into a decision for the owner rather than a
  silent change of a pinned deck.
- Scratch files are not safe in /tmp: at midnight the scratchpad lost
  its deck checker and the extra decks it runs (older files only,
  apparently a periodic clean of /tmp). The checker was rewritten to
  the same rules and output, the decks restored from identical copies
  kept by earlier measurements, and the full set gave the result it
  gave before. Tools a round depends on belong in the tree, or at
  least outside /tmp.

### Sixth-evaluation pass: io and state/setup (yrec-next, 2026-11-02/03)

**Why.** The sixth evaluation (at 2632f06c,
audit/module-evaluation-6-2026-11-02/SUMMARY.md, out of 10 against
rotation/'s bar) put io at 8.9 (9 / 9 / 9 / 9 / 8.5), state at 8.9
(9 / 9 / 9 / 9 / 8.5) and setup at 9.2 (9.5 / 9 / 9 / 9.5 / 9): the
cleanup round had done the fifth reports' lists, and docs accuracy held
io and state just below 9. Its new findings: in io, `diffuse_lithium`
turning metal settling on in 169 shipped decks that set it off, which
its description did not say; descriptions naming other controls in two
name spaces; make's first refusal of a bad registry row without the
cells guide; the run log's name cut at a `.short` anywhere in its path;
GSM written in place; a GYRE name collision from 10,000 profiles; two
test holes and stale text. In state and setup: the disk-locking age
carried from one Monte Carlo run, or card, to the next; a contract
overclaim in state/README; the rescale targets' rows as literal 1-4 at
58 places; check_max_runs blind to a literal size in the buffer; Monte
Carlo setting cards 2 and 3's stop ages without the calibration; stale
sentences. The owner asked for io and state/setup past 9 with no
results-changing commit at all: three behaviour questions
(`diffuse_lithium`'s overrides, the disk-locking age, the Monte Carlo
stop ages) are the authors' to decide, so they were documented and
their options measured, not changed.

**How.** Two packages from 0ef46d4e (the cleanup round and the
evaluation), each in its own worktree with the files it owned: io
(m8-io: io/, defaults/, the controls generators and the registry,
test_controls, test_io, test_mesa_output, test_generated_files) and
state/setup (m8-state: state/, setup/, the star tools, the contract
lines in core/ and rotation/, the rescale targets' subscripts in core/,
the Monte Carlo range). Every commit was built and checked
(check_boundaries, the star contracts and docs, the six generators'
--check, the pytest files it touches), every new check was confirmed to
fail under a mutation of what it covers (33 cases in state/setup's
tools alone), and each package ended with the unit tests and the
56-deck set against a snapshot of 0ef46d4e's outputs, ALL IDENTICAL.
This time the packages were merged, not cherry-picked: m8-io
fast-forwarded onto 0ef46d4e, then m8-state merged (860052a7), so the
hashes their docs and bug_sweep cite are the branch's own. Only
bug_sweep conflicted (section 13's header, intro and summary rows,
which both wrote); deps.mk, state/README's tables and the contracts
merged as their generators write them.

#### io (m8-io, 14 commits)

- **Docs accuracy** (819c55a9, 06e9e578, b676fce0): the settling
  controls' descriptions state what the read overwrites
  (`diffuse_lithium` turns on metal settling and five other switches,
  PARMIN's LDIFLI block; `use_diffusion_z` two; a rotating run
  `new_triangle_init_flag`), and two wrong descriptions are corrected
  (`new_triangle_init_flag`'s "at run start", `coulomb_log_choice`'s);
  counted on all 515 shipped decks from what the read gives them, the
  override changes `use_diffusion_z` in 169 (M181, below), and M129's
  reach is 355 decks, not 186. GSM is written under the run's own name
  and renamed, as the other pulsation files are (M183; run on an HDF5
  build). The stale count, generator claim, docstrings and output-file
  recipe line (M189); M130's calibration note; the eight README
  paragraphs over 1,000 characters as lists.
- **Readability and organization** (ba1f6ef5, 5c9d9dc5, 99d3908d): one
  naming rule for descriptions, the inlist name, which gen_inlist
  enforces (M188; it found a seventh case the evaluation's scan
  missed); legacy_controls' 13 history comments as a Sources note; the
  banner line; no io line over 110 characters; the run's fixed units 6,
  11 and 20 are named parameters.
- **Tools and tests** (a3221e06, a7ddf92c, f673c59f, 9b226d04): make's
  first refusal of a bad registry row carries the cells guide, a 3-D
  control builds test_controls, and a deleted generated file is remade
  (M185); test_controls fails on a stale hashes.txt row, an orphan
  expected file or reordered rows (M186); test_io fills its lines
  before the run-log checks log them (M187).
- **Latent bugs** (0a9c34ac, 9666cf52): only a `.short` ending makes the
  run log's name `.log` (M182); from profile 10000 on, in a run that
  also writes interior GYRE files, a profile's GYRE file takes its own
  name (M184; no shipped deck writes either, and no name changes below
  10,000 profiles).
- **M174's remaining window** (609c66c3): the state/setup package's
  measurement of an option saw one false "disk full" stop: a deck that
  starts in the directory of a running one opened the shared
  history.data with `status='replace'`, which truncated the file the
  running deck was writing. The open now removes a writable file at the
  path first, so the second deck writes a new file (a read-only history
  stays, and test_error_exit's case still exits 1). test_io's check and
  test_io.py's two-process test fail with the old open (5 runs of 5,
  pytest 3 of 3).
- **bug_sweep** (7e6eeadb): M181-M189, M181's decision, and M174, M177
  and M129 brought up to date.

#### state/ and setup/ (m8-state, 9 commits)

- **Named rows** (6c8f57b2, cb57b0ad): the rows of a rescale card's
  targets are control_slots' `i_target_*` at every core/ subscript (57
  lines), and check_named_rows refuses a literal row of
  `card_rescale_targets` or `rescale_params` anywhere (NAMED_ROWS lists
  the arrays).
- **Checks that close gaps** (7ac8009e, 79c54d0b; M192, M193):
  check_max_runs refuses a run-card size written as 50 in the buffer or
  the registry; check_settings_fields counts an array field as set only
  when the builder sets it whole or every slot; check_settings_lifetimes
  holds each builder to an install at least as frequent as the star
  members it copies change (INSTALL_LIFETIMES, by the star's lifetime
  classes).
- **Contracts** (b621c57e; M194): rotation's 16 star-taking procedures
  declare theirs and rotation/ is required (148 of 151 declared,
  controls_sync's 3 exempt); state/README and GUIDELINES say a contract
  covers the procedure's own body, not its reach.
- **Texts** (dfdff68a, 48604587, e482bf43; M195): the per-run reset is
  "the members found so far", with a stated home for state a run leaves
  that is not a run copy; Monte Carlo's fixed stop ages and the solar
  luminosity's place outside the run-copy mechanism are documented;
  four stale statements fixed; the run_messages row split; the setup
  README's long rules and recipe steps as lists, and "Add a field"
  starting with its control; the Sources section's rename lists
  replaced by their commits.
- **bug_sweep** (0166c3b5): M190-M195, two of them the authors'
  decisions (M190, M191) with their measured options.

#### After the merge

- **io's last reliance on the rows' order** (2b2f7975): run_cards stores
  each rescale target in its named row and echoes rows 1 to
  `n_rescale_targets`; `rescale_params` is declared
  `(n_rescale_targets,max_runs)` in the buffer and the registry, so the
  generated declaration spells it too.
- **The Monte Carlo range as functions** (0ec5ed1d; the fifth
  evaluation's state item 9, from the state/setup package's tested
  patch): `first_mc_run` and `last_mc_run`, run copies that the read
  armed, every run re-armed and `set_monte_carlo_range` clamped, are
  `monte_carlo`'s pure functions of the controls, run_yrec's loop
  bounds; the two star members, `set_monte_carlo_range` and the
  registry's two run_copy cells are gone, and pristine.txt loses its
  two lines (no hash moved, no value changed).
- This documentation.

**Verification of the merged tree.** At the merge (860052a7): make,
check_boundaries, the star contracts (148 declared), gen_star_docs
--check and the generators' output (regenerating deps.mk, state/README's
tables and the contracts changed nothing), and bug_sweep's 2170 links;
the unit tests 88 passed, 1 skipped (HDF5); check.py --set all at 8
jobs, the 56 decks identical in every per-deck file to the 0ef46d4e
snapshot and the 35 pinned logs OK. After 2b2f7975 the same 56-deck
result, with test_controls' dumps and hashes unchanged. After 0ec5ed1d:
test_controls regenerated moves pristine.txt's two lines only (no hash),
test_monte_carlo passes, and three Monte Carlo decks (the shipped
cm_monte_carlo, a two-run copy of it and a two-run solar calibration)
are identical in every output file to 0ef46d4e's binary. On the final
tree: make, check_boundaries, the star contracts (149 declared:
set_monte_carlo_range gone, the two functions added), gen_star_docs
--check and the six generators' --check; the unit tests 88 passed, 1
skipped; check.py --set all, the 56 decks identical and the 35 pinned
logs OK; every changed Markdown file passes the table and link checks,
and every commit bug_sweep links is on the branch. No pin was reseeded:
no pinned file moved.

**Measured for the authors' decisions** (bug_sweep section 1,
"Decisions needed"):

- **M181, `diffuse_lithium`'s overrides.** Of the 515 shipped decks
  (511 inlists, 4 legacy pairs), 354 run with `diffuse_lithium` on, and
  the override changes one value, `use_diffusion_z` off to on, in 169
  (84 of run_from_seed_to_start, 78 of run_from_start_to_dbl, the five
  rotating configuration-matrix decks, two settling solar pairs); the
  other five switches are already as forced wherever it is on. The
  options: keep and document it, as now (nothing moves); let it touch
  only Li and Be, keeping the new routines and helium settling but not
  metal settling (moves the 169 decks, 9 of them pinned, and
  test_mesa_baselines' Test_solar_GS_rot_gray_OPALSCV_SF2_GS98_OP_CF10
  files); or warn when the override changes a value (a line in the same
  169 run logs, 9 pinned; nothing else moves).
- **M190, the disk-locking age across Monte Carlo runs and cards.**
  Setting it from the model's age at every model read makes a two-run
  accreting, disk-locked reproducer's runs identical (today run 2 steps
  back in age and never accretes), and on the 56-deck set moves one
  deck, Test_solarGS98_difrotmixper18p4d0p1, through run 1's first step
  (it starts past its t_disk; at 4.568 Gyr log L -0.000082 to
  -0.000026, X_c 0.355855 to 0.355795), so its pin would be reseeded;
  of the 539 shipped inlists with disk locking, no other starts past
  its t_disk. A snapshot of the star at the first Monte Carlo run ends
  the hand-made reset list for runs (not for cards) and moves no
  shipped deck. Leaving it moves nothing.
- **M191, Monte Carlo's stop ages of cards 2 and 3.** Dropping the two
  lines and limiting them to the solar calibration gave the same results
  on every deck measured: the shipped cm_monte_carlo, a two-run copy and
  a two-run solar calibration identical to today; cm_monte_carlo with
  card 2 allowed 3000 models stops at 1e8 yr today and runs to the
  deck's 4.568e9 yr under either. No shipped deck moves.

**Still open.** The three decisions above (M181, M190, M191).
controls_check's two capitalized messages ("SEMI-CONVECTION and
overshoot are both on", "... is NOT applied"): the second is in 35
pinned run logs and the first is what test_error_exit asserts, so
rewording them belongs to a re-pin round (the io package's notes hold
the text). CI's first GitHub run, which needs a push. The run's unit
numbers (run_files' public variables) and the solver-diagnostics gate
in a record run_yrec owns, and the read's buffer as module state
(TARGET_ARCHITECTURE 4.6). M176; M85 and M96's shared recompute; M112's
direct run-log writes outside io; the star snapshot for Monte Carlo
runs (M190's second option); gen_inlist's `--new` mode; the optional
`star calls:` contract line (not added: 54 procedures, 10 of them in
io/); and Phase 5's typed parts of the star.

#### Learned

- Merging the packages rather than cherry-picking them kept every hash
  their docs cite: the links name commits on the branch, and nothing
  needed remapping.
- A count by deck text is not a count of what the decks run with:
  M129's "186 inlists with diffusion of Z" is 355 decks once the read's
  overrides are applied (M181). The io package counted by running the
  real read on every deck, with and without the overrides.
- A measurement in one package found a bug in the other's files: the
  state/setup package's option run hit M174's remaining window once,
  and the io package closed it with a test that races two processes.
- The scratchpad lost about half its entries at midnight again (the doc
  checkers among them); both packages rebuilt the checkers from their
  docstrings. Tools a round depends on belong in the tree.

### Round 0: groundwork for raising six packages past 8 (yrec-next, 2026-11-10)

The seventh evaluation (`audit/module-evaluation-7-2026-11-10/`) scored
every package of src/; its PLAN.md takes eos, kap, atm, convection,
element_diffusion and core past 8. All five reports for those packages
named the same missing middle layer (kernels that print, tests that pin
numbers without ok/FAIL checks, READMEs without flow, conventions,
coverage and traced recipes, the F77 shape), so round 0 built the tools
once. Three branches, merged after a full check; no Fortran source
changed except two test programs.

**What was done.**
- **The deck-comparison harness is in the tree** (`r0-harness`): the
  scratch `check.py`, its 17 extra decks and its baseline had been
  deleted by the macOS tmp cleaner. `src/tools/compare_decks.py` runs
  the 56-deck set, byte-compares every output with a baseline
  (`.compare_decks/base` in the main checkout, git-ignored) and each
  log with the 35 `standard/` pins. The extra decks (the rotating
  variants, the accretion and O24 decks), remade from today's base
  decks with the generating commands recovered from the session
  transcripts, are in `src/tools/compare_decks/`, out of pytest's
  collection; their outputs are byte-identical to the lost decks' last
  outputs. The tool sets YREC_INPUT and YREC_START to the tree's own
  directories, where check.py inherited the shell's.
- **Style ratchet** (`r0-tools`): `src/tools/check_style.py` counts ten
  metrics per directory (`double precision`, old operators,
  `endif`/`enddo`, specific intrinsics, ALL-CAPS comments,
  commented-out code, modules without `private`, `use` without
  `only:`, explicit-shape dummies, I/O outside a messages module)
  against `style_counts.tsv`, which only falls; run by test_boundaries.
- **Kernels print nothing:** check_no_io covers STAR_BLIND_FILES and a
  KERNEL_FILES list, with an allowance per round for today's eight
  violators.
- **One mutation tool:** `src/tools/mutate.py` runs a package's
  `test/<program>.mutations.toml`; math's 17 and numerics' 71 mutations
  moved there with the same verdicts.
- **Build modes and a devel job:** the Makefile records one build mode
  per make (`src/.build_mode`), so devel and release objects no longer
  mix; `make devel_tests` and `src/tools/devel_tests.py` run the unit
  test programs under `-fcheck=all` and the FP traps (32 of 36 cases;
  test_eos and test_structure's three decks skipped as M92 and O4;
  since round 1B test_eos runs too: M92 is fixed and M305 capped the
  overflow behind it), and
  a CI job does the same. `make check` runs every checker and the
  generators' `--check`.
- **The README standard** is a checklist in docs/GUIDELINES.md.
- **bug_sweep §14** (`r0-sweep`): the reports' 79 new defects, M196-M274,
  each checked in the code and against the F77; O19 widened, M170
  corrected; M275 and M276 (a test callback past its arrays, and the
  tools failing under `python3 -I`) found and fixed by the tools.

**Verified** at the merge (40b89712): the 56 decks ALL IDENTICAL against
the new baseline, 35 pins OK; `make check`; the CI pytest list, 91
passed and 2 skipped in both modes (after rebuilding the extra-energy
example, whose binary in the main checkout dated from 10-28); the devel
run, 0 failures.

#### Learned

- Nothing a round depends on may live only in /private/tmp: the work
  directory is now outside it, and the harness and its decks are in the
  tree.
- The old harness had run every deck with the shell's YREC_INPUT and
  YREC_START, pointing at the main checkout, so a worktree's own input
  tables were never the ones tested.
- A devel build finds what release runs hide: a test callback that read
  and wrote past its arrays on every run (M275).

### Round 1: kap, atm, convection, element_diffusion and eos to the standard (yrec-next, 2026-11-10)

The seventh evaluation's plan (`audit/module-evaluation-7-2026-11-10/PLAN.md`)
takes eos, kap, atm, convection, element_diffusion and core past 8.
Round 1 took the first five to the standard round 0 wrote down (the
README checklist in docs/GUIDELINES.md, the style ratchet, kernels that
print nothing, ok/FAIL checks each caught by a mutation), one agent per
package, each in its own worktree from round 0's tree (916ee23a). Every
commit had to be byte-identical: no deck output, pinned log or unit-test
pin could change. A fix that changes results, and any message whose
text would change, was not made but put on the package's B list with
what it is expected to move. The five branches were merged in turn:
convection (d942e2f3), element_diffusion (50958b1c), kap (42abf994),
atm (7c259740) and eos (2c9a6ec4). Only check_boundaries.py, where each
package adds its own entries, and the generated deps.mk conflicted.

**What was done.**
- **kap** (r1-kap, 9 commits): kap_messages; the settings checked at
  kap_init; every table open and read checked; the Alexander 2006 cache
  fixed; the tables in typed sets passed as arguments, private to
  kap_lib and restarted at each kap_init; the families behind
  `kap_source` descriptors in one precedence list (`opacity_families`),
  and kap_eval as named steps over opacity_blending's formulas; each
  family's reader apart from its lookup (the lookups in
  STAR_BLIND_FILES). Fixed: M104, M170, M219, M220, M223-M226,
  M228-M230, L10's remaining gap, and kap's parts of M236, M238 and
  M240; M227's and M237's texts in kap.
- **atm** (r1-atm, 11 commits): the lookups are star-blind kernels that
  take their table and return their result (kurucz_atmosphere,
  allard_atmosphere), and their readers are separate files; atm_lib
  keeps the run's tables privately and reports through atm_messages
  (every message, its text unchanged); atm/atm_choices.f90 says what
  each `atm_choice` is, and core's envelope kernel and surface boundary
  and io's banner ask it. Fixed: M221, M231, M232, M234, M239 and atm's
  parts of M236, M238 and M240; M233 documented; for O19, the tau = 100
  check moved to atm/retired/ and the tables a run read recorded.
- **convection** (r1-convection, 9 commits): convection_messages (text
  unchanged); one zone scan and one merge, M248's limit an error;
  semiconvection's EOS-opacity-gradient triplet one procedure;
  overshoot.f90 owning H_P and the envelope overshoot depth, which
  core's step_driver and rotation now call (the copies that differ are
  on the B list); compute_temperature_gradients as named steps, with
  the equations in its header. Fixed: M248, M255, and convection's
  halves of M256 and M257.
- **element_diffusion** (r1-element_diffusion, 9 commits):
  `diffuse_helium` dropped (M251), microdiff's implicit step solved
  once (M253), the light-element rows from species_table (M252); the
  settling sub-step policy moved into the domain
  (`plan_settling_substeps`, which core's composition_step and
  rotation's burn_and_settle call); one region finder, Coulomb
  logarithm, grid builder and unit set, and element_diffusion_messages;
  one map back for both pipelines, and the original settling routines
  in the standard's style (still selectable: retiring them is a
  decision on the B list). Its parts of M256, M257 and M258 done; M250
  documented.
- **eos** (r1-eos, 21 commits): the table-source descriptor
  (eos_table_source and eos_source_list: SCV, OPAL and MHD one entry
  each, which blend_eos, eos_get and eos_init loop over); OPAL 1995 on
  the shared OPAL code (opal95_eos.f90 deleted; its reads past the
  table kept by an explicit emulation until M94's measured fix, made in
  round 1B, e6a317cf); the
  readers apart from the kernels (no NO_IO_ALLOWANCE entries left); the
  test's entries in eos_test_entries, eos_mix protected. Fixed: M87,
  M93, M105-M107, M136, M137, M144, M207-M211, and the texts of M122,
  M123, M148, M156 and M157 (all but its MHD question).
- **In every package:** one messages module holding every text; the
  style ratchet's counts at 0 in every directory but for the table
  readers' I/O statements (kap's seven readers and its table-file
  helper, atm's two readers, eos's four); a test program with ok/FAIL
  checks of behaviour, each caught by a mutation in the package's
  manifest; and a README to the checklist (flow, conventions, the
  checks, a dated coverage figure, recipes traced on a throwaway
  branch). bug_sweep registers the round: 42 older items fixed (28 of
  them section 14's), and section 15's 21 new ones, M277-M297, of which
  three were fixed in the round.

**Verified.** Each agent on its final tree: `compare_decks --set all`,
RESULT: ALL IDENTICAL on the 56 decks with pins 35 OK (also after each
phase, and `--set quick` after every commit touching Fortran); `make
check`; its pytest files, plain and with YREC_TEST_TOLERANT=1; the
devel build's unit tests, 0 failed (test_eos still skipped at M92, and
test_structure's three O4 decks); and its mutations and coverage:

| package | ok/FAIL checks | mutations caught | coverage (2026-11-10) |
|---|---|---|---|
| kap | 34 | 36 of 36 | 79.4% of 2175 lines |
| atm | 36 | 38 of 38 | 95.8% of 708 lines |
| convection | 43 | 43 of 43 | 97.8% of 465 lines |
| element_diffusion | 21 | 21 of 21 | 97.1% of 829 lines |
| eos | 62 | 67 of 67 | 88.5% of 3045 lines |

Where no compared deck reaches a path, the agents ran more: convection
the two UpperMS semiconvection samples, old binary against new;
element_diffusion a scratch probe of both pipelines
(settling_num_iterations 0 to 10, tolerance 0); kap 30 error scenarios
and test_kap's output against 916ee23a; atm a deck with atm_choice 3, 4
and 5 and the low-mass Kurucz and Allard decks; eos test_eos's run log
at every commit. Each matched the round-0 tree wherever no fix was
meant to change it.

Merged-tree verification, at 2c9a6ec4 (all five merges). The commits after
it change only the style table, two text references and docs.
- Builds: yrec, the test programs, other_energy, libyrec and the library
  link all build.
- `make check` is OK.
- `compare_decks --set all`: RESULT ALL IDENTICAL, with 35 pins OK.
- CI's pytest list gives 92 passed and 1 skipped (HDF5) in both exact and
  tolerant modes.
- `mutate.py` catches every mutation: convection 43, element_diffusion 21,
  kap 36, atm 38, eos 67, math 17 and numerics 71 (293 of 293).
- The devel build gives 32 ok, 4 known skips and 0 failed.
- `check_style.py --update` lowered 75 rows (790a56ed).

#### Learned

- A defect recorded as latent from reading the code can be wrong in
  both directions. M241 is not latent: the shipped UpperMS sample
  `Sample_m9p0feh+0p0GS98_yaleeos_sc_TAMS` stops in model 110 at the
  round-0 tree, on stale zone bounds that semiconvection takes for a
  core. M247's fix, expected to be byte-identical, moved a pinned solar
  deck from model 250 on (1e-5 dex in log L and log Teff), so its
  commit was dropped before the merge and the fix went to the B list.
  Only the full set, and decks beyond it, tell.
- The 56-deck set does not reach every path. No compared deck runs
  semiconvection, a table's switch to gray, Castelli/Kurucz or OPAL
  1995, so the agents added scratch decks and probes; and two shipped
  low-mass decks outside the set already stop at the round-0 tree
  (M294).
- An API outage stopped all five agents mid-round. Each was resumed
  from its progress note (notes/<PKG>_PROGRESS.md in the work
  directory: the plan, the commits made, the next step) and finished
  its plan. A note a fresh agent can resume from belongs to every
  round's setup.
- The style counts reached 0 in every package directory but for the
  readers' I/O, where the standard wants it: the I/O statements left
  now mark the table readers.
- The checkers have scope gaps of their own: check_boundaries' flat
  name map took atm's new internal procedure for a cross-domain call
  into eos (M295), and its scratch-module check took a `use, intrinsic
  ::` line for a module variable (M296). Both were worked around in the
  packages, not fixed in the tool.

#### Next

- The B lists, one per package in bug_sweep numbers, wait for the
  owner's approval. Then each item is its own measured commit, with its
  pins reseeded, one package at a time (PLAN.md section 7). The texts
  the round left for that phase go with them: the control descriptions
  in io/controls_buffer.f90 that M227, M237, M239, M250, M253 and M258
  name, and each package's message rewording, one re-pin commit per
  package.
- Round 2 is core, with core's B list.
- docs/TARGET_ARCHITECTURE.md's table of F77 routines still gives the
  homes of eos's and kap's routines before the round (its atm rows are
  corrected).

### Round 1B: measured fixes in kap, atm, convection and eos (yrec-next, 2026-11-11/12)

Round 1 left each package a B list
(`audit/module-evaluation-7-2026-11-10/B_LISTS.md`): the fixes that
change results or pinned text, each with what it should move, for the
owner's approval (PLAN.md section 7). The owner answered on 2026-11-11:
"agreed on all except don't do anything to element_diffusion". So
kap's, atm's, convection's and eos's lists went ahead as written, with
their recommendations. kap's item 8 (M278), which had no recommendation,
was to be researched and brought back before any code changed;
convection's item 5 (M96) waits for core's M85 in round 2; the control
descriptions went with their packages. element_diffusion got no B work:
its list, its controls' descriptions and its open bug_sweep entries
stay as they were.

**How it was done.**
- **Serial, one package at a time**, so that each reseed started from a
  known base: kap (b1-kap, from c52dcf23), then atm (b1-atm, from the
  kap merge), convection (b1-convection, from the atm merge) and eos
  (b1-eos, from the convection merge).
- **Each agent had its own measuring area** (`bwork_<package>` in the
  work directory: a copy of the deck baseline and the 35 pins) and its
  own scratch. It ran the untouched tree against the area first (ALL
  IDENTICAL, 35 pins OK). Then each item was its own commit: the
  56-deck set compared with the previous fix's snapshot, what moved
  written in the commit message and the bug_sweep entry (decks, pins,
  model counts, final log L and log Teff, the largest change per
  column), and the moved decks snapshot and their pins re-pinned before
  the next item. A fix that moved nothing had its compare double as the
  check of the previous reseed. The messages went in one re-pin commit
  per package, text only.
- **The integrator reproduced each package's outputs in the main tree**
  before the merge counted: the merged tree's 56 decks compared with a
  copy of the agent's final outputs and pins (`bverify_<package>`: ALL
  IDENTICAL, 35 pins OK), the old baseline and
  pins backed up (the work directory's `backups/pre_b1kap`,
  `pre_b1atm`, `pre_b1convection`, `pre_b1eos`), the new ones installed in
  `.compare_decks/base` and the `standard/` pins, and the MESA baseline
  (`test_mesa_baselines`) reseeded where it moved and compared with the
  agent's reseed. Each merge is `--no-ff`; nothing is pushed.

**What was done.** Each commit, with its fix and its measured change
(the commit messages and the bug_sweep entries give the full numbers):
- **kap** (8 commits, merged in d66dd005):
  - 0025d96f O18: the opacity ramp returns the blend's own derivatives;
    the Jacobian only: 13 decks and 9 pins, |dlog L| <= 4.3e-9.
  - c797b801 M222: the conductive opacity below log rho = -6 takes the
    mixture's sign and extrapolates toward the point; kappa_c in the
    photosphere 10^19.5 -> 10^8 cm^2/g, kappa by 1e-9 to 1e-7: 48 decks
    and 17 pins, 21 at round-off (|dlog L| <= 1.4e-10), 27
    path-sensitive by up to 1.6e-4, as a control moves them.
  - 2fec5fed KA-14: log10(16 sigma/3) computed from sigma, kappa_c
    +4.8e-5: all 56 decks and 22 pins, |dlog L| <= 1.5e-8 (ZAHB 1.4e-7,
    the 3 Msun deck 1.2e-6), the path-sensitive decks up to 1.9e-4.
  - 758819a0 M277: OPAL95's high-R density shift searches the fixed-Z
    table it tests; byte-identical, as the shipped tables predict.
  - 0f6f4978 M237: the banner says "pure C and O"; that line in all 56
    logs and 35 pins.
  - 1220787b KA-9: the messages reworded, every error through
    kap_report to the terminal and the run log, the lookups returning a
    reason; no deck or pin moves, test_kap's lines re-pinned.
  - c92127bd M237, M227: the descriptions of use_pure_z_table and
    laol_z_tolerance (the generated defaults files).
  - c162117f KA-14: test_structure's three pins, moved at round-off.
- **atm** (7 commits, merged in c5dd0ab3):
  - 67cd7815 M283: atm_init starts from a clean state; byte-identical.
  - aae0218b M235: a successful Allard lookup writes nothing;
    Test_solarGS98_allard's log loses 1,920 of its 7,383 lines.
  - f037c9bd M233: the Allard extension's headers say four widths below
    and one above, the code kept; comments only.
  - 1f2b14fb O19: the reader's tau = 100 check runs; accretion asks the
    Allard tables only when they are loaded, else the last envelope
    integration's photosphere; cm_accretion's log loses 72 of its 96
    lines, its model byte-identical.
  - c9e6ec4e The gray T-tau constant (1/4) log10(3/4), computed, for
    the F77's -0.031235: 53 decks and 31 pins; the fix's own effect on
    27 decks |dlog L| <= 1.3e-6, |dlog Teff| <= 3.1e-7; the other 26 are
    path-sensitive and move as a 3e-9 dex control moves them.
  - 12210cb9 the messages reworded, to the terminal (standard output)
    and the run log; one line of the Allard deck's log; test_atm
    re-pinned.
  - 4499f60a M239: atm_table_file's description says Kurucz
    (atm_choice 3).
- **convection** (8 commits, merged in 6fcc96cb):
  - a21950d9 M249: the overshoot region below the envelope is none
    without zones, and only the surface zone's; byte-identical.
  - f80adb7b M285: the overshoot merge is the union of the two regions.
    Not latent: ZAHB_m1p0feh+0p0_TAHB (no pin) reaches it in 234 of its
    330 merges; 1517 -> 1917 models, core helium burning 9.8% longer.
  - 5a370511 M241: semiconvection at the convective core only, and
    nothing without a mixed region; byte-identical on the set; the
    shipped 9 Msun TAMS sample, which exited 1 at model 110, runs.
  - e6f70a34 M242: the starspot Jacobian takes the spotted gradient and
    dln S/dln T; byte-identical on the set; the spot25 decks move less
    than a 0.1% Jacobian control moves them.
  - 4c1c730a CD-14 and O10's gate: one H_P and one envelope overshoot
    extent, convection_lib's, for core's Li/Be burn and rotation's
    sub-steps; evolve_step returns on burn_light_elements' ierr (M302);
    byte-identical.
  - 86b54640 O10: the overshoot edge's zone width from one model;
    byte-identical; on a 4.57 Gyr copy of cm_env_overshoot surface Li7
    +5.5%.
  - 4cf4e0ac CD-14: the rezone's overshoot base is the envelope
    overshoot extent in radius; ZAHB 1917 -> 1865 models (a mesh
    control keeps 1917).
  - 76a19fc7 M254, CD-11: the messages reworded, formats that hold
    their values; 28 logs, message lines only; the 12 testsuite pins.
- **eos** (12 commits, merged in 1395075b):
  - 4b9aecff M292: an X-interpolated OPAL value beyond 1e20 either way
    is an error; byte-identical.
  - 03be24fe M291: readcoeos refuses a table whose X blocks are off the
    first block's grid; byte-identical.
  - 95126040 M206: SCV's downward T smoothing only where the row below
    holds the shifted cell's columns; byte-identical (lookups in the
    band move by up to 2.2e-3 dex).
  - e6a317cf M94: OPAL 1995's stencils clamped to its table;
    byte-identical; test_eos's 1995 line moves 2.4e-6 dex.
  - 346e1af2 M92: SCV's general path takes the mixing entropy at the
    zone's X; Test_m0030_feh0_noGS_ZAMS log L +2.2e-8.
  - 46bcab10 M290: a new record starts the fully ionized iteration from
    the ideal gas's density; byte-identical.
  - 1bd927eb M305: the fully ionized iteration's second-order term
    capped at 10^300; byte-identical; test_eos passes under the devel
    flags, so its known failure is gone.
  - b8c4b8cf M128: SCV's H+ fraction counts an H2 molecule as two
    nuclei: 55 decks and 21 pins, |dlog L| <= 2.4e-7 outside the
    path-sensitive decks, which move as a 1e-10 control moves them.
  - a0039581 M88: SCV's table edges a weighted ramp into the Saha
    result: 31 decks and 13 pins, |dlog L| <= 1.0e-7 outside the
    path-sensitive decks.
  - 15b8b199 M129: one 1/mu_ion rule on every path; the structure
    byte-identical, mu_e_inv by up to 5.9e-5 in a settling run.
  - e5a03a6f the messages reworded, lines of 400 characters (M306);
    only the Saha lines of two decks move (one pin); test_eos and
    test_convection re-pinned; M293's counts.
  - b8ecbef3 test_eos's M206 check compares SCV's lookup itself (M88's
    ramp had made it vacuous); test only.
- **bug_sweep:** each entry closed in its fix's commit; the agents'
  new finds registered as section 16, M298-M308 (M302, M305 and M306
  fixed in the round), and their finds about older items in those
  entries (M86, M241, M278, M285, M293, M295). Section 1: 377 items,
  257 fixed and 120 open.
- **Mutations**, all caught at the end: kap 40, atm 45, convection 49,
  eos 81.

**Measuring against the path-sensitive decks.** Some decks of the
56-deck set turn any perturbation into a change far larger than a fix's
own, so a fix that is not byte-identical there is measured with a
control.
- **Which decks.** The 12 testsuite solar decks, the 14 `rv_` decks
  other than rv_basic and o24_rescale_rotating turn a 1e-9 change in
  the envelope into 1e-6 to 1e-4 in the final log L, with one model and
  1-3 zones more or fewer: their paths part at a discrete event (a
  convective boundary's edge zone one shell off), after which rezoning
  and timesteps differ. o24_rescale_rotating moves by up to 2e-3: its
  card 2 reaches its 1e8 yr stop one model sooner or later, and card
  4's five models start from another timestep. rv_sbm2's model count
  swings by about 20 (902, 903, 916, 910 and 923 models in five runs
  that differ by 1e-10 relative in one quantity). ZAHB_m1p0feh+0p0_TAHB gains or loses one
  model at its stop under a 3e-9 dex change (+5.7e-4 in final log L),
  and reacts far more to its mixed core: M285 added 400 models and the
  rezone base took away 52, while a 5e-5 change of one zoning tolerance
  kept its 1917 models and log L within 2e-6.
- **The control.** The old code with a perturbation of the fix's size
  in the same quantity and nothing else: kappa x (1 - 3e-9) below log
  rho = -6 for M222; the old gray constant moved by 3e-9 dex (1/100 of
  the fix); SCV's old H+ fraction x (1 +- 1e-10) for M128; dln
  Delta/dln T x 1.001 for M242; the zoning tolerance tol_dp_czbase_max x
  1.00005 for the rezone base. If the control moves the decks by the
  same order, the size is the decks' sensitivity, not the fix's effect,
  which is read from the other decks; a deck the control leaves alone
  (as ZAHB's mesh control) shows the fix's own effect.
- **How.** A control tree is a `git archive` of the commit with links to
  input/ and startmodels/ and the perturbation, compared against the
  agent's base under its own label (scratch_b_atm/ctl_tree shows it);
  its logs differ from the base in the version line alone, which
  compare_decks does not yet set aside outside git (M301). A sparse
  `git clone --shared` builds on its own, so two compares can run at
  once (eos's hand-back).

**Verified.** Each merge was checked by the integrator in the main tree
(the work directory's `notes/b1<package>_verify.log`):
- kap, at d66dd005: the agent's outputs reproduced and installed; yrec,
  the tests, other_energy, lib, libs and
  yrec_libs build; `make check`; `compare_decks --set all`, RESULT ALL
  IDENTICAL with 35 pins OK against the installed outputs; CI's pytest
  list 92 passed and 1 skipped, exact and tolerant; `mutate.py kap` 0
  survived; the devel build 0 failed; the MESA baseline reseeded (2
  skipped), then 2 passed, equal to the agent's.
- atm, at c5dd0ab3: the agent's outputs reproduced (ALL IDENTICAL, 35
  pins OK against the copy), the old ones backed up, the new
  installed; then the same checks: ALL IDENTICAL with 35 pins OK,
  pytest 92 passed and 1 skipped in both modes, `mutate.py atm` 0
  survived, devel 0 failed, the MESA baseline reseeded and 2 passed,
  equal to the agent's.
- convection, at 6fcc96cb: the same sequence with the same results
  (`mutate.py convection` 0 survived).
- eos, at 1395075b: the same sequence with the same results
  (`mutate.py eos` 0 survived; the devel run 0 failed, test_eos
  included now that M305 is fixed).

#### Learned

- Most decks show a fix's own effect; a family of path-sensitive ones
  shows only the decks' sensitivity, which a control run tells apart.
  Without the control, M128 would read as rv_sbm2 gaining 21 models.
- "Latent" from reading the code was wrong again: M285, which round 1
  thought no deck reached, lengthens a ZAHB deck's core helium burning
  by about 10%, hidden until then by M254's `***` indices.
- A configuration-matrix deck can pin none of its configuration:
  cm_env_overshoot is fully convective for its 12 models (M303), as
  cm_semiconvection was (M255); the paths it is named for ran only on a
  longer scratch copy.
- A unit test can carry a setup gap (test_convection's EOS without a
  mixture, M308), and a later fix can make an earlier check vacuous
  (M206's after M88's ramp): the mutation manifest is rerun after every
  item, not only at the end. CI's pytest list (test_structure's
  finite-difference pins) belongs to every measured commit's checks.
- gfortran 15.2 cannot take math_lib's log10 in a parameter's
  initializer under crmath, and passed an array constructor with a
  garbage character length (bug_sweep section 16's notes).
- The same cause can sit behind defects in three packages: the starting
  model's envelope refit before update_surface_mixture (M86) gives every
  Saha non-convergence of the set (M293) and, in a unit test, the same
  failures (M308).

#### Next

- **The owner's decisions:**
  - M278, the conductive mixing rule: B (recommended), A, or leave it.
    The ZAHB numbers of the trial were taken before M285's fix and the
    rezone base, and are to be measured again on today's base (1865
    models).
  - M285: keep the union, which lengthens the horizontal-branch decks'
    core helium burning by about 10%?
  - M293, the Saha non-convergence: a warning or an error, now that the
    counts are known (2 of 56 decks, all in the refit, M86).
- **Round 2's items that came out of 1B**, with core's B list:
  - the starting model's refit order (M86): the star's envelope mixture
    installed before rescale_and_refit_envelope, a measured change for
    the three decks that refit, which should end M293's 2,217
    non-convergences;
  - cm_env_overshoot's starting model (M303): one with a radiative core,
    a re-pin;
  - M96 with M85 (convection's item 5).
- **The push**: yrec-next holds rounds 0, 1 and 1B unpushed; a push
  waits for the owner's word.
- The smaller open finds (M298-M301, M304, M307, M308) are on no list.

### Round 2 (core): the star layer to the standard (yrec-next, 2026-11-12/13)

The plan's round 2 (`audit/module-evaluation-7-2026-11-10/PLAN.md`
section 6) takes core, the star layer, to the standard round 1's
packages reached, after round 1's merges, because atm's and
convection's changes reach core's call sites. core's report
(`core.md`) scored it 6.7; its findings 1-12 are the plan's C-1 to
C-12 and bug_sweep's M268-M274. As in round 1 every commit had to be
byte-identical, and what would change results or message text went on
a B list instead.

**How it was done.**
- **The groundwork** (8c1822ad): `core/core_messages.f90`, the one module
  core's messages go through, added before the agents started so that
  neither created it: `core_report` (terminal and run log),
  `core_terminal`, `core_log`, and `core_stdout` and
  `core_stdout_and_log` for what core's `write(*)` meant (standard output
  before io assigns its units). The caller formats into an array of
  lines; the routes keep the text and the destinations unchanged.
- **Two agents in parallel on disjoint directories**, each in its own
  worktree from 8c1822ad with its own measuring area (a copy of the deck
  baseline and the 35 pins): agent E took envelope/, structure/ and
  step/, agent M model/, run/ and diagnostics/. Each ran its untouched
  tree first, `compare_decks --set all` after every item that touched
  Fortran, and its tests, mutations, devel build and CI's pytest list at
  the end. A signature change in one agent's directories carried its call
  statements in the other's files, and only those; each hand-back lists
  them. Each measured its B list in scratch: agent M one sparse clone per
  fix with `--set all`, agent E its two cheap trials on the decks they
  reach.
- **The merges**: E in d7b05934, with 64ba1bc9 (devel_tests runs E's
  three new programs) and aadd59aa (E's fix of a test under trapping
  builds); M in 08181d11, whose conflicts with E's were the two blocks'
  public lines in core_messages, the Makefile's test lists, the star
  contracts (rewritten by `check_star_contracts --fix`),
  `append_envelope_points`' and `reached_end_age`'s calls, and state's
  member writer lists; then 8d7feee2, the leftovers both merges showed
  (below) and the style counts lowered.
- **The closing agent** (r2-docs, from 8d7feee2): the turnover time's
  refresh into the step, core/README.md, core's B list, and the records.

**What was done.**
- **core E** (r2-core-e, 13 commits): C-2, `henyey_iterate` sets its
  divergence flag on every path, and C-7, `evolve_step`'s vestigial save
  removed (846f34d8); envelope/, structure/ and step/ write through
  core_messages, and the envelope kernel returns events that `atm_get`
  reports, the integrands' dead prints gone (a5b4a03b); henyey_elimination,
  envelope_integration and its kernel private by default (b26051f2);
  `henyey_eliminate`/`henyey_solve` star-free kernels with a zero-pivot
  ierr, tested against a dense solve (test_henyey_elimination), and the
  envelope kernel tested against RK4 and its error contracts
  (test_envelope_integration), with mutation manifests for E's six tests
  (72beba4f); C-8, the drivers read the star's members themselves
  (d37d7499); `henyey_iterate`'s steps take explicit arguments (3d606983);
  the timestep limits are star-blind kernels behind a settings record,
  tested by test_timestep_limits (136d1a74); the F77 shapes converted in
  the three directories, commented-out code in retired/, named values
  (e9451567, 08e90df4, ec561a74); the species counts by state's names
  (c041710e); two stale paths (ff4d0dcb); a test's retried start within
  the tables (42b4ad69); and after the merge the step-underflow case
  under trapping builds (72153f63).
- **core M** (r2-core-m, 9 commits): C-1, the star calibration's last
  card and its verdict, and C-4, the C entry's path limit and the units
  it closes, with test_run_contracts (350c9186); model/, run/ and
  diagnostics/ write through core_messages, text and destinations
  unchanged, list-directed lines through `*_values` routes that keep
  their trailing blanks (1c679141); C-8 in the three directories,
  `locate_shell_boundaries` over a new star-free kernel,
  `find_shell_boundaries` (08da8edf); `rezone`'s and
  `read_starting_model`'s steps are module procedures with explicit
  arguments and state records, and each mesh criterion is a step
  (6983b71f); the F77 shapes converted, named thresholds and card kinds,
  history headers as Sources, the theta block to retired/ (8a9e3805,
  0c7f4a51, 6de1b9c7); the species slots and counts by name (dc4b3991);
  test_model_kernels and test_regrid's manifest (80d07e6c).
- **The leftovers** (8d7feee2): `run_driver`'s `disable_structure_dt_limits`
  and the read outputs `step_driver` and `test_structure` no longer used
  (C-8), `evolve_step_reset_pending` and its arming (C-7); devel_tests
  runs test_model_kernels and test_run_contracts, the latter a known
  failure until O4 is fixed; style_counts.tsv lowered (core's six
  directories at 0 but for the file handling in model/ and run/).
- **The closing commits** (r2-docs): the turnover time's refresh moved
  from `compute_observables` into the step (e7551d23), right after it,
  where it keeps every member's writes in their order, so that the
  diagnostics feed no physics; core/README.md to the standard, both
  agents' text merged and checked against the code; core's B list
  (`B_LIST_CORE.md`); bug_sweep (M268, M269, M271 and M272 fixed, each B
  item's measurement, section 17's M309-M314); this section;
  TARGET_ARCHITECTURE's Phase 2 status and its eos and kap rows; and a
  last Kind A commit for M314 and M274's last two comments
  (begin_kind_card's unused local, the headers of yrec_reset and
  check_stop_conditions, test_reentry.py's docstring), after which
  bug_sweep holds 383 items, 264 fixed and 119 open.

**Verified.**
- Each agent: `compare_decks --set all` RESULT ALL IDENTICAL with 35
  pins after each Fortran item and on its final tree; agent E also
  compared every deck's standard output with the previous run's (56
  decks, identical) and checked C-7 with a poison build (every
  `evolve_step` local NaN, -999999 or `.true.` at each entry: identical).
  `make check` passed on both branches.
- CI's pytest list, plain and with `YREC_TEST_TOLERANT=1`: E 93 passed
  and 2 skipped plain (one failure of test_element_diffusion's byte
  comparison, once, which passed in the tolerant run and four reruns;
  nothing on the branch touches element_diffusion), 94 passed tolerant;
  M 93 passed and 2 skipped in both modes; test_mesa_baselines 2 passed
  (E).
- Mutations: E's six programs 114 of 114 caught, M's three 45 of 45.
- Devel builds: `devel_tests.py` 0 cases failed on each branch, with O4's
  known failures (test_structure's three cases, test_run_contracts).
- The closing agent: the untouched merged tree `--set quick` ALL
  IDENTICAL (17 pins); `--set all` on e7551d23, whose Fortran is the
  final tree's, ALL IDENTICAL with 35 pins (twice, before and after its
  last comment edits); `make check`; CI's pytest list 97
  passed and 1 skipped (test_mesa_output's HDF5 case), plain and with
  `YREC_TEST_TOLERANT=1`; test_mesa_baselines 2 passed; `mutate.py core`
  159 of 159 caught (the nine manifests together, 2026-11-13).

**Measuring against the path-sensitive decks.** Two notes from the B
lists, after round 1B's:
- **The first visible change.** On a path-sensitive deck (the 12
  testsuite solar decks, the `rv_` decks, o24_rescale_rotating) agent M
  read a fix's own size from the first progress line of the run log
  (printed every 50 models) that differs from the base, not from the
  end state, which is the deck's amplification: O6's part B moves 18
  decks, but by 1e-9 where it first shows.
- **The family is wider, and not everything in it is noise.** The solar
  calibration (Test_solarcal_noGS_norot) is path-sensitive too: O6's
  part B moves its log L by 7e-6 and M31's broad form by 3e-6, where
  M85's own effect is 5e-11. And a path-sensitive deck's end state can
  be the fix's: M176's part B takes rv_iter1 and rv_nocore onto other
  paths (8e-3 in log L, first visible at model 200 at 1.6e-6 and
  3.2e-6), and M31's broad form shortens o24's steps (its age at its
  model stop -14%), real changes of the timestep control.

**Coverage, and its limits.** At e7551d23, under the seven argument-free core
test programs and 30 decks (the configuration matrix, the 12 pinned
testsuite solar decks, cm_accretion and o24_rescale_rotating), 75.5% of
core's 5865 executable lines run: step/ 88.4%, envelope/ 86.7%,
structure/ 84.3%, diagnostics/ 82.1%, model/ 65.3%, run/ 37.8%
(core/README.md section 5). Agent M's run with all 41 testsuite inlists
reached model/ 77.2% and diagnostics/ 88.5%: the horizontal-branch and
ZAMS decks run the rescales, the refits and the turnover walk's
multi-cell branch. `coverage.py` takes
argument-free test programs and single-inlist decks only, so
test_structure, test_run_contracts (which covers calibration's star half
and yrec_capi), test_reentry and the solar calibration decks (.nml1/.nml2
pairs) are outside it; cm_monte_carlo exits 1 in its run because the
deck's parameter file is not copied beside it (M313); energy_sources
runs under test_other_energy and test_structure's extra case, outside
the measure; no deck asks for the neutrino table.

#### Learned

- Two agents on disjoint directories of one package work when the
  groundwork comes first: with core_messages in place before they
  started, the merges conflicted only in lists and generated text.
- A signature change crosses the line between the two directories; the
  rule that its owner edits only the call statements in the other's
  files, and lists them, kept the merges mechanical, and each left
  unused locals behind in the other's files for the merge to remove.
- Where a move is byte-identical depends on what the moved code
  overwrites: the turnover refresh is identical after
  `compute_observables` and not before it, because the walk writes
  `envelope_radius_rsun` over `locate_surface_cz_base`'s value.
- A hand-back's claims are checked like the code: one of agent M's
  comment fixes had not happened, one of agent E's "not in the F77" was
  in it (M309), a recipe named a procedure that does not exist, and the
  coverage tool, not the deck, made cm_monte_carlo fail.
- test_element_diffusion's byte comparison failed twice in round 2, each
  time in the first full pytest run of a tree (agent E's branch, and
  MAIN after agent M's merge) while another agent was running decks, and
  passed in the tolerant run that followed. It did not recur in 260 runs
  of the program alone (with environments of varying size), 15 pytest
  runs of the file, three runs of the files before it in CI's order and
  two more full runs that saved any differing output. element_diffusion
  was not touched, the program has no timing, threads or randomness,
  and no root test rebuilds a binary. Open: if it recurs, keep the
  output (a pytest plugin that wraps conftest's compare_output) and
  diff it against the pin.

#### Next

- **The owner's decisions** on core's B list: M132 (an error, or the
  clean stop), M176 (A only, or also B), M31 (narrow or broad), M303 (the
  deck change); and round 1B's M278, M285 and M293.
- **Round 2B**, core's measured fixes, one item per commit, then the
  message re-pin commit (B_LIST_CORE.md).
- **What is left of core.md's list** (the hand-backs' section 9):
  - readability: the long hosts besides the four done
    (`compute_surface_boundary`, `rebuild_envelope`,
    `compute_henyey_coefficients`, `apply_mass_change`,
    `advance_composition`, `burn_light_elements`' callers) still share
    their host's locals, and `rezone`'s and `read_starting_model`'s step
    bodies keep their F77-era names and layout;
  - organization: `atm_get`'s `log10_star_mass`, which every caller
    passes as `s%log_total_mass`, could be read inside; the file
    handling left in run/ (the Monte-Carlo files, the units' closing)
    and model/ (the model file's rewind) belongs in io, and so does
    closing the run's `newunit` files after a C call (M312);
    turnover_timescale.f90, which writes physics state, sits in
    diagnostics/;
  - maintainability: the B items; test_structure's radiative-only
    partials have no mutation (mutate.py takes one argument list per
    program, and the manifest runs the Yale case); the rezone's mesh
    criteria have no unit test (they read the star; the recipe checks
    them through FLAG-POINTS and the pins); the deck-level tests
    (test_reentry, test_stop_conditions, test_monte_carlo, test_pyyrec)
    have no manifests;
  - extensibility: TARGET_ARCHITECTURE §4.5a's energy-source items (the
    built-in terms as entries, a warning for a source above the fitting
    point).
- **The eighth evaluation** (PLAN.md section 9), after 2B.
- **The push**: yrec-next holds rounds 0 to 2 unpushed; a push waits for
  the owner's word.

### Round 2B: core's measured fixes (yrec-next, 2026-11-13/14)

The owner approved core's B list
(`audit/module-evaluation-7-2026-11-10/B_LIST_CORE.md`) on 2026-11-13
with every recommendation as written: M132 an error, M176's part A
only, M31's narrow form, M303's deck change, and of round 1B's
questions M278's option B, M285's merged fix kept, and M293 an error
after M86. yrec-next was pushed through 9059d0b1 the same day.

**How it was done.**
- **Two agents, one after the other**, each in its own worktree with a
  measuring area (a copy of the deck baseline and the 35 pins), under
  one set of rules (the work directory's `notes/COMMON2B.md`). Each item
  was one commit: the fix, `compare_decks --set all` against the
  previous item's snapshot, every moved deck measured (files, model
  count, the largest change per column, the final log L, log Teff and
  age), the tests that moved re-pinned, the baseline reseeded and a
  plain compare ALL IDENTICAL again, and the item's bug_sweep entry
  closed in the same commit.
- **Path-sensitive decks** (the 12 testsuite solar decks, the `rv_`
  decks, o24_rescale_rotating, ZAHB_m1p0feh+0p0_TAHB, and
  Test_m0030_feh0_noGS_ZAMS, which M273 showed amplifies as they do)
  report the **first visible change**: the first progress line of the
  run log that differs, which is the fix's own size; their end states
  are the deck's amplification.
- **The integrator** merged each branch with `--no-ff`, reproduced the
  agent's final baseline and pins in MAIN (a compare against a copy of
  the agent's area, ALL IDENTICAL, 35 pins), backed up MAIN's baseline,
  pins and MESA baselines, installed the agent's, and ran the full
  checks (`scratch_integrator/integrate_b2.sh`).

**What was done.**
- **Part 1** (b2-core1, merged in 1592edca): byte-identical on the 56
  decks, O4 (23e3d0f1; devel_tests' four O4 known failures run clean,
  9bef8fb0), O5, O6's part A, M126 (a second core extension converges
  instead of a NaN), M31's narrow form (a four-card deck that died at
  card 4 runs to its stop), M191, M34, M115 (with io's checks), M112's
  core part, M132 (an error, exit 1) and M293 (eos: Saha
  non-convergence an error; after M86 none of the 275 shipped decks
  outside the set fails, from 41,128 failures in 35 decks before);
  changes of results, M85 with M96 (Test_solarcal_noGS_norot log L
  -5.4e-11), M86 (two logs lose their Saha lines, 2,212 and 5 to 0),
  M97 (cm_monte_carlo log L +1.809e-3, the deck's L☉), M190
  (Test_solarGS98_difrotmixper18p4d0p1 855 to 854 models, first visible
  change 4.3e-5 at model 2), M176's part A (Test_solarcal_noGS_norot
  log L -4.1e-10) and M303 (cm_env_overshoot runs 78 models with
  envelope overshoot); the owner's decisions recorded (73a9d6a7); and
  M315 (2de1d79e), a round-2 regression the M293 count found: round 2
  gave each envelope refit step its own loop index, so every deeper
  refit was refused, in 32 shipped decks outside the set. Five pins
  moved.
- **Part 2** (b2-core2, merged in 83b30640): bug_sweep section 18
  (e303cfc3); O7 (accretion mixes by shell mass with one M_cz; the
  accretion and mass-loss decks at 1e-11), O19's core side (the gray
  photosphere after a failed Allard lookup; byte-identical), O8
  (byte-identical), O9 (34 decks' final surface Li7 by up to -3.9e-3
  dex), O22 (the profile's N² is the pulse files'; no compared file
  holds it) and M270 (two logs); item 24, core's messages reworded and
  the routes folded to `core_report`, `core_terminal`, `core_log` and
  the `*_values` pair (38 decks' logs, 18 pins, nothing else); M273's
  part B, the year, its inverse and ln 10 from physical_constants (46
  decks, 27 pins, first visible change 6.6e-6..1.1e-5 at model 50); and
  M278's option B in kap's conductive opacity (every deck, 25 pins;
  the solar models log L -1.66e-5; ZAHB 1865 to 1726 models and its
  final age -2.64%, inside the 6% and 15% the owner was told would stop
  the commit; round 1B's trial on the older base had lengthened the run
  by 3.7%). 28 pins and the MESA baselines moved (solar log L -1.6e-5).

**Verification.** The integrator's checks (`scratch_integrator/integrate_b2.sh`,
logs `notes/b2core1_verify.log` and `notes/b2core2_verify.log`), the same
for each part: the agent's baseline and pins reproduced in MAIN (ALL
IDENTICAL, 35 pins); the builds; make check (207 star contracts after
part 1, 209 after part 2; the style ratchet at 330); a plain compare
ALL IDENTICAL after the install (5 pin files moved in part 1, 28 in
part 2); CI's 32 pytest files, 99 passed and 1 skipped, byte-exact and
tolerant; mutate.py on the packages each part touched (core, eos and
convection; core, kap and convection), nothing survived; devel_tests, 0
cases failed; the release rebuild; and the MESA baselines reseeded,
checked (2 passed) and identical to the agent's. After the CI failure
on 9059d0b1 (below), CI's two jobs were run from a local sparse clone:
97 passed and 1 skipped, and devel_tests 0 failed. On the push
(f0ed5045, CI run 43630095755) build-and-test and solar-regression
passed, and devel-tests stopped in test_run_contracts, which O4's fix
had brought back into the battery: M318, an integer mod by 0 that traps
on x86 only, fixed after the round.

**Learned.**
- A reworded statement in a file that a mutation manifest names breaks
  the manifest (`mutate.py` refuses it): run `mutate.py <pkg> --check`
  before committing a message change.
- An error that replaces a warning (M293) can fail a unit test that
  called the code with an unset input. Run CI's full pytest list after
  such an item, not only at the end.
- compare_decks' `--only` matches the deck file's name, and the four
  standard solar decks are `.nml1`: a snapshot regex must include them.
- A test that opens a new input file needs its line in both of CI's
  sparse-checkout lists (c690b498 added two Kurucz tables that test_atm
  had read since round 1).
- The local devel battery runs on macOS/arm64, where floating-point
  traps fire (as SIGILL) but an integer division by 0 gives 0 and
  traps nothing; on CI's x86 Linux it raises SIGFPE. A case taken out of
  devel_tests' known failures on a local run is confirmed only by CI's
  devel job (M318). gfortran's integer-divide-by-zero sanitizer does not
  instrument Fortran, so no local build can stand in for it.

**What is left.**
- Open by decision: O6's and M176's parts B (with a round that reseeds
  everything), O1 and O3 (the Jacobian), O20, and M146's remainder
  (with net's next round).
- Found in the round and open: M316 (two shipped decks stop at their
  first model, beta not positive), M317 (the solar starting models'
  total mass and the decks' solar mass differ by 5.0e-5), and three
  low-mass decks that stop within 50 models (on O3's record).
- M112's rest: core's list-directed run-log lines and the other
  packages' message modules still write the run log directly.
- **The eighth evaluation** (PLAN.md section 9).
- **The push**: yrec-next was pushed through 9059d0b1 on 2026-11-13
  and through f0ed5045 on 2026-11-14; M318's fix waits for the owner's
  word.

### The eighth evaluation (2026-11-17)

Six read-only reviews of yrec-next at 1179afbf (pushed), of the
packages rounds 0, 1, 1B, 2 and 2B worked on since the seventh
evaluation (823326a7): atm, convection and element_diffusion (one
review), eos, kap, and core in two halves (structure/, step/ and
envelope/; model/, run/, diagnostics/ and core's README). The reports,
the rubric and the summary are in
`audit/module-evaluation-8-2026-11-17/`.

**How it was scored.**
- Out of 10 against the seventh's bar (`RUBRIC.md`): 10 is at or above
  the standard rotation/ set with nothing material left, 9 only minor
  items left, 8 a few real gaps, 7 several, below 7 structural problems;
  five criteria per package (readability, organization, maintainability,
  extensibility, docs) and their average. core is the mean of its six
  directories.
- The reviewers read only and ran nothing. They were told not to grade
  on the rounds' claims, and to check a sample of what this file says
  was done against the code.
- The seven packages not reviewed (setup, io, math, state, numerics,
  net, rotation) keep the seventh's scores.

| Package | Seventh (11-10) | Now | Now: readability / organization / maintainability / extensibility / docs |
|---|---|---|---|
| setup | 9.5 | 9.5 (not re-scored) | 10 / 9 / 9.5 / 9.5 / 9.5 |
| io | 9.3 | 9.3 (not re-scored) | 9.5 / 9 / 9.5 / 9.5 / 9 |
| math | 9.3 | 9.3 (not re-scored) | 10 / 10 / 8.5 / 10 / 8 |
| state | 9.1 | 9.1 (not re-scored) | 9.5 / 9 / 9 / 9 / 9 |
| atm | 6.3 | 8.6 | 9 / 8.5 / 8.5 / 8.5 / 8.5 |
| convection | 6.4 | 8.6 | 8.5 / 8.5 / 8.5 / 8.5 / 9 |
| numerics | 8.5 | 8.5 (not re-scored) | 9 / 9 / 7.5 / 9 / 8 |
| eos | 7.2 | 8.4 | 8 / 8.5 / 8.5 / 8.5 / 8.5 |
| net | 8.1 | 8.1 (not re-scored) | 9 / 8.5 / 8.5 / 7.5 / 7 |
| rotation | 8.0 | 8.0 (not re-scored) | 7.5 / 8 / 8 / 8.5 / 8 |
| kap | 6.2 | 7.9 | 7.5 / 8.5 / 7.5 / 8 / 8 |
| element_diffusion | 5.9 | 7.9 | 8 / 8 / 7 / 8 / 8.5 |
| core | 6.7 | 7.7 | 7.6 / 7.7 / 7.4 / 7.8 / 8.2 |

core by directory, seventh -> now: structure 7.7 -> 8.1, run 6.8 ->
8.0, step 7.0 -> 7.7, model 6.6 -> 7.6, diagnostics 7.0 -> 7.6, envelope
6.2 -> 7.4; its README and in-code documentation 6.5 -> 8.5.

**What the scores say.**
- atm, convection and eos are at the standard: none of their criteria
  is under 8.
- kap has the standard's structure (organization 8.5); its readability
  and maintainability, both 7.5, are held by the seven lookups under
  the facade, F77 routines in modern syntax, and by tests that check
  each family once.
- element_diffusion's maintainability is 7 because of its open defects,
  which are frozen by the owner's decision of 2026-11-11.
- core's structure/ and run/ are at the bar; step/, model/,
  diagnostics/ and envelope/ are under it: long hosts whose steps share
  their locals, drivers without a test of their own, and the defects
  below.

**What the rounds' claims looked like.** The samples held, in every
package, with three exceptions, all core's and all registered:
- core/README's "Each check of the nine programs with a manifest was
  confirmed to fail under a mutation" holds for five of the nine
  programs; test_triangle_fit has 15 mutations for 83 checks,
  test_mass_change 14 for 78, test_envelope_integration 32 for 35, and
  test_structure's radiative `qt` partials have none (M333);
- "so that the diagnostics feed no physics" (the round 2 section above):
  `renormalize_luminosity_breakdown`, inside `compute_observables`,
  rescales the luminosity channels that the next card's first
  `compute_timestep` reads (M333);
- item 24's message form: 27 of core's messages do not have it, and
  four events reach the terminal and not the run log (M332).

Smaller, of the same kind: five README coverage figures predate the
rounds that followed them, two recipes were traced before a commit
changed what they name, and bug_sweep listed M308 as open though
ebf4d507 had fixed it.

**The findings.** The six reports list 59 new findings. Because the
reviewers ran nothing, each was read again in the code at 1179afbf and
against the F77 at 6cd56739 before it was registered, four of them
also run on a scratch build; none was dropped, and where the check
corrected a report its entry says so
(`audit/module-evaluation-8-2026-11-17/FINDING_MAP.md`). docs/bug_sweep.md
section 19 has them as M319-M355, 37 entries, all open:
- **By package:** core 15 (M319-M333), eos 4 (M334-M337), kap 7
  (M338-M344), atm 3 (M345-M347), convection 4 (M348-M351),
  element_diffusion 4 (M352-M355).
- **By what they are:** 30 defects, one entry each, and 7 entries that
  group a package's stale or inexact text (core's messages among them).
  The style and structure points of the reports get no entry, by
  bug_sweep section 10's rule; the summary's work lists carry them.
- **By origin:** 23 are the F77's; 14 are 2026's, among them a
  goto-elimination regression of August in the turnover time that the
  first bug sweep recorded and nobody registered (M324), and two in the
  conductive mixture that M278's fix rewrote in round 2B (M340, M341).
- **By kind:** 23 are Kind A (no deck or pin moves when they are
  fixed), 10 are Kind B (M319, M320, M321, M323, M324, M325, M332,
  M341, M349, M353), and 4 have a part of each (M326, M327, M336,
  M350).
- **First among them:** M324 and M325 act in ordinary runs (the
  turnover time that the wind and the deuterium cap read); M338 and
  M339 give a wrong or refused opacity outside the shipped decks'
  families and compositions; M340 is a NaN with ierr 0; M345 an
  extrapolation with ierr 0; M327 an error that is reported and then
  ignored; M326 a NaN at a control's default.

bug_sweep now has 424 items, 290 fixed and 134 open.

**What is left.**
- **The follow-up rounds.** `SUMMARY.md`'s "What is left under 8" is
  their work list, one list per package or directory whose criteria are
  under 8, each item marked Kind A or B: kap (readability,
  maintainability); core's step/, envelope/, model/, diagnostics/ and
  run/; and element_diffusion, for if its freeze is lifted. The Kind A
  items are a round of byte-identical commits, as rounds 1 and 2 were;
  the Kind B items a measured round after them, as 1B and 2B were.
- **The owner's decisions.**
  - element_diffusion's freeze: M352-M355 join the frozen list (M33,
    M243-M247, M250, M257's 2.2, M287-M289, O21). M352 and M354 are
    guards that move no shipped deck.
  - Each Kind B finding is a measured change to approve or to leave:
    M319 (no accretion past the disk-locking age), M320 (no burning
    limit where the core edge's L is not positive), M321 (one test for
    leaving and re-entering the Allard tables), M323 (the dead
    accretion-entropy path retired), M324 (the turnover time's
    innermost-point branch as the F77 had it), M325 (the starting
    model's turnover time kept for the first step), M326's density
    shift, M327 (an envelope failure in the stitch stops the run, or is
    a warning), M332 (core's message texts re-pinned), M336 (one SCV
    interpolation, or the step stated), M341 with M299 (the conductive
    derivative), M349 (the merge as a union), M350 (semiconvection's
    first shell limited, or its exemption stated), and M353 with the
    original settling routines' retire-or-fix decision.
  - Two that are not Kind B but are choices: M342 (refuse a point off
    the Alexander tables, or say that they extrapolate) and the
    luminosity renormalization (into the step, or documented where it
    is; M333).
- **Unchanged:** O1, O3, O20, O6's and M176's parts B, M146's
  remainder, M316 and M317, and M112's rest stay as the round 2B
  section left them. rotation's, net's and numerics' lists are the
  seventh evaluation's.

### The convergence round: why the low-mass decks stopped (b2-conv, 2026-11-17)

The owner asked for the cause of the shipped decks that stop with a failed
solve (O3, M294) or at their first model (M316), and the fix. One agent,
under round 2B's rules (the work directory's `notes/COMMON2B.md`,
`notes/CONV_BRIEF.md`): a diagnosis first (`notes/CONV_DIAGNOSIS.md`), no
result-changing commit before it, then one measured commit per fix.

**The diagnosis.**
- The eight convergence decks (0.03 to 0.15 Msun, fully convective, OPAL
  2006 + SCV) failed because the blended equation of state was
  discontinuous along the model: the OPAL 2006 table's edge weight jumped
  at every inner corner of the table's ragged high-density edge (M356), and
  single points fell back to SCV where the OPAL density search gave up on
  a jump of the table's own pressure (M357). Both are the F77's.
- The Jacobian's known gaps (O1, O2) were not the cause: with every
  partial replaced by a finite difference of the residual the 0.03 Msun
  deck still stopped, and decks that run take the same number of Newton
  solves. Nor was the boundary fit's conditioning (L14's lead), and no
  retry with a shorter timestep is needed.
- M316's two decks: the Henyey iteration applies most of a correction of a
  dex. For the rescaled 3 Msun, Z = 0.04 deck a limit on the applied
  correction is enough; the 25 Msun deck's shipped starting model sits in
  a deuterium flash and is the cause there.

**Learned.**
- A Newton solve that cycles without a flag flipping or a refit is a
  residual that jumps: scan the microphysics along the failing iterate
  (ten points per shell interval) before suspecting the Jacobian. A
  finite-difference Jacobian "curing" a deck can be path luck: a
  difference taken across a jump is a huge slope that holds the shell
  back.
- A blend weight built as a product of one-dimensional ramps is not
  continuous on a staircase edge; a bilinear interpolant of node weights
  is.
- Keeping the old arithmetic where the old function was right kept 55 of
  56 decks byte-identical through both EOS fixes.

**What was done** (branch b2-conv, from 1179afbf).
- M356 (229ae4b1): the OPAL 2006 edge weight is the bilinear interpolant
  of node weights, the old product wherever that was continuous; one
  deck of the 56 moves (Test_m0030_feh0_noGS_ZAMS, first visible change
  9.6e-6).
- M357 (764dbc06): the OPAL density search goes on by bisection and
  takes the density of a jump in the table's pressure; the same deck, at
  1e-9. O3 and M294 closed: Test_m0040, m0050 and m0060_feh0_noGS_ZAMS,
  Test_m0p05feh+0p0GS98_allard_15Gyr, Test_m0p1feh+0p0GS98_allard_ZAMS and
  SamplelowerMS_m0p15feh+0p0GS98_kurucz_ZAMS run to their stops
  (`test_low_mass_decks.py`, in CI); Test_m0p03feh+0p0GS98_allard_15Gyr
  runs to 1.1 Gyr, where it leaves the Allard tables.
- M316, in part (338cb741): a limit on the Henyey correction, the control
  `solver_max_correction` (off by default; byte-identical on the 56
  decks); m3000gs98z040000_prems sets 0.1 and runs
  (`test_correction_limit.py`, in CI).
- M176's part B (fc32ebfc): the start-of-step deuterium rate set
  wherever the rate is; 49 decks, 17 pins, the configuration matrix at
  1e-11, the standard solar decks within 4.2e-7 in log L.
- O6's part B (7cc973e8): the rezone regrids that rate unconditionally;
  14 rotating decks' final deuterium at 1e-13, nothing else.
- Measured and not committed: O1's first gap (the convective gradient's
  L partial). It is right to 1e-8 against finite differences, buys no
  iterations, and moves Test_solar_GS_norot by 8.6e-5 in log L and the
  horizontal-branch deck by 17% in models: over the round's stop rules.
  The patch is kept in the work directory.

**What is left.**
- Open by measurement: O1 and O2 (a correct Jacobian entry against
  re-seeding every deck; numerical second derivatives cost 3.3 times the
  CPU for no iterations).
- For the authors: a stop that Test_m0p03feh+0p0GS98_allard_15Gyr can
  reach; the shipped massive starting models (m25000gs98z018804_Dbl's is
  in a deuterium flash) and what a model does at a super-Eddington
  atmosphere; whether `solver_max_correction` gets a default.

### After the validation tier and the convergence round: what is registered (2026-11-17)

The two rounds above found defects they did not fix: the validation
tier's V1 to V12 and the convergence round's D1 to D7. They are now in
`docs/bug_sweep.md`, section 21 (M358-M374, seventeen open items, with
one of the integrator's), each read in the code at 078df658 and against
the F77 before it was entered. bug_sweep stands at 443 items, 296 fixed
and 147 open. `docs/PHYSICS_VALIDATION.md`'s table and the tier's seven
expected failures carry the numbers.

**What the check changed.**
- V1 (M358) is not the corrections' tolerances. The standard solar
  deck's luminosity equation is open by 4.6e-4 of L because a model is
  accepted without a solve when its residuals are within
  `solver_tolerances(5,·)`, the F77's shortcut. Rows 1 to 4 a hundred
  times tighter give the same model; row 5 a thousand times tighter
  closes the equation to 6e-9 and moves log L at 4.568 Gyr by +1.42e-4
  dex (eight runs made for the registration). 1,021 of the 1,196
  shipped decks have that deck's (5,2); none of them was measured.
- V10 (M366) is 319 decks, not two. D1 (M368) is a density inversion:
  the blended density rises by 0.45 dex while the pressure falls by
  0.04. D6 (M371) is, by reading, M356's kind of jump in the 1995 and
  2001 tables' ramp. D7 (M373) is an untracked directory beside the
  Monte Carlo deck, not git. The tests' table roots (M374): no test
  reads `YREC_EXE`; four test files and two tools inherit `YREC_INPUT`
  and `YREC_START`.
- D4 is M316's open part and has no entry of its own.

**The new numbers, by kind.**
- Results would move (Kind B), a code fix: M359 (the fitting point
  written twice), M361 (N² positive in a convective core), M362
  (`delta_Pg` 6.1% and `delta_nu` 0.4% too large), M363 (the pulse
  files' centre), M369 and M370 (the OPAL 2006 interpolant's pressure
  jumps; its density search's silent exits), M371 (latent: no shipped
  deck uses those tables).
- No result moves (Kind A): M367 (four output descriptions), M373 and
  M374 (the tests).
- Decks and data: M366 (the fixed-Z table's Z), M372 (two 0.03 Msun
  decks' stops), M365 (which Opacity Project data `GS98.OP17` is).

**The owner's and the authors' decisions** (bug_sweep, "Decisions
needed").
- M358: tighten row 5 in the standard solar deck (its pin and the MESA
  baselines are reseeded and its calibration redone, since L/Lsun - 1
  becomes +2.3e-4; CI's solar job compares two runs of the deck and
  holds no number) or change the residual test (every deck moves).
- M364: recalibrate the rotating solar decks' `mixing_velocity_scale`
  (the testsuite's gives 2.086 dex of Li7 depletion for the paper's
  2.3).
- M360: what the atmosphere's nabla column is. M368: the equation of
  state beyond SCV's high-pressure edge. M365: the table's provenance.
- From the convergence round, as it left them: the Allard 0.03 Msun
  deck's stop and `Test_m0030_feh0_noGS_ZAMS`'s 50-model cap (M372),
  regenerating the shipped massive starting models (M316),
  `solver_max_correction`'s default, and O1 and O2.

**First.** M358's decision, because every pinned solar number carries
the shortcut's 1.4e-4 dex. Then M362 and M361 (small, one file each, an
expected failure waiting for each) and M359; M373 and M374 (Kind A) for
whoever runs the tests in a second worktree; then M363.

**The integration (2026-11-17).** The three branches were merged into
yrec-next with merge commits, in this order: the validation tier
(8c66ff29), the convergence round (078df658) and this registration
(8dba2fd6).
- The validation tier at 8c66ff29: the builds and `make check`; CI's
  pytest list, 133 passed, 2 skipped and 6 expected failures in both
  modes; the whole tier with GYRE, 64 passed, 1 skipped and 9 expected
  failures; and the contract test from a sparse clone made with
  build-and-test's file list, without the shell's `YREC_*` variables.
- The convergence round at 078df658: the main tree reproduced the
  round's outputs (56 decks ALL IDENTICAL, 35 pins OK against a copy of
  its measuring area) before its base and pins were installed (the old
  ones are the work directory's `backups/pre_b2conv`); then `make
  check`, the installed compare (ALL IDENTICAL, 35 pins OK), CI's
  pytest list of 35 files (141 passed, 2 skipped, 6 expected failures,
  both modes), mutate.py for core, eos and convection (none survived),
  the devel build and devel_tests.py (0 failed), a release rebuild, and
  the MESA baselines reseeded and equal to the round's.
- The validation tier again on the new baseline: 64 passed, 1 skipped,
  9 expected failures, as before the round. M176's part B moved the
  solar decks by at most 4e-7 in log L, inside every band.
- **The push**: yrec-next is pushed through 1179afbf; the eighth
  evaluation's merge and these three wait for the owner's word.

### Round 3: the packages under 8 (yrec-next, 2026-11-18)

The eighth evaluation left kap (7.9) and core (7.7: step 7.7, model 7.6,
diagnostics 7.6, envelope 7.4, run 8.0) under 8; its summary's section
"What is left under 8" was this round's work list, per package
(`audit/module-evaluation-8-2026-11-17/SUMMARY.md`). As in rounds 1 and
2 every commit had to be byte-identical on the 56 decks, the 35 pins and
the unit tests' pins; a defect fix that moved anything was measured,
reverted and put on its agent's B list, for a measured round that
follows.

**How it was done.**
- **Five agents in parallel**, each in its own worktree from yrec-next
  2ff65f9d with its own measuring area (a copy of the main tree's
  baseline and pins after the convergence round), under one rule file
  (the work directory's `notes/COMMON3.md`, which keeps COMMON2's Kind
  A, verification, standard, commit and limit sections): kap (src/kap/),
  core1 (core/step/ and core/run/), core2 (core/envelope/), core3
  (core/model/ and core/diagnostics/), and tests (the test harness, the
  validation tier's sources, output descriptions). Shared files were
  add-only (check_boundaries, the Makefile, ci.yml, deps.mk);
  core/README.md, docs/ and audit/ were the closing agent's, from exact
  text in each hand-back. New defects were reported, not numbered.
- **The machine.** Five agents shared it at a load average near 300, so
  a full compare took one to two and a half hours; the agents compared
  groups of commits together and, where they could not afford a compare
  per commit, checked a commit with unit tests, subset compares,
  binary-against-binary runs or (kap) a 330,000-lookup hex dump. **All
  five first agents stopped when their API credits ran out, at about
  01:30 (HST)**, before their hand-backs; each was resumed by a second
  agent from its progress note (`notes/R3_<TAG>_PROGRESS.md`) and the
  worktree, which re-ran the head's verification and wrote the
  hand-back. Nothing was lost: core1's, core3's and kap's work was all
  committed; core2's series sat in a scratch repository and was moved
  onto the branch with `git am` (tree identical); the tests agent's
  uncommitted edits were set aside as patches, checked and committed.
  From 2026-11-18 the Xcode license is not accepted on the machine, so
  git and make need `DEVELOPER_DIR=/Library/Developer/CommandLineTools`.
- **The merge** (2026-11-18, by the integrator): tests, kap, core1,
  core3, core2, in that order (ae99c0fc, 7385f1c3, a341dd11, 182e7887,
  2e21ef11), then 7ea92ace (devel_tests runs round 3's five new
  programs; the style ratchet lowered). The conflicts: a union in
  ci.yml, the Makefile and check_boundaries.py; deps.mk and
  state/README.md regenerated; run_driver.f90 took core1's indentation
  with core3's `initialize_turnover_timescale` call; core2's new
  `atm_get` argument list (no `log_total_mass`, print and save-boundary
  flags; the pressure limit after the composition) applied to core3's
  rewritten calls in stitched_model.f90 and starting_model.f90, and
  their dead flag locals dropped; four test binaries the first core3
  merge had picked up taken out and listed in .gitignore.
- **The closing agent** (r3-docs, from 7ea92ace): bug_sweep,
  core/README.md and io/README.md, this section, and the owner's
  decision list for the measured round (the work directory's
  `notes/R3_B_LIST.md`).

**What was done.**
- **kap** (r3-kap, 28 commits): M340 (no conduction without free
  electrons, d7bcc742), M338 (the envelope Z follows the model,
  `kap_set_envelope_metal_fraction`, 4486bdfb), M339 (one X-table rule
  for OPAL 1995's surface table and stencils, dc2f0912), M343 (the
  readers refuse a table at another Z, a non-positive LAOL tolerance, a
  Kurucz file without rows, 493ebf1b), M298 (the high-R shift reads the
  point's own X tables, 3e332488) and M112's kap part (e1d4bcf1), all
  byte-identical; M342 decided by a count (only the 0.03 Msun chain goes
  off a table, above Alexander 2006's top log R: the README states the
  extrapolation, ea8c054a). Readability: compute_opal95_opacity,
  compute_kurucz_opacity and compute_conductive_opacity as named steps;
  the readers' table procedures; today's names for the F77 locals; pure
  on 83 of the 134 procedures; the Alexander interpolation written once
  (`alex_table_at_point`). test_kap from 37 to 86 checks and from 42 to
  93 mutations, all caught; coverage 79.4% -> 92.4% of 2061 lines, every
  lookup at 86.8% or more.
- **core1** (r3-core1, 18 commits): `evolve_step`'s stages as module
  procedures over a step record (`step_state`, e4fcec1a);
  `apply_mass_change`'s and `advance_composition`'s steps with
  arguments, their arithmetic as kernels (`mass_change_kernel`'s limits,
  `composition_kernels`; b46af438, 19e1ca2a); the Li/Be burn as a
  star-blind kernel with its test (`li_be_burn`, `test_li_be_burn`,
  444cefb6, a18608d5); the thresholds named and the 17 unused names
  gone; M319 (bb90b076), M320 (94497de3), M328 (30e79cdc), M331
  (8bbe4ce7) and M312 (a725a682) fixed; checks of the shell branch's
  dX/dt limit, the solar calibration's Newton step and the abundance
  stops; `burn_network_region` through core_messages; the Monte-Carlo
  files' handling moved to `io/monte_carlo_files` (a2eef385); M333's
  stale comments; three recipes traced.
- **core2** (r3-core2, 13 commits): the envelope kernel's 870-line host
  became module procedures on one `integration_state`, with one point
  store, one Gamma1 and one Bulirsch-Stoer step for both integrations
  (a6ad2d7f); `atm_get` takes the vertex as one record and its inputs
  `intent(in)` (24 arguments to 16, 15e136ff); the refit's and the
  rebuild's arithmetic became the star-blind `envelope_refit_kernel`
  with test_envelope_refit (28 checks); test_envelope_integration from
  35 to 46 checks (the depth steps, a tabulated surface on a synthetic
  Allard-layout file, the fallback to gray, the driver); the
  atmosphere's start retries capped at 12 with an event and an error
  (289ce1fb). M322 (d2ad07ac) and M310 (998ecd59) fixed, M367's envelope
  comment written; two latent F77 defects of GETNEWENV found and fixed
  (M388, M389). The kernel's timing on the standard solar deck: +0.3% of
  user CPU on the means, equal minima.
- **core3** (r3-core3, 13 commits): diagnostics/: the turnover walk is
  `turnover_walk.f90`'s `time_surface_convection_zone`, star-blind, with
  a result record; the stitched model's index map, heights, N^2 and
  seismic integrals are `stitched_kernels.f90`; `build_stitched_model`
  and `build_pulse_points` as named steps; observables' values and
  capture tables named and sourced; test_turnover (12 checks, 16
  mutations) and test_stitched (21, 21). model/: `rescale_model` a
  driver over steps with a `rescale_state` and `rescaling_kernels.f90`;
  the rezone's mesh arithmetic `mesh_spacing.f90`; the core extension
  `core_extension.f90`; starting_model.f90 and rezoning.f90 re-indented
  with today's names; model/ imports nothing of diagnostics/
  (`initialize_turnover_timescale` is `begin_kind_card`'s call,
  5cf0a168); test_model_kernels 52 checks, 53 mutations. M329 (1a231147)
  and M330 (dfe22f68) fixed, M326's and M327's A parts (adf2900e,
  0f352187). A deck that rescales a horizontal-branch model,
  `hb_rescale.inlist` (d2d0c83d), in no set yet.
- **tests** (r3-tests, 5 commits): M374 (a test run reads its own tree's
  tables unless `YREC_TEST_EXTERNAL_ROOTS=1`, and pytest's header says
  whose they are; `test_harness.py`, 8d55689f), M373 (test_controls
  reads the decks in stand-ins and writes nothing in the tree; CI's step
  that made the directory gone, 202a0bd9), M367's io part (`delta_nu`'s
  5%, the pulse files' G, 05d5bf20), M372's comment (ee572e13); every
  published value the validation tier uses read in its source, and the
  two solar files' sources corrected (aded7ea2). One new authors'
  question, V13 (M399).

**Verified.**
- Each agent, on its final tree in its worktree: `compare_decks --set
  all` RESULT ALL IDENTICAL with `pins: 35 OK` (kap at 7df328b6, core1
  at a18608d5, core2 at cc38f62e, core3 at dfe22f68, tests at ee572e13),
  and the same on its untouched tree first; `make check`; CI's pytest
  list in both modes (kap 133 passed, 4 skipped, 6 xfailed; core1 143
  tolerant, and plain 142 with one transient test_element_diffusion
  failure under the load that did not repeat; core2 140; core3 142;
  tests 149 in a fresh sparse clone); mutate.py on its programs (kap 93
  of 93; core1 240 of 240; core2 220 of 220; core3 its three programs'
  90), all caught; devel_tests.py 0 failed. Deviations, said in the
  hand-backs: kap compared its six defect commits through the later
  heads' compares, not one by one; core3 compared some commits as
  groups.
- **The integration check** of 7ea92ace in the main tree (the work
  directory's `notes/r3_verify.log`): the builds rc 0; `make check` rc 0
  (247 star contracts, 330 style counts at or below the table);
  `compare_decks --set all` RESULT ALL IDENTICAL, `pins: 35 OK, 0 DIFF`;
  CI's pytest list (41 files), with the shell's exports unset, 153
  passed, 2 skipped, 6 xfailed and one failure in exact and tolerant
  modes, test_controls in a used tree (M404, fixed in b712425a: 15
  passed); one file with the exports present passes; mutate core, kap
  and atm, 0 survived; the devel build and `devel_tests.py`, 0 failed
  (with c10dbaa3); the release rebuild; the MESA baselines, 2 passed;
  the validation tier with GYRE, 64 passed, 1 skipped, 10 xfailed.
- The closing agent found by reading that devel_tests.py's new row for
  test_stitched passes no deck, so that case will stop with status 2
  under `make devel_tests` and CI's devel job (M403; the row core3 gave
  is the fix).

**What the check changed.**
- bug_sweep now holds 473 items, 319 fixed and 154 open (443, 296 and
  147 before; with M403 and M404, fixed at the merge): seventeen entries fixed or decided in round 3 (M298,
  M310, M312, M319, M320, M322, M328-M331, M338-M340, M342, M343, M373,
  M374), six fixed in part (M112, M326, M327, M333, M344, M367), and
  section 22, M375-M404, the round's 30 new items (six fixed in it:
  M388, M389, M392's dead line removed, M400, M403, M404).
- Claims corrected after reading the code: M322's "the first depth step
  builds the stitched atmosphere's radii" (the heights sum the steps
  from the second on); M324's and M202's Kind B (no deck takes M324's
  branch; M202's reset moves no deck); M339's "never built" (the files
  hold an X = 0.95 table at Z = 0.04, unused: M378); M343's "three lines
  in check_kap_settings" (the loads refuse the tolerance, and the Z test
  needs 1e-4 because the files state Z rounded); the eighth evaluation's
  and the brief's `atm_get` "in atm" and "atm's test entry" (`atm_get`
  is core/envelope's driver, atm has no test entry: the tabulated checks
  read a synthetic file through `atm_init`); kap.md's finding 7e (no
  table kap_init accepts can make a refresh fail: M377); core3's account
  of M396 (the read does set the member when the card moves its fitting
  point). The integrator's compare_decks finding is M301, open since
  round 1B; coverage.py's test programs (kap, core2, the integrator) are
  one entry, M382.
- ZAHB_m1p0feh+0p0_TAHB looks bistable (M402): O1's L partial and the
  renormalization's move, two changes that share nothing, both end it at
  model 1429 instead of 1726, 7.68% younger, so its 15% and 6% stop
  rules may measure the deck rather than a change.

**What is left, per package, and why.**
- **kap:** M299 with M341 (B, measured: the solar GS98 decks by 1e-5
  dex); the two new result defects M375 (the Alexander derivatives above
  the top log R, which the 0.03 Msun decks reach) and M376 (OPAL 1995's
  handover jump); the conductive reader on `open_table` (a pinned
  message); io's second molecular precedence and a warning for two
  selected families (M344's structural half). A family owning its
  table-set type and settings (TARGET_ARCHITECTURE's three files per
  family) is a structural round of its own. Latent and Kind A: M377,
  M378 (an unused table), M379, M380, M381.
- **core/step and core/run:** M323's retirement (measured: nothing moves
  on the quick set), M325 (B, measured), M89 and M146's rest
  (decisions), M332's texts; `homogenize_region` reused and one
  atomic-weight table (byte-identical patches that need convection's and
  state's files); run/'s coverage figure (36%) cannot show
  test_run_contracts' work until coverage.py takes programs with
  arguments (M382). New: M383 (B), M384, M385, M386, M387.
- **core/envelope:** M321 (atm_lib and structure/ files), M309 (patch),
  M360 (a decision), M332's texts, the Gamma1 copy in shell_equations
  (structure/ had no owner); new: M390, M391, M393 (patch).
- **core/model and core/diagnostics:** M326's density shift (B,
  measured: 29 decks), M202 and M396 (patches; nothing moves), M327's B
  part (a decision), M324 (Kind A, decided), M359, M361-M363 (each line
  now in a kernel with a check that holds today's value), M139; the
  renormalization's move (B: one deck, M402 first); the walk's move into
  step/ (byte-identical, another agent's directory); hb_rescale's pin;
  M316, M317 and O6's and M176's parts B (not on this round's list).
  New: M394, M395, M397 (a decision), M398.
- **Tests and tools:** M382, M386, M387, M401, M403; V13 (M399) is the
  authors'.

**The measured round's list** (`notes/R3_B_LIST.md` in the work
directory, one table of 34 rows for the owner): (a) 15 fixes of wrong
results (M325, M324, M359, M361, M362, M363, M299 with M341, M375, M376,
M326's density shift, M202, M396, M321, M393, M383); (b) 9 changes of
round-off, message text or other owners' files (M309, M332, M139, M323,
the conductive reader's open, the precedence in kap alone, the spelling
of 10^x, `homogenize_region` and one atomic-weight table); (c) 10
decisions (M299's stop, M89, the renormalization's move, M327's B part,
the atomic weights that differ, M360, M392's line, M399, M397, M146's
rest). M402 first, since it decides how the horizontal-branch deck's
stop rules are read.

**The push**: round 3 was pushed on 2026-11-18 (c0ac6b21, after the M404
fix and this section); CI passed on all three jobs.

### Round 3B (2026-11-18): round 3's measured fixes

The owner approved round 3's B list on 2026-11-18 (the work directory's `notes/R3_B_LIST.md`): M402 first, then
the groups (a) and (b) as their finders recommended, one measured commit each; group (c) stays with the owner. One
agent, branch r3b from c0ac6b21, each commit run on the 56-deck set against the previous commit's reseeded baseline
and the 35 pins (byte-identical commits in one group run).

- **M402 answered:** `ZAHB_m1p0feh+0p0_TAHB` is bistable. One timestep of its third card lengthened by 1 part in
  1e9 at model 100 ends it at model 1429, 0.224451 Gyr, where two unrelated changes had (1726, 0.243117 Gyr
  otherwise; the first visible change at model 450 either way). The deck is judged by its first visible change,
  as the path-sensitive decks are.
- **Byte-identical (one group run):** M324 (the turnover walk's innermost-point branch keeps H_P/v_c), M202 (a model
  read clears the solid-body iteration's first guess), M396 (a model read sets the fitting point's mass fraction:
  the starting model's stitched model has its envelope), M323 (the dead accretion-entropy path retired to
  `core/step/retired/accretion_entropy.f90.txt`, with the two star members and the argument chain it needed),
  convection's `homogenize_region` reused by the composition step, one table of the four basic atomic weights in
  `state/composition_layout`, M139 (the controls read refuses `compute_neutrino_fluxes` without `calc_neutrinos`).
- **Measured:** M325 (each card's first step keeps the starting model's turnover time: 8 rotating decks, 5 pins);
  the validation tier's four, each removing its strict expected failure: M359 (the envelope's repeat of the
  fitting point skipped by index; one rotating deck moves through the turnover walk), M361 (N^2 keeps the thermal 0
  where nabla = nabla_ad), M362 (delta_nu and delta_Pg from the centre: delta_Pg within 1.1e-4 of GYRE, was
  +6.1%), M363 (the pulse files hold 30 points inside the innermost one: GYRE's l = 1 period spacing no longer
  depends on the centre fill, was -2.4%); M393's envelope half (the profile's mu_e_inv above the fitting point);
  M383 (a mixed region too cool to burn still takes in the accreted Li and Be); M299's first half with M341 (the
  conductive opacity's derivatives below log rho = -6 and at a clamped species density: every deck moves, at
  round-off outside the path-sensitive ones, 24 pins); M375 (the Alexander tables' derivative above the top log
  R is the extrapolation's secant: the 0.03 Msun ZAMS deck at round-off); M376 (OPAL 1995 takes one rule past a
  row's last filled column: its 0.017 dex jump gone; no deck reaches it); M309 (no envelope event without an
  envelope); the conductive reader on `open_table` (test_kap's one message).
- **Stopped:** M326's density shift moves the standard solar deck `Test_solar_GS_norot_gray_OPALSCV_SF2_GS98_OP_CF10`
  by 3.8e-5 dex in log L at the solar age, over the round's 3e-5 rule; measured, not committed, back to the owner.
- **Not done (time):** M332's message texts, M344's structural half, M321 (whose proposed error for the kernel's
  Allard fallback needs a re-entry test at the model-point callers first: round 3B's hand-back).
- **Kept by decision (row 26):** kap's three spellings of 10^x and the conductive mixture's atomic weights.
- bug_sweep: 475 items, 335 fixed and 140 open (M299 and M393 partly fixed, counted open), with the round's two new
  defects registered at the merge: M405 (the atmosphere points' stored values may be the Bulirsch-Stoer step's last
  trial evaluation's; M393's atmosphere half waits on it) and M406 (gray_photosphere and atm_table_is_loaded have no
  run caller since M323).

**The integration** (merge 6f6b4018; the work directory's `notes/r3b_verify.log`): the agent's base and pins
reproduced in the main tree (RESULT ALL IDENTICAL, 35 pins OK), the old ones backed up (`backups/pre_r3b`) and the
new installed (all 35 pin files and the 56 decks' base changed); builds rc 0; `make check` rc 0 (246 star
contracts; the style table lowered by 2 counts after); `compare_decks --set all` ALL IDENTICAL, 35 pins OK; CI's
pytest list (41 files), exact and tolerant, 157 passed, 2 skipped, 4 xfailed; mutate kap, convection, atm and core,
0 survived; the devel build and `devel_tests.py`, 0 failed; the release rebuild; the MESA baselines reseeded and
checked (2 passed, identical to the agent's); the validation tier with GYRE, 68 passed, 1 skipped, 6 xfailed.

**Back with the owner** (2026-11-18): M326's density shift (3.8e-5 dex on a standard solar deck; proposed: with
M358's recalibration), M321's model-point callers, M393's atmosphere half (M405 first), M362's tier tolerance,
M406's retirement, and group (c) of the B list (rows 8, 20, 22, 23, 29-34).

### Round 3C (2026-11-19): the remaining B items, the deck stops and the calibrations
One agent's work in two sessions (the first ran out of room after items 1-4 and most of 5-6's calibrations), one
item per commit, each measured on the 56-deck set against the previous item's snapshot and the 35 pins.
- **M332:** core's messages in the stated form; the abundance stops, the solar calibration's steps and the
  Monte-Carlo samples reach the run log; 9 decks' logs move (message lines only), 4 pins re-pinned.
- **M344:** the opacity families' precedence lives in kap alone; kap_init warns once per role with two families
  (no shipped deck selects two).
- **M372:** the 0.03 Msun Allard deck stops at 1 Gyr, where it can (350 models); in test_low_mass_decks.
- **M316 (stopped):** the repository's chain cannot make the 25 Msun Dbl deck's starting model: its prems deck's
  model is already past the deuterium stop, and the Dbl deck then meets a super-Eddington gray atmosphere. The
  owner's decision.
- **M358:** the four standard solar decks' residual test (`solver_tolerances` row 5) is 1000 times tighter, so
  their models close the luminosity equation (5.8e-9 of L on the main sequence, from 4.6e-4: V1 passes), and the
  decks are calibrated again on the current code (X, Z, mixing length to |log L|, |log R| < 3e-5 and the GS98
  Z/X); the code's default is kept and its description says what the test does.
- **M364:** the testsuite's rotating solar deck and the rotating solar example are calibrated again by the
  paper's method: the testsuite deck gives the paper's 2.3 dex of Li7 depletion (2.289; V9 passes) with its
  25.4 d period; the two variant decks (rapid, solid-body) are measured and left for the owner.
- Remaining xfails of the validation tier: M317 (two), V3 (M360), V13 (M399).

**The integration** (merge aa11587d; the work directory's `notes/r3c_verify.log`): the agent's base and pins
reproduced in the main tree (ALL IDENTICAL, 35 pins OK), the old ones backed up (`backups/pre_r3c`), the new ones
installed (8 pin files changed); builds rc 0; `make check` rc 0 (245 star contracts); `compare_decks --set all` ALL
IDENTICAL, 35 pins OK; CI's pytest list (41 files), exact and tolerant, 159 passed, 2 skipped, 3 xfailed; mutate
kap, atm and core, 0 survived; the devel build and `devel_tests.py`, 0 failed; the release rebuild; the MESA
baselines reseeded and checked (2 passed, identical to the agent's); the validation tier with GYRE, 70 passed, 1
skipped, 4 xfailed. The round's defects are M407-M411 (bug_sweep: 480 items, 340 fixed, 140 open).

**The owner's decisions** (2026-11-20, `notes/OWNER_DECISIONS_2026-11-20.md` in the work directory): M326 applied
with a second calibration of the standard solar decks; M316 left open; the two variant rotating decks not
calibrated; and the recommendations for M321, M405/M393, M406, M362's tolerance and the B list's group (c), for
round 3D.

### Round 3D (2026-11-20/21): the owner's decisions after rounds 3B and 3C
One agent, one item per commit, from 782759f4 (the work directory's `notes/OWNER_DECISIONS_2026-11-20.md`); the
byte-identical items run on the 56-deck set against the main tree's base and the 35 pins, the measured ones each
against the previous item's snapshot.
- **Decisions recorded:** M327's B part (the stop on a failed output envelope stays; M327 closed), M392 (the
  fitted vertex's line stays removed), M146 (to net's round), M316 (left open for the authors), M364 (the variant
  rotating decks not calibrated; their depletion and periods, and round 3C's scratch calibrations, in the entry).
- **Byte-identical on the 56 decks and the 35 pins:** M406 (gray_photosphere and atm_table_is_loaded retired, with
  their checks, mutations and boundary entry); M399 (the decks keep the IAU 2015 solar units; V13 is a passing
  check, and the paper's printed values, +3.44e-4 in L and -1.28e-4 in R, are in PHYSICS_VALIDATION); M321 (one
  test of the point for leaving and re-entering the Allard tables, at the surface boundary and at the model-point
  callers of `atm_get`; the kernel's fallback is an error); M405 (traced: each stored atmosphere column is the
  stored point's own; a test checks it); M393's atmosphere half (1/mu_e in the profile's atmosphere rows and the
  pulse files' envelope and atmosphere rows); M360 (b) (the atmosphere's nabla is the T(tau) relation's gradient,
  grad_rad for gray to 1.4e-14; V3 passes); M397 (Bahcall 1997's pp and pep gallium cross sections, cited: -0.55%
  in the gallium rate of the GS98 solar deck).
- **Measured:** M89 (the deuterium burn on the current X and He3: round-off, 53 decks); M333's option (the
  luminosity channels renormalized before `compute_timestep`: only the horizontal-branch deck moves, bistable,
  M402); M299's second half (conduction fades over 1 dex of log R below 0 instead of stopping, a named parameter:
  round-off, 55 decks); the atomic weights (viscosity, conductive opacity and net take the constants set;
  rescaling_kernels' table left, since it moves three decks by 3.6e-4 to 1.9e-3 dex: M415); M326 (the core
  extension's density shift: 30 decks), then the standard GS solar deck calibrated again (log L -1.85e-4 to
  +1.8e-5; the other three standard decks did not move) and the testsuite's rotating solar deck re-checked (2.284
  dex, 25.408 d: within 1% and 0.1%, no recalibration).
- The validation tier's strict expected failures left: M317's two.
- Workflow note: `compare_decks` builds and runs the tree's `src`; nothing may build there, or run `mutate.py`
  (which edits sources in place), while a compare runs.
- bug_sweep: 484 items, 352 fixed, 132 open, with the round's four new defects registered at the merge: M412
  (OPAL's 1/mu_e clamped to 0 in barely ionized gas), M413 (the pulse files' envelope 1/mu_e, fixed in the round),
  M414 (the Allard solar deck run on to 13 Gyr fails to converge on the red giant branch), M415 (rescaling_kernels'
  and eos_mixture's F77 atomic weights).

**The integration** (merge 5b439b5c; the work directory's `notes/r3d_verify.log`): the agent's base and pins
reproduced in the main tree (ALL IDENTICAL, 35 pins OK), the old ones backed up (`backups/pre_r3d`), the new ones
installed (35 pin files changed, 11 of them in the version line only); builds rc 0; `make check` rc 0 (245 star
contracts); `compare_decks --set all` ALL IDENTICAL, 35 pins OK; CI's pytest list (41 files), exact and tolerant,
160 passed, 2 skipped, 2 xfailed; mutate core, kap, atm and net, 0 survived; the devel build and `devel_tests.py`,
0 failed; the release rebuild; the MESA baselines reseeded and checked (2 passed, identical to the agent's); the
validation tier with GYRE, 72 passed, 1 skipped, 2 xfailed (M317's two).

**Back with the owner** (2026-11-21): M415's weights (adopt the constants set, moving three decks by 3.6e-4 to
1.9e-3 dex, or keep the F77's); M299's fade width (1 dex of log R); M412's clamped 1/mu_e (keep and document, or a
Saha value); a compare-set deck that reaches M321's path; the horizontal-branch deck, still bistable and unpinned.
