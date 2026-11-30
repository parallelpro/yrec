"""The Aarhus Red Giants Challenge with YREC.

Runs the challenge's solar-radius calibration and its two sets of science
cases (technical note, sections 2 and 3; Silva Aguirre et al. 2020, Paper
I; Christensen-Dalsgaard et al. 2020, Paper II) with the current YREC:

  suncal    the mixing length that gives R = 6.95508e10 cm at 4.57 Gyr for
            1 Msun, X = 0.7, Z = 0.01715 (the luminosity is not matched);
  solarcal  tracks of 1.0, 1.5, 2.0 and 2.5 Msun, Y = 0.28, Z = 0.02, with
            that mixing length, and the models at the comparison points
            (1 Rsun, X_c = 1e-5, 7 and 12 Rsun at 1 Msun; 7 and 12 Rsun at
            1.5 Msun; 10 Rsun at 2 and 2.5 Msun);
  teffcal   the same tracks with the mixing length of each mass tuned to
            the challenge's effective temperature on the red-giant branch
            (4722 K at 7 Rsun, 4914 K at 7 Rsun, 4908 K at 10 Rsun, 5041 K
            at 10 Rsun), and the models at 7, 12 and 10 Rsun;
  gyre      the adiabatic frequencies of the models, with GYRE.

Every model at a comparison point is a converged YREC model, not an
interpolation: the track is run in segments that stop just short of each
point, and the last step is then cut (by the end age) until the model
meets the challenge's convergence criterion |1 - (G M/R^3)/(G M/R^3)_target|
<= 2e-4 with room to spare.

Usage (from anywhere):

    export GYRE_DIR=/path/to/gyre             # for the gyre stage (skipped without it)
    python3 run_challenge.py                  # everything, about 20 minutes on a 12-core laptop
    python3 run_challenge.py --stage suncal   # one stage (suncal, solarcal, teffcal, gyre)
    python3 run_challenge.py --mass 100 150   # some of the masses only

Only the Python standard library is needed. Output goes to ./output (or
--out): tracks and models in the challenge's formats and names, with the
code tag YRN (the original YREC submission's is YRE), in suncal/,
solar_calibrated/ and RGB_calibrated/, and results.json. make_figures.py
then draws the papers' figures.
"""
import argparse
import concurrent.futures
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
# the tools, and this directory (python3 -I leaves it off the path)
sys.path.insert(0, str(REPO / "src" / "tools"))
sys.path.insert(0, str(HERE))
import harness  # noqa: E402
import validate_model as vm  # noqa: E402

TAG = "YRN"

# The challenge's constants (technical note, section 1), cgs.
MSUN, RSUN, LSUN, G_NEWTON = 1.9890e33, 6.95508e10, 3.846e33, 6.67232e-8
SOLAR_AGE = 4.57e9
# the convergence criterion on G M/R^3 (note, eq. 1) and the target this
# script lands inside (in |R/R_target - 1|: a third of the criterion is 6.7e-5)
CRITERION = 2.0e-4
RADIUS_TOL = 1.0e-5
# the turn-off model: X_c = 1e-5, met to this in log10
XC_TURNOFF, LOG_XC_TOL = 1.0e-5, 2.0e-3
TEFF_TOL = 0.2          # K, the red-giant calibration
# zero age: the central hydrogen has dropped by this from its initial value
ZAMS_DX = 0.0015

# mass tag: mass, starting model, comparison radii of the solar-calibrated
# set (Rsun), the red-giant calibration's (radius, Teff), and its radii
CASES = {
    "100": dict(mass=1.0, start="m1000", radii=[1.0, 7.0, 12.0], turnoff=True, teff=(7.0, 4722.0), rgb_radii=[7.0, 12.0]),
    "150": dict(mass=1.5, start="m1500", radii=[7.0, 12.0], turnoff=False, teff=(7.0, 4914.0), rgb_radii=[7.0, 12.0]),
    "200": dict(mass=2.0, start="m2000", radii=[10.0], turnoff=False, teff=(10.0, 4908.0), rgb_radii=[10.0]),
    "250": dict(mass=2.5, start="m2400", radii=[10.0], turnoff=False, teff=(10.0, 5041.0), rgb_radii=[10.0]),
}
SUN = dict(x=0.7, z=0.01715)        # the calibration's composition
SCIENCE = dict(x=0.70, z=0.02)      # the science cases' (Y = 0.28)

TEMPLATE = HERE / "aarhus_inlist.template"
# the numerical settings the template leaves open (the standard solar
# decks' values)
NUMERICS = dict(TOL_P="6.0D-7", TOL_T="4.5D-7", TOL_R="3.0D-7", TOL_L="9.0D-7", TOL_5A="3.0D-10",
                TOL_5B="2.5D-8", TOL_DM_MAX="0.02", TOL_DL_MAX="0.0025", TOL_DP_ENV="0.02",
                TOL_DP_CZBASE="0.02", TOL_DP_CORE="0.02", FLAG_DX="0.05", TIME_DX_CORE_TOT="0.002",
                TIME_DX_TOTAL="0.00015")
MAX_MODELS = 60000
# the last segment of a track (towards the tip of the red-giant branch) is
# given this long, s
TIP_TIME_LIMIT = 1800
# restarts of one segment after failed models (Star.evolve)
MAX_RESTARTS = 30
# models run with looser tolerances after a restart that fails at once
BRIDGE_MODELS = 5


YREC_VERSION = {}       # the running YREC's commit, from its banner (run_yrec)


def log(*words):
    print(time.strftime("%H:%M:%S"), *words, flush=True)


# ---------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------
def eos_table(z, out):
    """The OPAL EOS table at Z: the shipped one, or one made with the
    generator that ships with the tables (input/eos/opal2006/base)."""
    name = f"EOSOPAL06Z{z:.9f}"
    shipped = REPO / "input" / "eos" / "opal2006" / name
    if shipped.exists():
        return shipped
    made = out / "tables" / name
    if made.exists():
        return made
    build = out / "tables" / "build"
    build.mkdir(parents=True, exist_ok=True)
    base = REPO / "input" / "eos" / "opal2006" / "base"
    for f in base.glob("EOS5_0*x.gz"):
        shutil.copy(f, build)
    shutil.copy(base / "ZFS_interp_EOS5_2025.f", build)
    subprocess.run(["gfortran", "-O3", "-ffixed-line-length-132", "-w", "-o", "zfs", "ZFS_interp_EOS5_2025.f"],
                   cwd=build, check=True)
    r = subprocess.run(["./zfs", f"{z:.9f}"], cwd=build, capture_output=True, text=True)
    tables = [p for p in build.glob("EOSOPAL06Z*")]
    if r.returncode != 0 or len(tables) != 1:
        raise RuntimeError("the EOS table generator failed:\n" + r.stdout[-500:] + r.stderr[-500:])
    shutil.move(str(tables[0]), made)
    shutil.rmtree(build)
    return made


# ---------------------------------------------------------------------
# running YREC
# ---------------------------------------------------------------------
def card(i, **controls):
    return "".join(f" {name}({i}) = {value}\n" for name, value in controls.items())


def make_inlist(name, cards, z, eos, first_model, from_start, profiles=False, loosen=1.0):
    """The deck: from_start for the run from the deuterium-birthline
    model (it sets the mixture and keeps the pre-main-sequence timestep
    limits), else a restart from an evolved model. loosen multiplies the
    solver's four convergence tolerances."""
    tokens = dict(NUMERICS)
    for key in ("TOL_P", "TOL_T", "TOL_R", "TOL_L"):
        tokens[key] = f"{loosen * float(tokens[key].replace('D', 'E')):.3E}".replace("E", "D")
    tokens.update(NAME=name, LABEL=name, CARDS=cards.rstrip("\n"), Z=f"{z:.6f}", EOS_TABLE=str(eos),
                  FIRST_MODEL=str(first_model), MIXTURE_MODE="1" if from_start else "0",
                  STRUCT_TIME=".TRUE." if from_start else ".FALSE.",
                  HISTORY_COLUMNS="history_all.list", PROFILE_COLUMNS="profile_all.list",
                  PROFILE_INTERVAL="1" if profiles else "0",
                  WRITE_PROFILE=".TRUE." if profiles else ".FALSE.",
                  WRITE_PULSE=".TRUE." if profiles else ".FALSE.")
    text = TEMPLATE.read_text()
    for key, value in tokens.items():
        text = text.replace(f"@{key}@", value)
    left = re.findall(r"@[A-Z_0-9]+@", text)
    if left:
        raise ValueError(f"unfilled tokens {left}")
    return text


def run_yrec(yrec, workdir, text, timeout=6 * 3600):
    """Run the inlist in workdir; returns (exit code, history columns,
    terminal text). A run that stops on a failed model still leaves its
    history ({} when its first model fails)."""
    workdir = pathlib.Path(workdir)
    if workdir.exists():
        shutil.rmtree(workdir)
    (workdir / "output").mkdir(parents=True)
    (workdir / "inlist").write_text(text)
    (workdir / "profile_all.list").write_text(vm.all_columns_file("profile_columns.list"))
    (workdir / "history_all.list").write_text(vm.all_columns_file("history_columns.list"))
    env = dict(os.environ)
    harness.apply(REPO, env)
    env["YREC_OUTPUT"] = "output"
    try:
        r = subprocess.run([str(yrec), "inlist"], cwd=workdir, env=env, capture_output=True, text=True,
                           timeout=timeout)
        code, said = r.returncode, r.stdout + r.stderr
    except subprocess.TimeoutExpired as e:
        code, said = -1, (e.stdout or b"").decode(errors="replace") + "\n(timed out)"
    (workdir / "terminal.txt").write_text(said)
    banner = re.search(r"YREC, v\S+ \((\w+)\)", said)
    if banner:
        YREC_VERSION["commit"] = banner.group(1)
    hist_file = workdir / "output" / "history.data"
    if not hist_file.exists():
        if code == 0:
            raise RuntimeError(f"yrec wrote no history in {workdir}:\n{said[-1500:]}")
        return code, {}, said       # the first model failed
    _, hist = vm.read_mesa_table(hist_file)
    return code, hist, said


class Star:
    """One (mass, composition, mixing length) and the files its runs share."""

    def __init__(self, yrec, out, name, mass, start, x, z, alpha):
        self.yrec, self.out, self.name = yrec, pathlib.Path(out), name
        self.mass, self.start, self.x, self.z, self.alpha = mass, start, x, z, alpha
        self.eos = eos_table(z, self.out)
        self.work = self.out / "work" / name

    def _labels(self, i):
        return dict(initial_x_array=self.x, initial_z_array=self.z, mixing_length_alpha=f"{self.alpha:.8f}")

    def to_zams(self):
        """The deuterium-birthline model rescaled to this star, evolved to
        the zero-age main sequence. Returns (model file, history)."""
        cards = " num_runs = 2\n" + card(
            1, run_kind=3, first_call_flag=".TRUE.", rescale_mass=self.mass, rescale_core_mass="-0.8D0",
            rescale_x=self.x, rescale_z=self.z, max_model_number=2, has_senv0_array=".FALSE.",
            senv0_array="-1.0D-7", **self._labels(1)) + card(
            2, run_kind=1, first_call_flag=".FALSE.", max_model_number=MAX_MODELS,
            central_hydrogen_stop=f"{self.x - ZAMS_DX:.6f}", **self._labels(2))
        first = f"{{YREC_START}}/dbl/{self.start}gs98z018804_Dbl.first"
        code, hist, _ = run_yrec(self.yrec, self.work / "zams",
                                 make_inlist("zams", cards, self.z, self.eos, first, from_start=True))
        if code != 0 or hist["center_h1"][-1] > self.x - ZAMS_DX:
            raise RuntimeError(f"{self.name}: no zero-age model ({self.work / 'zams'})")
        return self.work / "zams" / "output" / "zams.mod", hist

    def evolve(self, tag, first_model, stops, profiles=False, timeout=6 * 3600):
        """One evolve card from a stored model, to the first of its stops
        (a dict of card controls). YREC stops when a model fails to
        converge and has no retry of its own. The failures met on the
        giant branch are marginal, and this deals with them in two steps:
          - the run is restarted from the last converged model, which
            usually converges the same step (the restart's first guess
            differs);
          - when the restart fails at once (the Newton iteration settles
            into a two-cycle a few times the tolerance wide), BRIDGE_MODELS
            models are run with the convergence tolerances ten times
            looser (a hundred, a thousand if that fails too), and the run
            then goes back to the standard ones.
        Returns a dict: code (the last run's exit code), model (the last
        converged model's file), hist (the history of all the runs),
        last_dir and last_hist (the last run's), restarts, and loosest
        (the largest tolerance factor used)."""
        t_end = time.time() + timeout
        hist, restarts, loosen, loosest = {}, 0, 1.0, 1.0
        while True:
            budget = MAX_MODELS if loosen == 1.0 else BRIDGE_MODELS
            cards = " num_runs = 1\n" + card(1, run_kind=1, first_call_flag=".TRUE.",
                                             max_model_number=budget, **self._labels(1), **stops)
            name = tag if restarts == 0 else f"{tag}_restart{restarts}"
            run_dir = self.work / name
            code, h, said = run_yrec(self.yrec, run_dir,
                                     make_inlist(name, cards, self.z, self.eos, first_model, from_start=False,
                                                 profiles=profiles, loosen=loosen),
                                     max(60.0, t_end - time.time()))
            before = len(hist.get("star_age", []))
            if h:
                append_history(hist, h)
                last_dir, last_hist = run_dir, h
            gained = len(hist.get("star_age", [])) - before
            if gained > 0:
                model = first_model = run_dir / "output" / f"{name}.mod"
            if code == -1 or restarts >= MAX_RESTARTS:
                break
            if code == 0:
                if loosen > 1.0 and "model budget exhausted" in said:
                    loosen = 1.0            # the bridge is crossed: back to the standard tolerances
                    restarts += 1
                    continue
                break
            # a model failed
            restarts += 1
            if gained < 3:
                loosen *= 10.0
                loosest = max(loosest, loosen)
                if loosen > 1.0e3:
                    break
        if not hist:
            raise RuntimeError(f"{self.name}: no model from {first_model} ({run_dir})")
        return dict(code=code, model=model, hist=hist, last_dir=last_dir, last_hist=last_hist,
                    restarts=restarts, loosest=loosest)

    def log_g(self, radius_rsun):
        return math.log10(G_NEWTON * self.mass * MSUN / (radius_rsun * RSUN) ** 2)


# ---------------------------------------------------------------------
# landing a model on a target
# ---------------------------------------------------------------------
def crossing(ages, values):
    """The age at which values (a list along a history) first crosses zero
    from below, by linear interpolation, and the bracketing indices."""
    for j in range(1, len(values)):
        if values[j - 1] < 0.0 <= values[j]:
            t = values[j - 1] / (values[j - 1] - values[j])
            return ages[j - 1] + t * (ages[j] - ages[j - 1]), j
    return None, None


def land(star, tag, first_model, start_row, hist, miss, tolerance, what):
    """A model on a target, from the stored model first_model: start_row
    is that model's history row and hist the history of a run from it
    that passes the target (a history starts with the first new model,
    not with the stored one); miss(row) is the signed miss of a history
    row (negative before the target). The run is repeated with the end
    age moved (secant) until |miss| < tolerance. Returns the landing
    run's directory, its history and the miss."""
    def rows(h):
        return [dict((k, v[i]) for k, v in h.items()) for i in range(len(h["star_age"]))]

    track = [start_row] + rows(hist)
    misses = [miss(r) for r in track]
    age, j = crossing([r["star_age"] for r in track], misses)
    if age is None:
        raise RuntimeError(f"{star.name}: the run from {first_model} never reaches {what}")
    # two points for the secant: the bracketing models
    points = [(track[j - 1]["star_age"], misses[j - 1]), (track[j]["star_age"], misses[j])]
    for attempt in range(12):
        run = star.evolve(tag, first_model, dict(max_age=f"{age:.13E}"), profiles=True)
        last = rows(run["last_hist"])[-1]
        m = miss(last)
        if run["code"] != 0 or abs(last["star_age"] - age) > 2.0:
            raise RuntimeError(f"{star.name}: landing run for {what} failed ({run['last_dir']})")
        if abs(m) < tolerance:
            return run["last_dir"], run["last_hist"], m
        points.append((age, m))
        # secant through the two points nearest the target on either side
        # when there are such, else the two best
        points.sort(key=lambda p: abs(p[1]))
        below = [p for p in points if p[1] < 0.0]
        above = [p for p in points if p[1] >= 0.0]
        (t1, m1), (t2, m2) = (below[0], above[0]) if below and above else points[:2]
        age = t1 - m1 * (t2 - t1) / (m2 - m1)
    raise RuntimeError(f"{star.name}: no model within {tolerance:g} of {what} after 12 tries")


def last_profile(run_dir, hist):
    """The profile and FGONG files of the last model of a landing run."""
    n = int(hist["profile_number"][-1])
    out = pathlib.Path(run_dir) / "output"
    prof, fgong = out / f"profile{n}.data", out / f"profile{n}.data.FGONG"
    if n <= 0 or not prof.exists() or not fgong.exists():
        raise RuntimeError(f"no profile of the last model in {out}")
    return prof, fgong


# ---------------------------------------------------------------------
# a track with its comparison models
# ---------------------------------------------------------------------
def append_history(track, hist):
    """history rows appended to the track (a dict of columns), skipping
    models at or before the track's last age."""
    last = track["star_age"][-1] if track.get("star_age") else -1.0
    for i, age in enumerate(hist["star_age"]):
        if age > last + 0.5:
            for k, v in hist.items():
                track.setdefault(k, []).append(v[i])


def run_track(star, radii, turnoff, to_tip=False):
    """The track of a star from the zero-age main sequence, in segments
    that stop just short of each comparison point, with a model landed
    on each. Returns (track columns, {point: (run dir, history, miss)},
    zero age in yr)."""
    model, pre = star.to_zams()
    zero_age = pre["star_age"][-1]
    # the track starts at the zero-age model and keeps YREC's clock (age
    # since the deuterium birthline), which the FGONG files carry too
    track, points = {k: [v[-1]] for k, v in pre.items()}, {}
    # (point, radius): main-sequence radii, then the turn-off (no radius),
    # then the giant-branch radii
    stops = [(f"R{r:g}", r) for r in radii if r < 1.5]
    if turnoff:
        stops.append(("CHE", None))
    stops += [(f"R{r:g}", r) for r in radii if r >= 1.5]

    def miss_function(radius):
        if radius is None:
            return lambda r: math.log10(XC_TURNOFF) - math.log10(max(r["center_h1"], 1e-99))
        target = math.log10(radius)
        return lambda r: (r["log_R"] - target) * math.log(10.0)

    def run_to(n, point, radius, model):
        """The segment that ends short of a comparison point. The run
        stops at the first model past its limit, which is set a margin
        before the point; where the star moves fast (the base of the
        giant branch at 2.5 Msun) that model can already be past the
        point, and the segment is run again with a wider margin."""
        for margin in (0.01, 0.03, 0.08, 0.2, 0.5):
            if radius is None:
                stop = dict(central_hydrogen_stop=f"{XC_TURNOFF * 3.0 * (margin / 0.01) ** 2:.3E}")
            else:
                stop = dict(log_g_lower_limit=f"{star.log_g((1.0 - margin) * radius):.6f}")
            run = star.evolve(f"seg{n}_{point}", model, stop)
            last = dict((k, v[-1]) for k, v in run["hist"].items())
            if run["code"] != 0:
                raise RuntimeError(f"{star.name}: the run to {point} failed ({run['last_dir']})")
            if miss_function(radius)(last) < 0.0:
                return run
        raise RuntimeError(f"{star.name}: no model short of {point} ({run['last_dir']})")

    pending = None      # (point, restart model, its history row, miss function, tolerance, what)
    # after the comparison points: a short segment past the last radius
    # (the diagrams of the papers end there, and the last model needs it
    # to be bracketed), then, if asked, on up the red-giant branch until
    # the run stops itself (helium ignition) or the time limit
    ends = [("past", dict(log_g_lower_limit=f"{star.log_g(1.04 * max(radii)):.6f}"), 6 * 3600)]
    if to_tip:
        ends.append(("tip", {}, TIP_TIME_LIMIT))
    for n, (point, radius) in enumerate(stops + [(e[0], None) for e in ends]):
        t0 = time.time()
        if n >= len(stops):
            _, stop, limit = ends[n - len(stops)]
            run = star.evolve(f"seg{n}_{point}", model, stop, timeout=limit)
        else:
            run = run_to(n, point, radius, model)
        hist = run["hist"]
        append_history(track, hist)
        log(f"{star.name}: segment to {point}: {len(hist['star_age'])} models, exit {run['code']}, "
            f"{run['restarts']} restarts" + (f" (tolerances x{run['loosest']:g} for {BRIDGE_MODELS} models)"
                                             if run["loosest"] > 1.0 else "")
            + f", log L = {hist['log_L'][-1]:.3f}, log R = {hist['log_R'][-1]:.3f}, {time.time() - t0:.0f} s")
        if pending is not None:
            p_point, p_model, p_row, p_miss, p_tol, p_what = pending
            points[p_point] = land(star, f"land_{p_point}", p_model, p_row, hist, p_miss, p_tol, p_what)
            log(f"{star.name}: {p_what}: landed, miss {points[p_point][2]:+.2e}")
            pending = None
        model = run["model"]
        if n < len(stops):
            what = "X_c = 1e-5" if radius is None else f"{radius:g} Rsun"
            last_row = dict((k, v[-1]) for k, v in hist.items())
            pending = (point, model, last_row, miss_function(radius),
                       LOG_XC_TOL if radius is None else RADIUS_TOL, what)
    return track, points, zero_age


# ---------------------------------------------------------------------
# the challenge's file formats
# ---------------------------------------------------------------------
TRACK_HEADER = ("#Model_no    Mass(gr)      R(cm)      Teff(K)      L(erg/s)      Age(yr)     X_center     Y_center"
                "     X_surface    Y_surface    M_core(gr)   M_env(gr)    R_core(cm)   R_env(cm)    logTc        logRhoc\n")


def write_track(path, track, mass, comments):
    """The challenge's track format (note, table 2: 16 columns), plus
    extra columns after them, named in the header."""
    extra = ["lum_ppI", "lum_ppII", "lum_ppIII", "lum_cno", "lum_3alpha", "lum_grav", "lum_neu",
             "surface_c12", "surface_c13", "surface_n14", "surface_o16", "h_shell_mid_mass", "delta_Pg"]
    with open(path, "w") as f:
        for line in comments:
            f.write(f"# {line}\n")
        f.write("# columns 17 on: " + " ".join(extra) + " (luminosities in Lsun, masses in Msun, delta_Pg in s)\n")
        f.write(TRACK_HEADER)
        n = len(track["star_age"])
        for i in range(n):
            g = lambda k: track[k][i]  # noqa: E731
            m, r = mass * MSUN, 10.0 ** g("log_R") * RSUN
            # the convective core's radius is not a history column: -99.999
            # marks a missing quantity (note, appendix A.1)
            row = [m, r, 10.0 ** g("log_Teff"), 10.0 ** g("log_L") * LSUN, g("star_age"), g("center_h1"),
                   g("center_he4"), g("surface_h1"), g("surface_he4"), g("mass_conv_core") * MSUN,
                   g("cz_bot_mass") * MSUN, -99.999, g("cz_bot_radius") * RSUN, g("log_center_T"),
                   g("log_center_Rho")]
            f.write(f"{i:6d}   " + " ".join(f"{v:16.9E}" for v in row) + " "
                    + " ".join(f"{g(k):13.6E}" for k in extra) + "\n")


def export(star, out_dir, stem, run_dir, hist, miss, zero_age, comments):
    """A comparison model's files under the challenge's names: the FGONG
    file and YREC's profile. Returns the model's summary."""
    prof, fgong = last_profile(run_dir, hist)
    out_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy(fgong, out_dir / f"{stem}.fgong")
    shutil.copy(prof, out_dir / f"{stem}.profile")
    header, var = vm.read_fgong(out_dir / f"{stem}.fgong")
    glob = header["glob"]
    row = dict((k, v[-1]) for k, v in hist.items())
    summary = dict(
        file=f"{stem}.fgong", mass_g=glob[0], radius_cm=glob[1], luminosity_cgs=glob[2],
        teff=10.0 ** row["log_Teff"], age_yr=row["star_age"] - zero_age, center_h1=row["center_h1"],
        surface_h1=row["surface_h1"], surface_he4=row["surface_he4"], alpha=star.alpha,
        n_points=header["nn"], miss=miss, comments=comments)
    return summary


def criterion(summary, mass, radius_rsun):
    """The challenge's convergence measure (note, eq. 1) of a model."""
    g_m_r3 = G_NEWTON * summary["mass_g"] / summary["radius_cm"] ** 3
    return abs(1.0 - g_m_r3 / (G_NEWTON * mass * MSUN / (radius_rsun * RSUN) ** 3))


# ---------------------------------------------------------------------
# the stages
# ---------------------------------------------------------------------
def solar_calibration(yrec, out, results):
    """The mixing length that gives the solar radius at 4.57 Gyr after the
    zero-age main sequence (X = 0.7, Z = 0.01715): a secant in alpha."""
    def radius_miss(alpha, tag):
        star = Star(yrec, out, f"suncal_{tag}", 1.0, "m1000", SUN["x"], SUN["z"], alpha)
        model, pre = star.to_zams()
        zero = pre["star_age"][-1]
        run = star.evolve("to_sun", model, dict(max_age=f"{zero + SOLAR_AGE:.13E}"), profiles=False)
        if run["code"] != 0:
            raise RuntimeError(f"solar calibration run failed ({star.work})")
        return run["hist"]["log_R"][-1] * math.log(10.0), star, model, zero, pre

    trials = []
    a0, a1 = 2.00, 2.08
    m0 = radius_miss(a0, "a")[0]
    m1 = radius_miss(a1, "b")[0]
    trials += [(a0, m0), (a1, m1)]
    for n in range(8):
        a2 = a1 - m1 * (a1 - a0) / (m1 - m0)
        m2, star, model, zero, star_pre = radius_miss(a2, f"it{n}")
        trials.append((a2, m2))
        log(f"suncal: alpha = {a2:.6f}, R/Rsun - 1 = {m2:+.2e}")
        if abs(m2) < RADIUS_TOL:
            break
        a0, m0, a1, m1 = a1, m1, a2, m2
    else:
        raise RuntimeError("the solar calibration did not converge")
    # the calibrated model, with its profile and FGONG file, and its track
    run = star.evolve("sun", model, dict(max_age=f"{zero + SOLAR_AGE:.13E}"), profiles=True)
    hist = run["last_hist"]
    track = {k: [v[-1]] for k, v in star_pre.items()}
    append_history(track, run["hist"])
    sun_dir = out / "suncal"
    sun_dir.mkdir(parents=True, exist_ok=True)
    comments = [f"YREC {version()}: solar radius calibration, 1 Msun, X = {SUN['x']}, Z = {SUN['z']}, "
                f"alpha = {a2:.6f}", f"ages count from the deuterium birthline; the track starts at the zero-age main sequence "
                f"(X_c = X_0 - {ZAMS_DX}), age {zero:.6E} yr; the model's age is {SOLAR_AGE:.3E} yr more"]
    write_track(sun_dir / f"{TAG}_suncal.track", track, 1.0, comments)
    summary = export(star, sun_dir, f"{TAG}_100_R01_suncal", run["last_dir"], hist, m2, zero, comments)
    summary["criterion"] = criterion(summary, 1.0, 1.0)
    summary["trials"] = trials
    results["suncal"] = summary
    results["alpha_sun"] = a2
    return a2


def science_track(yrec, out, tag, case, alpha, calibration, radii, turnoff, results, to_tip=False):
    """One science-case track and its comparison models, written under the
    challenge's names (calibration: 'solarcal' or 'teffcal')."""
    star = Star(yrec, out, f"{tag}_{calibration}", case["mass"], case["start"], SCIENCE["x"], SCIENCE["z"], alpha)
    track, points, zero = run_track(star, radii, turnoff, to_tip)
    folder = out / ("solar_calibrated" if calibration == "solarcal" else "RGB_calibrated")
    folder.mkdir(parents=True, exist_ok=True)
    comments = [f"YREC {version()}: {case['mass']} Msun, X = {SCIENCE['x']}, Z = {SCIENCE['z']}, "
                f"alpha = {alpha:.6f} ({calibration})",
                f"ages count from the deuterium birthline; the track starts at the zero-age main sequence "
                f"(X_c = X_0 - {ZAMS_DX}), age {zero:.6E} yr"]
    write_track(folder / f"{TAG}_{tag}_{calibration}.track", track, case["mass"], comments)
    for point, (run_dir, hist, miss) in points.items():
        if point == "CHE":
            stem, radius = f"{TAG}_{tag}_CHE_MSP_{calibration}", None
        else:
            radius = float(point[1:])
            phase = "MSP" if radius < 1.5 else "RGB"
            stem = f"{TAG}_{tag}_R{int(round(radius)):02d}_{phase}_{calibration}"
        summary = export(star, folder, stem, run_dir, hist, miss, zero, comments)
        if radius is not None:
            summary["criterion"] = criterion(summary, case["mass"], radius)
            if summary["criterion"] > CRITERION:
                raise RuntimeError(f"{stem}: convergence criterion {summary['criterion']:.2e}")
        results.setdefault(calibration, {})[stem] = summary
    return track


def teff_calibration(yrec, out, tag, case, alpha_sun, results):
    """The mixing length that gives the challenge's effective temperature
    at the calibration radius on the red-giant branch: a secant in alpha,
    each trial a track from the zero-age main sequence to that radius."""
    radius, target = case["teff"]

    def teff_at_radius(alpha, trial):
        star = Star(yrec, out, f"{tag}_teffcal_{trial}", case["mass"], case["start"], SCIENCE["x"],
                    SCIENCE["z"], alpha)
        _, points, _ = run_track(star, [radius], False)
        _, hist, _ = points[f"R{radius:g}"]
        return 10.0 ** hist["log_Teff"][-1]

    # the first trial is the solar-calibrated track's model, if it was run
    known = results.get("solarcal", {}).get(
        f"{TAG}_{tag}_R{int(round(radius)):02d}_RGB_solarcal")
    a0 = alpha_sun
    t0 = known["teff"] if known else teff_at_radius(a0, "a")
    # d Teff / d alpha on the red-giant branch is about +230 K per unit alpha
    a1 = a0 + (target - t0) / 230.0
    if abs(a1 - a0) < 0.005:
        a1 = a0 + math.copysign(0.005, target - t0 if target != t0 else 1.0)
    t1 = teff_at_radius(a1, "b")
    trials = [(a0, t0), (a1, t1)]
    for n in range(6):
        log(f"{tag} teffcal: alpha = {a1:.6f}, Teff = {t1:.2f} K (target {target:.0f})")
        if abs(t1 - target) < TEFF_TOL:
            break
        a2 = a1 + (target - t1) * (a1 - a0) / (t1 - t0)
        t2 = teff_at_radius(a2, f"it{n}")
        trials.append((a2, t2))
        a0, t0, a1, t1 = a1, t1, a2, t2
    else:
        raise RuntimeError(f"{tag}: the red-giant calibration did not converge")
    results.setdefault("alpha_rgb", {})[tag] = a1
    results.setdefault("teffcal_trials", {})[tag] = trials
    return a1


def version():
    """The YREC that ran: the commit its banner prints (v202602
    (3fa1aaea)), noted by run_yrec; 'unknown' before the first run."""
    return YREC_VERSION.get("commit", "unknown")


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", nargs="+", default=["suncal", "solarcal", "teffcal", "gyre"],
                    choices=["suncal", "solarcal", "teffcal", "gyre"])
    ap.add_argument("--mass", nargs="+", default=list(CASES), choices=list(CASES))
    ap.add_argument("--out", type=pathlib.Path, default=HERE / "output")
    ap.add_argument("--yrec", type=pathlib.Path, default=REPO / "src" / "yrec")
    ap.add_argument("--jobs", type=int, default=4, help="tracks run at once")
    ap.add_argument("--data", type=pathlib.Path, default=HERE / "data" / "aarhus_RG_challenge",
                    help="the challenge repository (the gyre stage takes two ASTEC models from it)")
    ap.add_argument("--alpha", type=float, help="the solar-calibrated mixing length, instead of the suncal stage's")
    ap.add_argument("--fine", action="store_true",
                    help="a resolution test: halve the zoning tolerances and the timestep limits")
    ap.add_argument("--to-tip", action="store_true",
                    help="continue each track up the red-giant branch until YREC stops (helium ignition) or "
                         f"{TIP_TIME_LIMIT} s have passed; the default ends 4%% past the last comparison radius")
    args = ap.parse_args(argv)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if args.fine:
        for key in ("TOL_DM_MAX", "TOL_DL_MAX", "TOL_DP_ENV", "TOL_DP_CZBASE", "TOL_DP_CORE", "TIME_DX_CORE_TOT",
                    "TIME_DX_TOTAL"):
            NUMERICS[key] = f"{0.5 * float(NUMERICS[key]):.6g}"
    results_file = out / "results.json"
    results = json.loads(results_file.read_text()) if results_file.exists() else {}

    def save():
        if version() != "unknown":
            results["yrec"] = version()
        results_file.write_text(json.dumps(results, indent=1, default=str))

    def collect(jobs):
        """Wait for the tracks; one that fails does not lose the others'
        results. Returns the failures' messages."""
        errors = []
        for tag, job in jobs.items():
            try:
                job.result()
            except Exception as e:  # reported at the end
                errors.append(f"{tag}: {e}")
                log(f"FAILED {tag}: {e}")
            save()
        return errors

    failed = []
    if "suncal" in args.stage:
        alpha = solar_calibration(args.yrec, out, results)
        log(f"solar calibration: alpha = {alpha:.6f}, L/Lsun = "
            f"{results['suncal']['luminosity_cgs'] / LSUN:.4f}, Teff = {results['suncal']['teff']:.1f} K")
        save()
    alpha_sun = args.alpha or results.get("alpha_sun")
    if alpha_sun is None:
        raise SystemExit("run the suncal stage first (or give --alpha)")
    results["alpha_sun"] = alpha_sun

    if "solarcal" in args.stage:
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            jobs = {tag: pool.submit(science_track, args.yrec, out, tag, CASES[tag], alpha_sun, "solarcal",
                                     CASES[tag]["radii"], CASES[tag]["turnoff"], results, args.to_tip)
                    for tag in args.mass}
            failed += collect(jobs)

    if "teffcal" in args.stage:
        def one(tag):
            alpha = teff_calibration(args.yrec, out, tag, CASES[tag], alpha_sun, results)
            science_track(args.yrec, out, tag, CASES[tag], alpha, "teffcal", CASES[tag]["rgb_radii"], False,
                          results, args.to_tip)
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            failed += collect({tag: pool.submit(one, tag) for tag in args.mass})

    if "gyre" in args.stage and not os.environ.get("GYRE_DIR"):
        log("GYRE_DIR is not set: the gyre stage is skipped")
    elif "gyre" in args.stage:
        import frequencies
        frequencies.run_all(out, results, log)
        frequencies.run_reference(args.data, out, log)
        save()
    save()
    for line in failed:
        print("FAILED", line)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
