"""Helioseismic benchmark of YREC's standard solar models.

Runs the calibrated standard solar model (and, for comparison, the
testsuite's solar model, which adds core overshoot, and the solar model
without diffusion) to the solar age, computes its p modes with GYRE, and
compares the model with the Sun as standard-solar-model papers do:

  1. the global quantities: L, R, Teff, the surface Z/X, the surface helium
     Y_s and the depth of the convection zone R_cz/R, against their
     helioseismic values;
  2. the sound speed c(r) and the density rho(r) against the inversion of
     BiSON-13 frequencies (Basu et al. 2009, table 3): (c_sun -
     c_model)/c_model and (rho_sun - rho_model)/rho_model at the inversion's
     radii, and their rms; the sound speed also against the SOHO/MDI
     inversion (Rhodes et al. 1997);
  3. the low-degree (l = 0..3) mode frequencies against BiSON's, before and
     after the Ball & Gizon (2014) two-term correction for the near-surface
     layers that no 1D model gets right;
  4. the separation ratios r01, r10 and r02 (Roxburgh & Vorontsov 2003),
     which are nearly insensitive to those layers and probe the core;
  5. optionally, with --model-s, Christensen-Dalsgaard et al.'s (1996) Model
     S as a reference curve.

--figure12 instead runs the eleven testsuite solar models of the YREC
release paper's Figure 12 (sound speed only, in parallel) and draws that
figure's four panels with the current code.

Usage (from anywhere; GYRE for steps 3 and 4):

    export GYRE_DIR=/path/to/gyre
    python3 run_benchmark.py                      # the three decks
    python3 run_benchmark.py --deck gs            # the calibrated one only
    python3 run_benchmark.py --model-s fgong.l5bi.d.15
    python3 run_benchmark.py --figure12 --jobs 6  # the release paper's Figure 12

The computation needs only the Python standard library (it reuses
src/tools/validate_model.py); the figures need matplotlib and are skipped
without it. Everything is written to ./output (or --out): summary.txt,
results.json, one table per comparison, and the figures.

The observed data and their sources are in validation/solar/ (each file's
header says where its numbers come from and how they were checked).
"""
import argparse
import bisect
import concurrent.futures
import json
import math
import pathlib
import shutil
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "src" / "tools"))
import validate_model as vm  # noqa: E402

DATA = REPO / "validation" / "solar"

EX = "examples/run_standard_solar_model/"
TS = "testsuite/"
# name: (label, the deck's files relative to the repository)
DECKS = {
    # the benchmark's three
    "gs": ("calibrated SSM", [EX + "Test_solar_GS_norot_gray_OPALSCV_SF2_GS98_OP_CF10.nml1",
                              EX + "Test_solar_GS_norot_gray_OPALSCV_SF2_GS98_OP_CF10.nml2"]),
    "dif": ("testsuite SSM (core overshoot)", [TS + "Test_solarGS98_dif.inlist"]),
    "nogs": ("no diffusion", [EX + "Test_solar_noGS_norot.nml1", EX + "Test_solar_noGS_norot.nml2"]),
    # the rest of the release paper's Figure 12 (its legend's names)
    "base": ("base", [TS + "Test_solarGS98_base.inlist"]),
    "difrot": ("diff. + rot.", [TS + "Test_solarGS98_difrotmixper18p4d1p0.inlist"]),
    "sf3": ("SF3", [TS + "Test_solarGS98_SF3.inlist"]),
    "yaleeos": ("Yale EoS", [TS + "Test_solarGS98_yaleeos.inlist"]),
    "allard": ("Allard SBC", [TS + "Test_solarGS98_allard.inlist"]),
    "kurucz": ("Kurucz SBC", [TS + "Test_solarGS98_kurucz.inlist"]),
    "aag21": ("AAG21", [TS + "Test_solarAAG21_dif.inlist"]),
    "m22m": ("M22M", [TS + "Test_solarM22M_dif.inlist"]),
    "fastrot": ("fast rot.", [TS + "Test_solarGS98_difrotmixper18p4d0p1.inlist"]),
    "solidrot": ("solid body rot.", [TS + "Test_solarGS98_difrotmixsolidper18p4d1p0.inlist"]),
}
BENCHMARK = ["gs", "dif", "nogs"]

# The release paper's Figure 12: its panels, each (deck, legend, colour, line style).
FIGURE12 = [
    [("base", "base", "#2b3a7a", "-"), ("dif", "diff.", "#5b7a2e", "-"),
     ("difrot", "diff. + rot.", "#7a2b2b", "-")],
    [("base", "base", "#2b3a7a", "-"), ("sf3", "SF3", "#2b3a7a", "--"),
     ("yaleeos", "Yale EoS", "#5b6fd6", ":"), ("allard", "Allard SBC", "#8d9be0", "--"),
     ("kurucz", "Kurucz SBC", "#8d9be0", "-")],
    [("dif", "diff.", "#5b7a2e", "-"), ("aag21", "AAG21", "#8fae5a", "--"),
     ("m22m", "M22M", "#a9c97a", "-")],
    [("difrot", "diff. + rot.", "#7a2b2b", "-"), ("fastrot", "fast rot.", "#c0504d", "--"),
     ("solidrot", "solid body rot.", "#e08080", "-")],
]

# The Sun. Sources: validation/solar/ and docs/PHYSICS_VALIDATION.md ("Sources").
SUN = {
    "L_cgs": 3.828e33,             # IAU 2015 Resolution B3 (nominal)
    "R_cm": 6.957e10,              # the same
    "Teff_K": 5772.0,              # the same
    "Z_over_X": 0.02292,           # GS98, the calibration's target (the release paper's)
    "R_cz": (0.713, 0.001),        # Basu & Antia 1997, MNRAS 287, 189
    "Y_s": (0.2485, 0.0035),       # Basu & Antia 2004, ApJ 606, L85 (as Serenelli et al. 2009 quote it)
}

# Published standard solar models with the GS98 mixture, for the summary
# (checked against the papers: docs/PHYSICS_VALIDATION.md, "Sources").
LITERATURE = [
    ("Serenelli et al. 2009 (GS98)", 0.713, 0.2423, 0.0010),
    ("Bahcall, Serenelli & Basu 2005, BS05(OP)", 0.7138, 0.243, 0.00097),
]

# GYRE's scans: p modes of l = 0..3 between these frequencies (uHz)
SCAN = (800.0, 4300.0, 500)
# the Ball & Gizon (2014) correction's frequency scale (uHz): it only
# scales the coefficients
NU_AC = 5000.0


# ---------------------------------------------------------------------
# small numerics (the standard library only)
# ---------------------------------------------------------------------
def interp(x0, xs, ys, log=False):
    """ys at x0, linear in xs (ascending); log: linear in log y."""
    j = bisect.bisect_left(xs, x0)
    j = min(max(j, 1), len(xs) - 1)
    t = (x0 - xs[j - 1]) / (xs[j] - xs[j - 1])
    if log:
        return math.exp(math.log(ys[j - 1]) + t * (math.log(ys[j]) - math.log(ys[j - 1])))
    return ys[j - 1] + t * (ys[j] - ys[j - 1])


def rms(values):
    return math.sqrt(sum(v * v for v in values) / len(values)) if values else float("nan")


def data_rows(name):
    return [[float(x) for x in line.split()] for line in (DATA / name).read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def solve(a, b):
    """x with a x = b (Gaussian elimination with partial pivoting)."""
    n = len(b)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(m[r][c]))
        m[c], m[p] = m[p], m[c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            for k in range(c, n + 1):
                m[r][k] -= f * m[c][k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        x[r] = (m[r][n] - sum(m[r][k] * x[k] for k in range(r + 1, n))) / m[r][r]
    return x


# ---------------------------------------------------------------------
# the inversions: (r/R, solar value, its error, half the kernel width or 0)
# ---------------------------------------------------------------------
def inversions():
    basu = data_rows("sound_speed_density_basu2009.txt")
    mdi = data_rows("sound_speed_mdi.txt")
    return {
        "c_basu2009": [(r[0], r[1], r[2], 0.0) for r in basu],
        "rho_basu2009": [(r[3], r[4], r[5], 0.0) for r in basu],
        "c_mdi1997": [(r[0], r[1], r[2], r[3] / 2) for r in mdi],
    }


INVERSION_TITLE = {
    "c_basu2009": "BiSON-13 inversion (Basu et al. 2009)",
    "rho_basu2009": "BiSON-13 inversion (Basu et al. 2009)",
    "c_mdi1997": "MDI inversion (Rhodes et al. 1997)",
}


def differences(x, y, rows, log=False):
    """(sun - model)/model at the inversion's radii: (r, difference, its
    error, half width)."""
    out = []
    for r0, sun, sigma, half in rows:
        mv = interp(r0, x, y, log=log)
        out.append((r0, (sun - mv) / mv, sigma / mv, half))
    return out


def stats(rows, lo=0.1, hi=0.95):
    inner = [d for r0, d, _s, _h in rows if lo <= r0 <= hi]
    return {"rms_0.1_0.95": rms(inner), "max_abs_0.1_0.95": max(abs(d) for d in inner),
            "rms_all": rms([d for _r, d, _s, _h in rows]), "n_points": len(rows)}


# ---------------------------------------------------------------------
# the model
# ---------------------------------------------------------------------
def deck_text(files, work):
    """The deck as one inlist: a legacy .nml1/.nml2 pair is converted."""
    if len(files) == 1:
        return (REPO / files[0]).read_text()
    out = work / "inlist_converted"
    r = subprocess.run([sys.executable, "-I", str(REPO / "src" / "tools" / "upgrade_inlist.py"),
                        *[str(REPO / f) for f in files], "-o", str(out)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stdout + r.stderr)
    return out.read_text()


def run_model(yrec, files, work):
    """Run the deck to the solar age; its last model's history row, pulse
    file (GYRE text format) and profile."""
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    out = vm.run_with_final_profile(yrec, work / "run", deck_text(files, work), pulse_formats=("GYRE",))
    _, hist = vm.read_mesa_table(out["history"] / "history.data")
    header, cols = vm.read_gyre_text(out["GYRE"] / "profile1.data.GYRE")
    return {"hist": {k: v[-1] for k, v in hist.items()}, "header": header, "cols": cols,
            "pulse": out["GYRE"] / "profile1.data.GYRE"}


def global_quantities(m):
    h, hdr = m["hist"], m["header"]
    r_cz = h["cz_bot_radius"] / 10.0 ** h["log_R"]   # both in Rsun
    return {
        "age_yr": h["star_age"],
        "L/Lsun": hdr["L_star"] / SUN["L_cgs"],
        "R/Rsun": hdr["R_star"] / SUN["R_cm"],
        "Teff_K": 10.0 ** h["log_Teff"],
        "Z/X_surface": h["surface_z_div_x"],
        "Y_surface": h["surface_he4"],
        "R_cz/R": r_cz,
        "R_cz_sigma": (r_cz - SUN["R_cz"][0]) / SUN["R_cz"][1],
        "Y_surface_sigma": (h["surface_he4"] - SUN["Y_s"][0]) / SUN["Y_s"][1],
    }


def profile_arrays(cols, r_star):
    """r/R, c and rho of a model (centre outward, the centre point dropped)."""
    x, c, rho = [], [], []
    for r, g1, p, d in zip(cols["r"], cols["Gamma_1"], cols["P"], cols["rho"]):
        if r <= 0.0:
            continue
        x.append(r / r_star)
        c.append(math.sqrt(g1 * p / d))
        rho.append(d)
    return x, c, rho


def model_s_arrays(path):
    header, var = vm.read_fgong(path)
    mdl = vm.fgong_model(header, var)
    return profile_arrays(mdl, header["glob"][1])


def structure_differences(x, c, rho):
    inv = inversions()
    return {"c_basu2009": differences(x, c, inv["c_basu2009"]),
            "rho_basu2009": differences(x, rho, inv["rho_basu2009"], log=True),
            "c_mdi1997": differences(x, c, inv["c_mdi1997"])}


# ---------------------------------------------------------------------
# the frequencies
# ---------------------------------------------------------------------
def observed_modes():
    return {(int(l), int(n)): (nu, s) for n, l, nu, s in data_rows("bison_l0_3.txt")}


def model_modes(m, work):
    """{(l, n): (frequency uHz, E_norm)} of the model's p modes (GYRE)."""
    lo, hi, nf = SCAN
    cols = vm.run_gyre(m["pulse"], "GYRE", work / "gyre", [(l, "LINEAR", lo, hi, nf) for l in range(4)],
                       tag="p")
    return {(int(l), int(n)): (f, e) for l, n, f, e in
            zip(cols["l"], cols["n_pg"], cols["Re(freq)"], cols["E_norm"]) if n > 0}


def surface_corrected(obs, mdl):
    """The Ball & Gizon (2014) combined correction fitted to all observed
    modes, weighted by the observed errors: nu_obs - nu_model =
    (a_m1 (nu/nu_ac)^-1 + a_3 (nu/nu_ac)^3)/E, E the mode's inertia
    (GYRE's E_norm). Returns (a_m1, a_3), and per mode the raw and the
    corrected differences."""
    keys = sorted(k for k in obs if k in mdl)
    basis, resid, w = [], [], []
    for k in keys:
        nu, e = mdl[k]
        basis.append(((nu / NU_AC) ** -1 / e, (nu / NU_AC) ** 3 / e))
        resid.append(obs[k][0] - nu)
        w.append(1.0 / obs[k][1] ** 2)
    ata = [[sum(wi * b[i] * b[j] for wi, b in zip(w, basis)) for j in range(2)] for i in range(2)]
    atb = [sum(wi * b[i] * r for wi, b, r in zip(w, basis, resid)) for i in range(2)]
    a = solve(ata, atb)
    rows = []
    for k, b, r in zip(keys, basis, resid):
        corr = a[0] * b[0] + a[1] * b[1]
        rows.append((k[0], k[1], obs[k][0], obs[k][1], mdl[k][0], r, r - corr))
    return a, rows


def ratio_functions():
    """The separation ratios as functions of a {(l, n): nu} table, with the
    modes each needs (Roxburgh & Vorontsov 2003, A&A 411, 215)."""
    def r01(n):
        need = [(0, n - 1), (1, n - 1), (0, n), (1, n), (0, n + 1)]
        def f(v):
            d = (v[(0, n - 1)] - 4 * v[(1, n - 1)] + 6 * v[(0, n)] - 4 * v[(1, n)] + v[(0, n + 1)]) / 8.0
            return d / (v[(1, n)] - v[(1, n - 1)])
        return need, f

    def r10(n):
        need = [(1, n - 1), (0, n), (1, n), (0, n + 1), (1, n + 1)]
        def f(v):
            d = -(v[(1, n - 1)] - 4 * v[(0, n)] + 6 * v[(1, n)] - 4 * v[(0, n + 1)] + v[(1, n + 1)]) / 8.0
            return d / (v[(0, n + 1)] - v[(0, n)])
        return need, f

    def r02(n):
        need = [(0, n), (2, n - 1), (1, n), (1, n - 1)]
        def f(v):
            return (v[(0, n)] - v[(2, n - 1)]) / (v[(1, n)] - v[(1, n - 1)])
        return need, f

    return {"r01": r01, "r10": r10, "r02": r02}


def separation_ratios(obs, mdl):
    """Per ratio and order: (n, the observed frequency of the ratio's
    central mode: l = 1 for r10, l = 0 for r01 and r02; observed, its
    error, model). The error is the observed errors propagated linearly, as if
    uncorrelated (the ratios of neighbouring orders share modes, so they
    are correlated: the chi^2 below is a guide, not a fit statistic)."""
    obs_nu = {k: v[0] for k, v in obs.items()}
    mdl_nu = {k: v[0] for k, v in mdl.items()}
    out = {}
    for name, make in ratio_functions().items():
        rows = []
        for n in range(5, 30):
            need, f = make(n)
            if not all(k in obs_nu and k in mdl_nu for k in need):
                continue
            value = f(obs_nu)
            var = 0.0
            for k in need:
                bumped = dict(obs_nu)
                h = 1.0e-3
                bumped[k] = obs_nu[k] + h
                var += ((f(bumped) - value) / h * obs[k][1]) ** 2
            centre = (1, n) if name == "r10" else (0, n)
            rows.append((n, obs_nu[centre], value, math.sqrt(var), f(mdl_nu)))
        out[name] = rows
    return out


# ---------------------------------------------------------------------
# the benchmark of one deck
# ---------------------------------------------------------------------
def benchmark(name, yrec, outdir, model_s, frequencies=True):
    label, files = DECKS[name]
    work = outdir / name
    print(f"[{name}] running {label} ...", flush=True)
    m = run_model(yrec, files, work)
    res = {"label": label, "deck": files, "global": global_quantities(m)}
    x, c, rho = profile_arrays(m["cols"], m["header"]["R_star"])

    struct = structure_differences(x, c, rho)
    res["structure"] = {k: stats(v) for k, v in struct.items()}
    with open(work / "structure.txt", "w") as f:
        f.write("# (sun - model)/model at each inversion's radii: inversion, r/R, difference, its error\n")
        for k, rows in struct.items():
            for r0, d, s, _h in rows:
                f.write("%s %.5f %12.5e %11.4e\n" % (k, r0, d, s))

    if model_s is not None:
        xs, c_s, rho_s = model_s
        dc = [(xx, interp(xx, x, c) / interp(xx, xs, c_s) - 1.0) for xx in xs if 0.05 <= xx <= 0.98]
        dr = [(xx, interp(xx, x, rho, log=True) / interp(xx, xs, rho_s, log=True) - 1.0)
              for xx in xs if 0.05 <= xx <= 0.98]
        res["vs_model_s"] = {"dc_over_c_rms": rms([d for _x, d in dc]),
                             "drho_over_rho_rms": rms([d for _x, d in dr])}

    freq = ratios = None
    if not frequencies:
        pass
    elif vm.gyre_program() is None:
        print(f"[{name}] GYRE_DIR not set: frequencies skipped", flush=True)
    else:
        print(f"[{name}] GYRE ...", flush=True)
        obs, mdl = observed_modes(), model_modes(m, work)
        (a_m1, a_3), freq = surface_corrected(obs, mdl)
        chi2_cor = sum((r[6] / r[3]) ** 2 for r in freq)
        low = [r[4] / r[2] - 1.0 for r in freq if r[0] == 0 and 6 <= r[1] <= 10]
        res["frequencies"] = {
            "n_modes": len(freq), "missing_in_model": [list(k) for k in sorted(obs) if k not in mdl],
            # a mislabelled order would show as a difference of about a large separation
            "largest_raw_difference_uHz": max(abs(r[5]) for r in freq),
            "raw_rms_uHz": rms([r[5] for r in freq]),
            "corrected_rms_uHz": rms([r[6] for r in freq]),
            "chi2_per_dof_corrected": chi2_cor / (len(freq) - 2),
            "ball_gizon_a_minus1_uHz": a_m1, "ball_gizon_a3_uHz": a_3,
            "radial_n6_10_relative": [min(low), max(low)],
        }
        with open(work / "frequencies.txt", "w") as f:
            f.write("# l  n  nu_obs  sigma  nu_model  obs-model  obs-model-surface_term   (uHz; BiSON)\n")
            for r in freq:
                f.write("%d %2d %10.3f %6.3f %10.3f %9.3f %9.3f\n" % r)
        ratios = separation_ratios(obs, mdl)
        res["ratios"] = {}
        with open(work / "ratios.txt", "w") as f:
            f.write("# ratio  n  nu_obs(central mode: l=1 for r10, l=0 otherwise)  observed  sigma  model"
                    "  (model-obs)/sigma\n")
            for rname, rows in ratios.items():
                z = [(mv - ov) / s for _n, _nu, ov, s, mv in rows]
                res["ratios"][rname] = {
                    "n_orders": len(rows), "chi2_per_point": sum(v * v for v in z) / len(z),
                    "mean_model_minus_obs": sum(mv - ov for _n, _nu, ov, _s, mv in rows) / len(rows)}
                for (n, nu, ov, s, mv), zz in zip(rows, z):
                    f.write("%s %2d %10.3f %.6f %.6f %.6f %8.2f\n" % (rname, n, nu, ov, s, mv, zz))
    print(f"[{name}] done", flush=True)
    return res, {"structure": struct, "freq": freq, "ratios": ratios}


# ---------------------------------------------------------------------
# the summary and the figures
# ---------------------------------------------------------------------
def summary_text(results):
    lines = ["Helioseismic benchmark of YREC's standard solar models", ""]
    g = lambda r, k: r["global"][k]  # noqa: E731
    names = list(results)
    lines += [f"  {n}: {results[n]['label']} ({', '.join(results[n]['deck'])})" for n in names] + [""]
    w = 36
    head = "".ljust(w) + "".join(n.rjust(20) for n in names) + "   Sun"
    lines += [head, "-" * len(head)]

    def row(title, fn, sun=""):
        lines.append(title.ljust(w) + "".join(fn(results[n]).rjust(20) for n in names) + "   " + sun)

    st = lambda r, k, s: r["structure"][k][s]  # noqa: E731
    row("age (Gyr)", lambda r: "%.4f" % (g(r, "age_yr") / 1e9), "4.568")
    row("L/Lsun - 1", lambda r: "%+.2e" % (g(r, "L/Lsun") - 1))
    row("R/Rsun - 1", lambda r: "%+.2e" % (g(r, "R/Rsun") - 1))
    row("Teff (K)", lambda r: "%.1f" % g(r, "Teff_K"), "5772")
    row("surface Z/X", lambda r: "%.5f" % g(r, "Z/X_surface"), "0.02292 (GS98)")
    row("surface Y", lambda r: "%.4f (%+.1fs)" % (g(r, "Y_surface"), g(r, "Y_surface_sigma")),
        "0.2485 +- 0.0035")
    row("R_cz/R", lambda r: "%.4f (%+.1fs)" % (g(r, "R_cz/R"), g(r, "R_cz_sigma")), "0.713 +- 0.001")
    row("dc/c rms 0.1-0.95 R, BiSON-13", lambda r: "%.2e" % st(r, "c_basu2009", "rms_0.1_0.95"))
    row("  max |dc/c|", lambda r: "%.2e" % st(r, "c_basu2009", "max_abs_0.1_0.95"))
    row("drho/rho rms 0.1-0.95 R, BiSON-13", lambda r: "%.2e" % st(r, "rho_basu2009", "rms_0.1_0.95"))
    row("  max |drho/rho|", lambda r: "%.2e" % st(r, "rho_basu2009", "max_abs_0.1_0.95"))
    row("dc/c rms 0.1-0.95 R, MDI 1997", lambda r: "%.2e" % st(r, "c_mdi1997", "rms_0.1_0.95"))
    if all("vs_model_s" in results[n] for n in names):
        row("c vs Model S, rms", lambda r: "%.2e" % r["vs_model_s"]["dc_over_c_rms"])
        row("rho vs Model S, rms", lambda r: "%.2e" % r["vs_model_s"]["drho_over_rho_rms"])
    if all("frequencies" in results[n] for n in names):
        fq = lambda r, k: r["frequencies"][k]  # noqa: E731
        row("modes compared (l = 0..3)", lambda r: "%d" % fq(r, "n_modes"))
        row("nu obs-model rms, raw (uHz)", lambda r: "%.2f" % fq(r, "raw_rms_uHz"))
        row("  after surface term (uHz)", lambda r: "%.3f" % fq(r, "corrected_rms_uHz"))
        row("  chi2/dof after surface term", lambda r: "%.1f" % fq(r, "chi2_per_dof_corrected"))
        row("nu(l=0, n=6..10) model/obs - 1", lambda r: "%+.1e..%+.1e" % tuple(fq(r, "radial_n6_10_relative")))
        for rn in ("r01", "r10", "r02"):
            row(f"{rn}: mean model-obs", lambda r, rn=rn: "%+.2e" % r["ratios"][rn]["mean_model_minus_obs"])
            row(f"{rn}: chi2 per point", lambda r, rn=rn: "%.1f" % r["ratios"][rn]["chi2_per_point"])
    lines += ["", "Published GS98 standard solar models (against their own inversions):"]
    for name, rcz, ys, crms in LITERATURE:
        lines.append(f"  {name}: R_cz/R = {rcz}, Y_s = {ys}, dc/c rms = {crms}")
    lines += ["", "dc/c = (c_sun - c_model)/c_model, drho/rho likewise; s = the observed 1-sigma.",
              "The frequency chi2 uses BiSON's errors (0.002 to 0.3 uHz), far below any model's",
              "systematic error, so its size is expected; the ratios' chi2 treats neighbouring",
              "ratios as independent although they share modes."]
    return "\n".join(lines) + "\n"


def _pyplot():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        return plt
    except ImportError:
        print("matplotlib not found: no figures", flush=True)
        return None


COLORS = {"gs": "#1f77b4", "dif": "#2ca02c", "nogs": "#d62728"}


def plots(results, tables, outdir, model_s_struct):
    plt = _pyplot()
    if plt is None:
        return
    for key, ylabel, fname in (
            ("c_basu2009", r"$(c_\odot - c_{\rm model})/c_{\rm model}$", "sound_speed.png"),
            ("rho_basu2009", r"$(\rho_\odot - \rho_{\rm model})/\rho_{\rm model}$", "density.png"),
            ("c_mdi1997", r"$(c_\odot - c_{\rm model})/c_{\rm model}$", "sound_speed_mdi.png")):
        fig, ax = plt.subplots(figsize=(7, 4.2))
        for name, t in tables.items():
            rows = t["structure"][key]
            ax.errorbar([r[0] for r in rows], [r[1] for r in rows], yerr=[r[2] for r in rows],
                        xerr=[r[3] for r in rows] if any(r[3] for r in rows) else None,
                        fmt="o-", ms=3, lw=0.8, color=COLORS.get(name), label=results[name]["label"])
        if model_s_struct is not None:
            rows = model_s_struct[key]
            ax.plot([r[0] for r in rows], [r[1] for r in rows], "k--", lw=1, label="Model S")
        ax.axhline(0, color="0.6", lw=0.6)
        ax.axvline(0.713, color="0.6", lw=0.6, ls=":")
        ax.set_xlim(0, 1)
        ax.set_xlabel("r / R")
        ax.set_ylabel(ylabel)
        ax.set_title(("Sound speed" if key.startswith("c_") else "Density") + " against the "
                     + INVERSION_TITLE[key], fontsize=10)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(outdir / fname, dpi=150)
        plt.close(fig)

    if any(t["freq"] is not None for t in tables.values()):
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
        marks = {0: "o", 1: "s", 2: "^", 3: "D"}
        for name, t in tables.items():
            if t["freq"] is None:
                continue
            for l in range(4):
                rows = [r for r in t["freq"] if r[0] == l]
                axes[0].plot([r[2] for r in rows], [r[5] for r in rows], marks[l], ms=3, color=COLORS.get(name),
                             label=results[name]["label"] if l == 0 else None)
                axes[1].plot([r[2] for r in rows], [r[6] for r in rows], marks[l], ms=3, color=COLORS.get(name))
        for a, title in zip(axes, ["raw", "after the Ball & Gizon (2014) surface term"]):
            a.axhline(0, color="0.6", lw=0.6)
            a.set_xlabel(r"$\nu_{\rm obs}$ ($\mu$Hz)")
            a.set_title(title, fontsize=10)
        axes[0].set_ylabel(r"$\nu_{\rm obs} - \nu_{\rm model}$ ($\mu$Hz)")
        axes[0].legend(fontsize=8)
        fig.suptitle("BiSON l = 0-3 (circle, square, triangle, diamond)", fontsize=10)
        fig.tight_layout()
        fig.savefig(outdir / "frequencies.png", dpi=150)
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
        first = next(t for t in tables.values() if t["freq"] is not None)
        for a, keys in zip(axes, (("r01", "r10"), ("r02",))):
            for k in keys:
                rows = first["ratios"][k]
                a.errorbar([r[1] for r in rows], [r[2] for r in rows], yerr=[r[3] for r in rows],
                           fmt="o" if k != "r10" else "s", ms=3, color="k", mfc="none", lw=0.8,
                           label=f"BiSON {k}")
            for name, t in tables.items():
                if t["freq"] is None:
                    continue
                for k in keys:
                    a.plot([r[1] for r in t["ratios"][k]], [r[4] for r in t["ratios"][k]], "-",
                           color=COLORS.get(name), lw=1, label=results[name]["label"] if k == keys[0] else None)
            a.set_xlabel(r"$\nu$ of the central mode ($\mu$Hz)")
            a.legend(fontsize=7)
        axes[0].set_ylabel("r01, r10")
        axes[1].set_ylabel("r02")
        fig.suptitle("Separation ratios (Roxburgh & Vorontsov 2003)", fontsize=10)
        fig.tight_layout()
        fig.savefig(outdir / "ratios.png", dpi=150)
        plt.close(fig)
    print(f"figures in {outdir}", flush=True)


def plot_figure12(tables, outdir, key="c_basu2009"):
    """The release paper's Figure 12 (its four panels and legends) from the
    current code's models; key picks the inversion (or the density)."""
    plt = _pyplot()
    if plt is None:
        return
    fig, axes = plt.subplots(4, 1, figsize=(5.2, 11), sharex=True)
    for ax, panel in zip(axes, FIGURE12):
        for name, legend, color, style in panel:
            rows = tables[name]["structure"][key]
            ax.plot([r[0] for r in rows], [r[1] for r in rows], style, color=color, lw=1.6, label=legend)
        ax.axhline(0, color="0.75", lw=1, ls="--")
        ax.set_ylabel(r"$\delta c/c$" if key.startswith("c_") else r"$\delta\rho/\rho$")
        ax.legend(fontsize=7, loc="upper left" if ax is not axes[-1] else "lower left", frameon=False)
    axes[-1].set_xlim(0, 1)
    axes[-1].set_xlabel(r"$r/R_\odot$")
    axes[0].set_title(f"YREC {_commit()}: against the " + INVERSION_TITLE[key], fontsize=9)
    fig.tight_layout()
    fname = {"c_basu2009": "figure12.png", "c_mdi1997": "figure12_mdi.png",
             "rho_basu2009": "figure12_density.png"}[key]
    fig.savefig(outdir / fname, dpi=150)
    plt.close(fig)


def _commit():
    return subprocess.run(["git", "-C", str(REPO), "describe", "--always", "--dirty"],
                          capture_output=True, text=True).stdout.strip()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--deck", nargs="+", choices=list(DECKS), default=None,
                    help="which models (default: gs dif nogs; with --figure12 its eleven)")
    ap.add_argument("--figure12", action="store_true",
                    help="the release paper's Figure 12: its eleven decks, structure only")
    ap.add_argument("--frequencies", action="store_true",
                    help="with --figure12: also the frequencies and ratios")
    ap.add_argument("--jobs", type=int, default=1, help="models run at once")
    ap.add_argument("--yrec", default=str(REPO / "src" / "yrec"), help="the yrec executable")
    ap.add_argument("--out", default=None, help="output directory (default ./output or ./output/figure12)")
    ap.add_argument("--model-s", default=None,
                    help="Model S in FGONG (users-phys.au.dk/jcd/solar_models/fgong.l5bi.d.15), optional")
    args = ap.parse_args(argv)
    yrec = pathlib.Path(args.yrec)
    if not yrec.exists():
        sys.exit(f"no yrec at {yrec}: build it first (make -C src)")
    names = args.deck or (sorted({d for p in FIGURE12 for d, *_ in p}, key=list(DECKS).index)
                          if args.figure12 else BENCHMARK)
    outdir = pathlib.Path(args.out or (HERE / "output" / "figure12" if args.figure12 else HERE / "output"))
    outdir.mkdir(parents=True, exist_ok=True)
    model_s = model_s_arrays(args.model_s) if args.model_s else None
    model_s_struct = structure_differences(*model_s) if model_s else None
    frequencies = args.frequencies or not args.figure12

    results, tables = {}, {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = {n: pool.submit(benchmark, n, yrec, outdir, model_s, frequencies) for n in names}
        for n in names:
            results[n], tables[n] = futures[n].result()

    text = f"YREC {_commit()}\n" + summary_text(results)
    if model_s_struct is not None:
        results["model_s"] = {k: stats(v) for k, v in model_s_struct.items()}
        text += ("Model S against the same inversions, rms 0.1-0.95 R: dc/c %.2e (BiSON-13), %.2e (MDI);"
                 " drho/rho %.2e\n" % (results["model_s"]["c_basu2009"]["rms_0.1_0.95"],
                                       results["model_s"]["c_mdi1997"]["rms_0.1_0.95"],
                                       results["model_s"]["rho_basu2009"]["rms_0.1_0.95"]))
    (outdir / "summary.txt").write_text(text)
    (outdir / "results.json").write_text(json.dumps({"commit": _commit(), **results}, indent=1))
    print("\n" + text)
    if args.figure12 and all(d in tables for p in FIGURE12 for d, *_ in p):
        for key in ("c_basu2009", "c_mdi1997", "rho_basu2009"):
            plot_figure12(tables, outdir, key)
        print(f"Figure 12 in {outdir}", flush=True)
    else:
        plots(results, tables, outdir, model_s_struct)


if __name__ == "__main__":
    main()
