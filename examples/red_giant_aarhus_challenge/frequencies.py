"""Adiabatic frequencies of the challenge's models with GYRE.

Paper II (Christensen-Dalsgaard et al. 2020) computed the frequencies of
every code's models with one oscillation code, ADIPLS, after cutting each
model in the atmosphere at the height of the code with the smallest
atmosphere. This module does the same with GYRE: it cuts the FGONG file at
the paper's height (the fobs files' "Model truncated in atmosphere at
r/R ="), takes the paper's outer boundary condition (an isothermal
atmosphere matched at the outermost point: GYRE's 'JCD'), ADIPLS's
dependent variables (variables_set = 'JCD': with GYRE's own, the l = 1
inertias of a red giant come out 35% and more off ADIPLS's on the same
model; with these, within 3%) and Newton's G from the model, and writes
the challenge's fobs format:

    l, order, frequency (microHz), inertia, n_p, n_g

Before that, three things in a YREC file are repaired (truncate_fgong):
the composition jump of the first dredge-up, which YREC's mesh holds in
one interval, is made a true discontinuity (sharpen_discontinuities);
the flat ball of points at the centre is dropped (flat_centre); and after
GYRE the l = 1 orders are counted again (relabel_dipole_orders). Each
docstring says why.

validate_against_adipls() runs GYRE on another code's FGONG file and
compares with that code's fobs file, which measures how far GYRE and
ADIPLS (and their preparation of the model) differ on one model.

Only the Python standard library is needed; GYRE_DIR names the GYRE
installation.
"""
import math
import os
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "src" / "tools"))
import validate_model as vm  # noqa: E402

# Where Paper II cut the models, r/R_phot (the fobs files' headers): the
# solar calibration model, and the red giants by mass.
TRUNCATION = {"suncal": 1.00035, "100": 1.0020, "150": 1.0014, "200": 1.0013, "250": 1.0013}

# The Sun's seismic scaling values Paper II uses (its eqs. 7 and 8); only
# the scan's frequency range depends on them here.
DNU_SUN, NUMAX_SUN, TEFF_SUN = 135.1, 3090.0, 5777.0

FGONG_FORMAT = "(1P,5(X,E26.18E3))"

GYRE_INLIST = """&constants
  G_GRAVITY = {g_newton:.10e}
/
&model
  model_type = 'EVOL'
  file = '{model_file}'
  file_format = 'FGONG'
  data_format = '{data_format}'
/
{modes}
&osc
  outer_bound = 'JCD'
  variables_set = 'JCD'
  inertia_norm = 'BOTH'
/
&rot
/
&num
  diff_scheme = 'COLLOC_GL4'
/
{scans}
&grid
  w_osc = 10
  w_exp = 2
  w_ctr = 10
/
&ad_output
  summary_file = 'summary.txt'
  summary_file_format = 'TXT'
  summary_item_list = 'l,n_pg,n_p,n_g,freq,E_norm'
  freq_units = 'UHZ'
/
&nad_output
/
"""


def flat_centre(header, var):
    """How many of the innermost points of an FGONG file (its last rows)
    form a ball of constant density, U = 4 pi r^3 rho/m = 3 to rounding.
    YREC's innermost shell is a uniform sphere by its central boundary
    condition, and its pulsation files carry 30 more points inside it at
    the same density (docs/bug_sweep.md M416). U must tend to 3 from below
    (Paper II, appendix A.4), which the classification of l = 1 modes
    relies on."""
    mass, count = header["glob"][0], 0
    for i in range(header["nn"] - 1, -1, -1):
        r, lnq, rho = var[0][i], var[1][i], var[4][i]
        if r <= 0.0:
            count += 1
            continue
        u = 4.0 * math.pi * r ** 3 * rho / (mass * math.exp(lnq))
        if u < 3.0 - 1.0e-7:
            break
        count += 1
    return count


def find_jumps(header, var, min_dx=0.003):
    """The composition discontinuities of an FGONG model that sit in one
    mesh interval: rows k (file order, surface first) such that hydrogen
    changes by more than min_dx between rows k and k+1 and is uniform
    outside row k. That is the mark the convective envelope leaves at its
    deepest reach in the first dredge-up."""
    r, x, radius = var[0], var[5], header["glob"][1]
    return [k for k in range(2, header["nn"] - 3)
            if r[k] < 0.5 * radius and x[k + 1] > 0.3 and abs(x[k] - x[k + 1]) > min_dx
            and abs(x[k - 1] - x[k]) < 1.0e-6]


def sharpen_discontinuities(header, var):
    """A model with each jump of find_jumps made a true discontinuity: two
    rows at the middle of the interval, one carrying the outer and one the
    inner side's values (each extrapolated from its own side; m, L, P and
    T continuous), which GYRE treats with jump conditions. The buoyancy
    term A of the four rows at the jump comes from the rows beyond it.

    Why: a jump spread over one mesh interval is only as wide as the
    evolution mesh happens to be there, and the file's A at its two ends
    need not add up to the density jump (YREC writes A from centred
    density differences in radiative shells but from the convective
    gradient in convective ones, so a jump at the base of the convective
    envelope loses half). GYRE takes A as written, and the radial
    frequencies of such a model moved by 4.5e-4 when YREC's mesh was
    refined; with the jump made sharp they move by 1e-5. Paper II's
    preparation for ADIPLS does the equivalent (appendix A.1).
    Returns (header, var, the jumps' r/R)."""
    nn, ivar, radius = header["nn"], header["ivar"], header["glob"][1]
    rows = [[var[c][k] for c in range(ivar)] for k in range(nn)]
    where = []
    for k in sorted(find_jumps(header, var), reverse=True):
        o, i = k, k + 1                      # the jump's outer and inner rows
        r_d = 0.5 * (rows[o][0] + rows[i][0])

        def from_side(near, far):
            """The row at r_d extrapolated from two rows of one side."""
            t = (r_d - rows[near][0]) / (rows[far][0] - rows[near][0])
            new = [rows[near][c] + t * (rows[far][c] - rows[near][c]) for c in range(ivar)]
            for c in (2, 3, 4):              # T, P, rho: in the logarithm
                new[c] = math.exp(math.log(rows[near][c]) + t * (math.log(rows[far][c]) - math.log(rows[near][c])))
            return new

        def clean_a(near, far, r):
            """A at radius r from two rows that do not see the jump."""
            t = (r - rows[near][0]) / (rows[far][0] - rows[near][0])
            return rows[near][14] + t * (rows[far][14] - rows[near][14])

        outer, inner = from_side(o, o - 1), from_side(i, i + 1)
        t = (r_d - rows[i][0]) / (rows[o][0] - rows[i][0])
        for c in (1, 6):                     # ln q and L: continuous
            outer[c] = inner[c] = rows[i][c] + t * (rows[o][c] - rows[i][c])
        for c in (2, 3):                     # T and P: continuous
            outer[c] = inner[c] = math.exp(math.log(rows[i][c]) + t * (math.log(rows[o][c]) - math.log(rows[i][c])))
        outer[0] = inner[0] = r_d
        if ivar > 17:
            outer[17] = inner[17] = radius - r_d
        outer[14], inner[14] = clean_a(o - 1, o - 2, r_d), clean_a(i + 1, i + 2, r_d)
        rows[o][14], rows[i][14] = clean_a(o - 1, o - 2, rows[o][0]), clean_a(i + 1, i + 2, rows[i][0])
        rows[i:i] = [outer, inner]
        where.append(r_d / radius)
    header = dict(header, nn=len(rows))
    return header, [[row[c] for row in rows] for c in range(ivar)], where


def write_fgong(header, var, target):
    """An FGONG file in the high-precision format (ivers 1000 + the
    variable set's number)."""
    def record(values):
        return "".join(f" {v:26.18E}" for v in values)

    with open(target, "w") as f:
        for line in header["text"]:
            f.write(line.rstrip("\n") + "\n")
        ivers = header["ivers"] % 1000 + 1000
        f.write(f"{header['nn']:10d}{header['iconst']:10d}{header['ivar']:10d}{ivers:10d}\n")
        glob = header["glob"]
        for i in range(0, len(glob), 5):
            f.write(record(glob[i:i + 5]) + "\n")
        for k in range(header["nn"]):
            row = [var[c][k] for c in range(header["ivar"])]
            for j in range(0, len(row), 5):
                f.write(record(row[j:j + 5]) + "\n")


def truncate_fgong(source, target, x_max, repair=True):
    """source prepared for GYRE: the points outside x_max R_phot dropped
    and, with repair, the flat central ball dropped (flat_centre; GYRE
    then adds the centre point itself) and the composition jumps made
    sharp (sharpen_discontinuities). Returns (header, outermost r/R, what
    was repaired)."""
    header, var = vm.read_fgong(source)
    radius = header["glob"][1]
    flat = flat_centre(header, var) if repair else 0
    inner = header["nn"] - flat
    keep = [i for i, r in enumerate(var[0]) if r <= x_max * radius * (1.0 + 1.0e-12) and i < inner]
    if not keep:
        raise ValueError(f"{source}: no point inside {x_max} R")
    header = dict(header, nn=len(keep))
    var = [[column[i] for i in keep] for column in var]
    jumps = []
    if repair:
        header, var, jumps = sharpen_discontinuities(header, var)
    write_fgong(header, var, target)
    return header, var[0][0] / radius, dict(flat_centre_points=flat, sharpened_jumps=jumps)


def scaling(mass_g, radius_cm, teff, msun=1.9890e33, rsun=6.95508e10):
    """(delta nu, nu max) in microHz from the scaling relations (Paper II,
    eqs. 7 and 8)."""
    m, r = mass_g / msun, radius_cm / rsun
    return DNU_SUN * math.sqrt(m / r ** 3), NUMAX_SUN * m / r ** 2 / math.sqrt(teff / TEFF_SUN)


def run_gyre(fgong, workdir, scans, timeout=6 * 3600):
    """GYRE on an FGONG file (the high-precision format). scans: a list of
    (l, grid_type, freq_min, freq_max, n_freq) in microHz. Returns the
    modes as dicts (l, n_pg, n_p, n_g, freq, inertia), sorted by l and
    frequency."""
    root = os.environ.get("GYRE_DIR")
    prog = pathlib.Path(root) / "bin" / "gyre" if root else None
    if prog is None or not prog.exists():
        raise RuntimeError("GYRE_DIR does not name a GYRE installation")
    workdir = pathlib.Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    header, _ = vm.read_fgong(fgong)
    modes = "".join(f"&mode\n  l = {l}\n  tag = 's{i}'\n/\n" for i, (l, *_r) in enumerate(scans))
    scan_text = "".join(
        f"&scan\n  grid_type = '{grid}'\n  freq_min = {fmin:.8e}\n  freq_max = {fmax:.8e}\n  n_freq = {n}\n"
        f"  freq_min_units = 'UHZ'\n  freq_max_units = 'UHZ'\n  tag_list = 's{i}'\n/\n"
        for i, (l, grid, fmin, fmax, n) in enumerate(scans))
    (workdir / "gyre.in").write_text(GYRE_INLIST.format(
        g_newton=header["glob"][14], model_file=pathlib.Path(fgong).resolve(), data_format=FGONG_FORMAT,
        modes=modes, scans=scan_text))
    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", "4")
    r = subprocess.run([str(prog), "gyre.in"], cwd=workdir, env=env, capture_output=True, text=True,
                       timeout=timeout)
    (workdir / "gyre.log").write_text(r.stdout + r.stderr)
    if r.returncode != 0 or not (workdir / "summary.txt").exists():
        raise RuntimeError(f"gyre failed in {workdir}:\n" + r.stdout[-1500:] + r.stderr[-800:])
    _, cols = vm.read_gyre_summary(workdir / "summary.txt")
    # GYRE's E_norm is 4 pi times the challenge's inertia (note, appendix
    # A.3; checked against the ADIPLS inertias of the challenge's fobs files)
    out = [dict(l=int(l), n_pg=int(n), n_p=int(p), n_g=int(g), freq=f, inertia=e / (4.0 * math.pi))
           for l, n, p, g, f, e in zip(cols["l"], cols["n_pg"], cols["n_p"], cols["n_g"], cols["Re(freq)"],
                                       cols["E_norm"])]
    out.sort(key=lambda m: (m["l"], m["freq"]))
    return out


def relabel_dipole_orders(modes):
    """Consecutive orders for the l = 1 modes. GYRE counts a dipole mode's
    nodes from the inner turning point outward, and in a red giant, with
    several hundred nodes in the core, its count comes out a small even
    number too high for many modes (on this run's models for up to two
    thirds of them), while the modes themselves are all found. A mixed
    mode's order rises by one from each mode to the next in frequency, so
    the orders are set to rank + offset, with the most common offset of
    GYRE's own labels. On the challenge's ASTEC model this gives ADIPLS's
    orders, and on this run's models it is the offset at which the
    g-dominated modes differ from ASTEC's by the difference in period
    spacing at all frequencies (one order off tilts that by 0.2 to 1%).
    Returns the number of modes whose label changed."""
    dipole = sorted((m for m in modes if m["l"] == 1), key=lambda m: m["freq"])
    if len(dipole) < 20:
        return 0
    counts = {}
    for rank, m in enumerate(dipole):
        counts[m["n_pg"] - rank] = counts.get(m["n_pg"] - rank, 0) + 1
    offset = max(counts, key=counts.get)
    changed = 0
    for rank, m in enumerate(dipole):
        if m["n_pg"] != rank + offset:
            changed += 1
            m["n_pg"] = rank + offset
            m["n_g"] = m["n_p"] - m["n_pg"]
    return changed


def write_fobs(path, modes, comments):
    """The challenge's fobs format (technical note, appendix A.3)."""
    with open(path, "w") as f:
        for line in comments:
            f.write(f"# {line}\n")
        f.write("#\n# l, order, nu (microHz), inertia, nordp, nordg\n#\n")
        for m in modes:
            f.write(f"{m['l']:8d}{m['n_pg']:8d}{m['freq']:16.8E}{m['inertia']:16.8E}{m['n_p']:8d}{m['n_g']:8d}\n")


def read_fobs(path):
    """A fobs file: (truncation r/R or None, list of mode dicts)."""
    truncation, modes = None, []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith("#"):
            found = re.search(r"truncated in atmosphere at r/R =\s*([0-9.]+)", line)
            if found:
                truncation = float(found.group(1))
            continue
        t = line.split()
        if len(t) >= 4:
            modes.append(dict(l=int(t[0]), n_pg=int(t[1]), freq=float(t[2]), inertia=float(t[3]),
                              n_p=int(t[4]) if len(t) > 4 else 0, n_g=int(t[5]) if len(t) > 5 else 0))
    return truncation, modes


def model_frequencies(fgong, workdir, x_max, degrees=(0,), period_spacing=None, repair=True):
    """The frequencies of a model cut at x_max: radial modes from below
    the fundamental to the acoustic cut-off region, and for l > 0 the
    mixed modes between 0.2 and 1.6 nu_max (period_spacing, the l = 1
    asymptotic spacing in s, sets how finely the scan must look)."""
    workdir = pathlib.Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    cut = workdir / "model.fgong"
    header, x_outer, repaired = truncate_fgong(fgong, cut, x_max, repair)
    glob = header["glob"]
    dnu, numax = scaling(glob[0], glob[1], glob[13] if glob[13] > 0.0 else TEFF_SUN)
    scans = []
    for l in degrees:
        if l == 0:
            scans.append((0, "LINEAR", 0.7 * dnu, max(1.75 * numax, 12.0 * dnu), 600))
        else:
            if not period_spacing:
                raise ValueError("the mixed modes' scan needs the period spacing")
            lo, hi = 0.2 * numax, 1.6 * numax
            spacing = period_spacing * math.sqrt(2.0) / math.sqrt(l * (l + 1.0))
            n_modes = (1.0e6 / lo - 1.0e6 / hi) / spacing + (hi - lo) / dnu
            scans.append((l, "INVERSE", lo, hi, int(30 * n_modes) + 500))
    return run_gyre(cut, workdir, scans), x_outer, (dnu, numax), repaired


def validate_against_adipls(fgong, fobs, workdir, repair=True):
    """GYRE against ADIPLS on one model of the challenge: the radial modes
    of fgong (cut where its fobs file says) against fobs's. Returns the
    list of (order, GYRE frequency, ADIPLS frequency, relative difference,
    inertia ratio)."""
    x_max, theirs = read_fobs(fobs)
    ours, _, _, _ = model_frequencies(fgong, workdir, x_max, repair=repair)
    by_order = {m["n_pg"]: m for m in theirs if m["l"] == 0}
    rows = []
    for m in ours:
        if m["l"] == 0 and m["n_pg"] in by_order:
            a = by_order[m["n_pg"]]
            rows.append((m["n_pg"], m["freq"], a["freq"], m["freq"] / a["freq"] - 1.0, m["inertia"] / a["inertia"]))
    return rows


def run_reference(data, out, log=print):
    """The mixed modes of the challenge's ASTEC models at 7 Rsun (1.0 and
    1.5 Msun, solar-calibrated) with GYRE, written to out/reference. The
    mixed-mode figures compare this run with ASTEC, and that needs one
    oscillation code for both: on the same ASTEC model GYRE's and
    ADIPLS's radial-mode inertias agree to 3e-4, but their l = 1 inertias
    differ by factors of 1.3 to 4 and l = 2 by 20%. The ASTEC files are
    taken as written."""
    data, out = pathlib.Path(data), pathlib.Path(out)
    (out / "reference").mkdir(parents=True, exist_ok=True)
    for mass in ("100", "150"):
        fgong = data / "ASTEC" / "solar_calibrated" / f"AST_{mass}_R07_RGB_solarcal.fgong"
        if not fgong.exists():
            log(f"gyre: no {fgong}: the mixed-mode figures will compare with ADIPLS's ASTEC frequencies")
            continue
        header, var = vm.read_fgong(fgong)
        model = vm.fgong_model(header, var)
        # the buoyancy integral without the files' centre point at r = 1e-50
        inner = next(i for i, r in enumerate(model["r"]) if r > 1.0e-7 * header["glob"][1])
        model = {k: v[inner:] for k, v in model.items()}
        spacing = vm.period_spacing(model, model["N2"])
        modes, x_outer, _, _ = model_frequencies(fgong, out / "work" / "gyre" / f"reference_{mass}",
                                                 TRUNCATION[mass], (0, 1, 2), spacing, repair=False)
        relabelled = relabel_dipole_orders(modes)
        write_fobs(out / "reference" / f"AST_{mass}_R07_RGB_solarcal.fobs", modes, [
            f"GYRE frequencies of the challenge's {fgong.name}, as written",
            f"Model truncated in atmosphere at r/R = {TRUNCATION[mass]:11.7f}",
            f"l = 1 orders: consecutive in frequency ({relabelled} relabelled)"])
        log(f"gyre: reference {fgong.name}: {len(modes)} modes")


def run_all(out, results, log=print):
    """The frequencies of every model run_challenge.py exported: radial
    modes of all, and the l = 1 and 2 mixed modes of the solar-calibrated
    7 Rsun models of 1.0 and 1.5 Msun (the models of Paper II's figures
    1 and 2, and 9 to 11)."""
    out = pathlib.Path(out)
    jobs = []
    sun = out / "suncal"
    for f in sorted(sun.glob("*_suncal.fgong")):
        jobs.append((f, TRUNCATION["suncal"], (0,)))
    for folder in ("solar_calibrated", "RGB_calibrated"):
        for f in sorted((out / folder).glob("*_RGB_*.fgong")):
            mass = f.name.split("_")[1]
            mixed = folder == "solar_calibrated" and mass in ("100", "150") and "_R07_" in f.name
            degrees = (0, 1, 2) if mixed else (0,)
            jobs.append((f, TRUNCATION[mass], degrees))
    for fgong, x_max, degrees in jobs:
        period_spacing = None
        if len(degrees) > 1:
            header, var = vm.read_fgong(fgong)
            model = vm.fgong_model(header, var)
            period_spacing = vm.period_spacing(model, model["N2"])
        modes, x_outer, (dnu, numax), repaired = model_frequencies(
            fgong, out / "work" / "gyre" / fgong.stem, x_max, degrees, period_spacing)
        relabelled = relabel_dipole_orders(modes)
        if period_spacing:
            # every mixed mode found: no gap in period wider than the asymptotic spacing allows
            for l in (1, 2):
                periods = sorted(1.0e6 / m["freq"] for m in modes if m["l"] == l)
                widest = max(b - a for a, b in zip(periods, periods[1:]))
                limit = 1.3 * period_spacing * math.sqrt(2.0 / (l * (l + 1.0)))
                if widest > limit:
                    raise RuntimeError(f"{fgong.name}: l = {l} modes are missing (a period gap of {widest:.1f} s)")
        write_fobs(fgong.with_suffix(".fobs"), modes, [
            f"GYRE frequencies of {fgong.name}",
            f"Model truncated in atmosphere at r/R = {x_max:11.7f} (outermost point kept: {x_outer:.7f})",
            "outer boundary: isothermal atmosphere (GYRE 'JCD'); inertia normalized at the photosphere",
            f"flat centre dropped: {repaired['flat_centre_points']} points; composition jumps made sharp at r/R = "
            + (", ".join(f"{x:.5f}" for x in repaired["sharpened_jumps"]) or "none"),
            "l = 1 orders: consecutive in frequency, anchored on GYRE's most common label "
            f"({relabelled} relabelled)" if relabelled else "orders: GYRE's",
            f"Set frequencies with G = {vm.read_fgong(fgong)[0]['glob'][14]:.7E}"])
        n0 = sum(1 for m in modes if m["l"] == 0)
        log(f"gyre: {fgong.name}: {n0} radial modes" + (f", {len(modes) - n0} nonradial" if len(modes) > n0 else "")
            + f" (outermost point r/R = {x_outer:.5f}; "
            + (f"jump made sharp at r/R = {repaired['sharpened_jumps'][0]:.4f}" if repaired["sharpened_jumps"]
               else "no jump") + ")")
        results.setdefault("frequencies", {})[fgong.stem] = dict(
            truncation=x_max, outermost=x_outer, n_radial=n0, n_modes=len(modes),
            dipole_orders_relabelled=relabelled, **repaired)
