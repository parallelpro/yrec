"""Reading the Aarhus Red Giants Challenge's files and computing what its
two papers compare: for every participating code and for this YREC run.

The quantities and their definitions:

  age            the model's age less the track's at X_c = 0.69 (Paper I,
                 section 5.1)
  T_eff          from L and R of the model
  m(He)          the mass coordinate of the largest nuclear energy release
                 (Paper I, table C.2)
  [C/N], [O/Fe]  the surface number ratio C/N and the O abundance against
                 the Grevesse & Noels (1993) mixture at Z = 0.02 (iron
                 does not change)
  Delta nu_fit   the weighted quadratic fit to the radial-mode frequencies
                 (Paper II, appendix A.3)
  nu_max         the scaling relation, Paper II eq. 8
  f_Delta nu     Paper II eq. 10
  Delta nu_as    [2 int_0^R_phot dr/c]^-1, Paper II eq. 4
  Delta Pi_1     2 pi^2 / (sqrt 2 int N dr/r) over the core's g-mode
                 cavity, Paper II eq. 6

check_against_papers() recomputes the papers' tables from the challenge's
own files with this module, which is the test of these definitions.

Needs numpy.
"""
import math
import pathlib
import re
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "src" / "tools"))
import validate_model as vm  # noqa: E402

# The challenge's constants (technical note, section 1), cgs.
MSUN, RSUN, LSUN, G_NEWTON = 1.9890e33, 6.95508e10, 3.846e33, 6.67232e-8
SIGMA_SB = 5.670400e-5
# Paper II's seismic reference values (its eqs. 7 and 8; T_eff,sun is the
# value its table 3 implies)
NUMAX_SUN, TEFF_SUN = 3090.0, 5777.0

# code: (directory, file tag, the papers' plot label)
CODES = {
    "ASTEC": ("ASTEC", "AST", "AST"), "BaSTI": ("BaSTI", "BAS", "BaS"), "CESAM2k": ("CESAM2k", "CES", "CES"),
    "GARSTEC": ("GARSTEC", "GAR", "GAR"), "LPCODE": ("LPCODE", "LPC", "LPC"), "MESA": ("MESA", "MES", "MES"),
    "MONSTAR": ("MONSTAR", "MON", "MON"), "YaPSI": ("YaPSI", "YAP", "YaP"), "YREC": ("YREC", "YRE", "YRE"),
}
REFERENCE = "ASTEC"
OURS = "YREC (this run)"
OURS_TAG = "YRN"

# the comparison points: (mass tag, point), in the papers' order
SOLAR_POINTS = [("100", "R01"), ("100", "CHE"), ("100", "R07"), ("100", "R12"), ("150", "R07"),
                ("150", "R12"), ("200", "R10"), ("250", "R10")]
RGB_POINTS = [("100", "R07"), ("100", "R12"), ("150", "R07"), ("150", "R12"), ("200", "R10"), ("250", "R10")]
MASS = {"100": 1.0, "150": 1.5, "200": 2.0, "250": 2.5}

# Grevesse & Noels (1993): mass fractions of Z (the OPAL GN93hz table)
GN93_C, GN93_N, GN93_O = 0.173285, 0.053152, 0.482273
Z_SCIENCE = 0.02


# ---------------------------------------------------------------------
# files
# ---------------------------------------------------------------------
def point_name(point):
    return {"R01": "R01_MSP", "CHE": "CHE_MSP"}.get(point, f"{point}_RGB")


def find_file(root, tag, stem, suffix):
    """root/<anything>/<tag>_<stem><suffix>, or None."""
    hits = sorted(pathlib.Path(root).glob(f"*/{tag}_{stem}{suffix}"))
    return hits[0] if hits else None


def read_track(path):
    """A track file: the challenge's first 14 columns (note, table 2) as
    arrays, plus any further columns as extra[:, j]."""
    rows = []
    for line in pathlib.Path(path).read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        try:
            rows.append([float(t) for t in line.split()])
        except ValueError:
            continue
    width = min(len(r) for r in rows)
    a = np.array([r[:width] for r in rows])
    names = ["model", "mass", "radius", "teff", "lum", "age", "xc", "yc", "xs", "ys", "mcc", "mce", "rcc", "rce"]
    track = {n: a[:, i] for i, n in enumerate(names)}
    track["extra"] = a[:, 14:]
    return track


def read_fgong(path):
    """An FGONG file as a dict: glob, and the variables as arrays from the
    centre outward (r, m, T, P, rho, X, L, kappa, eps, Gamma_1, grad_ad,
    delta, cp, A = r N^2/g, Z, and where the file has them He3, C12, C13,
    N14, O16)."""
    header, var = vm.read_fgong(path)
    glob = header["glob"]
    v = [np.array(x[::-1], dtype=float) for x in var]
    m = {"glob": glob, "mass": glob[0], "radius": glob[1], "lum": glob[2], "age": glob[12],
         "G": glob[14] if len(glob) > 14 and glob[14] > 0.0 else G_NEWTON, "n": header["nn"]}
    m["r"] = v[0]
    m["m"] = glob[0] * np.exp(np.where(v[1] > -1.0e30, v[1], -np.inf))
    names = {2: "T", 3: "P", 4: "rho", 5: "X", 6: "L", 7: "kappa", 8: "eps", 9: "Gamma_1", 10: "grad_ad",
             11: "delta", 12: "cp", 14: "A", 16: "Z", 20: "He3", 21: "C12", 22: "C13", 23: "N14", 24: "O16"}
    for i, name in names.items():
        if i < len(v):
            m[name] = v[i]
    # a centre-to-surface order, whatever the file's (most are surface first)
    if m["r"][0] > m["r"][-1]:
        for k, x in list(m.items()):
            if isinstance(x, np.ndarray):
                m[k] = x[::-1]
    return m


def read_fobs(path):
    """A fobs file: (truncation r/R or None, array of rows l, order, nu,
    inertia)."""
    truncation, rows = None, []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith("#"):
            found = re.search(r"truncated in atmosphere at r/R =\s*([0-9.]+)", line)
            if found:
                truncation = float(found.group(1))
            continue
        t = line.split()
        if len(t) >= 4:
            rows.append([float(t[0]), float(t[1]), float(t[2]), float(t[3])])
    return truncation, np.array(rows)


def read_colors(path):
    """A BaSTI colour file: log L/Lsun, log Teff, M_B, M_V."""
    rows = []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith("#"):
            continue
        t = line.split()
        if len(t) >= 8:
            rows.append([float(t[2]), float(t[3]), float(t[6]), float(t[7])])
    a = np.array(rows)
    return {"logL": a[:, 0], "logTeff": a[:, 1], "MB": a[:, 2], "MV": a[:, 3]}


# ---------------------------------------------------------------------
# tracks
# ---------------------------------------------------------------------
def zero_age(track, xc=0.69):
    """The age at which the central hydrogen first falls to xc."""
    below = np.nonzero(track["xc"] <= xc)[0]
    if len(below) == 0 or below[0] == 0:
        return track["age"][0]
    j = below[0]
    t = (track["xc"][j - 1] - xc) / (track["xc"][j - 1] - track["xc"][j])
    return track["age"][j - 1] + t * (track["age"][j] - track["age"][j - 1])


def main_sequence_start(track, xc=0.69):
    below = np.nonzero(track["xc"] <= xc)[0]
    return int(below[0]) if len(below) else 0


def crossing_index(track, key, value, start=0, rising=True):
    """(index j, fraction t) of the first crossing of track[key] through
    value after start: the crossing lies between j-1 and j."""
    y = track[key][start:]
    d = (y - value) if rising else (value - y)
    hits = np.nonzero((d[:-1] < 0.0) & (d[1:] >= 0.0))[0]
    if len(hits) == 0:
        return None, None
    j = hits[0] + 1
    return start + j, d[j - 1] / (d[j - 1] - d[j])


def at_crossing(track, j, t, key):
    return track[key][j - 1] + t * (track[key][j] - track[key][j - 1])


def point_on_track(track, mass_tag, point):
    """The track's (age since X_c = 0.69, L, Teff) at a comparison point,
    by interpolation along the track: the first time the radius reaches
    the point's on the way up, or X_c = 1e-5."""
    start = main_sequence_start(track)
    if point == "CHE":
        # in log X_c: the central hydrogen falls by decades per step there
        logx = dict(track, logxc=np.log10(np.clip(track["xc"], 1.0e-30, None)))
        j, t = crossing_index(logx, "logxc", -5.0, start, rising=False)
    else:
        j, t = crossing_index(track, "radius", float(point[1:]) * RSUN, start)
    if j is None:
        return None
    return {"age": at_crossing(track, j, t, "age") - zero_age(track), "lum": at_crossing(track, j, t, "lum"),
            "teff": at_crossing(track, j, t, "teff"), "index": j}


def cut_track(track, mass_tag, beyond=1.04):
    """The track from X_c = 0.69 to just past its last comparison radius
    on the red-giant branch (the papers' diagrams end there)."""
    last = {"100": 12.0, "150": 12.0, "200": 10.0, "250": 10.0}[mass_tag]
    start = main_sequence_start(track)
    j, _ = crossing_index(track, "radius", beyond * last * RSUN, start)
    end = j if j is not None else len(track["age"])
    return {k: v[start:end] for k, v in track.items() if isinstance(v, np.ndarray)}


def bump(track, mass_tag):
    """The red-giant-branch bump of a track: indices of the luminosity
    maximum and the following minimum, or None. Looked for above the
    first comparison radius."""
    start = main_sequence_start(track)
    lo = {"100": 7.0, "150": 7.0, "200": 10.0, "250": 10.0}[mass_tag]
    j, _ = crossing_index(track, "radius", lo * RSUN, start)
    if j is None:
        return None
    lum = track["lum"]
    drops = np.nonzero(np.diff(lum[j:]) < 0.0)[0]
    if len(drops) == 0:
        return None
    top = j + drops[0]
    rises = np.nonzero(np.diff(lum[top:]) > 0.0)[0]
    if len(rises) == 0:
        return None
    return top, top + rises[0]


# ---------------------------------------------------------------------
# models
# ---------------------------------------------------------------------
def teff_of(model):
    return (model["lum"] / (4.0 * math.pi * model["radius"] ** 2 * SIGMA_SB)) ** 0.25


def helium_core_mass(model):
    """m(He)/M: the mass coordinate of the largest energy release."""
    if "eps" not in model:
        return float("nan")
    return float(model["m"][int(np.argmax(model["eps"]))] / model["mass"])


def envelope_index(model):
    """The mesh point at 0.9 R, where the surface composition is read: the
    convective envelope is mixed, and the atmosphere points of the MESA
    files still carry the initial composition."""
    return int(np.argmin(np.abs(model["r"] - 0.9 * model["radius"])))


def surface_abundances(model):
    """([C/N], [O/Fe]) at the surface against GN93 at Z = 0.02, or NaNs
    when the file lacks the abundances."""
    if "O16" not in model:
        return float("nan"), float("nan")
    photo = envelope_index(model)
    c12, c13, n14, o16 = (model[k][photo] for k in ("C12", "C13", "N14", "O16"))
    if min(c12, n14, o16) <= 0.0:
        return float("nan"), float("nan")
    c_over_n = (c12 / 12.0 + max(c13, 0.0) / 13.0) / (n14 / 14.0)
    c_over_n_0 = (GN93_C / 12.011) / (GN93_N / 14.007)
    return math.log10(c_over_n / c_over_n_0), math.log10(o16 / (GN93_O * Z_SCIENCE))


def sound_speed(model):
    return np.sqrt(model["Gamma_1"] * model["P"] / model["rho"])


def brunt_n2(model):
    """N^2 = g A / r from the file's A; 0 at the centre."""
    r, m = model["r"], model["m"]
    with np.errstate(divide="ignore", invalid="ignore"):
        n2 = np.where(r > 0.0, model["A"] * model["G"] * m / r ** 3, 0.0)
    return n2


def asymptotic_delta_nu(model):
    """Delta nu_as in microHz: the sound travel time from the centre to
    the photospheric radius."""
    r, c = model["r"], sound_speed(model)
    inside = r <= model["radius"] * (1.0 + 1e-12)
    r, c = r[inside], c[inside]
    if r[0] > 0.0:
        r, c = np.concatenate([[0.0], r]), np.concatenate([[c[0]], c])
    if r[-1] < model["radius"]:
        r, c = np.concatenate([r, [model["radius"]]]), np.concatenate([c, [c[-1]]])
    travel = np.trapezoid(1.0 / c, r)
    return 1.0e6 / (2.0 * travel)


def period_spacing(model):
    """Delta Pi_1 in s: the buoyancy integral int N dr/r over the
    radiative core, from the centre to the base of the convective
    envelope (the first point, coming in from 0.9 R, with N^2 > 0).
    Negative N^2 inside contributes nothing. N is proportional to r at
    the centre, so the part inside the innermost mesh point r_1 is N(r_1);
    points within 1e-7 R of the centre (some files carry r = 1e-50) are
    left out. This reproduces Paper II's table 4 for all nine codes to
    1e-3 or better (check_against_papers)."""
    r, n2 = model["r"], brunt_n2(model)
    ok = r > 1.0e-7 * model["radius"]
    r, n2 = r[ok], n2[ok]
    k = np.nonzero(r < 0.9 * model["radius"])[0][-1]
    while k > 0 and n2[k] <= 0.0:
        k -= 1
    if k == 0:
        return float("nan")
    r, n = r[:k + 1], np.sqrt(np.clip(n2[:k + 1], 0.0, None))
    integral = n[0] + np.trapezoid(n, np.log(r))
    return 2.0 * math.pi ** 2 / (math.sqrt(2.0) * integral)


def nu_max(model):
    return NUMAX_SUN * (model["mass"] / MSUN) / (model["radius"] / RSUN) ** 2 / math.sqrt(teff_of(model) / TEFF_SUN)


def radial_modes(fobs):
    """{order: (frequency, inertia)} of a fobs array's l = 0 modes."""
    return {int(row[1]): (row[2], row[3]) for row in fobs if int(row[0]) == 0}


def delta_nu_fit(fobs, numax):
    """Delta nu_fit (Paper II, appendix A.3): the weighted least-squares
    fit nu_n0 = nu_0 + Delta nu [(n - n_max) + alpha (n - n_max)^2] to the
    radial modes, with the Gaussian weight w of full width at half maximum
    0.66 nu_max^0.88 around nu_max. The sum minimized is sum w (nu_fit -
    nu)^2: the paper's eq. A.6 prints w^2, but w reproduces its tables 1
    and B.1 to their last digit for all nine codes and w^2 is 5e-3 off
    (check_against_papers). Returns (Delta nu, alpha, nu_0, the orders,
    frequencies, residuals and weights)."""
    modes = radial_modes(fobs)
    n = np.array(sorted(modes))
    nu = np.array([modes[k][0] for k in n])
    n_max = np.interp(numax, nu, n)
    gamma = 0.66 * numax ** -0.12
    sigma = gamma * numax / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    w = np.exp(-(nu - numax) ** 2 / (2.0 * sigma ** 2))
    x = n - n_max
    root_w = np.sqrt(w)
    design = np.stack([np.ones_like(x), x, x * x], axis=1) * root_w[:, None]
    p, *_ = np.linalg.lstsq(design, nu * root_w, rcond=None)
    fit = p[0] + p[1] * x + p[2] * x * x
    return p[1], p[2] / p[1], p[0], n, nu, nu - fit, w


def rms_radial_difference(fobs, fobs_ref):
    """The rms of (nu - nu_ref)/nu_ref over the radial modes of the same
    order."""
    a, b = radial_modes(fobs), radial_modes(fobs_ref)
    common = sorted(set(a) & set(b))
    d = np.array([a[k][0] / b[k][0] - 1.0 for k in common])
    return float(np.sqrt(np.mean(d * d))), len(common)


# ---------------------------------------------------------------------
# one code's results
# ---------------------------------------------------------------------
class CodeResults:
    """Everything of one code that the figures use, read on demand from
    root (the challenge repository, or this run's output directory)."""

    def __init__(self, name, root, tag):
        self.name, self.root, self.tag = name, pathlib.Path(root), tag
        self._cache = {}

    def _get(self, kind, stem, suffix, reader):
        key = (kind, stem)
        if key not in self._cache:
            f = find_file(self.root, self.tag, stem, suffix)
            self._cache[key] = reader(f) if f is not None else None
        return self._cache[key]

    def track(self, mass_tag, calibration="solarcal"):
        stem = "suncal" if calibration == "suncal" else f"{mass_tag}_{calibration}"
        return self._get("track", stem, ".track", read_track)

    def colors(self, mass_tag, calibration="solarcal"):
        return self._get("colors", f"{mass_tag}_{calibration}", ".colors", read_colors)

    def model(self, mass_tag, point, calibration="solarcal"):
        stem = "100_R01_suncal" if calibration == "suncal" else f"{mass_tag}_{point_name(point)}_{calibration}"
        return self._get("fgong", stem, ".fgong", read_fgong)

    def fobs(self, mass_tag, point, calibration="solarcal"):
        stem = "100_R01_suncal" if calibration == "suncal" else f"{mass_tag}_{point_name(point)}_{calibration}"
        got = self._get("fobs", stem, ".fobs", read_fobs)
        return got[1] if got is not None else None

    def summary(self, mass_tag, point, calibration="solarcal"):
        """The model's global quantities, or None without the model: L,
        T_eff and the age from the FGONG file, the age's zero from the
        track."""
        key = ("summary", mass_tag, point, calibration)
        if key in self._cache:
            return self._cache[key]
        model = self.model(mass_tag, point, calibration)
        track = self.track(mass_tag, calibration)
        out = None
        if model is not None:
            cn, ofe = surface_abundances(model)
            photo = envelope_index(model)
            out = {"lum": model["lum"] / LSUN, "teff": teff_of(model), "radius": model["radius"],
                   "mass": model["mass"], "m_he": helium_core_mass(model), "c_n": cn, "o_fe": ofe,
                   "xs": float(model["X"][photo]), "age": float("nan"),
                   "log_tc": math.log10(model["T"][0]), "eps_max": float(np.max(model.get("eps", [np.nan]))),
                   "criterion": abs(1.0 - (model["G"] * model["mass"] / model["radius"] ** 3)
                                    / (G_NEWTON * MASS[mass_tag] * MSUN / (float(point[1:]) * RSUN) ** 3))
                   if point != "CHE" else float("nan")}
            if calibration == "suncal":
                out["age"] = model["age"]
            elif track is not None:
                # the papers' age: the model's own (the FGONG header's)
                # less the track's age at X_c = 0.69; this reproduces
                # Paper I's tables to 1e-4. A file without an age falls
                # back on the track at the comparison point.
                if model["age"] > 0.0:
                    out["age"] = model["age"] - zero_age(track)
                else:
                    on = point_on_track(track, mass_tag, point)
                    if on is not None:
                        out["age"] = on["age"]
        self._cache[key] = out
        return out

    def seismic(self, mass_tag, point, calibration="solarcal"):
        """The model's seismic quantities (None without model and
        frequencies)."""
        key = ("seismic", mass_tag, point, calibration)
        if key in self._cache:
            return self._cache[key]
        model, fobs = self.model(mass_tag, point, calibration), self.fobs(mass_tag, point, calibration)
        out = None
        if model is not None:
            out = {"numax": nu_max(model), "dnu_as": asymptotic_delta_nu(model),
                   "dpi1": period_spacing(model) if point != "R01" else float("nan"),
                   "dnu_fit": float("nan"), "f_dnu": float("nan")}
            if fobs is not None and len(fobs):
                out["dnu_fit"] = delta_nu_fit(fobs, out["numax"])[0]
                if calibration != "suncal":
                    cal = self.seismic("100", "R01", "suncal")
                    if cal is not None and cal["dnu_fit"] == cal["dnu_fit"]:
                        out["f_dnu"] = out["dnu_fit"] / (math.sqrt(model["mass"] / MSUN)
                                                         * (model["radius"] / RSUN) ** -1.5 * cal["dnu_fit"])
        self._cache[key] = out
        return out


def load_codes(data_root, ours_root=None):
    """{name: CodeResults} of the nine participating codes, and this run
    last when ours_root has its files."""
    codes = {name: CodeResults(name, pathlib.Path(data_root) / d, tag) for name, (d, tag, _) in CODES.items()}
    if ours_root is not None and list(pathlib.Path(ours_root).glob(f"*/{OURS_TAG}_*")):
        codes[OURS] = CodeResults(OURS, ours_root, OURS_TAG)
    return codes


# ---------------------------------------------------------------------
# the papers' tables, recomputed
# ---------------------------------------------------------------------
# Published values to test the definitions against: Paper I tables C.1 and
# C.2 and Paper II tables 1, 2, 4 and C.1, for ASTEC and the original YREC
# (1 Msun; L/Lsun, Teff, age in Gyr, m(He)).
PUBLISHED = {
    ("ASTEC", "100", "R01"): dict(lum=1.1192, teff=5944, age=5.3077),
    ("YREC", "100", "R01"): dict(lum=1.1243, teff=5951, age=5.3071),
    ("ASTEC", "100", "CHE"): dict(lum=1.6446, teff=5942, age=8.8919, m_he=0.0380),
    ("YREC", "100", "CHE"): dict(lum=1.7128, teff=5946, age=9.1357, m_he=0.0419),
    ("ASTEC", "100", "R07"): dict(lum=21.829, teff=4721, age=11.490, m_he=0.2149, dnu_fit=7.087,
                                  f_dnu=0.9655, numax=69.76, dpi1=72.12, dnu_as=7.792),
    ("YREC", "100", "R07"): dict(lum=21.778, teff=4719, age=11.587, m_he=0.2172, dnu_fit=7.090,
                                 f_dnu=0.9658, numax=69.78, dpi1=73.14, dnu_as=7.796),
    ("ASTEC", "100", "R12"): dict(lum=53.315, teff=4508, age=11.567, m_he=0.2564, dnu_fit=3.130,
                                  f_dnu=0.9572, numax=24.29, dpi1=58.36, dnu_as=3.507),
    ("YREC", "150", "R07"): dict(lum=25.526, teff=4910, age=2.6007, m_he=0.1486, dnu_fit=8.785,
                                 f_dnu=0.9771, numax=102.61, dpi1=71.05, dnu_as=9.507),
    ("ASTEC", "200", "R10"): dict(lum=52.003, teff=4907, age=0.9657, m_he=0.1234, dnu_fit=5.949,
                                  f_dnu=0.9786, numax=67.05, dpi1=78.72, dnu_as=6.432),
    ("YREC", "250", "R10"): dict(lum=58.164, teff=5047, age=0.5014, m_he=0.1131, dnu_fit=6.738,
                                 f_dnu=0.9911, numax=82.65, dpi1=123.33, dnu_as=7.228),
}


def check_against_papers(codes):
    """Lines comparing this module's values with the published ones."""
    lines = [f"{'model':22s} {'quantity':9s} {'published':>10s} {'here':>10s} {'rel. diff':>10s}"]
    worst = {}
    for (name, mass_tag, point), published in PUBLISHED.items():
        s = codes[name].summary(mass_tag, point)
        q = codes[name].seismic(mass_tag, point)
        if s is None:
            continue
        for key, value in published.items():
            got = s[key] / 1.0e9 if key == "age" else s.get(key, q.get(key) if q else None)
            if got is None or got != got:
                continue
            rel = got / value - 1.0
            worst[key] = max(worst.get(key, 0.0), abs(rel))
            lines.append(f"{name + ' ' + mass_tag + ' ' + point:22s} {key:9s} {value:10.4f} {got:10.4f} {rel:+10.1e}")
    lines.append("largest |relative difference| by quantity: "
                 + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    return lines, worst


if __name__ == "__main__":
    root = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "data" / "aarhus_RG_challenge"
    print("\n".join(check_against_papers(load_codes(root))[0]))
