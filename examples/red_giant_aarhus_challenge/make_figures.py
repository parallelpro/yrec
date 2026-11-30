"""The figures of the Aarhus Red Giants Challenge papers, with this YREC run.

Redraws the comparison figures of Silva Aguirre et al. (2020, Paper I) and
Christensen-Dalsgaard et al. (2020, Paper II) from the challenge's own
files (the participating codes in grey, YREC's own 2017 entry among them
in blue) and the output of run_challenge.py (this YREC run, in orange):

  Paper I    figures 1 to 10 and B.1, and tables C.1 to C.4
  Paper II   figures 1 to 12, A.4, A.5, B.1 to B.5, C.1, C.2 and D.1, and
             tables 1 to 4, B.1 to B.4, C.1 and C.2

Not redrawn: Paper II's figures A.1 to A.3 (the mesh and the numerical
precision of ADIPLS), D.2, E.1, E.2 and F.1 to F.4 (case studies of
earlier MESA, GARSTEC and LPCODE models).

Usage:

    python3 make_figures.py                 # needs numpy and matplotlib
    python3 make_figures.py --data DIR      # the challenge repository (default: ./data/aarhus_RG_challenge,
                                            # cloned from github.com/vaguirrebkoch/aarhus_RG_challenge if absent)
    python3 make_figures.py --only p1_fig2 p2_fig8

Figures go to <out>/figures (default ./output/figures) and the tables to
<out>/tables.md. Every quantity is recomputed here from the files, for
all codes alike (aarhus_analysis.py has the definitions and their test
against the papers' tables).
"""
import argparse
import math
import pathlib
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import aarhus_analysis as aa  # noqa: E402

DATA_URL = "https://github.com/vaguirrebkoch/aarhus_RG_challenge"

# Two highlighted series against grey ones: the other codes share a grey
# and keep the papers' marker shapes; this run takes the orange and the
# YREC entry of the challenge (the 2017 models, tag YRE) the blue. The two
# are slots 2 and 1 of the dataviz reference palette, a pair validated for
# colour-vision deficiencies; the marker shapes differ as well.
GREY, GREY_DARK, ACCENT, BLUE, INK, SOFT = "#a3a3a3", "#6b6b6b", "#f47230", "#257de0", "#191919", "#666666"
OLD_YREC = "YREC"
MARKERS = {"ASTEC": "o", "BaSTI": "s", "CESAM2k": "h", "GARSTEC": "d", "LPCODE": ">", "MESA": "<",
           "MONSTAR": "^", "YaPSI": "v", "YREC": "p", aa.OURS: "*"}
LABELS = {"ASTEC": "AST", "BaSTI": "BaS", "CESAM2k": "CES", "GARSTEC": "GAR", "LPCODE": "LPC", "MESA": "MES",
          "MONSTAR": "MON", "YaPSI": "YaP", "YREC": "YREC 2017 (YRE)", aa.OURS: "YREC, this run"}
ROW_LABEL = {("100", "R01"): r"1.0 M$_\odot$, 1 R$_\odot$", ("100", "CHE"): r"1.0 M$_\odot$, $X_{\rm c}=10^{-5}$",
             ("100", "R07"): r"1.0 M$_\odot$, 7 R$_\odot$", ("100", "R12"): r"1.0 M$_\odot$, 12 R$_\odot$",
             ("150", "R07"): r"1.5 M$_\odot$, 7 R$_\odot$", ("150", "R12"): r"1.5 M$_\odot$, 12 R$_\odot$",
             ("200", "R10"): r"2.0 M$_\odot$, 10 R$_\odot$", ("250", "R10"): r"2.5 M$_\odot$, 10 R$_\odot$"}

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 10, "axes.titlesize": 10, "legend.fontsize": 8, "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5, "axes.edgecolor": SOFT, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": SOFT, "ytick.color": SOFT, "axes.linewidth": 0.7, "xtick.direction": "in",
    "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight", "axes.grid": False,
    "mathtext.default": "regular", "lines.solid_capstyle": "round",
})


def is_ours(name):
    return name == aa.OURS


def highlight(name):
    """The colour of a highlighted code (this run, the 2017 YREC), or None."""
    return {aa.OURS: ACCENT, OLD_YREC: BLUE}.get(name)


def colour_of(name, grey=GREY):
    return highlight(name) or grey


def line_style(name):
    if is_ours(name):
        return dict(color=ACCENT, lw=1.8, zorder=6)
    if highlight(name):
        return dict(color=highlight(name), lw=1.4, zorder=5)
    return dict(color=GREY, lw=0.9, zorder=2, alpha=0.95)


def marker_style(name, size=6.5):
    if is_ours(name):
        return dict(marker="*", ms=size * 2.0, mfc=ACCENT, mec="white", mew=0.7, ls="none", zorder=7)
    if highlight(name):
        return dict(marker=MARKERS[name], ms=size * 1.35, mfc=highlight(name), mec="white", mew=0.6, ls="none",
                    zorder=6)
    return dict(marker=MARKERS[name], ms=size, mfc=GREY, mec="white", mew=0.5, ls="none", zorder=3)


def legend(ax, names, lines=False, **kw):
    """The codes' legend. Markers: the papers' shapes, grey for the other
    codes, coloured for the two highlighted ones. Lines: the grey codes
    cannot be told apart and get one entry. The text stays in the text
    ink."""
    kw.setdefault("handletextpad", 0.5)
    kw.setdefault("labelspacing", 0.3)
    if lines:
        others = [n for n in names if not highlight(n)]
        handles = [Line2D([], [], color=GREY, lw=1.2, label=f"the other {len(others)} codes")]
        handles += [Line2D([], [], color=highlight(n), lw=1.8 if is_ours(n) else 1.4, label=LABELS[n])
                    for n in ordered(names) if highlight(n)]
        kw.pop("ncol", None)
        return ax.legend(handles=handles, **kw)
    return ax.legend(handles=[Line2D([], [], label=LABELS[n], **marker_style(n, 5.5)) for n in names], **kw)


def save(fig, out, name, caption):
    path = out / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    CAPTIONS[name] = caption
    print(f"  {path.name}")


CAPTIONS = {}


def ordered(codes):
    """Grey codes first, then the 2017 YREC, this run last (drawn on top)."""
    return ([n for n in codes if not highlight(n)] + [n for n in codes if highlight(n) and not is_ours(n)]
            + [n for n in codes if is_ours(n)])


# ---------------------------------------------------------------------
# rows of points: one row per model, one marker per code
# ---------------------------------------------------------------------
def row_plot(ax, rows, values, xlabel, names, reference_line=None, xlim=None):
    """values[name][row index] -> x; rows listed from the bottom up."""
    for i, row in enumerate(rows):
        ax.axhline(i, color="#e6e6e6", lw=0.6, zorder=1)
    if reference_line is not None:
        ax.axvline(reference_line, color=SOFT, lw=0.7, ls=(0, (1, 2)), zorder=1)
    for n in ordered(names):
        x = np.array(values[n], dtype=float)
        ax.plot(x, np.arange(len(rows)), **marker_style(n))
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([ROW_LABEL[r] for r in rows], color=INK)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)
    if xlim:
        ax.set_xlim(*xlim)


def relative_to_reference(codes, rows, getter, relative=True):
    """{name: [value(name,row) - value(ASTEC,row) (over the reference's)]}
    for every code but the reference."""
    out = {}
    for n, c in codes.items():
        if n == aa.REFERENCE:
            continue
        vals = []
        for row in rows:
            a, b = getter(c, row), getter(codes[aa.REFERENCE], row)
            if a is None or b is None or a != a or b != b:
                vals.append(np.nan)
            else:
                vals.append((a - b) / b if relative else a - b)
        out[n] = vals
    return out


# ---------------------------------------------------------------------
# Paper I
# ---------------------------------------------------------------------
def hrd(codes, calibration, out, name, caption):
    fig, ax = plt.subplots(figsize=(5.4, 4.4))
    for mass_tag in aa.MASS:
        for n in ordered(codes):
            track = codes[n].track(mass_tag, calibration)
            if track is None:
                continue
            t = aa.cut_track(track, mass_tag)
            ax.plot(np.log10(t["teff"]), np.log10(t["lum"] / aa.LSUN), **line_style(n))
    points = aa.SOLAR_POINTS if calibration == "solarcal" else aa.RGB_POINTS
    for mass_tag, point in points:
        if point == "CHE":
            continue
        for n in ordered(codes):
            s = codes[n].summary(mass_tag, point, calibration)
            if s is None:
                continue
            ax.plot(math.log10(s["teff"]), math.log10(s["lum"]), marker="o", ms=6.5 if highlight(n) else 5.5,
                    mfc="none", mec=colour_of(n, GREY_DARK), mew=1.1 if highlight(n) else 0.6,
                    ls="none", zorder=line_style(n)["zorder"] + 2)
    for mass_tag, (x, y) in {"100": (3.775, 0.40), "150": (3.875, 1.04), "200": (3.94, 1.50), "250": (4.0, 1.90)}.items():
        ax.text(x, y, rf"{aa.MASS[mass_tag]:.1f} M$_\odot$", ha="left", va="bottom")
    ax.set_xlim(4.06, 3.63)
    ax.set_ylim(-0.2, 2.02)
    ax.set_xlabel(r"log($T_{\rm eff}$/K)")
    ax.set_ylabel(r"log($L/L_\odot$)")
    legend(ax, list(codes), lines=True, loc="lower left", ncol=2)
    save(fig, out, name, caption)


def p1_fig1(codes, out):
    hrd(codes, "solarcal", out, "p1_fig1",
        "Paper I, Fig. 1: Hertzsprung-Russell diagram of the solar-radius calibrated tracks; circles mark the "
        "models compared.")


def p1_figB1(codes, out):
    hrd(codes, "teffcal", out, "p1_figB1",
        "Paper I, Fig. B.1: Hertzsprung-Russell diagram of the effective-temperature calibrated tracks.")


def calibration_offset(codes, name):
    """T_eff(code) - T_eff(ASTEC) of the solar-radius calibration models."""
    a = codes[name].summary("100", "R01", "suncal")
    b = codes[aa.REFERENCE].summary("100", "R01", "suncal")
    return (a["teff"] - b["teff"]) if a and b else np.nan


def teff_age_rows(codes, rows, out, name, caption):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 0.62 * len(rows) + 1.1), sharey=True,
                                   gridspec_kw=dict(wspace=0.05))
    dteff = relative_to_reference(codes, rows, lambda c, r: (c.summary(*r) or {}).get("teff"), relative=False)
    for n in dteff:
        dteff[n] = [v - calibration_offset(codes, n) for v in dteff[n]]
    dage = relative_to_reference(codes, rows, lambda c, r: (c.summary(*r) or {}).get("age"))
    names = [n for n in codes if n != aa.REFERENCE]
    row_plot(ax1, rows, dteff, r"$\Delta T_{\rm eff}$(code $-$ ASTEC) (K)", names, reference_line=0.0)
    row_plot(ax2, rows, dage, r"$\Delta$age(code $-$ ASTEC)/ASTEC", names, reference_line=0.0)
    legend(ax2, names, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, out, name, caption)


def p1_fig2(codes, out):
    teff_age_rows(codes, [("100", "R01"), ("100", "CHE"), ("100", "R07"), ("100", "R12")], out, "p1_fig2",
                  "Paper I, Fig. 2: differences from ASTEC along the 1.0 Msun solar-radius calibrated tracks. "
                  "Left: effective temperature, after subtracting each code's offset at the solar calibration. "
                  "Right: fractional age (ages from X_c = 0.69).")


def p1_fig7(codes, out):
    teff_age_rows(codes, [("150", "R07"), ("150", "R12"), ("200", "R10"), ("250", "R10")], out, "p1_fig7",
                  "Paper I, Fig. 7: as Fig. 2 for the 1.5, 2.0 and 2.5 Msun models.")


def p1_fig3(codes, out):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw=dict(wspace=0.28))
    grid = np.linspace(4.9, 9.6, 500)
    for n in ordered(codes):
        track = codes[n].track("100")
        if track is None:
            continue
        start = aa.main_sequence_start(track)
        age = (track["age"][start:] - aa.zero_age(track)) / 1.0e9
        xc = track["xc"][start:]
        keep = np.concatenate([[True], np.diff(age) > 0.0])
        rate = np.gradient(np.interp(grid, age[keep], xc[keep]), grid)
        ax1.plot(grid, rate, **line_style(n))
        for point in ("R01", "CHE"):
            s = codes[n].summary("100", point)
            if s is not None and s["age"] == s["age"]:
                ax1.plot(s["age"] / 1.0e9, np.interp(s["age"] / 1.0e9, grid, rate), **marker_style(n))
    ax1.set_xlim(5.0, 9.5)
    ax1.set_xlabel("Age (Gyr)")
    ax1.set_ylabel(r"d$X_{\rm c}$/d(age) (Gyr$^{-1}$)")
    legend(ax1, list(codes), loc="upper left")
    ref = codes[aa.REFERENCE].summary("100", "R01")
    for n in ordered(codes):
        s = codes[n].summary("100", "R01")
        if s is not None and s["eps_max"] == s["eps_max"]:
            ax2.plot(s["log_tc"], s["eps_max"] / ref["eps_max"], **marker_style(n, 8))
    ax2.set_xlabel(r"log($T_{\rm c}$/K)")
    ax2.set_ylabel(r"max($\epsilon_{\rm nuc}$)/max($\epsilon_{\rm nuc}$, ASTEC)")
    save(fig, out, "p1_fig3",
         "Paper I, Fig. 3. Left: rate of change of the central hydrogen abundance along the 1 Msun tracks; "
         "symbols at 1 Rsun and at the end of the main sequence. Right: largest nuclear energy generation "
         "rate over ASTEC's against the central temperature, for the 1 Msun, 1 Rsun models.")


def hydrogen_panel(ax, codes, mass_tag, point, xlim, ylim=None):
    for n in ordered(codes):
        m = codes[n].model(mass_tag, point)
        if m is not None:
            ax.plot(m["m"] / m["mass"], m["X"], **line_style(n))
    ax.set_xlim(*xlim)
    if ylim:
        ax.set_ylim(*ylim)
    ax.set_xlabel(r"$m/M$")
    ax.set_ylabel(r"$X$")


def abundance_panel(ax, codes, mass_tag, point):
    for n in ordered(codes):
        s = codes[n].summary(mass_tag, point)
        if s is not None and s["c_n"] == s["c_n"]:
            ax.plot(s["o_fe"], s["c_n"], **marker_style(n, 8))
    ax.set_xlabel("[O/Fe]")


def p1_fig4(codes, out):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.8, 3.6), gridspec_kw=dict(wspace=0.38, width_ratios=[1.3, 1]))
    hydrogen_panel(ax1, codes, "100", "R07", (0.21, 0.25), (0.47, 0.70))
    legend(ax1, list(codes), lines=True, loc="upper left")
    abundance_panel(ax2, codes, "100", "R07")
    ax2.set_ylabel("[C/N]")
    ax2.margins(0.25)
    save(fig, out, "p1_fig4",
         "Paper I, Fig. 4: the 1 Msun models at 7 Rsun. Left: hydrogen profile around the deepest reach of the "
         "convective envelope in the first dredge-up. Right: surface [C/N] against [O/Fe].")


def colour_fit(codes, mass_tag, window):
    """Bolometric correction and colour for this run: least-squares
    surfaces M_V + 2.5 log L and B - V in (log Teff, log L), fitted to the
    other codes' colour files (BaSTI transformations) inside the window
    (log Teff range, log L range). Returns a function (log Teff, log L)
    -> (M_V, B - V)."""
    t, l, mv, bv = [], [], [], []
    for n, c in codes.items():
        if is_ours(n):
            continue
        col = c.colors(mass_tag)
        if col is None:
            continue
        ok = ((col["logTeff"] > window[0]) & (col["logTeff"] < window[1])
              & (col["logL"] > window[2]) & (col["logL"] < window[3]))
        t += list(col["logTeff"][ok]); l += list(col["logL"][ok])
        mv += list(col["MV"][ok]); bv += list((col["MB"] - col["MV"])[ok])
    t, l, mv, bv = map(np.array, (t, l, mv, bv))
    t0, l0 = t.mean(), l.mean()

    def design(tt, ll):
        a, b = tt - t0, ll - l0
        return np.stack([np.ones_like(a), a, b, a * a, a * b, b * b], axis=-1)

    p_bc, *_ = np.linalg.lstsq(design(t, l), mv + 2.5 * l, rcond=None)
    p_bv, *_ = np.linalg.lstsq(design(t, l), bv, rcond=None)
    resid = (np.std(design(t, l) @ p_bc - (mv + 2.5 * l)), np.std(design(t, l) @ p_bv - bv))
    return (lambda tt, ll: (design(tt, ll) @ p_bc - 2.5 * ll, design(tt, ll) @ p_bv)), resid


def bump_figure(codes, mass_tag, point, lims, out, name, caption):
    (teff_lim, lum_lim, bv_lim, mv_lim) = lims
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 4.2), gridspec_kw=dict(wspace=0.32))
    window = (math.log10(teff_lim[1]) - 0.02, math.log10(teff_lim[0]) + 0.02,
              math.log10(lum_lim[0]) - 0.15, math.log10(lum_lim[1]) + 0.15)
    ours_colour, resid = colour_fit(codes, mass_tag, window)
    bump_mv = []
    for n in ordered(codes):
        track = codes[n].track(mass_tag)
        if track is None:
            continue
        on = aa.point_on_track(track, mass_tag, point)
        j0 = on["index"] if on else aa.main_sequence_start(track)
        # the red-giant branch around the point: from 0.8 of its radius
        k0, _ = aa.crossing_index(track, "radius", 0.8 * float(point[1:]) * aa.RSUN, aa.main_sequence_start(track))
        k1, _ = aa.crossing_index(track, "lum", 1.25 * lum_lim[1] * aa.LSUN, j0)
        k0, k1 = (k0 or 0), (k1 or len(track["age"]))
        teff, lum = track["teff"][k0:k1], track["lum"][k0:k1] / aa.LSUN
        ax1.plot(teff, lum, **line_style(n))
        col = None if is_ours(n) else codes[n].colors(mass_tag)
        if is_ours(n):
            mv, bv = ours_colour(np.log10(teff), np.log10(lum))
        elif col is not None and len(col["MV"]) == len(track["age"]):
            mv, bv = col["MV"][k0:k1], (col["MB"] - col["MV"])[k0:k1]
        elif col is not None:
            # a colour file with its own sampling: take it over the same luminosities
            ok = (col["logL"] > math.log10(lum.min())) & (col["logL"] < math.log10(lum.max())) \
                & (col["logTeff"] < math.log10(teff.max()) + 0.01)
            mv, bv = col["MV"][ok], (col["MB"] - col["MV"])[ok]
        else:
            mv = bv = None
        if mv is not None:
            ax2.plot(bv, mv, **line_style(n))
        s = codes[n].summary(mass_tag, point)
        if s is not None:
            ax1.plot(s["teff"], s["lum"], **marker_style(n, 8))
            if mv is not None and len(mv) == len(lum):
                i = int(np.argmin(np.abs(np.log10(lum) - math.log10(s["lum"]))))
                ax2.plot(bv[i], mv[i], **marker_style(n, 8))
        b = aa.bump(track, mass_tag)
        if b is not None and mv is not None and len(mv) == len(lum) and not is_ours(n):
            i0, i1 = b[0] - k0, b[1] - k0
            if 0 <= i0 < len(mv) and 0 <= i1 < len(mv):
                bump_mv.append(0.5 * (mv[i0] + mv[i1]))
    if bump_mv:
        for y in (min(bump_mv), max(bump_mv)):
            ax2.axhline(y, color=SOFT, lw=0.7, ls=(0, (1, 2)), zorder=1)
    ax1.set_xlim(*teff_lim); ax1.set_ylim(*lum_lim)
    ax1.set_xlabel(r"$T_{\rm eff}$ (K)"); ax1.set_ylabel(r"$L/L_\odot$")
    ax2.set_xlim(*bv_lim); ax2.set_ylim(*mv_lim)
    ax2.set_xlabel(r"$(B-V)$"); ax2.set_ylabel(r"$M_V$")
    legend(ax1, list(codes), loc="upper left")
    save(fig, out, name, caption + f" This run's magnitudes use a bolometric-correction surface fitted to the "
         f"other codes' colour files (rms {resid[0]:.4f} mag in M_V, {resid[1]:.4f} in B-V).")


def p1_fig5(codes, out):
    bump_figure(codes, "100", "R07", ((4830, 4570), (20, 34), (1.09, 1.205), (1.8, 1.2)), out, "p1_fig5",
                "Paper I, Fig. 5: the 1 Msun tracks around the red-giant-branch bump, with the 7 Rsun models. "
                "Left: Hertzsprung-Russell diagram. Right: M_V against B-V; the dotted lines mark the brightest "
                "and faintest bump of the nine codes.")


def p1_fig9(codes, out):
    bump_figure(codes, "150", "R12", ((4755, 4630), (52, 65), (1.12, 1.175), (0.77, 0.55)), out, "p1_fig9",
                "Paper I, Fig. 9: as Fig. 5 for the 1.5 Msun tracks, with the 12 Rsun models.")


def p1_fig6(codes, out):
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.2), gridspec_kw=dict(wspace=0.22))
    for ax, mass_tag, xmax, ymax in zip(axes, ("150", "200", "250"), (2.15, 0.92, 0.5), (0.105, 0.16, 0.19)):
        for n in ordered(codes):
            track = codes[n].track(mass_tag)
            if track is None:
                continue
            start = aa.main_sequence_start(track)
            age = (track["age"][start:] - aa.zero_age(track)) / 1.0e9
            ok = age <= xmax * 1.02
            ax.plot(age[ok], (track["mcc"][start:] / track["mass"][start:])[ok], **line_style(n))
        ax.set_xlim(0.0, xmax)
        ax.set_ylim(0.0, ymax)
        ax.set_xlabel("Age (Gyr)")
        ax.set_ylabel(r"$m_{\rm core}/M$")
        ax.text(0.96, 0.95, rf"{aa.MASS[mass_tag]:.1f} M$_\odot$", transform=ax.transAxes, ha="right", va="top")
    legend(axes[0], list(codes), lines=True, loc="lower left", ncol=2)
    save(fig, out, "p1_fig6",
         "Paper I, Fig. 6: mass of the convective core on the main sequence for 1.5, 2.0 and 2.5 Msun.")


def p1_fig8(codes, out):
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.3), gridspec_kw=dict(wspace=0.2))
    cases = [("150", "R07", (0.145, 0.182)), ("200", "R10", (0.12, 0.15)), ("250", "R10", (0.10, 0.21))]
    for ax, (mass_tag, point, xlim) in zip(axes, cases):
        hydrogen_panel(ax, codes, mass_tag, point, xlim, (0.0, 0.72))
        ax.text(0.30, 0.90, ROW_LABEL[(mass_tag, point)], transform=ax.transAxes)
    inset = axes[2].inset_axes([0.52, 0.12, 0.44, 0.48])
    hydrogen_panel(inset, codes, "250", "R10", (0.14, 0.21), (0.65, 0.702))
    inset.set_xlabel(""); inset.set_ylabel("")
    inset.tick_params(labelsize=7)
    legend(axes[0], list(codes), lines=True, loc="lower right")
    save(fig, out, "p1_fig8",
         "Paper I, Fig. 8: hydrogen profiles of the models below the bump: 1.5 Msun at 7 Rsun, 2.0 and 2.5 Msun "
         "at 10 Rsun.")


def p1_fig10(codes, out):
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 3.4), sharey=True, gridspec_kw=dict(wspace=0.0))
    for ax, (mass_tag, point) in zip(axes, [("150", "R07"), ("200", "R10"), ("250", "R10")]):
        abundance_panel(ax, codes, mass_tag, point)
        ax.text(0.06, 0.05, rf"{aa.MASS[mass_tag]:.1f} M$_\odot$", transform=ax.transAxes)
        ax.margins(0.3)
    axes[0].set_ylabel("[C/N]")
    legend(axes[1], list(codes), loc="upper center", ncol=2)
    save(fig, out, "p1_fig10",
         "Paper I, Fig. 10: surface [C/N] against [O/Fe] of the red giants: 1.5 Msun at 7 Rsun, 2.0 and 2.5 "
         "Msun at 10 Rsun.")


# ---------------------------------------------------------------------
# Paper II
# ---------------------------------------------------------------------
def seismic_rows(codes, calibration, key, out, name, caption, xlabel, relative=True, absolute=False):
    rows = aa.RGB_POINTS
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    if absolute:
        values = {n: [(c.seismic(m, p, calibration) or {}).get(key, np.nan) for m, p in rows]
                  for n, c in codes.items()}
        names = list(codes)
        row_plot(ax, rows, values, xlabel, names)
    else:
        values = relative_to_reference(
            codes, rows, lambda c, r: (c.seismic(r[0], r[1], calibration) or {}).get(key), relative=relative)
        names = [n for n in codes if n != aa.REFERENCE]
        row_plot(ax, rows, values, xlabel, names, reference_line=0.0)
    legend(ax, names, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, out, name, caption)


def rms_rows(codes, calibration, out, name, caption):
    rows = aa.RGB_POINTS
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    values = {}
    for n, c in codes.items():
        if n == aa.REFERENCE:
            continue
        vals = []
        for m, p in rows:
            a, b = c.fobs(m, p, calibration), codes[aa.REFERENCE].fobs(m, p, calibration)
            vals.append(aa.rms_radial_difference(a, b)[0] if a is not None and b is not None else np.nan)
        values[n] = vals
    names = list(values)
    row_plot(ax, rows, values, r"$\langle\delta\nu_{n0}/\nu_{n0}\rangle_{\rm rms}$", names)
    ax.set_xlim(0.0, None)
    legend(ax, names, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, out, name, caption)


def p2_fig3(codes, out):
    rms_rows(codes, "solarcal", out, "p2_fig3",
             "Paper II, Fig. 3: root-mean-square relative differences from ASTEC in the radial-mode frequencies, "
             "solar-calibrated models.")


def p2_figB1(codes, out):
    rms_rows(codes, "teffcal", out, "p2_figB1", "Paper II, Fig. B.1: as Fig. 3 for the RGB-calibrated models.")


def p2_fig4(codes, out):
    seismic_rows(codes, "solarcal", "dnu_fit", out, "p2_fig4",
                 "Paper II, Fig. 4: relative differences from ASTEC in the large frequency separation fitted to "
                 "the radial modes, solar-calibrated models.", r"$\delta(\Delta\nu_{\rm fit})/\Delta\nu_{\rm fit}$")


def p2_figB2(codes, out):
    seismic_rows(codes, "teffcal", "dnu_fit", out, "p2_figB2",
                 "Paper II, Fig. B.2: as Fig. 4 for the RGB-calibrated models.",
                 r"$\delta(\Delta\nu_{\rm fit})/\Delta\nu_{\rm fit}$")


def p2_fig5(codes, out):
    seismic_rows(codes, "solarcal", "f_dnu", out, "p2_fig5",
                 "Paper II, Fig. 5: the correction factor of the large-separation scaling relation, "
                 "solar-calibrated models.", r"$f_{\Delta\nu}$", absolute=True)


def p2_figB3(codes, out):
    seismic_rows(codes, "teffcal", "f_dnu", out, "p2_figB3",
                 "Paper II, Fig. B.3: as Fig. 5 for the RGB-calibrated models.", r"$f_{\Delta\nu}$", absolute=True)


def p2_fig6(codes, out):
    seismic_rows(codes, "solarcal", "f_dnu", out, "p2_fig6",
                 "Paper II, Fig. 6: differences from ASTEC in the correction factor, solar-calibrated models.",
                 r"$\delta(f_{\Delta\nu})$", relative=False)


def p2_figB4(codes, out):
    seismic_rows(codes, "teffcal", "f_dnu", out, "p2_figB4",
                 "Paper II, Fig. B.4: as Fig. 6 for the RGB-calibrated models.", r"$\delta(f_{\Delta\nu})$",
                 relative=False)


def p2_fig8(codes, out):
    seismic_rows(codes, "solarcal", "dpi1", out, "p2_fig8",
                 "Paper II, Fig. 8: relative differences from ASTEC in the asymptotic dipolar period spacing, "
                 "solar-calibrated models.", r"$\delta(\Delta\Pi_1)/\Delta\Pi_1$")


def p2_figB5(codes, out):
    seismic_rows(codes, "teffcal", "dpi1", out, "p2_figB5",
                 "Paper II, Fig. B.5: as Fig. 8 for the RGB-calibrated models.",
                 r"$\delta(\Delta\Pi_1)/\Delta\Pi_1$")


def two_panel_rows(codes, key, out, name, caption, xlabel, absolute=False, relative=True, stacked=False):
    rows = aa.RGB_POINTS
    if stacked:
        fig, axes = plt.subplots(2, 1, figsize=(5.4, 6.6), gridspec_kw=dict(hspace=0.32))
    else:
        fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.5), gridspec_kw=dict(wspace=0.42))
    for ax, calibration, title in zip(axes, ("solarcal", "teffcal"), ("solar-calibrated", "RGB-calibrated")):
        if absolute:
            values = {n: [(c.seismic(m, p, calibration) or {}).get(key, np.nan) for m, p in rows]
                      for n, c in codes.items()}
            names = list(codes)
            row_plot(ax, rows, values, xlabel, names)
        else:
            values = relative_to_reference(
                codes, rows, lambda c, r: (c.seismic(r[0], r[1], calibration) or {}).get(key), relative=relative)
            names = [n for n in codes if n != aa.REFERENCE]
            row_plot(ax, rows, values, xlabel, names, reference_line=0.0)
        ax.set_title(title, loc="left", color=SOFT)
    legend(axes[-1] if not stacked else axes[0], names, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, out, name, caption)


def p2_fig7(codes, out):
    two_panel_rows(codes, "numax", out, "p2_fig7",
                   "Paper II, Fig. 7: relative differences from ASTEC in the frequency of maximum power from the "
                   "scaling relation. Left: solar-calibrated; right: RGB-calibrated (note the scales).",
                   r"$\delta(\nu_{\rm max})/\nu_{\rm max}$")


def p2_figC1(codes, out):
    two_panel_rows(codes, "dnu_as", out, "p2_figC1",
                   "Paper II, Fig. C.1: relative differences from ASTEC in the asymptotic large frequency "
                   "separation. Top: solar-calibrated; bottom: RGB-calibrated.",
                   r"$\delta(\Delta\nu_{\rm as})/\Delta\nu_{\rm as}$", stacked=True)


def p2_figC2(codes, out):
    rows = aa.RGB_POINTS
    fig, axes = plt.subplots(2, 1, figsize=(5.4, 6.6), gridspec_kw=dict(hspace=0.32))
    for ax, calibration, title in zip(axes, ("solarcal", "teffcal"), ("solar-calibrated", "RGB-calibrated")):
        values = {}
        for n, c in codes.items():
            vals = []
            for m, p in rows:
                q = c.seismic(m, p, calibration)
                vals.append(q["dnu_fit"] / q["dnu_as"] if q else np.nan)
            values[n] = vals
        row_plot(ax, rows, values, r"$\Delta\nu_{\rm fit}/\Delta\nu_{\rm as}$", list(codes))
        ax.set_title(title, loc="left", color=SOFT)
    legend(axes[0], list(codes), loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, out, "p2_figC2",
         "Paper II, Fig. C.2: ratio of the fitted to the asymptotic large frequency separation. Top: "
         "solar-calibrated; bottom: RGB-calibrated.")


def p2_fig12(codes, out):
    rows = aa.RGB_POINTS
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    values = {}
    for n, c in codes.items():
        vals = []
        for m, p in rows:
            a, b = c.summary(m, p, "teffcal"), c.summary(m, p, "solarcal")
            vals.append(a["teff"] / b["teff"] - 1.0 if a and b else np.nan)
        values[n] = vals
    row_plot(ax, rows, values, r"$\delta T_{\rm eff}/T_{\rm eff}$", list(codes), reference_line=0.0)
    legend(ax, list(codes), loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, out, "p2_fig12",
         "Paper II, Fig. 12: relative difference in effective temperature, RGB-calibrated minus "
         "solar-calibrated.")


def p2_fig1(codes, out):
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    shown = [n for n in (aa.REFERENCE, OLD_YREC, aa.OURS) if n in codes and codes[n].model("100", "R07") is not None]
    for n in shown:
        m = codes[n].model("100", "R07")
        ok = m["r"] > 0.0
        x, c = m["r"][ok] / m["radius"], aa.sound_speed(m)[ok]
        n2 = aa.brunt_n2(m)[ok]
        colour, z = colour_of(n), line_style(n)["zorder"]
        lw = 1.6 if is_ours(n) else (1.2 if highlight(n) else 1.0)
        ax.plot(x, np.sqrt(np.clip(n2, 0, None)) / (2 * math.pi) * 1e6, color=colour, lw=lw, zorder=z)
        for l, ls in ((1, (0, (5, 2))), (2, (0, (5, 2, 1, 2)))):
            ax.plot(x, math.sqrt(l * (l + 1.0)) * c / m["r"][ok] / (2 * math.pi) * 1e6, color=colour, lw=lw, ls=ls,
                    zorder=z)
    numax = aa.nu_max(codes[shown[-1]].model("100", "R07"))
    ax.axhspan(0.75 * numax, 1.25 * numax, color="#e6e6e6", lw=0, zorder=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1.0e-4, 1.0); ax.set_ylim(1.0, 1.0e5)
    ax.set_xlabel(r"$r/R$"); ax.set_ylabel(r"$\nu$ ($\mu$Hz)")
    handles = [Line2D([], [], color=INK, lw=1.2, label=r"$N/2\pi$"),
               Line2D([], [], color=INK, lw=1.2, ls=(0, (5, 2)), label=r"$S_1/2\pi$"),
               Line2D([], [], color=INK, lw=1.2, ls=(0, (5, 2, 1, 2)), label=r"$S_2/2\pi$"),
               Line2D([], [], color=GREY, lw=3, label="ASTEC")]
    handles += [Line2D([], [], color=highlight(n), lw=3, label=LABELS[n]) for n in shown if highlight(n)]
    ax.legend(handles=handles, loc="lower left")
    ax.text(0.97, 0.52, r"band: $\nu_{\rm max}\pm25\%$", transform=ax.transAxes, ha="right", color=SOFT, fontsize=8)
    save(fig, out, "p2_fig1",
         "Paper II, Fig. 1: buoyancy frequency and the l = 1 and 2 acoustic (Lamb) frequencies in the 1 Msun, "
         "7 Rsun model; the band is the region around nu_max.")


def modes_of(fobs, l):
    rows = fobs[fobs[:, 0] == l]
    return rows[np.argsort(rows[:, 2])]


def p2_fig2(codes, out):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(5.4, 6.6), sharex=True, gridspec_kw=dict(hspace=0.08))
    shown = [n for n in (aa.REFERENCE, OLD_YREC, aa.OURS) if n in codes and codes[n].fobs("100", "R07") is not None]
    # ASTEC's modes from GYRE when this run is drawn (one oscillation code
    # for both; reference_modes), else the paper's, from ADIPLS; the 2017
    # YREC's are the paper's, from ADIPLS
    by = "ADIPLS"
    for n in shown:
        f = codes[n].fobs("100", "R07")
        if n == aa.REFERENCE and aa.OURS in shown:
            f, by = reference_modes(codes, "100")
        colour, z = colour_of(n), line_style(n)["zorder"]
        if not len(modes_of(f, 1)):
            continue
        for l, ls, mk in ((0, "-", "o"), (1, (0, (4, 2)), "^"), (2, (0, (4, 2, 1, 2)), "s")):
            m = modes_of(f, l)
            ax1.plot(m[:, 2], m[:, 3], color=colour, lw=0.9 if l else 1.3, ls=ls, zorder=z,
                     marker=mk if l == 0 else None, ms=4, mfc=colour, mec="white", mew=0.4)
        m = modes_of(f, 1)
        period = 1.0e6 / m[:, 2]
        ax2.plot(0.5 * (m[1:, 2] + m[:-1, 2]), -np.diff(period), color=colour, lw=0.9, zorder=z)
        q = codes[n].seismic("100", "R07")
        ax2.axhline(q["dpi1"], color=colour, lw=0.8, ls=(0, (4, 2)), zorder=z)
    ax1.set_yscale("log")
    ax1.set_ylabel("mode inertia $E$")
    ax2.set_ylabel(r"$\Delta\Pi$ between adjacent $l=1$ modes (s)")
    ax2.set_xlabel(r"$\nu$ ($\mu$Hz)")
    ax2.set_xlim(20, 110)
    handles = [Line2D([], [], color=INK, lw=1.2, marker="o", ms=4, label="$l=0$"),
               Line2D([], [], color=INK, lw=1.0, ls=(0, (4, 2)), label="$l=1$"),
               Line2D([], [], color=INK, lw=1.0, ls=(0, (4, 2, 1, 2)), label="$l=2$"),
               Line2D([], [], color=GREY, lw=3, label="ASTEC")]
    handles += [Line2D([], [], color=highlight(n), lw=3, label=LABELS[n]) for n in shown if highlight(n)]
    ax1.legend(handles=handles, loc="upper right", ncol=2)
    save(fig, out, "p2_fig2",
         "Paper II, Fig. 2. Top: mode inertia of the l = 0, 1 and 2 modes of the 1 Msun, 7 Rsun model. Bottom: "
         "period difference between adjacent l = 1 modes; the dashed lines are the asymptotic spacings. "
         f"ASTEC's modes are {by}'s" + (", like this run's; the 2017 YREC's are ADIPLS's." if by == "GYRE" else "."))


def scaled_inertia(fobs, l):
    """(orders, frequencies, Q = E/E_0(nu)) of the degree-l modes, with
    the radial-mode inertia interpolated in log E to each frequency."""
    r, m = modes_of(fobs, 0), modes_of(fobs, l)
    e0 = np.exp(np.interp(m[:, 2], r[:, 2], np.log(r[:, 3])))
    return m[:, 1].astype(int), m[:, 2], m[:, 3] / e0


def radial_spacing(fobs):
    """The median spacing of the radial modes, microHz."""
    return float(np.median(np.diff(modes_of(fobs, 0)[:, 2])))


def resonances(nu, q, dnu):
    """Indices of the acoustic resonances: the modes whose Q is the
    lowest within 0.4 of the large separation on either side."""
    idx = []
    for i in range(len(q)):
        near = np.abs(nu - nu[i]) < 0.4 * dnu
        if q[i] == q[near].min() and nu[i] - nu[0] > 0.2 * dnu and nu[-1] - nu[i] > 0.2 * dnu:
            idx.append(i)
    return np.array(idx, dtype=int)


def order_shifts(fobs, fobs_ref, l):
    """The shift in order that brings this model's modes onto the
    reference's at each acoustic resonance (Paper II, section 3.3): at
    each resonance of the reference (inside this model's frequency
    range), the order of this model's mode nearest in frequency less the
    reference's order. Returns (the reference's orders, frequencies, Q,
    its resonances' indices, and their shifts; this model's orders,
    frequencies, Q)."""
    n_ref, nu_ref, q_ref = scaled_inertia(fobs_ref, l)
    n_our, nu_our, q_our = scaled_inertia(fobs, l)
    res = [i for i in resonances(nu_ref, q_ref, radial_spacing(fobs_ref))
           if nu_our[0] < nu_ref[i] < nu_our[-1]]
    shifts = [n_our[int(np.argmin(np.abs(nu_our - nu_ref[i])))] - n_ref[i] for i in res]
    return n_ref, nu_ref, q_ref, np.array(res, dtype=int), np.array(shifts, dtype=int), n_our, nu_our, q_our


def fixed_order_differences(fobs, fobs_ref, l):
    """(frequency of the reference mode, relative difference) for the
    modes of the same order."""
    a = {int(r[1]): r[2] for r in fobs if int(r[0]) == l}
    b = {int(r[1]): r[2] for r in fobs_ref if int(r[0]) == l}
    common = sorted(set(a) & set(b))
    nu = np.array([b[k] for k in common])
    return nu, np.array([a[k] for k in common]) / nu - 1.0


def shifted_differences(fobs, fobs_ref, l):
    """The comparison of Paper II's fig. 11: each reference mode against
    the mode whose order is shifted by the shift of the nearest acoustic
    resonance (order_shifts). Returns (nu, relative difference, is the
    reference mode a resonance), over this model's frequency range."""
    n_ref, nu_ref, q_ref, res, shifts, n_our, nu_our, q_our = order_shifts(fobs, fobs_ref, l)
    if len(res) == 0:
        return np.array([]), np.array([]), np.array([], dtype=bool)
    ours = dict(zip(n_our, nu_our))
    at_resonance = set(res.tolist())
    nu, diff, flag = [], [], []
    for k, (n, f) in enumerate(zip(n_ref, nu_ref)):
        if not nu_our[0] < f < nu_our[-1]:
            continue
        partner = n + shifts[int(np.argmin(np.abs(nu_ref[res] - f)))]
        if partner in ours:
            nu.append(f); diff.append(ours[partner] / f - 1.0); flag.append(k in at_resonance)
    return np.array(nu), np.array(diff), np.array(flag)


EXAMPLE = ("150", "R07")
DEGREE_STYLE = {0: dict(marker="o", ms=4.5), 1: dict(marker="^", ms=3.2), 2: dict(marker="s", ms=2.6)}


def reference_modes(codes, mass_tag):
    """ASTEC's 7 Rsun frequencies for the comparison with this run: GYRE's
    (run_challenge.py's gyre stage writes them to output/reference), so
    that one oscillation code computes both; ADIPLS's without them."""
    f = aa.find_file(codes[aa.OURS].root, "AST", f"{mass_tag}_R07_RGB_solarcal", ".fobs") if aa.OURS in codes else None
    if f is not None:
        return aa.read_fobs(f)[1], "GYRE"
    return codes[aa.REFERENCE].fobs(mass_tag, "R07"), "ADIPLS"


def example_models(codes):
    """The pairs of Paper II's figures 9 to 11: MESA against ASTEC as the
    paper shows them (both ADIPLS, in grey), the 2017 YREC against ASTEC
    (both ADIPLS), and this run against ASTEC (both GYRE), where this run
    has the mixed modes. Each pair is (name, its frequencies, the
    reference's)."""
    ref = codes[aa.REFERENCE].fobs(*EXAMPLE)
    pairs = [("MESA", codes["MESA"].fobs(*EXAMPLE), ref), (OLD_YREC, codes[OLD_YREC].fobs(*EXAMPLE), ref)]
    if aa.OURS in codes:
        f = codes[aa.OURS].fobs(*EXAMPLE)
        if f is not None and len(modes_of(f, 1)):
            pairs.append((aa.OURS, f, reference_modes(codes, EXAMPLE[0])[0]))
    return pairs


def p2_fig9(codes, out):
    pairs = example_models(codes)
    fig, axes = plt.subplots(len(pairs), 1, figsize=(5.6, 3.3 * len(pairs)), sharex=True, squeeze=False,
                             gridspec_kw=dict(hspace=0.2))
    for ax, (n, f, ref) in zip(axes[:, 0], pairs):
        colour = colour_of(n, GREY_DARK)
        for l in (1, 2, 0):
            nu, d = fixed_order_differences(f, ref, l)
            ax.plot(nu, d, ls="none", mfc=colour if l else "white", mec=colour, mew=0.7 if l == 0 else 0.0,
                    alpha=1.0 if l == 0 else (0.55 if l == 1 else 0.9), **DEGREE_STYLE[l])
        a, b = codes[n].seismic(*EXAMPLE), codes[aa.REFERENCE].seismic(*EXAMPLE)
        ax.axhline(a["dnu_as"] / b["dnu_as"] - 1.0, color=INK, lw=0.8, ls=(0, (5, 2)))
        ax.axhline(-(a["dpi1"] / b["dpi1"] - 1.0), color=INK, lw=0.8, ls=(0, (1, 2)))
        ax.set_ylabel(r"$\delta\nu/\nu$")
        ax.set_title(f"{LABELS[n]} $-$ ASTEC", loc="left", color=SOFT)
    axes[-1, 0].set_xlabel(r"$\nu$ ($\mu$Hz)")
    handles = [Line2D([], [], ls="none", mfc="white", mec=INK, label="$l=0$", **DEGREE_STYLE[0]),
               Line2D([], [], ls="none", color=INK, label="$l=1$", **DEGREE_STYLE[1]),
               Line2D([], [], ls="none", color=INK, label="$l=2$", **DEGREE_STYLE[2]),
               Line2D([], [], color=INK, lw=0.8, ls=(0, (5, 2)), label=r"$\delta(\Delta\nu_{\rm as})/\Delta\nu_{\rm as}$"),
               Line2D([], [], color=INK, lw=0.8, ls=(0, (1, 2)), label=r"$-\delta(\Delta\Pi_1)/\Delta\Pi_1$")]
    axes[0, 0].legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, out, "p2_fig9",
         "Paper II, Fig. 9: relative frequency differences at fixed radial order for the solar-calibrated 1.5 "
         "Msun, 7 Rsun model. Top: the paper's example, MESA minus ASTEC, then the 2017 YREC minus ASTEC (ADIPLS "
         "frequencies). Bottom: this run minus ASTEC (GYRE frequencies of both).")


def p2_fig10(codes, out):
    pairs = example_models(codes)
    fig, axes = plt.subplots(len(pairs), 1, figsize=(5.6, 3.3 * len(pairs)), sharex=True, squeeze=False,
                             gridspec_kw=dict(hspace=0.2))
    for ax, (name, f, ref) in zip(axes[:, 0], pairs):
        n, nu, q = scaled_inertia(ref, 1)
        ax.plot(n, q, color=GREY_DARK, lw=1.2, label="ASTEC", zorder=3)
        n2, nu2, q2 = scaled_inertia(f, 1)
        colour = colour_of(name)
        ax.plot(n2, q2, color=colour, lw=1.0, ls=(0, (4, 2)), label=LABELS[name], zorder=line_style(name)["zorder"])
        # the same modes moved to the reference's orders, resonance by resonance
        _, nu_r, _, res, shifts, _, _, _ = order_shifts(f, ref, 1)
        if len(res):
            nearest = np.array([shifts[int(np.argmin(np.abs(nu_r[res] - f0)))] for f0 in nu2])
            ax.plot(n2 - nearest, q2, ls="none", marker="o", ms=2.6, mfc="none", mec=colour, mew=0.6,
                    label="order shifted", zorder=5)
        ax.set_yscale("log")
        ax.set_xlim(-500, -250)
        ax.set_ylabel(r"$Q_{nl}$")
        ax.legend(loc="upper center", ncol=3, columnspacing=1.0)
        ax.set_ylim(None, ax.get_ylim()[1] * 8)
    axes[-1, 0].set_xlabel("order")
    save(fig, out, "p2_fig10",
         "Paper II, Fig. 10: inertia of the l = 1 modes over the radial-mode inertia at the same frequency, "
         "against mode order, in the solar-calibrated 1.5 Msun, 7 Rsun models; circles: the same modes with "
         "the order shifted. Top: the paper's pair, MESA and ASTEC, then the 2017 YREC and ASTEC (ADIPLS). Bottom: "
         "this run and ASTEC (both GYRE).")


def p2_fig11(codes, out):
    pairs = example_models(codes)
    fig, axes = plt.subplots(len(pairs), 1, figsize=(5.6, 3.3 * len(pairs)), sharex=True, squeeze=False,
                             gridspec_kw=dict(hspace=0.2))
    for ax, (n, f, ref) in zip(axes[:, 0], pairs):
        colour = colour_of(n, GREY_DARK)
        ax.axhline(0.0, color=SOFT, lw=0.7, ls=(0, (1, 2)))
        for l in (1, 2):
            nu, d, flag = shifted_differences(f, ref, l)
            if len(nu) == 0:
                continue
            ax.plot(nu, d, ls="none", mfc=colour, mew=0, alpha=0.5 if l == 1 else 0.95, **DEGREE_STYLE[l])
            ax.plot(nu[flag], d[flag], ls="none", marker="+", ms=9, mec=INK, mew=1.0, zorder=6)
        nu, d = fixed_order_differences(f, ref, 0)
        ax.plot(nu, d, ls="none", mfc="white", mec=colour, mew=0.8, **DEGREE_STYLE[0])
        ax.set_ylabel(r"$\delta\nu/\nu$")
        ax.set_title(f"{LABELS[n]} $-$ ASTEC", loc="left", color=SOFT)
    axes[-1, 0].set_xlabel(r"$\nu$ ($\mu$Hz)")
    handles = [Line2D([], [], ls="none", mfc="white", mec=INK, label="$l=0$", **DEGREE_STYLE[0]),
               Line2D([], [], ls="none", color=INK, label="$l=1$", **DEGREE_STYLE[1]),
               Line2D([], [], ls="none", color=INK, label="$l=2$", **DEGREE_STYLE[2]),
               Line2D([], [], ls="none", marker="+", ms=9, mec=INK, label="p-dominated")]
    axes[0, 0].legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, out, "p2_fig11",
         "Paper II, Fig. 11: as Fig. 9 with the orders shifted so that the acoustic resonances of the two "
         "models fall at the same order; pluses mark the p-dominated modes. Panels as in Fig. 9.")


def p2_figA4(codes, out):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(5.2, 4.6), sharex=True, gridspec_kw=dict(hspace=0.08,
                                                                                         height_ratios=[2, 1]))
    for n in ordered(codes):
        m, f = codes[n].model("100", "R07"), codes[n].fobs("100", "R07")
        if m is None or f is None:
            continue
        _, _, _, order, nu, resid, w = aa.delta_nu_fit(f, aa.nu_max(m))
        st = line_style(n)
        ax1.plot(nu, resid, marker=MARKERS[n] if not is_ours(n) else "*",
                 ms=7 if is_ours(n) else (5 if highlight(n) else 3.5), mfc=st["color"], mec="white", mew=0.4, **st)
        ax2.plot(nu, w, **st)
    ax1.axhline(0.0, color=SOFT, lw=0.7, ls=(0, (1, 2)))
    ax1.set_ylim(-1.0, 0.25)
    ax1.set_xlim(25, 110)
    ax1.set_ylabel(r"$\nu_{n0}-\nu_{n0}^{\rm (fit)}$ ($\mu$Hz)")
    ax2.set_ylabel("weight $w$")
    ax2.set_xlabel(r"$\nu_{n0}$ ($\mu$Hz)")
    legend(ax1, list(codes), lines=True, loc="lower center", ncol=3)
    save(fig, out, "p2_figA4",
         "Paper II, Fig. A.4: the fit that gives the large frequency separation, for the solar-calibrated 1 "
         "Msun, 7 Rsun models. Top: radial-mode frequencies minus the fitted function. Bottom: the weights.")


def p2_figA5(codes, out):
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    shown = [n for n in ("ASTEC", "YREC", aa.OURS) if n in codes and codes[n].model("100", "R07") is not None]
    for n in shown:
        m = codes[n].model("100", "R07")
        ok = (m["r"] > 1.0e-7 * m["radius"]) & (m["r"] < 1.2e-4 * m["radius"])
        u = 4.0 * math.pi * m["r"][ok] ** 3 * m["rho"][ok] / m["m"][ok]
        st = line_style(n)
        if n == OLD_YREC:
            st.update(ls=(0, (1, 2)))
        elif n == "ASTEC":
            st.update(ls=(0, (5, 2)))
        ax.plot(m["r"][ok] / m["radius"], u, marker="+" if n != "ASTEC" else None, ms=5, label=LABELS[n], **st)
    ax.axhline(3.0, color=SOFT, lw=0.7, ls=(0, (4, 2, 1, 2)))
    ax.set_xlim(0.0, 1.0e-4); ax.set_ylim(2.996, 3.001)
    ax.ticklabel_format(axis="y", useOffset=False)
    ax.set_xticks([0.0, 2e-5, 4e-5, 6e-5, 8e-5, 1e-4])
    ax.set_xticklabels(["0", "2", "4", "6", "8", "10"])
    ax.set_xlabel(r"$r/R$ ($10^{-5}$)"); ax.set_ylabel(r"$U={\rm d}\ln m/{\rm d}\ln r$")
    ax.legend(loc="lower left")
    save(fig, out, "p2_figA5",
         "Paper II, Fig. A.5: U = 4 pi r^3 rho/m near the centre of the 1 Msun, 7 Rsun models (pluses: mesh "
         "points). U must tend to 3 from below; the 2017 YREC model exceeded 3, and this run's file has U = 3 "
         "exactly on the points it adds inside its innermost shell (which lies outside this range).")


def p2_figD1(codes, out):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(5.2, 5.6), sharex=True, gridspec_kw=dict(hspace=0.08))
    for n in ordered(codes):
        m = codes[n].model("100", "R01")
        if m is None:
            continue
        x = m["r"] / m["radius"]
        ok = (x > 0.9985) & (x < 1.0015)
        ax1.plot(x[ok], m["P"][ok], **line_style(n))
        g_eff = -np.gradient(m["P"], m["r"]) / m["rho"]
        ax2.plot(x[ok], g_eff[ok], **line_style(n))
    ax1.set_yscale("log")
    ax1.set_ylabel(r"$p$ (dyn cm$^{-2}$)")
    ax2.set_ylabel(r"$-\rho^{-1}\,{\rm d}p/{\rm d}r$ (cm s$^{-2}$)")
    ax2.set_xlabel(r"$r/R$")
    ax2.set_xlim(0.9985, 1.0012)
    ax2.set_ylim(2.2e4, 3.2e4)
    legend(ax1, list(codes), lines=True, loc="lower left", ncol=2)
    save(fig, out, "p2_figD1",
         "Paper II, Fig. D.1: pressure, and the pressure gradient over the density (which hydrostatic "
         "equilibrium sets equal to gravity), in the outermost layers of the 1 Msun, 1 Rsun solar-calibrated "
         "models.")


# ---------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------
def tables(codes):
    names = list(codes)
    lines = ["# The papers' tables, recomputed from the files", "",
             "Every number below is computed by `aarhus_analysis.py` from the challenge's files, for the nine "
             "codes and for this run alike.", ""]

    def table(title, header, rows):
        lines.extend([f"## {title}", "", "| " + " | ".join(header) + " |", "|" + "---|" * len(header)])
        lines.extend("| " + " | ".join(r) + " |" for r in rows)
        lines.append("")

    def fmt(v, f):
        return "–" if v is None or v != v else format(v, f)

    rows = []
    for n in names:
        s = codes[n].summary("100", "R01", "suncal")
        m = codes[n].model("100", "R01", "suncal")
        if s is None:
            continue
        rows.append([LABELS[n], fmt(m["glob"][5], ".4f"), fmt(s["lum"], ".4f"), fmt(s["teff"], ".0f"),
                     fmt(float(m["X"][0]), ".4f")])
    table("Paper I, table C.1: the solar-radius calibration", ["code", "alpha_MLT", "L/Lsun", "Teff (K)", "X_c"],
          rows)
    for m_p in aa.SOLAR_POINTS:
        rows = []
        for n in names:
            s = codes[n].summary(*m_p)
            if s is None:
                continue
            rows.append([LABELS[n], fmt(s["lum"], ".4f"), fmt(s["teff"], ".0f"), fmt(s["age"] / 1e9, ".4f"),
                         fmt(s["m_he"], ".4f") if m_p[1] != "R01" else "–", fmt(s["xs"], ".4f"),
                         fmt(s["c_n"], "+.3f"), fmt(s["o_fe"], "+.3f"), fmt(s["criterion"], ".1e")])
        table(f"Paper I, tables C.2 to C.4: solar-calibrated, {m_p[0][0]}.{m_p[0][1]} Msun, {m_p[1]}",
              ["code", "L/Lsun", "Teff (K)", "age (Gyr)", "m(He)/M", "X_s", "[C/N]", "[O/Fe]", "eq. 1"], rows)
    for calibration, label, ids in (("solarcal", "solar-calibrated", ("1", "2", "3", "4", "C.1")),
                                    ("teffcal", "RGB-calibrated", ("B.1", "B.2", "B.3", "B.4", "C.2"))):
        for key, title, f, tid in (("dnu_fit", "Delta nu_fit (microHz)", ".3f", ids[0]),
                                   ("f_dnu", "f_Delta nu", ".4f", ids[1]),
                                   ("numax", "nu_max (microHz)", ".2f", ids[2]),
                                   ("dpi1", "Delta Pi_1 (s)", ".2f", ids[3]),
                                   ("dnu_as", "Delta nu_as (microHz)", ".3f", ids[4])):
            rows = []
            for m_p in aa.RGB_POINTS:
                row = [f"{aa.MASS[m_p[0]]:.1f}", m_p[1][1:].lstrip("0")]
                for n in names:
                    q = codes[n].seismic(m_p[0], m_p[1], calibration)
                    row.append(fmt(q[key] if q else None, f))
                rows.append(row)
            table(f"Paper II, table {tid}: {title}, {label}", ["M/Msun", "R/Rsun"] + [LABELS[n] for n in names],
                  rows)
    return "\n".join(lines) + "\n"


def summary(codes):
    """Where this run falls among the nine codes: for each comparison
    model and quantity, this run's value, the nine codes' lowest, median
    and highest, and whether this run is inside their range."""
    if aa.OURS not in codes:
        return ""
    others = [n for n in codes if not is_ours(n)]
    ours = codes[aa.OURS]
    lines = ["# This run among the nine codes", "",
             "`inside` says whether this run's value lies between the lowest and the highest of the nine "
             "codes; `spread` is this run's distance from their median in units of their full range.", ""]

    def block(title, rows):
        lines.extend([f"## {title}", "", "| model | quantity | this run | lowest | median | highest | inside | spread |",
                      "|---|---|---|---|---|---|---|---|"])
        for label, quantity, mine, theirs, f in rows:
            theirs = [v for v in theirs if v is not None and v == v]
            if mine is None or mine != mine or not theirs:
                continue
            lo, med, hi = min(theirs), float(np.median(theirs)), max(theirs)
            spread = (mine - med) / (hi - lo) if hi > lo else float("nan")
            lines.append(f"| {label} | {quantity} | {mine:{f}} | {lo:{f}} | {med:{f}} | {hi:{f}} | "
                         f"{'yes' if lo <= mine <= hi else 'no'} | {spread:+.2f} |")
        lines.append("")

    def label_of(m_p):
        return f"{aa.MASS[m_p[0]]:.1f} Msun, {m_p[1]}"

    rows = []
    s0 = ours.summary("100", "R01", "suncal")
    m0 = ours.model("100", "R01", "suncal")
    if s0:
        rows.append(("solar calibration", "alpha_MLT", m0["glob"][5],
                     [codes[n].model("100", "R01", "suncal")["glob"][5] for n in others
                      if codes[n].model("100", "R01", "suncal")], ".4f"))
        for key, name, f in (("lum", "L/Lsun", ".4f"), ("teff", "Teff (K)", ".1f")):
            rows.append(("solar calibration", name, s0[key],
                         [(codes[n].summary("100", "R01", "suncal") or {}).get(key) for n in others], f))
    block("Solar-radius calibration (Paper I, table C.1)", rows)
    rows = []
    for m_p in aa.SOLAR_POINTS:
        mine = ours.summary(*m_p)
        if mine is None:
            continue
        for key, name, f, scale in (("lum", "L/Lsun", ".3f", 1.0), ("teff", "Teff (K)", ".1f", 1.0),
                                    ("age", "age (Gyr)", ".4f", 1e-9), ("m_he", "m(He)/M", ".4f", 1.0),
                                    ("c_n", "[C/N]", "+.3f", 1.0)):
            if m_p[1] in ("R01",) and key in ("m_he", "c_n"):
                continue
            rows.append((label_of(m_p), name, mine[key] * scale,
                         [((codes[n].summary(*m_p) or {}).get(key) or float("nan")) * scale for n in others], f))
    block("Solar-calibrated models (Paper I, tables C.2 to C.4)", rows)
    for calibration, title in (("solarcal", "Solar-calibrated models, seismic (Paper II, tables 1 to 4 and C.1)"),
                               ("teffcal", "RGB-calibrated models, seismic (Paper II, tables B.1 to B.4 and C.2)")):
        rows = []
        for m_p in aa.RGB_POINTS:
            mine = ours.seismic(m_p[0], m_p[1], calibration)
            if mine is None:
                continue
            for key, name, f in (("dnu_fit", "Delta nu_fit (muHz)", ".4f"), ("f_dnu", "f_Delta nu", ".4f"),
                                 ("numax", "nu_max (muHz)", ".2f"), ("dpi1", "Delta Pi_1 (s)", ".2f"),
                                 ("dnu_as", "Delta nu_as (muHz)", ".4f")):
                rows.append((label_of(m_p), name, mine[key],
                             [(codes[n].seismic(m_p[0], m_p[1], calibration) or {}).get(key) for n in others], f))
        block(title, rows)
    return "\n".join(lines) + "\n"


FIGURES = [p1_fig1, p1_fig2, p1_fig3, p1_fig4, p1_fig5, p1_fig6, p1_fig7, p1_fig8, p1_fig9, p1_fig10, p1_figB1,
           p2_fig1, p2_fig2, p2_fig3, p2_fig4, p2_fig5, p2_fig6, p2_fig7, p2_fig8, p2_fig9, p2_fig10, p2_fig11,
           p2_fig12, p2_figA4, p2_figA5, p2_figB1, p2_figB2, p2_figB3, p2_figB4, p2_figB5, p2_figC1, p2_figC2,
           p2_figD1]


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=pathlib.Path, default=HERE / "data" / "aarhus_RG_challenge")
    ap.add_argument("--out", type=pathlib.Path, default=HERE / "output")
    ap.add_argument("--only", nargs="+", help="figure names, e.g. p1_fig2 p2_figB5")
    ap.add_argument("--check", action="store_true", help="only test the definitions against the papers' tables")
    args = ap.parse_args(argv)
    if not args.data.exists():
        print(f"cloning {DATA_URL} into {args.data} (about 800 MB)")
        args.data.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "clone", "--depth", "1", DATA_URL, str(args.data)], check=True)
    codes = aa.load_codes(args.data, args.out)
    if aa.OURS not in codes:
        print(f"no {aa.OURS_TAG}_* files under {args.out}: drawing the nine codes only")
    lines, worst = aa.check_against_papers(codes)
    print(lines[-1])
    if args.check:
        print("\n".join(lines))
        return 0
    figures = args.out / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    for fn in FIGURES:
        if args.only and fn.__name__ not in args.only:
            continue
        try:
            fn(codes, figures)
        except Exception as e:  # one figure's missing input must not stop the rest
            print(f"  {fn.__name__}: skipped ({type(e).__name__}: {e})")
    if not args.only:
        (args.out / "tables.md").write_text(tables(codes))
        (args.out / "summary.md").write_text(summary(codes))
        (figures / "captions.md").write_text("".join(f"- `{k}.png`: {v}\n" for k, v in CAPTIONS.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
