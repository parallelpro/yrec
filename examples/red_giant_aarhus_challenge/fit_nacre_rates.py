"""S-factors that make YREC's hydrogen-burning rates follow NACRE.

The challenge asks for the NACRE rates (Angulo et al. 1999). YREC has no
NACRE option: each of its hydrogen-burning rates is an S-factor law
(src/net/reaction_rates.f90, compute_s_factor_rate),

    N_A <sigma v> / (A_1 A_2) = scale * exp(q6 T9^(-1/3) + q7 + (q8 T9)^2)
        * [T9^(-2/3) + q1 T9^(-1/3) + s' (q2 + q3 T9^(1/3)) + s'' (q4 T9^(2/3) + q5 T9)],

whose three multipliers the controls s0_*, s0p_* and s0pp_* set: scale is
S(0) over the fit's reference S(0), and s' and s'' are S'(0)/S(0) and
S''(0)/S(0) over their Solar Fusion I values (src/io/user_inputs.f90).

This script fits scale, s' (and s'' where YREC takes one) so that each law
reproduces NACRE's analytic rate over the temperatures that matter (6-30
MK for the pp chains, 10-45 MK for the CNO cycle), and prints the
controls of aarhus_inlist.template with the fit's largest error. The fitted
S(0) are effective values: they stand for NACRE's rate, not for NACRE's
quoted S(0).

NACRE's analytic rates are written out below as MESA's rates library has
them (rates/private/ratelib.f90, rate_*_nacre), which copies Angulo et
al.'s tables. The helium-burning rates are not adjustable in YREC and
stay Caughlan & Fowler (1988).

Needs numpy.
"""
import math

import numpy as np

AVOGADRO = 6.02214076e23


def nacre(t9, a0, a1, a2, b, c0=0.0, c1=0.0, d0=0.0, d1=0.0, e0=0.0, e1=0.0, e2=0.0):
    """NACRE's analytic form: a nonresonant term and up to three more."""
    rate = a0 * t9 ** (-2 / 3) * math.exp(-a1 * t9 ** (-1 / 3) - (t9 * a2) ** 2) \
        * max(1.0 + sum(bi * t9 ** (i + 1) for i, bi in enumerate(b)), 0.0)
    rate += c0 * t9 ** -1.5 * math.exp(-c1 / t9) + d0 * t9 ** -1.5 * math.exp(-d1 / t9)
    if e0:
        rate += e0 * t9 ** e1 * math.exp(-e2 / t9)
    return rate


# reaction: (NACRE N_A <sigma v>, YREC's fit q1..q8, its reference S(0) in
# keV b, the atomic masses, 2 for identical particles, the Solar Fusion I
# S(0), S'(0), S''(0) that user_inputs.f90 scales against, the fit's
# temperature range in MK, the control's name)
REACTIONS = {
    "p(p,e+ nu)d": (
        lambda t: nacre(t, 4.08e-15, 3.381, 0.0, [3.82, 1.51, 0.144, -1.14e-2]),
        [0.12317, 1.08749, 0.93833, 0.0, 0.0, -3.3804, 20.8964, 0.0], 4.07e-22, 1.007825, 1.007825, 2.0,
        (4.00e-22, 4.48e-24, None), (6.0, 30.0), "pp"),
    "He3(He3,2p)He4": (
        lambda t: nacre(t, 5.59e10, 12.277, 0.0, [-0.135, 2.54e-2, -1.29e-3]),
        [0.03392, -0.273, -0.0648, 0.0, 0.0, -12.2757, 76.6003, 0.0], 5.15e3, 3.016029, 3.016029, 2.0,
        (5.4e3, -4.1, None), (6.0, 30.0), "he3he3"),
    "He3(a,g)Be7": (
        lambda t: nacre(t, 5.46e6, 12.827, 0.0, [-0.307, 8.81e-2, -1.06e-2, 4.46e-4]),
        [0.0325, -0.2085, -0.0474, 0.0, 0.0, -12.826, 67.8036, 0.0], 5.4e-1, 3.016029, 4.002603, 1.0,
        (5.3e-1, -3.0e-4, None), (6.0, 30.0), "he3he4"),
    "C12(p,g)N13": (
        lambda t: nacre(t, 2.00e7, 13.692, 1 / 0.46, [9.89, -59.8, 266.0], 1.00e5, 4.913, 4.24e5, 21.62),
        [0.0304, 0.7630, 0.1626, 4.79, 2.595, -13.6899, 69.130, 0.0], 1.45, 1.007825, 12.0, 1.0,
        (1.34, 2.6e-3, 8.3e-5), (10.0, 45.0), "p_c12"),
    "C13(p,g)N14": (
        lambda t: nacre(t, 9.57e7, 13.72, 1.0, [3.56], 1.50e6, 5.930, 0.0, 0.0, 6.83e5, -0.864, 12.057)
        * (1.0 - min(1.0, 2.070 * math.exp(-37.938 / t))),
        [0.03035, -0.4044, -0.08598, 7.456, 4.032, -13.7173, 70.3809, 0.0], 5.5, 1.007825, 13.003355, 1.0,
        (7.6, -7.8e-3, 7.3e-4), (10.0, 45.0), "p_c13"),
    "N14(p,g)O15": (
        lambda t: nacre(t, 4.83e7, 15.231, 1 / 0.8, [-2.00, 3.41, -2.43], 2.36e3, 3.010, 0.0, 0.0, 6.72e3, 0.380,
                        9.530),
        [0.0273, -1.60, -0.3064, 0.0, 0.0, -15.2281, 69.8517, 0.0], 3.32, 1.007825, 14.003074, 1.0,
        (3.5, -1.28e-2, None), (10.0, 45.0), "p_n14"),
    "O16(p,g)F17": (
        lambda t: 7.37e7 * t ** -0.82 * math.exp(-16.696 * t ** (-1 / 3))
        * (1.0 + 202.0 * math.exp(-70.348 / t - 0.161 * t)),
        [0.02494, -1.224, -0.2139, 0.69703, 0.3097, -16.6925, 70.8012, 0.0], 9.4, 1.007825, 15.994915, 1.0,
        (9.4, -2.4e-2, 5.7e-5), (10.0, 45.0), "p_o16"),
}


def fit(reaction):
    """(S0, S0', S0'' or None, largest |relative error| of the fit, and
    of YREC's law with only S0 fitted)."""
    rate, q, s0_ref, a1, a2, identical, (s0_sf1, sp_sf1, spp_sf1), (lo, hi), _ = reaction
    t9 = np.exp(np.linspace(math.log(lo), math.log(hi), 80)) / 1.0e3
    target = np.array([rate(t) for t in t9]) / identical
    envelope = np.exp(q[5] * t9 ** (-1 / 3) + q[6] + (q[7] * t9) ** 2) * a1 * a2 / AVOGADRO / target
    leading = (t9 ** (-2 / 3) + q[0] * t9 ** (-1 / 3)) * envelope
    first = (q[1] + q[2] * t9 ** (1 / 3)) * envelope
    second = (q[3] * t9 ** (2 / 3) + q[4] * t9) * envelope
    only_s0 = np.linalg.lstsq((leading + first + second)[:, None], np.ones_like(t9), rcond=None)[0][0]
    error_s0 = np.max(np.abs(only_s0 * (leading + first + second) - 1.0))
    if spp_sf1 is None:
        design = np.stack([leading + second, first], axis=1)
    else:
        design = np.stack([leading, first, second], axis=1)
    p = np.linalg.lstsq(design, np.ones_like(t9), rcond=None)[0]
    error = np.max(np.abs(design @ p - 1.0))
    s0 = s0_ref * p[0]
    s0p = (p[1] / p[0]) * sp_sf1 / s0_sf1 * s0
    s0pp = None if spp_sf1 is None else (p[2] / p[0]) * spp_sf1 / s0_sf1 * s0
    return s0, s0p, s0pp, error, error_s0


def main():
    print("! S-factors fitted to the NACRE rates (fit_nacre_rates.py): keV b, b, b/keV")
    for name, reaction in REACTIONS.items():
        s0, s0p, s0pp, error, error_s0 = fit(reaction)
        ctl = reaction[-1]
        lo, hi = reaction[-2]
        print(f" ! {name}: within {error:.2%} of NACRE over {lo:g}-{hi:g} MK ({error_s0:.1%} with S(0) alone)")
        print(f" s0_{ctl} = {s0:.5E}".replace("E", "D"))
        print(f" s0p_{ctl} = {s0p:.5E}".replace("E", "D"))
        if s0pp is not None:
            print(f" s0pp_{ctl} = {s0pp:.5E}".replace("E", "D"))


if __name__ == "__main__":
    main()
