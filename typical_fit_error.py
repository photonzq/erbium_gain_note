"""Rational-law fit error of a typical erbium-doped waveguide amplifier, set against its
physical parameters, with the background loss as the main variable.

Run with the Anaconda interpreter (about eight minutes on one core for all figures):

    python typical_fit_error.py                    # all figures
    python typical_fit_error.py device material    # only the named ones

The device is the 17 cm waveguide of the scratch notebook ErbiumGain1D.ipynb (its cell 3),
with the 1480/1550 nm cross sections of the note's Section 8: Gamma_p = Gamma_s = 0.30,
N0 = 3.25e26 m^-3, A_N = 3 um^2, tau_2 = 3 ms, 6 dB/m background loss at both wavelengths,
n_pairs = 0.10 of the ions in quenching pairs, n_cluster = 0.05 in optically inactive
clusters (m_cluster = inf), one 43 nm ASE band in both polarizations, and 250 mW of pump
launched on chip from each end (350 mW in the fibre behind a 1.5 dB facet). Gains and powers
are on chip. Fibre-to-fibre values follow from Section 7.1 of the note: subtract both facet
losses from the gain and add the input facet loss to P_s,sat.

Two rational fits G0/(1 + P_s,in/P_s,sat) are compared with the z-resolved model at the same
input power. The error is fit minus model in dB, the note's Delta_dB:
  half-gain fit      G0 from the model and P_s,sat = P_s,sat^{1/2}, exact at 0 and at 3.01 dB
                     of compression (Section 5); its error is the peak over that window
  least-squares fit  G0 and P_s,sat both free, fitted in dB to 61 inputs evenly spaced in dBm
                     (about 0.5 dB apart) from 20 dB below the half-gain input up to 10 dB of
                     compression, as one fits a measured sweep; its error is the largest
                     residual in that window
Every error panel has a right-hand scale that reads the same error as the relative error of
the output power at equal input, 100 (10^(Delta_dB/10) - 1) %, about 23 % per dB. For the
least-squares fit it converts the size of the largest residual as if it were positive; a
negative residual of the same size is slightly smaller in percent (0.45 dB: -9.9 %, not +10.9 %).

Figures (./figures, 600 dpi PNG and PDF, named typical_fit_error_*):
  gain_curve       the typical device: gain, both fits, their errors, and the secant
                   saturation power against compression
  background_loss  G0, P_s,sat^{1/2} and both fit errors against background loss, for co-,
                   bidirectional and counter-pumping, with typical and with ideal ions
  loss_wavelength  the same when the loss sits on the pump only or on the signal only
  device           against total pump power, length and doping area, at 0, 6 and 15 dB/m
  material         against Er concentration, ion-pair fraction and pump overlap
"""
from pathlib import Path
import sys
import time

import matplotlib
matplotlib.use("Agg")
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, NullFormatter, ScalarFormatter

import erbium_gain_core as core
from plot_style import (COLORS, DASHED, HIGHLIGHT_ALPHA, LINEWIDTH, add_notes,
                        configure_plot_style, create_panels, export_figure, label_panels)

OUT = Path(__file__).resolve().parent / "figures"
D_HALF = 10*np.log10(2.0)      # 3.0103 dB, the half-gain compression
D_LSQ = 10.0                   # top of the least-squares window (dB of compression)
LSQ_BELOW_DB = 20.0            # the window starts this far below the half-gain input (dB)
LSQ_POINTS = 61                # inputs in the window, evenly spaced in dBm (about 0.5 dB apart)

TYPICAL = dict(loss=6.0, P_p_Sigma=0.500, forward_share=0.5, ase_width=43e-9)
SCHEMES = [("co-pumped", 1.0, COLORS["primary"]),
           ("bidirectional", 0.5, COLORS["cool_accent"]),
           ("counter-pumped", 0.0, COLORS["warm_accent"])]
LOSS_LEVELS = [(0.0, COLORS["teal_accent"]), (6.0, COLORS["purple_accent"]),
               (15.0, COLORS["brown_accent"])]
DOTTED = (0, (1, 1.5))
DASH_DOT = (0, (5, 1.5, 1, 1.5))
OPEN = dict(markerfacecolor="none", markeredgewidth=0.8, markersize=3.5)
REFERENCE = dict(color=COLORS["annotation"], lw=1.0, ls=DASH_DOT)
TYPICAL_LINE = dict(color=COLORS["annotation"], lw=0.8, ls=DOTTED, zorder=0)


def device(loss_db_per_m=6.0, ions="typical", **changes):
    """The typical waveguide with a background loss (dB/m) equal at both wavelengths.
    ions="ideal" removes the paired and clustered ions. Keyword changes override any key,
    for example alpha_p and alpha_s for a loss on one wavelength only."""
    prm = core.note_example_params()
    prm.update(L=0.17, A_N=3.0e-12, Gamma_p=0.30, Gamma_s=0.30)
    if ions == "typical":
        prm.update(n_pairs=0.10, n_cluster=0.05)
    alpha = float(core.db_per_m_to_alpha(loss_db_per_m))
    prm.update(alpha_p=alpha, alpha_s=alpha)
    prm.update(changes)
    return prm


def gain_sweep(prm, P_fwd, P_bwd, ase_width, n=40):
    """Gain against input over five decades of input power, centred on an estimate of the
    half-gain input from the signal-free residual pump and eq. (17)."""
    ase = core.lumped_ase_band(prm, width=ase_width) if ase_width else None
    zero = core.solve_z(prm, [0.0], P_fwd, P_bwd, ase=ase)
    G0, P_p_out_0 = float(zero["G"][0, 0]), float(zero["P_p_out"][0])
    nc = core.note_constants(prm)
    W_half = nc["q"]*P_p_out_0*(1.0 - 2.0**-nc["r"]) + nc["P_s_sat_prime"]*np.log(2.0)
    P_guess = W_half/max(G0/2.0 - 1.0, 0.5)
    return core.input_sweep(prm, np.geomspace(P_guess/1e3, P_guess*1e2, n), P_fwd, P_bwd, ase=ase)


def lsq_window(P_half, P_top):
    """Inputs of the least-squares fit: 61 powers evenly spaced in dBm from 20 dB below
    P_s,sat^{1/2} up to the input of 10 dB compression. A fixed count, rather than a fixed
    step, keeps the fit a smooth function of the device parameters."""
    lo, hi = core.w_to_dbm(P_half) - LSQ_BELOW_DB, core.w_to_dbm(P_top)
    return core.dbm_to_w(np.linspace(lo, hi, LSQ_POINTS))


def fit_summary(sweep):
    """G0, the half-gain fit with its peak error, and the least-squares fit over 0-10 dB.
    Quantities the sweep cannot reach are NaN."""
    out = dict(G0_dB=float(core.db(sweep["G0"])), P_half=np.nan, W_half=np.nan,
               half_peak=np.nan, lsq_G0_dB=np.nan, lsq_P_sat=np.nan, lsq_max=np.nan,
               lsq_worst=np.nan)
    try:
        P_half = core.psat_secant_sweep(sweep, 0.5)
        out.update(P_half=P_half, W_half=P_half*sweep["G0"]/2.0,
                   half_peak=core.peak_error_from_sweep(sweep, P_half, 0.5)[1])
        P_top = core.input_at_chi(sweep, 1.0 - 10.0**(-D_LSQ/10.0))
    except ValueError:
        return out
    P_win = lsq_window(P_half, P_top)
    if P_win[0] < sweep["P_s_in"][0]:
        raise ValueError("The sweep starts above the least-squares window")
    fit = core.fit_rational_lsq(P_win, core.gain_db_at(sweep, P_win), out["G0_dB"], P_half)
    worst = float(fit["residual_dB"][np.argmax(np.abs(fit["residual_dB"]))])
    out.update(lsq_G0_dB=fit["G0_dB"], lsq_P_sat=fit["P_s_sat"], lsq_max=fit["max_error_dB"],
               lsq_worst=worst, P_win=P_win, lsq_residual=fit["residual_dB"])
    return out


_CACHE = {}


def characterize(prm, P_p_Sigma=TYPICAL["P_p_Sigma"], share=TYPICAL["forward_share"],
                 ase_width=TYPICAL["ase_width"], n=40):
    """fit_summary of one operating point (cached). A failed solve gives NaN and a message."""
    key = (tuple(sorted(prm.items())), P_p_Sigma, share, ase_width, n)
    if key not in _CACHE:
        try:
            sweep = gain_sweep(prm, share*P_p_Sigma, (1.0 - share)*P_p_Sigma, ase_width, n)
            _CACHE[key] = dict(fit_summary(sweep), sweep=sweep)
        except (RuntimeError, ValueError) as err:
            print(f"    skipped: {err}", flush=True)
            _CACHE[key] = dict(G0_dB=np.nan, P_half=np.nan, W_half=np.nan, half_peak=np.nan,
                               lsq_G0_dB=np.nan, lsq_P_sat=np.nan, lsq_max=np.nan, lsq_worst=np.nan)
    return _CACHE[key]


def limit_summary(r):
    """Both fit errors in the high-gain, pump-dominated limit of Section 6.1, where
    P_s,out ~ 1 - (1 - chi)^r and nothing else matters."""
    d = np.geomspace(1e-6, 4.0, 400)
    chi = -np.expm1(-d)
    W = -np.expm1(r*np.log1p(-chi))
    G0 = 1e9
    return fit_summary(dict(P_s_in=W/(G0*(1.0 - chi)), d=d, chi=chi, G0=G0, W_s=W))


def column(results, key):
    return np.array([res[key] for res in results], float)


def legend_line(color, ls="-", label=""):
    return Line2D([], [], color=color, lw=LINEWIDTH["primary"], ls=ls, label=label)


def db_to_percent(x):
    """A fit error in dB as the error of the output power at equal input, in percent:
    100 (10^(x/10) - 1), about 23 % per dB."""
    return 100.0*(10.0**(np.asarray(x, float)/10.0) - 1.0)


def percent_to_db(p):
    return 10.0*np.log10(np.maximum(1.0 + np.asarray(p, float)/100.0, 1e-12))


def percent_axis(ax, label="Output-power\nerror (%)"):
    """Right-hand scale that reads the dB error of ax as an output-power error in percent.
    It replaces the right-hand ticks of ax."""
    ax.tick_params(axis="y", which="both", right=False)
    sec = ax.secondary_yaxis("right", functions=(db_to_percent, percent_to_db))
    sec.tick_params(axis="y", which="both", direction="in")
    sec.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 5, 10]))
    sec.set_ylabel(label)
    return sec


def signed(x, digits):
    """x with an explicit sign and a true minus sign, for figure text."""
    return f"{x:+.{digits}f}".replace("-", "\u2212")


# ----------------------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------------------

def figure_gain_curve():
    """The typical device: gain and both fits, their errors, and the secant saturation power."""
    prm = device(TYPICAL["loss"])
    res = characterize(prm, n=72)
    sweep = res["sweep"]
    P_fwd = TYPICAL["forward_share"]*TYPICAL["P_p_Sigma"]
    P_bwd = TYPICAL["P_p_Sigma"] - P_fwd
    ase = core.lumped_ase_band(prm, width=TYPICAL["ase_width"])
    P_slope = core.psat_slope_z(prm, P_fwd, P_bwd, P_eps=1e-4*res["P_half"], ase=ase)

    P_dbm = core.w_to_dbm(sweep["P_s_in"])
    G_dB = core.db(sweep["G"])
    law_half = core.rational_gain_db(sweep["P_s_in"], res["G0_dB"], res["P_half"])
    law_lsq = core.rational_gain_db(sweep["P_s_in"], res["lsq_G0_dB"], res["lsq_P_sat"])
    window = (core.w_to_dbm(res["P_win"][0]), core.w_to_dbm(res["P_win"][-1]))

    fig, axes, notes_ax = create_panels(3, axes_size=(2.5, 2.05), panel_size=0.95, side="bottom")
    ax_gain, ax_err, ax_sec = axes
    for ax in (ax_gain, ax_err):
        ax.axvspan(*window, color=COLORS["highlight"], alpha=HIGHLIGHT_ALPHA, lw=0, zorder=0)
        ax.axvline(core.w_to_dbm(res["P_half"]), **TYPICAL_LINE)
    ax_gain.plot(P_dbm, G_dB, color=COLORS["primary"], lw=LINEWIDTH["primary"], label="$z$-resolved model")
    ax_gain.plot(P_dbm, law_half, color=COLORS["warm_accent"], lw=LINEWIDTH["reference"], ls=DASHED,
                 label=r"half-gain fit ($G_0$ of the model, $P_{\rm s,sat}^{1/2}$)")
    ax_gain.plot(P_dbm, law_lsq, color=COLORS["cool_accent"], lw=LINEWIDTH["reference"], ls=DASHED,
                 label=r"least-squares fit ($G_0$, $P_{\rm s,sat}$ free)")
    ax_gain.set_xlabel(r"Signal input $P_{\rm s,in}$ (dBm)")
    ax_gain.set_ylabel("Gain (dB)")
    ax_gain.set_ylim(0.0, 25.0)

    ax_err.axhline(0.0, color=COLORS["annotation"], lw=0.8)
    ax_err.plot(P_dbm, core.fit_error_db(sweep["chi"], sweep["W_s"], sweep["G0"], res["P_half"]),
                color=COLORS["warm_accent"], lw=LINEWIDTH["primary"])
    ax_err.plot(P_dbm, law_lsq - G_dB, color=COLORS["cool_accent"], lw=LINEWIDTH["primary"])
    ax_err.set_xlabel(r"Signal input $P_{\rm s,in}$ (dBm)")
    ax_err.set_ylabel(r"Fit error $\Delta_{\rm dB}$ (dB)")
    ax_err.set_ylim(-1.2, 0.8)
    percent_axis(ax_err, "Output-power error (%)")
    for ax in (ax_gain, ax_err):
        ax.set_xlim(P_dbm[0], P_dbm[-1])

    D = core.db(1.0/(1.0 - sweep["chi"]))
    P_sec = sweep["P_s_in"]*(1.0 - sweep["chi"])/sweep["chi"]
    keep = D <= 12.0
    ax_sec.plot(D[keep], 1e3*P_sec[keep], color=COLORS["primary"], lw=LINEWIDTH["primary"])
    ax_sec.plot([0.0], [1e3*P_slope], "o", color=COLORS["primary"], **OPEN,
                label=r"initial slope $P_{\rm s,sat}^{\rm slope}$")
    ax_sec.axhline(1e3*res["P_half"], color=COLORS["warm_accent"], lw=LINEWIDTH["reference"], ls=DASHED)
    ax_sec.axhline(1e3*res["lsq_P_sat"], color=COLORS["cool_accent"], lw=LINEWIDTH["reference"], ls=DASHED)
    ax_sec.axvline(D_HALF, **TYPICAL_LINE)
    ax_sec.set_xlabel("Gain compression (dB)")
    ax_sec.set_ylabel(r"Secant $P_{\rm s,sat}^{[X]}$ (mW)")
    ax_sec.set_xlim(-0.3, 12.0)
    label_panels(axes)

    handles = [legend_line(COLORS["primary"], label="$z$-resolved model"),
               legend_line(COLORS["warm_accent"], DASHED, r"half-gain fit: $G_0$ of the model, $P_{\rm s,sat}^{1/2}$"),
               legend_line(COLORS["cool_accent"], DASHED, r"least-squares fit: $G_0$, $P_{\rm s,sat}$ free"),
               Patch(color=COLORS["highlight"], alpha=HIGHLIGHT_ALPHA, lw=0, label="least-squares window (0 to 10 dB)"),
               Line2D([], [], **TYPICAL_LINE, label="3.01 dB compression"),
               Line2D([], [], color=COLORS["primary"], ls="none", marker="o", **OPEN,
                      label=r"initial-slope $P_{\rm s,sat}^{\rm slope}$")]
    lines = [r"17 cm, 6 dB/m, 250 + 250 mW on chip, pairs, clusters, ASE",
             rf"$G_0$ = {res['G0_dB']:.2f} dB, $P_{{\rm s,sat}}^{{1/2}}$ = {1e3*res['P_half']:.3f} mW, "
             rf"$P_{{\rm s,out}}^{{1/2}}$ = {1e3*res['W_half']:.1f} mW",
             rf"half-gain fit: peak error {signed(res['half_peak'], 3)} dB "
             rf"({signed(db_to_percent(res['half_peak']), 1)} % in output power)",
             rf"least-squares fit: $G_0$ = {res['lsq_G0_dB']:.2f} dB, $P_{{\rm s,sat}}$ = "
             rf"{1e3*res['lsq_P_sat']:.3f} mW",
             rf"largest residual {signed(res['lsq_worst'], 2)} dB "
             rf"({signed(db_to_percent(res['lsq_worst']), 1)} %)"]
    add_notes(ax_gain, notes_ax, lines, side="bottom", handles_labels=(handles, [h.get_label() for h in handles]))
    export_figure(fig, OUT / "typical_fit_error_gain_curve")
    print(f"  typical device: G0 {res['G0_dB']:.3f} dB, P1/2 {1e3*res['P_half']:.4f} mW, "
          f"P_slope {1e3*P_slope:.4f} mW, W1/2 {1e3*res['W_half']:.2f} mW, half-gain peak {res['half_peak']:+.4f} dB, "
          f"LSQ G0 {res['lsq_G0_dB']:.3f} dB, P_sat {1e3*res['lsq_P_sat']:.4f} mW, max {res['lsq_max']:.3f} dB, "
          f"largest residual {res['lsq_worst']:+.3f} dB ({db_to_percent(res['lsq_worst']):+.2f} %)")
    return res


def quantity_panels(axes, x, curves, reference=None):
    """Fill the four panels G0, P_s,sat^{1/2}, half-gain peak error and least-squares error.
    curves: list of (results, color, linestyle); reference: (half, lsq) limit values or
    arrays over x."""
    keys = ["G0_dB", "P_half", "half_peak", "lsq_max"]
    scale = [1.0, 1e3, 1.0, 1.0]
    for results, color, ls in curves:
        for ax, key, s in zip(axes, keys, scale):
            ax.plot(x, s*column(results, key), color=color, ls=ls, lw=LINEWIDTH["primary"])
    if reference is not None:
        for ax, ref in zip(axes[2:], reference):
            ax.plot(x, np.broadcast_to(ref, np.shape(x)), **REFERENCE)
    axes[0].set_ylabel(r"$G_0$ (dB)")
    axes[1].set_ylabel(r"$P_{\rm s,sat}^{1/2}$ (mW)")
    axes[2].set_ylabel("Half-gain fit\npeak error (dB)")
    axes[3].set_ylabel("Least-squares fit\nlargest error (dB)")


def figure_background_loss(losses):
    """G0, P_s,sat^{1/2} and both fit errors against background loss."""
    data = {}
    for ions in ("typical", "ideal"):
        for name, share, _ in SCHEMES:
            t = time.perf_counter()
            data[ions, name] = [characterize(device(loss, ions), share=share,
                                             ase_width=TYPICAL["ase_width"] if ions == "typical" else None)
                                for loss in losses]
            print(f"  {ions:7s} {name:14s} {time.perf_counter() - t:5.1f} s", flush=True)
    r = core.note_constants(device())["r"]
    lim = limit_summary(r)

    fig, axes, notes_ax = create_panels(4, axes_size=(2.85, 2.1), panel_size=2.3, side="right", n_rows=2)
    curves = [(data[ions, name], color, "-" if ions == "typical" else DASHED)
              for ions in ("typical", "ideal") for name, _, color in SCHEMES]
    quantity_panels(axes, losses, curves, reference=(lim["half_peak"], lim["lsq_max"]))
    for ax in axes:
        ax.axvline(TYPICAL["loss"], **TYPICAL_LINE)
        ax.set_xlim(losses[0], losses[-1])
        ax.set_xlabel("Background loss (dB/m)")
    axes[1].set_ylim(bottom=0.0)
    axes[2].set_ylim(0.0, 0.13)
    axes[3].set_ylim(0.0, 0.6)
    for ax in axes[2:]:
        percent_axis(ax)
    label_panels(axes)

    handles = [legend_line(color, label=name) for name, _, color in SCHEMES] + [
        legend_line(COLORS["neutral"], "-", "typical ions: pairs, clusters, ASE"),
        legend_line(COLORS["neutral"], DASHED, "ideal two-level ions"),
        Line2D([], [], **REFERENCE, label="high-gain, pump-dominated limit"),
        Line2D([], [], **TYPICAL_LINE, label="typical loss, 6 dB/m")]
    lines = ["17 cm, 500 mW on chip",
             "loss equal at 1480 and 1550 nm",
             "(a): the three schemes overlap",
             f"limit: $r$ = {r:.3f} (Section 6.1)"]
    add_notes(axes[0], notes_ax, lines, side="right", handles_labels=(handles, [h.get_label() for h in handles]))
    export_figure(fig, OUT / "typical_fit_error_background_loss")

    print("  loss (dB/m) | G0 (dB), P1/2 (mW), half-gain peak (dB), LSQ max (dB) for co / bidir / counter, typical ions")
    for i, loss in enumerate(losses):
        row = " | ".join(f"{data['typical', n][i]['G0_dB']:6.2f} {1e3*data['typical', n][i]['P_half']:6.3f} "
                         f"{data['typical', n][i]['half_peak']:+.4f} {data['typical', n][i]['lsq_max']:.3f}"
                         for n, _, _ in SCHEMES)
        print(f"    {loss:5.1f} | {row}")
    print(f"  limit r = {r:.4f}: half-gain {lim['half_peak']:+.4f} dB ({db_to_percent(lim['half_peak']):+.2f} %), "
          f"LSQ {lim['lsq_max']:.4f} dB, largest residual {lim['lsq_worst']:+.4f} dB "
          f"({db_to_percent(lim['lsq_worst']):+.2f} %)")
    return data


def figure_loss_wavelength(losses):
    """The same quantities with the loss on the pump only or on the signal only."""
    placements = [("pump only", lambda a: dict(alpha_p=a, alpha_s=0.0)),
                  ("signal only", lambda a: dict(alpha_p=0.0, alpha_s=a))]
    data = {}
    for where, split in placements:
        for name, share, _ in SCHEMES:
            t = time.perf_counter()
            data[where, name] = [characterize(device(0.0, **split(float(core.db_per_m_to_alpha(loss)))), share=share)
                                 for loss in losses]
            print(f"  loss on {where:11s} {name:14s} {time.perf_counter() - t:5.1f} s", flush=True)

    fig, axes, notes_ax = create_panels(6, axes_size=(2.4, 1.9), panel_size=0.6, side="bottom", n_rows=2)
    keys = [("G0_dB", 1.0, r"$G_0$ (dB)"), ("P_half", 1e3, r"$P_{\rm s,sat}^{1/2}$ (mW)"),
            ("half_peak", 1.0, "Half-gain fit, peak error (dB)")]
    for row, (where, _) in enumerate(placements):
        for col, (key, s, ylabel) in enumerate(keys):
            ax = axes[3*row + col]
            for name, _, color in SCHEMES:
                ax.plot(losses, s*column(data[where, name], key), color=color, lw=LINEWIDTH["primary"])
            ax.axvline(TYPICAL["loss"], **TYPICAL_LINE)
            ax.set_xlim(losses[0], losses[-1])
            ax.set_xlabel(f"Loss on the {where.split()[0]} (dB/m)")
            ax.set_ylabel(ylabel.replace(", ", "\n"))
    for col in range(3):           # one y range per quantity, so the two rows compare directly
        lo = min(axes[col].get_ylim()[0], axes[3 + col].get_ylim()[0])
        hi = max(axes[col].get_ylim()[1], axes[3 + col].get_ylim()[1])
        for ax in (axes[col], axes[3 + col]):
            ax.set_ylim(lo, hi)
    percent_axis(axes[2])
    percent_axis(axes[5])
    label_panels(axes)
    handles = [legend_line(color, label=name) for name, _, color in SCHEMES] + [
        Line2D([], [], **TYPICAL_LINE, label="6 dB/m")]
    lines = ["top: loss on the 1480 nm pump only",
             "bottom: loss on the 1550 nm signal only",
             "otherwise the typical device"]
    add_notes(axes[0], notes_ax, lines, side="bottom", ncol=2,
              handles_labels=(handles, [h.get_label() for h in handles]))
    export_figure(fig, OUT / "typical_fit_error_loss_wavelength")

    print("  loss (dB/m) | P1/2 (mW), half-gain peak (dB) for co / bidir / counter")
    for where, _ in placements:
        for i, loss in enumerate(losses):
            row = " | ".join(f"{1e3*data[where, n][i]['P_half']:6.3f} {data[where, n][i]['half_peak']:+.4f}"
                             for n, _, _ in SCHEMES)
            print(f"    {where:11s} {loss:5.1f} | {row}")
    return data


def figure_parameters(stem, sweeps):
    """A 4 x 3 grid: G0, P_s,sat^{1/2} and both fit errors (rows) against three physical
    parameters (columns), for background losses of 0, 6 and 15 dB/m, bidirectional pumping.
    sweeps: list of (label, x values, x scale for display, typical x,
    function (x, loss) -> (prm, P_p_Sigma), log_x)."""
    fig, axes, notes_ax = create_panels(12, axes_size=(2.3, 1.55), panel_size=0.5, side="bottom", n_rows=4)
    grid = np.array(axes).reshape(4, 3)
    for col, (xlabel, xs, xscale, x_typ, build, log_x) in enumerate(sweeps):
        t = time.perf_counter()
        column_axes = grid[:, col]
        curves = []
        for loss, color in LOSS_LEVELS:
            results = []
            for x in xs:
                prm, P_p_Sigma = build(x, loss)
                results.append(characterize(prm, P_p_Sigma=P_p_Sigma))
            curves.append((results, color, "-"))
            print(f"  {stem} {xlabel.split(' (')[0]:22s} {loss:4.1f} dB/m: "
                  + ", ".join(f"{res['G0_dB']:.1f}/{res['half_peak']:+.3f}/{res['lsq_max']:.2f}" for res in results),
                  flush=True)
        r = np.array([core.note_constants(build(x, 0.0)[0])["r"] for x in xs])
        limits = [limit_summary(ri) for ri in r]
        quantity_panels(column_axes, xscale*np.asarray(xs), curves,
                        reference=(column(limits, "half_peak"), column(limits, "lsq_max")))
        for ax in column_axes:
            ax.axvline(xscale*x_typ, **TYPICAL_LINE)
            if log_x:
                ax.set_xscale("log")
                ax.set_xticks([1, 3, 10, 30])
                ax.xaxis.set_major_formatter(ScalarFormatter())
                ax.xaxis.set_minor_formatter(NullFormatter())
            ax.set_xlim(xscale*xs[0], xscale*xs[-1])
        column_axes[1].set_yscale("log")
        column_axes[-1].set_xlabel(xlabel)
        print(f"    ({time.perf_counter() - t:.1f} s)", flush=True)
    for row, limits in zip(grid, (None, None, (-0.05, 0.30), (0.0, 1.2))):
        if limits is None:         # one y range per row, so the columns compare directly
            limits = (min(ax.get_ylim()[0] for ax in row), max(ax.get_ylim()[1] for ax in row))
        for col, ax in enumerate(row):
            ax.set_ylim(*limits)
            if col > 0:
                ax.set_ylabel("")
                ax.tick_params(labelleft=False)
    for ax in grid[2:, -1]:        # each error row shares one scale, read in percent at the right
        percent_axis(ax)
    for ax in grid[:-1].ravel():
        ax.tick_params(labelbottom=False)
    label_panels(axes)
    handles = [legend_line(color, label=f"{loss:.0f} dB/m") for loss, color in LOSS_LEVELS] + [
        Line2D([], [], **REFERENCE, label="high-gain limit"),
        Line2D([], [], **TYPICAL_LINE, label="typical device")]
    lines = ["bidirectional pumping, pairs, clusters, ASE",
             "loss equal at both wavelengths"]
    add_notes(grid[0, 0], notes_ax, lines, side="bottom", ncol=3,
              handles_labels=(handles, [h.get_label() for h in handles]))
    export_figure(fig, OUT / stem)


LOSSES = np.arange(0.0, 20.0 + 1e-9, 2.0)      # background loss axis of Figures 8 and 9 (dB/m)
P_TYP = TYPICAL["P_p_Sigma"]

# Columns of the parameter figures: (label, values, display scale, typical value,
# value, loss -> (parameters, total pump), logarithmic x axis).
DEVICE_SWEEPS = [
    ("Total pump on chip (mW)", [0.10, 0.20, 0.30, 0.40, 0.50, 0.65, 0.80, 1.00], 1e3, P_TYP,
     lambda x, loss: (device(loss), x), False),
    ("Length (cm)", [0.05, 0.065, 0.08, 0.10, 0.12, 0.14, 0.17, 0.20, 0.24, 0.28, 0.32, 0.36, 0.40], 1e2, 0.17,
     lambda x, loss: (device(loss, L=x), P_TYP), False),
    (r"Doping area $A_N$ ($\mu$m$^2$)", [1e-12, 1.5e-12, 2e-12, 3e-12, 5e-12, 8e-12, 15e-12, 30e-12], 1e12, 3e-12,
     lambda x, loss: (device(loss, A_N=x), P_TYP), True)]
MATERIAL_SWEEPS = [
    (r"Er concentration ($10^{20}$ cm$^{-3}$)",
     [0.5e26, 0.75e26, 1.0e26, 1.25e26, 1.5e26, 2.0e26, 2.5e26, 3.25e26, 4.0e26, 4.5e26, 5.0e26], 1e-26, 3.25e26,
     lambda x, loss: (device(loss, N0=x), P_TYP), False),
    ("Ions in pairs (%)", [0.0, 0.04, 0.07, 0.10, 0.14, 0.18, 0.24, 0.30], 1e2, 0.10,
     lambda x, loss: (device(loss, n_pairs=x), P_TYP), False),
    (r"Pump overlap $\Gamma_{\rm p}$ ($\Gamma_{\rm s}$ = 0.30)", [0.10, 0.18, 0.24, 0.30, 0.40, 0.50, 0.62, 0.75],
     1.0, 0.30, lambda x, loss: (device(loss, Gamma_p=x), P_TYP), False)]

FIGURES = {
    "gain_curve": figure_gain_curve,
    "background_loss": lambda: figure_background_loss(LOSSES),
    "loss_wavelength": lambda: figure_loss_wavelength(LOSSES),
    "device": lambda: figure_parameters("typical_fit_error_device", DEVICE_SWEEPS),
    "material": lambda: figure_parameters("typical_fit_error_material", MATERIAL_SWEEPS),
}


def main(names=None):
    """Draw the named figures (all by default), for example main(["device"])."""
    configure_plot_style()
    t0 = time.perf_counter()
    for name in names or FIGURES:
        print(name, flush=True)
        FIGURES[name]()
    print(f"done in {time.perf_counter() - t0:.0f} s; figures in {OUT}")


if __name__ == "__main__":
    main(sys.argv[1:])
