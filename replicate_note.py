"""Reproduce the main results of RATIONAL_GAIN_SATURATION.md with erbium_gain_core.

Run with the Anaconda interpreter (about a minute):

    python replicate_note.py

It prints the tables of the note's Section 8 next to the values reported there, and writes
seven figures to ./figures (600 dpi PNG and PDF, named replicate_note_*):
  exact_reduction     co-, counter- and bidirectional pumping give different inversion
                      profiles but the same gain, and the pump-gain relation (6) holds
  straight_line       the diagnostic P_s,out against chi (eq. (2)), its curvature set by r,
                      and the fit errors of eq. (19) against the note's table
  saturation_scaling  every saturation scale against launched pump power
  universal_r         P_s,sat^{1/2}/P_s,sat^slope (eq. (18)) and the peak fit error against r
  passive_loss        10 dB/m: co- against counter-pumping at identical G0, and eq. (24)
  beyond_ideal        upconversion, paired ions and ASE: the closure fails, the diagnostic stays
  clusters            ion pairs and m-ion clusters (Section 10): the loss no pump bleaches, and G0
All values are for the note's illustrative waveguide (Section 8).
"""
from pathlib import Path
import time

import matplotlib
matplotlib.use("Agg")
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import LogFormatterMathtext, NullFormatter, ScalarFormatter
from scipy.optimize import minimize_scalar

import erbium_gain_core as core
from plot_style import (COLORS, DASHED, HIGHLIGHT_ALPHA, LINEWIDTH, add_notes,
                        configure_plot_style, create_panels, export_figure, fmt_scientific,
                        label_panels, shared_handles)

OUT = Path(__file__).resolve().parent / "figures"
PRM = core.note_example_params()
NC = core.note_constants(PRM)
D_HALF = 10*np.log10(2.0)                     # 3.0103 dB, the half-gain compression
OPEN = dict(markerfacecolor="none", markeredgewidth=0.8, markersize=3.5)

# Values reported in the note (Section 8), for comparison.
NOTE_81 = {0.150: dict(G0=56.142, P_p_out_0=138.156, K_s0=54.439, tau_rec=21.80, W_half=32.886,
                       P_slope=0.13233, P_half=0.15988, peak=0.11214, peak_at=1.3837),
           0.500: dict(G0=56.759, P_p_out_0=488.098, K_s0=191.329, tau_rec=6.20, W_half=115.488,
                       P_slope=0.40354, P_half=0.48715, peak=0.11167, peak_at=1.3833)}
NOTE_81_ERRORS = {0.150: dict(slope=[-0.061, -0.428, -0.430, -1.168], half=[0.104, 0.001, 0.0, -0.517]),
                  0.500: dict(slope=[-0.061, -0.426, -0.428, -1.162], half=[0.104, 0.001, 0.0, -0.514])}
NOTE_81_COMPRESSIONS = [1.0, 3.0, D_HALF, 6.0]
NOTE_82 = {0.150: {"mean profile": (52.122, 0.20839, 0.25597, 0.12187), "co": (52.031, 0.14316, 0.17314, 0.11274),
                   "bidirectional": (52.120, 0.21600, 0.25583, 0.10068), "counter": (52.031, 0.28372, 0.33042, 0.09078)},
           0.500: {"mean profile": (53.038, 0.60177, 0.73804, 0.12095), "co": (53.015, 0.41255, 0.49817, 0.11183),
                   "bidirectional": (53.038, 0.62228, 0.73523, 0.09927), "counter": (53.015, 0.82335, 0.95499, 0.08831)}}
# Remark of Section 8.2, ASE and paired ions together: G0 (dB), P_s,sat^{1/2} (uW), peak error (dB);
# and G0 (dB) with ASE alone or pairs alone, co- or counter-pumped.
NOTE_82_REMARK = {0.150: {"co": (37.638, 4.348, 0.042), "bidirectional": (38.933, 6.211, 0.010),
                          "counter": (37.638, 10.664, 0.025), "ASE only": 40.084, "pairs only": 46.257},
                  0.500: {"co": (42.209, 4.976, 0.055), "bidirectional": (43.083, 7.572, 0.032),
                          "counter": (42.209, 12.510, 0.037), "ASE only": 45.064, "pairs only": 47.513}}

SPLITS = [("co", 1.0, COLORS["primary"], "o"), ("counter", 0.0, COLORS["warm_accent"], "s"),
          ("bidirectional", 0.5, COLORS["cool_accent"], "^")]


def log_axis(ax, axis="x"):
    if axis in ("x", "both"):
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(LogFormatterMathtext())
    if axis in ("y", "both"):
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(LogFormatterMathtext())


def compression_db(chi):
    return -10.0*np.log10(1.0 - np.asarray(chi, float))


def sweep_with_half(prm, P_fwd, P_bwd, coarse, **kwargs):
    """Coarse sweep, then a fine sweep around half gain: G0, P_s,sat^{1/2}, the fine sweep
    and the peak error of the half-gain fit."""
    sweep = core.input_sweep(prm, coarse, P_fwd, P_bwd, **kwargs)
    P_half = core.psat_secant_sweep(sweep)
    fine = core.input_sweep(prm, np.geomspace(1e-3*P_half, 1.5*P_half, 50), P_fwd, P_bwd, **kwargs)
    P_half = core.psat_secant_sweep(fine)
    chi_peak, err_peak = core.peak_error_from_sweep(fine, P_half)
    return dict(sweep=sweep, fine=fine, G0=sweep["G0"], P_half=P_half, chi_peak=chi_peak,
                err_peak=err_peak)


# ----------------------------------------------------------------------------------------
# Section 8.1: lossless tables
# ----------------------------------------------------------------------------------------

def print_section_81():
    print("Constants (note Section 8.1): "
          f"a_p = {NC['a_p']:.4f}, b_p = {NC['b_p']:.4f}, a_s = {NC['a_s']:.4f}, b_s = {NC['b_s']:.4f}, "
          f"r = {NC['r']:.5f}, q = {NC['q']:.5f}, lnG_inf = {NC['lnG_inf']:.4f} ({core.db(np.exp(NC['lnG_inf'])):.3f} dB), "
          f"E_sat = {NC['E_sat']*1e6:.3f} uJ, P'_s,sat = {NC['P_s_sat_prime']*1e3:.4f} mW, "
          f"P_p,th = {NC['P_p_th']*1e3:.3f} mW")
    rows = [("G0 (dB)", "G0", lambda ss: core.db(ss["G0"])),
            ("P_p,out,0 (mW)", "P_p_out_0", lambda ss: 1e3*ss["P_p_out_0"]),
            ("K_s,0 (mW)", "K_s0", lambda ss: 1e3*ss["K_s0"]),
            ("tau_rec (us)", "tau_rec", lambda ss: 1e6*ss["tau_rec"]),
            ("P_s,out^1/2 (mW)", "W_half", lambda ss: 1e3*core.output_power(0.5, ss, NC)),
            ("P_s,sat^slope (uW)", "P_slope", lambda ss: 1e6*core.psat_slope(ss, NC)),
            ("P_s,sat^1/2 (uW)", "P_half", lambda ss: 1e6*core.psat_half(ss, NC))]
    print("\nSection 8.1 (lossless), lumped formulas | z-resolved co-pumped | note")
    for P in (0.150, 0.500):
        ss = core.small_signal(P, NC)
        z = sweep_with_half(PRM, P, 0.0, np.logspace(-11, -4, 36))
        z_slope = core.psat_slope_z(PRM, P, 0.0, P_eps=1e-4*z["P_half"])
        z_values = {"G0": core.db(z["G0"]), "P_slope": 1e6*z_slope, "P_half": 1e6*z["P_half"]}
        print(f"  pump {P*1e3:.0f} mW")
        for label, key, fn in rows:
            zv = f"{z_values[key]:12.5f}" if key in z_values else " "*12
            print(f"    {label:20s} {float(fn(ss)):12.5f} {zv} {NOTE_81[P][key]:12.5f}")
        chi_p, err_p = core.peak_fit_error(0.5, ss, NC)
        print(f"    {'peak error (dB)':20s} {err_p:12.5f} {z['err_peak']:12.5f} {NOTE_81[P]['peak']:12.5f}")
        print(f"    {'at compression (dB)':20s} {compression_db(chi_p):12.4f} {compression_db(z['chi_peak']):12.4f} "
              f"{NOTE_81[P]['peak_at']:12.4f}")
        for kind, P_sat in (("slope", core.psat_slope(ss, NC)), ("half", core.psat_half(ss, NC))):
            chi = 1.0 - 10.0**(-np.array(NOTE_81_COMPRESSIONS)/10.0)
            err = core.fit_error_db(chi, core.output_power(chi, ss, NC), ss["G0"], P_sat)
            print(f"    error of the {kind:5s} fit at 1, 3, 3.01, 6 dB: "
                  + ", ".join(f"{e:+.3f}" for e in err) + "   note: "
                  + ", ".join(f"{e:+.3f}" for e in NOTE_81_ERRORS[P][kind]))


# ----------------------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------------------

def figure_exact_reduction(P_Sigma=0.150):
    """Different internal profiles, identical terminal gain and pump transmission."""
    ss = core.small_signal(P_Sigma, NC)
    P_half = core.psat_half(ss, NC)
    P_grid = np.logspace(-11, -3, 33)
    fig, (ax_f, ax_g, ax_t), notes_ax = create_panels(3, axes_size=(2.35, 2.15), panel_size=1.1,
                                                      side="bottom")
    max_dg, max_rel, max_ledger, n_bars = 0.0, 0.0, 0.0, []
    lnG_line = np.linspace(0.0, ss["lnG0"], 200)
    ax_t.plot(core.db(np.exp(lnG_line)), np.exp(NC["r"]*(lnG_line - NC["lnG_inf"])), color=COLORS["neutral"],
              linewidth=LINEWIDTH["reference"], label="Lumped reduction, eqs. (6), (11)")
    P_dense = np.logspace(-11, -3, 200)
    ax_g.plot(P_dense, core.db(np.exp(core.lumped_gain(P_dense, P_Sigma, NC))), color=COLORS["neutral"],
              linewidth=LINEWIDTH["reference"], label="Lumped reduction, eqs. (6), (11)")
    lnG_lumped = core.lumped_gain(P_grid, P_Sigma, NC)
    for name, share, color, marker in SPLITS:
        fwd, bwd = share*P_Sigma, (1.0 - share)*P_Sigma
        sol = core.solve_z(PRM, P_half, fwd, bwd)
        ax_f.plot(100*sol["z"], sol["n2"][0], color=color, linewidth=LINEWIDTH["primary"],
                  label=name.capitalize() if name == "bidirectional" else f"{name.capitalize()}-pumped")
        n_bars.append(sol["n_bar"][0])
        sweep_sol = core.solve_z(PRM, np.concatenate([[0.0], P_grid]), fwd, bwd)
        u = sweep_sol["u_s"][0]
        max_dg = max(max_dg, np.max(np.abs(core.db(np.exp(u[1:] - lnG_lumped)))))
        rel = np.log(sweep_sol["P_p_out"]/P_Sigma) - NC["r"]*(u - NC["lnG_inf"])
        max_rel = max(max_rel, np.max(np.abs(rel)))
        max_ledger = max(max_ledger, np.max(np.abs(core.ion_ledger_residual(sweep_sol, PRM))))
        ax_g.plot(P_grid, core.db(np.exp(u[1:])), marker, color=color, linestyle="none",
                  label="_nolegend_", **OPEN)
        ax_t.plot(core.db(np.exp(u)), sweep_sol["P_p_out"]/P_Sigma, marker, color=color,
                  linestyle="none", label="_nolegend_", **OPEN)
    n_bar_lumped = (np.log(0.5*ss["G0"]) + NC["a_s"])/NC["b_s"]
    ax_f.axhline(n_bar_lumped, color=COLORS["neutral"], linestyle=DASHED, linewidth=LINEWIDTH["reference"],
                 label=r"Mean $\bar n$, the same for all")
    ax_f.set_xlabel(r"Position, $z$ (cm)")
    ax_f.set_ylabel(r"Upper-level fraction, $n_2$")
    log_axis(ax_g)
    ax_g.set_xlabel(r"Signal input, $P_{\rm s,in}$ (W)")
    ax_g.set_ylabel(r"Gain, $G$ (dB)")
    log_axis(ax_t, "y")
    ax_t.set_xlabel(r"Signal gain, $10\log_{10}G$ (dB)")
    ax_t.set_ylabel(r"Pump transmission, $P_{\rm p,out}/P_{\rm p,\Sigma}$")
    label_panels([ax_f, ax_g, ax_t])
    lines = [rf"Lossless, $P_{{\rm p,\Sigma}}$ = {P_Sigma*1e3:g} mW; (a) at $P_{{\rm s,in}} = P_{{\rm s,sat}}^{{1/2}}$",
             "Markers in (b), (c): z-resolved model, colours as in (a)",
             rf"Largest gain difference to eq. (11): {fmt_scientific(max_dg)} dB",
             rf"Relation (6), largest residual: {fmt_scientific(max_rel)} Np",
             rf"Ion ledger, largest residual: {fmt_scientific(max_ledger)} W",
             rf"$\bar n$ = {n_bars[0]:.6f}, {n_bars[1]:.6f}, {n_bars[2]:.6f} (co, counter, bidir.)"]
    add_notes(ax_g, notes_ax, lines, side="bottom", handles_labels=shared_handles([ax_f, ax_g, ax_t]))
    return fig


def figure_straight_line():
    """W_s(chi) and its chord, the role of r, and the fit errors of eq. (19)."""
    fig, (ax_w, ax_r, ax_e), notes_ax = create_panels(3, axes_size=(2.35, 2.15), panel_size=1.1,
                                                      side="bottom")
    chi = np.linspace(0.0, 0.85, 300)
    for P, color in ((0.150, COLORS["primary"]), (0.500, COLORS["warm_accent"])):
        ss = core.small_signal(P, NC)
        W = core.output_power(chi, ss, NC)
        ax_w.plot(chi, 1e3*W, color=color, linewidth=LINEWIDTH["primary"], label=f"{P*1e3:.0f} mW, eq. (12)")
        ax_w.plot([0.0, 0.85], [0.0, 1e3*core.output_power(0.5, ss, NC)/0.5*0.85], color=color,
                  linestyle=DASHED, linewidth=LINEWIDTH["reference"], label=f"{P*1e3:.0f} mW, chord to half gain")
        z = core.input_sweep(PRM, core.input_power(np.linspace(0.05, 0.8, 11), ss, NC), P, 0.0)
        ax_w.plot(z["chi"], 1e3*z["W_s"], "o", color=color, linestyle="none",
                  label=f"{P*1e3:.0f} mW, z-resolved", **OPEN)
        D = compression_db(chi)
        for kind, P_sat, style in (("initial slope", core.psat_slope(ss, NC), DASHED),
                                   ("half gain", core.psat_half(ss, NC), "-")):
            ax_e.plot(D, core.fit_error_db(chi, core.output_power(chi, ss, NC), ss["G0"], P_sat),
                      color=color, linestyle=style, linewidth=LINEWIDTH["primary"],
                      label=f"{P*1e3:.0f} mW, {kind} fit")
        for kind, marker in (("slope", "s"), ("half", "o")):
            ax_e.plot(NOTE_81_COMPRESSIONS, NOTE_81_ERRORS[P][kind], marker, color=color,
                      linestyle="none", label="Note, Section 8.1 table", **OPEN)
    for r, color, style in ((1e-9, COLORS["neutral"], "-"), (NC["r"], COLORS["primary"], "-"),
                            (1.0, COLORS["grey_accent"], DASHED), (2.0, COLORS["purple_accent"], "-")):
        shape = -np.log1p(-chi)/np.log(2.0) if r < 1e-6 else -np.expm1(r*np.log1p(-chi))/(-np.expm1(-r*np.log(2.0)))
        name = r"$r \to 0$ (uniform pump)" if r < 1e-6 else (rf"$r$ = {r:.2f} (this waveguide)" if r == NC["r"] else rf"$r$ = {r:g}")
        ax_r.plot(chi, shape, color=color, linestyle=style, linewidth=LINEWIDTH["primary"], label=name)
    for ax in (ax_w, ax_r):
        ax.axvspan(0.0, 0.5, color=COLORS["highlight"], alpha=HIGHLIGHT_ALPHA, linewidth=0,
                   label="_nolegend_", zorder=0)
        ax.set_xlim(0.0, 0.85)
        ax.set_ylim(bottom=0.0)
        ax.set_xlabel(r"Gain reduction, $\chi = 1 - G/G_0$")
    ax_w.set_ylabel(r"Signal output, $P_{\rm s,out}$ (mW)")
    ax_r.set_ylabel(r"Shape, $W_{\rm s}(\chi)/W_{\rm s}(1/2)$")
    ax_e.axvspan(0.0, D_HALF, color=COLORS["highlight"], alpha=HIGHLIGHT_ALPHA, linewidth=0,
                 label="_nolegend_", zorder=0)
    ax_e.axhline(0.0, color=COLORS["annotation"], linewidth=0.8, label="_nolegend_")
    ax_e.set_xlim(0.0, 6.5)
    ax_e.set_xlabel(r"True compression, $D$ (dB)")
    ax_e.set_ylabel(r"Fit error, $\Delta_{\rm dB}$ (dB)")
    label_panels([ax_w, ax_r, ax_e])
    lines = ["(a) The rational law is the chord through the origin",
             r"(b) High-gain limit, $1-(1-\chi)^r$ scaled to 1 at $\chi = 1/2$",
             "(c) Error at equal input power, eq. (19); 150 and",
             "500 mW overlap. Shaded: fitted range",
             "Lossless, co-pumped"]
    style = dict(color=COLORS["neutral"], linewidth=LINEWIDTH["primary"])
    proxies = [Line2D([], [], color=COLORS["primary"], linewidth=LINEWIDTH["primary"], label="150 mW"),
               Line2D([], [], color=COLORS["warm_accent"], linewidth=LINEWIDTH["primary"], label="500 mW"),
               Line2D([], [], label="(a) eq. (12); (c) half-gain fit", **style),
               Line2D([], [], linestyle=DASHED, label="(a) chord; (c) initial-slope fit", **style),
               Line2D([], [], marker="o", linestyle="none", color=COLORS["neutral"],
                      label="(a) z-resolved model", **OPEN),
               Line2D([], [], marker="s", linestyle="none", color=COLORS["neutral"],
                      label="(c) values tabulated in the note", **OPEN)]
    r_handles, r_labels = ax_r.get_legend_handles_labels()
    handles = proxies + r_handles
    labels = [h.get_label() for h in proxies] + [f"(b) {label}" for label in r_labels]
    add_notes(ax_w, notes_ax, lines, side="bottom", ncol=2, handles_labels=(handles, labels))
    return fig


def figure_saturation_scaling():
    """All saturation scales against launched pump power (lossless)."""
    pumps = np.geomspace(1.02*NC["P_p_th"], 2.0, 160)
    ss = core.small_signal(pumps, NC)
    halvable = ss["G0"] > 2.0                 # half gain exists only for G0 > 2 (eq. (17))
    P_half = np.where(halvable, core.psat_half(ss, NC), np.nan)
    W_half = np.where(halvable, core.output_power(0.5, ss, NC), np.nan)
    P_slope = core.psat_slope(ss, NC)
    fig, axes, notes_ax = create_panels(4, axes_size=(2.5, 2.1), panel_size=2.3, side="right", n_rows=2)
    ax_g, ax_o, ax_i, ax_t = axes
    mW = 1e3*pumps
    ax_g.plot(mW, core.db(ss["G0"]), color=COLORS["primary"], linewidth=LINEWIDTH["primary"],
              label=r"(a) $G_0$")
    ax_g.axhline(core.db(np.exp(NC["lnG_inf"])), color=COLORS["annotation"], linestyle=DASHED,
                 linewidth=LINEWIDTH["reference"], label=r"(a) $e^{\mathcal{G}_\infty}$, bleaching limit")
    ax_o.plot(mW, 1e3*ss["K_s0"], color=COLORS["primary"], linewidth=LINEWIDTH["primary"],
              label=r"(b) $K_{\rm s,0}$, restoring slope")
    ax_o.plot(mW, 1e3*W_half, color=COLORS["warm_accent"], linewidth=LINEWIDTH["primary"],
              label=r"(b) $P_{\rm s,out}^{1/2}$, 3 dB output")
    ax_o.plot(mW, 1e3*ss["A_p"], color=COLORS["cool_accent"], linestyle=DASHED, linewidth=LINEWIDTH["reference"],
              label=r"(b) $A_{\rm p} = q P_{\rm p,out,0}$")
    ax_o.axhline(1e3*NC["P_s_sat_prime"], color=COLORS["neutral"], linestyle=DASHED,
                 linewidth=LINEWIDTH["reference"], label=r"(b) $P'_{\rm s,sat}$, intrinsic")
    ax_i.plot(mW, 1e6*P_half, color=COLORS["warm_accent"], linewidth=LINEWIDTH["primary"],
              label=r"(c) $P_{\rm s,sat}^{1/2}$, half gain")
    ax_i.plot(mW, 1e6*P_slope, color=COLORS["primary"], linewidth=LINEWIDTH["primary"],
              label=r"(c) $P_{\rm s,sat}^{\rm slope}$, initial slope")
    ax_i.plot(mW, 1e6*ss["A_p"]/ss["G0"], color=COLORS["cool_accent"], linestyle=DASHED,
              linewidth=LINEWIDTH["reference"], label=r"(c) $A_{\rm p}/G_0$, eq. (14)")
    marks = np.array([0.010, 0.020, 0.050, 0.150, 0.500, 1.50])
    z_half = []
    for P in marks:
        guess = core.psat_half(core.small_signal(P, NC), NC)
        z = core.input_sweep(PRM, np.geomspace(0.05*guess, 5*guess, 30), P, 0.0)
        z_half.append(core.psat_secant_sweep(z))
    ax_i.plot(1e3*marks, 1e6*np.array(z_half), "o", color=COLORS["warm_accent"], linestyle="none",
              label=r"(c) $P_{\rm s,sat}^{1/2}$, z-resolved", **OPEN)
    ax_t.plot(mW, 1e6*ss["tau_rec"], color=COLORS["primary"], linewidth=LINEWIDTH["primary"],
              label=r"(d) $\tau_{\rm rec} = E_{\rm sat}/K_{\rm s,0}$")
    ax_t.axhline(1e6*PRM["tau_2"], color=COLORS["neutral"], linestyle=DASHED,
                 linewidth=LINEWIDTH["reference"], label=r"(d) $\tau_2$, lifetime")
    for ax in axes:
        log_axis(ax, "x")
        ax.set_xlabel(r"Launched pump, $P_{\rm p,\Sigma}$ (mW)")
        for P in (150.0, 500.0):
            ax.axvline(P, color=COLORS["annotation"], linewidth=0.8, linestyle=DASHED, label="_nolegend_")
    for ax in (ax_o, ax_i, ax_t):
        log_axis(ax, "y")
    ax_g.set_ylabel(r"$G_0$ (dB)")
    ax_o.set_ylabel("Output-side scale (mW)")
    ax_i.set_ylabel("Input saturation power (µW)")
    ax_t.set_ylabel(r"Time (µs)")
    label_panels(axes)
    lines = [r"Lossless; grey lines mark 150 and 500 mW",
             r"Half-gain scales need $G_0 > 2$",
             rf"$r$ = {NC['r']:.3f}, $q$ = {NC['q']:.3f}",
             rf"$E_{{\rm sat}}$ = {NC['E_sat']*1e6:.3f} µJ, $P'_{{\rm s,sat}}$ = {NC['P_s_sat_prime']*1e3:.3f} mW",
             rf"$P_{{\rm p,th}}$ = {NC['P_p_th']*1e3:.2f} mW",
             r"Output scales grow with the residual",
             r"pump $A_{\rm p}$; input scales are",
             r"those divided by $G_0$ or $G_0/2$"]
    add_notes(ax_g, notes_ax, lines, handles_labels=shared_handles(axes))
    return fig


def figure_universal_r():
    """Ratio of the two input scales and the peak fit error against r."""
    r_line = np.linspace(0.0, 2.0, 401)
    err_line, _ = core.peak_error_limit(r_line)
    fig, (ax_q, ax_e), notes_ax = create_panels(2, axes_size=(2.9, 2.2), panel_size=0.95, side="bottom")
    ax_q.plot(r_line, core.ratio_half_to_slope(r_line), color=COLORS["neutral"], linewidth=LINEWIDTH["primary"],
              label="High-gain, pump-dominated limit")
    ax_e.plot(r_line, err_line, color=COLORS["neutral"], linewidth=LINEWIDTH["primary"],
              label="High-gain, pump-dominated limit")
    r_points = np.array([0.05, 0.1, 0.2, 0.3, NC["r"], 0.6, 0.8, 1.0, 1.25, 1.5, 2.0])
    Sigma_p = PRM["sigma_pa"] + PRM["sigma_pe"]
    Sigma_s = PRM["sigma_sa"] + PRM["sigma_se"]
    for P, color, marker in ((0.150, COLORS["primary"], "o"), (0.500, COLORS["warm_accent"], "s")):
        ratios, errors = [], []
        for r in r_points:
            prm = dict(PRM, Gamma_p=r*PRM["Gamma_s"]*Sigma_s/Sigma_p)
            nc = core.note_constants(prm)
            ss = core.small_signal(P, nc)
            ratios.append(core.psat_half(ss, nc)/core.psat_slope(ss, nc))
            errors.append(core.peak_fit_error(0.5, ss, nc)[1])
        label = rf"Full lumped model, {P*1e3:.0f} mW"
        ax_q.plot(r_points, ratios, marker, color=color, linestyle="none", label=label, **OPEN)
        ax_e.plot(r_points, errors, marker, color=color, linestyle="none", label=label, **OPEN)
    for ax in (ax_q, ax_e):
        ax.axvline(NC["r"], color=COLORS["annotation"], linewidth=0.8, linestyle=DASHED, label="_nolegend_")
        ax.set_xlabel(r"Pump-to-signal ratio, $r = \Gamma_{\rm p}\Sigma_{\rm p}/(\Gamma_{\rm s}\Sigma_{\rm s})$")
        ax.set_xlim(0.0, 2.0)
    ax_e.axhline(0.0, color=COLORS["annotation"], linewidth=0.8, label="_nolegend_")
    ax_q.set_ylabel(r"$P_{\rm s,sat}^{1/2}/P_{\rm s,sat}^{\rm slope}$")
    ax_e.set_ylabel(r"Peak error of half-gain fit (dB)")
    label_panels([ax_q, ax_e])
    lines = [r"Limit in (a): $2(1 - 2^{-r})/r$, eq. (18); in (b): Section 6.1",
             rf"$r$ varied through $\Gamma_{{\rm p}}$; grey line: this waveguide, $r$ = {NC['r']:.3f}",
             r"Only $r = 1$ makes the two scales equal and the rational law exact"]
    add_notes(ax_q, notes_ax, lines, side="bottom", handles_labels=shared_handles([ax_q, ax_e]))
    return fig


def passive_loss_data(P_Sigma, loss_db_per_m=10.0):
    """z-resolved co-, counter- and bidirectional results and the mean-profile closure."""
    alpha = float(core.db_per_m_to_alpha(loss_db_per_m))
    prm = dict(PRM, alpha_p=alpha, alpha_s=alpha)
    nc = core.note_constants(prm)
    out = {}
    for name, share, _, _ in SPLITS:
        res = sweep_with_half(prm, share*P_Sigma, (1.0 - share)*P_Sigma, np.logspace(-11, -4, 36))
        res["P_slope"] = core.psat_slope_z(prm, share*P_Sigma, (1.0 - share)*P_Sigma, P_eps=1e-4*res["P_half"])
        out[name] = res
    ss = core.small_signal_loss(P_Sigma, nc)
    u_half = ss["u0"] - np.log(2.0)
    P_half = float(core.input_power_loss(u_half, P_Sigma, nc))
    W = lambda x: np.exp(ss["u0"] + np.log1p(-x))*core.input_power_loss(ss["u0"] + np.log1p(-x), P_Sigma, nc)
    err = lambda x: core.fit_error_db(x, W(x), ss["G0"], P_half)
    best = minimize_scalar(lambda x: -abs(err(x)), bounds=(1e-9, 0.5), method="bounded",
                           options=dict(xatol=1e-12))
    out["mean profile"] = dict(G0=ss["G0"], P_half=P_half, P_slope=float(ss["P_s_sat_slope"]),
                               chi_peak=best.x, err_peak=float(err(best.x)), W=W, nc=nc)
    return prm, nc, out


def figure_passive_loss(data150):
    """With 10 dB/m: co- and counter-pumping share G0 but not P_s,sat."""
    prm, nc, data = data150
    fig, (ax_g, ax_e), notes_ax = create_panels(2, axes_size=(2.9, 2.2), panel_size=1.2, side="bottom")
    P_dense = np.logspace(-11, -4, 200)
    ax_g.plot(P_dense, core.db(np.exp(core.lumped_gain_loss(P_dense, 0.150, nc))), color=COLORS["neutral"],
              linestyle=DASHED, linewidth=LINEWIDTH["reference"], label="Mean-profile closure, eq. (24)")
    chi = np.linspace(1e-6, 1.0 - 10.0**(-0.4), 300)     # up to 4 dB compression
    mean = data["mean profile"]
    ax_e.plot(compression_db(chi), core.fit_error_db(chi, mean["W"](chi), mean["G0"], mean["P_half"]),
              color=COLORS["neutral"], linestyle=DASHED, linewidth=LINEWIDTH["reference"],
              label="Mean-profile closure, eq. (24)")
    for name, _, color, marker in SPLITS:
        res = data[name]
        sweep = res["sweep"]
        label = f"{name.capitalize()}-pumped, z-resolved"
        ax_g.plot(sweep["P_s_in"], core.db(sweep["G"]), color=color, linewidth=LINEWIDTH["primary"], label=label)
        ax_g.plot(res["P_half"], core.db(res["G0"]/2), marker, color=color, linestyle="none",
                  label="_nolegend_", **OPEN)
        fine = res["fine"]
        ax_e.plot(compression_db(fine["chi"]), core.fit_error_db(fine["chi"], fine["W_s"], fine["G0"], res["P_half"]),
                  color=color, linewidth=LINEWIDTH["primary"], label=label)
    log_axis(ax_g)
    ax_g.set_xlabel(r"Signal input, $P_{\rm s,in}$ (W)")
    ax_g.set_ylabel(r"Gain, $G$ (dB)")
    ax_e.axvspan(0.0, D_HALF, color=COLORS["highlight"], alpha=HIGHLIGHT_ALPHA, linewidth=0,
                 label="_nolegend_", zorder=0)
    ax_e.set_xlim(0.0, 4.0)
    ax_e.set_xlabel(r"True compression, $D$ (dB)")
    ax_e.set_ylabel(r"Error of half-gain fit, $\Delta_{\rm dB}$ (dB)")
    label_panels([ax_g, ax_e])
    lines = [r"10 dB/m (3.6 dB per pass), $P_{\rm p,\Sigma}$ = 150 mW",
             "Open markers in (a): half-gain points"]
    for name in ("co", "counter", "bidirectional", "mean profile"):
        res = data[name]
        lines.append(rf"{name}: $G_0$ = {core.db(res['G0']):.3f} dB, "
                     rf"$P_{{\rm s,sat}}^{{1/2}}$ = {res['P_half']*1e6:.4f} µW")
    lines.append(rf"Counter/co: {data['counter']['P_half']/data['co']['P_half']:.2f} at equal $G_0$")
    add_notes(ax_g, notes_ax, lines, side="bottom", handles_labels=shared_handles([ax_g, ax_e]))
    return fig


def print_section_82(results):
    print("\nSection 8.2 (10 dB/m): G0 (dB), P_s,sat^slope (uW), P_s,sat^1/2 (uW), peak error (dB); this code | note")
    for P, (_, _, data) in results.items():
        print(f"  pump {P*1e3:.0f} mW")
        for name in ("mean profile", "co", "bidirectional", "counter"):
            res = data[name]
            mine = (core.db(res["G0"]), 1e6*res["P_slope"], 1e6*res["P_half"], res["err_peak"])
            note = NOTE_82[P][name]
            print(f"    {name:14s} " + " ".join(f"{m:10.5f}" for m in mine) + "  |  "
                  + " ".join(f"{n:10.5f}" for n in note))


def print_section_82_remark(loss_db_per_m=10.0, n_pairs=0.1, ase_width=40e-9):
    """The remark closing Section 8.2: the same lossy waveguide with ASE in one band (both
    polarizations) and paired ions, the settings of Figure 6."""
    alpha = float(core.db_per_m_to_alpha(loss_db_per_m))
    lossy = dict(PRM, alpha_p=alpha, alpha_s=alpha)
    paired = dict(lossy, n_pairs=n_pairs)
    ase = core.lumped_ase_band(lossy, width=ase_width)
    print(f"\nSection 8.2 remark ({loss_db_per_m:g} dB/m, ASE in {ase_width*1e9:g} nm, n_pairs = {n_pairs}): "
          "G0 (dB), P_s,sat^1/2 (uW), peak error (dB), then the signal-free ASE output and residual pump (mW); "
          "this code | note")
    for P, note in NOTE_82_REMARK.items():
        print(f"  pump {P*1e3:.0f} mW, ASE and pairs")
        for name, share, _, _ in SPLITS:
            P_fwd, P_bwd = share*P, (1.0 - share)*P
            res = sweep_with_half(paired, P_fwd, P_bwd, np.logspace(-11, -3, 33), ase=ase)
            zero = core.solve_z(paired, [0.0], P_fwd, P_bwd, ase=ase)
            P_ase = zero["P_ase_fwd"][:, 0, -1].sum() + zero["P_ase_bwd"][:, 0, 0].sum()
            mine = (core.db(res["G0"]), 1e6*res["P_half"], res["err_peak"])
            print(f"    {name:14s} " + " ".join(f"{m:10.5f}" for m in mine)
                  + f" {1e3*P_ase:8.2f} {1e3*zero['P_p_out'][0]:8.2f}  |  "
                  + " ".join(f"{n:10.5f}" for n in note[name]))
        for name, prm, band in (("ASE only", lossy, ase), ("pairs only", paired, None)):
            G0 = core.solve_z(prm, [0.0], P, 0.0, ase=band)["G"][0, 0]
            print(f"    {name:14s} {core.db(G0):10.5f} (co- or counter-pumped G0)  |  {note[name]:10.5f}")


def figure_beyond_ideal(P_Sigma=0.150):
    """Upconversion, paired ions and ASE break the closure; the diagnostic still applies."""
    cases = [("Ideal two-level", PRM, None, COLORS["primary"]),
             ("Upconversion", dict(PRM, C_up=3e-24), None, COLORS["warm_accent"]),
             ("Paired ions", dict(PRM, n_pairs=0.1), None, COLORS["cool_accent"]),
             ("ASE", PRM, core.lumped_ase_band(PRM), COLORS["purple_accent"])]
    fig, (ax_w, ax_e), notes_ax = create_panels(2, axes_size=(2.9, 2.2), panel_size=1.35, side="bottom")
    ax_w.plot([0.0, 0.62], [0.0, 0.62/0.5], color=COLORS["neutral"], linestyle=DASHED,
              linewidth=LINEWIDTH["reference"], label="Rational law (chord)")
    lines = [rf"Co-pumped, lossless, $P_{{\rm p,\Sigma}}$ = {P_Sigma*1e3:g} mW",
             r"$C_{\rm up} = 3 \times 10^{-24}$ m$^3$/s; $n_{\rm pairs}$ = 0.1; ASE: 40 nm, 2 pol.",
             r"$G_0$ (dB) / $P_{\rm s,sat}^{1/2}$ (µW) / peak error (dB):"]
    identity = 0.0
    for label, prm, ase, color in cases:
        coarse = np.logspace(-11, -3, 33) if ase is not None else np.logspace(-11, -2, 37)
        res = sweep_with_half(prm, P_Sigma, 0.0, coarse, ase=ase)
        fine = res["fine"]
        W_half = 0.5*res["G0"]*res["P_half"]
        usable = fine["chi"] < 0.62
        ax_w.plot(fine["chi"][usable], fine["W_s"][usable]/W_half, color=color, linewidth=LINEWIDTH["primary"],
                  label=label)
        err = core.fit_error_db(fine["chi"], fine["W_s"], fine["G0"], res["P_half"])
        direct = core.db(res["G0"]/(1.0 + fine["P_s_in"]/res["P_half"])/fine["G"])
        identity = max(identity, np.max(np.abs(err - direct)))
        ax_e.plot(compression_db(fine["chi"]), err, color=color, linewidth=LINEWIDTH["primary"], label=label)
        lines.append(rf"  {label}: {core.db(res['G0']):.2f} / {res['P_half']*1e6:.3g} / {res['err_peak']:+.3f}")
    lines.append(rf"Eq. (19) vs direct $G_{{\rm fit}}/G$: largest difference {fmt_scientific(identity, 0)} dB")
    ax_w.axvspan(0.0, 0.5, color=COLORS["highlight"], alpha=HIGHLIGHT_ALPHA, linewidth=0,
                 label="_nolegend_", zorder=0)
    ax_w.set_xlim(0.0, 0.62)
    ax_w.set_ylim(bottom=0.0)
    ax_w.set_xlabel(r"Gain reduction, $\chi = 1 - G/G_0$")
    ax_w.set_ylabel(r"$P_{\rm s,out}/P_{\rm s,out}^{1/2}$")
    ax_e.axvspan(0.0, D_HALF, color=COLORS["highlight"], alpha=HIGHLIGHT_ALPHA, linewidth=0,
                 label="_nolegend_", zorder=0)
    ax_e.set_xlim(0.0, 4.0)
    ax_e.set_xlabel(r"True compression, $D$ (dB)")
    ax_e.set_ylabel(r"Error of half-gain fit, $\Delta_{\rm dB}$ (dB)")
    label_panels([ax_w, ax_e])
    add_notes(ax_w, notes_ax, lines, side="bottom", handles_labels=shared_handles([ax_w, ax_e]))
    return fig


def figure_clusters(n_q=0.1):
    """Ion pairs and m-ion clusters (note Section 10): the loss that no pump bleaches, against
    m, and the small-signal gain against pump power for several m."""
    p = PRM
    to_db = 10.0*np.log10(np.e)                      # power coefficient 1/m -> dB/m
    dotted = (0, (1, 1.5))

    def pump_formula(m):
        """Pump absorption left under a strong pump: eq. (28) with the pump cross sections."""
        return core.quenched_residual_loss(p["sigma_pa"], p["sigma_pe"], p["Gamma_p"], p["N0"], n_q, m)

    def signal_formula(m):
        """Signal loss of the clustered ions under a strong pump alone, eq. (29)."""
        x = p["sigma_pa"]/(np.asarray(m, float)*p["sigma_pa"] + p["sigma_pe"])
        return n_q*p["Gamma_s"]*p["N0"]*(p["sigma_sa"]*(1.0 - x) - p["sigma_se"]*x)

    def model(m, phi=1e33):
        """The same two losses from the model populations of clustered ions alone."""
        prm = dict(p, n_cluster=1.0, m_cluster=m)
        n1, n2, _ = core.level_fractions(np.array([p["sigma_pa"]*phi]),
                                         np.array([p["sigma_pe"]*phi + 1.0/p["tau_2"]]),
                                         np.zeros(1), np.zeros(1), prm)
        return (n_q*p["Gamma_p"]*p["N0"]*(p["sigma_pa"]*n1[0] - p["sigma_pe"]*n2[0]),
                n_q*p["Gamma_s"]*p["N0"]*(p["sigma_sa"]*n1[0] - p["sigma_se"]*n2[0]))

    m_line = np.geomspace(2.0, 100.0, 200)
    m_mark = np.array([2, 3, 4, 5, 7, 10, 15, 20, 30, 50, 100], float)
    marks = np.array([model(m) for m in m_mark])
    gap = np.max(np.abs(marks - np.column_stack([pump_formula(m_mark), signal_formula(m_mark)])))

    fig, (ax_l, ax_g), notes_ax = create_panels(2, axes_size=(2.9, 2.2), panel_size=1.75, side="bottom")
    for formula, column, color, label, passive in (
            (pump_formula, 0, COLORS["brown_accent"], "(a) pump absorption left, eq. (28)",
             p["Gamma_p"]*p["sigma_pa"]),
            (signal_formula, 1, COLORS["grey_accent"], "(a) signal loss, eq. (29)",
             p["Gamma_s"]*p["sigma_sa"])):
        ax_l.plot(m_line, to_db*formula(m_line), color=color, linewidth=LINEWIDTH["primary"], label=label)
        ax_l.plot(m_mark, to_db*marks[:, column], "o", color=color, **OPEN)
        ax_l.axhline(to_db*n_q*p["N0"]*passive, color=color, linewidth=1.0, linestyle=dotted)
    ax_l.plot([], [], "o", color=COLORS["neutral"], label="(a) model populations", **OPEN)
    ax_l.plot([], [], color=COLORS["neutral"], linewidth=1.0, linestyle=dotted,
              label=r"(a) $m \to \infty$: inactive clusters")
    ax_l.axhline(0.0, color=COLORS["annotation"], linewidth=0.8)
    ax_l.set_xscale("log")
    ax_l.set_xticks([2, 5, 10, 20, 50, 100])
    ax_l.xaxis.set_major_formatter(ScalarFormatter())
    ax_l.xaxis.set_minor_formatter(NullFormatter())
    ax_l.set_xlim(2.0, 100.0)
    ax_l.set_xlabel(r"Ions per cluster, $m$")
    ax_l.set_ylabel("Loss under a strong pump (dB/m)")

    pumps = np.geomspace(5e-3, 2.0, 50)
    ideal = core.solve_z(p, np.zeros(1), pumps, 0.0)
    ax_g.plot(1e3*pumps, core.db(ideal["G"][0]), color=COLORS["neutral"], linestyle=DASHED,
              linewidth=LINEWIDTH["reference"], label="(b) no clusters")
    gains = []
    for m, color, label in [(2, COLORS["primary"], r"(b) $m$ = 2 (pairs)"),
                            (3, COLORS["teal_accent"], r"(b) $m$ = 3"),
                            (5, COLORS["cool_accent"], r"(b) $m$ = 5"),
                            (10, COLORS["purple_accent"], r"(b) $m$ = 10"),
                            (np.inf, COLORS["warm_accent"], r"(b) $m \to \infty$ (inactive)")]:
        G0 = core.db(core.solve_z(dict(p, n_cluster=n_q, m_cluster=m), np.zeros(1), pumps, 0.0)["G"][0])
        gains.append(G0[-1])
        ax_g.plot(1e3*pumps, G0, color=color, linewidth=LINEWIDTH["primary"], label=label)
    log_axis(ax_g, "x")
    ax_g.set_xlabel(r"Launched pump, $P_{\rm p,\Sigma}$ (mW)")
    ax_g.set_ylabel(r"Small-signal gain, $G_0$ (dB)")
    lines = [rf"$n_{{\rm cluster}}$ = {n_q:g} of the ions, waveguide of Section 8.1",
             "(a) strong 1480 nm pump; (b) co-pumped, lossless, no ASE",
             rf"(b) $G_0$ at 2 W: {core.db(ideal['G'][0, -1]):.1f} dB without clusters;",
             "     " + ", ".join(f"{value:.1f}" for value in gains) + r" dB for $m$ = 2, 3, 5, 10, $\infty$"]
    label_panels([ax_l, ax_g])
    add_notes(ax_l, notes_ax, lines, side="right", ncol=2,   # notes under the legend
              handles_labels=shared_handles([ax_l, ax_g]))
    print(f"  n_cluster = {n_q}, strong pump: pump loss {to_db*pump_formula(2.0):.3f} dB/m (m = 2), "
          f"{to_db*pump_formula(np.inf):.3f} dB/m (m -> inf); signal loss {to_db*signal_formula(2.0):+.3f} dB/m "
          f"(m = 2), {to_db*signal_formula(np.inf):.3f} dB/m (m -> inf); model against formulas "
          f"{to_db*gap:.1e} dB/m; G0 at 2 W: {core.db(ideal['G'][0, -1]):.2f} dB without clusters, "
          + ", ".join(f"{value:.2f}" for value in gains) + " dB", flush=True)
    return fig


def main():
    configure_plot_style()
    start = time.perf_counter()
    print_section_81()
    loss = {P: passive_loss_data(P) for P in (0.150, 0.500)}
    print_section_82(loss)
    print_section_82_remark()
    print(f"\nTables: {time.perf_counter() - start:.1f} s", flush=True)
    for name, make in [("exact_reduction", figure_exact_reduction),
                       ("straight_line", figure_straight_line),
                       ("saturation_scaling", figure_saturation_scaling),
                       ("universal_r", figure_universal_r),
                       ("passive_loss", lambda: figure_passive_loss(loss[0.150])),
                       ("beyond_ideal", figure_beyond_ideal),
                       ("clusters", figure_clusters)]:
        t0 = time.perf_counter()
        export_figure(make(), OUT / f"replicate_note_{name}")
        print(f"replicate_note_{name}: {time.perf_counter() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
