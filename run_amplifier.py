"""Drive the z-resolved amplifier model for one configuration and plot the results.

Edit CASE below, or copy this file, to change the waveguide, the pumping or the inputs;
then run it with the Anaconda interpreter:

    python run_amplifier.py

It takes about 15 s. Figures go to ./figures as 600 dpi PNG and PDF files named
run_amplifier_*:
  profiles        powers and level fractions along the doped section
  gain_vs_input   gain against signal input power with the rational half-gain law, and the
                  straight-line diagnostic P_s,out against chi (note eq. (2))
  gain_vs_pump    small-signal gain and residual pump against launched pump power
  pump_schemes    in-band (two-level) against 980 nm (three-level) pumping
"""
from pathlib import Path
import time

import matplotlib
matplotlib.use("Agg")
import numpy as np
from matplotlib.ticker import LogFormatterMathtext

import erbium_gain_core as core
from plot_style import (COLORS, DASHED, HIGHLIGHT_ALPHA, LINEWIDTH, add_notes,
                        configure_plot_style, create_panels, export_figure, label_panels,
                        shared_handles)

OUT = Path(__file__).resolve().parent / "figures"

CASE = dict(
    params=core.note_example_params(),  # core.pump_980_params(tau_32=20e-6) for a three-level pump
    loss_db_per_m=0.0,                  # passive loss at pump and signal wavelengths (dB/m)
    P_p_Sigma=0.150,                    # total launched pump power (W)
    forward_share=0.5,                  # P_p^+(0)/P_p,Sigma: 1 co-, 0 counter-, 0.5 bidirectional
    P_s_in=1.0e-6,                      # signal input power for the z profiles (W)
    C_up=0.0,                           # cooperative upconversion coefficient (m^3/s)
    ase_width=None,                     # for example 40e-9 adds one ASE band in both directions (m)
)

PANELS = dict(axes_size=(2.9, 2.3), panel_size=1.05, side="bottom")   # flat figures: notes below


def case_params(case):
    """Parameter dict of the case: the base parameters with loss and upconversion applied."""
    prm = dict(case["params"])
    alpha = float(core.db_per_m_to_alpha(case["loss_db_per_m"]))
    prm.update(alpha_p=alpha, alpha_s=alpha, C_up=case["C_up"])
    return prm


def case_pumps(case, P_p_Sigma=None):
    """Forward and backward launched pump powers, P_p^+(0) and P_p^-(L)."""
    total = case["P_p_Sigma"] if P_p_Sigma is None else P_p_Sigma
    return total*case["forward_share"], total*(1.0 - case["forward_share"])


def case_ase(case, prm):
    return None if case["ase_width"] is None else core.lumped_ase_band(prm, width=case["ase_width"])


def is_ideal_two_level(prm, ase):
    """True when the lumped reduction of the note applies: exactly without passive loss,
    and through the mean-profile closure with it."""
    return (ase is None and prm["C_up"] == 0 and prm["n_pairs"] == 0 and prm["n_cluster"] == 0
            and prm["sigma_p_esa"] == 0 and (prm["pump_level"] == 2 or prm["tau_32"] == 0))


def case_lines(case, prm):
    """Three short lines describing the case for the notes panels."""
    if prm["pump_level"] == 2:
        scheme = f"{prm['lambda_p']*1e9:.0f} nm in-band pump"
    else:
        scheme = rf"{prm['lambda_p']*1e9:.0f} nm pump via level 3, $\tau_{{32}}$ = {prm['tau_32']*1e6:g} µs"
    ase = "one ASE band" if case["ase_width"] else "no ASE"
    return [f"{scheme}, {prm['lambda_s']*1e9:.0f} nm signal",
            rf"$L$ = {prm['L']*100:g} cm, loss {case['loss_db_per_m']:g} dB/m, {ase}",
            rf"$P_{{\rm p,\Sigma}}$ = {case['P_p_Sigma']*1e3:g} mW, forward share {case['forward_share']:g}"]


def dbm_masked(P, floor=1e-15):
    """Power in dBm, with values below floor (W) masked so zero channels do not set the axis."""
    P = np.asarray(P, float)
    return np.where(P > floor, core.w_to_dbm(np.maximum(P, floor)), np.nan)


def log_x(ax):
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(LogFormatterMathtext())


def figure_profiles(case, prm):
    """Powers and level fractions along z at one operating point."""
    P_fwd, P_bwd = case_pumps(case)
    ase = case_ase(case, prm)
    sol = core.solve_z(prm, case["P_s_in"], P_fwd, P_bwd, ase=ase)
    z_cm = 100.0*sol["z"]
    fig, (ax_p, ax_f), notes_ax = create_panels(2, **PANELS)
    curves = [(sol["P_p_fwd"][0], COLORS["warm_accent"], "-", r"Pump, $P_{\rm p}^{+}$"),
              (sol["P_p_bwd"][0], COLORS["warm_accent"], DASHED, r"Pump, $P_{\rm p}^{-}$"),
              (sol["P_s"][0, 0], COLORS["primary"], "-", r"Signal, $P_{\rm s}^{+}$")]
    if ase is not None:
        curves += [(sol["P_ase_fwd"][:, 0].sum(axis=0), COLORS["teal_accent"], "-", "ASE, forward"),
                   (sol["P_ase_bwd"][:, 0].sum(axis=0), COLORS["teal_accent"], DASHED, "ASE, backward")]
    for P, color, style, label in curves:
        if np.max(P) > 0:
            ax_p.plot(z_cm, dbm_masked(P), color=color, linestyle=style,
                      linewidth=LINEWIDTH["primary"], label=label)
    ax_p.set_xlabel(r"Position, $z$ (cm)")
    ax_p.set_ylabel("Power (dBm)")
    ax_f.plot(z_cm, sol["n2"][0], color=COLORS["purple_accent"], linewidth=LINEWIDTH["primary"],
              label=r"Upper level, $n_2$")
    ax_f.plot(z_cm, sol["n1"][0], color=COLORS["neutral"], linewidth=LINEWIDTH["primary"],
              label=r"Ground level, $n_1$")
    if np.max(sol["n3"]) > 1e-6:
        ax_f.plot(z_cm, sol["n3"][0], color=COLORS["cool_accent"], linewidth=LINEWIDTH["primary"],
                  label=r"Pump level, $n_3$")
    ax_f.axhline(sol["n_bar"][0], color=COLORS["purple_accent"], linestyle=DASHED,
                 linewidth=LINEWIDTH["reference"], label=r"Mean upper level, $\bar n$")
    ax_f.set_xlabel(r"Position, $z$ (cm)")
    ax_f.set_ylabel("Level fraction")
    ax_f.set_ylim(0.0, 1.0)
    label_panels([ax_p, ax_f])
    two_point = ase is not None or P_bwd > 0
    solver = f"solve_bvp, {sol['nodes'].max()} mesh nodes" if two_point else "solve_ivp"
    lines = case_lines(case, prm) + [
        rf"$P_{{\rm s,in}}$ = {case['P_s_in']*1e6:g} µW: $G$ = {core.db(sol['G'][0, 0]):.2f} dB",
        rf"$P_{{\rm s,out}}$ = {sol['P_s_out'][0, 0]*1e3:.2f} mW, "
        rf"$P_{{\rm p,out}}$ = {sol['P_p_out'][0]*1e3:.1f} mW",
        rf"$\bar n$ = {sol['n_bar'][0]:.4f}; {solver}"]
    add_notes(ax_p, notes_ax, lines, side="bottom", ncol=2,
              handles_labels=shared_handles([ax_p, ax_f]))
    return fig


def figure_gain_vs_input(case, prm):
    """Gain against input power and the straight-line diagnostic of the rational law."""
    P_fwd, P_bwd = case_pumps(case)
    ase = case_ase(case, prm)
    sweep = core.input_sweep(prm, np.logspace(-12, -2, 61), P_fwd, P_bwd, ase=ase)
    P_half = core.psat_secant_sweep(sweep)
    fine = core.input_sweep(prm, np.geomspace(1e-3*P_half, 1.5*P_half, 60), P_fwd, P_bwd, ase=ase)
    P_slope = core.psat_slope_z(prm, P_fwd, P_bwd, P_eps=1e-4*P_half, ase=ase)
    chi_peak, err_peak = core.peak_error_from_sweep(fine, P_half)
    rational = r"Rational law, $P_{\rm s,sat}^{1/2}$"

    fig, (ax_g, ax_w), notes_ax = create_panels(2, **PANELS)
    P = sweep["P_s_in"]
    ax_g.plot(P, core.db(sweep["G"]), color=COLORS["primary"], linewidth=LINEWIDTH["primary"],
              label="z-resolved model")
    if is_ideal_two_level(prm, ase):
        nc = core.note_constants(prm)
        lossless = nc["ell_p"] == 0 and nc["ell_s"] == 0
        u_lumped = core.lumped_gain(P, case["P_p_Sigma"], nc) if lossless \
            else core.lumped_gain_loss(P, case["P_p_Sigma"], nc)
        ax_g.plot(P[::3], core.db(np.exp(u_lumped[::3])), "o", markersize=3.5, markerfacecolor="none",
                  markeredgewidth=0.8, color=COLORS["neutral"],
                  label="Lumped, eq. (11)" if lossless else "Mean profile, eq. (24)")
    ax_g.plot(P, core.db(sweep["G0"]/(1.0 + P/P_half)), color=COLORS["warm_accent"],
              linestyle=DASHED, linewidth=LINEWIDTH["reference"], label=rational)
    log_x(ax_g)
    ax_g.set_ylim(bottom=max(-5.0, np.min(core.db(sweep["G"])) - 2.0))
    ax_g.set_xlabel(r"Signal input, $P_{\rm s,in}$ (W)")
    ax_g.set_ylabel(r"Gain, $G$ (dB)")

    usable = sweep["chi"] < 0.9
    W_half = 0.5*sweep["G0"]*P_half
    ax_w.axvspan(0.0, 0.5, color=COLORS["highlight"], alpha=HIGHLIGHT_ALPHA, linewidth=0,
                 label="_nolegend_", zorder=0)
    ax_w.plot(sweep["chi"][usable], 1e3*sweep["W_s"][usable], color=COLORS["primary"],
              linewidth=LINEWIDTH["primary"], label="z-resolved model")
    ax_w.plot([0.0, 0.9], [0.0, 1e3*W_half/0.5*0.9], color=COLORS["warm_accent"], linestyle=DASHED,
              linewidth=LINEWIDTH["reference"], label=rational)
    ax_w.set_xlim(0.0, 0.9)
    ax_w.set_ylim(bottom=0.0)
    ax_w.set_xlabel(r"Gain reduction, $\chi = 1 - G/G_0$")
    ax_w.set_ylabel(r"Signal output, $P_{\rm s,out}$ (mW)")
    label_panels([ax_g, ax_w])
    lines = case_lines(case, prm) + [
        rf"$G_0$ = {core.db(sweep['G0']):.3f} dB, $P_{{\rm s,out}}^{{1/2}}$ = {W_half*1e3:.4g} mW",
        rf"$P_{{\rm s,sat}}^{{1/2}}$ = {P_half*1e6:.4g} µW, $P_{{\rm s,sat}}^{{\rm slope}}$ = {P_slope*1e6:.4g} µW",
        rf"Peak fit error {err_peak:+.3f} dB at {-10*np.log10(1 - chi_peak):.2f} dB; shaded: $\chi \leq 1/2$"]
    add_notes(ax_g, notes_ax, lines, side="bottom", ncol=1,
              handles_labels=shared_handles([ax_g, ax_w]))
    return fig


def figure_gain_vs_pump(case, prm):
    """Small-signal gain and residual pump fraction against launched pump power."""
    ase = case_ase(case, prm)
    nc = core.note_constants(prm)
    pumps = np.geomspace(max(1.2*nc["P_p_th"], 2e-3), 1.0, 41)
    P_fwd, P_bwd = case_pumps(case, pumps)
    sol = core.solve_z(prm, 0.0, P_fwd, P_bwd, ase=ase)
    fig, (ax_g, ax_r), notes_ax = create_panels(2, **PANELS)
    ax_g.plot(1e3*pumps, core.db(sol["G"][0]), color=COLORS["primary"],
              linewidth=LINEWIDTH["primary"], label="z-resolved model")
    ax_r.plot(1e3*pumps, sol["P_p_out"]/pumps, color=COLORS["primary"],
              linewidth=LINEWIDTH["primary"], label="z-resolved model")
    if is_ideal_two_level(prm, ase) and nc["ell_p"] == 0 and nc["ell_s"] == 0:
        ss = core.small_signal(pumps[::3], nc)
        marker = dict(markersize=3.5, markerfacecolor="none", markeredgewidth=0.8,
                      color=COLORS["neutral"], label="Lumped, eq. (9)")
        ax_g.plot(1e3*pumps[::3], core.db(ss["G0"]), "o", **marker)
        ax_r.plot(1e3*pumps[::3], ss["P_p_out_0"]/pumps[::3], "o", **marker)
        ax_g.axhline(core.db(np.exp(nc["lnG_inf"])), color=COLORS["annotation"], linestyle=DASHED,
                     linewidth=LINEWIDTH["reference"], label=r"Bleaching limit, $\mathcal{G}_\infty$")
    for ax in (ax_g, ax_r):
        log_x(ax)
        ax.set_xlabel(r"Launched pump, $P_{\rm p,\Sigma}$ (mW)")
    ax_g.set_ylabel(r"Small-signal gain, $G_0$ (dB)")
    ax_r.set_ylabel(r"Residual pump, $P_{\rm p,out}/P_{\rm p,\Sigma}$")
    ax_r.set_ylim(0.0, 1.0)
    label_panels([ax_g, ax_r])
    lines = case_lines(case, prm)[:2] + [
        f"Forward share {case['forward_share']:g}, no signal",
        rf"Lumped threshold $P_{{\rm p,th}}$ = {nc['P_p_th']*1e3:.2f} mW"]
    add_notes(ax_g, notes_ax, lines, side="bottom", ncol=1,
              handles_labels=shared_handles([ax_g, ax_r]))
    return fig


def figure_pump_schemes(L=0.10):
    """In-band pumping of a quasi-two-level ion against 980 nm pumping through a third level
    with a finite lifetime tau_32 (co-pumped, small signal, no ASE, same waveguide)."""
    schemes = [("1480 nm, two-level", core.note_example_params(), COLORS["primary"], "-"),
               (r"980 nm, $\tau_{32} \to 0$", core.pump_980_params(0.0), COLORS["neutral"], DASHED),
               (r"980 nm, $\tau_{32}$ = 20 µs", core.pump_980_params(20e-6), COLORS["warm_accent"], "-"),
               (r"980 nm, $\tau_{32}$ = 200 µs", core.pump_980_params(200e-6), COLORS["purple_accent"], "-")]
    pumps = np.geomspace(3e-3, 1.0, 41)
    fig, (ax_g, ax_3), notes_ax = create_panels(2, **PANELS)
    for label, prm, color, style in schemes:
        prm["L"] = L
        sol = core.solve_z(prm, 0.0, pumps, 0.0)
        ax_g.plot(1e3*pumps, core.db(sol["G"][0]), color=color, linestyle=style,
                  linewidth=LINEWIDTH["primary"], label=label)
        if prm["pump_level"] == 3 and prm["tau_32"] > 0:
            ax_3.plot(1e3*pumps, sol["n3"][:, 0], color=color, linestyle=style,
                      linewidth=LINEWIDTH["primary"], label=label)
    for ax in (ax_g, ax_3):
        log_x(ax)
        ax.set_xlabel(r"Pump, $P_{\rm p}^{+}(0)$ (mW)")
    ax_g.set_ylabel(r"Small-signal gain, $G_0$ (dB)")
    ax_3.set_yscale("log")
    ax_3.set_ylim(1e-3, 1e-1)
    ax_3.yaxis.set_major_formatter(LogFormatterMathtext())
    ax_3.set_ylabel(r"Level-3 fraction at $z = 0$, $n_3$")
    label_panels([ax_g, ax_3])
    lines = [rf"$L$ = {L*100:g} cm, co-pumped, no signal",
             r"980 nm: $\sigma_{\rm pa} = 1.8 \times 10^{-25}$ m$^2$ (placeholder)",
             r"A finite $\tau_{32}$ holds ions in level 3"]
    add_notes(ax_g, notes_ax, lines, side="bottom", ncol=1,
              handles_labels=shared_handles([ax_g, ax_3]))
    return fig


def main():
    configure_plot_style()
    prm = case_params(CASE)
    for name, make in [("profiles", lambda: figure_profiles(CASE, prm)),
                       ("gain_vs_input", lambda: figure_gain_vs_input(CASE, prm)),
                       ("gain_vs_pump", lambda: figure_gain_vs_pump(CASE, prm)),
                       ("pump_schemes", figure_pump_schemes)]:
        start = time.perf_counter()
        export_figure(make(), OUT / f"run_amplifier_{name}")
        print(f"run_amplifier_{name}: {time.perf_counter() - start:.1f} s", flush=True)


if __name__ == "__main__":
    main()
