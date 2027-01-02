"""Rare-earth-doped waveguide amplifier: local populations, z-resolved steady state,
and the lumped reservoir of RATIONAL_GAIN_SATURATION.md.

Symbols follow that note. Every optical power carries its channel as the first
subscript, s for signal and p for pump (P_s_in, P_s_out, P_p_Sigma, P_p_out, ...).
Names follow the note: g is the local gain coefficient g_lambda(z) (1/m), u and u0 the
net log gains, lnG, lnG0 and lnG_inf the active log gains (calligraphic G, G_0 and G_inf),
and n1, n2, n3 the level fractions, with n_bar their length average. Fractions of the
isolated ions alone carry the suffix _s (n1_s, n2_s, n3_s), as N_{1,s} in the note.
SI units throughout (W, m, s, m^2, m^-3).

Sections
  1. Parameters and unit helpers
  2. Spectroscopy helpers (McCumber, Fuchtbauer-Ladenburg)
  3. Local steady-state populations (two- and three-level ions, ion pairs and m-ion clusters,
     upconversion)
  4. Channel tables and the z-resolved steady state (SciPy solve_ivp and solve_bvp)
  5. Lumped two-level reservoir of the note (exact closure, eqs. (5)-(24))
  6. Reservoir dynamics (eq. (8) in time)

Everything is a plain function acting on dicts and numpy arrays, so any piece can be
edited or replaced on its own. Arrays of a z-resolved solution are ordered
(channel, batch, z). A batch is a set of independent operating points, for example a
sweep of input power, returned together by one call.
"""
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq, least_squares, minimize_scalar

h = 6.62607015e-34        # Planck constant (J s)
c = 299792458.0           # speed of light in vacuum (m/s)
k_B = 1.380649e-23        # Boltzmann constant (J/K)


# ----------------------------------------------------------------------------------------
# 1. Parameters and unit helpers
# ----------------------------------------------------------------------------------------

def note_example_params():
    """Section 8 example of the note: 1480 nm in-band pump, 1550 nm signal.

    Keys
      lambda_p, lambda_s    vacuum wavelengths (m)
      L                     doped length (m)
      N0                    peak ion concentration (m^-3)
      A_N                   effective doping area (m^2); N0*A_N ions per metre
      tau_2                 upper-level lifetime (s)
      Gamma_p, Gamma_s      modal overlaps with the dopant profile
      sigma_pa, sigma_pe    pump absorption and emission cross sections (m^2)
      sigma_sa, sigma_se    signal absorption and emission cross sections (m^2)
      alpha_p, alpha_s      passive power loss coefficients (1/m)
      pump_level            2: the pump acts on levels 1 and 2 (in-band, quasi-two-level)
                            3: the pump acts on levels 1 and 3, and level 3 relaxes to 2
      tau_32                level-3 lifetime (s); 0 means instantaneous relaxation
      C_up                  homogeneous cooperative upconversion coefficient (m^3/s)
      sigma_p_esa           pump excited-state absorption cross section (m^2)
      esa_level             level the pump ESA starts from (2 or 3)
      n_pairs               fraction of all ions in pairs: at most one ion of a pair is excited,
                            and a photon absorbed by its partner is lost (pair-induced quenching)
      n_cluster             fraction of all ions in clusters of m_cluster ions, with the same
                            rule: every ground-state ion absorbs, at most one ion is excited
      m_cluster             ions per cluster; np.inf makes the clustered ions optically inactive
                            absorbers that are never excited

    A high-index-contrast correction of the modal gain (group index over material index)
    belongs inside Gamma_j, so that the same factor enters the rates and the propagation.
    """
    return dict(lambda_p=1480e-9, lambda_s=1550e-9, L=0.36, N0=3.25e26, A_N=3.0e-12,
                tau_2=3.0e-3, Gamma_p=0.28, Gamma_s=0.28,
                sigma_pa=3.60e-25, sigma_pe=1.14e-25, sigma_sa=4.78e-25, sigma_se=6.79e-25,
                alpha_p=0.0, alpha_s=0.0, pump_level=2, tau_32=0.0, C_up=0.0,
                sigma_p_esa=0.0, esa_level=2, n_pairs=0.0, n_cluster=0.0, m_cluster=np.inf)


def pump_980_params(tau_32=20e-6):
    """The same waveguide pumped at 980 nm through the 4I11/2 level.

    The 980 nm absorption cross section and tau_32 are placeholders; replace them with
    measured values for the host. Gamma_p is usually larger at 980 nm than at 1480 nm.
    """
    prm = note_example_params()
    prm.update(lambda_p=980e-9, sigma_pa=1.8e-25, sigma_pe=0.0, pump_level=3, tau_32=tau_32)
    return prm


def dbm_to_w(p_dbm):
    return 1e-3*10.0**(np.asarray(p_dbm, float)/10.0)


def w_to_dbm(p_w):
    return 10.0*np.log10(np.asarray(p_w, float)/1e-3)


def db(x):
    """Power ratio in dB."""
    return 10.0*np.log10(x)


def db_per_m_to_alpha(loss_db_per_m):
    """Passive loss in dB/m to a power attenuation coefficient in 1/m."""
    return np.asarray(loss_db_per_m, float)*np.log(10.0)/10.0


def F(x):
    """F(xi) = (e^xi - 1)/xi of the note (Section 7.3), with F(0) = 1."""
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-6
    safe = np.where(small, 1.0, x)
    return np.where(small, 1.0 + x/2.0 + x*x/6.0, np.expm1(safe)/safe)


def F_prime(x):
    """dF/dxi = (e^xi - F(xi))/xi, with F'(0) = 1/2."""
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-4
    safe = np.where(small, 1.0, x)
    return np.where(small, 0.5 + x/3.0 + x*x/8.0, (np.exp(safe) - F(safe))/safe)


# ----------------------------------------------------------------------------------------
# 2. Spectroscopy helpers
# ----------------------------------------------------------------------------------------

def mccumber_absorption(wavelength, sigma_e, wavelength_0, T=293.15):
    """McCumber relation: sigma_a = sigma_e exp[(h c/lambda - h c/lambda_0)/(k_B T)]."""
    lam = np.asarray(wavelength, float)
    return np.asarray(sigma_e, float)*np.exp((h*c/lam - h*c/wavelength_0)/(k_B*T))


def mccumber_emission(wavelength, sigma_a, wavelength_0, T=293.15):
    """McCumber relation: sigma_e = sigma_a exp[(h c/lambda_0 - h c/lambda)/(k_B T)]."""
    lam = np.asarray(wavelength, float)
    return np.asarray(sigma_a, float)*np.exp((h*c/wavelength_0 - h*c/lam)/(k_B*T))


def fuchtbauer_ladenburg(wavelength, spectrum, tau_rad, n, spectrum_kind="power_per_wavelength"):
    """Emission cross section from a measured spontaneous-emission spectrum.

    Normalises with 1/tau_rad = 8 pi n^2 c integral sigma_e(lambda)/lambda^4 dlambda.
    spectrum_kind states what the measured trace is proportional to:
      'power_per_wavelength'    optical power per unit wavelength (an OSA trace): sigma_e ~ lambda^5 S
      'photons_per_wavelength'  photon rate per unit wavelength: sigma_e ~ lambda^4 S
      'sigma_e'                 already proportional to sigma_e (the ErbiumGain1D.ipynb convention)
    """
    lam = np.asarray(wavelength, float)
    s = np.asarray(spectrum, float)
    shape = {"power_per_wavelength": lam**5*s, "photons_per_wavelength": lam**4*s,
             "sigma_e": s}[spectrum_kind]
    return shape/(8.0*np.pi*n**2*c*tau_rad*np.trapezoid(shape/lam**4, lam))


# ----------------------------------------------------------------------------------------
# 3. Local steady-state populations
# ----------------------------------------------------------------------------------------

def photon_flux(P, Gamma, nu, A_N):
    """Dopant-averaged photon flux density phi_j = Gamma_j P_j/(h nu_j A_N) (note Section 1.3)."""
    return Gamma*P/(h*nu*A_N)


def single_ion_fractions(W12, W21, W13, W31, prm):
    """Steady state of isolated ions with levels 1 (ground), 2 (metastable) and 3 (pump level).

    W12, W21  upward and downward rates between 1 and 2 per ion (1/s); W21 includes 1/tau_2
    W13, W31  pump absorption 1 -> 3 and stimulated emission 3 -> 1 (three-level pumping)
    Level 3 relaxes to 2 with lifetime tau_32. Upconversion takes two ions in level 2,
    returns one to level 1 and lifts the other, which relaxes back through level 3.

        dn3/dt = W13 n1_s - (W31 + 1/tau_32) n3_s + C n2_s^2
        dn2/dt = W12 n1_s - W21 n2_s + n3_s/tau_32 - 2 C n2_s^2,     C = C_up N0
        n1_s + n2_s + n3_s = 1

    With tau_32 = 0 this is the quasi-two-level ion of the note, where upconversion removes
    one excitation per event. Returns (n1_s, n2_s, n3_s).
    """
    t32 = prm["tau_32"]
    C = prm["C_up"]*prm["N0"]
    beta = 1.0/(1.0 + W31*t32)              # share of level-3 ions that relax into level 2
    V = 1.0 + beta*W13*t32
    U = W12 + beta*W13                      # effective excitation rate into level 2
    a = C*(V*(2.0 - beta) + beta*U*t32)
    b = V*W21 + U
    n2_s = 2.0*U/(b + np.sqrt(b*b + 4.0*a*U))  # root of a n2_s^2 + b n2_s - U = 0, stable for a -> 0
    n1_s = (1.0 - n2_s - beta*C*t32*n2_s*n2_s)/V
    n3_s = 1.0 - n1_s - n2_s
    return n1_s, n2_s, n3_s


def quenched_excited_fraction(R_a, W21, m):
    """Excited fraction per ion in pairs (m = 2) or m-ion clusters, which hold at most one
    excitation: a cluster without one is excited at m R_a (any of its m ions absorbs) and
    relaxes at W21, while a photon absorbed by a cluster that already holds one is lost.
    The excited clusters are m R_a/(m R_a + W21) of all, so each ion is excited with
    probability R_a/(m R_a + W21); m = inf gives 0 (optically inactive clusters).
    R_a is the absorption rate per ion of note eq. (27), and W21 = R_e + Gamma_21."""
    R_a = np.asarray(R_a, float)
    if np.isinf(m):
        return np.zeros_like(R_a)
    return R_a/(m*R_a + W21)


def level_fractions(W12, W21, W13, W31, prm):
    """Level fractions n1, n2, n3 averaged over isolated, paired and clustered ions.

    Isolated ions (fraction 1 - n_pairs - n_cluster) follow single_ion_fractions. Ions in pairs
    (fraction n_pairs) and in clusters of m_cluster ions (fraction n_cluster) hold at most one
    excitation per pair or cluster (quenched_excited_fraction); all their other ions stay in
    level 1 and absorb. Pumping into level 3 of a paired or clustered ion relaxes to level 2
    at once.
    """
    n1_s, n2_s, n3_s = single_ion_fractions(W12, W21, W13, W31, prm)
    n_pairs, n_cluster = prm["n_pairs"], prm["n_cluster"]
    n_single = 1.0 - n_pairs - n_cluster
    R_a = W12 + W13                         # absorption rate per ion, R_a of note eq. (27)
    x_pair = quenched_excited_fraction(R_a, W21, 2.0)
    x_cluster = quenched_excited_fraction(R_a, W21, prm["m_cluster"])
    n1 = n_single*n1_s + n_pairs*(1.0 - x_pair) + n_cluster*(1.0 - x_cluster)
    n2 = n_single*n2_s + n_pairs*x_pair + n_cluster*x_cluster
    n3 = n_single*n3_s
    return n1, n2, n3


def quenched_residual_loss(sigma_a, sigma_e, Gamma, N0, n_q, m):
    """Unbleachable loss (1/m) that ions in pairs (m = 2) or m-ion clusters, a fraction n_q of
    all ions, keep under one strong field of cross sections sigma_a, sigma_e:
    Gamma n_q N0 (m - 1) sigma_a^2/(m sigma_a + sigma_e). Isolated ions bleach to
    transparency. m = inf gives Gamma n_q N0 sigma_a, the passive loss of inactive clusters."""
    m = np.asarray(m, float)
    finite = np.where(np.isinf(m), 1.0, m)
    loss = Gamma*n_q*N0*(finite - 1.0)*sigma_a**2/(finite*sigma_a + sigma_e)
    return np.where(np.isinf(m), Gamma*n_q*N0*sigma_a, loss)


# ----------------------------------------------------------------------------------------
# 4. Channel tables and the z-resolved steady state
# ----------------------------------------------------------------------------------------

def signal_channels(prm):
    """One signal channel taken from prm. Return a longer table for WDM channels or comb lines."""
    return dict(lambda_=np.array([prm["lambda_s"]]), sigma_a=np.array([prm["sigma_sa"]]),
                sigma_e=np.array([prm["sigma_se"]]), Gamma=np.array([prm["Gamma_s"]]),
                alpha=np.array([prm["alpha_s"]]))


def lumped_ase_band(prm, width=40e-9, n_bins=1, modes=2):
    """ASE as n_bins slices of one band centred on the signal, with the signal's cross
    sections and overlap (the single ASE band of ErbiumGain1D.ipynb). modes = 2 counts both
    polarizations. Use ase_from_spectrum for a spectrally resolved ASE."""
    centers = prm["lambda_s"] + width*((np.arange(n_bins) + 0.5)/n_bins - 0.5)
    return dict(lambda_=centers, dlambda=np.full(n_bins, width/n_bins),
                sigma_a=np.full(n_bins, prm["sigma_sa"]), sigma_e=np.full(n_bins, prm["sigma_se"]),
                Gamma=np.full(n_bins, prm["Gamma_s"]), alpha=np.full(n_bins, prm["alpha_s"]),
                modes=modes)


def ase_from_spectrum(wavelength, sigma_a, sigma_e, Gamma, alpha=0.0, modes=2):
    """ASE bins on a wavelength grid with their own cross sections (bin width from the grid)."""
    lam = np.asarray(wavelength, float)
    n = lam.size
    full = lambda v: np.broadcast_to(np.asarray(v, float), (n,)).copy()
    return dict(lambda_=lam, dlambda=np.abs(np.gradient(lam)), sigma_a=full(sigma_a),
                sigma_e=full(sigma_e), Gamma=full(Gamma), alpha=full(alpha), modes=modes)


def make_channels(prm, signals=None, ase=None):
    """Forward and backward channel tables for the rate and propagation equations.

    Forward: pump (+), signal(s), ASE (+). Backward: pump (-), ASE (-).
    Returns (table_forward, table_backward, n_signal, n_ase). Each table holds per-channel
    arrays: nu, Gamma, sigma_a, sigma_e, alpha, is_pump, src (ASE source prefactor
    modes h nu dnu), flux_per_W, rate coefficients Wcoef (rows W12, W21, W13, W31), upper
    (level the channel emits from) and esa (pump ESA cross section).
    """
    sig = signal_channels(prm) if signals is None else signals
    pump3 = prm["pump_level"] == 3

    def block(lam, sa, se, gam, alpha, is_pump, dlam=None, modes=0):
        lam = np.atleast_1d(np.asarray(lam, float))
        n = lam.size
        full = lambda v: np.broadcast_to(np.asarray(v, float), (n,)).copy()
        nu = c/lam
        src = np.zeros(n) if dlam is None else modes*h*nu*c*full(dlam)/lam**2
        return dict(nu=nu, Gamma=full(gam), sigma_a=full(sa), sigma_e=full(se), alpha=full(alpha),
                    is_pump=np.full(n, is_pump), src=src)

    pump = block(prm["lambda_p"], prm["sigma_pa"], prm["sigma_pe"], prm["Gamma_p"],
                 prm["alpha_p"], True)
    signal = block(sig["lambda_"], sig["sigma_a"], sig["sigma_e"], sig["Gamma"], sig["alpha"], False)
    forward, backward = [pump, signal], [pump]
    n_ase = 0
    if ase is not None:
        band = block(ase["lambda_"], ase["sigma_a"], ase["sigma_e"], ase["Gamma"], ase["alpha"],
                     False, ase["dlambda"], ase["modes"])
        forward.append(band)
        backward.append(band)
        n_ase = band["nu"].size

    def finish(parts):
        t = {key: np.concatenate([p[key] for p in parts]) for key in parts[0]}
        three = t["is_pump"] & pump3
        t["flux_per_W"] = t["Gamma"]/(h*t["nu"]*prm["A_N"])
        t["Wcoef"] = np.stack([np.where(three, 0.0, t["sigma_a"]),     # W12
                               np.where(three, 0.0, t["sigma_e"]),     # W21
                               np.where(three, t["sigma_a"], 0.0),     # W13
                               np.where(three, t["sigma_e"], 0.0)])    # W31
        t["upper"] = np.where(three, 3, 2)
        t["esa"] = np.where(t["is_pump"], prm["sigma_p_esa"], 0.0)
        return t

    return finish(forward), finish(backward), signal["nu"].size, n_ase


def local_fractions(P_fwd, P_bwd, ch_fwd, ch_bwd, prm):
    """Level fractions at a set of points. P_fwd: (n_fwd, M), P_bwd: (n_bwd, M) powers;
    M counts z nodes, batch members or both. Returns n1, n2, n3, each of shape (M,)."""
    W = (ch_fwd["Wcoef"] @ (ch_fwd["flux_per_W"][:, None]*P_fwd)
         + ch_bwd["Wcoef"] @ (ch_bwd["flux_per_W"][:, None]*P_bwd))
    return level_fractions(W[0], W[1] + 1.0/prm["tau_2"], W[2], W[3], prm)


def net_gain(n1, n2, n3, ch, prm):
    """Net coefficient k = g - alpha (1/m), ASE source (W/m) and active gain g (1/m)
    for every channel of table ch.

        g = Gamma N0 (sigma_e n_upper - sigma_a n1) - Gamma N0 sigma_esa n_esa

    The first term is the note's g_lambda(z), eq. (4). n_upper is n2, or n3 for a three-level pump.
    ESA is a pure pump loss: the excited ion relaxes back to the level it started from.
    """
    GN = (ch["Gamma"]*prm["N0"])[:, None]
    n_upper = np.where(ch["upper"][:, None] == 3, n3, n2)
    n_esa = n3 if prm["esa_level"] == 3 else n2
    g = GN*(ch["sigma_e"][:, None]*n_upper - ch["sigma_a"][:, None]*n1) \
        - GN*ch["esa"][:, None]*n_esa
    source = (ch["src"]*ch["Gamma"]*prm["N0"]*ch["sigma_e"])[:, None]*n2
    return g - ch["alpha"][:, None], source, g


def z_derivatives(P_fwd, P_bwd, ch_fwd, ch_bwd, prm):
    """dP+/dz = k P+ + s and dP-/dz = -(k P- + s) for every channel: eq. (4) of the note
    with passive loss and the ASE source. Arrays are (channel, M)."""
    n1, n2, n3 = local_fractions(P_fwd, P_bwd, ch_fwd, ch_bwd, prm)
    k_fwd, s_fwd, _ = net_gain(n1, n2, n3, ch_fwd, prm)
    k_bwd, s_bwd, _ = net_gain(n1, n2, n3, ch_bwd, prm)
    return k_fwd*P_fwd + s_fwd, -(k_bwd*P_bwd + s_bwd)


def state_scale(ch):
    """Scale p0 of the state y = asinh(P/p0) the solvers integrate, per channel.

    For P >> p0, y = ln(2 P/p0): pump and signal (p0 = 1e-30 W) are integrated as log
    powers, which keeps 50 dB of gain easy for the solvers. ASE channels start at zero
    power, so their p0 is the spontaneous-emission scale modes h nu dnu of the channel.
    """
    return np.where(ch["src"] > 0, ch["src"], 1e-30)


def _dy_dz(y, n_fwd, p0_fwd, p0_bwd, ch_fwd, ch_bwd, prm):
    """dy/dz for the stacked state y = asinh(P/p0), shape (n_fwd + n_bwd, M)."""
    P_fwd = p0_fwd[:, None]*np.sinh(y[:n_fwd])
    P_bwd = p0_bwd[:, None]*np.sinh(y[n_fwd:])
    d_fwd, d_bwd = z_derivatives(P_fwd, P_bwd, ch_fwd, ch_bwd, prm)
    return np.vstack([d_fwd/np.hypot(P_fwd, p0_fwd[:, None]),
                      d_bwd/np.hypot(P_bwd, p0_bwd[:, None])])


def _integrate_one_direction(prm, ch_fwd, ch_bwd, p0, start, other_of_z, forward, rtol):
    """solve_ivp across the section for the channels of one direction, all batch members in
    one call, with the other direction supplied by other_of_z(z) -> (n_other, B).
    forward=True integrates the forward channels from z = 0, otherwise the backward
    channels from z = L. start: (n_dir, B) launch powers. Returns the dense solution."""
    n, B = start.shape

    def rhs(z, y_flat):
        P = p0[:, None]*np.sinh(y_flat.reshape(n, B))
        other = other_of_z(z)
        d_fwd, d_bwd = z_derivatives(P, other, ch_fwd, ch_bwd, prm) if forward \
            else z_derivatives(other, P, ch_fwd, ch_bwd, prm)
        d = d_fwd if forward else d_bwd
        return (d/np.hypot(P, p0[:, None])).ravel()

    span = (0.0, prm["L"]) if forward else (prm["L"], 0.0)
    y0 = np.arcsinh(start/p0[:, None]).ravel()
    return solve_ivp(rhs, span, y0, method="DOP853", rtol=rtol, atol=rtol, dense_output=True)


def solve_z(prm, P_s_in, P_p_fwd=0.0, P_p_bwd=0.0, *, signals=None, ase=None, n_z=401,
            rtol=1e-10, bvp_tol=1e-8, max_nodes=20000, continuation=True):
    """Distributed steady state of the doped section with SciPy.

    P_s_in    signal input power at z = 0 (W): shape (B,) for one signal channel, or
              (n_signal, B) for several
    P_p_fwd   forward pump launched at z = 0, P_p^+(0) (W), scalar or (B,)
    P_p_bwd   backward pump launched at z = L, P_p^-(L) (W), scalar or (B,)
    signals   optional signal table (see signal_channels); ase optional ASE table
    n_z       points of the uniform output grid
    continuation  start each solve_bvp call from the previous batch member's solution

    When every input is launched at z = 0 (no backward pump, no ASE), one solve_ivp call
    integrates all batch members at once. Otherwise each batch member is a two-point
    boundary-value problem for solve_bvp, started from two solve_ivp passes (forward with
    the backward channels frozen at their launch values, then backward). A zero signal
    input is replaced by a 1e-20 W probe, so u_s is then the small-signal log gain.
    Returns a dict; arrays are (channel, batch, z) or (batch, z), and G, u_s, P_s_out are
    (n_signal, batch). Local gain coefficients are g_fwd, g_bwd, g_p and g_s (1/m); level
    fractions n1, n2, n3 and their length average n_bar.
    """
    ch_fwd, ch_bwd, n_sig, n_ase = make_channels(prm, signals, ase)
    P_s_in = np.asarray(P_s_in, float).reshape(n_sig, -1)
    P_p_fwd = np.asarray(P_p_fwd, float).reshape(-1)
    P_p_bwd = np.asarray(P_p_bwd, float).reshape(-1)
    B = max(P_s_in.shape[1], P_p_fwd.size, P_p_bwd.size)
    P_s_in = np.broadcast_to(P_s_in, (n_sig, B))
    P_p_fwd = np.broadcast_to(P_p_fwd, (B,))
    P_p_bwd = np.broadcast_to(P_p_bwd, (B,))

    p0_fwd, p0_bwd = state_scale(ch_fwd), state_scale(ch_bwd)
    n_fwd, n_bwd = p0_fwd.size, p0_bwd.size
    start_fwd = np.vstack([P_p_fwd[None, :], np.maximum(P_s_in, 1e-20), np.zeros((n_ase, B))])
    end_bwd = np.vstack([P_p_bwd[None, :], np.zeros((n_ase, B))])
    z = np.linspace(0.0, prm["L"], n_z)
    y_at = lambda sol, zz, n: sol.sol(zz).reshape(n, B, -1)

    # Forward channels with the backward ones frozen at their launch values.
    fwd = _integrate_one_direction(prm, ch_fwd, ch_bwd, p0_fwd, start_fwd, lambda zz: end_bwd,
                                   True, rtol)
    P_fwd = p0_fwd[:, None, None]*np.sinh(y_at(fwd, z, n_fwd))
    P_bwd = np.broadcast_to(end_bwd[:, :, None], (n_bwd, B, n_z)).copy()
    nodes = np.full(B, fwd.t.size)

    if n_ase > 0 or np.any(P_p_bwd > 0):
        # Backward channels against that forward profile: a first guess for solve_bvp.
        fwd_of_z = lambda zz: p0_fwd[:, None]*np.sinh(fwd.sol(zz).reshape(n_fwd, B))
        bwd = _integrate_one_direction(prm, ch_fwd, ch_bwd, p0_bwd, end_bwd, fwd_of_z, False, rtol)
        mesh0 = np.linspace(0.0, prm["L"], 41)
        guess0 = np.concatenate([y_at(fwd, mesh0, n_fwd), y_at(bwd, mesh0, n_bwd)])
        fun = lambda zz, y: _dy_dz(y, n_fwd, p0_fwd, p0_bwd, ch_fwd, ch_bwd, prm)
        previous = None
        for b in range(B):
            ya_set = np.arcsinh(start_fwd[:, b]/p0_fwd)
            yb_set = np.arcsinh(end_bwd[:, b]/p0_bwd)
            bc = lambda ya, yb: np.concatenate([ya[:n_fwd] - ya_set, yb[n_fwd:] - yb_set])
            res = None
            if continuation and previous is not None:
                res = solve_bvp(fun, bc, previous.x, previous.y, tol=bvp_tol, max_nodes=max_nodes)
            if res is None or not res.success:
                res = solve_bvp(fun, bc, mesh0, guess0[:, b, :], tol=bvp_tol, max_nodes=max_nodes)
            if not res.success:
                raise RuntimeError(f"solve_bvp failed for batch member {b}: {res.message}")
            y = res.sol(z)
            P_fwd[:, b] = p0_fwd[:, None]*np.sinh(y[:n_fwd])
            P_bwd[:, b] = p0_bwd[:, None]*np.sinh(y[n_fwd:])
            nodes[b] = res.x.size
            previous = res

    # Local quantities on the output grid, in one vectorised call.
    flat = lambda P: P.reshape(P.shape[0], -1)
    n1, n2, n3 = local_fractions(flat(P_fwd), flat(P_bwd), ch_fwd, ch_bwd, prm)
    _, _, g_fwd = net_gain(n1, n2, n3, ch_fwd, prm)
    _, _, g_bwd = net_gain(n1, n2, n3, ch_bwd, prm)
    shape = (B, n_z)
    P_s = P_fwd[1:1 + n_sig]
    u_s = np.log(P_s[:, :, -1]/P_s[:, :, 0])
    return dict(z=z, P_p_fwd=P_fwd[0], P_p_bwd=P_bwd[0], P_s=P_s,
                P_ase_fwd=P_fwd[1 + n_sig:], P_ase_bwd=P_bwd[1:],
                P_fwd_all=P_fwd, P_bwd_all=P_bwd,
                g_fwd=g_fwd.reshape(P_fwd.shape), g_bwd=g_bwd.reshape(P_bwd.shape),
                n1=n1.reshape(shape), n2=n2.reshape(shape), n3=n3.reshape(shape),
                n_bar=np.trapezoid(n2.reshape(shape), z, axis=-1)/prm["L"],
                g_p=g_fwd.reshape(P_fwd.shape)[0],
                g_s=g_fwd.reshape(P_fwd.shape)[1:1 + n_sig],
                u_s=u_s, G=np.exp(u_s), P_s_in=np.array(P_s_in), P_s_out=P_s[:, :, -1],
                P_p_Sigma=P_p_fwd + P_p_bwd, P_p_out=P_fwd[0, :, -1] + P_bwd[0, :, 0],
                channels=(ch_fwd, ch_bwd), nodes=nodes)


def ion_ledger_residual(sol, prm):
    """Steady-state ion balance of a z-resolved solution, in watts of signal photons.

    Sums, over the doped section, the net stimulated transitions of every channel
    (integral of g P/(h nu)) and the spontaneous decay N0 A_N n2/tau_2. For the ideal
    quasi-two-level ion (no upconversion, pairs, clusters or ESA, tau_32 = 0) the two
    cancel (note eq. (8) at steady state, and eq. (23) with passive loss), so the result
    measures the numerical error. With those processes switched on it is the power they
    dissipate.
    """
    ch_fwd, ch_bwd = sol["channels"]
    z = sol["z"]
    stimulated = (np.trapezoid(sol["g_fwd"]*sol["P_fwd_all"]/ch_fwd["nu"][:, None, None], z,
                               axis=-1).sum(axis=0)
                  + np.trapezoid(sol["g_bwd"]*sol["P_bwd_all"]/ch_bwd["nu"][:, None, None], z,
                                 axis=-1).sum(axis=0))/h
    decay = prm["N0"]*prm["A_N"]*np.trapezoid(sol["n2"], z, axis=-1)/prm["tau_2"]
    return (stimulated + decay)*h*c/prm["lambda_s"]


def input_sweep(prm, P_s_in, P_p_fwd=0.0, P_p_bwd=0.0, *, ase=None, **kwargs):
    """Gain against signal input power from solve_z, with the small-signal point solved in
    the same batch. P_s_in is a 1-D array (W, increasing); the pumps are scalars. Returns
    P_s_in, the net log gain u = ln G and G, u0 and G0, d = u0 - u = ln(G0/G),
    chi = 1 - G/G0, W_s = P_s,out (note eq. (2)) and P_p_out, for the single signal channel."""
    P = np.concatenate([[0.0], np.atleast_1d(np.asarray(P_s_in, float))])
    sol = solve_z(prm, P, P_p_fwd, P_p_bwd, ase=ase, **kwargs)
    u0, u = sol["u_s"][0, 0], sol["u_s"][0, 1:]
    return dict(P_s_in=P[1:], u=u, G=np.exp(u), u0=u0, G0=np.exp(u0), d=u0 - u,
                chi=-np.expm1(u - u0), W_s=sol["P_s_out"][0, 1:], P_p_out=sol["P_p_out"][1:])


def input_at_chi(sweep, X=0.5):
    """Input power at which the fractional gain reduction reaches chi = X (X = 1/2: half
    gain), from a sweep, by a cubic spline of ln P_s,in against the compression d."""
    from scipy.interpolate import CubicSpline
    d_target = -np.log1p(-X)
    d, lnP = sweep["d"], np.log(sweep["P_s_in"])
    rising = np.concatenate([[True], np.diff(d) > 0])
    d, lnP = d[rising], lnP[rising]
    if not d.min() < d_target < d.max():
        raise ValueError("The sweep does not bracket the requested compression")
    return float(np.exp(CubicSpline(d, lnP)(d_target)))


def psat_secant_sweep(sweep, X=0.5):
    """Endpoint-matched input saturation power from a sweep: P_s,sat^[X] = (1 - X)/X P_s,in(X)
    (eq. (15)); X = 1/2 gives P_s,sat^{1/2}."""
    return (1.0 - X)/X*input_at_chi(sweep, X)


def psat_slope_z(prm, P_p_fwd=0.0, P_p_bwd=0.0, *, P_eps, ase=None, **kwargs):
    """Initial-slope input saturation power of the z-resolved model. The compression at two
    small inputs, extrapolated (Richardson): P_s,sat^slope = 2 eps/(4 d(eps) - d(2 eps)).
    Choose P_eps about 1e-4 of the half-gain input power."""
    d1, d2 = input_sweep(prm, [P_eps, 2.0*P_eps], P_p_fwd, P_p_bwd, ase=ase, **kwargs)["d"]
    return 2.0*P_eps/(4.0*d1 - d2)


def peak_error_from_sweep(sweep, P_s_sat, X=0.5):
    """Largest |error| of the rational fit with P_s_sat on 0 <= chi <= X, from a sweep
    (eq. (19)), refined on a cubic spline of the error against chi.
    Returns (chi_peak, error_dB)."""
    from scipy.interpolate import CubicSpline
    chi = sweep["chi"]
    err = fit_error_db(chi, sweep["W_s"], sweep["G0"], P_s_sat)
    keep = (chi <= min(1.2*X, chi.max())) & np.concatenate([[True], np.diff(chi) > 0])
    spline = CubicSpline(chi[keep], err[keep])
    best = minimize_scalar(lambda x: -abs(spline(x)), bounds=(chi[keep].min(), X),
                           method="bounded", options=dict(xatol=1e-10))
    return best.x, float(spline(best.x))


def gain_db_at(sweep, P_s_in):
    """Gain (dB) of a sweep at other input powers inside its range, from a cubic spline of
    ln d against ln P_s,in (d = ln(G0/G) grows in proportion to P_s,in at small inputs)."""
    from scipy.interpolate import CubicSpline
    spline = CubicSpline(np.log(sweep["P_s_in"]), np.log(sweep["d"]))
    d = np.exp(spline(np.log(np.asarray(P_s_in, float))))
    return db(sweep["G0"]) - 10.0/np.log(10.0)*d


def rational_gain_db(P_s_in, G0_dB, P_s_sat):
    """The rational law (1) in dB: G0_dB - 10 log10(1 + P_s,in/P_s,sat)."""
    return G0_dB - 10.0*np.log10(1.0 + np.asarray(P_s_in, float)/P_s_sat)


def fit_rational_lsq(P_s_in, G_dB, G0_dB_guess, P_s_sat_guess):
    """Least-squares fit of the rational law (1) to gains in dB with G0 and P_s,sat both free,
    as one fits a measured gain sweep. Returns G0_dB, P_s_sat, the signed residual
    10 log10(G_fit/G) at each input (the note's Delta_dB) and its largest magnitude."""
    P, y = np.asarray(P_s_in, float), np.asarray(G_dB, float)
    res = least_squares(lambda x: rational_gain_db(P, x[0], np.exp(x[1])) - y,
                        [G0_dB_guess, np.log(P_s_sat_guess)], xtol=1e-12, ftol=1e-12, gtol=1e-12)
    return dict(G0_dB=float(res.x[0]), P_s_sat=float(np.exp(res.x[1])), residual_dB=res.fun,
                max_error_dB=float(np.max(np.abs(res.fun))))


# ----------------------------------------------------------------------------------------
# 5. Lumped two-level reservoir of the note
# ----------------------------------------------------------------------------------------

def note_constants(prm):
    """Optical depths and saturation scales of the ideal quasi-two-level reduction.

    a_lambda = L Gamma_lambda N0 sigma_lambda,a and b_lambda = L Gamma_lambda N0 Sigma_lambda
    for lambda = p, s, r = b_p/b_s, q = nu_s/nu_p, lnG_inf = a_p/r - a_s (calligraphic G_inf,
    eq. (5)), E_sat = h nu_s A_N/(Gamma_s Sigma_s) and P'_s,sat = E_sat/tau_2 (eq. (7)),
    ell_lambda = alpha_lambda L, and the lossless transparency
    threshold P_p,th. For pump_level 3 the pump emission is ignored, which is the
    tau_32 -> 0 limit of the three-level ion.
    """
    sigma_pe = prm["sigma_pe"] if prm["pump_level"] == 2 else 0.0
    Sigma_p = prm["sigma_pa"] + sigma_pe
    Sigma_s = prm["sigma_sa"] + prm["sigma_se"]
    depth = prm["L"]*prm["N0"]
    a_p, b_p = depth*prm["Gamma_p"]*prm["sigma_pa"], depth*prm["Gamma_p"]*Sigma_p
    a_s, b_s = depth*prm["Gamma_s"]*prm["sigma_sa"], depth*prm["Gamma_s"]*Sigma_s
    r = b_p/b_s
    q = prm["lambda_p"]/prm["lambda_s"]
    lnG_inf = a_p/r - a_s
    E_sat = h*c/prm["lambda_s"]*prm["A_N"]/(prm["Gamma_s"]*Sigma_s)
    P_s_sat_prime = E_sat/prm["tau_2"]
    return dict(a_p=a_p, b_p=b_p, a_s=a_s, b_s=b_s, r=r, q=q, lnG_inf=lnG_inf, E_sat=E_sat,
                P_s_sat_prime=P_s_sat_prime, ell_p=prm["alpha_p"]*prm["L"],
                ell_s=prm["alpha_s"]*prm["L"],
                P_p_th=P_s_sat_prime*a_s/(q*(-np.expm1(-r*lnG_inf))))


def supply(lnG, P_p_Sigma, nc):
    """Net pump supply minus spontaneous decay, S(lnG), in signal-photon watts (eq. (8)), with
    lnG the active log gain (calligraphic G in the note)."""
    return -nc["q"]*P_p_Sigma*np.expm1(nc["r"]*(lnG - nc["lnG_inf"])) \
        - nc["P_s_sat_prime"]*(lnG + nc["a_s"])


def lumped_gain(P_s_in, P_p_Sigma, nc):
    """Steady active log gain lnG from S(lnG) = P_s_in (e^lnG - 1) on (0, lnG_inf) (eqs. (8)-(9),
    lossless)."""
    P_s_in, P_p_Sigma = np.broadcast_arrays(np.asarray(P_s_in, float), np.asarray(P_p_Sigma, float))
    lnG = np.empty(P_s_in.shape)
    for idx in np.ndindex(P_s_in.shape):
        residual = lambda x: supply(x, P_p_Sigma[idx], nc) - P_s_in[idx]*np.expm1(x)
        if residual(0.0) <= 0.0:
            raise ValueError("Pump below the signal transparency threshold P_p,th")
        lnG[idx] = brentq(residual, 0.0, nc["lnG_inf"], xtol=1e-14, rtol=1e-14)
    return lnG


def small_signal(P_p_Sigma, nc):
    """Signal-free operating point and the scales built on it (eq. (9), Section 3.1):
    lnG0, G0, the residual pump P_p,out,0, A_p = q P_p,out,0, K_s,0 = A_p r + P'_s,sat and
    tau_rec = E_sat/K_s,0."""
    lnG0 = lumped_gain(0.0, P_p_Sigma, nc)
    P_p_out_0 = P_p_Sigma*np.exp(nc["r"]*(lnG0 - nc["lnG_inf"]))
    A_p = nc["q"]*P_p_out_0
    K_s0 = A_p*nc["r"] + nc["P_s_sat_prime"]
    return dict(lnG0=lnG0, G0=np.exp(lnG0), P_p_out_0=P_p_out_0, A_p=A_p, K_s0=K_s0,
                tau_rec=nc["E_sat"]/K_s0)


def extracted_power(chi, ss, nc):
    """H_s(chi) = P_s,in (G - 1), power handed to the signal by the ions (eq. (12))."""
    log1m = np.log1p(-np.asarray(chi, float))
    return -ss["A_p"]*np.expm1(nc["r"]*log1m) - nc["P_s_sat_prime"]*log1m


def output_power(chi, ss, nc):
    """W_s(chi) = P_s,out at fractional gain reduction chi = 1 - G/G0 (eq. (12))."""
    G = ss["G0"]*(1.0 - np.asarray(chi, float))
    return G/(G - 1.0)*extracted_power(chi, ss, nc)


def input_power(chi, ss, nc):
    """P_s,in that compresses the gain to G = G0 (1 - chi) (eq. (11))."""
    return output_power(chi, ss, nc)/(ss["G0"]*(1.0 - np.asarray(chi, float)))


def psat_slope(ss, nc):
    """Initial-slope input saturation power P_s,sat^slope = K_s,0/(G0 - 1) (eq. (16))."""
    return ss["K_s0"]/(ss["G0"] - 1.0)


def psat_secant(X, ss, nc):
    """Endpoint-matched input saturation power P_s,sat^[X] = W_s(X)/(G0 X) (eq. (15))."""
    return output_power(X, ss, nc)/(ss["G0"]*X)


def psat_half(ss, nc):
    """Half-gain input saturation power P_s,sat^{1/2} (eq. (17))."""
    return psat_secant(0.5, ss, nc)


def fit_error_db(chi, W_s, G0, P_s_sat):
    """Signed error 10 log10(G_fit/G) of the rational law at the same input power (eq. (19)).
    Model-free: works for any measured or simulated (chi, W_s) pairs."""
    return -10.0*np.log10(1.0 - np.asarray(chi, float) + np.asarray(W_s, float)/(G0*P_s_sat))


def peak_fit_error(X, ss, nc, P_s_sat=None):
    """Largest |error| of the rational fit on 0 <= chi <= X, as (chi_peak, error_dB).
    P_s_sat defaults to the secant value P_s,sat^[X]."""
    P_s_sat = psat_secant(X, ss, nc) if P_s_sat is None else P_s_sat
    err = lambda x: fit_error_db(x, output_power(x, ss, nc), ss["G0"], P_s_sat)
    best = minimize_scalar(lambda x: -abs(err(x)), bounds=(0.0, X), method="bounded",
                           options=dict(xatol=1e-12))
    return best.x, float(err(best.x))


def ratio_half_to_slope(r):
    """P_s,sat^{1/2}/P_s,sat^slope = 2 (1 - 2^-r)/r in the high-gain, pump-dominated limit
    (eq. (18)); 2 ln 2 for r -> 0."""
    r = np.asarray(r, float)
    safe = np.where(r < 1e-12, 1.0, r)
    return np.where(r < 1e-12, 2.0*np.log(2.0), -2.0*np.expm1(-safe*np.log(2.0))/safe)


def peak_error_limit(r, X=0.5):
    """Peak error of the secant fit on [0, X] in the high-gain, pump-dominated limit
    (Section 6.1), where W_s ~ 1 - (1 - chi)^r, or -ln(1 - chi) for r -> 0.
    Returns (error_dB, compression_dB) at the peak."""
    out_err, out_comp = [], []
    for ri in np.atleast_1d(np.asarray(r, float)):
        if abs(ri - 1.0) < 1e-12:
            out_err.append(0.0)
            out_comp.append(np.nan)
            continue
        if ri < 1e-12:
            W = lambda x: -np.log1p(-x)
            one_minus_peak = X/W(X)
        else:
            W = lambda x, ri=ri: -np.expm1(ri*np.log1p(-x))
            one_minus_peak = (ri*X/W(X))**(1.0/(1.0 - ri))
        chi_peak = 1.0 - one_minus_peak
        eps = chi_peak - W(chi_peak)*X/W(X)
        out_err.append(-10.0*np.log10(1.0 - eps))
        out_comp.append(-10.0*np.log10(one_minus_peak))
    return np.array(out_err), np.array(out_comp)


def supply_loss(u, P_p_Sigma, nc):
    """Mean-profile supply S_loss(u) with distributed passive loss (eq. (24)); u = ln G."""
    lnG_p = nc["r"]*(u + nc["ell_s"] - nc["lnG_inf"])
    return -nc["q"]*P_p_Sigma*lnG_p*F(lnG_p - nc["ell_p"]) \
        - nc["P_s_sat_prime"]*(u + nc["ell_s"] + nc["a_s"])


def input_power_loss(u, P_p_Sigma, nc):
    """P_s,in(u) = S_loss(u)/((u + ell_s) F(u)) of the mean-profile closure (eq. (24))."""
    return supply_loss(u, P_p_Sigma, nc)/((u + nc["ell_s"])*F(u))


def lumped_gain_loss(P_s_in, P_p_Sigma, nc):
    """Net log gain u = ln G of the mean-profile closure (eq. (24)) for given inputs."""
    P_s_in, P_p_Sigma = np.broadcast_arrays(np.asarray(P_s_in, float), np.asarray(P_p_Sigma, float))
    u = np.empty(P_s_in.shape)
    lo, hi = -nc["ell_s"] + 1e-12, nc["lnG_inf"] - nc["ell_s"]
    for idx in np.ndindex(P_s_in.shape):
        residual = lambda x: supply_loss(x, P_p_Sigma[idx], nc) - (x + nc["ell_s"])*F(x)*P_s_in[idx]
        u[idx] = brentq(residual, lo, hi, xtol=1e-14, rtol=1e-14)
    return u


def small_signal_loss(P_p_Sigma, nc):
    """Small-signal point of the mean-profile closure and its initial-slope scale:
    P_s,sat^slope = -S'_loss(u0)/((u0 + ell_s) F(u0)) (Section 7.3)."""
    u0 = lumped_gain_loss(0.0, P_p_Sigma, nc)
    lnG_p0 = nc["r"]*(u0 + nc["ell_s"] - nc["lnG_inf"])
    u_p0 = lnG_p0 - nc["ell_p"]
    minus_dS = nc["q"]*nc["r"]*P_p_Sigma*(F(u_p0) + lnG_p0*F_prime(u_p0)) + nc["P_s_sat_prime"]
    return dict(u0=u0, G0=np.exp(u0), P_p_out_0=P_p_Sigma*np.exp(u_p0),
                P_s_sat_slope=minus_dS/((u0 + nc["ell_s"])*F(u0)))


# ----------------------------------------------------------------------------------------
# 6. Reservoir dynamics
# ----------------------------------------------------------------------------------------

def reservoir_rate(lnG, P_s_in, P_p_Sigma, nc):
    """d lnG/dt of the lumped reservoir, E_sat d lnG/dt = S(lnG) - P_s,in (e^lnG - 1) (eq. (8))."""
    return (supply(lnG, P_p_Sigma, nc) - P_s_in*np.expm1(lnG))/nc["E_sat"]


def run_reservoir(t, P_s_in_of_t, P_p_Sigma_of_t, lnG_start, nc, rtol=1e-9, atol=1e-12):
    """Integrate eq. (8) for time-dependent inputs given as functions of t (s).
    Returns lnG(t) on the grid t."""
    sol = solve_ivp(lambda tt, y: [reservoir_rate(y[0], P_s_in_of_t(tt), P_p_Sigma_of_t(tt), nc)],
                    (t[0], t[-1]), [lnG_start], t_eval=t, method="LSODA", rtol=rtol, atol=atol)
    return sol.y[0]
