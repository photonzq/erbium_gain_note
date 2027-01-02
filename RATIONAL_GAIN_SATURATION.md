# When does an erbium-doped waveguide or fiber amplifier follow the rational gain law?

Consider a single-mode traveling-wave erbium-doped waveguide amplifier (EDWA) or erbium-doped fiber amplifier (EDFA) operated at a fixed incident pump power. Let $P_{\rm s,in} > 0$ be the continuous-wave signal power entering the doped section, $P_{\rm s,out}$ the signal power leaving it, $G(P_{\rm s,in}) = P_{\rm s,out}/P_{\rm s,in}$ the linear power gain, and $G_0 = \lim_{P_{\rm s,in}\to 0^+} G(P_{\rm s,in}) > 1$ the unsaturated (small-signal) gain. Experimental characterization and system-level models frequently summarize gain compression over a finite input-power range using a single **input saturation power** $P_{\rm s,sat} > 0$ in the empirical rational form

$$
G(P_{\rm s,in}) \simeq \frac{G_0}{1 + P_{\rm s,in}/P_{\rm s,sat}},
\qquad\text{or in dB,}\qquad
G_{\rm dB}(P_{\rm s,in}) \simeq G_{0,\rm dB} - 10\log_{10}\!\left(1 + \frac{P_{\rm s,in}}{P_{\rm s,sat}}\right).
\tag{1}
$$

At first glance, there is no reason an extended erbium amplifier should obey (1):

- **Local versus integrated saturation.** In a homogeneously broadened two-level medium held at a *fixed local pump rate*, it is the *local* per-unit-length power gain coefficient $g_{\rm s}(z) = g_{\rm s,0}/[1 + P_{\rm s}(z)/P_{\rm s,sat,loc}]$ (in $\mathrm{m^{-1}}$), not the end-to-end power ratio $G = P_{\rm s,out}/P_{\rm s,in}$, that is a rational function of power. Integrating $\mathrm d P_{\rm s}/\mathrm d z = g_{\rm s}(z)P_{\rm s}(z)$ along $z$ produces the implicit transcendental Rigrod law $\ln(G_0/G) = P_{\rm s,in}(G - 1)/P_{\rm s,sat,loc}$, rather than (1).
- **Dynamic longitudinal pump depletion.** In a real EDFA or EDWA, the pump rate is not fixed locally; instead, a fixed pump power is launched into one or both ends of the fiber or waveguide and attenuates along $z$. As an injected signal compresses the population inversion, the medium becomes *less* bleached for the pump, dynamically increasing pump absorption along the guide.

Why, then, does (1) often fit measured and simulated erbium gain curves accurately over several decibels of compression—and how is the fitted *input* parameter $P_{\rm s,sat}$ related to the underlying cross sections, modal overlaps, upper-state lifetime, and residual pump power?

To answer both questions cleanly, introduce the **fractional reduction in linear power gain**,

$$
\chi = 1 - \frac{G}{G_0}.
$$

Assuming exact equality in (1), multiply through by $1 + P_{\rm s,in}/P_{\rm s,sat} > 0$ and isolate the signal output power $P_{\rm s,out} = P_{\rm s,in}G$:

$$
\begin{aligned}
G\!\left(1 + \frac{P_{\rm s,in}}{P_{\rm s,sat}}\right) &= G_0,\\
G + \frac{P_{\rm s,in}G}{P_{\rm s,sat}} &= G_0,\\
P_{\rm s,in}G &= P_{\rm s,sat}(G_0 - G) = G_0 P_{\rm s,sat}\!\left(1 - \frac{G}{G_0}\right),\\
P_{\rm s,out} &= G_0 P_{\rm s,sat}\chi.
\end{aligned}
\tag{2}
$$

Every step is algebraically reversible for $P_{\rm s,in} > 0$ and $0 < \chi < 1$ (recovering $P_{\rm s,in} = P_{\rm s,out}/G = P_{\rm s,sat}\chi/(1 - \chi)$ and $G = G_0(1 - \chi) = G_0/(1 + P_{\rm s,in}/P_{\rm s,sat})$, with the continuous small-signal limit $P_{\rm s,in} \to 0^+ \Leftrightarrow \chi \to 0^+$). Equivalently, in terms of output power, (2) states that linear gain droops linearly with output power: $G = G_0[1 - P_{\rm s,out}/(G_0 P_{\rm s,sat})]$.

**The rational gain law (1) holds if and only if the signal output power $P_{\rm s,out}$ is a straight line through the origin when plotted against the fractional linear-gain reduction $\chi = 1 - G/G_0$.** The slope of that line divided by $G_0$ equals $P_{\rm s,sat}$. This equivalence provides a direct, model-free diagnostic for experimental sweeps or full numerical simulations, even when the internal pump and inversion profiles are unknown.

Below, we derive the exact $P_{\rm s,out}(\chi)$ curve from the coupled quasi-two-level erbium rate and propagation equations, retaining arbitrary longitudinal pump depletion and signal growth (following the reservoir reduction of Saleh *et al.* and Bononi & Rusch). Two main results explain when and why the rational law works:

1. **Dynamic pump depletion actually straightens the saturation curve toward (1).** Let $r$ denote the pump-to-signal ratio of modal total cross sections. When $r = 1$ and extra pump absorption dominates over changes in spontaneous decay, pump transmission and signal gain drop by the exact same fraction, and the **excess gain** $G - 1$ obeys a rational law at arbitrary compression; for $G \gg 1$, $G$ itself obeys (1). More broadly, for typical C-band erbium amplifiers where $0 < r < 1$, dynamic pump absorption bends the uniform-pump Rigrod curve *closer* to a straight line.
2. **Secant matching over a target compression interval yields a closed-form $P_{\rm s,sat}$ and a rigorous error formula.** Replacing $P_{\rm s,out}(\chi)$ by the straight chord joining $\chi = 0$ and a maximum compression $\chi = X$ produces an explicit saturation power $P_{\rm s,sat}^{[X]}$ and an exact error formula requiring no second steady-state solve. In the 1480 nm/1550 nm example of Section 8 ($r \simeq 0.41$), matching $P_{\rm s,sat}$ at half gain ($3.01\ \mathrm{dB}$ compression) keeps the gain error below **$0.113\ \mathrm{dB}$** across the entire $0\text{--}3.01\ \mathrm{dB}$ range—both in the lossless baseline and, for co-, counter-, and bidirectional pumping, in exact $z$-resolved solves with $10\ \mathrm{dB/m}$ distributed passive waveguide loss—whereas matching the initial small-signal slope underestimates the half-gain input power by $17\%$ and incurs **$0.43\ \mathrm{dB}$** error at half gain.

---

## Notation and symbol reference

Throughout the note, subscript $\lambda \in \{\mathrm p, \mathrm s\}$ labels the pump and signal channels, as in the local gain coefficient $g_\lambda(z,t)$ at wavelength $\lambda$ (in $\mathrm{m^{-1}}$); length-integrated log gains are written $\mathcal G$, $\mathcal G_{\rm p}$, $\mathcal G_\infty$ and $\mathcal G_0$ (in nepers). Superscripts $+$ and $-$ denote waves traveling in the $+z$ and $-z$ directions. Every optical power carries its channel as the first subscript, $\mathrm s$ for signal and $\mathrm p$ for pump: for example $P_{\rm s,in}$, $P_{\rm s,out}$, $P_{\rm s,sat}$, $P_{\rm p,\Sigma}$ and $P_{\rm p,out}$. The auxiliary power scales follow the same rule by origin: $A_{\rm p}$ is residual pump power expressed in signal-photon units, while $K_{\rm s,0}$, $H_{\rm s}(\chi)$ and $W_{\rm s}(\chi)$ are signal quantities.

### Populations, transverse profiles, and spatial averages

| Symbol | Units | Definition |
|---|---|---|
| $N_1(x,y,z,t)$, $N_2(x,y,z,t)$ | $\mathrm{m^{-3}}$ | Ground-manifold (${}^4I_{15/2}$) and upper-manifold (${}^4I_{13/2}$) $\mathrm{Er^{3+}}$ ion concentrations |
| $N(x,y) = N_1 + N_2 = N_0 w(x,y)$ | $\mathrm{m^{-3}}$ | Total $\mathrm{Er^{3+}}$ concentration profile, with peak density $N_0$ and shape $0 \le w(x,y) \le 1$ ($\max w = 1$) |
| $n_1(z,t) = 1 - n$, $n_2(z,t) \equiv n(z,t)$ | — | Cross-sectional ground and excited fractional populations ($n_1 + n_2 = 1$, $0 \le n \le 1$) |
| $n_{\rm pairs}$, $n_{\rm cluster}$, $m$ | — | Fractions of all ions in pairs and in clusters, and the number of ions per cluster (Section 10); $m \to \infty$ makes the clustered ions optically inactive |
| $N_{1,\rm s}$, $N_{2,\rm s}$; $N_{1,\rm p}$, $N_{2,\rm p}$; $N_{1,\rm c}$, $N_{2,\rm c}$ | $\mathrm{m^{-3}}$ | Isolated (single) ions in the ground and excited manifolds; pairs and clusters holding no and one excited ion (Section 10) |
| $N_0' = (1 - n_{\rm cluster})N_0$ | $\mathrm{m^{-3}}$ | Concentration of optically active ions when the clustered ions are inactive ($m \to \infty$); the excited fraction of the active ions is then $n_2/(1 - n_{\rm cluster})$ |
| $\bar n(t) = \dfrac{1}{L}\displaystyle\int_0^L n(z,t)\,\mathrm d z$ | — | Length-averaged excited-state fraction across the doped section ($0 \le \bar n \le 1$) |
| $\langle v\rangle = \dfrac{1}{L}\displaystyle\int_0^L v(z)\,\mathrm d z$ | units of $v$ | Longitudinal spatial average of any axial profile $v(z)$ (e.g., $\langle P_{\rm p}\rangle$, $\langle P_{\rm s}^+\rangle$ in Section 7) |
| $F(\xi) = \displaystyle\int_0^1 e^{\xi\zeta}\,\mathrm d\zeta = \dfrac{e^\xi - 1}{\xi}$ | — | Exponential spatial-average factor ($F(0) = 1$, $F'(\xi) = [e^\xi - F(\xi)]/\xi$, $F'(0) = 1/2$) |
| $\mathcal N_2(t) = N_0 A_N L\bar n(t)$ | — | Total number of excited $\mathrm{Er^{3+}}$ ions in the entire doped volume |

### Geometry, modal profiles, spectroscopy, and rates

| Symbol | Units | Definition |
|---|---|---|
| $L$, $z \in [0, L]$, $\zeta = z/L \in [0, 1]$ | $\mathrm{m}$, $\mathrm{m}$, — | Doped section length, axial coordinate, and normalized axial coordinate |
| $\psi_\lambda(x,y)$ | $\mathrm{m^{-2}}$ | Normalized transverse modal intensity profile of channel $\lambda$, $\iint \psi_\lambda(x,y)\,\mathrm d x\,\mathrm d y = 1$ |
| $A_N = \iint w(x,y)\,\mathrm d x\,\mathrm d y$ | $\mathrm{m^2}$ | Effective doping area ($N_0 A_N$ is the exact number of $\mathrm{Er^{3+}}$ ions per unit length) |
| $\Gamma_\lambda = \iint \psi_\lambda(x,y)\,w(x,y)\,\mathrm d x\,\mathrm d y$ | — | **Transverse modal overlap (confinement) factor** with the dopant profile ($0 \le \Gamma_\lambda \le 1$; times $n_{\rm g}/n_{\rm A}$ in high-index-contrast waveguides, Section 1.3) |
| $\nu_\lambda$; $\lambda_{\rm p}$, $\lambda_{\rm s}$; $q = \nu_{\rm s}/\nu_{\rm p} = \lambda_{\rm p}/\lambda_{\rm s}$ | $\mathrm{Hz}$; $\mathrm{m}$; — | Optical frequency of channel $\lambda$, vacuum wavelengths of pump and signal, and quantum-defect photon-energy ratio |
| $\sigma_{\lambda,\rm a}$, $\sigma_{\lambda,\rm e}$, $\Sigma_\lambda = \sigma_{\lambda,\rm a} + \sigma_{\lambda,\rm e}$ | $\mathrm{m^2}$ | Effective absorption cross section, stimulated-emission cross section, and their sum |
| $\phi_\lambda(z,t) = \Gamma_\lambda(P_\lambda^+ + P_\lambda^-)/(h\nu_\lambda A_N)$ | $\mathrm{m^{-2}\,s^{-1}}$ | Dopant-averaged photon flux density driving the cross-sectional population $n(z,t)$ |
| $\tau_2$, $\tau_{\rm rec} = E_{\rm sat}/K_{\rm s,0}$ | $\mathrm{s}$ | Intrinsic pump-off upper-state lifetime and pump-accelerated small-signal gain recovery time |
| $\Gamma_{21} = 1/\tau_2$ | $\mathrm{s^{-1}}$ | Spontaneous decay rate of the upper manifold (Section 10) |

### Local coefficients, optical depths, and gain/compression variables

| Symbol | Units | Definition |
|---|---|---|
| $g_\lambda(z,t) = \Gamma_\lambda N_0[\Sigma_\lambda n(z,t) - \sigma_{\lambda,\rm a}]$ | $\mathrm{m^{-1}}$ | **Local active ($\mathrm{Er^{3+}}$-only) modal power gain coefficient** (Eq. (4); $g_{\rm p} < 0$ is active pump absorption) |
| $\alpha_{{\rm Er},\lambda} = \Gamma_\lambda N_0\sigma_{\lambda,\rm a}$, $g_\lambda^* = \Gamma_\lambda N_0\sigma_{\lambda,\rm e}$ | $\mathrm{m^{-1}}$ | Giles unpumped active absorption coefficient and full-inversion active gain coefficient |
| $\alpha_\lambda$, $\ell_\lambda = \alpha_\lambda L$ | $\mathrm{m^{-1}}$, $\mathrm{Np}$ | **Passive** background power-attenuation coefficient and single-pass passive loss depth (Section 7) |
| $a_\lambda = L\Gamma_\lambda N_0\sigma_{\lambda,\rm a}$, $b_\lambda = L\Gamma_\lambda N_0\Sigma_\lambda$ | $\mathrm{Np}$ (—) | Single-pass active ground-state absorption depth and summed cross-section depth |
| $r = b_{\rm p}/b_{\rm s} = (\Gamma_{\rm p}\Sigma_{\rm p})/(\Gamma_{\rm s}\Sigma_{\rm s})$ | — | Ratio of pump log-transmission response to signal log-gain change |
| $\mathcal G(t)$, $\mathcal G_{\rm p}(t)$, $\mathcal G_\infty$ | $\mathrm{Np}$ (—) | Integrated **active** signal log gain $\int_0^L g_{\rm s}\,\mathrm d z$, pump log gain $\int_0^L g_{\rm p}\,\mathrm d z$, and pump-bleaching signal gain limit |
| $u(t) = \mathcal G - \ell_{\rm s}$, $u_{\rm p}(t) = \mathcal G_{\rm p} - \ell_{\rm p}$ | $\mathrm{Np}$ (—) | Integrated **net** terminal signal log gain and pump log transmission ($u = \mathcal G$, $u_{\rm p} = \mathcal G_{\rm p}$ when $\alpha_\lambda = 0$) |
| $G = e^u$, $G_0 = e^{u_0}$ | — | Terminal linear power gain $P_{\rm s,out}/P_{\rm s,in}$ and unsaturated small-signal gain ($\lim_{P_{\rm s,in}\to 0^+} G(P_{\rm s,in})$) |
| $d = \ln(G_0/G)$, $D = (10/\ln 10)d$ | $\mathrm{Np}$, $\mathrm{dB}$ | Logarithmic gain compression in nepers and in decibels |
| $\chi = 1 - G/G_0 = 1 - e^{-d}$, $X$ | — | Fractional reduction in linear power gain and target upper endpoint of $\chi$ |
| $\epsilon(\chi) = \chi - W_{\rm s}(\chi)/C$, $\Delta_{\rm dB}(\chi)$ | —, $\mathrm{dB}$ | Normalized chord deviation and signed rational-fit gain error $10\log_{10}[G_{\rm fit}(P_{\rm s,in})/G(P_{\rm s,in})]$ at fixed $P_{\rm s,in}$ |

### Optical powers and saturation scales

| Symbol | Units | Definition |
|---|---|---|
| $P_\lambda^+(z,t)$, $P_\lambda^-(z,t)$, $P_{\rm p}(z) = P_{\rm p}^+ + P_{\rm p}^-$ | $\mathrm{W}$ | Forward, backward, and total local optical powers ($P_{\rm s}^- = 0$) |
| $P_{\rm p,\Sigma} = P_{\rm p}^+(0) + P_{\rm p}^-(L)$, $P_{\rm p,th}$ | $\mathrm{W}$ | Total incident pump power launched into the doped section and transparency threshold pump power |
| $P_{\rm p,out}$, $P_{\rm p,out,0}$, $A_{\rm p} = q P_{\rm p,out,0}$ | $\mathrm{W}$ | Total exiting pump power, signal-free residual pump power, and signal-equivalent residual pump power |
| $P_{\rm s,in} \equiv P_{\rm s}^+(0)$, $P_{\rm s,out} \equiv W_{\rm s}(\chi) = P_{\rm s,in}G$ | $\mathrm{W}$ | Signal input power and total signal output power parameterized by $\chi$ |
| $H_{\rm s}(\chi) = P_{\rm s,in}(G - 1)$ | $\mathrm{W}$ | Net power extracted from the excited $\mathrm{Er^{3+}}$ ions by the signal (lossless baseline) |
| $E_{\rm sat} = h\nu_{\rm s} A_N/(\Gamma_{\rm s}\Sigma_{\rm s})$ | $\mathrm{J}$ | Intrinsic saturation energy (stored signal-equivalent energy per neper of gain) |
| $P'_{\rm s,sat} = E_{\rm sat}/\tau_2$ | $\mathrm{W}$ | **Intrinsic cross-sectional saturation power** of the signal mode (local material/waveguide scale) |
| $K_{\rm s,0} = A_{\rm p} r + P'_{\rm s,sat}$ | $\mathrm{W}$ | Small-signal restoring slope $-\mathcal S'(\mathcal G_0)$ (watts per neper of gain) |
| $P_{\rm s,sat}$, $P_{\rm s,sat}^{\rm slope}$, $P_{\rm s,sat}^{1/2}$, $P_{\rm s,sat}^{[X]}$ | $\mathrm{W}$ | **Amplifier input saturation power** in (1): generic, initial-slope ($X\to 0^+$), half-gain ($X = 1/2$), and secant on $[0, X]$ |
| $P_{\rm s,out}^{1/2} = W_{\rm s}(1/2) = (G_0/2)P_{\rm s,sat}^{1/2}$ | $\mathrm{W}$ | **3 dB output saturation power** (signal output power at half linear gain) |

---

## 1. Physical model, waveguide/fiber context, and power conventions

### 1.1 Spectroscopic basis and waveguide versus fiber regimes

Amplification of $1.53\text{--}1.60\ \mathrm{\mu m}$ light in $\mathrm{Er^{3+}}$-doped glasses and crystals occurs between the Stark-split sublevels of the metastable first excited manifold ${}^4I_{13/2}$ (upper-state lifetime $\tau_2 \sim 2\text{--}11\ \mathrm{ms}$) and the ground manifold ${}^4I_{15/2}$. At room temperature, fast (picosecond-scale) phonon-assisted intramanifold thermalization maintains a quasi-thermal Boltzmann distribution within each manifold. As established in the Giles–Desurvire model, the transition at each optical frequency $\nu_\lambda$ is then characterized by effective absorption and stimulated-emission cross sections $\sigma_{\lambda,\rm a}$ and $\sigma_{\lambda,\rm e}$ together with a single upper-manifold fractional population $n \in [0, 1]$.

Two standard pumping schemes fit directly into the same two-level framework:

- **In-band 1480 nm pumping (${}^4I_{15/2} \to {}^4I_{13/2}$):** The pump excites the upper Stark sublevels of ${}^4I_{13/2}$ directly. Both pump absorption and stimulated pump emission are nonzero ($\sigma_{\rm p,a} > 0$, $\sigma_{\rm p,e} > 0$), which limits the maximum achievable local inversion fraction to $n_{\max} = \sigma_{\rm p,a}/(\sigma_{\rm p,a} + \sigma_{\rm p,e}) < 1$.
- **980 nm pumping (${}^4I_{15/2} \to {}^4I_{11/2} \to {}^4I_{13/2}$):** All equations below apply verbatim on setting $\sigma_{\rm p,e} = 0$ (so $n_{\max} = 1$), provided the ${}^4I_{11/2}$ population stays negligible. That requires the pump excitation rate per ion to be much smaller than the ${}^4I_{11/2} \to {}^4I_{13/2}$ relaxation rate, and pump excited-state absorption from ${}^4I_{11/2}$ to be negligible. In high-phonon-energy hosts such as silica, multiphonon relaxation from ${}^4I_{11/2}$ takes microseconds, much faster than $\tau_2$ and typical stimulated rates. In hosts with lower phonon energies the ${}^4I_{11/2}$ level lives longer, so check the condition against the measured ${}^4I_{11/2}$ lifetime of the host (for example $\mathrm{Al_2O_3}$, $\mathrm{Ta_2O_5}$, $\mathrm{TeO_2}$, or $\mathrm{LiNbO_3}$) at the intended pump rate.

The one-dimensional rate-and-propagation model below applies equally to single-mode erbium-doped fibers and integrated waveguides, though their physical parameter scales differ substantially:

- **Silica EDFAs** typically use lengths $L \sim 1\text{--}30\ \mathrm{m}$, moderate ion concentrations $N_0 \sim 10^{24}\text{--}10^{25}\ \mathrm{m^{-3}}$ (chosen to avoid ion clustering), core areas $A_N \sim 10\text{--}50\ \mathrm{\mu m^2}$, confinement factors $\Gamma \sim 0.4\text{--}0.8$, and $\tau_2 \approx 10\ \mathrm{ms}$. Passive background attenuation is negligible ($\lesssim 0.01\ \mathrm{dB/m}$), so the lossless baseline model is directly applicable whenever gain is low enough ($\lesssim 20\ \mathrm{dB}$) that amplified spontaneous emission (ASE) does not significantly deplete the inversion.
- **Integrated EDWAs** (e.g., $\mathrm{Er:Al_2O_3}$, $\mathrm{Er:Si_3N_4}$, $\mathrm{Er:Ta_2O_5}$, $\mathrm{Er:TeO_2}$, or $\mathrm{Er:LiNbO_3}$) compress the interaction length to $L \sim 1\text{--}50\ \mathrm{cm}$ by raising the erbium concentration to $N_0 \sim 10^{26}\text{--}10^{27}\ \mathrm{m^{-3}}$ in tightly confined modes ($A_N \sim 0.5\text{--}5\ \mathrm{\mu m^2}$, $\Gamma \sim 0.2\text{--}0.8$, $\tau_2 \sim 2\text{--}8\ \mathrm{ms}$). In these devices, passive waveguide scattering loss ($\sim 1\text{--}20\ \mathrm{dB/m}$) and high-concentration quenching (cooperative upconversion, CUP, and pair-induced quenching, PIQ) often play a major quantitative role alongside ASE; Section 7 treats passive loss explicitly, Section 10 states the pair and cluster model, and Sections 8, 9 and 11 discuss how passive loss, ASE, and quenching shift absolute gain and saturation scales while preserving the model-free diagnostic (2).

### 1.2 Boundary powers and modeling assumptions

Take a doped waveguide or fiber section of length $L$ spanning $0 \le z \le L$, carrying a forward continuous-wave signal and a pump launched from either end (co-pumped or counter-pumped) or both ends (bidirectionally pumped). Superscripts $+$ and $-$ denote nonnegative optical powers traveling in the $+z$ and $-z$ directions, respectively. Define the internal powers just inside the facets or splices of the doped section:

$$
\begin{aligned}
P_{\rm p,\Sigma} &= P_{\rm p}^+(0) + P_{\rm p}^-(L), &
P_{\rm p,out} &= P_{\rm p}^+(L) + P_{\rm p}^-(0),\\
P_{\rm s,in} &= P_{\rm s}^+(0), &
P_{\rm s,out} &= P_{\rm s}^+(L),
\end{aligned}
$$

with no backward-injected signal ($P_{\rm s}^-(L) = 0$, hence $P_{\rm s}^-(z) = 0$ everywhere). The incident pump boundary powers $P_{\rm p}^+(0)$ and $P_{\rm p}^-(L)$ are held fixed. Three assumptions define the baseline analytical model:

1. **Quasi-two-level ions without transverse spatial hole burning.** The active ions occupy two effective manifolds with cross-sectional ground fraction $n_1(z,t) = 1 - n(z,t)$ and excited fraction $n_2(z,t) \equiv n(z,t)$ ($n_1 + n_2 = 1$). Representing each cross section $z$ by a single $n(z,t)$ assumes the inversion is approximately uniform transversely across the doped region. This is exact when both modal intensities are nearly uniform over the doped region (e.g., dopant confined near the mode peak) and an approximation otherwise, because the local pump and signal rates, and hence $n$, then vary across the doped area. Crucially, **both $n(z,t)$ and the optical powers may vary arbitrarily strongly along $z$**.
2. **Fast optical transit and incoherent counterpropagation.** The single-pass optical transit time $n_{\rm g} L/c$ (tens of picoseconds for centimeter-scale waveguides, up to $\sim 0.15\ \mathrm{\mu s}$ for $30\ \mathrm m$ of fiber) is negligible compared with population response times (microseconds to milliseconds), so at each instant $t$ the optical powers propagate quasi-statically through the instantaneous profile $n(z,t)$. Forward and backward pump waves add incoherently in driving the population.
3. **Ideal two-level transitions in the baseline reduction.** The only population processes retained in Sections 2–6 are stimulated absorption, stimulated emission, and first-order upper-state relaxation at rate $1/\tau_2$ (spontaneous emission remains part of $1/\tau_2$). Passive background propagation loss is added in Section 7; ASE depletion, excited-state absorption, cooperative upconversion, and pair-induced quenching are omitted from the closed-form equations and summarized in Section 9; Section 10 states the pair and cluster model used in the simulations.

### 1.3 Transverse overlap, effective doping area, and photon conservation

To avoid ambiguity between effective mode area and doped core area, write the time-independent transverse erbium concentration profile as $N(x,y) = N_0 w(x,y)$ with dimensionless shape $0 \le w(x,y) \le 1$ normalized to $\max w = 1$ (for a uniformly doped core of area $A_{\rm core}$, $w = 1$ inside the core and $0$ outside). For each channel $\lambda \in \{\mathrm p, \mathrm s\}$, let $\nu_\lambda$ be the optical frequency, $h$ Planck's constant, and $\psi_\lambda(x,y) \ge 0$ the normalized transverse modal intensity profile satisfying $\iint \psi_\lambda(x,y)\,\mathrm d x\,\mathrm d y = 1$. Define the **effective doping area** $A_N$ and dimensionless **overlap factor** $\Gamma_\lambda \in [0, 1]$ by

$$
A_N = \iint w(x,y)\,\mathrm d x\,\mathrm d y,
\qquad
\Gamma_\lambda = \iint \psi_\lambda(x,y)\,w(x,y)\,\mathrm d x\,\mathrm d y.
$$

With this convention, $N_0 A_N = \iint N(x,y)\,\mathrm d x\,\mathrm d y$ is the exact number of erbium ions per unit length (for uniform core doping, $A_N = A_{\rm core}$ and $\Gamma_\lambda$ is the fraction of mode $\lambda$'s power guided inside the doped core). In high-index-contrast waveguides, the same material gain produces a modal gain larger than this power overlap by the ratio $n_{\rm g}/n_{\rm A}$ of the modal group index to the refractive index of the doped material (Robinson *et al.*); the factor then multiplies $\Gamma_\lambda$ in both the rates and the propagation, so the photon balance below is unchanged. Averaging the local photon flux density $[(P_\lambda^+ + P_\lambda^-)/(h\nu_\lambda)]\psi_\lambda(x,y)$ over the dopant distribution $w(x,y)/A_N$ gives the effective photon flux density driving the cross-sectional population $n(z,t)$:

$$
\phi_\lambda(z,t) = \frac{P_\lambda^+(z,t) + P_\lambda^-(z,t)}{h\nu_\lambda}
\left(\frac{1}{A_N}\iint \psi_\lambda(x,y)\,w(x,y)\,\mathrm d x\,\mathrm d y\right)
= \frac{\Gamma_\lambda\big[P_\lambda^+(z,t) + P_\lambda^-(z,t)\big]}{h\nu_\lambda A_N},
$$

with $P_{\rm s}^- = 0$. Setting $\Sigma_\lambda = \sigma_{\lambda,\rm a} + \sigma_{\lambda,\rm e}$, stimulated absorption at rate $\sigma_{\lambda,\rm a}(1 - n)\phi_\lambda$ creates excitations while stimulated emission at rate $\sigma_{\lambda,\rm e} n\phi_\lambda$ removes them:

$$
\begin{aligned}
\partial_t n(z,t)
&= -\frac{n(z,t)}{\tau_2}
 + \sum_{\lambda \in \{\mathrm p,\mathrm s\}}
   \big[\sigma_{\lambda,\rm a}\big(1 - n(z,t)\big) - \sigma_{\lambda,\rm e} n(z,t)\big]\phi_\lambda(z,t)\\
&= -\frac{n(z,t)}{\tau_2}
 + \sum_{\lambda \in \{\mathrm p,\mathrm s\}}
   \big[\sigma_{\lambda,\rm a} - \Sigma_\lambda n(z,t)\big]\phi_\lambda(z,t).
\end{aligned}
\tag{3}
$$

Integrating the local active medium gain $N_0 w(x,y)[\Sigma_\lambda n(z,t) - \sigma_{\lambda,\rm a}] = \sigma_{\lambda,\rm e} N_2(x,y,z,t) - \sigma_{\lambda,\rm a} N_1(x,y,z,t)$ against the normalized mode intensity $\psi_\lambda(x,y)$ defines the **local active modal power gain coefficient** $g_\lambda(z,t)$ (in $\mathrm{m^{-1}}$) and the lossless directional power-propagation equations:

$$
g_\lambda(z,t) = \Gamma_\lambda N_0\big[\Sigma_\lambda n(z,t) - \sigma_{\lambda,\rm a}\big],
\qquad
\partial_z P_\lambda^+ = g_\lambda P_\lambda^+,
\qquad
\partial_z P_\lambda^- = -g_\lambda P_\lambda^-.
\tag{4}
$$

Two sign conventions in (4) are worth noting explicitly:

- **Signal gain vs. pump absorption in $g_\lambda$:** Above signal transparency ($n > \sigma_{\rm s,a}/\Sigma_{\rm s}$), $g_{\rm s}(z,t) > 0$ gives local signal amplification per unit length. Below pump bleaching ($n < \sigma_{\rm p,a}/\Sigma_{\rm p}$), $g_{\rm p}(z,t) < 0$, so $-g_{\rm p}(z,t) > 0$ is the local active pump absorption coefficient (in $\mathrm{m^{-1}}$) due to $\mathrm{Er^{3+}}$. (The local coefficient $g_\lambda$ is in $\mathrm{m^{-1}}$; the calligraphic $\mathcal G$ and $\mathcal G_{\rm p}$ denote the dimensionless length-integrated log gains.)
- **Forward vs. backward propagation sign:** In $\partial_z P_\lambda^- = -g_\lambda P_\lambda^-$, a backward wave propagates toward decreasing $z$, so positive gain ($g_\lambda > 0$) makes $P_\lambda^-(z)$ grow as $z$ decreases ($\partial_z P_\lambda^- < 0$), while pump absorption ($g_{\rm p} < 0$) makes $P_{\rm p}^-(z)$ decay as $z$ decreases ($\partial_z P_{\rm p}^- > 0$).

In standard fiber-characterization (Giles) notation, $\alpha_{{\rm Er},\lambda} = \Gamma_\lambda N_0 \sigma_{\lambda,\rm a}$ is the unpumped active absorption coefficient and $g_\lambda^* = \Gamma_\lambda N_0 \sigma_{\lambda,\rm e}$ is the full-inversion gain coefficient (both in $\mathrm{m^{-1}}$), so $g_\lambda = (\alpha_{{\rm Er},\lambda} + g_\lambda^*)n - \alpha_{{\rm Er},\lambda}$.

Equations (3) and (4) conserve photons locally at every $z$. Multiplying the $\lambda$-th stimulated term in (3) by the linear ion density $N_0 A_N$ cancels $A_N$ and gives

$$
N_0 A_N\big(\sigma_{\lambda,\rm a} - \Sigma_\lambda n\big)\frac{\Gamma_\lambda(P_\lambda^+ + P_\lambda^-)}{h\nu_\lambda A_N}
= -g_\lambda\,\frac{P_\lambda^+ + P_\lambda^-}{h\nu_\lambda}
$$

net excitations created per second per unit length—where $\Gamma_\lambda$ enters exactly once—matching the opposite of the net photon production rate $(\partial_z P_\lambda^+ - \partial_z P_\lambda^-)/(h\nu_\lambda) = +g_\lambda(P_\lambda^+ + P_\lambda^-)/(h\nu_\lambda)$.

---

## 2. Exact reduction of the distributed problem to a single gain variable

### 2.1 Pump transmission as an explicit function of signal gain

Define the length-averaged excited fraction $\bar n(t) \in [0, 1]$ and the dimensionless single-pass optical depths $a_\lambda, b_\lambda > 0$:

$$
\bar n(t) = \frac{1}{L}\int_0^L n(z,t)\,\mathrm d z,
\qquad
a_\lambda = L\Gamma_\lambda N_0 \sigma_{\lambda,\rm a},
\qquad
b_\lambda = L\Gamma_\lambda N_0 \Sigma_\lambda.
$$

In Giles parameters, $a_\lambda = \alpha_{{\rm Er},\lambda} L$ is the unpumped ground-state absorption depth (in nepers) and $b_\lambda - a_\lambda = g_\lambda^* L$ is the full-inversion gain depth. Integrating $g_\lambda(z,t)$ in (4) over $z \in [0, L]$ gives the accumulated natural-log power gains for signal and pump:

$$
\mathcal G(t) = \ln G(t) = \int_0^L g_{\rm s}(z,t)\,\mathrm d z = b_{\rm s}\bar n(t) - a_{\rm s},
\qquad
\mathcal G_{\rm p}(t) = \int_0^L g_{\rm p}(z,t)\,\mathrm d z = b_{\rm p}\bar n(t) - a_{\rm p}.
$$

Because $0 \le \bar n \le 1$, the signal log gain is physically bounded by $-a_{\rm s} \le \mathcal G \le b_{\rm s} - a_{\rm s}$. Signal transparency ($\mathcal G = 0$, $G = 1$) occurs at $\bar n = a_{\rm s}/b_{\rm s} = \sigma_{\rm s,a}/\Sigma_{\rm s}$.

Crucially, both $\mathcal G(t)$ and $\mathcal G_{\rm p}(t)$ depend on the spatial profile $n(z,t)$ *only* through the same spatial average $\bar n(t)$. Solving the signal relation for $\bar n = (\mathcal G + a_{\rm s})/b_{\rm s}$ and substituting into $\mathcal G_{\rm p}$ eliminates $\bar n$:

$$
\begin{aligned}
\mathcal G_{\rm p}
&= \frac{b_{\rm p}}{b_{\rm s}}(\mathcal G + a_{\rm s}) - a_{\rm p}
 = r(\mathcal G - \mathcal G_\infty),\\
r &= \frac{b_{\rm p}}{b_{\rm s}}
   = \frac{\Gamma_{\rm p}\Sigma_{\rm p}}{\Gamma_{\rm s}\Sigma_{\rm s}},\\
\mathcal G_\infty &= \frac{a_{\rm p}}{r} - a_{\rm s}
          = b_{\rm s}\frac{\sigma_{\rm p,a}}{\Sigma_{\rm p}} - a_{\rm s}
          = L\Gamma_{\rm s} N_0\,\frac{\sigma_{\rm p,a}\sigma_{\rm s,e} - \sigma_{\rm p,e}\sigma_{\rm s,a}}{\Sigma_{\rm p}}.
\end{aligned}
\tag{5}
$$

Two dimensionless parameters govern this coupling:

- $r > 0$ measures how strongly the pump log transmission responds to a change in signal log gain. Notice that $L$ and $N_0$ cancel out of $r$: it depends only on cross sections and modal overlaps.
- $\mathcal G_\infty$ is the signal log gain at **pump-bleaching transparency** ($\mathcal G_{\rm p} = 0$, corresponding to $\bar n = \sigma_{\rm p,a}/\Sigma_{\rm p}$). We consider an amplifying wavelength pair with $\mathcal G_\infty > 0$, which by (5) holds whenever $\sigma_{\rm p,e}/\sigma_{\rm p,a} < \sigma_{\rm s,e}/\sigma_{\rm s,a}$. For in-band pumping this is guaranteed by McCumber's relation whenever $\lambda_{\rm p} < \lambda_{\rm s}$; for 980 nm pumping ($\sigma_{\rm p,e} = 0$) it holds trivially. (For 980 nm pumping with $\sigma_{\rm p,e} = 0$, $\mathcal G_\infty$ coincides with the full-inversion gain $b_{\rm s} - a_{\rm s} = L\Gamma_{\rm s} N_0 \sigma_{\rm s,e}$; for 1480 nm in-band pumping with $\sigma_{\rm p,e} > 0$, stimulated pump emission caps the limiting gain at $\mathcal G_\infty < b_{\rm s} - a_{\rm s}$.)

Now integrate the propagation equations (4) across $0 \le z \le L$ at fixed $t$. For the forward waves, $\partial_z \ln P_\lambda^+ = g_\lambda$ integrates directly to $P_{\rm s}^+(L) = P_{\rm s}^+(0)e^{\mathcal G}$ and $P_{\rm p}^+(L) = P_{\rm p}^+(0)e^{\mathcal G_{\rm p}}$. For the backward pump, $\partial_z \ln P_{\rm p}^- = -g_{\rm p}$ gives

$$
\ln\!\frac{P_{\rm p}^-(L)}{P_{\rm p}^-(0)}
= \int_0^L \partial_z \ln P_{\rm p}^-\,\mathrm d z
= -\int_0^L g_{\rm p}(z,t)\,\mathrm d z
= -\mathcal G_{\rm p}
\quad\Longrightarrow\quad
P_{\rm p}^-(0) = P_{\rm p}^-(L)e^{\mathcal G_{\rm p}}.
$$

Forward and backward pumps therefore experience the **identical single-pass transmission factor** $e^{\mathcal G_{\rm p}} = e^{r(\mathcal G - \mathcal G_\infty)}$, even when $n(z,t)$ is strongly asymmetric along $z$. Summing the exiting pump powers $P_{\rm p,out} = P_{\rm p}^+(L) + P_{\rm p}^-(0)$ yields

$$
\boxed{P_{\rm p,out}(\mathcal G) = P_{\rm p,\Sigma} e^{r(\mathcal G - \mathcal G_\infty)}},
\qquad
P_{\rm s,out}(\mathcal G) = P_{\rm s,in} e^{\mathcal G}.
\tag{6}
$$

Equation (6) retains arbitrarily strong longitudinal pump depletion and holds for any spatial inversion profile under Assumptions 1–3. An immediate physical corollary is that, in the lossless ASE-free two-level model, **co-pumping, counter-pumping, and bidirectional pumping with the same total launched power $P_{\rm p,\Sigma}$ yield the exact same terminal gain $G$ and total pump transmission**, despite producing different internal profiles $n(z)$.

<img src="figures/replicate_note_exact_reduction.png" alt="Upper-level profiles, gain curves and pump transmission for co-, counter- and bidirectional pumping, compared with the lumped reduction" width="100%">

**Figure 1.** The exact reduction checked against the $z$-resolved model, for the lossless waveguide of Section 8.1 at $P_{\rm p,\Sigma} = 150\ \mathrm{mW}$. (a) Co-, counter- and bidirectional pumping give different upper-level profiles $n_2(z)$ at $P_{\rm s,in} = P_{\rm s,sat}^{1/2}$, but the same mean $\bar n$. (b) Their gain curves coincide with the lumped curve (11). (c) The pump transmission follows (6) at every signal gain. Drawn by `replicate_note.py` (Section 12).

### 2.2 Global photon conservation and the scalar gain ODE

The total number of excited erbium ions in the fiber or waveguide is $\mathcal N_2(t) = N_0 A_N \int_0^L n(z,t)\,\mathrm d z = N_0 A_N L\bar n(t)$. Substituting $\bar n = (\mathcal G + a_{\rm s})/b_{\rm s}$ and $b_{\rm s} = L\Gamma_{\rm s} N_0 \Sigma_{\rm s}$, express this stored excitation in signal-photon energy units $h\nu_{\rm s}$:

$$
\begin{aligned}
h\nu_{\rm s}\mathcal N_2
&= \frac{h\nu_{\rm s} N_0 A_N L}{L\Gamma_{\rm s} N_0 \Sigma_{\rm s}}(\mathcal G + a_{\rm s})
 = E_{\rm sat}(\mathcal G + a_{\rm s}),\\
E_{\rm sat} &= \frac{h\nu_{\rm s} A_N}{\Gamma_{\rm s}\Sigma_{\rm s}},
\qquad
P'_{\rm s,sat} = \frac{E_{\rm sat}}{\tau_2}
             = \frac{h\nu_{\rm s} A_N}{\Gamma_{\rm s}\Sigma_{\rm s}\tau_2}.
\end{aligned}
\tag{7}
$$

Notice that $N_0$ and $L$ cancel out of both $E_{\rm sat}$ and $P'_{\rm s,sat}$:

- $E_{\rm sat}$ is the stored energy (in signal-photon units) required per neper ($\Delta \mathcal G = 1$) of log-gain change. Because spontaneous decay acts on the *entire* upper-state population $\mathcal N_2$—including the excitations $E_{\rm sat}a_{\rm s}/(h\nu_{\rm s})$ needed just to bleach the ground-state absorption up to transparency ($\mathcal G = 0$)—the quantity multiplying $E_{\rm sat}$ in (7) is $\mathcal G + a_{\rm s}$, not $\mathcal G$ alone.
- $P'_{\rm s,sat} = E_{\rm sat}/\tau_2$ is the **intrinsic (cross-sectional) saturation power** of the signal mode: it is the local optical power at which the stimulated transition rate $\Gamma_{\rm s}\Sigma_{\rm s} P'_{\rm s,sat}/(h\nu_{\rm s} A_N)$ equals the spontaneous decay rate $1/\tau_2$. Following standard amplifier notation, the prime distinguishes this local material/waveguide scale $P'_{\rm s,sat}$ (typically fractions of a milliwatt to a few milliwatts, independent of pump power and length) from the *amplifier input* saturation power $P_{\rm s,sat}$ in (1).

To integrate the rate equation (3) over $z \in [0, L]$ without any spatial mean-field approximation (such as $\overline{n P_\lambda} \approx \bar n\,\overline{P_\lambda}$), observe that while the *sum* $P_\lambda^+ + P_\lambda^-$ drives the ions, subtracting the two propagation equations in (4) turns the stimulated product $g_\lambda(P_\lambda^+ + P_\lambda^-)$ into an **exact spatial derivative** of the net power flux $P_\lambda^+ - P_\lambda^-$:

$$
\partial_z\big(P_\lambda^+ - P_\lambda^-\big)
= \partial_z P_\lambda^+ - \partial_z P_\lambda^-
= g_\lambda P_\lambda^+ - (-g_\lambda P_\lambda^-)
= g_\lambda\big(P_\lambda^+ + P_\lambda^-\big).
$$

Now multiply (3) by $N_0 A_N$, integrate from $z = 0$ to $z = L$, and apply the fundamental theorem of calculus using $P_{\rm s}^-(0) = P_{\rm s}^-(L) = 0$:

$$
\begin{aligned}
\dot{\mathcal N}_2
&= -\frac{\mathcal N_2}{\tau_2}
 - \sum_{\lambda \in \{\mathrm p,\mathrm s\}} \frac{1}{h\nu_\lambda}\int_0^L g_\lambda\big(P_\lambda^+ + P_\lambda^-\big)\,\mathrm d z\\
&= -\frac{\mathcal N_2}{\tau_2}
 - \sum_{\lambda \in \{\mathrm p,\mathrm s\}} \frac{\big[P_\lambda^+(z) - P_\lambda^-(z)\big]_0^L}{h\nu_\lambda}\\
&= -\frac{\mathcal N_2}{\tau_2}
 + \sum_{\lambda \in \{\mathrm p,\mathrm s\}}
   \frac{\big[P_\lambda^+(0) + P_\lambda^-(L)\big] - \big[P_\lambda^+(L) + P_\lambda^-(0)\big]}{h\nu_\lambda}\\
&= -\frac{\mathcal N_2}{\tau_2}
 + \frac{P_{\rm p,\Sigma} - P_{\rm p,out}}{h\nu_{\rm p}}
 - \frac{P_{\rm s,out} - P_{\rm s,in}}{h\nu_{\rm s}}.
\end{aligned}
$$

Since $E_{\rm sat}$ and $a_{\rm s}$ are constants, differentiating (7) gives $h\nu_{\rm s}\dot{\mathcal N}_2 = E_{\rm sat}\dot{\mathcal G}$. Multiply the global photon balance above by $h\nu_{\rm s}$, substitute (6) and (7), and define the quantum-defect ratio $q = \nu_{\rm s}/\nu_{\rm p} = \lambda_{\rm p}/\lambda_{\rm s}$ (for vacuum wavelengths $\lambda_{\rm p}$ and $\lambda_{\rm s}$) to obtain the closed scalar gain equation:

$$
\boxed{
E_{\rm sat}\dot{\mathcal G}
= q P_{\rm p,\Sigma}\big[1 - e^{r(\mathcal G - \mathcal G_\infty)}\big]
- P'_{\rm s,sat}(\mathcal G + a_{\rm s})
- P_{\rm s,in}(e^{\mathcal G} - 1).
}
\tag{8}
$$

Every term in (8) has units of watts referenced to the signal photon energy $h\nu_{\rm s}$:

1. $q P_{\rm p,\Sigma}[1 - e^{r(\mathcal G - \mathcal G_\infty)}] = q(P_{\rm p,\Sigma} - P_{\rm p,out})$ is the net absorbed pump photon rate converted to signal-power units via the quantum defect $q < 1$;
2. $P'_{\rm s,sat}(\mathcal G + a_{\rm s})$ is the power lost to upper-state spontaneous decay across the entire doped volume;
3. $P_{\rm s,in}(e^{\mathcal G} - 1) = P_{\rm s,in}(G - 1) = P_{\rm s,out} - P_{\rm s,in}$ is the **net power added to the signal** by stimulated emission. Crucially, the incident power $P_{\rm s,in}$ enters through the input facet and leaves through the output facet; only the *added* power $P_{\rm s,in}(G - 1)$ is drawn from the excited erbium ions. The distinction between $P_{\rm s,in}(G - 1)$ and $P_{\rm s,in}G$ governs the low-gain behavior of the rational fit.

*(Multi-wavelength remark: if a WDM stream or frequency comb with input line powers $P_{{\rm s},\mu,\rm in}$ at frequencies $\nu_\mu$ shares the same homogeneously broadened erbium reservoir, replacing $P_{\rm s,in}(e^{\mathcal G} - 1)$ by $\sum_\mu (\nu_{\rm s}/\nu_\mu)P_{{\rm s},\mu,\rm in}(e^{\mathcal G_\mu} - 1)$ with $\mathcal G_\mu = (b_\mu/b_{\rm s})(\mathcal G + a_{\rm s}) - a_\mu$ leaves the scalar reduction (8) equally exact.)*

---

## 3. Exact steady-state gain-compression curve

### 3.1 Signal-free operating point, pump threshold, and recovery time

Collect the pump supply minus spontaneous decay into a single net supply function:

$$
\mathcal S(\mathcal G) = q P_{\rm p,\Sigma}\big[1 - e^{r(\mathcal G - \mathcal G_\infty)}\big] - P'_{\rm s,sat}(\mathcal G + a_{\rm s}).
$$

At steady state ($\dot{\mathcal G} = 0$) with fixed signal input $P_{\rm s,in} \ge 0$, (8) becomes $\mathcal S(\mathcal G) = P_{\rm s,in}(e^{\mathcal G} - 1)$, or $\mathcal R(\mathcal G; P_{\rm s,in}) \equiv \mathcal S(\mathcal G) - P_{\rm s,in}(e^{\mathcal G} - 1) = 0$. Assume the launched pump exceeds the transparency threshold, meaning $\mathcal S(0) > 0$, or equivalently

$$
P_{\rm p,\Sigma} > P_{\rm p,th} \equiv \frac{P'_{\rm s,sat} a_{\rm s}}{q\big(1 - e^{-r \mathcal G_\infty}\big)}.
$$

Check the signs of $\mathcal R(\mathcal G; P_{\rm s,in})$ at the endpoints of $[0, \mathcal G_\infty]$ and its slope throughout:

- At signal transparency ($\mathcal G = 0$), the signal extraction term $P_{\rm s,in}(e^0 - 1) = 0$ vanishes for **every** $P_{\rm s,in} \ge 0$, so $\mathcal R(0; P_{\rm s,in}) = \mathcal S(0) > 0$.
- At pump transparency ($\mathcal G = \mathcal G_\infty > 0$), net pump absorption vanishes ($1 - e^0 = 0$), leaving $\mathcal R(\mathcal G_\infty; P_{\rm s,in}) = -P'_{\rm s,sat}(\mathcal G_\infty + a_{\rm s}) - P_{\rm s,in}(e^{\mathcal G_\infty} - 1) < 0$.
- For all $\mathcal G$ and any $P_{\rm s,in} \ge 0$,

  $$
  \frac{\partial\mathcal R}{\partial \mathcal G}
  = -q r P_{\rm p,\Sigma} e^{r(\mathcal G - \mathcal G_\infty)} - P'_{\rm s,sat} - P_{\rm s,in} e^{\mathcal G} < 0.
  $$

By continuity and strict monotonicity, for every prescribed input power $P_{\rm s,in} \ge 0$ there is a **unique, linearly stable steady-state gain** $\mathcal G \in (0, \mathcal G_\infty)$ (so $1 < G < e^{\mathcal G_\infty}$). Note that this stability statement holds for an open-loop traveling-wave amplifier with fixed input $P_{\rm s,in}$; placing the gain section inside a feedback cavity makes $P_{\rm s,in}$ itself a dynamical variable and can alter stability.

In the absence of a signal ($P_{\rm s,in} = 0$), let $\mathcal G_0 = \ln G_0 \in (0, \mathcal G_\infty)$ be the unique root of $\mathcal S(\mathcal G_0) = 0$, and write $P_{\rm p,out,0} = P_{\rm p,out}(\mathcal G_0)$ for the **signal-free residual pump power** exiting the doped section:

$$
P_{\rm p,out,0} = P_{\rm p,\Sigma} e^{r(\mathcal G_0 - \mathcal G_\infty)},
\qquad
q\big(P_{\rm p,\Sigma} - P_{\rm p,out,0}\big) = P'_{\rm s,sat}(\mathcal G_0 + a_{\rm s}).
\tag{9}
$$

Two fundamental power scales emerge at this operating point:

- **Signal-equivalent residual pump power:** $A_{\rm p} \equiv q P_{\rm p,out,0}$. This is the maximum additional power (in signal-photon units) that could ever be harvested if intense signal saturation caused the amplifier to absorb all remaining pump light.
- **Small-signal restoring slope:** $K_{\rm s,0} \equiv -\mathcal S'(\mathcal G_0) = q r P_{\rm p,out,0} + P'_{\rm s,sat} = A_{\rm p} r + P'_{\rm s,sat}$ (in watts per neper of gain). Linearizing (8) around $\mathcal G = \mathcal G_0 + \delta \mathcal G$ with $P_{\rm s,in} = 0$ gives $E_{\rm sat}\,\delta\dot{\mathcal G} \simeq -K_{\rm s,0}\,\delta \mathcal G$, so a weak transient gain perturbation recovers at rate

  $$
  \frac{1}{\tau_{\rm rec}}
  = \frac{K_{\rm s,0}}{E_{\rm sat}}
  = \frac{1}{\tau_2} + \frac{\Gamma_{\rm p}\Sigma_{\rm p} P_{\rm p,out,0}}{h\nu_{\rm p} A_N}.
  $$

  Strong pumping ($A_{\rm p} r \gg P'_{\rm s,sat}$) accelerates gain recovery from the millisecond intrinsic lifetime $\tau_2$ down to microseconds or tens of microseconds ($21.8$ and $6.2\ \mathrm{\mu s}$ in Section 8), governed directly by the *exiting* pump power $P_{\rm p,out,0}$.

### 3.2 Subtracting the loaded and unloaded steady-state balances

Define the logarithmic gain compression $d \ge 0$ (in nepers):

$$
d = \mathcal G_0 - \mathcal G = \ln\!\left(\frac{G_0}{G}\right),
\qquad
G = G_0 e^{-d}.
$$

A gain compression of $D\ \mathrm{dB}$ corresponds to $d = (D/10)\ln 10$. Dividing $P_{\rm p,out}(\mathcal G)$ in (6) by $P_{\rm p,out,0}$ in (9) cancels $P_{\rm p,\Sigma} e^{-r \mathcal G_\infty}$:

$$
\frac{P_{\rm p,out}(\mathcal G)}{P_{\rm p,out,0}}
= \frac{P_{\rm p,\Sigma} e^{r(\mathcal G - \mathcal G_\infty)}}{P_{\rm p,\Sigma} e^{r(\mathcal G_0 - \mathcal G_\infty)}}
= e^{r(\mathcal G - \mathcal G_0)}
= e^{-r d}.
$$

At finite signal input $P_{\rm s,in} > 0$, steady state of (8) reads $P_{\rm s,in}(G - 1) = q(P_{\rm p,\Sigma} - P_{\rm p,out}) - P'_{\rm s,sat}(\mathcal G + a_{\rm s})$. Subtracting the signal-free balance (9), $0 = q(P_{\rm p,\Sigma} - P_{\rm p,out,0}) - P'_{\rm s,sat}(\mathcal G_0 + a_{\rm s})$, cancels both $q P_{\rm p,\Sigma}$ and $P'_{\rm s,sat}a_{\rm s}$:

$$
\begin{aligned}
P_{\rm s,in}(G - 1)
&= q\big(P_{\rm p,\Sigma} - P_{\rm p,out}\big) - P'_{\rm s,sat}(\mathcal G + a_{\rm s})
 - \Big[q\big(P_{\rm p,\Sigma} - P_{\rm p,out,0}\big) - P'_{\rm s,sat}(\mathcal G_0 + a_{\rm s})\Big]\\
&= q\big(P_{\rm p,out,0} - P_{\rm p,out}\big) + P'_{\rm s,sat}(\mathcal G_0 - \mathcal G)\\
&= A_{\rm p}\big(1 - e^{-r d}\big) + P'_{\rm s,sat} d.
\end{aligned}
\tag{10}
$$

Equation (10) has a transparent physical accounting: compressing the gain by $d$ nepers lowers the mean inversion $\bar n$ by $d/b_{\rm s}$, which simultaneously **(i)** causes the medium to absorb a fraction $1 - e^{-r d}$ of the pump power $P_{\rm p,out,0}$ that previously escaped unused, and **(ii)** saves power $P'_{\rm s,sat} d$ that was previously lost to spontaneous upper-state decay. Every watt freed from these two channels goes into added signal power $P_{\rm s,in}(G - 1)$.

*(Connection to the textbook Rigrod law: in an optically thin, undepleted pump section where $r \to 0^+$ while the pump drive $A_{\rm p} r$ remains finite, $A_{\rm p}(1 - e^{-r d}) \to A_{\rm p} r d$, and (10) reduces immediately to the classical uniform-pump Rigrod saturation equation $P_{\rm s,in}(G - 1) = (A_{\rm p} r + P'_{\rm s,sat})d = K_{\rm s,0}\ln(G_0/G)$.)*

Substituting $G = G_0 e^{-d}$ into (10) and dividing by $G - 1 = G_0 e^{-d} - 1 > 0$ gives the exact signal input power required to produce any chosen compression $d \in [0, \mathcal G_0)$:

$$
\boxed{
P_{\rm s,in}(d) = \frac{A_{\rm p}\big(1 - e^{-r d}\big) + P'_{\rm s,sat} d}{G_0 e^{-d} - 1}
},
\qquad 0 \le d < \mathcal G_0.
\tag{11}
$$

At $d = 0$, the numerator vanishes while the denominator is $G_0 - 1 > 0$, giving $P_{\rm s,in}(0) = 0$. For $0 < d < \mathcal G_0$, the numerator strictly increases with $d$ (its derivative is $A_{\rm p} r e^{-r d} + P'_{\rm s,sat} > 0$) while the positive denominator strictly decreases toward $0^+$ as $d \to \mathcal G_0^-$. Hence $P_{\rm s,in}(d)$ increases strictly monotonically from $0$ to $+\infty$ as $G$ drops from $G_0$ toward transparency ($G \to 1^+$). By contrast, the rational approximation (1) predicts $G(P_{\rm s,in}) \to 0$ as $P_{\rm s,in} \to \infty$; therefore (1) can only serve as an approximation over a finite compression range that ends well before the gain approaches transparency.

### 3.3 Exact output curve for the straight-line diagnostic

Rewrite (10) in terms of the fractional linear-gain reduction $\chi = 1 - G/G_0 = 1 - e^{-d}$. As $d$ varies over $[0, \mathcal G_0)$, $\chi$ varies over the physical domain

$$
0 \le \chi < 1 - \frac{1}{G_0},
$$

with $e^{-d} = 1 - \chi$, $d = -\ln(1 - \chi) \ge 0$, $e^{-r d} = (1 - \chi)^r$, and $G = G_0(1 - \chi) > 1$. Denote the power extracted from the ions by $H_{\rm s}(\chi) = P_{\rm s,in}(G - 1)$ and the total signal output power by $W_{\rm s}(\chi) = P_{\rm s,out} = P_{\rm s,in}G$:

$$
\begin{aligned}
H_{\rm s}(\chi) &= P_{\rm s,in}(G - 1)
         = A_{\rm p}\big[1 - (1 - \chi)^r\big] - P'_{\rm s,sat}\ln(1 - \chi),\\
W_{\rm s}(\chi) &= P_{\rm s,in}G
         = \frac{G}{G - 1}\,H_{\rm s}(\chi)
         = \frac{A_{\rm p}\big[1 - (1 - \chi)^r\big] - P'_{\rm s,sat}\ln(1 - \chi)}
                {1 - \dfrac{1}{G_0(1 - \chi)}}.
\end{aligned}
\tag{12}
$$

Comparing the exact output curve $W_{\rm s}(\chi)$ in (12) against the straight-line condition $P_{\rm s,out} = G_0 P_{\rm s,sat}\chi$ in (2) isolates **all three physical sources of deviation from the rational gain law**:

1. **Pump-absorption exponent ($r \ne 1$):** Additional pump absorption varies as $1 - (1 - \chi)^r$, which is strictly linear in $\chi$ only when $r = 1$.
2. **Spontaneous-decay savings:** Saved decay power grows nonlinearly as $-P'_{\rm s,sat}\ln(1 - \chi) = P'_{\rm s,sat}(\chi + \chi^2/2 + \cdots)$.
3. **Pass-through of input signal power:** Converting extracted power $H_{\rm s}(\chi) = P_{\rm s,in}(G - 1)$ to total output power $W_{\rm s}(\chi) = P_{\rm s,in}G$ multiplies by $G/(G - 1) = \{1 - [G_0(1 - \chi)]^{-1}\}^{-1}$, which diverges as $G = G_0(1 - \chi) \to 1^+$.

---

## 4. A physical limit that yields the rational gain law directly

Suppose $r = 1$ (equal pump and signal modal cross-section sums, $\Gamma_{\rm p}\Sigma_{\rm p} = \Gamma_{\rm s}\Sigma_{\rm s}$). Then $1 - (1 - \chi)^r = \chi$: a $50\%$ reduction in linear signal gain also halves the residual pump power, and at any compression the extra absorbed pump power in signal units is strictly linear in $\chi$, namely $A_{\rm p}\chi$. If the amplifier is also pumped hard enough that the change in upper-state decay power is negligible compared with this extra pump absorption, (10) simplifies to $P_{\rm s,in}(G - 1) = A_{\rm p}(1 - G/G_0)$, which solves in closed form without assuming large gain:

$$
\begin{aligned}
P_{\rm s,in}(G - 1) &= A_{\rm p}\!\left(1 - \frac{G}{G_0}\right),\\
P_{\rm s,in}G - P_{\rm s,in} &= A_{\rm p} - \frac{A_{\rm p}}{G_0}G,\\
G\!\left(P_{\rm s,in} + \frac{A_{\rm p}}{G_0}\right) &= P_{\rm s,in} + A_{\rm p}
 = \left(P_{\rm s,in} + \frac{A_{\rm p}}{G_0}\right) + A_{\rm p}\!\left(1 - \frac{1}{G_0}\right),\\
G &= 1 + \frac{A_{\rm p}(1 - 1/G_0)}{P_{\rm s,in} + A_{\rm p}/G_0}.
\end{aligned}
$$

Dividing the numerator and denominator of the fraction by $A_{\rm p}/G_0$ yields

$$
\boxed{G(P_{\rm s,in}) = 1 + \frac{G_0 - 1}{1 + P_{\rm s,in}/(A_{\rm p}/G_0)}}.
\tag{13}
$$

In this limit, the **excess gain** $G - 1$ obeys an exact rational saturation law at arbitrarily deep compression, and $G(P_{\rm s,in}) \to 1$ properly as $P_{\rm s,in} \to \infty$. When the operating gain remains large ($G \gg 1$) across the interval of interest, $P_{\rm s,in}(G - 1) \simeq P_{\rm s,in}G$ (equivalently $1 + (G_0 - 1)/(1 + P_{\rm s,in}/P_{\rm s,sat}) \simeq G_0/(1 + P_{\rm s,in}/P_{\rm s,sat})$), reducing (13) directly to (1):

$$
\boxed{
G(P_{\rm s,in}) \simeq \frac{G_0}{1 + P_{\rm s,in}/P_{\rm s,sat}},
\qquad
P_{\rm s,sat} \simeq \frac{A_{\rm p}}{G_0} = \frac{q P_{\rm p,out,0}}{G_0}.
}
\tag{14}
$$

Notice that (14) does *not* require small fractional gain compression $\chi \ll 1$: if its hypotheses hold, it remains valid even when $G$ drops by a large factor, provided $G$ itself stays well above unity. Specifically, to use (14) over $0 \le \chi \le X$, sufficient conditions corresponding to the three curvature mechanisms in (12) are

$$
G_0(1 - X) \gg 1,
\qquad
|r - 1| \ll 1,
\qquad
\frac{P'_{\rm s,sat}\big[-\ln(1 - X)\big]}{A_{\rm p}\big[1 - (1 - X)^r\big]} \ll 1.
$$

Each of the first and third conditions only needs to be checked at the upper endpoint $\chi = X$:

- Since $G(\chi) = G_0(1 - \chi)$ decreases with $\chi$, $G(\chi) \ge G_0(1 - X) \gg 1$ holds throughout $[0, X]$.
- For the decay-to-pump ratio, set $\mathcal V(\chi) = -\ln(1 - \chi)$ and $\mathcal U(\chi) = 1 - (1 - \chi)^r$. Both vanish at $\chi = 0$, and the ratio of their derivatives,

  $$
  \frac{\mathcal V'(\chi)}{\mathcal U'(\chi)}
  = \frac{1/(1 - \chi)}{r(1 - \chi)^{r - 1}}
  = \frac{1}{r(1 - \chi)^r},
  $$

  increases strictly with $\chi$ on $[0, X]$ for every $r > 0$. By Cauchy's mean-value theorem (monotone L'Hôpital rule), $\mathcal V(\chi)/\mathcal U(\chi)$ is strictly increasing on $(0, X]$, reaching its maximum at $\chi = X$.
- The second condition $|r - 1| \ll 1$ controls $\mathcal U(\chi)/\chi$ uniformly across the entire unit interval $(0, 1]$: differentiating $\mathcal U(\chi) = 1 - (1 - \chi)^r$ twice gives $\mathcal U'(\chi) = r(1 - \chi)^{r - 1}$ and $\mathcal U''(\chi) = r(1 - r)(1 - \chi)^{r - 2}$. At $\chi = 0$ the tangent line is $r\chi$, while the chord joining $(0, 0)$ and $(1, 1)$ is $\chi$. For $0 < r < 1$, $\mathcal U'' > 0$ so $\mathcal U$ is convex, lying above its tangent and below its chord: $r\chi \le \mathcal U(\chi) \le \chi$. For $r > 1$, $\mathcal U'' < 0$ so $\mathcal U$ is concave and the inequalities reverse: $\chi \le \mathcal U(\chi) \le r\chi$. Dividing by $\chi$ gives $|\mathcal U(\chi)/\chi - 1| \le |r - 1|$ in both cases.

What values of $r$ occur in real erbium waveguides and fibers? Raising the launched pump power suppresses the relative decay term $P'_{\rm s,sat}/A_{\rm p}$, but leaves $r = (\Gamma_{\rm p}\Sigma_{\rm p})/(\Gamma_{\rm s}\Sigma_{\rm s})$ completely unchanged. For C-band amplification ($1530\text{--}1555\ \mathrm{nm}$) pumped at either $1480\ \mathrm{nm}$ or $980\ \mathrm{nm}$, erbium cross sections typically yield $r \approx 0.2\text{--}0.6$ (in the numerical example of Section 8, $r \simeq 0.41$; in the L-band above $1570\ \mathrm{nm}$, smaller signal cross sections can give $r \gtrsim 1$). Because $r$ is generally not close to $1$, (14) is only heuristic—yet notice that any $r \in (0, 1]$ makes $1 - (1 - \chi)^r$ *less* curved than the uniform-pump Rigrod logarithm $-\ln(1 - \chi)$ ($r \to 0^+$). Dynamic pump absorption therefore makes the rational gain law *more* accurate than in a uniformly pumped Rigrod amplifier, provided $P_{\rm s,sat}$ is chosen to match the operating compression interval rather than $A_{\rm p}/G_0$.

---

## 5. Choosing $P_{\rm s,sat}$ for a specified compression range, and the three saturation scales

Suppose we want (1) to represent the amplifier up to a chosen maximum compression $D_{\max}\ \mathrm{dB}$ (with $0 < D_{\max} < 10\log_{10} G_0$), corresponding to

$$
X = 1 - 10^{-D_{\max}/10} = 1 - e^{-d_{\max}},
\qquad
0 < X < 1 - \frac{1}{G_0}.
$$

Since $W_{\rm s}(0) = 0$, the secant chord connecting the two endpoints $(0, 0)$ and $(X, W_{\rm s}(X))$ of the exact output curve (12) is

$$
W_{\rm s,line}(\chi) = C_X \chi,
\qquad
C_X = \frac{W_{\rm s}(X)}{X}.
$$

Replacing $P_{\rm s,out} = P_{\rm s,in}G$ by $W_{\rm s,line}(\chi) = C_X(1 - G/G_0)$ reverses the steps of (2) and determines the **endpoint-matched (secant) input saturation power** $P_{\rm s,sat}^{[X]}$:

$$
\begin{aligned}
P_{\rm s,in}G &\simeq C_X\!\left(1 - \frac{G}{G_0}\right),\\
G\!\left(P_{\rm s,in} + \frac{C_X}{G_0}\right) &\simeq C_X,\\
G(P_{\rm s,in}) &\simeq \frac{G_0}{1 + P_{\rm s,in}/P_{\rm s,sat}^{[X]}},\\
P_{\rm s,sat}^{[X]} &= \frac{C_X}{G_0}
                   = \frac{W_{\rm s}(X)}{G_0 X}
                   = \frac{A_{\rm p}\big[1 - (1 - X)^r\big] - P'_{\rm s,sat}\ln(1 - X)}
                          {X\big[G_0 - 1/(1 - X)\big]}.
\end{aligned}
\tag{15}
$$

Equivalently, since $W_{\rm s}(X) = P_{\rm s,in}(X)G_0(1 - X)$, (15) satisfies $P_{\rm s,sat}^{[X]} = [(1 - X)/X]P_{\rm s,in}(X) = P_{\rm s,in}(d_{\max})/(e^{d_{\max}} - 1)$: by construction, the rational curve with $P_{\rm s,sat} = P_{\rm s,sat}^{[X]}$ is **exact at both endpoints** ($\chi = 0$ and $\chi = X$) for *any* $r > 0$, retaining both finite $G_0$ and spontaneous-decay savings. Section 6 quantifies the small bowing error in the interior $(0, X)$.

### 5.1 Initial-slope and half-gain saturation powers

Two standard choices of $P_{\rm s,sat}$ correspond to limiting cases of (15).

**Initial-slope saturation power ($X \to 0^+$).** As $X \to 0^+$, $C_X = W_{\rm s}(X)/X \to W'_{\rm s}(0)$. Writing $W_{\rm s}(\chi) = [G(\chi)/(G(\chi) - 1)]H_{\rm s}(\chi)$ and using $H_{\rm s}(0) = 0$ eliminates the derivative of $G/(G - 1)$ at $\chi = 0$:

$$
W'_{\rm s}(0)
= \left.\frac{\mathrm d}{\mathrm d\chi}\!\left(\frac{G}{G - 1}\right)\right|_0 \underbrace{H_{\rm s}(0)}_{=\,0}
+ \frac{G_0}{G_0 - 1}\,H'_{\rm s}(0)
= \frac{G_0}{G_0 - 1}\,H'_{\rm s}(0).
$$

Differentiating $H_{\rm s}(\chi) = A_{\rm p}[1 - (1 - \chi)^r] - P'_{\rm s,sat}\ln(1 - \chi)$ gives $H'_{\rm s}(\chi) = A_{\rm p} r(1 - \chi)^{r - 1} + P'_{\rm s,sat}/(1 - \chi)$, so $H'_{\rm s}(0) = A_{\rm p} r + P'_{\rm s,sat} = K_{\rm s,0}$. Dividing $W'_{\rm s}(0)$ by $G_0$ yields

$$
\boxed{
P_{\rm s,sat}^{\rm slope}
= \frac{A_{\rm p} r + P'_{\rm s,sat}}{G_0 - 1}
= \frac{K_{\rm s,0}}{G_0 - 1}.
}
\tag{16}
$$

*(Direct check in $P_{\rm s,in}$: differentiating the steady-state balance $\mathcal S(\mathcal G) = P_{\rm s,in}(e^{\mathcal G} - 1)$ with respect to $P_{\rm s,in}$ at $P_{\rm s,in} = 0$ gives $\mathcal S'(\mathcal G_0)(\mathrm d \mathcal G/\mathrm d P_{\rm s,in})_0 = e^{\mathcal G_0} - 1$, i.e., $-K_{\rm s,0}(\mathrm d \mathcal G/\mathrm d P_{\rm s,in})_0 = G_0 - 1$. Since $\mathrm d G/\mathrm d P_{\rm s,in} = G\,\mathrm d \mathcal G/\mathrm d P_{\rm s,in}$, this gives $(\mathrm d G/\mathrm d P_{\rm s,in})_0 = -G_0(G_0 - 1)/K_{\rm s,0} = -G_0/P_{\rm s,sat}^{\rm slope}$, matching the derivative of (1) at $P_{\rm s,in} = 0$.)*

**Half-gain ($3.01\ \mathrm{dB}$) saturation power ($X = 1/2$).** Setting $X = 1/2$ corresponds to $G = G_0/2$ ($d = \ln 2$, or $10\log_{10} 2 = 3.0103\ \mathrm{dB}$ compression). In (1), $G(P_{\rm s,in}) = G_0/2$ occurs precisely at $P_{\rm s,in} = P_{\rm s,sat}$. Provided $G_0 > 2$ (an amplifier with $G_0 \le 2$ reaches transparency $G = 1$ before its linear gain can halve), both (11) at $d = \ln 2$ and (15) at $X = 1/2$ give

$$
\boxed{
P_{\rm s,sat}^{1/2}
= \frac{A_{\rm p}\big(1 - 2^{-r}\big) + P'_{\rm s,sat}\ln 2}{G_0/2 - 1}
},
\qquad G_0 > 2.
\tag{17}
$$

(If a specification defines compression at exactly $3.000\ \mathrm{dB}$ rather than a factor of $2$, evaluate (15) at $X = 1 - 10^{-0.3} \simeq 0.49881$.)

### 5.2 Hierarchy of the three saturation power scales—and output saturation power

Equations (7), (16), and (17) clarify a frequent source of confusion in EDFA and EDWA modeling by separating three distinct quantities that all carry the name "saturation power":

- **Intrinsic cross-sectional saturation power $P'_{\rm s,sat} = h\nu_{\rm s} A_N/(\Gamma_{\rm s}\Sigma_{\rm s}\tau_2)$:** Set purely by transverse confinement, cross sections, and $\tau_2$ (typically $0.1\text{--}5\ \mathrm{mW}$), independent of pump power and device length $L$.
- **Pumped reservoir / 3 dB output saturation power ($\sim 10\text{--}500\ \mathrm{mW}$):** The restoring slope $K_{\rm s,0} = P'_{\rm s,sat} + q r P_{\rm p,out,0}$ and the **3 dB output saturation power** $P_{\rm s,out}^{1/2} \equiv W_{\rm s}(1/2) = (G_0/2)P_{\rm s,sat}^{1/2} = [G_0/(G_0 - 2)][A_{\rm p}(1 - 2^{-r}) + P'_{\rm s,sat}\ln 2]$ measure the power scale at the *output* of the amplifier. For $G_0 \gg 2$, $P_{\rm s,out}^{1/2} \simeq A_{\rm p}(1 - 2^{-r}) + P'_{\rm s,sat}\ln 2$ is virtually **independent of $G_0$** and grows linearly with residual pump power $P_{\rm p,out,0}$.
- **Amplifier input saturation power $P_{\rm s,sat}$ ($\sim \mathrm{\mu W}$ at high gain):** Dividing the output/restoring power scale by $G_0 - 1$ (or $G_0 - 2$) converts it to an *input* power. In a high-gain amplifier ($G_0 \sim 10^3\text{--}10^5$), $P_{\rm s,sat}$ can be orders of magnitude *smaller* than $P'_{\rm s,sat}$, while still scaling as $P_{\rm p,out,0}/G_0$ with pump power.

**Why the initial-slope and half-gain input scales differ.** When $G_0 \gg 2$ and pump absorption dominates over decay savings ($A_{\rm p}(1 - 2^{-r}) \gg P'_{\rm s,sat}\ln 2$), the ratio of (17) to (16) reduces to a universal function of $r$:

$$
\frac{P_{\rm s,sat}^{1/2}}{P_{\rm s,sat}^{\rm slope}}
\simeq \frac{2A_{\rm p}(1 - 2^{-r})/G_0}{A_{\rm p} r/G_0}
= \frac{2\big(1 - 2^{-r}\big)}{r}.
\tag{18}
$$

In the uniform-pump Rigrod limit ($r \to 0^+$), this ratio is $2\ln 2 \simeq 1.39$ ($1.42\ \mathrm{dB}$). At $r = 0.41$ (typical 1480 nm/1550 nm erbium cross sections), it is $1.21$ ($0.82\ \mathrm{dB}$): even under arbitrarily strong pumping, matching the initial slope at $P_{\rm s,in} = 0$ underestimates the input power required to halve the gain by $(1.21 - 1)/1.21 \simeq 17\%$. In this limit the two scales coincide only at $r = 1$ ($r > 1$ reverses the ordering, making $P_{\rm s,sat}^{1/2} < P_{\rm s,sat}^{\rm slope}$).

<img src="figures/replicate_note_saturation_scaling.png" alt="Small-signal gain, output-side and input saturation scales, and recovery time against launched pump power" width="100%">

**Figure 2.** The saturation scales of this section against launched pump power, for the lossless waveguide of Section 8.1 (vertical grey lines: 150 and 500 mW). (a) $G_0$ approaches the bleaching limit $e^{\mathcal G_\infty}$. (b) Output-side scales: the restoring slope $K_{\rm s,0}$, the 3 dB output saturation power $P_{\rm s,out}^{1/2}$ and the signal-equivalent residual pump $A_{\rm p}$, against the intrinsic $P'_{\rm s,sat}$. (c) The input saturation powers $P_{\rm s,sat}^{1/2}$ and $P_{\rm s,sat}^{\rm slope}$, the heuristic $A_{\rm p}/G_0$ of (14), and $z$-resolved values of $P_{\rm s,sat}^{1/2}$ (circles). (d) The recovery time $\tau_{\rm rec}$ falls below $\tau_2$ as the residual pump grows. Half-gain quantities require $G_0 > 2$, so they are drawn only above that point.

---

## 6. Exact gain error at fixed signal input power

To test how accurately $G_{\rm fit}(P_{\rm s,in}) = G_0/(1 + P_{\rm s,in}/P_{\rm s,sat})$ predicts the gain at the **same physical signal input power $P_{\rm s,in}$** for any chosen $P_{\rm s,sat} > 0$, set $C = G_0 P_{\rm s,sat}$. Parameterize the true steady-state curve by $\chi \in [0, 1 - 1/G_0)$, where the exact gain is $G(P_{\rm s,in}) = G_0(1 - \chi)$ and the exact input power is $P_{\rm s,in} = W_{\rm s}(\chi)/G(P_{\rm s,in}) = W_{\rm s}(\chi)/[G_0(1 - \chi)]$. Substituting $P_{\rm s,in}/P_{\rm s,sat} = W_{\rm s}(\chi)/[C(1 - \chi)]$ into $G_{\rm fit}(P_{\rm s,in})/G(P_{\rm s,in})$ gives

$$
\begin{aligned}
\frac{G_{\rm fit}(P_{\rm s,in})}{G(P_{\rm s,in})}
&= \frac{G_0}{1 + P_{\rm s,in}/P_{\rm s,sat}}\cdot\frac{1}{G_0(1 - \chi)}
 = \frac{1}{(1 - \chi)\!\left[1 + \dfrac{W_{\rm s}(\chi)}{C(1 - \chi)}\right]}\\
&= \frac{1}{1 - \chi + W_{\rm s}(\chi)/C}
 = \frac{1}{1 - \epsilon(\chi)},\\
\epsilon(\chi) &= \chi - \frac{W_{\rm s}(\chi)}{C},\\
\Delta_{\rm dB}(\chi)
&= 10\log_{10}\!\frac{G_{\rm fit}(P_{\rm s,in})}{G(P_{\rm s,in})}
 = -10\log_{10}\big[1 - \epsilon(\chi)\big].
\end{aligned}
\tag{19}
$$

Notice that $1 - \epsilon(\chi) = (1 - \chi) + W_{\rm s}(\chi)/C > 0$ holds everywhere on $[0, 1 - 1/G_0)$ for every $C > 0$, so $\Delta_{\rm dB}(\chi)$ is always finite. A positive error ($\epsilon > 0$, $\Delta_{\rm dB} > 0$) means $G_{\rm fit}(P_{\rm s,in}) > G(P_{\rm s,in})$ (the rational law overestimates the gain). Crucially, (19) converts the vertical gap between $W_{\rm s}(\chi)$ and the line $C\chi$ directly into the gain error at fixed $P_{\rm s,in}$, without requiring an outer root-find for $G(P_{\rm s,in})$.

### 6.1 Strict convexity for $0 < r \le 1$ and the location of peak error

For the standard C-band regime $0 < r \le 1$, differentiating $H_{\rm s}(\chi)$ in (12) twice gives

$$
\begin{aligned}
H'_{\rm s}(\chi) &= A_{\rm p} r(1 - \chi)^{r - 1} + \frac{P'_{\rm s,sat}}{1 - \chi} > 0,\\
H''_{\rm s}(\chi) &= A_{\rm p} r(1 - r)(1 - \chi)^{r - 2} + \frac{P'_{\rm s,sat}}{(1 - \chi)^2} > 0
\end{aligned}
$$

(strictly positive because $P'_{\rm s,sat} > 0$ and $A_{\rm p} r(1 - r) \ge 0$). Next write the pass-through multiplier in (12) as $J(\chi) = G/(G - 1) = 1 + 1/(G - 1)$ with $G(\chi) = G_0(1 - \chi) > 1$. Since $\mathrm d G/\mathrm d\chi = -G_0$,

$$
J'(\chi) = \frac{G_0}{(G - 1)^2} > 0,
\qquad
J''(\chi) = \frac{2 G_0^2}{(G - 1)^3} > 0.
$$

With $W_{\rm s}(\chi) = J(\chi)H_{\rm s}(\chi)$ and $H_{\rm s}(\chi) \ge 0$, every term in the first and second derivatives of $W_{\rm s}$ is nonnegative and $J H''_{\rm s} > 0$, establishing **strict convexity** on $[0, 1 - 1/G_0)$:

$$
W'_{\rm s}(\chi) = J' H_{\rm s} + J H'_{\rm s} > 0,
\qquad
W''_{\rm s}(\chi) = J'' H_{\rm s} + 2 J' H'_{\rm s} + J H''_{\rm s} > 0.
\tag{20}
$$

Strict convexity immediately determines the sign of the error for both standard fits when $0 < r \le 1$:

- **Initial-slope fit ($C = W'_{\rm s}(0)$):** A strictly convex curve lies strictly above its tangent line ($W_{\rm s}(\chi) > W'_{\rm s}(0)\chi$ for $\chi > 0$), so $\epsilon(\chi) < 0$ and **the initial-slope fit systematically underestimates the gain** at all $P_{\rm s,in} > 0$.
- **Endpoint secant fit ($C = C_X = W_{\rm s}(X)/X$):** A strictly convex curve lies strictly below its secant chord on $(0, X)$ ($W_{\rm s}(\chi) < C_X \chi$) and strictly above it for $\chi > X$, so **the endpoint fit slightly overestimates the gain inside $(0, X)$** ($\Delta_{\rm dB} > 0$), is exact at $\chi = 0$ and $\chi = X$, and underestimates the gain if extrapolated past $\chi = X$.

*(For $r > 1$, the first term of $H''_{\rm s}(\chi)$ is negative; in the high-gain, strongly pumped limit this makes $W_{\rm s}(\chi)$ concave so the error signs reverse, whereas in intermediate cases (19) and (20) can be evaluated directly.)*

For the secant fit $C = C_X$ with $0 < r \le 1$, we have $\epsilon(0) = \epsilon(X) = 0$ and $\epsilon''(\chi) = -W''_{\rm s}(\chi)/C_X < 0$. By the mean-value theorem and strict monotonicity of $W'_{\rm s}(\chi)$, $W'_{\rm s}(0) < C_X < W'_{\rm s}(X)$, so $\epsilon'(\chi) = 1 - W'_{\rm s}(\chi)/C_X$ has a **unique, bracketed root** $\chi_{\rm peak} \in (0, X)$ where $\epsilon(\chi)$—and hence $\Delta_{\rm dB}(\chi) = -10\log_{10}[1 - \epsilon(\chi)]$—attains its global maximum on $[0, X]$:

$$
\boxed{W'_{\rm s}(\chi_{\rm peak}) = C_X}.
\tag{21}
$$

In the high-gain, pump-dominated regime ($G_0(1 - X) \gg 1$ and $P'_{\rm s,sat} \ll A_{\rm p} r$) for any $r > 0$ ($r \ne 1$), $W_{\rm s}(\chi) \simeq A_{\rm p}[1 - (1 - \chi)^r]$ makes (21) solvable in closed form:

$$
\begin{aligned}
A_{\rm p} r(1 - \chi_{\rm peak})^{r - 1}
&= \frac{A_{\rm p}\big[1 - (1 - X)^r\big]}{X},\\
(1 - \chi_{\rm peak})^{r - 1}
&= \frac{1 - (1 - X)^r}{r X},\\
(1 - \chi_{\rm peak})^{1 - r}
&= \frac{r X}{1 - (1 - X)^r},\\
\chi_{\rm peak}
&= 1 - \left[\frac{r X}{1 - (1 - X)^r}\right]^{1/(1 - r)}.
\end{aligned}
$$

Notice that the pump power scale $A_{\rm p} = q P_{\rm p,out,0}$ **cancels completely**: both $\chi_{\rm peak}$ and the resulting peak dB error depend almost solely on $r$ and $X$. This explains why the maximum dB error of the rational fit is nearly invariant to pump power even as $P_{\rm s,sat}$ itself changes by orders of magnitude! For example, up to half gain ($X = 1/2$), this analytical limit gives $+0.191\ \mathrm{dB}$ peak error in the Rigrod limit ($r \to 0^+$, at $1.42\ \mathrm{dB}$ compression), $+0.1115\ \mathrm{dB}$ at $r = 0.4097$ (at $1.383\ \mathrm{dB}$ compression), and $0\ \mathrm{dB}$ at $r = 1$.

<img src="figures/replicate_note_universal_r.png" alt="Ratio of half-gain to initial-slope saturation power and peak half-gain fit error against r" width="100%">

**Figure 3.** The dependence on $r$ alone, with $r$ varied through $\Gamma_{\rm p}$ in the waveguide of Section 8.1. (a) $P_{\rm s,sat}^{1/2}/P_{\rm s,sat}^{\rm slope}$ against the limit (18). (b) The peak error of the half-gain fit on $[0, 3.01\ \mathrm{dB}]$ against the closed-form limit of this section. Markers: the full lumped model at 150 and 500 mW. The dashed line marks this waveguide, $r = 0.410$.

### 6.2 Closed-form error bound over the entire interval (valid for all $r > 0$)

Let $M = \max_{0 \le t \le X} |W''_{\rm s}(t)|$ and define the quadratic barrier $B(\chi) = M\chi(X - \chi)/(2 C_X)$ on $[0, X]$. (When $0 < r \le 1$, every term in $W''_{\rm s}(\chi)$ in (20) increases strictly with $\chi$, so $M = W''_{\rm s}(X)$ directly without searching over $t$.) Both auxiliary functions $B(\chi) + \epsilon(\chi)$ and $B(\chi) - \epsilon(\chi)$ vanish at $\chi = 0$ and $\chi = X$, and since $B''(\chi) = -M/C_X$ while $\epsilon''(\chi) = -W''_{\rm s}(\chi)/C_X$, their second derivatives satisfy

$$
\big(B \pm \epsilon\big)''(\chi) = \frac{-M \mp W''_{\rm s}(\chi)}{C_X} \le 0
$$

across $[0, X]$. Each function is therefore concave on $[0, X]$ and must lie on or above the zero chord joining its endpoints, proving $B(\chi) \pm \epsilon(\chi) \ge 0$, or $|\epsilon(\chi)| \le B(\chi)$. Since $\chi(X - \chi) \le X^2/4$ (attained at $\chi = X/2$), we obtain

$$
|\epsilon(\chi)|
\le B(\chi)
\le \frac{M X^2}{8 C_X} \equiv \eta,
\qquad
|\Delta_{\rm dB}(\chi)|
\le -10\log_{10}(1 - \eta)
\quad\text{whenever }\eta < 1.
\tag{22}
$$

To verify the dB inequality in (22) for both signs of $\epsilon$: $-\eta \le \epsilon \le \eta$ implies $1 - \eta \le 1 - \epsilon \le 1 + \eta$. When $\epsilon \ge 0$, $\Delta_{\rm dB} = -10\log_{10}(1 - \epsilon) \le -10\log_{10}(1 - \eta)$ directly; when $\epsilon < 0$, $|\Delta_{\rm dB}| = 10\log_{10}(1 - \epsilon) \le 10\log_{10}(1 + \eta) \le 10\log_{10}[(1 - \eta)^{-1}] = -10\log_{10}(1 - \eta)$ because $(1 - \eta)(1 + \eta) = 1 - \eta^2 \le 1$. Equation (22) holds for arbitrary $r > 0$ (including $r > 1$); when $0 < r \le 1$, solving (21) gives the exact, sharper peak error.

---

## 7. What changes with passive waveguide or fiber loss?

Sections 2–6 set passive propagation attenuation to zero—an excellent approximation for silica EDFAs ($\lesssim 0.01\ \mathrm{dB/m}$), but often too idealized for centimeter-scale integrated waveguides ($\sim 1\text{--}20\ \mathrm{dB/m}$). Separating lumped boundary losses from distributed propagation losses makes clear which parts of the formalism remain exact, where exact scalar closure breaks, and how to extend the closed-form curve when distributed loss is appreciable.

### 7.1 Lumped boundary losses (exact rescaling)

Passive coupling losses at facets, splices, or external WDM combiners outside the doped section ($0 \le z \le L$) leave the internal equations (3)–(22) **completely exact**. If the input pump, input signal, and output signal paths have passive power transmissions $T_{\rm p,in}, T_{\rm s,in}, T_{\rm s,out} \in (0, 1]$, one simply evaluates the internal model at $P_{\rm p,\Sigma} = T_{\rm p,in} P_{\rm p,ext}$ and maps to external port quantities via

$$
G_{\rm ext}(P_{\rm s,ext}) = T_{\rm s,in} T_{\rm s,out}\,G(T_{\rm s,in} P_{\rm s,ext}),
\qquad
G_{0,\rm ext} = T_{\rm s,in} T_{\rm s,out}\,G_0,
\qquad
P_{\rm s,sat,ext} = \frac{P_{\rm s,sat}}{T_{\rm s,in}}.
$$

### 7.2 Distributed passive loss: what remains exact and where scalar closure breaks

Now include distributed passive power attenuation coefficients $\alpha_{\rm p}, \alpha_{\rm s} \ge 0$ (in $\mathrm{m^{-1}}$, distinct from active ground-state erbium absorption $\alpha_{{\rm Er},\lambda} = \Gamma_\lambda N_0 \sigma_{\lambda,\rm a}$) inside the doped section, with single-pass passive loss depths $\ell_{\rm p} = \alpha_{\rm p} L$ and $\ell_{\rm s} = \alpha_{\rm s} L$ (in nepers). Passive scattering and background host absorption do not excite $\mathrm{Er^{3+}}$, so the population equation (3) is unchanged while the propagation equations (4) become

$$
\partial_z P_\lambda^+ = \big(g_\lambda - \alpha_\lambda\big)P_\lambda^+,
\qquad
\partial_z P_\lambda^- = -\big(g_\lambda - \alpha_\lambda\big)P_\lambda^-.
$$

Three parts of the lossless formalism continue to hold **with zero spatial approximation**:

1. **Straight-line diagnostic and error identity:** Equations (2) and (19) depend only on the terminal definition $G(P_{\rm s,in}) = P_{\rm s,out}/P_{\rm s,in}$ and $\chi = 1 - G/G_0$, so they remain exact.
2. **Pump transmission versus net signal gain:** Integrating $g_\lambda(z,t) - \alpha_\lambda$ across $[0, L]$ relates the **net** signal log gain $u(t) = \ln G(t) = \mathcal G(t) - \ell_{\rm s} = b_{\rm s}\bar n(t) - a_{\rm s} - \ell_{\rm s}$ and the **net** pump log transmission $u_{\rm p}(t) = \mathcal G_{\rm p}(t) - \ell_{\rm p}$ for *both* pump directions solely through $\bar n(t)$:

   $$
   u_{\rm p}(u) = r\big(u + \ell_{\rm s} - \mathcal G_\infty\big) - \ell_{\rm p},
   \qquad
   P_{\rm p,out}(u) = P_{\rm p,\Sigma} e^{u_{\rm p}(u)},
   \qquad
   P_{\rm s,out}(u) = P_{\rm s,in} e^u.
   $$

   Under any gain compression $d = u_0 - u = \mathcal G_0 - \mathcal G = \ln(G_0/G)$, the passive offsets cancel in the pump-transmission ratio, preserving $P_{\rm p,out}(u)/P_{\rm p,out,0} = e^{-r d} = (1 - \chi)^r$ identically. Stored excitation energy likewise remains an exact function of $u$: $h\nu_{\rm s}\mathcal N_2 = E_{\rm sat}(u + \ell_{\rm s} + a_{\rm s})$.
3. **Co- versus counter-pumped small-signal gain symmetry:** At zero injected signal ($P_{\rm s,in} = 0$), reflecting the coordinate $z \leftrightarrow L - z$ maps pure co-pumping ($P_{\rm p}^-(L) = 0$) onto pure counter-pumping ($P_{\rm p}^+(0) = 0$) with the exact same spatial average $\bar n$, so **pure co-pumping and pure counter-pumping yield strictly identical small-signal gain $G_0$** even when $\alpha_{\rm p}, \alpha_{\rm s} > 0$.

**Where exact scalar closure breaks.** Subtracting the backward from the forward propagation equation now gives

$$
\partial_z\big(P_\lambda^+ - P_\lambda^-\big) = \big(g_\lambda - \alpha_\lambda\big)\big(P_\lambda^+ + P_\lambda^-\big)
\quad\Longrightarrow\quad
g_\lambda\big(P_\lambda^+ + P_\lambda^-\big)
= \partial_z\big(P_\lambda^+ - P_\lambda^-\big) + \alpha_\lambda\big(P_\lambda^+ + P_\lambda^-\big).
$$

Only the active transition rate $g_\lambda(P_\lambda^+ + P_\lambda^-)$ exchanges quanta with the erbium ions. Substituting this identity into the spatial integral of (3), writing $P_{\rm p}(z) = P_{\rm p}^+(z) + P_{\rm p}^-(z)$, and denoting longitudinal averages by $\langle v\rangle = L^{-1}\int_0^L v(z)\,\mathrm d z$ yields the **exact integrated power balance**:

$$
\boxed{
E_{\rm sat}\dot u
= q\Big[P_{\rm p,\Sigma} - P_{\rm p,out}(u) - \ell_{\rm p}\langle P_{\rm p}\rangle\Big]
- P'_{\rm s,sat}(u + \ell_{\rm s} + a_{\rm s})
- \Big[P_{\rm s,in}(e^u - 1) + \ell_{\rm s}\langle P_{\rm s}^+\rangle\Big].
}
\tag{23}
$$

Equation (23) ceases to close in $u$ alone because $\langle P_{\rm p}\rangle$ and $\langle P_{\rm s}^+\rangle$ depend on *where* along $z$ photons are amplified or absorbed:

- **Signal-loss penalty:** A signal photon scattered near $z = L$ after substantial amplification already consumed many stimulated excitations, whereas one scattered near $z = 0$ consumed almost none.
- **Co- versus counter-pumped saturation asymmetry:** Because an amplified forward signal is strongest near the output end $z \approx L$, signal-induced inversion drop is concentrated near $z \approx L$. Under **co-pumping** ($P_{\rm p}$ launched at $z = 0$), pump light reaching $z \approx L$ has already suffered passive attenuation $e^{-\ell_{\rm p}}$ along the full guide, so absorbing extra pump near $z \approx L$ barely reduces $\ell_{\rm p}\langle P_{\rm p}\rangle$. Under **counter-pumping** ($P_{\rm p}$ launched at $z = L$), the fresh pump enters directly into the saturated region near $z \approx L$ and is harvested by erbium ions *before* passive attenuation $\alpha_{\rm p}$ can dissipate it along the rest of the guide—substantially reducing $\ell_{\rm p}\langle P_{\rm p}\rangle$ and raising $P_{\rm s,sat}$ by a factor of order $e^{\ell_{\rm p}}$ (Section 8.2 finds $1.91$–$1.92$, versus $e^{\ell_{\rm p}} = 2.29$), even though co- and counter-pumping share the exact same $G_0$.

### 7.3 Closed-form mean-profile extension for distributed passive loss

To obtain an analytic single-variable curve without solving a spatial boundary-value problem, approximate the local net gain coefficients $g_\lambda(z) - \alpha_\lambda$ by their exact spatial means ($u/L$ and $u_{\rm p}/L$) **only when evaluating the two passive-loss averages** $\langle P_{\rm s}^+\rangle$ and $\langle P_{\rm p}\rangle$ in (23). With $\zeta = z/L \in [0, 1]$ and the positive smooth auxiliary function

$$
F(\xi) = \int_0^1 e^{\xi\zeta}\,\mathrm d\zeta
= \begin{cases}
\dfrac{e^\xi - 1}{\xi}, & \xi \ne 0,\\[6pt]
1, & \xi = 0,
\end{cases}
\qquad
F'(\xi) = \begin{cases}
\dfrac{e^\xi - F(\xi)}{\xi}, & \xi \ne 0,\\[6pt]
\dfrac{1}{2}, & \xi = 0,
\end{cases}
$$

both $P_{\rm p}^+(0)\int_0^1 e^{u_{\rm p}\zeta}\,\mathrm d\zeta$ and $P_{\rm p}^-(L)\int_0^1 e^{u_{\rm p}(1 - \zeta)}\,\mathrm d\zeta$ share the same factor $F(u_{\rm p})$, giving $\langle P_{\rm p}\rangle \simeq P_{\rm p,\Sigma} F(u_{\rm p})$ and $\langle P_{\rm s}^+\rangle \simeq P_{\rm s,in} F(u)$. Because $e^u - 1 = u F(u)$ and $1 - e^{u_{\rm p}} = -u_{\rm p} F(u_{\rm p})$, the active signal and pump brackets in (23) combine without division-by-zero singularities at $u = 0$ or $u_{\rm p} = 0$:

$$
\begin{aligned}
P_{\rm s,in}(e^u - 1) + \ell_{\rm s}\langle P_{\rm s}^+\rangle
&\simeq u P_{\rm s,in} F(u) + \ell_{\rm s} P_{\rm s,in} F(u)
 = (u + \ell_{\rm s})F(u)\,P_{\rm s,in},\\
P_{\rm p,\Sigma} - P_{\rm p,out}(u) - \ell_{\rm p}\langle P_{\rm p}\rangle
&\simeq (-u_{\rm p} - \ell_{\rm p})P_{\rm p,\Sigma} F(u_{\rm p})
 = -\mathcal G_{\rm p}(u)\,P_{\rm p,\Sigma} F\big(u_{\rm p}(u)\big),
\end{aligned}
$$

where $-\mathcal G_{\rm p}(u) = r(\mathcal G_\infty - \ell_{\rm s} - u)$. Physical transparency of the *active* ions ($\mathcal G = u + \ell_{\rm s} = 0$) now corresponds to net passive transmission $u = -\ell_{\rm s}$ ($G = e^{-\ell_{\rm s}} < 1$): at net unit gain ($u = 0$, $G = 1$), the ions still supply positive stimulated power $\ell_{\rm s} P_{\rm s,in}$ to offset passive waveguide loss, and only as $P_{\rm s,in} \to \infty$ does $G(P_{\rm s,in}) \to e^{-\ell_{\rm s}}$. Setting $\dot u = 0$ yields the closed steady-state curve for $-\ell_{\rm s} < u \le u_0$:

$$
\boxed{
\begin{aligned}
\mathcal S_{\rm loss}(u)
&= q r\big(\mathcal G_\infty - \ell_{\rm s} - u\big)P_{\rm p,\Sigma} F\big(u_{\rm p}(u)\big)
 - P'_{\rm s,sat}(u + \ell_{\rm s} + a_{\rm s}),\\
P_{\rm s,in}(u)
&\simeq \frac{\mathcal S_{\rm loss}(u)}{(u + \ell_{\rm s})F(u)},
\end{aligned}
}
\tag{24}
$$

where the small-signal net log gain $u_0 = \ln G_0$ solves $\mathcal S_{\rm loss}(u_0) = 0$. Setting $\ell_{\rm p} = \ell_{\rm s} = 0$ reduces (24) identically to (11). Under this mean-profile closure (which naturally represents symmetric **bidirectional pumping**, lying between co- and counter-pumping), the output curve is $W_{\rm s}(\chi) = e^u P_{\rm s,in}(u)$ at $u = u_0 + \ln(1 - \chi)$, the half-gain input power is $P_{\rm s,sat}^{1/2} \simeq P_{\rm s,in}(u_0 - \ln 2)$, and differentiating $\mathcal S_{\rm loss}(u) = (u + \ell_{\rm s})F(u)P_{\rm s,in}$ at $P_{\rm s,in} = 0$ gives the closed-form initial-slope scale of the mean-profile model

$$
P_{\rm s,sat}^{\rm slope}
\simeq \frac{-\mathcal S'_{\rm loss}(u_0)}{(u_0 + \ell_{\rm s})F(u_0)}
= \frac{q r P_{\rm p,\Sigma}\big[F(u_{\rm p,0}) + \mathcal G_{\rm p,0} F'(u_{\rm p,0})\big] + P'_{\rm s,sat}}
       {(u_0 + \ell_{\rm s})F(u_0)}.
$$

---

## 8. Numerical example and standalone verification

### 8.1 Lossless baseline ($\alpha_{\rm p} = \alpha_{\rm s} = 0$)

Consider an illustrative heavily doped erbium waveguide section with internal powers and cross sections representative of integrated $1480\ \mathrm{nm}$-pumped $\mathrm{Er^{3+}}$ waveguides:

| Parameter | Value |
|---|---:|
| Pump and signal wavelengths, $(\lambda_{\rm p}, \lambda_{\rm s})$ | $1480\ \mathrm{nm}$ and $1550\ \mathrm{nm}$ |
| Length $L$ and peak ion concentration $N_0$ | $0.36\ \mathrm{m}$ and $3.25\times 10^{26}\ \mathrm{m^{-3}}$ |
| Effective doping area $A_N$ and lifetime $\tau_2$ | $3.0\ \mathrm{\mu m^2}$ and $3.0\ \mathrm{ms}$ |
| Modal overlap factors, $(\Gamma_{\rm p}, \Gamma_{\rm s})$ | $0.28$ and $0.28$ |
| Pump cross sections, $(\sigma_{\rm p,a}, \sigma_{\rm p,e})$ | $(3.60, 1.14)\times 10^{-25}\ \mathrm{m^2}$ |
| Signal cross sections, $(\sigma_{\rm s,a}, \sigma_{\rm s,e})$ | $(4.78, 6.79)\times 10^{-25}\ \mathrm{m^2}$ |

These parameters give optical depths $(a_{\rm p}, b_{\rm p}) = (11.7936, 15.5282)$ and $(a_{\rm s}, b_{\rm s}) = (15.6593, 37.9033)$, dimensionless ratios $r = 0.40968$ and $q = 0.95484$, pump-bleaching limit $\mathcal G_\infty = 13.1281$ ($57.014\ \mathrm{dB}$), saturation energy $E_{\rm sat} = 1.187\ \mathrm{\mu J}$, intrinsic cross-sectional saturation power $P'_{\rm s,sat} = 0.3956\ \mathrm{mW}$, and lossless signal-transparency pump threshold $P_{\rm p,th} = 6.518\ \mathrm{mW}$.

Solving the signal-free balance (9) once at each pump power, then evaluating (16), (17), and the exact peak-error condition (21) with the full $W_{\rm s}(\chi)$ from (12), yields:

| Quantity | $150\ \mathrm{mW}$ pump | $500\ \mathrm{mW}$ pump |
|---|---:|---:|
| Small-signal gain, $10\log_{10} G_0$ | $56.142\ \mathrm{dB}$ | $56.759\ \mathrm{dB}$ |
| Signal-free residual pump, $P_{\rm p,out,0}$ | $138.156\ \mathrm{mW}$ | $488.098\ \mathrm{mW}$ |
| Restoring slope, $K_{\rm s,0} = A_{\rm p} r + P'_{\rm s,sat}$ | $54.439\ \mathrm{mW}$ | $191.329\ \mathrm{mW}$ |
| Pumped recovery time, $\tau_{\rm rec} = E_{\rm sat}/K_{\rm s,0}$ | $21.80\ \mathrm{\mu s}$ | $6.20\ \mathrm{\mu s}$ |
| 3 dB output saturation power, $P_{\rm s,out}^{1/2} = W_{\rm s}(1/2)$ | $32.886\ \mathrm{mW}$ | $115.488\ \mathrm{mW}$ |
| Input saturation power from initial slope, $P_{\rm s,sat}^{\rm slope}$ | $0.13233\ \mathrm{\mu W}$ | $0.40354\ \mathrm{\mu W}$ |
| Input saturation power at half gain, $P_{\rm s,sat}^{1/2}$ | $0.15988\ \mathrm{\mu W}$ | $0.48715\ \mathrm{\mu W}$ |
| Peak error of half-gain fit over $[0, 3.01\ \mathrm{dB}]$ | $+0.11214\ \mathrm{dB}$ | $+0.11167\ \mathrm{dB}$ |
| True compression at that peak error | $1.3837\ \mathrm{dB}$ | $1.3833\ \mathrm{dB}$ |

**Signed gain error $\Delta_{\rm dB}$ evaluated at the same input power $P_{\rm s,in}$ (lossless baseline).** Each column holds $P_{\rm s,sat}$ fixed across all rows; the $6\ \mathrm{dB}$ row deliberately extrapolates the half-gain fit past its $[0, 3.0103\ \mathrm{dB}]$ matching interval:

| True compression | Slope fit, $150\ \mathrm{mW}$ | Half-gain fit, $150\ \mathrm{mW}$ | Slope fit, $500\ \mathrm{mW}$ | Half-gain fit, $500\ \mathrm{mW}$ |
|---|---:|---:|---:|---:|
| $1.000\ \mathrm{dB}$ | $-0.061\ \mathrm{dB}$ | $+0.104\ \mathrm{dB}$ | $-0.061\ \mathrm{dB}$ | $+0.104\ \mathrm{dB}$ |
| $3.000\ \mathrm{dB}$ | $-0.428\ \mathrm{dB}$ | $+0.001\ \mathrm{dB}$ | $-0.426\ \mathrm{dB}$ | $+0.001\ \mathrm{dB}$ |
| $10\log_{10} 2\ \mathrm{dB}$ | $-0.430\ \mathrm{dB}$ | $0$ | $-0.428\ \mathrm{dB}$ | $0$ |
| $6.000\ \mathrm{dB}$ | $-1.168\ \mathrm{dB}$ | $-0.517\ \mathrm{dB}$ | $-1.162\ \mathrm{dB}$ | $-0.514\ \mathrm{dB}$ |

<img src="figures/replicate_note_straight_line.png" alt="Signal output against gain reduction, normalized curve shapes for several r, and fit errors against compression" width="100%">

**Figure 4.** The straight-line diagnostic (2) for the lossless example. (a) $P_{\rm s,out}$ against $\chi$ from (12) at 150 and 500 mW, with the chord of the half-gain fit and $z$-resolved points. (b) Curve shapes normalized at $\chi = 1/2$ in the high-gain, pump-dominated limit, for several $r$. (c) Error (19) of the half-gain and initial-slope fits against true compression, with the values of the table above (markers); the 150 and 500 mW curves overlap. Shading marks the fitted range $\chi \le 1/2$.

### 8.2 Effect of distributed passive waveguide loss ($10\ \mathrm{dB/m}$, or $3.6\ \mathrm{dB}$ per pass)

Now turn on distributed background loss of $10\ \mathrm{dB/m}$ at both wavelengths ($\ell_{\rm p} = \ell_{\rm s} = 0.82893\ \mathrm{Np}$, or $3.600\ \mathrm{dB}$ over $L = 0.36\ \mathrm{m}$), comparing the closed-form mean-profile model (24) against exact $z$-resolved steady-state propagation solves for co-pumping ($P_{\rm p}^+(0) = P_{\rm p,\Sigma}$), symmetric bidirectional pumping ($P_{\rm p}^+(0) = P_{\rm p}^-(L) = P_{\rm p,\Sigma}/2$), and counter-pumping ($P_{\rm p}^-(L) = P_{\rm p,\Sigma}$):

| Pump & model | $10\log_{10} G_0$ | $P_{\rm s,sat}^{\rm slope}$ | $P_{\rm s,sat}^{1/2}$ | Peak error of $P_{\rm s,sat}^{1/2}$ fit on $[0, 3.01\ \mathrm{dB}]$ |
|---|---:|---:|---:|---:|
| **$150\ \mathrm{mW}$, mean-profile scalar (24)** | $52.122\ \mathrm{dB}$ | $0.20839\ \mathrm{\mu W}$ | $0.25597\ \mathrm{\mu W}$ | $+0.12187\ \mathrm{dB}$ |
| $150\ \mathrm{mW}$, exact spatial co-pumped | $52.031\ \mathrm{dB}$ | $0.14316\ \mathrm{\mu W}$ | $0.17314\ \mathrm{\mu W}$ | $+0.11274\ \mathrm{dB}$ |
| $150\ \mathrm{mW}$, exact spatial bidirectional ($50/50$) | $52.120\ \mathrm{dB}$ | $0.21600\ \mathrm{\mu W}$ | $0.25583\ \mathrm{\mu W}$ | $+0.10068\ \mathrm{dB}$ |
| $150\ \mathrm{mW}$, exact spatial counter-pumped | $52.031\ \mathrm{dB}$ | $0.28372\ \mathrm{\mu W}$ | $0.33042\ \mathrm{\mu W}$ | $+0.09078\ \mathrm{dB}$ |
| **$500\ \mathrm{mW}$, mean-profile scalar (24)** | $53.038\ \mathrm{dB}$ | $0.60177\ \mathrm{\mu W}$ | $0.73804\ \mathrm{\mu W}$ | $+0.12095\ \mathrm{dB}$ |
| $500\ \mathrm{mW}$, exact spatial co-pumped | $53.015\ \mathrm{dB}$ | $0.41255\ \mathrm{\mu W}$ | $0.49817\ \mathrm{\mu W}$ | $+0.11183\ \mathrm{dB}$ |
| $500\ \mathrm{mW}$, exact spatial bidirectional ($50/50$) | $53.038\ \mathrm{dB}$ | $0.62228\ \mathrm{\mu W}$ | $0.73523\ \mathrm{\mu W}$ | $+0.09927\ \mathrm{dB}$ |
| $500\ \mathrm{mW}$, exact spatial counter-pumped | $53.015\ \mathrm{dB}$ | $0.82335\ \mathrm{\mu W}$ | $0.95499\ \mathrm{\mu W}$ | $+0.08831\ \mathrm{dB}$ |

Three physical lessons stand out from this comparison:

1. **Co- versus counter-pumping split in $P_{\rm s,sat}$ at identical $G_0$:** As predicted in Section 7.2, co-pumping and counter-pumping have *identical* small-signal gains ($52.031\ \mathrm{dB}$ at $150\ \mathrm{mW}$; $53.015\ \mathrm{dB}$ at $500\ \mathrm{mW}$), yet counter-pumping nearly **doubles** $P_{\rm s,sat}^{1/2}$ ($0.330$ vs. $0.173\ \mathrm{\mu W}$, and $0.955$ vs. $0.498\ \mathrm{\mu W}$) because saturated ions near $z \approx L$ harvest the counter-launched pump before passive waveguide loss $\alpha_{\rm p}$ can attenuate it.
2. **Accuracy of the closed-form mean-profile reduction (24):** Equation (24) reproduces the exact bidirectionally pumped $G_0$ to about $0.002\ \mathrm{dB}$ and $P_{\rm s,sat}^{1/2}$ within $0.4\%$ without a spatial ODE solve. Its initial-slope scale is less accurate ($3.5\%$ low at $150\ \mathrm{mW}$ and $3.3\%$ low at $500\ \mathrm{mW}$), and its peak fit error exceeds the exact bidirectional value by about $0.02\ \mathrm{dB}$ ($+0.122$ versus $+0.101\ \mathrm{dB}$ at $150\ \mathrm{mW}$).
3. **Robustness of the rational gain law (1) under passive loss:** Across all three exact spatial pump configurations, the half-gain rational fit keeps the maximum gain error over $[0, 3.01\ \mathrm{dB}]$ at or below **$0.113\ \mathrm{dB}$** (and down to **$0.088\ \mathrm{dB}$** for counter-pumping).

<img src="figures/replicate_note_passive_loss.png" alt="Gain curves and half-gain fit errors with 10 dB/m loss for three pumping schemes and the mean-profile closure" width="100%">

**Figure 5.** Distributed loss of $10\ \mathrm{dB/m}$ at $P_{\rm p,\Sigma} = 150\ \mathrm{mW}$. (a) Gain curves for co-, counter- and bidirectional pumping, with their half-gain points (open markers); co- and counter-pumping share $G_0$ but not $P_{\rm s,sat}^{1/2}$. (b) Error of each half-gain fit against true compression, with the mean-profile closure (24).

*(Remark on ASE and ion quenching in long, high-gain waveguides:)* Even with $3.6\ \mathrm{dB}$ passive loss, a $52\text{--}53\ \mathrm{dB}$ small-signal gain remains high enough that, in an actual $36\ \mathrm{cm}$ heavily doped waveguide, bidirectional ASE self-saturation and pair-induced quenching further reduce the realized small-signal gain and raise $P_{\rm s,sat}$. The $z$-resolved model of Section 12 includes both. With ASE in one $40\ \mathrm{nm}$ band (both polarizations) and $n_{\rm pairs} = 0.1$ (Section 10), the settings of Figure 6, the waveguide of the table above gives:

| Pump & scheme, with ASE and pairs | $10\log_{10} G_0$ | $P_{\rm s,sat}^{1/2}$ | Peak error of $P_{\rm s,sat}^{1/2}$ fit on $[0, 3.01\ \mathrm{dB}]$ |
|---|---:|---:|---:|
| $150\ \mathrm{mW}$, co-pumped | $37.638\ \mathrm{dB}$ | $4.348\ \mathrm{\mu W}$ | $+0.042\ \mathrm{dB}$ |
| $150\ \mathrm{mW}$, bidirectional ($50/50$) | $38.933\ \mathrm{dB}$ | $6.211\ \mathrm{\mu W}$ | $+0.010\ \mathrm{dB}$ |
| $150\ \mathrm{mW}$, counter-pumped | $37.638\ \mathrm{dB}$ | $10.664\ \mathrm{\mu W}$ | $+0.025\ \mathrm{dB}$ |
| $500\ \mathrm{mW}$, co-pumped | $42.209\ \mathrm{dB}$ | $4.976\ \mathrm{\mu W}$ | $+0.055\ \mathrm{dB}$ |
| $500\ \mathrm{mW}$, bidirectional ($50/50$) | $43.083\ \mathrm{dB}$ | $7.572\ \mathrm{\mu W}$ | $+0.032\ \mathrm{dB}$ |
| $500\ \mathrm{mW}$, counter-pumped | $42.209\ \mathrm{dB}$ | $12.510\ \mathrm{\mu W}$ | $+0.037\ \mathrm{dB}$ |

ASE causes most of the drop. Alone, it lowers the co- and counter-pumped $G_0$ from $52.031$ to $40.084\ \mathrm{dB}$ at $150\ \mathrm{mW}$ and from $53.015$ to $45.064\ \mathrm{dB}$ at $500\ \mathrm{mW}$; the pairs alone lower it to $46.257$ and $47.513\ \mathrm{dB}$. With both, the ASE leaving the two ends without signal is about twice the residual pump at $150\ \mathrm{mW}$ ($30\text{--}37$ against $15\text{--}17\ \mathrm{mW}$) and about equal to it at $500\ \mathrm{mW}$ ($75\text{--}88$ against $76\text{--}82\ \mathrm{mW}$). Together, the two processes raise $P_{\rm s,sat}^{1/2}$ 24- to 32-fold at $150\ \mathrm{mW}$ and 10- to 13-fold at $500\ \mathrm{mW}$. Co- and counter-pumping still share $G_0$, and the counter- to co-pumped ratio of $P_{\rm s,sat}^{1/2}$ grows to $2.45$ ($2.51$ at $500\ \mathrm{mW}$). The half-gain fit stays within $0.06\ \mathrm{dB}$, closer than without ASE, because an injected signal grows partly at the expense of the ASE, which straightens $W_{\rm s}(\chi)$ (Figure 6 and Section 11.4). These numbers rest on the one-band ASE model; a spectrally resolved ASE would shift them. In moderate-gain ($15\text{--}25\ \mathrm{dB}$) EDFAs or shorter waveguides, where ASE depletion is minor, the models above apply directly.

### 8.3 Standalone Python verification (lossless and distributed-loss benchmarks)

The script below uses **only the Python standard library** and finishes in about one second on a desktop computer. It verifies all lossless tables and curve-error identities (Part 1), evaluates the closed-form distributed-loss approximation (24), and integrates the exact $z$-resolved steady-state propagation equations via fourth-order Runge–Kutta shooting for co-, bidirectional-, and counter-pumping (Part 2). Built-in assertions check that every spatial solution satisfies the exact integrated photon/power balance (23) and collapses onto the lossless scalar reduction for all pump splits when $\ell_{\rm p} = \ell_{\rm s} = 0$.

```python
from math import exp, expm1, log, log1p, log10

def root(fun, a, b, tol=1e-13):
    """Bracketed secant/bisection (Dekker-Brent) root finder, stdlib only."""
    fa, fb = fun(a), fun(b)
    assert (fa <= 0.0 <= fb) or (fb <= 0.0 <= fa)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    c, fc = a, fa
    d = e = b - a
    for _ in range(100):
        if (fb > 0.0) == (fc > 0.0):
            c, fc = a, fa
            d = e = b - a
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol1 = 2e-16 * abs(b) + 0.5 * tol
        xm = 0.5 * (c - b)
        if abs(xm) <= tol1 or fb == 0.0:
            return b
        if abs(e) >= tol1 and abs(fa) > abs(fb):
            s = fb / fa
            if a == c:
                p, q_ = 2.0 * xm * s, 1.0 - s
            else:
                q_, r_ = fa / fc, fb / fc
                p = s * (2.0 * xm * q_ * (q_ - r_) - (b - a) * (r_ - 1.0))
                q_ = (q_ - 1.0) * (r_ - 1.0) * (s - 1.0)
            if p > 0.0:
                q_ = -q_
            p = abs(p)
            if 2.0 * p < min(3.0 * xm * q_ - abs(tol1 * q_), abs(e * q_)):
                e, d = d, p / q_
            else:
                d = e = xm
        else:
            d = e = xm
        a, fa = b, fb
        b += d if abs(d) > tol1 else (tol1 if xm > 0.0 else -tol1)
        fb = fun(b)
    return b

def F(w):
    return expm1(w) / w if abs(w) > 1e-8 else 1.0 + w / 2.0 + w * w / 6.0

def Fprime(w):
    return (exp(w) - F(w)) / w if abs(w) > 1e-6 else 0.5 + w / 3.0 + w * w / 8.0

# SI units throughout. Cross-section pairs are (absorption, emission).
h, c = 6.62607015e-34, 299792458.0
lp, ls = 1480e-9, 1550e-9
npump, ns = c / lp, c / ls
L, N, area, tau = 0.36, 3.25e26, 3e-12, 3e-3
Gp, Gs = 0.28, 0.28  # modal overlaps
pa, pe = 3.60e-25, 1.14e-25
sa, se = 4.78e-25, 6.79e-25
a, b = L * Gs * N * sa, L * Gs * N * (sa + se)
ap, bp = L * Gp * N * pa, L * Gp * N * (pa + pe)
q, r = lp / ls, bp / b
ginf = b * pa / (pa + pe) - a
Esat = h * ns * area / (Gs * (sa + se))
Pprime = Esat / tau  # intrinsic saturation power P'_s,sat in W

def max_on_interval(fn, lo, hi):
    gr = (5.0 ** 0.5 - 1.0) / 2.0
    x1, x2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
    f1, f2 = fn(x1), fn(x2)
    for _ in range(32):
        if f1 < f2:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + gr * (hi - lo)
            f2 = fn(x2)
        else:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - gr * (hi - lo)
            f1 = fn(x1)
    xm = 0.5 * (lo + hi)
    return xm, fn(xm)

# Part 1: Exact lossless scalar reduction
def check_lossless(pump):
    def supply(g):
        return -q * pump * expm1(r * (g - ginf)) - Pprime * (g + a)

    g0 = root(supply, 0.0, ginf)
    G0 = exp(g0)
    residual = pump * exp(r * (g0 - ginf))
    A = q * residual
    K0 = A * r + Pprime
    tau_rec = Esat / K0
    assert G0 > 2 and 0 < r <= 1

    def H(x):
        return -A * expm1(r * log1p(-x)) - Pprime * log1p(-x)

    def W(x):
        G = G0 * (1 - x)
        return G * H(x) / (G - 1)

    def Wprime(x):
        G = G0 * (1 - x)
        Hp = A * r * (1 - x) ** (r - 1) + Pprime / (1 - x)
        return G0 * H(x) / (G - 1) ** 2 + G * Hp / (G - 1)

    slope = K0 / (G0 - 1)
    half = (A * (1 - 2 ** (-r)) + Pprime * log(2)) / (G0 / 2 - 1)
    pout_half = W(0.5)
    C = 2 * pout_half
    assert abs(C / G0 - half) < 1e-12 * half
    peak = root(lambda x: Wprime(x) - C, 0.0, 0.5)

    def error(x, scale):
        G = G0 * (1 - x)
        P = W(x) / G
        assert abs(supply(log(G)) - P * (G - 1)) < 1e-12 * pump
        direct = 10 * log10((G0 / (1 + P / scale)) / G)
        via_curve = -10 * log10(1 - x + W(x) / (G0 * scale))
        assert abs(direct - via_curve) < 1e-11
        return direct

    print(f"=== Lossless scalar: pump = {1e3*pump:.0f} mW ===")
    print("Gain (dB), residual (mW), K0 (mW):",
          10 * log10(G0), 1e3 * residual, 1e3 * K0)
    print("Recovery time (us), 3 dB output sat power (mW):",
          1e6 * tau_rec, 1e3 * pout_half)
    print("Slope and half-gain input powers (uW):", 1e6 * slope, 1e6 * half)
    print("Peak compression and error (dB):",
          -10 * log10(1 - peak), error(peak, half))
    print("Compression, slope error, half-gain error (dB)")
    for D in (1.0, 3.0, 10 * log10(2), 6.0):
        x = 1 - 10 ** (-D / 10)
        print(D, error(x, slope), error(x, half))
    return g0, half

# Part 2: Distributed passive loss (closed-form Eq. (24) vs. exact 1D spatial ODEs)
def spatial_propagate(pump, Pin, ellp, ells, split=0.5, steps=200):
    pp_f0, pp_bL = split * pump, (1.0 - split) * pump
    dx = 1.0 / steps

    def march(up_total):
        # Since d(ln Pp-)/dx = -d(ln Pp+)/dx, Pp-(x) = Pp-(0)*exp(-lp_f(x)).
        pp_b0 = pp_bL * exp(up_total)
        lp_v = us_v = avg_pp = avg_ps = 0.0

        def deriv(lp_x, us_x):
            pp = pp_f0 * exp(lp_x) + pp_b0 * exp(-lp_x)
            ps = Pin * exp(us_x)
            phip = Gp * pp / (h * npump * area)
            phis = Gs * ps / (h * ns * area)
            f = (pa * phip + sa * phis) / (1.0 / tau + (pa + pe) * phip + (sa + se) * phis)
            return bp * f - ap - ellp, b * f - a - ells, pp, ps

        for _ in range(steps):
            k1p, k1s, pp1, ps1 = deriv(lp_v, us_v)
            k2p, k2s, pp2, ps2 = deriv(lp_v + 0.5 * dx * k1p, us_v + 0.5 * dx * k1s)
            k3p, k3s, pp3, ps3 = deriv(lp_v + 0.5 * dx * k2p, us_v + 0.5 * dx * k2s)
            k4p, k4s, pp4, ps4 = deriv(lp_v + dx * k3p, us_v + dx * k3s)
            lp_v += (dx / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
            us_v += (dx / 6.0) * (k1s + 2 * k2s + 2 * k3s + k4s)
            avg_pp += (dx / 6.0) * (pp1 + 2 * pp2 + 2 * pp3 + pp4)
            avg_ps += (dx / 6.0) * (ps1 + 2 * ps2 + 2 * ps3 + ps4)
        return lp_v, us_v, avg_pp, avg_ps

    if split == 1.0:
        up, u, avg_pp, avg_ps = march(0.0)
    else:
        up_sol = root(lambda up: up - march(up)[0], -ap - ellp, -ellp)
        up, u, avg_pp, avg_ps = march(up_sol)

    # Assert exact integrated balance Eq. (23) and pump-gain relation
    lhs = Pin * expm1(u) + ells * avg_ps
    rhs = q * (pump * (1.0 - exp(up)) - ellp * avg_pp) - Pprime * (u + ells + a)
    assert abs(lhs - rhs) < 1e-8 * pump
    assert abs(up - (r * (u + ells - ginf) - ellp)) < 1e-11
    return u

def check_passive_loss(pump, loss_db_m=10.0):
    ell = L * loss_db_m * log(10.0) / 10.0  # 3.6 dB for L = 0.36 m

    def supply_loss(u):
        gp = r * (u + ell - ginf)
        return q * pump * (-gp) * F(gp - ell) - Pprime * (u + ell + a)

    u0_m = root(supply_loss, -ell, ginf - ell)
    gp0 = r * (u0_m + ell - ginf)
    up0 = gp0 - ell
    K0_m = q * r * pump * (F(up0) + gp0 * Fprime(up0)) + Pprime
    pslope_m = K0_m / ((u0_m + ell) * F(u0_m))
    P_of_u = lambda u: supply_loss(u) / ((u + ell) * F(u))
    phalf_m = P_of_u(u0_m - log(2.0))
    W_m = lambda x: 0.0 if x == 0.0 else exp(u0_m + log1p(-x)) * P_of_u(u0_m + log1p(-x))
    C_m = 2.0 * W_m(0.5)
    _, peak_err_m = max_on_interval(lambda x: -10 * log10(1 - x + W_m(x) / C_m), 0.0, 0.5)

    print(f"=== Distributed loss ({loss_db_m:.0f} dB/m = {10*ell/log(10):.1f} dB): pump = {1e3*pump:.0f} mW ===")
    print(f"  Mean-profile Eq.(24) : G0={10*u0_m/log(10):.3f} dB, P_slope={1e6*pslope_m:.5f} uW, P_half={1e6*phalf_m:.5f} uW, peak_err={peak_err_m:+.5f} dB")

    for label, sp in (("Co-pumped (s=1)", 1.0), ("Bidirectional (s=0.5)", 0.5), ("Counter-pumped (s=0)", 0.0)):
        u0_s = spatial_propagate(pump, 0.0, ell, ell, split=sp)
        G0_s = exp(u0_s)
        phalf_s = root(lambda P: (u0_s - spatial_propagate(pump, P, ell, ell, split=sp)) - log(2.0),
                       0.0, 3.0 * phalf_m)
        eps = 1e-5 * phalf_s
        d1 = u0_s - spatial_propagate(pump, eps, ell, ell, split=sp)
        d2 = u0_s - spatial_propagate(pump, 2 * eps, ell, ell, split=sp)
        pslope_s = (2.0 * eps) / (4.0 * d1 - d2)
        _, peak_err_s = max_on_interval(
            lambda P: 10.0 * log10((G0_s / (1.0 + P / phalf_s)) / exp(spatial_propagate(pump, P, ell, ell, split=sp))),
            0.0, phalf_s,
        )
        print(f"  Spatial {label:21s}: G0={10*u0_s/log(10):.3f} dB, P_slope={1e6*pslope_s:.5f} uW, P_half={1e6*phalf_s:.5f} uW, peak_err={peak_err_s:+.5f} dB")

for pump in (0.150, 0.500):
    g0_ideal, ph_ideal = check_lossless(pump)
    for sp in (1.0, 0.5, 0.0):
        assert abs(spatial_propagate(pump, ph_ideal, 0.0, 0.0, split=sp) - (g0_ideal - log(2.0))) < 1e-8
    check_passive_loss(pump, loss_db_m=10.0)
```

---

## 9. Practical modeling guide for erbium waveguides and fibers

- **Small-signal perturbations and transient recovery near $P_{\rm s,in} = 0$:** In low-loss fibers and waveguides, use $P_{\rm s,sat}^{\rm slope} = K_{\rm s,0}/(G_0 - 1)$ from (16) for the initial saturation slope and $\tau_{\rm rec} = E_{\rm sat}/K_{\rm s,0}$ for the pump-accelerated gain recovery time. A steady-state gain-versus-power curve separates $P'_{\rm s,sat}$ from the pump-restoring term $A_{\rm p} r$ only through the curvature terms of (12), so the separation is poorly conditioned in practice. An independent measurement, such as the pump-off lifetime $\tau_2$, the recovery time $\tau_{\rm rec}$, or the residual pump $P_{\rm p,out,0}$, is needed to pin down $P'_{\rm s,sat}$; obtaining $\tau_2$ from $P'_{\rm s,sat}$ also requires $E_{\rm sat}$.
- **Steady-state gain over a specified compression window $[0, D_{\max}]$:** Use the endpoint-matched scale $P_{\rm s,sat}^{[X]}$ in (15) (or $P_{\rm s,sat}^{1/2}$ in (17) for a $3\ \mathrm{dB}$ window) and evaluate (19) or (21) to verify the interior accuracy. When distributed passive waveguide loss is appreciable ($\ell_\lambda = \alpha_\lambda L \gtrsim 0.1$), use (24) for bidirectionally pumped sections or a 1D spatial solve when distinguishing co- from counter-pumped saturation powers.
- **Deep saturation ($G \to 1$ or $e^{-\ell_{\rm s}}$), pulse/comb amplification, or slow transients:** Do not extrapolate (1) toward active transparency, where $G_{\rm fit} \to 0$ whereas the physical gain approaches $1$ (or $e^{-\ell_{\rm s}}$ with passive loss). Instead, use the steady-state parameterizations (11) or (24), or integrate the reservoir ODE (8) (with multi-line photon extraction when amplifying WDM channels or electro-optic/Kerr combs).
- **Real waveguides and fibers with passive loss, ASE, or concentration quenching:** Distributed background attenuation ($\alpha_\lambda$ in integrated waveguides), strong bidirectional ASE (in $>20\text{--}25\ \mathrm{dB}$ EDFAs and EDWAs, where signal injection redirects power previously consumed by ASE), and nonlinear ion-ion decay (cooperative upconversion, CUP, $\propto n^2$, and pair-induced quenching, PIQ, at high $N_0$; Section 10) break the exact spatial closure of (8) because the spatial integrals no longer depend solely on $\bar n$ and co- versus counter-pumping cease to be equivalent under saturation. **Even when the scalar two-level reduction fails, the straight-line diagnostic (2) and the exact error identity (19) remain completely valid:** measure or simulate $G(P_{\rm s,in})$ at fixed pump power with background ASE subtracted from the signal channel, determine $G_0 = \lim_{P_{\rm s,in}\to 0^+} G(P_{\rm s,in})$, plot $P_{\rm s,out}$ linearly against $\chi = 1 - G/G_0$, set $P_{\rm s,sat}^{[X]} = P_{\rm s,out}(X)/(G_0 X)$, and read off the exact dB fit error across $[0, X]$ directly from $\Delta_{\rm dB}(\chi) = -10\log_{10}[1 - \chi + P_{\rm s,out}(\chi)/(G_0 P_{\rm s,sat}^{[X]})]$.

<img src="figures/replicate_note_beyond_ideal.png" alt="Straight-line diagnostic and half-gain fit errors with upconversion, paired ions or ASE" width="100%">

**Figure 6.** Processes outside the closed form, switched on one at a time in the Section 8.1 waveguide (co-pumped, lossless, 150 mW): cooperative upconversion ($C_{\rm up} = 3\times 10^{-24}\ \mathrm{m^3/s}$), ion pairs with $n_{\rm pairs} = 0.1$ (Section 10), or ASE in one 40 nm band. (a) The straight-line diagnostic, normalized to $P_{\rm s,out}^{1/2}$. (b) Error (19) of each half-gain fit. The scalar reduction no longer holds, but the diagnostic and (19) apply unchanged to the computed curves. ASE lowers $G_0$ from 56.1 to 43.0 dB and the peak error from 0.112 to 0.048 dB.

---

## 10. Pair-induced quenching and ion clusters

At high erbium concentration, a residual loss often remains at the pump and signal wavelengths that no pump power bleaches, larger than cooperative upconversion (CUP) alone predicts. The quasi-phenomenological pair-induced quenching (PIQ) model of Delevaque *et al.* explains it by dividing the ions into isolated ions and closely spaced pairs. A fraction $n_{\rm pairs}$ of all ions belongs to pairs, so the pair density is $n_{\rm pairs}N_0/2$. Within a pair at most one ion is stored in the excited manifold. The partner of an excited ion can still absorb, but the absorbed energy is dissipated at once by nonradiative transfer, which returns the pair to one excitation; this absorption adds no stored excitation and acts as a parasitic loss. The same rule extends to clusters of $m > 2$ ions (Quimby *et al.*; An *et al.*), a fraction $n_{\rm cluster}$ of all ions with cluster density $n_{\rm cluster}N_0/m$: at most one ion per cluster occupies level 2 and can emit, while every ground-state ion of the cluster keeps its absorption cross section. Pairs are the case $m = 2$.

Write $N_{1,\rm s} + N_{2,\rm s} = (1 - n_{\rm pairs} - n_{\rm cluster})N_0$ for the isolated ions (the subscript s marks single ions here), $N_{1,\rm p} + N_{2,\rm p} = n_{\rm pairs}N_0/2$ for pairs holding no and one excited ion, and $N_{1,\rm c} + N_{2,\rm c} = n_{\rm cluster}N_0/m$ for clusters. With the decay rate $\Gamma_{21} = 1/\tau_2$ and the fluxes $\phi_\lambda$ of (3), the rate equations become

$$
\begin{aligned}
\partial_t N_{2,\rm s} &= -\Gamma_{21}N_{2,\rm s} + \sum_\lambda \phi_\lambda\big(\sigma_{\lambda,\rm a}N_{1,\rm s} - \sigma_{\lambda,\rm e}N_{2,\rm s}\big),\\
\partial_t N_{2,\rm p} &= -\Gamma_{21}N_{2,\rm p} + \sum_\lambda \phi_\lambda\big(2\sigma_{\lambda,\rm a}N_{1,\rm p} - \sigma_{\lambda,\rm e}N_{2,\rm p}\big),\\
\partial_t N_{2,\rm c} &= -\Gamma_{21}N_{2,\rm c} + \sum_\lambda \phi_\lambda\big(m\sigma_{\lambda,\rm a}N_{1,\rm c} - \sigma_{\lambda,\rm e}N_{2,\rm c}\big),
\end{aligned}
\tag{25}
$$

where the factors 2 and $m$ count the ions of an unexcited pair or cluster that can absorb. The local gain coefficient counts every excited ion as an emitter and every ground-state ion as an absorber:

$$
g_\lambda = \Gamma_\lambda\Big[\sigma_{\lambda,\rm e}\big(N_{2,\rm s} + N_{2,\rm p} + N_{2,\rm c}\big)
- \sigma_{\lambda,\rm a}\big(N_{1,\rm s} + 2N_{1,\rm p} + N_{2,\rm p} + mN_{1,\rm c} + (m - 1)N_{2,\rm c}\big)\Big].
\tag{26}
$$

This keeps the form of (4), with $N_0 n_2$ and $N_0 n_1$ now the densities of all excited and all ground-state ions. With the absorption and emission rates per ion $R_{\rm a} = \sum_\lambda \sigma_{\lambda,\rm a}\phi_\lambda$ and $R_{\rm e} = \sum_\lambda \sigma_{\lambda,\rm e}\phi_\lambda$, the steady state of (25) is

$$
N_{2,\rm s} = \frac{R_{\rm a}(1 - n_{\rm pairs} - n_{\rm cluster})N_0}{\Gamma_{21} + R_{\rm a} + R_{\rm e}},
\qquad
N_{2,\rm p} = \frac{R_{\rm a}\,n_{\rm pairs}N_0}{\Gamma_{21} + 2R_{\rm a} + R_{\rm e}},
\qquad
N_{2,\rm c} = \frac{R_{\rm a}\,n_{\rm cluster}N_0}{\Gamma_{21} + mR_{\rm a} + R_{\rm e}}.
\tag{27}
$$

Under one strong field of cross sections $\sigma_{\rm a}$ and $\sigma_{\rm e}$ ($\phi\sigma_{\rm a} \gg \Gamma_{21}$), the isolated ions bleach to transparency, while the clusters keep a loss that no intensity removes:

$$
g(\phi \to \infty) = -\Gamma\,n_{\rm cluster}N_0\,(m - 1)\,\frac{\sigma_{\rm a}^2}{m\sigma_{\rm a} + \sigma_{\rm e}},
\tag{28}
$$

and the pairs likewise, with $m = 2$ and $n_{\rm pairs}$. The residual loss grows with $m$, because more ions per cluster absorb while only one can be excited. In an amplifier the pump sets the cluster populations and the signal sees them. Under a strong pump alone, each clustered ion is excited with probability $\sigma_{\rm p,a}/(m\sigma_{\rm p,a} + \sigma_{\rm p,e})$, and the clusters add to the signal the loss coefficient

$$
\Gamma_{\rm s}\,n_{\rm cluster}N_0\left[\sigma_{\rm s,a} - (\sigma_{\rm s,a} + \sigma_{\rm s,e})\,\frac{\sigma_{\rm p,a}}{m\sigma_{\rm p,a} + \sigma_{\rm p,e}}\right].
\tag{29}
$$

As $m \to \infty$, $N_{2,\rm c} \to 0$: the clustered ions are never excited, and (28) and (29) both tend to the pump-independent passive loss $\alpha_{{\rm cl},\lambda} = n_{\rm cluster}\Gamma_\lambda N_0\sigma_{\lambda,\rm a}$. Only $N_0' = (1 - n_{\rm cluster})N_0$ of the ions are then optically active. This limit describes large, solubility-limited clusters, whose emission is strongly quenched by energy transfer among many nearby ions; Section 11 uses it, together with pairs, for its typical device.

<img src="figures/replicate_note_clusters.png" alt="Loss of clustered ions under a strong pump against cluster size, and small-signal gain against pump power for several cluster sizes" width="100%">

**Figure 7.** Ion clusters in the waveguide of Section 8.1, with $n_{\rm cluster} = 0.1$. (a) Loss of the clustered ions under a strong 1480 nm pump against the cluster size $m$: the pump absorption left by (28) and the signal loss (29), with the populations of the model (circles) and the $m \to \infty$ limit of inactive clusters (dotted). (b) Small-signal gain against launched pump power (co-pumped, lossless, no ASE) for $m = 2$, 3, 5, 10 and $m \to \infty$, and without clusters.

Under strong 1480 nm pumping, each paired ion is excited with probability 0.43, enough to make the pairs slightly amplifying at 1550 nm, while the pump still loses 6.1 dB/m to them at $n_{\rm pairs} = 0.1$ (Figure 7(a)). Larger clusters cost more. At $n_{\rm cluster} = 0.1$, the small-signal gain at 2 W falls from 57.0 dB without clusters to 51.5 dB for pairs and to 44.4 dB for inactive clusters (Figure 7(b)).

Quenched ions make the stored excitation a nonlinear function of the local rates, so the exact closure (8) no longer holds. The straight-line diagnostic (2) and the error identity (19) still apply to computed or measured curves (Figure 6 and Section 11). In `erbium_gain_core.py`, `level_fractions` implements (25)–(27); pumping into level 3 of a paired or clustered ion relaxes to level 2 at once. The parameters `n_pairs`, `n_cluster` and `m_cluster` (`np.inf` for inactive clusters) set the model, and `quenched_residual_loss` evaluates (28).

---

## 11. Fit error in a typical integrated amplifier, and the role of background loss

Sections 6–8 quantify the error of the rational law for an ideal two-level section with 52–57 dB of gain. Integrated erbium amplifiers usually run at 15–30 dB of gain, with quenched ions, ASE and several dB of background loss. This section fits (1) in the two usual ways to the $z$-resolved model of such a device (`typical_fit_error.py`, Section 12) and plots the fit errors directly against its physical parameters, with the background loss as the main variable.

### 11.1 Device and fitting procedures

| Parameter | Value |
|---|---:|
| Length $L$; pump and signal wavelengths | $17\ \mathrm{cm}$; $1480\ \mathrm{nm}$ and $1550\ \mathrm{nm}$ |
| $N_0$, $A_N$, $\tau_2$ | $3.25\times 10^{26}\ \mathrm{m^{-3}}$, $3.0\ \mathrm{\mu m^2}$, $3.0\ \mathrm{ms}$ |
| $\Gamma_{\rm p} = \Gamma_{\rm s}$; cross sections | $0.30$ ($r = 0.410$); as in Section 8.1 |
| Background loss, $\alpha_{\rm p} = \alpha_{\rm s}$ | $6\ \mathrm{dB/m}$ |
| Ions in pairs, $n_{\rm pairs}$; in inactive clusters, $n_{\rm cluster}$ ($m \to \infty$) | $0.10$; $0.05$ |
| ASE | one $43\ \mathrm{nm}$ band centred on the signal, both polarizations |
| Pump | $250\ \mathrm{mW}$ launched on chip from each end |

These values follow an earlier scratch simulation (`ErbiumGain1D.ipynb`, not included here), in which 350 mW per fibre port passes a 1.5 dB facet; the cross sections of Section 8.1 replace its measured spectra. All gains and powers are internal to the doped section. By Section 7.1, the fibre-to-fibre gain is 3 dB lower and the fibre-referred $P_{\rm s,sat}$ is 1.5 dB higher. Pairs and clusters follow Section 10; the clusters here are its optically inactive limit $m \to \infty$.

**Inactive clusters act as a passive loss.** Because they absorb without emitting, a fraction $n_{\rm cluster}$ of inactive clustered ions is exactly equivalent to the additional background loss $\alpha_{{\rm cl},\lambda} = n_{\rm cluster}\Gamma_\lambda N_0\sigma_{\lambda,\rm a}$ of Section 10 on the remaining ions; the two descriptions give the same gain to $10^{-14}\ \mathrm{Np}$ in the model. Here that is $10.1\ \mathrm{dB/m}$ at 1550 nm and $7.6\ \mathrm{dB/m}$ at 1480 nm, more than the waveguide loss itself. The typical device is therefore lossy even at zero background loss, and more so at the signal than at the pump.

Two fits of (1) are compared with the model at equal input power, with $\Delta_{\rm dB}$ = fit minus model as in (19):

- **Half-gain fit** (Section 5): $G_0$ of the model and $P_{\rm s,sat} = P_{\rm s,sat}^{1/2}$, exact at 0 and at 3.01 dB of compression. Its error is the peak of $\Delta_{\rm dB}$ on that interval.
- **Least-squares fit:** $G_0$ and $P_{\rm s,sat}$ both free, fitted in dB to 61 inputs evenly spaced in dBm (about 0.5 dB apart) from 20 dB below $P_{\rm s,sat}^{1/2}$ up to 10 dB of compression, the way a measured gain sweep is usually fitted. Its error is the largest residual on those inputs.

Every error panel also carries a right-hand scale that reads the same error as the relative error of the output power at equal input, $100\,(10^{\Delta_{\rm dB}/10} - 1)$ %, about 23 % per dB (0.1 dB is 2.3 %). The largest least-squares residual is negative in every case studied here, because the fit falls short of the model at the top of its window. A negative error is slightly smaller in percent than a positive one of the same size: $-0.45\ \mathrm{dB}$ is −9.9 %, whereas the right-hand scale, which converts the size of the error, shows 10.9 %.

The dash-dot lines of Figures 9, 11 and 12 give both errors in the high-gain, pump-dominated limit of Section 6.1, where $W_{\rm s}(\chi) \propto 1 - (1 - \chi)^r$ and only $r$ matters. At $r = 0.410$ these are $+0.1115\ \mathrm{dB}$ (+2.6 %) and $0.500\ \mathrm{dB}$ (a residual of $-0.500\ \mathrm{dB}$, or −10.9 %).

### 11.2 The typical operating point

<img src="figures/typical_fit_error_gain_curve.png" alt="Gain against input with two rational fits, their errors, and the secant saturation power against compression" width="100%">

**Figure 8.** The typical device of Section 11.1 (bidirectional pumping, 250 + 250 mW, 6 dB/m). (a) Gain against signal input from the $z$-resolved model, with the half-gain fit and the free least-squares fit. Shading marks the least-squares window; the dotted line marks 3.01 dB of compression. (b) The error $\Delta_{\rm dB}$ of both fits at equal input power, with its output-power equivalent on the right-hand scale. (c) The secant saturation power $P_{\rm s,sat}^{[X]}$ of (15) against compression, with the initial-slope value (circle) and the two fitted values (dashed).

At the typical operating point, $G_0 = 21.76\ \mathrm{dB}$, $P_{\rm s,sat}^{1/2} = 0.913\ \mathrm{mW}$ ($-0.40\ \mathrm{dBm}$) and $P_{\rm s,out}^{1/2} = 68.4\ \mathrm{mW}$. The half-gain fit follows the model to within $+0.090\ \mathrm{dB}$ (+2.1 % in output power) between 0 and 3.01 dB of compression, below the ideal limit of $0.1115\ \mathrm{dB}$. The least-squares fit gives $G_0 = 21.59\ \mathrm{dB}$, 0.16 dB below the true value, and $P_{\rm s,sat} = 1.115\ \mathrm{mW}$, 22 % above $P_{\rm s,sat}^{1/2}$. Its largest residual, $-0.45\ \mathrm{dB}$ (−9.9 % in output power), sits at the top of the window.

Panel (c) shows why no single $P_{\rm s,sat}$ can do better. For an exact rational law, the secant saturation power $P_{\rm s,sat}^{[X]} = P_{\rm s,in}(X)(1 - X)/X$ of (15) would be constant. Here it grows steadily with compression: $0.786\ \mathrm{mW}$ at the origin ($P_{\rm s,sat}^{\rm slope}$), $0.913\ \mathrm{mW}$ at 3.01 dB and $1.20\ \mathrm{mW}$ at 10 dB. A fit can only choose where along this drift to be exact. The half-gain fit is exact at 3.01 dB and accurate below it. The least-squares fit settles near the middle of its window and spreads the error across all of it.

### 11.3 Background loss

<img src="figures/typical_fit_error_background_loss.png" alt="Small-signal gain, half-gain saturation power and both fit errors against background loss for three pumping schemes" width="100%">

**Figure 9.** Background loss, equal at 1480 and 1550 nm, for co-, bidirectional and counter-pumping (17 cm, 500 mW in total on chip). Solid lines: typical ions (pairs, clusters, ASE). Dashed lines: ideal two-level ions. (a) $G_0$; the three schemes overlap. (b) $P_{\rm s,sat}^{1/2}$. (c) Peak error of the half-gain fit on $[0, 3.01\ \mathrm{dB}]$. (d) Largest error of the least-squares fit on $[0, 10\ \mathrm{dB}]$. Right-hand scales in (c) and (d): the same errors in percent of the output power (Section 11.1). Dash-dot lines: the high-gain, pump-dominated limit at $r = 0.410$. Dotted line: the typical 6 dB/m.

<img src="figures/typical_fit_error_loss_wavelength.png" alt="Small-signal gain, half-gain saturation power and half-gain fit error against a loss placed on the pump only or on the signal only" width="100%">

**Figure 10.** The loss placed on one wavelength only, in the otherwise typical device. Top row: loss on the 1480 nm pump. Bottom row: loss on the 1550 nm signal. (a, d) $G_0$. (b, e) $P_{\rm s,sat}^{1/2}$. (c, f) Peak error of the half-gain fit, with a percent scale on the right. Each column shares its vertical scale.

Figure 9 sweeps a background loss, equal at both wavelengths, from 0 to 20 dB/m (up to 3.4 dB per pass) at fixed length and total pump. Solid lines use the typical ions. Dashed lines use ideal two-level ions, without pairs, clusters or ASE.

**$G_0$ falls by about the single-pass loss, whatever the pumping direction.** From 0 to 20 dB/m, $G_0$ drops by 3.48 dB with the typical ions and 3.46 dB with ideal ions, against 3.40 dB of single-pass loss. Co- and counter-pumping share $G_0$ exactly (Section 7.2; the reflection argument also holds with ASE, pairs and clusters), and bidirectional pumping lies at most 0.035 dB above them.

**Co-pumping: a loss equal at pump and signal leaves $P_{\rm s,sat}^{1/2}$ and the fit error unchanged.** From 0 to 20 dB/m, the co-pumped $P_{\rm s,sat}^{1/2}$ moves only from 0.706 to 0.716 mW, and the half-gain error stays at $+0.111\ \mathrm{dB}$, or +2.6 % in output power (least squares: 0.53 dB, −11.5 %). This follows from an exact property of co-propagating light. Suppose every wave travels toward $+z$ and all of them see the same loss coefficient $\alpha$. The substitution $\tilde P_\lambda(z) = P_\lambda(z)e^{\alpha z}$ removes the loss from the propagation equations, $\partial_z\tilde P_\lambda = g_\lambda\tilde P_\lambda$, while the ions see the fluxes $\phi_\lambda = \tilde\phi_\lambda e^{-\alpha z}$. Multiplying the rate equation (3) by $e^{\alpha z}$ gives

$$
e^{\alpha z}\,\partial_t n
= -\frac{n}{\tau_2 e^{-\alpha z}}
+ \sum_{\lambda}\big(\sigma_{\lambda,\rm a} - \Sigma_\lambda n\big)\tilde\phi_\lambda.
\tag{30}
$$

In steady state, the lossy co-pumped section therefore behaves exactly like the same section without the background loss, with two differences. Its upper-state lifetime shortens along the guide as $\tau_2 e^{-\alpha z}$, and it is followed by a lumped output loss $e^{-\alpha L}$, since $P_{\rm s,in} = \tilde P_{\rm s}(0)$ and $P_{\rm s,out} = \tilde P_{\rm s}(L)e^{-\alpha L}$. Where stimulated transitions dominate spontaneous decay (and upconversion, which scales the same way), the lifetime drops out and $G(P_{\rm s,in}) = e^{-\alpha L}G_{\alpha = 0}(P_{\rm s,in})$. By Section 7.1, the gain curve then shifts down by the single-pass loss while $P_{\rm s,sat}$ and every fit error stay the same. Paired ions, and clusters of finite $m$, obey the same scaling. Inactive clusters only add their own wavelength-dependent loss, which is present with or without the background loss. In the model, raising $\tau_2$ to 3 s makes the shifted lossy and lossless curves agree to $2\times 10^{-5}\ \mathrm{Np}$ (without ASE). At $\tau_2 = 3\ \mathrm{ms}$, the residual decay leaves 0.08 dB in $G_0$ and 1.4 % in $P_{\rm s,sat}^{1/2}$ at 20 dB/m. ASE is the only other departure: its spontaneous source does not scale this way, and its backward half travels against the pump.

**Counter- and bidirectional pumping: loss raises $P_{\rm s,sat}^{1/2}$ and lowers the fit error.** From 0 to 20 dB/m, the counter-pumped $P_{\rm s,sat}^{1/2}$ rises from 0.945 to 1.349 mW and its half-gain error falls from 0.078 to 0.039 dB, or from 1.8 % to 0.9 % in output power (least squares: 0.40 to 0.30 dB, or −8.9 % to −6.6 %). Bidirectional pumping lies in between: 0.840 to 1.120 mW, and 0.096 to 0.074 dB, or 2.2 % to 1.7 % (least squares: 0.48 to 0.41 dB). In the counter-pumped case, pump enters at the output end, where the amplified signal saturates the ions. Pump absorbed there no longer travels back through the guide, where a fraction $1 - e^{-\alpha_{\rm p}z}$ of it would have been scattered. This harvest, the term $q\ell_{\rm p}[\langle P_{\rm p}\rangle_0 - \langle P_{\rm p}\rangle]$ of (23), adds to the restoring power and raises $P_{\rm s,sat}$, as Section 7.2 anticipated. It also grows more slowly than the compression, because the saturated region spreads backward toward $z = 0$, where less pump arrives and less of it would have been lost. That concave contribution offsets part of the convexity (20) and straightens $W_{\rm s}(\chi)$. At equal $G_0$, the counter- to co-pumped ratio of $P_{\rm s,sat}^{1/2}$ is 1.34 at 0 dB/m, where only the quenched ions cause loss, then 1.50 at 6 dB/m and 1.88 at 20 dB/m.

**Which wavelength carries the loss matters (Figure 10).** With loss on the pump only, the co-pumped $P_{\rm s,sat}^{1/2}$ falls from 0.706 to 0.392 mW at 20 dB/m and the half-gain error rises from 0.111 to 0.139 dB (2.6 % to 3.3 %). With loss on the signal only, $P_{\rm s,sat}^{1/2}$ rises to 1.277 mW and the error falls to 0.083 dB (1.9 %). Equal losses on both cancel, as (30) requires. Two mechanisms account for the signs:

- *Signal loss.* The ions must also feed the scattered signal, $\ell_{\rm s}\langle P_{\rm s}^+\rangle$ in (23). In the mean-profile form (24), $P_{\rm s,out} = \mathcal S_{\rm loss}(u)\,[G/(G - 1)]\,[u/(u + \ell_{\rm s})]$. The extra factor $u/(u + \ell_{\rm s})$ decreases and is concave as the gain compresses, which straightens $W_{\rm s}(\chi)$ and lowers the error for every pumping direction. $P_{\rm s,sat}^{1/2}$ rises because $G_0$ falls by the single-pass loss while the output saturation power changes much less.
- *Pump loss.* This brings in the harvest term of (23). Under co-pumping, pump absorbed at $z$ would otherwise have been scattered over the remaining length $L - z$. As the saturated region spreads backward, it reaches points with more pump and a longer remaining path. The harvest then grows faster than the compression, a convex contribution that raises the error. Because less pump reaches the output end, the residual pump $A_{\rm p}$, and with it $P_{\rm s,sat}^{1/2}$, falls while $G_0$ hardly changes. Counter-pumping gives the opposite, concave contribution described above.

**Ideal and typical ions.** With ideal ions (dashed), the three schemes coincide at zero background loss, as Section 2.1 requires: peak error $+0.113\ \mathrm{dB}$, $P_{\rm s,sat}^{1/2} = 0.314\ \mathrm{mW}$ and $G_0 = 28.7\ \mathrm{dB}$. As the loss grows they show the same trends as the typical device. The typical ions already separate the schemes at 0 dB/m (+0.111, +0.096 and +0.078 dB for co-, bidirectional and counter-pumping), because the clustered ions supply 7.6–10.1 dB/m of unsaturable loss. Together, pairs and clusters cost about 6 dB of $G_0$ and more than double $P_{\rm s,sat}^{1/2}$.

### 11.4 Other physical parameters

<img src="figures/typical_fit_error_device.png" alt="Small-signal gain, half-gain saturation power and both fit errors against total pump power, length and doping area" width="100%">

**Figure 11.** Device parameters, one at a time around the typical device, for background losses of 0, 6 and 15 dB/m (bidirectional pumping, typical ions). Columns: total pump on chip, length, and doping area $A_N$ at fixed pump power. Rows: $G_0$, $P_{\rm s,sat}^{1/2}$, the peak error of the half-gain fit and the largest error of the least-squares fit; the right-hand column reads each error row in percent of the output power. Dotted lines: the typical device. Dash-dot lines: the high-gain, pump-dominated limit. Curves stop where the gain cannot be compressed by 3 or 10 dB, and errors beyond the vertical range leave the panel.

<img src="figures/typical_fit_error_material.png" alt="Small-signal gain, half-gain saturation power and both fit errors against erbium concentration, ion-pair fraction and pump overlap" width="100%">

**Figure 12.** Material parameters, as in Figure 11. Columns: Er concentration $N_0$ ($n_{\rm pairs}$ held at 0.10), the pair fraction $n_{\rm pairs}$, and pump overlap $\Gamma_{\rm p}$ at $\Gamma_{\rm s} = 0.30$, which sets $r = 0.410\,\Gamma_{\rm p}/0.30$; in that column the dash-dot limit follows $r$.

Figures 11 and 12 vary one parameter at a time around the typical device, for background losses of 0, 6 and 15 dB/m with bidirectional pumping.

- **Pump power and doping area** change $P_{\rm s,sat}^{1/2}$, which grows with the residual pump, but hardly change the error. From 100 mW to 1 W in total, the half-gain error stays at 0.096, 0.090 and 0.080 dB (2.2, 2.1 and 1.9 % in output power) for 0, 6 and 15 dB/m, as Section 6.1 predicts. The device is strongly pumped throughout, so $G_0$ changes by less than 1 dB over this range. Only at the largest doping area (30 µm²), where the pump intensity is lowest, do $G_0$ and the errors start to move.
- **Length and Er concentration** act mainly through $G_0$, which ranges from a few dB to 45 dB. Below about 15 dB of gain the error grows quickly: at 8 cm ($G_0$ = 9.5–10.7 dB) the half-gain error reaches 0.15 dB (3.5 %). The 0–10 dB least-squares window then extends to within about 1 dB of transparency, where the pass-through factor $G/(G - 1)$ of (12) dominates, and the largest residual reaches $-2.1\ \mathrm{dB}$, or −39 % in output power ($-1.1\ \mathrm{dB}$ and −22 % at 10 cm). Toward high gain the error falls, and it crosses zero near 40 cm ($G_0$ = 41–45 dB). This drop comes from ASE. Without ASE, the 40 cm section would reach 51.1 dB with a $+0.076\ \mathrm{dB}$ half-gain error. With ASE, its signal-free ASE output (111 mW) exceeds the residual pump (35 mW), $G_0$ is clamped at 43.2 dB and the error falls to $-0.012\ \mathrm{dB}$. An injected signal then grows partly at the expense of the ASE, whose output is roughly proportional to the gain. The power it releases, about $P_{\rm ASE,0}\chi$, is linear in $\chi$, which is the straight line of (2), so it dilutes the curvature of the pump term. This regime rests on the one-band ASE model; a spectrally resolved ASE would shift the numbers.
- **Ion pairs** lower $G_0$ by about 8 dB as $n_{\rm pairs}$ rises from 0 to 0.30, and lower the half-gain error slightly, from 0.102 to 0.085 dB (2.4 % to 2.0 %) at 0 dB/m.
- **Pump overlap** $\Gamma_{\rm p}$ changes $r$ and follows the limit of Section 6.1. The half-gain error falls from 0.146 dB (3.4 %) at $\Gamma_{\rm p} = 0.10$ ($r = 0.14$) to zero near $r = 1$ ($\Gamma_{\rm p} \approx 0.73$), while $G_0$ changes by less than 0.5 dB. Of the parameters varied here, $r$ sets the error once the gain is moderate or high. Background loss, clustering, ASE and counter-pumping lower it; only low gain, and a co-pumped section with its loss mainly on the pump, raise it.

### 11.5 Consequences for fitted gain curves

- For integrated amplifiers with roughly 15–30 dB of gain, the half-gain fit of (1) reproduces the gain to about 0.1 dB, about 2 % in output power, up to 3 dB of compression. This holds whatever the pump power, doping area, quenching or background loss. The error is set mainly by $r$ and stays near or below the ideal limit of Section 6.1. It exceeds that limit only below about 15 dB of gain, or in a co-pumped section whose loss falls mainly on the pump (0.14 dB, or 3.3 %, at 20 dB/m).
- A free least-squares fit over 0–10 dB leaves residuals of 0.30–0.53 dB. Its largest residual, at the top of the window, puts the output power 6.6–11.5 % low. It returns $G_0$ 0.08–0.20 dB low and $P_{\rm s,sat}$ 11–28 % above $P_{\rm s,sat}^{1/2}$ (Figure 9 and Section 11.2). A fitted $P_{\rm s,sat}$ therefore means little without the compression window it was fitted over (Figure 8(c)).
- Background loss does not degrade the rational law, but it shifts $P_{\rm s,sat}$, and how depends on the pumping direction. With a loss equal at pump and signal, a co-pumped section keeps the $P_{\rm s,sat}$ of the same section without the loss. Counter-pumping raises it above the co-pumped value at the same $G_0$, here by a factor of up to 1.9 (3.4 dB of single-pass loss). A $P_{\rm s,sat}$ measured in one pumping configuration therefore does not carry over to another. Unsaturable absorption by inactive clustered ions counts as loss here.
- Below about 15 dB of gain, or in windows that approach transparency, use the curves (11) and (24) or the $z$-resolved model instead of (1).

---

## 12. Python code in this folder

The scripts below reproduce every number of Section 8 and extend the model beyond the closed form. They need NumPy, SciPy and Matplotlib and use the symbols of this note: `g` is the local gain coefficient $g_\lambda$, `u` and `u0` are the net log gains, `lnG`, `lnG0` and `lnG_inf` stand for $\mathcal G$, $\mathcal G_0$ and $\mathcal G_\infty$, and `n1`, `n2`, `n3` are the level fractions, with the suffix `_s` (`n1_s`, …) for the isolated ions alone. They write each figure as a PNG (linked here) and a PDF to `figures/`.

| File | Contents |
|---|---|
| `erbium_gain_core.py` | Plain functions on parameter dictionaries: steady-state level populations of two- and three-level ions, with cooperative upconversion, ion pairs and $m$-ion clusters (Section 10) and pump excited-state absorption; the $z$-resolved steady state with SciPy (`solve_ivp` when every input enters at $z = 0$, `solve_bvp` with a counter-propagating pump or ASE); the lumped formulas (5)–(24); rational-law fits; and the reservoir dynamics (8). |
| `run_amplifier.py` | Driver for one operating point, set in the `CASE` dictionary at its top (Figures 13–16). Under half a minute. |
| `replicate_note.py` | Prints the tables of Sections 8.1 and 8.2 next to the values quoted here and draws Figures 1–7. About a minute. |
| `typical_fit_error.py` | The typical-device study of Section 11 (Figures 8–12). About 8 min on one core; `python typical_fit_error.py device material` draws only the named figures. |
| `plot_style.py` | Shared figure style. |

<img src="figures/run_amplifier_profiles.png" alt="Pump and signal power profiles and level fractions along the waveguide" width="100%">

**Figure 13.** Longitudinal profiles from `run_amplifier.py` for the Section 8.1 waveguide (lossless, no ASE, 150 mW split equally between the two ends, $P_{\rm s,in} = 1\ \mathrm{\mu W}$). (a) Forward and backward pump, and signal. (b) Level fractions and the mean upper-level fraction $\bar n$.

<img src="figures/run_amplifier_gain_vs_input.png" alt="Gain against signal input and signal output against gain reduction" width="100%">

**Figure 14.** The same operating point against signal input. (a) Gain from the $z$-resolved model, the lumped curve (11) and the half-gain rational law. (b) The straight-line diagnostic (2), shaded up to $\chi = 1/2$.

<img src="figures/run_amplifier_gain_vs_pump.png" alt="Small-signal gain and residual pump fraction against launched pump power" width="100%">

**Figure 15.** Small-signal operation against launched pump power. (a) $G_0$ from the $z$-resolved model and from (9), with the bleaching limit $e^{\mathcal G_\infty}$. (b) Fraction of the pump left at the outputs.

<img src="figures/run_amplifier_pump_schemes.png" alt="Small-signal gain for 1480 nm and 980 nm pumping and the level-3 fraction" width="100%">

**Figure 16.** In-band 1480 nm pumping against three-level 980 nm pumping of a 10 cm section (co-pumped, no signal). (a) Small-signal gain for level-3 lifetimes $\tau_{32} \to 0$, 20 µs and 200 µs. (b) Level-3 fraction at the input. The 980 nm absorption cross section is a placeholder, to be replaced by measured values for the host.

---

## References

- A. A. M. Saleh, R. M. Jopson, J. D. Evankow and J. Aspell, "Modeling of gain in erbium-doped fiber amplifiers," IEEE Photonics Technology Letters **2**, 714–717 (1990), [doi:10.1109/68.60769](https://doi.org/10.1109/68.60769).
- C. R. Giles and E. Desurvire, "Modeling erbium-doped fiber amplifiers," Journal of Lightwave Technology **9**, 271–283 (1991), [doi:10.1109/50.65886](https://doi.org/10.1109/50.65886).
- A. Bononi and L. A. Rusch, "Doped-fiber amplifier dynamics: a system perspective," Journal of Lightwave Technology **16**, 945–956 (1998), [doi:10.1109/50.669054](https://doi.org/10.1109/50.669054).
- D. E. McCumber, "Einstein relations connecting broadband emission and absorption spectra," Physical Review **136**, A954–A957 (1964), [doi:10.1103/PhysRev.136.A954](https://doi.org/10.1103/PhysRev.136.A954).
- W. W. Rigrod, "Saturation effects in high-gain lasers," Journal of Applied Physics **36**, 2487–2490 (1965), [doi:10.1063/1.1714517](https://doi.org/10.1063/1.1714517).
- E. Delevaque, T. Georges, M. Monerie, P. Lamouler and J.-F. Bayon, "Modeling of pair-induced quenching in erbium-doped silicate fibers," IEEE Photonics Technology Letters **5**, 73–75 (1993), [doi:10.1109/68.185065](https://doi.org/10.1109/68.185065).
- R. S. Quimby, W. J. Miniscalco and B. Thompson, "Clustering in erbium-doped silica glass fibers analyzed using 980 nm excited-state absorption," Journal of Applied Physics **76**, 4472–4478 (1994), [doi:10.1063/1.357278](https://doi.org/10.1063/1.357278).
- H. L. An, E. Y. B. Pun, H. D. Liu and X. Z. Lin, "Effects of ion clusters on the performance of a heavily doped erbium-doped fiber laser," Optics Letters **23**, 1197–1199 (1998), [doi:10.1364/OL.23.001197](https://doi.org/10.1364/OL.23.001197).
- J. T. Robinson, K. Preston, O. Painter and M. Lipson, "First-principle derivation of gain in high-index-contrast waveguides," Optics Express **16**, 16659 (2008), [doi:10.1364/OE.16.016659](https://doi.org/10.1364/OE.16.016659).
