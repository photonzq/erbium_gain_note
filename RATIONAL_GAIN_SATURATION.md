# When does an erbium-doped waveguide or fiber amplifier follow the rational gain law?

Consider a single-mode traveling-wave erbium-doped waveguide amplifier (EDWA) or erbium-doped fiber amplifier (EDFA) operated at a fixed incident pump power. Let $P \equiv P_{\rm s,in} > 0$ be the continuous-wave signal power entering the doped section, $P_{\rm s,out}$ the signal power leaving it, $G(P) = P_{\rm s,out}/P$ the linear power gain, and $G_0 = \lim_{P\to 0^+} G(P) > 1$ the unsaturated (small-signal) gain. Experimental characterization and system-level models frequently summarize gain compression over a finite input-power range using a single **input saturation power** $P_{\rm sat} > 0$ in the empirical rational form

$$
G(P) \simeq \frac{G_0}{1 + P/P_{\rm sat}},
\qquad\text{or in dB,}\qquad
G_{\rm dB}(P) \simeq G_{0,\rm dB} - 10\log_{10}\!\left(1 + \frac{P}{P_{\rm sat}}\right).
\tag{1}
$$

At first glance, there is no reason an extended erbium amplifier should obey (1):

- **Local versus integrated saturation.** In a homogeneously broadened two-level medium held at a *fixed local pump rate*, it is the *local* gain coefficient $\gamma_{\rm s}(z) = \gamma_{\rm s,0}/[1 + P_{\rm s}(z)/P_{\rm sat,loc}]$, not the end-to-end gain $G$, that is a rational function of power. Integrating $\mathrm d P_{\rm s}/\mathrm d z = \gamma_{\rm s}(z)P_{\rm s}(z)$ along $z$ produces the implicit transcendental Rigrod law $\ln(G_0/G) = P(G - 1)/P_{\rm sat,loc}$, rather than (1).
- **Dynamic longitudinal pump depletion.** In a real EDFA or EDWA, the pump rate is not fixed locally; instead, a fixed pump power is launched into one or both ends of the fiber or waveguide and attenuates along $z$. As an injected signal compresses the population inversion, the medium becomes *less* bleached for the pump, dynamically increasing pump absorption along the guide.

Why, then, does (1) often fit measured and simulated erbium gain curves accurately over several decibels of compression—and how is the fitted *input* parameter $P_{\rm sat}$ related to the underlying cross sections, modal overlaps, upper-state lifetime, and residual pump power?

To answer both questions cleanly, introduce the **fractional reduction in linear power gain**,

$$
\chi = 1 - \frac{G}{G_0}.
$$

Assuming exact equality in (1), multiply through by $1 + P/P_{\rm sat} > 0$ and isolate the signal output power $P_{\rm s,out} = PG$:

$$
\begin{aligned}
G\!\left(1 + \frac{P}{P_{\rm sat}}\right) &= G_0,\\
G + \frac{PG}{P_{\rm sat}} &= G_0,\\
PG &= P_{\rm sat}(G_0 - G) = G_0 P_{\rm sat}\!\left(1 - \frac{G}{G_0}\right),\\
P_{\rm s,out} &= G_0 P_{\rm sat}\chi.
\end{aligned}
\tag{2}
$$

Every step is algebraically reversible for $P > 0$ and $0 < \chi < 1$ (recovering $P = P_{\rm s,out}/G = P_{\rm sat}\chi/(1 - \chi)$ and $G = G_0(1 - \chi) = G_0/(1 + P/P_{\rm sat})$, with the continuous small-signal limit $P \to 0^+ \Leftrightarrow \chi \to 0^+$). Equivalently, in terms of output power, (2) states that linear gain droops linearly with output power: $G = G_0[1 - P_{\rm s,out}/(G_0 P_{\rm sat})]$.

**The rational gain law (1) holds if and only if the signal output power $P_{\rm s,out}$ is a straight line through the origin when plotted against the fractional linear-gain reduction $\chi = 1 - G/G_0$.** The slope of that line divided by $G_0$ equals $P_{\rm sat}$. This equivalence provides a direct, model-free diagnostic for experimental sweeps or full numerical simulations, even when the internal pump and inversion profiles are unknown.

Below, we derive the exact $P_{\rm s,out}(\chi)$ curve from the coupled quasi-two-level erbium rate and propagation equations, retaining arbitrary longitudinal pump depletion and signal growth (following the reservoir reduction of Saleh *et al.* and Bononi & Rusch). Two main results explain when and why the rational law works:

1. **Dynamic pump depletion actually straightens the saturation curve toward (1).** Let $r$ denote the pump-to-signal ratio of modal total cross sections. When $r = 1$ and extra pump absorption dominates over changes in spontaneous decay, pump transmission and signal gain drop by the exact same fraction, and the **excess gain** $G - 1$ obeys a rational law at arbitrary compression; for $G \gg 1$, $G$ itself obeys (1). More broadly, for typical C-band erbium amplifiers where $0 < r < 1$, dynamic pump absorption bends the uniform-pump Rigrod curve *closer* to a straight line.
2. **Secant matching over a target compression interval yields a closed-form $P_{\rm sat}$ and a rigorous error formula.** Replacing $P_{\rm s,out}(\chi)$ by the straight chord joining $\chi = 0$ and a maximum compression $\chi = X$ produces an explicit saturation power $P_{\rm sat}^{[X]}$ and an exact error formula requiring no second steady-state solve. In the 1480 nm/1550 nm example of Section 7 ($r \simeq 0.41$), matching $P_{\rm sat}$ at half gain ($3.01\ \mathrm{dB}$ compression) keeps the gain error below **$0.113\ \mathrm{dB}$** across the entire $0\text{--}3.01\ \mathrm{dB}$ range, whereas matching the initial small-signal slope underestimates the half-gain input power by $17\%$ and incurs **$0.43\ \mathrm{dB}$** error at half gain.

---

## 1. Physical model, waveguide/fiber context, and power conventions

### 1.1 Spectroscopic basis and waveguide versus fiber regimes

Amplification of $1.53\text{--}1.60\ \mathrm{\mu m}$ light in $\mathrm{Er^{3+}}$-doped glasses and crystals occurs between the Stark-split sublevels of the metastable first excited manifold ${}^4I_{13/2}$ (upper-state lifetime $\tau_2 \sim 2\text{--}11\ \mathrm{ms}$) and the ground manifold ${}^4I_{15/2}$. At room temperature, sub-picosecond phonon-assisted intramanifold thermalization maintains a quasi-thermal Boltzmann distribution within each manifold. As established in the Giles–Desurvire model, the transition at each optical frequency $\nu_j$ is then characterized by effective absorption and stimulated-emission cross sections $\sigma_{j,\rm a}$ and $\sigma_{j,\rm e}$ together with a single upper-manifold fractional population $f \in [0, 1]$.

Two standard pumping schemes fit directly into the same two-level framework:

- **In-band 1480 nm pumping (${}^4I_{15/2} \to {}^4I_{13/2}$):** The pump excites the upper Stark sublevels of ${}^4I_{13/2}$ directly. Both pump absorption and stimulated pump emission are nonzero ($\sigma_{\rm p,a} > 0$, $\sigma_{\rm p,e} > 0$), which limits the maximum achievable local inversion fraction to $f_{\max} = \sigma_{\rm p,a}/(\sigma_{\rm p,a} + \sigma_{\rm p,e}) < 1$.
- **980 nm pumping (${}^4I_{15/2} \to {}^4I_{11/2} \to {}^4I_{13/2}$):** In silica and most oxide hosts (such as $\mathrm{Al_2O_3}$, $\mathrm{Ta_2O_5}$, and $\mathrm{LiNbO_3}$), multiphonon relaxation from ${}^4I_{11/2}$ to ${}^4I_{13/2}$ occurs on a microsecond scale—much faster than $\tau_2$ and typical stimulated rates. Provided pump excited-state absorption from ${}^4I_{11/2}$ is negligible, the ${}^4I_{11/2}$ population remains vanishingly small, and all equations below apply verbatim on setting $\sigma_{\rm p,e} = 0$ (so $f_{\max} = 1$).

The one-dimensional rate-and-propagation model below applies equally to single-mode erbium-doped fibers and integrated waveguides, though their physical parameter scales differ substantially:

- **Silica EDFAs** typically use lengths $L \sim 1\text{--}30\ \mathrm{m}$, moderate ion concentrations $N_0 \sim 10^{24}\text{--}10^{25}\ \mathrm{m^{-3}}$ (chosen to avoid ion clustering), core areas $A_N \sim 10\text{--}50\ \mathrm{\mu m^2}$, confinement factors $\Gamma \sim 0.4\text{--}0.8$, and $\tau_2 \approx 10\ \mathrm{ms}$. Passive background attenuation is negligible ($\lesssim 0.01\ \mathrm{dB/m}$), so the lossless baseline model is directly applicable whenever gain is low enough ($\lesssim 20\ \mathrm{dB}$) that amplified spontaneous emission (ASE) does not significantly deplete the inversion.
- **Integrated EDWAs** (e.g., $\mathrm{Er:Al_2O_3}$, $\mathrm{Er:Si_3N_4}$, $\mathrm{Er:Ta_2O_5}$, $\mathrm{Er:TeO_2}$, or $\mathrm{Er:LiNbO_3}$) compress the interaction length to $L \sim 1\text{--}50\ \mathrm{cm}$ by raising the erbium concentration to $N_0 \sim 10^{26}\text{--}10^{27}\ \mathrm{m^{-3}}$ in tightly confined modes ($A_N \sim 0.5\text{--}5\ \mathrm{\mu m^2}$, $\Gamma \sim 0.2\text{--}0.8$, $\tau_2 \sim 2\text{--}8\ \mathrm{ms}$). In these devices, passive waveguide scattering loss ($\sim 1\text{--}20\ \mathrm{dB/m}$) and high-concentration quenching (cooperative upconversion and pair-induced quenching) often play a major quantitative role alongside ASE; Section 7 and Section 8 discuss how those nonidealities modify absolute gain and saturation scales while preserving the model-free diagnostic (2).

### 1.2 Boundary powers and modeling assumptions

Take a doped waveguide or fiber section of length $L$ spanning $0 \le z \le L$, carrying a forward continuous-wave signal and a pump launched from either end (co-pumped or counter-pumped) or both ends (bidirectionally pumped). Superscripts $+$ and $-$ denote nonnegative optical powers traveling in the $+z$ and $-z$ directions, respectively. Define the internal powers just inside the facets or splices of the doped section:

$$
\begin{aligned}
P_\Sigma &= P_{\rm p}^+(0) + P_{\rm p}^-(L), &
P_{\rm p,out} &= P_{\rm p}^+(L) + P_{\rm p}^-(0),\\
P &= P_{\rm s}^+(0), &
P_{\rm s,out} &= P_{\rm s}^+(L),
\end{aligned}
$$

with no backward-injected signal ($P_{\rm s}^-(L) = 0$, hence $P_{\rm s}^-(z) = 0$ everywhere). The incident pump boundary powers $P_{\rm p}^+(0)$ and $P_{\rm p}^-(L)$ are held fixed. Three assumptions define the baseline analytical model:

1. **Quasi-two-level ions without transverse spatial hole burning.** The active ions occupy two effective manifolds with ground fraction $1 - f(z,t)$ and excited fraction $f(z,t)$. Representing each cross section $z$ by a single $f(z,t)$ assumes the inversion is approximately uniform transversely across the doped region (exact when the dopant is confined near the mode peak or at weak saturation). Crucially, **both $f(z,t)$ and the optical powers may vary arbitrarily strongly along $z$**.
2. **Fast optical transit and incoherent counterpropagation.** The single-pass optical transit time $n_{\rm g} L/c$ (picoseconds to nanoseconds) is negligible compared with population response times (microseconds to milliseconds), so at each instant $t$ the optical powers propagate quasi-statically through the instantaneous profile $f(z,t)$. Forward and backward pump waves add incoherently in driving the population.
3. **Ideal two-level transitions.** The only population processes retained in Sections 2–6 are stimulated absorption, stimulated emission, and first-order upper-state relaxation at rate $1/\tau_2$. Passive background propagation loss, ASE depletion, excited-state absorption, cooperative upconversion, and pair-induced quenching are omitted from the analytical reduction (spontaneous emission remains present as the radiative part of the pump-off decay rate $1/\tau_2$).

### 1.3 Transverse overlap, effective doping area, and photon conservation

To avoid ambiguity between effective mode area and doped core area, write the time-independent transverse erbium concentration profile as $N(x,y) = N_0 w(x,y)$ with dimensionless shape $0 \le w(x,y) \le 1$ normalized to $\max w = 1$ (for a uniformly doped core of area $A_{\rm core}$, $w = 1$ inside the core and $0$ outside). For each channel $j \in \{\mathrm p, \mathrm s\}$, let $\nu_j$ be the optical frequency, $h$ Planck's constant, and $\psi_j(x,y) \ge 0$ the normalized transverse modal intensity profile satisfying $\iint \psi_j(x,y)\,\mathrm d x\,\mathrm d y = 1$. Define the **effective doping area** $A_N$ and dimensionless **overlap factor** $\Gamma_j \in [0, 1]$ by

$$
A_N = \iint w(x,y)\,\mathrm d x\,\mathrm d y,
\qquad
\Gamma_j = \iint \psi_j(x,y)\,w(x,y)\,\mathrm d x\,\mathrm d y.
$$

With this convention, $N_0 A_N = \iint N(x,y)\,\mathrm d x\,\mathrm d y$ is the exact number of erbium ions per unit length (for uniform core doping, $A_N = A_{\rm core}$ and $\Gamma_j$ is the fraction of mode $j$'s power guided inside the doped core). Averaging the local photon flux density $[(P_j^+ + P_j^-)/(h\nu_j)]\psi_j(x,y)$ over the dopant distribution $w(x,y)/A_N$ gives the effective photon flux density driving the cross-sectional population $f(z,t)$:

$$
\phi_j(z,t) = \frac{P_j^+(z,t) + P_j^-(z,t)}{h\nu_j}
\left(\frac{1}{A_N}\iint \psi_j(x,y)\,w(x,y)\,\mathrm d x\,\mathrm d y\right)
= \frac{\Gamma_j\big[P_j^+(z,t) + P_j^-(z,t)\big]}{h\nu_j A_N},
$$

with $P_{\rm s}^- = 0$. Setting $\Sigma_j = \sigma_{j,\rm a} + \sigma_{j,\rm e}$, stimulated absorption at rate $\sigma_{j,\rm a}(1 - f)\phi_j$ creates excitations while stimulated emission at rate $\sigma_{j,\rm e} f\phi_j$ removes them:

$$
\begin{aligned}
\partial_t f(z,t)
&= -\frac{f(z,t)}{\tau_2}
 + \sum_{j \in \{\mathrm p,\mathrm s\}}
   \big[\sigma_{j,\rm a}\big(1 - f(z,t)\big) - \sigma_{j,\rm e} f(z,t)\big]\phi_j(z,t)\\
&= -\frac{f(z,t)}{\tau_2}
 + \sum_{j \in \{\mathrm p,\mathrm s\}}
   \big[\sigma_{j,\rm a} - \Sigma_j f(z,t)\big]\phi_j(z,t).
\end{aligned}
\tag{3}
$$

Integrating the local stimulated gain $N_0 w(x,y)[\Sigma_j f(z,t) - \sigma_{j,\rm a}]$ against the normalized mode intensity $\psi_j(x,y)$ yields the local modal **power** gain coefficient $\gamma_j(z,t)$ (in $\mathrm{m^{-1}}$) and the directional power-propagation equations:

$$
\gamma_j(z,t) = \Gamma_j N_0\big[\Sigma_j f(z,t) - \sigma_{j,\rm a}\big],
\qquad
\partial_z P_j^+ = \gamma_j P_j^+,
\qquad
\partial_z P_j^- = -\gamma_j P_j^-.
\tag{4}
$$

 Notice the minus sign in $\partial_z P_j^- = -\gamma_j P_j^-$: a backward wave propagates toward decreasing $z$, so positive gain ($\gamma_j > 0$) makes $P_j^-(z)$ grow as $z$ decreases (meaning $\partial_z P_j^- < 0$). In standard fiber-characterization (Giles) notation, $\alpha_{{\rm Er},j} = \Gamma_j N_0 \sigma_{j,\rm a}$ is the unpumped active absorption coefficient and $g_j^* = \Gamma_j N_0 \sigma_{j,\rm e}$ is the full-inversion gain coefficient, so $\gamma_j = (\alpha_{{\rm Er},j} + g_j^*)f - \alpha_{{\rm Er},j}$.

Equations (3) and (4) conserve photons locally at every $z$. Multiplying the $j$-th stimulated term in (3) by the linear ion density $N_0 A_N$ cancels $A_N$ and gives

$$
N_0 A_N\big(\sigma_{j,\rm a} - \Sigma_j f\big)\frac{\Gamma_j(P_j^+ + P_j^-)}{h\nu_j A_N}
= -\gamma_j\,\frac{P_j^+ + P_j^-}{h\nu_j}
$$

net excitations created per second per unit length—where $\Gamma_j$ enters exactly once—matching the opposite of the net photon production rate $(\partial_z P_j^+ - \partial_z P_j^-)/(h\nu_j) = +\gamma_j(P_j^+ + P_j^-)/(h\nu_j)$.

---

## 2. Exact reduction of the distributed problem to a single gain variable

### 2.1 Pump transmission as an explicit function of signal gain

Define the length-averaged excited fraction $\bar f(t) \in [0, 1]$ and the dimensionless single-pass optical depths $a_j, b_j > 0$:

$$
\bar f(t) = \frac{1}{L}\int_0^L f(z,t)\,\mathrm d z,
\qquad
a_j = L\Gamma_j N_0 \sigma_{j,\rm a},
\qquad
b_j = L\Gamma_j N_0 \Sigma_j.
$$

In Giles parameters, $a_j = \alpha_{{\rm Er},j} L$ is the unpumped ground-state absorption depth (in nepers) and $b_j - a_j = g_j^* L$ is the full-inversion gain depth. Integrating $\gamma_j(z,t)$ in (4) over $z \in [0, L]$ gives the accumulated natural-log power gains for signal and pump:

$$
g(t) = \ln G(t) = \int_0^L \gamma_{\rm s}(z,t)\,\mathrm d z = b_{\rm s}\bar f(t) - a_{\rm s},
\qquad
g_{\rm p}(t) = \int_0^L \gamma_{\rm p}(z,t)\,\mathrm d z = b_{\rm p}\bar f(t) - a_{\rm p}.
$$

Because $0 \le \bar f \le 1$, the signal log gain is physically bounded by $-a_{\rm s} \le g \le b_{\rm s} - a_{\rm s}$. Signal transparency ($g = 0$, $G = 1$) occurs at $\bar f = a_{\rm s}/b_{\rm s} = \sigma_{\rm s,a}/\Sigma_{\rm s}$.

Crucially, both $g(t)$ and $g_{\rm p}(t)$ depend on the spatial profile $f(z,t)$ *only* through the same spatial average $\bar f(t)$. Solving the signal relation for $\bar f = (g + a_{\rm s})/b_{\rm s}$ and substituting into $g_{\rm p}$ eliminates $\bar f$:

$$
\begin{aligned}
g_{\rm p}
&= \frac{b_{\rm p}}{b_{\rm s}}(g + a_{\rm s}) - a_{\rm p}
 = r(g - g_\infty),\\
r &= \frac{b_{\rm p}}{b_{\rm s}}
   = \frac{\Gamma_{\rm p}\Sigma_{\rm p}}{\Gamma_{\rm s}\Sigma_{\rm s}},\\
g_\infty &= \frac{a_{\rm p}}{r} - a_{\rm s}
          = b_{\rm s}\frac{\sigma_{\rm p,a}}{\Sigma_{\rm p}} - a_{\rm s}
          = L\Gamma_{\rm s} N_0\,\frac{\sigma_{\rm p,a}\sigma_{\rm s,e} - \sigma_{\rm p,e}\sigma_{\rm s,a}}{\Sigma_{\rm p}}.
\end{aligned}
\tag{5}
$$

Two dimensionless parameters govern this coupling:

- $r > 0$ measures how strongly the pump log transmission responds to a change in signal log gain. Notice that $L$ and $N_0$ cancel out of $r$: it depends only on cross sections and modal overlaps.
- $g_\infty$ is the signal log gain at **pump-bleaching transparency** ($g_{\rm p} = 0$, corresponding to $\bar f = \sigma_{\rm p,a}/\Sigma_{\rm p}$). We consider an amplifying wavelength pair with $g_\infty > 0$, which by (5) holds whenever $\sigma_{\rm p,e}/\sigma_{\rm p,a} < \sigma_{\rm s,e}/\sigma_{\rm s,a}$—guaranteed by McCumber's relation whenever $\lambda_{\rm p} < \lambda_{\rm s}$. (For 980 nm pumping with $\sigma_{\rm p,e} = 0$, $g_\infty$ coincides with the full-inversion gain $b_{\rm s} - a_{\rm s} = L\Gamma_{\rm s} N_0 \sigma_{\rm s,e}$; for 1480 nm in-band pumping with $\sigma_{\rm p,e} > 0$, stimulated pump emission caps the limiting gain at $g_\infty < b_{\rm s} - a_{\rm s}$.)

Now integrate the propagation equations (4) across $0 \le z \le L$ at fixed $t$. For the forward waves, $\partial_z \ln P_j^+ = \gamma_j$ integrates directly to $P_{\rm s}^+(L) = P_{\rm s}^+(0)e^g$ and $P_{\rm p}^+(L) = P_{\rm p}^+(0)e^{g_{\rm p}}$. For the backward pump, $\partial_z \ln P_{\rm p}^- = -\gamma_{\rm p}$ gives

$$
\ln\!\frac{P_{\rm p}^-(L)}{P_{\rm p}^-(0)}
= \int_0^L \partial_z \ln P_{\rm p}^-\,\mathrm d z
= -\int_0^L \gamma_{\rm p}(z,t)\,\mathrm d z
= -g_{\rm p}
\quad\Longrightarrow\quad
P_{\rm p}^-(0) = P_{\rm p}^-(L)e^{g_{\rm p}}.
$$

Forward and backward pumps therefore experience the **identical single-pass transmission factor** $e^{g_{\rm p}} = e^{r(g - g_\infty)}$, even when $f(z,t)$ is strongly asymmetric along $z$. Summing the exiting pump powers $P_{\rm p,out} = P_{\rm p}^+(L) + P_{\rm p}^-(0)$ yields

$$
\boxed{P_{\rm p,out}(g) = P_\Sigma e^{r(g - g_\infty)}},
\qquad
P_{\rm s,out}(g) = P e^g.
\tag{6}
$$

Equation (6) retains arbitrarily strong longitudinal pump depletion and holds for any spatial inversion profile under Assumptions 1–3. An immediate physical corollary is that, in the lossless ASE-free two-level model, **co-pumping, counter-pumping, and bidirectional pumping with the same total launched power $P_\Sigma$ yield the exact same terminal gain $G$ and total pump transmission**, despite producing different internal profiles $f(z)$.

### 2.2 Global photon conservation and the scalar gain ODE

The total number of excited erbium ions in the fiber or waveguide is $\mathcal N_2(t) = N_0 A_N \int_0^L f(z,t)\,\mathrm d z = N_0 A_N L\bar f(t)$. Substituting $\bar f = (g + a_{\rm s})/b_{\rm s}$ and $b_{\rm s} = L\Gamma_{\rm s} N_0 \Sigma_{\rm s}$, express this stored excitation in signal-photon energy units $h\nu_{\rm s}$:

$$
\begin{aligned}
h\nu_{\rm s}\mathcal N_2
&= \frac{h\nu_{\rm s} N_0 A_N L}{L\Gamma_{\rm s} N_0 \Sigma_{\rm s}}(g + a_{\rm s})
 = E_{\rm sat}(g + a_{\rm s}),\\
E_{\rm sat} &= \frac{h\nu_{\rm s} A_N}{\Gamma_{\rm s}\Sigma_{\rm s}},
\qquad
P'_{\rm sat} = \frac{E_{\rm sat}}{\tau_2}
             = \frac{h\nu_{\rm s} A_N}{\Gamma_{\rm s}\Sigma_{\rm s}\tau_2}.
\end{aligned}
\tag{7}
$$

Notice that $N_0$ and $L$ cancel out of both $E_{\rm sat}$ and $P'_{\rm sat}$:

- $E_{\rm sat}$ is the stored energy (in signal-photon units) required per neper ($\Delta g = 1$) of log-gain change. Because spontaneous decay acts on the *entire* upper-state population $\mathcal N_2$—including the excitations $E_{\rm sat}a_{\rm s}/(h\nu_{\rm s})$ needed just to bleach the ground-state absorption up to transparency ($g = 0$)—the quantity multiplying $E_{\rm sat}$ in (7) is $g + a_{\rm s}$, not $g$ alone.
- $P'_{\rm sat} = E_{\rm sat}/\tau_2$ is the **intrinsic (cross-sectional) saturation power** of the signal mode: it is the local optical power at which the stimulated transition rate $\Gamma_{\rm s}\Sigma_{\rm s} P'_{\rm sat}/(h\nu_{\rm s} A_N)$ equals the spontaneous decay rate $1/\tau_2$. Following standard amplifier notation, the prime distinguishes this local material/waveguide scale $P'_{\rm sat}$ (typically fractions of a milliwatt to a few milliwatts, independent of pump power and length) from the *amplifier input* saturation power $P_{\rm sat}$ in (1).

To integrate the rate equation (3) over $z \in [0, L]$ without any spatial mean-field approximation (such as $\overline{f P_j} \approx \bar f\,\overline{P_j}$), observe that while the *sum* $P_j^+ + P_j^-$ drives the ions, subtracting the two propagation equations in (4) turns the stimulated product $\gamma_j(P_j^+ + P_j^-)$ into an **exact spatial derivative** of the net power flux $P_j^+ - P_j^-$:

$$
\partial_z\big(P_j^+ - P_j^-\big)
= \partial_z P_j^+ - \partial_z P_j^-
= \gamma_j P_j^+ - (-\gamma_j P_j^-)
= \gamma_j\big(P_j^+ + P_j^-\big).
$$

Now multiply (3) by $N_0 A_N$, integrate from $z = 0$ to $z = L$, and apply the fundamental theorem of calculus using $P_{\rm s}^-(0) = P_{\rm s}^-(L) = 0$:

$$
\begin{aligned}
\dot{\mathcal N}_2
&= -\frac{\mathcal N_2}{\tau_2}
 - \sum_{j \in \{\mathrm p,\mathrm s\}} \frac{1}{h\nu_j}\int_0^L \gamma_j\big(P_j^+ + P_j^-\big)\,\mathrm d z\\
&= -\frac{\mathcal N_2}{\tau_2}
 - \sum_{j \in \{\mathrm p,\mathrm s\}} \frac{\big[P_j^+(z) - P_j^-(z)\big]_0^L}{h\nu_j}\\
&= -\frac{\mathcal N_2}{\tau_2}
 + \sum_{j \in \{\mathrm p,\mathrm s\}}
   \frac{\big[P_j^+(0) + P_j^-(L)\big] - \big[P_j^+(L) + P_j^-(0)\big]}{h\nu_j}\\
&= -\frac{\mathcal N_2}{\tau_2}
 + \frac{P_\Sigma - P_{\rm p,out}}{h\nu_{\rm p}}
 - \frac{P_{\rm s,out} - P}{h\nu_{\rm s}}.
\end{aligned}
$$

Since $E_{\rm sat}$ and $a_{\rm s}$ are constants, differentiating (7) gives $h\nu_{\rm s}\dot{\mathcal N}_2 = E_{\rm sat}\dot g$. Multiply the global photon balance above by $h\nu_{\rm s}$, substitute (6) and (7), and define the quantum-defect ratio $q = \nu_{\rm s}/\nu_{\rm p} = \lambda_{\rm p}/\lambda_{\rm s}$ (for vacuum wavelengths $\lambda_j$) to obtain the closed scalar gain equation:

$$
\boxed{
E_{\rm sat}\dot g
= q P_\Sigma\big[1 - e^{r(g - g_\infty)}\big]
- P'_{\rm sat}(g + a_{\rm s})
- P(e^g - 1).
}
\tag{8}
$$

Every term in (8) has units of watts referenced to the signal photon energy $h\nu_{\rm s}$:

1. $q P_\Sigma[1 - e^{r(g - g_\infty)}] = q(P_\Sigma - P_{\rm p,out})$ is the net absorbed pump photon rate converted to signal-power units via the quantum defect $q < 1$;
2. $P'_{\rm sat}(g + a_{\rm s})$ is the power lost to upper-state spontaneous decay across the entire doped volume;
3. $P(e^g - 1) = P(G - 1) = P_{\rm s,out} - P$ is the **net power added to the signal** by stimulated emission. Crucially, the incident power $P$ enters through the input facet and leaves through the output facet; only the *added* power $P(G - 1)$ is drawn from the excited erbium ions. The distinction between $P(G - 1)$ and $PG$ governs the low-gain behavior of the rational fit.

*(Multi-wavelength remark: if a WDM stream or frequency comb with input line powers $P_{\mu,\rm in}$ at frequencies $\nu_\mu$ shares the same homogeneously broadened erbium reservoir, replacing $P(e^g - 1)$ by $\sum_\mu (\nu_{\rm s}/\nu_\mu)P_{\mu,\rm in}(e^{g_\mu} - 1)$ with $g_\mu = (b_\mu/b_{\rm s})(g + a_{\rm s}) - a_\mu$ leaves the scalar reduction (8) equally exact.)*

---

## 3. Exact steady-state gain-compression curve

### 3.1 Signal-free operating point, pump threshold, and recovery time

Collect the pump supply minus spontaneous decay into a single net supply function:

$$
\mathcal S(g) = q P_\Sigma\big[1 - e^{r(g - g_\infty)}\big] - P'_{\rm sat}(g + a_{\rm s}).
$$

At steady state ($\dot g = 0$) with fixed signal input $P \ge 0$, (8) becomes $\mathcal S(g) = P(e^g - 1)$, or $F(g; P) \equiv \mathcal S(g) - P(e^g - 1) = 0$. Assume the launched pump exceeds the transparency threshold, meaning $\mathcal S(0) > 0$, or equivalently

$$
P_\Sigma > P_{\rm p,th} \equiv \frac{P'_{\rm sat} a_{\rm s}}{q\big(1 - e^{-r g_\infty}\big)}.
$$

Check the signs of $F(g; P)$ at the endpoints of $[0, g_\infty]$ and its slope throughout:

- At signal transparency ($g = 0$), the signal extraction term $P(e^0 - 1) = 0$ vanishes for **every** $P \ge 0$, so $F(0; P) = \mathcal S(0) > 0$.
- At pump transparency ($g = g_\infty > 0$), net pump absorption vanishes ($1 - e^0 = 0$), leaving $F(g_\infty; P) = -P'_{\rm sat}(g_\infty + a_{\rm s}) - P(e^{g_\infty} - 1) < 0$.
- For all $g$ and any $P \ge 0$,

  $$
  \frac{\partial F}{\partial g}
  = -q r P_\Sigma e^{r(g - g_\infty)} - P'_{\rm sat} - P e^g < 0.
  $$

By continuity and strict monotonicity, for every prescribed input power $P \ge 0$ there is a **unique, linearly stable steady-state gain** $g \in (0, g_\infty)$ (so $1 < G < e^{g_\infty}$). Note that this stability statement holds for an open-loop traveling-wave amplifier with fixed input $P$; placing the gain section inside a feedback cavity makes $P$ itself a dynamical variable and can alter stability.

In the absence of a signal ($P = 0$), let $g_0 = \ln G_0 \in (0, g_\infty)$ be the unique root of $\mathcal S(g_0) = 0$, and write $P_{\rm p,out,0} = P_{\rm p,out}(g_0)$ for the **signal-free residual pump power** exiting the doped section:

$$
P_{\rm p,out,0} = P_\Sigma e^{r(g_0 - g_\infty)},
\qquad
q\big(P_\Sigma - P_{\rm p,out,0}\big) = P'_{\rm sat}(g_0 + a_{\rm s}).
\tag{9}
$$

Two fundamental power scales emerge at this operating point:

- **Signal-equivalent residual pump power:** $A \equiv q P_{\rm p,out,0}$. This is the maximum additional power (in signal-photon units) that could ever be harvested if intense signal saturation caused the amplifier to absorb all remaining pump light.
- **Small-signal restoring slope:** $K_0 \equiv -\mathcal S'(g_0) = q r P_{\rm p,out,0} + P'_{\rm sat} = A r + P'_{\rm sat}$ (in watts per neper of gain). Linearizing (8) around $g = g_0 + \delta g$ with $P = 0$ gives $E_{\rm sat}\,\delta\dot g \simeq -K_0\,\delta g$, so a weak transient gain perturbation recovers at rate

  $$
  \frac{1}{\tau_{\rm rec}}
  = \frac{K_0}{E_{\rm sat}}
  = \frac{1}{\tau_2} + \frac{\Gamma_{\rm p}\Sigma_{\rm p} P_{\rm p,out,0}}{h\nu_{\rm p} A_N}.
  $$

  Strong pumping ($A r \gg P'_{\rm sat}$) accelerates gain recovery from the millisecond intrinsic lifetime $\tau_2$ down to tens of microseconds, governed directly by the *exiting* pump power $P_{\rm p,out,0}$.

### 3.2 Subtracting the loaded and unloaded steady-state balances

Define the logarithmic gain compression $d \ge 0$ (in nepers):

$$
d = g_0 - g = \ln\!\left(\frac{G_0}{G}\right),
\qquad
G = G_0 e^{-d}.
$$

A gain compression of $D\ \mathrm{dB}$ corresponds to $d = (D/10)\ln 10$. Dividing $P_{\rm p,out}(g)$ in (6) by $P_{\rm p,out,0}$ in (9) cancels $P_\Sigma e^{-r g_\infty}$:

$$
\frac{P_{\rm p,out}(g)}{P_{\rm p,out,0}}
= \frac{P_\Sigma e^{r(g - g_\infty)}}{P_\Sigma e^{r(g_0 - g_\infty)}}
= e^{r(g - g_0)}
= e^{-r d}.
$$

At finite signal input $P > 0$, steady state of (8) reads $P(G - 1) = q(P_\Sigma - P_{\rm p,out}) - P'_{\rm sat}(g + a_{\rm s})$. Subtracting the signal-free balance $0 = q(P_\Sigma - P_{\rm p,out,0}) - P'_{\rm sat}(g_0 + a_{\rm s})$ from (9) cancels both $q P_\Sigma$ and $P'_{\rm sat}a_{\rm s}$:

$$
\begin{aligned}
P(G - 1)
&= q\big(P_\Sigma - P_{\rm p,out}\big) - P'_{\rm sat}(g + a_{\rm s})
 - \Big[q\big(P_\Sigma - P_{\rm p,out,0}\big) - P'_{\rm sat}(g_0 + a_{\rm s})\Big]\\
&= q\big(P_{\rm p,out,0} - P_{\rm p,out}\big) + P'_{\rm sat}(g_0 - g)\\
&= A\big(1 - e^{-r d}\big) + P'_{\rm sat} d.
\end{aligned}
\tag{10}
$$

Equation (10) has a transparent physical accounting: compressing the gain by $d$ nepers lowers the mean inversion $\bar f$ by $d/b_{\rm s}$, which simultaneously **(i)** causes the medium to absorb a fraction $1 - e^{-r d}$ of the pump power $P_{\rm p,out,0}$ that previously escaped unused, and **(ii)** saves power $P'_{\rm sat} d$ that was previously lost to spontaneous upper-state decay. Every watt freed from these two channels goes into added signal power $P(G - 1)$.

*(Connection to the textbook Rigrod law: in an optically thin, undepleted pump section where $r \to 0^+$ while the pump drive $A r$ remains finite, $A(1 - e^{-r d}) \to A r d$, and (10) reduces immediately to the classical uniform-pump Rigrod saturation equation $P(G - 1) = (A r + P'_{\rm sat})d = K_0\ln(G_0/G)$.)*

Substituting $G = G_0 e^{-d}$ into (10) and dividing by $G - 1 = G_0 e^{-d} - 1 > 0$ gives the exact signal input power required to produce any chosen compression $d \in [0, g_0)$:

$$
\boxed{
P(d) = \frac{A\big(1 - e^{-r d}\big) + P'_{\rm sat} d}{G_0 e^{-d} - 1}
},
\qquad 0 \le d < g_0.
\tag{11}
$$

At $d = 0$, the numerator vanishes while the denominator is $G_0 - 1 > 0$, giving $P(0) = 0$. For $0 < d < g_0$, the numerator strictly increases with $d$ (its derivative is $A r e^{-r d} + P'_{\rm sat} > 0$) while the positive denominator strictly decreases toward $0^+$ as $d \to g_0^-$. Hence $P(d)$ increases strictly monotonically from $0$ to $+\infty$ as $G$ drops from $G_0$ toward transparency ($G \to 1^+$). By contrast, the rational approximation (1) predicts $G(P) \to 0$ as $P \to \infty$; therefore (1) can only ever serve as an approximation over a finite compression range below transparency.

### 3.3 Exact output curve for the straight-line diagnostic

Rewrite (10) in terms of the fractional linear-gain reduction $\chi = 1 - G/G_0 = 1 - e^{-d}$. As $d$ varies over $[0, g_0)$, $\chi$ varies over the physical domain

$$
0 \le \chi < 1 - \frac{1}{G_0},
$$

with $e^{-d} = 1 - \chi$, $d = -\ln(1 - \chi) \ge 0$, $e^{-r d} = (1 - \chi)^r$, and $G = G_0(1 - \chi) > 1$. Denote the power extracted from the ions by $H(\chi) = P(G - 1)$ and the total signal output power by $W(\chi) = P_{\rm s,out} = PG$:

$$
\begin{aligned}
H(\chi) &= P(G - 1)
         = A\big[1 - (1 - \chi)^r\big] - P'_{\rm sat}\ln(1 - \chi),\\
W(\chi) &= PG
         = \frac{G}{G - 1}\,H(\chi)
         = \frac{A\big[1 - (1 - \chi)^r\big] - P'_{\rm sat}\ln(1 - \chi)}
                {1 - \dfrac{1}{G_0(1 - \chi)}}.
\end{aligned}
\tag{12}
$$

Comparing the exact output curve $W(\chi)$ in (12) against the straight-line condition $P_{\rm s,out} = G_0 P_{\rm sat}\chi$ in (2) isolates **all three physical sources of deviation from the rational gain law**:

1. **Pump-absorption exponent ($r \ne 1$):** Additional pump absorption varies as $1 - (1 - \chi)^r$, which is strictly linear in $\chi$ only when $r = 1$.
2. **Spontaneous-decay savings:** Saved decay power grows nonlinearly as $-P'_{\rm sat}\ln(1 - \chi) = P'_{\rm sat}(\chi + \chi^2/2 + \cdots)$.
3. **Pass-through of input signal power:** Converting extracted power $H(\chi) = P(G - 1)$ to total output power $W(\chi) = PG$ multiplies by $G/(G - 1) = \{1 - [G_0(1 - \chi)]^{-1}\}^{-1}$, which diverges as $G = G_0(1 - \chi) \to 1^+$.

---

## 4. A physical limit that yields the rational gain law directly

Suppose $r = 1$ (equal pump and signal modal cross-section sums, $\Gamma_{\rm p}\Sigma_{\rm p} = \Gamma_{\rm s}\Sigma_{\rm s}$). Then $1 - (1 - \chi)^r = \chi$: a $50\%$ reduction in linear signal gain also halves the residual pump power, and at any compression the extra absorbed pump power in signal units is strictly linear in $\chi$, namely $A\chi$. If the amplifier is also pumped hard enough that the change in upper-state decay power is negligible compared with this extra pump absorption, (10) simplifies to $P(G - 1) = A(1 - G/G_0)$, which solves in closed form without assuming large gain:

$$
\begin{aligned}
P(G - 1) &= A\!\left(1 - \frac{G}{G_0}\right),\\
PG - P &= A - \frac{A}{G_0}G,\\
G\!\left(P + \frac{A}{G_0}\right) &= P + A
 = \left(P + \frac{A}{G_0}\right) + A\!\left(1 - \frac{1}{G_0}\right),\\
G &= 1 + \frac{A(1 - 1/G_0)}{P + A/G_0}.
\end{aligned}
$$

Dividing the numerator and denominator of the fraction by $A/G_0$ yields

$$
\boxed{G(P) = 1 + \frac{G_0 - 1}{1 + P/(A/G_0)}}.
\tag{13}
$$

In this limit, the **excess gain** $G - 1$ obeys an exact rational saturation law at arbitrarily deep compression, and $G(P) \to 1$ properly as $P \to \infty$. When the operating gain remains large ($G \gg 1$) across the interval of interest, $P(G - 1) \simeq PG$ (equivalently $1 + (G_0 - 1)/(1 + P/P_{\rm sat}) \simeq G_0/(1 + P/P_{\rm sat})$), reducing (13) directly to (1):

$$
\boxed{
G(P) \simeq \frac{G_0}{1 + P/P_{\rm sat}},
\qquad
P_{\rm sat} \simeq \frac{A}{G_0} = \frac{q P_{\rm p,out,0}}{G_0}.
}
\tag{14}
$$

Notice that (14) does *not* require small fractional gain compression $\chi \ll 1$: if its hypotheses hold, it remains valid even when $G$ drops by a large factor, provided $G$ itself stays well above unity. Specifically, to use (14) over $0 \le \chi \le X$, sufficient conditions corresponding to the three curvature mechanisms in (12) are

$$
G_0(1 - X) \gg 1,
\qquad
|r - 1| \ll 1,
\qquad
\frac{P'_{\rm sat}\big[-\ln(1 - X)\big]}{A\big[1 - (1 - X)^r\big]} \ll 1.
$$

Each of the first and third conditions only needs to be checked at the upper endpoint $\chi = X$:

- Since $G(\chi) = G_0(1 - \chi)$ decreases with $\chi$, $G(\chi) \ge G_0(1 - X) \gg 1$ holds throughout $[0, X]$.
- For the decay-to-pump ratio, set $v(\chi) = -\ln(1 - \chi)$ and $u(\chi) = 1 - (1 - \chi)^r$. Both vanish at $\chi = 0$, and the ratio of their derivatives,

  $$
  \frac{v'(\chi)}{u'(\chi)}
  = \frac{1/(1 - \chi)}{r(1 - \chi)^{r - 1}}
  = \frac{1}{r(1 - \chi)^r},
  $$

  increases strictly with $\chi$ on $[0, X]$ for every $r > 0$. By Cauchy's mean-value theorem (monotone L'Hôpital rule), $v(\chi)/u(\chi)$ is strictly increasing on $(0, X]$, reaching its maximum at $\chi = X$.
- The second condition $|r - 1| \ll 1$ controls $u(\chi)/\chi$ uniformly across the entire unit interval $(0, 1]$: differentiating $u(\chi) = 1 - (1 - \chi)^r$ twice gives $u'(\chi) = r(1 - \chi)^{r - 1}$ and $u''(\chi) = r(1 - r)(1 - \chi)^{r - 2}$. At $\chi = 0$ the tangent line is $r\chi$, while the chord joining $(0, 0)$ and $(1, 1)$ is $\chi$. For $0 < r < 1$, $u'' > 0$ so $u$ is convex, lying above its tangent and below its chord: $r\chi \le u(\chi) \le \chi$. For $r > 1$, $u'' < 0$ so $u$ is concave and the inequalities reverse: $\chi \le u(\chi) \le r\chi$. Dividing by $\chi$ gives $|u(\chi)/\chi - 1| \le |r - 1|$ in both cases.

What values of $r$ occur in real erbium waveguides and fibers? Raising the launched pump power suppresses the relative decay term $P'_{\rm sat}/A$, but leaves $r = (\Gamma_{\rm p}\Sigma_{\rm p})/(\Gamma_{\rm s}\Sigma_{\rm s})$ completely unchanged. For C-band amplification ($1530\text{--}1555\ \mathrm{nm}$) pumped at either $1480\ \mathrm{nm}$ or $980\ \mathrm{nm}$, erbium cross sections typically yield $r \approx 0.2\text{--}0.6$ (in the numerical example of Section 7, $r \simeq 0.41$; in the L-band above $1570\ \mathrm{nm}$, smaller signal cross sections can give $r \gtrsim 1$). Because $r$ is generally not close to $1$, (14) is only heuristic—yet notice that any $r \in (0, 1]$ makes $1 - (1 - \chi)^r$ *less* curved than the uniform-pump Rigrod logarithm $-\ln(1 - \chi)$ ($r \to 0^+$). Dynamic pump absorption therefore makes the rational gain law *more* accurate than in a uniformly pumped Rigrod amplifier, provided $P_{\rm sat}$ is chosen to match the operating compression interval rather than $A/G_0$.

---

## 5. Choosing $P_{\rm sat}$ for a specified compression range, and the three saturation scales

Suppose we want (1) to represent the amplifier up to a chosen maximum compression $D_{\max}\ \mathrm{dB}$ (with $0 < D_{\max} < 10\log_{10} G_0$), corresponding to

$$
X = 1 - 10^{-D_{\max}/10} = 1 - e^{-d_{\max}},
\qquad
0 < X < 1 - \frac{1}{G_0}.
$$

Since $W(0) = 0$, the secant chord connecting the two endpoints $(0, 0)$ and $(X, W(X))$ of the exact output curve (12) is

$$
W_{\rm line}(\chi) = C_X \chi,
\qquad
C_X = \frac{W(X)}{X}.
$$

Replacing $P_{\rm s,out} = PG$ by $W_{\rm line}(\chi) = C_X(1 - G/G_0)$ reverses the steps of (2) and determines the **endpoint-matched (secant) input saturation power** $P_{\rm sat}^{[X]}$:

$$
\begin{aligned}
PG &\simeq C_X\!\left(1 - \frac{G}{G_0}\right),\\
G\!\left(P + \frac{C_X}{G_0}\right) &\simeq C_X,\\
G(P) &\simeq \frac{G_0}{1 + P/P_{\rm sat}^{[X]}},\\
P_{\rm sat}^{[X]} &= \frac{C_X}{G_0}
                   = \frac{W(X)}{G_0 X}
                   = \frac{A\big[1 - (1 - X)^r\big] - P'_{\rm sat}\ln(1 - X)}
                          {X\big[G_0 - 1/(1 - X)\big]}.
\end{aligned}
\tag{15}
$$

Equivalently, since $W(X) = P(X)G_0(1 - X)$, (15) satisfies $P_{\rm sat}^{[X]} = [(1 - X)/X]P(X) = P(d_{\max})/(e^{d_{\max}} - 1)$: by construction, the rational curve with $P_{\rm sat} = P_{\rm sat}^{[X]}$ is **exact at both endpoints** ($\chi = 0$ and $\chi = X$) for *any* $r > 0$, retaining both finite $G_0$ and spontaneous-decay savings. Section 6 quantifies the small bowing error in the interior $(0, X)$.

### 5.1 Initial-slope and half-gain saturation powers

Two standard choices of $P_{\rm sat}$ correspond to limiting cases of (15).

**Initial-slope saturation power ($X \to 0^+$).** As $X \to 0^+$, $C_X = W(X)/X \to W'(0)$. Writing $W(\chi) = [G(\chi)/(G(\chi) - 1)]H(\chi)$ and using $H(0) = 0$ eliminates the derivative of $G/(G - 1)$ at $\chi = 0$:

$$
W'(0)
= \left.\frac{\mathrm d}{\mathrm d\chi}\!\left(\frac{G}{G - 1}\right)\right|_0 \underbrace{H(0)}_{=\,0}
+ \frac{G_0}{G_0 - 1}\,H'(0)
= \frac{G_0}{G_0 - 1}\,H'(0).
$$

Differentiating $H(\chi) = A[1 - (1 - \chi)^r] - P'_{\rm sat}\ln(1 - \chi)$ gives $H'(\chi) = A r(1 - \chi)^{r - 1} + P'_{\rm sat}/(1 - \chi)$, so $H'(0) = A r + P'_{\rm sat} = K_0$. Dividing $W'(0)$ by $G_0$ yields

$$
\boxed{
P_{\rm sat}^{\rm slope}
= \frac{A r + P'_{\rm sat}}{G_0 - 1}
= \frac{K_0}{G_0 - 1}.
}
\tag{16}
$$

*(Direct check in $P$: differentiating the steady-state balance $\mathcal S(g) = P(e^g - 1)$ with respect to $P$ at $P = 0$ gives $\mathcal S'(g_0)(\mathrm d g/\mathrm d P)_0 = e^{g_0} - 1$, i.e., $-K_0(\mathrm d g/\mathrm d P)_0 = G_0 - 1$. Since $\mathrm d G/\mathrm d P = G\,\mathrm d g/\mathrm d P$, this gives $(\mathrm d G/\mathrm d P)_0 = -G_0(G_0 - 1)/K_0 = -G_0/P_{\rm sat}^{\rm slope}$, matching the derivative of (1) at $P = 0$.)*

**Half-gain ($3.01\ \mathrm{dB}$) saturation power ($X = 1/2$).** Setting $X = 1/2$ corresponds to $G = G_0/2$ ($d = \ln 2$, or $10\log_{10} 2 = 3.0103\ \mathrm{dB}$ compression). In (1), $G(P) = G_0/2$ occurs precisely at $P = P_{\rm sat}$. Provided $G_0 > 2$ (an amplifier with $G_0 \le 2$ reaches transparency $G = 1$ before its linear gain can halve), both (11) at $d = \ln 2$ and (15) at $X = 1/2$ give

$$
\boxed{
P_{\rm sat}^{1/2}
= \frac{A\big(1 - 2^{-r}\big) + P'_{\rm sat}\ln 2}{G_0/2 - 1}
},
\qquad G_0 > 2.
\tag{17}
$$

(If a specification defines compression at exactly $3.000\ \mathrm{dB}$ rather than a factor of $2$, evaluate (15) at $X = 1 - 10^{-0.3} \simeq 0.49881$.)

### 5.2 Hierarchy of the three saturation power scales—and output saturation power

Equations (7), (16), and (17) clarify a frequent source of confusion in EDFA and EDWA modeling by separating three distinct quantities that all carry the name "saturation power":

- **Intrinsic cross-sectional saturation power $P'_{\rm sat} = h\nu_{\rm s} A_N/(\Gamma_{\rm s}\Sigma_{\rm s}\tau_2)$:** Set purely by transverse confinement, cross sections, and $\tau_2$ (typically $0.1\text{--}5\ \mathrm{mW}$), independent of pump power and device length $L$.
- **Pumped reservoir / 3 dB output saturation power ($\sim 10\text{--}500\ \mathrm{mW}$):** The restoring slope $K_0 = P'_{\rm sat} + q r P_{\rm p,out,0}$ and the **3 dB output saturation power** $P_{\rm s,out}^{1/2} \equiv W(1/2) = (G_0/2)P_{\rm sat}^{1/2} = [G_0/(G_0 - 2)][A(1 - 2^{-r}) + P'_{\rm sat}\ln 2]$ measure the power scale at the *output* of the amplifier. For $G_0 \gg 2$, $P_{\rm s,out}^{1/2} \simeq A(1 - 2^{-r}) + P'_{\rm sat}\ln 2$ is virtually **independent of $G_0$** and grows linearly with residual pump power $P_{\rm p,out,0}$.
- **Amplifier input saturation power $P_{\rm sat}$ ($\sim \mathrm{\mu W}$ at high gain):** Dividing the output/restoring power scale by $G_0 - 1$ (or $G_0 - 2$) converts it to an *input* power. In a high-gain amplifier ($G_0 \sim 10^3\text{--}10^5$), $P_{\rm sat}$ can be orders of magnitude *smaller* than $P'_{\rm sat}$, while still scaling as $P_{\rm p,out,0}/G_0$ with pump power.

**Why the initial-slope and half-gain input scales differ.** When $G_0 \gg 2$ and pump absorption dominates over decay savings ($A(1 - 2^{-r}) \gg P'_{\rm sat}\ln 2$), the ratio of (17) to (16) reduces to a universal function of $r$:

$$
\frac{P_{\rm sat}^{1/2}}{P_{\rm sat}^{\rm slope}}
\simeq \frac{2A(1 - 2^{-r})/G_0}{A r/G_0}
= \frac{2\big(1 - 2^{-r}\big)}{r}.
\tag{18}
$$

In the uniform-pump Rigrod limit ($r \to 0^+$), this ratio is $2\ln 2 \simeq 1.39$ ($1.42\ \mathrm{dB}$). At $r = 0.41$ (typical 1480 nm/1550 nm erbium cross sections), it is $1.21$ ($0.82\ \mathrm{dB}$): even under arbitrarily strong pumping, matching the initial slope at $P = 0$ underestimates the input power required to halve the gain by $(1.21 - 1)/1.21 \simeq 17\%$. Only at $r = 1$ do the two scales coincide ($r > 1$ reverses the ordering, making $P_{\rm sat}^{1/2} < P_{\rm sat}^{\rm slope}$).

---

## 6. Exact gain error at fixed signal input power

To test how accurately $G_{\rm fit}(P) = G_0/(1 + P/P_{\rm sat})$ predicts the gain at the **same physical signal input power $P$** for any chosen $P_{\rm sat} > 0$, set $C = G_0 P_{\rm sat}$. Parameterize the true steady-state curve by $\chi \in [0, 1 - 1/G_0)$, where the exact gain is $G(P) = G_0(1 - \chi)$ and the exact input power is $P = W(\chi)/G(P) = W(\chi)/[G_0(1 - \chi)]$. Substituting $P/P_{\rm sat} = W(\chi)/[C(1 - \chi)]$ into $G_{\rm fit}(P)/G(P)$ gives

$$
\begin{aligned}
\frac{G_{\rm fit}(P)}{G(P)}
&= \frac{G_0}{1 + P/P_{\rm sat}}\cdot\frac{1}{G_0(1 - \chi)}
 = \frac{1}{(1 - \chi)\!\left[1 + \dfrac{W(\chi)}{C(1 - \chi)}\right]}\\
&= \frac{1}{1 - \chi + W(\chi)/C}
 = \frac{1}{1 - \epsilon(\chi)},\\
\epsilon(\chi) &= \chi - \frac{W(\chi)}{C},\\
\Delta_{\rm dB}(\chi)
&= 10\log_{10}\!\frac{G_{\rm fit}(P)}{G(P)}
 = -10\log_{10}\big[1 - \epsilon(\chi)\big].
\end{aligned}
\tag{19}
$$

Notice that $1 - \epsilon(\chi) = (1 - \chi) + W(\chi)/C > 0$ holds everywhere on $[0, 1 - 1/G_0)$ for every $C > 0$, so $\Delta_{\rm dB}(\chi)$ is always finite. A positive error ($\epsilon > 0$, $\Delta_{\rm dB} > 0$) means $G_{\rm fit}(P) > G(P)$ (the rational law overestimates the gain). Crucially, (19) converts the vertical gap between $W(\chi)$ and the line $C\chi$ directly into the gain error at fixed $P$, without requiring an outer root-find for $G(P)$.

### 6.1 Strict convexity for $0 < r \le 1$ and the location of peak error

For the standard C-band regime $0 < r \le 1$, differentiating $H(\chi)$ in (12) twice gives

$$
\begin{aligned}
H'(\chi) &= A r(1 - \chi)^{r - 1} + \frac{P'_{\rm sat}}{1 - \chi} > 0,\\
H''(\chi) &= A r(1 - r)(1 - \chi)^{r - 2} + \frac{P'_{\rm sat}}{(1 - \chi)^2} > 0
\end{aligned}
$$

(strictly positive because $P'_{\rm sat} > 0$ and $A r(1 - r) \ge 0$). Next write the pass-through multiplier in (12) as $J(\chi) = G/(G - 1) = 1 + 1/(G - 1)$ with $G(\chi) = G_0(1 - \chi) > 1$. Since $\mathrm d G/\mathrm d\chi = -G_0$,

$$
J'(\chi) = \frac{G_0}{(G - 1)^2} > 0,
\qquad
J''(\chi) = \frac{2 G_0^2}{(G - 1)^3} > 0.
$$

With $W(\chi) = J(\chi)H(\chi)$ and $H(\chi) \ge 0$, every term in the first and second derivatives of $W$ is nonnegative and $J H'' > 0$, establishing **strict convexity** on $[0, 1 - 1/G_0)$:

$$
W'(\chi) = J' H + J H' > 0,
\qquad
W''(\chi) = J'' H + 2 J' H' + J H'' > 0.
\tag{20}
$$

Strict convexity immediately determines the sign of the error for both standard fits when $0 < r \le 1$:

- **Initial-slope fit ($C = W'(0)$):** A strictly convex curve lies strictly above its tangent line ($W(\chi) > W'(0)\chi$ for $\chi > 0$), so $\epsilon(\chi) < 0$ and **the initial-slope fit systematically underestimates the gain** at all $P > 0$.
- **Endpoint secant fit ($C = C_X = W(X)/X$):** A strictly convex curve lies strictly below its secant chord on $(0, X)$ ($W(\chi) < C_X \chi$) and strictly above it for $\chi > X$, so **the endpoint fit slightly overestimates the gain inside $(0, X)$** ($\Delta_{\rm dB} > 0$), is exact at $\chi = 0$ and $\chi = X$, and underestimates the gain if extrapolated past $\chi = X$.

*(For $r > 1$, the first term of $H''(\chi)$ is negative; in the high-gain, strongly pumped limit this makes $W(\chi)$ concave so the error signs reverse, whereas in intermediate cases (19) and (20) can be evaluated directly.)*

For the secant fit $C = C_X$ with $0 < r \le 1$, we have $\epsilon(0) = \epsilon(X) = 0$ and $\epsilon''(\chi) = -W''(\chi)/C_X < 0$. By the mean-value theorem and strict monotonicity of $W'(\chi)$, $W'(0) < C_X < W'(X)$, so $\epsilon'(\chi) = 1 - W'(\chi)/C_X$ has a **unique, bracketed root** $\chi_{\rm peak} \in (0, X)$ where $\epsilon(\chi)$—and hence $\Delta_{\rm dB}(\chi) = -10\log_{10}[1 - \epsilon(\chi)]$—attains its global maximum on $[0, X]$:

$$
\boxed{W'(\chi_{\rm peak}) = C_X}.
\tag{21}
$$

In the high-gain, pump-dominated regime ($G_0(1 - X) \gg 1$ and $P'_{\rm sat} \ll A r$) for any $r > 0$ ($r \ne 1$), $W(\chi) \simeq A[1 - (1 - \chi)^r]$ makes (21) solvable in closed form:

$$
\begin{aligned}
A r(1 - \chi_{\rm peak})^{r - 1}
&= \frac{A\big[1 - (1 - X)^r\big]}{X},\\
(1 - \chi_{\rm peak})^{r - 1}
&= \frac{1 - (1 - X)^r}{r X},\\
(1 - \chi_{\rm peak})^{1 - r}
&= \frac{r X}{1 - (1 - X)^r},\\
\chi_{\rm peak}
&= 1 - \left[\frac{r X}{1 - (1 - X)^r}\right]^{1/(1 - r)}.
\end{aligned}
$$

Notice that the pump power scale $A = q P_{\rm p,out,0}$ **cancels completely**: both $\chi_{\rm peak}$ and the resulting peak dB error depend almost solely on $r$ and $X$. This explains why the maximum dB error of the rational fit is nearly invariant to pump power even as $P_{\rm sat}$ itself changes by orders of magnitude! For example, up to half gain ($X = 1/2$), this analytical limit gives $+0.191\ \mathrm{dB}$ peak error in the Rigrod limit ($r \to 0^+$, at $1.42\ \mathrm{dB}$ compression), $+0.1115\ \mathrm{dB}$ at $r = 0.4097$ (at $1.383\ \mathrm{dB}$ compression), and $0\ \mathrm{dB}$ at $r = 1$.

### 6.2 Closed-form error bound over the entire interval (valid for all $r > 0$)

Let $M = \max_{0 \le t \le X} |W''(t)|$ and define the quadratic barrier $B(\chi) = M\chi(X - \chi)/(2 C_X)$ on $[0, X]$. (When $0 < r \le 1$, every term in $W''(\chi)$ in (20) increases strictly with $\chi$, so $M = W''(X)$ directly without searching over $t$.) Both auxiliary functions $B(\chi) + \epsilon(\chi)$ and $B(\chi) - \epsilon(\chi)$ vanish at $\chi = 0$ and $\chi = X$, and since $B''(\chi) = -M/C_X$ while $\epsilon''(\chi) = -W''(\chi)/C_X$, their second derivatives satisfy

$$
\big(B \pm \epsilon\big)''(\chi) = \frac{-M \mp W''(\chi)}{C_X} \le 0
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

## 7. Numerical example and standalone verification

Consider an illustrative heavily doped erbium waveguide section with internal powers and cross sections representative of integrated $1480\ \mathrm{nm}$-pumped $\mathrm{Er^{3+}}$ waveguides:

| Parameter | Value |
|---|---:|
| Pump and signal wavelengths, $(\lambda_{\rm p}, \lambda_{\rm s})$ | $1480\ \mathrm{nm}$ and $1550\ \mathrm{nm}$ |
| Length $L$ and peak ion concentration $N_0$ | $0.36\ \mathrm{m}$ and $3.25\times 10^{26}\ \mathrm{m^{-3}}$ |
| Effective doping area $A_N$ and lifetime $\tau_2$ | $3.0\ \mathrm{\mu m^2}$ and $3.0\ \mathrm{ms}$ |
| Modal overlap factors, $(\Gamma_{\rm p}, \Gamma_{\rm s})$ | $0.28$ and $0.28$ |
| Pump cross sections, $(\sigma_{\rm p,a}, \sigma_{\rm p,e})$ | $(3.60, 1.14)\times 10^{-25}\ \mathrm{m^2}$ |
| Signal cross sections, $(\sigma_{\rm s,a}, \sigma_{\rm s,e})$ | $(4.78, 6.79)\times 10^{-25}\ \mathrm{m^2}$ |

These parameters give optical depths $(a_{\rm p}, b_{\rm p}) = (11.7936, 15.5282)$ and $(a_{\rm s}, b_{\rm s}) = (15.6593, 37.9033)$, dimensionless ratios $r = 0.40968$ and $q = 0.95484$, pump-bleaching limit $g_\infty = 13.1281$ ($57.014\ \mathrm{dB}$), saturation energy $E_{\rm sat} = 1.187\ \mathrm{\mu J}$, intrinsic cross-sectional saturation power $P'_{\rm sat} = 0.3956\ \mathrm{mW}$, and signal-transparency pump threshold $P_{\rm p,th} = 6.518\ \mathrm{mW}$.

Solving the signal-free balance (9) once at each pump power, then evaluating (16), (17), and the exact peak-error condition (21) with the full $W(\chi)$ from (12), yields:

| Quantity | $150\ \mathrm{mW}$ pump | $500\ \mathrm{mW}$ pump |
|---|---:|---:|
| Small-signal gain, $10\log_{10} G_0$ | $56.142\ \mathrm{dB}$ | $56.759\ \mathrm{dB}$ |
| Signal-free residual pump, $P_{\rm p,out,0}$ | $138.156\ \mathrm{mW}$ | $488.098\ \mathrm{mW}$ |
| Restoring slope, $K_0 = A r + P'_{\rm sat}$ | $54.439\ \mathrm{mW}$ | $191.329\ \mathrm{mW}$ |
| Pumped recovery time, $\tau_{\rm rec} = E_{\rm sat}/K_0$ | $21.80\ \mathrm{\mu s}$ | $6.20\ \mathrm{\mu s}$ |
| 3 dB output saturation power, $P_{\rm s,out}^{1/2} = W(1/2)$ | $32.886\ \mathrm{mW}$ | $115.488\ \mathrm{mW}$ |
| Input saturation power from initial slope, $P_{\rm sat}^{\rm slope}$ | $0.13233\ \mathrm{\mu W}$ | $0.40354\ \mathrm{\mu W}$ |
| Input saturation power at half gain, $P_{\rm sat}^{1/2}$ | $0.15988\ \mathrm{\mu W}$ | $0.48715\ \mathrm{\mu W}$ |
| Peak error of half-gain fit over $[0, 3.01\ \mathrm{dB}]$ | $+0.11214\ \mathrm{dB}$ | $+0.11167\ \mathrm{dB}$ |
| True compression at that peak error | $1.3837\ \mathrm{dB}$ | $1.3833\ \mathrm{dB}$ |

*(Why the ideal small-signal gain is so large—and what changes in a real 36 cm waveguide or long fiber:)* Without loss or ASE, $150\ \mathrm{mW}$ of pump already bleaches this $36\ \mathrm{cm}$ waveguide close to $g_\infty$ ($57.0\ \mathrm{dB}$), making $G_0 \sim 4\times 10^5$ and pushing the input saturation powers down below $0.5\ \mathrm{\mu W}$. In an actual heavily doped waveguide of this length, passive background loss (e.g., $\sim 3.6\ \mathrm{dB}$ at $10\ \mathrm{dB/m}$), bidirectional ASE self-saturation, and pair-induced quenching hold the realized small-signal gain closer to $35\text{--}40\ \mathrm{dB}$ and raise the measured input saturation power into the $5\text{--}25\ \mathrm{\mu W}$ range (while in a moderate-gain $15\text{--}25\ \mathrm{dB}$ EDFA or short EDWA where ASE depletion is weak, the ideal model predicts $G_0$ and $P_{\rm sat}$ directly). The benchmark here tests the rational approximation (1) against the exact distributed two-level equations (3)–(4) with zero fitting fudge factors.

**Signed gain error $\Delta_{\rm dB}$ evaluated at the same input power $P$.** Each column holds $P_{\rm sat}$ fixed across all rows; the $6\ \mathrm{dB}$ row deliberately extrapolates the half-gain fit past its $[0, 3.0103\ \mathrm{dB}]$ matching interval:

| True compression | Slope fit, $150\ \mathrm{mW}$ | Half-gain fit, $150\ \mathrm{mW}$ | Slope fit, $500\ \mathrm{mW}$ | Half-gain fit, $500\ \mathrm{mW}$ |
|---|---:|---:|---:|---:|
| $1.000\ \mathrm{dB}$ | $-0.061\ \mathrm{dB}$ | $+0.104\ \mathrm{dB}$ | $-0.061\ \mathrm{dB}$ | $+0.104\ \mathrm{dB}$ |
| $3.000\ \mathrm{dB}$ | $-0.428\ \mathrm{dB}$ | $+0.001\ \mathrm{dB}$ | $-0.426\ \mathrm{dB}$ | $+0.001\ \mathrm{dB}$ |
| $10\log_{10} 2\ \mathrm{dB}$ | $-0.430\ \mathrm{dB}$ | $0$ | $-0.428\ \mathrm{dB}$ | $0$ |
| $6.000\ \mathrm{dB}$ | $-1.168\ \mathrm{dB}$ | $-0.517\ \mathrm{dB}$ | $-1.162\ \mathrm{dB}$ | $-0.514\ \mathrm{dB}$ |

The Python script below uses only the standard library. The bisection solver expects a monotonically increasing function with a bracketed root: the first call solves $-\mathcal S(g_0) = 0$ on $[0, g_\infty]$, and the second solves $W'(\chi_{\rm peak}) - C_{1/2} = 0$ on $[0, 1/2]$. Built-in assertions substitute every sampled point back into the steady-state balance of (8) and verify that the curve-error identity (19) agrees with a direct evaluation of $G_{\rm fit}(P)/G(P)$ to machine precision.

```python
from math import exp, expm1, log, log1p, log10

def root(fun, lo, hi):
    assert fun(lo) <= 0 <= fun(hi)
    for _ in range(80):
        mid = (lo + hi) / 2
        if fun(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

# SI units throughout. Cross-section pairs are (absorption, emission).
h, c = 6.62607015e-34, 299792458.0
lp, ls = 1480e-9, 1550e-9
L, N, area, tau = 0.36, 3.25e26, 3e-12, 3e-3
Gp, Gs = 0.28, 0.28  # modal overlaps
pa, pe = 3.60e-25, 1.14e-25
sa, se = 4.78e-25, 6.79e-25
a, b = L * Gs * N * sa, L * Gs * N * (sa + se)
q, r = lp / ls, Gp * (pa + pe) / (Gs * (sa + se))
ginf = b * pa / (pa + pe) - a
Esat = h * (c / ls) * area / (Gs * (sa + se))
Pprime = Esat / tau  # intrinsic saturation power P'_sat in W

def check(pump):
    def supply(g):
        return -q * pump * expm1(r * (g - ginf)) - Pprime * (g + a)

    g0 = root(lambda g: -supply(g), 0.0, ginf)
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

    print("Pump (mW), gain (dB), residual (mW), K0 (mW):",
          1e3 * pump, 10 * log10(G0), 1e3 * residual, 1e3 * K0)
    print("Recovery time (us), 3 dB output sat power (mW):",
          1e6 * tau_rec, 1e3 * pout_half)
    print("Slope and half-gain input powers (uW):", 1e6 * slope, 1e6 * half)
    print("Peak compression and error (dB):",
          -10 * log10(1 - peak), error(peak, half))
    print("Compression, slope error, half-gain error (dB)")
    for D in (1.0, 3.0, 10 * log10(2), 6.0):
        x = 1 - 10 ** (-D / 10)
        print(D, error(x, slope), error(x, half))

for pump in (0.150, 0.500):
    check(pump)
```

---

## 8. Practical modeling guide for erbium waveguides and fibers

- **Small-signal perturbations and transient recovery near $P = 0$:** Use $P_{\rm sat}^{\rm slope} = K_0/(G_0 - 1)$ from (16) for the initial saturation slope and $\tau_{\rm rec} = E_{\rm sat}/K_0$ for the pump-accelerated gain recovery time. Remember that a steady-state gain-vs.-power curve alone cannot separate $P'_{\rm sat}$ (and thus $\tau_2$) from the pump-restoring term $A r$.
- **Steady-state gain over a specified compression window $[0, D_{\max}]$:** Use the endpoint-matched scale $P_{\rm sat}^{[X]}$ in (15) (or $P_{\rm sat}^{1/2}$ in (17) for a $3\ \mathrm{dB}$ window) and evaluate (19) or (21) to verify the interior accuracy.
- **Deep saturation ($G \to 1$), pulse/comb amplification, or slow transients:** Do not extrapolate (1) toward transparency, where $G_{\rm fit} \to 0$ whereas the physical gain approaches $1$. Instead, use the exact steady-state parameterization (11) or integrate the scalar reservoir ODE (8) (with multi-line photon extraction when amplifying WDM channels or electro-optic/Kerr combs).
- **Real waveguides and fibers with passive loss, ASE, or concentration quenching:** Distributed background attenuation ($\alpha_j$ in integrated waveguides), strong bidirectional ASE (in $>20\text{--}25\ \mathrm{dB}$ EDFAs and EDWAs, where signal injection redirects power previously consumed by ASE), and nonlinear ion-ion decay (cooperative upconversion $\propto f^2$ and pair-induced quenching at high $N_0$) break the exact spatial closure of (8) because the spatial integrals no longer depend solely on $\bar f$ and co- versus counter-pumping cease to be equivalent. **Even when the scalar two-level reduction fails, the straight-line diagnostic (2) and the exact error identity (19) remain completely valid:** measure or simulate $G(P)$ at fixed pump power with background ASE subtracted from the signal channel, determine $G_0 = \lim_{P\to 0^+} G(P)$, plot $P_{\rm s,out}$ linearly against $\chi = 1 - G/G_0$, set $P_{\rm sat}^{[X]} = P_{\rm s,out}(X)/(G_0 X)$, and read off the exact dB fit error across $[0, X]$ directly from $\Delta_{\rm dB}(\chi) = -10\log_{10}[1 - \chi + P_{\rm s,out}(\chi)/(G_0 P_{\rm sat}^{[X]})]$.
