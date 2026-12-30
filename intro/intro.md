---
title: "Why Expanding Blast Waves Ripple: Certifying the Vishniac Instability"
author: "Michaël Perreault"
description: "A plain-English companion to the computer-assisted proof of the Vishniac overstability of the three-dimensional Sedov-Taylor blast wave at gamma = 11/10 and ell = 40, together with exact gamma = 5/3 symmetry checks."
date: "2026-12-30"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Why expanding blast waves ripple"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A point explosion in a uniform gas drives a spherical shock wave whose radius grows like $\tau_{\mathrm{phys}}^{2/5}$, known as the Sedov-Taylor blast wave. When the gas cools easily so its effective adiabatic index $\gamma$ drops near $1.1$, the shocked gas piles into a thin, dense shell that can wobble and amplify ripples across the shock front. This oscillatory instability was proposed in thin-shell form by Vishniac in 1983 and solved numerically for finite-thickness spherical waves by Ryu and Vishniac in 1987. This plain-English companion explains how we turn that classical numerical eigenvalue into a rigorous computer-assisted proof: certifying the exact background wave, verifying two exact damped symmetry modes at $\gamma = 5/3$, controlling the singular origin through a central-tail Banach contraction, and trapping the complex Vishniac overstability eigenvalue $s_* \approx 0.48700139 + 3.21260782\,i$ at $\gamma = 11/10$ and $\ell = 40$ inside a closed contour of winding number $W = 1$.

**Keywords.** Sedov-Taylor blast wave, Vishniac instability, overstability, self-similar shock, computer-assisted proof, interval arithmetic, Lean 4.

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25798690](https://doi.org/10.5281/zenodo.25798690). Preprint. CC BY 4.0.*

# When a spherical explosion refuses to stay smooth {#sec.intro}

In the 1940s, Taylor [Tay50], Sedov [Sed46], and von Neumann independently solved the equations for a strong point explosion expanding into a cold uniform gas of density $\rho_0$. Because neither the explosion energy $E$ nor the ambient density $\rho_0$ sets a fixed length or time scale, the blast radius must grow as a power law $R(\tau_{\mathrm{phys}}) \propto (E/\rho_0)^{1/5} \tau_{\mathrm{phys}}^{2/5}$, and the radial profiles of velocity, density, and pressure collapse onto fixed functions of the dimensionless similarity radius $\xi = r / R(\tau_{\mathrm{phys}}) \in (0, 1]$.

If the gas behaves like a monatomic ideal gas ($\gamma = 5/3$), the density behind the shock jumps by only a factor of four ($G_2 = (\gamma+1)/(\gamma-1) = 4$), and we verify two exact damped symmetry modes at $s = -1$ and $s = -2/5$. In astrophysical shocks where energy losses are modeled by a softer constant effective adiabatic index toward $\gamma = 1.1$, the density jump increases to $G_2 = 21$ and sweeps almost all of the swept-up mass into a razor-thin shell just behind $\xi = 1$. In 1983, Vishniac [Vis83] introduced a thin-shell linear stability model for angular harmonic $\ell$ and growth ansatz $\delta R / R \propto \tau_{\mathrm{phys}}^s$, predicting oscillatory instability; in 1987, Ryu and Vishniac [RV87] solved the full finite-thickness spherical linearized equations numerically and located maximum overstability near $\ell \approx 40$ at $\gamma = 1.1$, where a complex conjugate pair of eigenvalues $s_*$ lies in the right half-plane $\mathrm{Re}(s_*) > 0$. Because $\mathrm{Im}(s_*) \ne 0$, the shell both oscillates and grows exponentially in logarithmic time $\ln \tau_{\mathrm{phys}}$ (an overstability).

![Spherical blast-wave ripple and certified stability plane. Panel (a) illustrates an $\ell = 40$ angular corrugation on the spherical shock front at $\gamma = 11/10$. Panel (b) compares the certified $\gamma = 5/3$ exact damped symmetry anchors at $s = -1$ (time-shift invariance, $\ell = 0$) and $s = -2/5$ (spatial-translation invariance, $\ell = 1$) in the stable left half-plane against the certified complex Vishniac overstability eigenvalue $s_* \approx 0.48700139 + 3.21260782\,i$ at $\gamma = 11/10, \ell = 40$ strictly inside the unstable half-plane $\mathrm{Re}(s) > 0$.](figures/fig1_blast_overstability.pdf)

<!-- audio-description
Two-panel figure. Panel (a) shows a dashed grey circle representing the unperturbed spherical shock surrounded by a solid red 40-lobe corrugated ring representing the growing ell = 40 Vishniac ripple. Panel (b) plots the complex growth-rate plane with Re(s) from -1.25 to 0.75 and Im(s) from -0.4 to 3.8, showing a vertical dashed threshold at Re(s) = 0, two blue dots in the stable left half-plane at (-1, 0) and (-0.4, 0) for the exact gamma = 5/3 symmetry modes, and a red dot with error bars deep inside the shaded unstable right half-plane at (0.48700139, 3.21260782) for the certified Vishniac mode.
-->

Figure 1 contrasts those two stable $\gamma = 5/3$ symmetry modes in the left half-plane with the unstable $\ell = 40$ oscillatory ripple at $\gamma = 11/10$ in the right half-plane, setting up the four-stage certification strategy below.

# How the proof traps a complex eigenvalue {#sec.method}

Proving that a complex eigenvalue $s_*$ exists with $\mathrm{Re}(s_*) > 0$ requires solving a boundary-value problem on $(0, 1]$ whose coefficients have a regular singular point at the blast center $\xi = 0$ and depend analytically on the complex parameter $s$. Standard floating-point shooting can locate a candidate root, yet floating-point arithmetic can miss rounding drift, fail near the singular origin, or miss roots without a global topological count.

Our proof replaces heuristic shooting with four interlocking, machine-checked steps:

1. **Exact background and Rankine-Hugoniot jumps.** Using Sedov's exact parametric integration in $w = \gamma v - 1$ together with a Lean 4 formalization of the strong-shock conservation laws, we certify the unperturbed flow and verify the two exact damped symmetry eigenvalues at $\gamma = 5/3$: radial time-shift invariance ($\ell = 0, s = -1$) and spatial-translation invariance ($\ell = 1, s = -2/5$).
2. **Central-tail Banach contraction at the origin.** At $\xi = 0$, the linearized primal system has one blowing-up forbidden Frobenius mode ($\mathrm{Re}\,\lambda_{\mathrm{forb}} < -59.28$), corresponding to a unique decaying forbidden adjoint trajectory ($\mathrm{Re}(-\lambda_{\mathrm{forb}}) > 59.28$) separated by a spectral gap exceeding $65$ from the three admissible directions across an entire closed rectangle $R_0$ in the complex $s$-plane. A contraction mapping on $(0, \xi_{\min}]$ ($\xi_{\min} = 1/50$) encloses the exact Frobenius eigenvector and tail remainder without truncation heuristics.
3. **Zero-libm Lohner-QR shooting across $[0.02, 1]$.** Starting from the certified tail box at $\xi = 0.02$, a degree-13 Duhamel-Taylor integrator in zero-`libm` C99 directed-rounding interval arithmetic tracks the shifted adjoint dispersion function $D_\sigma(s)$ (propagating $e^{-\sigma(t - t_{\min})}\psi_{\mathrm{forb}}$) and its derivatives with exact Grönwall-Duhamel parameter-error bounds to the shock front $\xi = 1$, using discrete Gram-Schmidt QR re-orthogonalization at step boundaries [Loh87] to prevent wrapping blow-up.
4. **Winding number $W = 1$ and Krawczyk uniqueness.** Integrating the logarithmic derivative $D'_\sigma(s)/D_\sigma(s)$ along the 32-segment boundary $\partial R_0$ yields an outward-rounded winding-number interval $W_{\mathrm{iv}}$ whose real part lies inside $[0.9753, 1.0280] \subset (0.5, 1.5)$. Combined with a Morera integral check and analyticity across $R_0$, the Argument Principle forces $W = 1$ (a unique simple zero inside $R_0$), which a local complex Krawczyk contractor pins to max-norm radius below $8.8 \times 10^{-8}$ at $s_* \approx 0.48700139 + 3.21260782\,i$.

Together, these four steps trap the unique complex eigenvalue $s_*$ at $\gamma = 11/10$ and $\ell = 40$ while confirming the exact $\gamma = 5/3$ symmetry modes.

# Acknowledgements {-}

We are grateful to Ethan T. Vishniac, whose linear stability formulation in *The dynamic and gravitational instabilities of spherical shocks* [Vis83], together with Leonid I. Sedov's and Geoffrey I. Taylor's self-similar blast-wave solution [Sed46, Tay50] and Dongsu Ryu's finite-thickness spherical analysis [RV87], led us to the certified complex dispersion problem on which this paper is built.

# Use of AI {-}

Claude (Anthropic), Gemini (Google), ChatGPT (OpenAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {-}

The full technical derivations, C99 interval certifier, 60-digit `mpmath` cross-check, and Lean 4 formalization are presented in the accompanying research paper *Certified complex Vishniac overstability of the three-dimensional Sedov-Taylor blast wave* (`paper.md`).

# References {-}

**[RV87]** D. Ryu and E. T. Vishniac, *The growth of linear perturbations of adiabatic shock waves*, Astrophys. J. **313** (1987), 820-841, doi:10.1086/165021.

**[Sed46]** L. I. Sedov, *Propagation of strong shock waves*, J. Appl. Math. Mech. (Prikl. Mat. Mekh.) **10** (1946), 241-250.

**[Tay50]** G. I. Taylor, *The formation of a blast wave by a very intense explosion. I. Theoretical discussion*, Proc. R. Soc. Lond. A **201** (1950), 159-174, doi:10.1098/rspa.1950.0049.

**[Vis83]** E. T. Vishniac, *The dynamic and gravitational instabilities of spherical shocks*, Astrophys. J. **274** (1983), 152-167, doi:10.1086/161433.
