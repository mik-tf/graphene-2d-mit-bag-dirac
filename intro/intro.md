---
title: "Why punching a hole breaks a relativistic energy bound"
description: "A plain-language companion introduction to Riesz means of the two-dimensional infinite-mass Dirac operator on massive disks, cylinders, and annuli: why a solid graphene disk obeys Berezin-Li-Yau bounds at every mass, while a graphene ring or rolled-up ribbon breaks them."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Why punching a hole breaks a relativistic energy bound"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Electrons confined inside a circular graphene quantum dot obey the two-dimensional Dirac equation with an infinite-mass boundary wall, yet their averaged energy levels stay strictly below their classical Weyl average at every particle mass. Rolling the sheet into a cylinder or punching a circular hole at tested radii $\rho \ge 0.10$ reverses this behavior by erasing the protective boundary curvature, while on a cylinder turning on a positive mass restores the bound at high momentum. It accompanies the research paper *Riesz means of the two-dimensional infinite-mass Dirac operator on massive disks, cylinders, and annuli*.

**Keywords.** Graphene quantum dots, Dirac operator, MIT bag model, Berezin-Li-Yau inequality, Riesz means, topology.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25641765](https://doi.org/10.5281/zenodo.25641765). CC BY 4.0; the accompanying code is MIT-licensed.*

# Drums, graphene flakes, and Weyl averages {#sec.intro}

Every confined quantum particle has a discrete list of allowed energy levels, much like the pure tones of a drumhead. In 1911 Hermann Weyl showed that the number of tones below a high cutoff depends, to leading order, only on the area of the drum and not on its shape. For an ordinary drum pinned along its edge (the Dirichlet Laplacian), Felix Berezin [Ber72] and Peter Li and Shing-Tung Yau [LY83] proved a remarkable universal law: if you average the eigenvalue count up to any cutoff $k$ (forming the *first Riesz mean*), the average never exceeds the smoothed Weyl average, on *any* shape in the plane, whether solid or full of holes.

In a one-atom-thick sheet of graphene, electrons do not obey the ordinary drum equation. They obey the two-dimensional Dirac equation, which combines quantum mechanics with relativity [BM87], [BFSV17]. Confining a Dirac electron inside a graphene flake requires an *infinite-mass* boundary wall (the planar analogue of the MIT bag model of quark confinement [CJJTW74]), which couples the two components of the wave at the edge instead of forcing them to zero. Because the wave does not vanish at the wall, Berezin's classical proof breaks down.

In an earlier paper [Per26], we showed that on a solid massless circular disk the averaged bound still holds: the first Riesz mean stays strictly below its Weyl average at every cutoff, pulled down by a negative curvature term proportional to $-k/12$. That left two natural questions: what happens when the particle has a positive mass $m > 0$, and does the averaged bound still hold on other shapes in the plane?

# On a solid disk, mass only strengthens the bound {#sec.disk}

The first main result of the new paper settles the solid disk for every mass $m \ge 0$. Adding a mass pushes every radial momentum level strictly upward, interpolating continuously between massless graphene ($m = 0$) and the ordinary pinned drum ($m \to \infty$, where Pólya's stronger unaveraged bound holds [FLPS23]).

By certifying a stronger quadratic average at $m = 0$ and applying an exact convexity identity in the squared momentum, the paper proves that the true relativistic energy Riesz mean stays strictly below its Weyl average at every cutoff $\Lambda > m$, every mass $m \ge 0$, and every averaging order $\gamma \ge 1$. Translated into sums of the first $n$ energy levels, this gives the sharp bound
$$
E_1(m) + E_2(m) + \cdots + E_n(m) > \frac{1}{6}\Bigl((4n + m^2)^{3/2} - m^3\Bigr),
$$
which smoothly joins the massless Dirac law $\frac{4}{3}n^{3/2}$ at $m = 0$ to the classical non-relativistic Li-Yau bound $nm + n^2/m$ at large $m$. Yet the unaveraged count still misbehaves: for every fixed finite mass $m \ge 0$, the exact count of levels below $k$ eventually climbs above and falls below its Weyl prediction by amounts of order $\sqrt{k}$, driven by the family of billiard paths shaped like inscribed squares.

# Punching a hole breaks the universal bound {#sec.annulus}

The real surprise arrives when we change the topology of the flake. On a solid disk, the boundary curves all the way around in one direction, giving Euler characteristic $\chi = 1$ and the helpful negative drift $-k/12$. On a flat ring (an annulus, modelling a graphene Corbino ring) or a rolled-up graphene ribbon (a flat cylinder), the outer and inner edges cancel topologically ($\chi = 0$). Without mass, both the boundary-length term and the curvature term vanish.

Once that safety margin disappears, the averaged bound breaks. Figure \ref{fig.intro} shows the first Riesz mean minus its Weyl average on the solid disk alongside two circular rings: the solid disk stays strictly below zero, while the rings cross cleanly above zero.

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{figures/disk_vs_annulus.png}
\caption{First Riesz mean minus the Weyl average for the massless infinite-mass Dirac operator on a solid disk (always negative) and on two planar rings with inner radii $0.5$ and $0.7$ (crossing strictly above zero).\label{fig.intro}}
\end{figure}

The paper explains the exact physical mechanism behind this failure on thin rings of width $W = 1 - \rho$. For an ordinary pinned drum across a narrow strip of width $W$, the lowest standing wave has frequency $\pi/W$, and the single-band quadratic Riesz mean can reach at most $\sqrt{3}/\pi \approx 55\%$ of the Weyl average. Under the infinite-mass Dirac condition, the standing-wave frequencies shift to half-integers, starting at $\pi/(2W)$ instead of $\pi/W$. Halving the confinement threshold doubles the single-band density of states, pushing the quadratic Riesz mean to $2\sqrt{3}/\pi \approx 110.3\%$ of the Weyl average (and the linear first Riesz mean above $102.5\%$) on every sufficiently thin planar ring. Certified interval arithmetic confirms that both bounds also fail at five thicker rings ($\rho \in \{0.10, 0.30, 0.50, 0.70, 0.85\}$), including a hole of radius $0.10$ removing only $1\%$ of the disk area.

# Cylinders, aspect ratios, and mass restoration {#sec.cyl}

On a flat cylinder of circumference $L$ and width $W$, exact two-dimensional Poisson summation uncovers an even sharper phase transition controlled by the aspect ratio $\alpha = L/W$. At zero mass, the order-1 average fails on every cylinder regardless of proportions, oscillating like $\pm\sqrt{k}$. For higher averaging orders $\gamma$, a single critical aspect ratio $\alpha_* \approx 1.7050$ splits all cylinders in two:

- **Long cylinders ($L/W < \alpha_*$):** No averaging order $\gamma$ ever repairs the inequality; the Riesz mean rises above its Weyl average at large $k$ for every $\gamma \ge 0$.
- **Wide cylinders ($L/W > \alpha_*$):** Above a finite critical averaging order $\gamma_* \ge 3/2$, Riesz means stay below the Weyl term at all cutoffs, and the exponential heat trace stays strictly below its Weyl prediction at every positive temperature.

Finally, turning on any positive mass $m > 0$ on a cylinder adds a negative linear drift $-m L k / (2\pi)$ that overwhelms the $\sqrt{k}$ oscillations and restores the order-1 Berezin-Li-Yau inequality at high momentum. Together, these results show that for two-dimensional Dirac confinement, Berezin-Li-Yau bounds are not purely local properties of area: they depend delicately on both topology and mass.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

Full proofs, the zero-libm C99 interval certificate, the independent 40-digit `mpmath` cross-check, and the Lean 4 formalization appear in the accompanying research paper *Riesz means of the two-dimensional infinite-mass Dirac operator on massive disks, cylinders, and annuli* (Version 1.0, 2026-12-25).

# References {#sec.refs .unnumbered}

[Ber72] F. A. Berezin, *Covariant and contravariant symbols of operators*, Izv. Akad. Nauk SSSR Ser. Mat. 36 (1972), 1134-1167. https://doi.org/10.1070/IM1972v006n05ABEH001913

[BFSV17] R. D. Benguria, S. Fournais, E. Stockmeyer and H. Van Den Bosch, *Spectral gaps of Dirac operators describing graphene quantum dots*, Math. Phys. Anal. Geom. 20 (2017), article 11. https://doi.org/10.1007/s11040-017-9242-4

[BM87] M. V. Berry and R. J. Mondragon, *Neutrino billiards: time-reversal symmetry-breaking without magnetic fields*, Proc. R. Soc. Lond. A 412 (1987), 53-74. https://doi.org/10.1098/rspa.1987.0080

[CJJTW74] A. Chodos, R. L. Jaffe, K. Johnson, C. B. Thorn and V. F. Weisskopf, *New extended model of hadrons*, Phys. Rev. D 9 (1974), 3471-3495. https://doi.org/10.1103/PhysRevD.9.3471

[FLPS23] N. Filonov, M. Levitin, I. Polterovich and D. A. Sher, *Pólya's conjecture for Euclidean balls*, Invent. Math. 234 (2023), 129-169. https://doi.org/10.1007/s00222-023-01198-1

[LY83] P. Li and S. T. Yau, *On the Schrödinger equation and the eigenvalue problem*, Comm. Math. Phys. 88 (1983), 309-318. https://doi.org/10.1007/BF01213210

[Per26] M. Perreault, *Riesz means and counting functions of the massless MIT bag Dirac operator on the disk and the ball*, preprint (2026). https://doi.org/10.5281/zenodo.25571375
