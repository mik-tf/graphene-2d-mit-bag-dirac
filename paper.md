---
title: "Riesz means of the two-dimensional infinite-mass Dirac operator on massive disks, cylinders, and annuli"
description: "Universal quadratic and relativistic energy Berezin-Li-Yau inequalities for the massive two-dimensional infinite-mass Dirac operator on the disk, contrasted with the topological breakdown of Berezin-type inequalities on flat cylinders and smooth bounded planar annuli."
author: "Michaël Perreault"
date: "2026-12-26"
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
header_title: "Riesz means of the 2D infinite-mass Dirac operator"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
  - \newtheorem{proposition}{Proposition}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We study the positive spectrum of the two-dimensional Dirac operator $D_m = -i(\sigma_1 \partial_1 + \sigma_2 \partial_2) + m\sigma_3$ with mass $m \ge 0$ and infinite-mass (MIT bag) boundary conditions on three model geometries of graphene quantum dots, nanoribbons, and Corbino rings: the unit disk $B_1$, flat cylinders $C_{L,W} = (\mathbb{R}/L\mathbb{Z}) \times [0, W]$, and concentric planar annuli $A_\rho = \{\rho < |x| < 1\} \subset \mathbb{R}^2$. On any smooth bounded planar domain $\Omega$, we prove $E_1(\Omega; m) > m$ and monotonicity of $k_j(\Omega; m)^2 = E_j(\Omega; m)^2 - m^2$ in $m \ge 0$. On $B_1$, we prove the quadratic Berezin-Li-Yau inequality $R_1^{\mathrm{sq}}(\mu; m) < \mu^2 / 8$ for all $\mu > 0$ and $m \ge 0$, deduce the relativistic energy Riesz-mean inequality $R_\gamma^{\mathrm{en}}(\Lambda; m) < W_\gamma^{\mathrm{en}}(\Lambda; m)$ for every $\gamma \ge 1$ and $m \ge 0$ together with $\sum_{j=1}^n E_j(m) > \frac{1}{6}((4n + m^2)^{3/2} - m^3)$, establish the massive two-term law $R_1^{\mathrm{mom}}(k; m) = \frac{1}{12}k^3 - (\frac{1}{12} + \frac{m}{2})k + O_m(k^{2/3})$, and show that Pólya's counting inequality still fails in both directions at every fixed finite $m \ge 0$. By contrast, on the flat cylinders and concentric annuli ($\chi = 0$) at $m = 0$, the order-1 Berezin-Li-Yau inequality breaks down. On every flat cylinder $C_{L,W}$, $R_\gamma - W_\gamma = \Omega_\pm(k^{1/2})$ for $\gamma \in [0, 3/2)$, while higher orders and the heat trace obey a sharp dichotomy at $\alpha_* = (L/W)_* \in [1.705030, 1.705044]$ ($\gamma_* = \infty$ for $L/W < \alpha_*$; $\gamma_* < \infty$ for $L/W > \alpha_*$), and any mass $m > 0$ restores $R_1^{\mathrm{mom}} < W_1^{\mathrm{mom}}$ at large $k$. On concentric planar annuli $A_\rho$, a quadratic-form comparison proves $R_1^{\mathrm{sq}}(\pi^2/(1-\rho)^2; A_\rho) > W_1^{\mathrm{sq}}$ for all $\rho \in (0.9152, 1)$ (limiting ratio $2\sqrt{3}/\pi \approx 1.1027$) and $R_1(\pi/(1-\rho); A_\rho) > W_1$ for all $\rho \in (0.9778, 1)$, while a zero-libm C99 certificate verifies strict violations across $\rho \in \{0.10, 0.30, 0.50, 0.70, 0.85\}$.

**Keywords.** Dirac operator, graphene quantum dot, MIT bag model, infinite-mass boundary condition, Berezin-Li-Yau inequality, Riesz means, Weyl law, Epstein zeta function, interval arithmetic.

*Version 1.1, 2026-12-26. DOI: [10.5281/zenodo.25641765](https://doi.org/10.5281/zenodo.25641765). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

In two spatial dimensions, the Dirac operator with infinite-mass boundary conditions models relativistic confinement of fermions in planar cavities and low-energy electronic states in graphene quantum dots and rings [BM87], [BFSV17]. It is the planar counterpart of the three-dimensional MIT bag model of Chodos, Jaffe, Johnson, Thorn, and Weisskopf [CJJTW74], and arises rigorously as the norm-resolvent limit of a whole-plane Dirac operator whose Lorentz-scalar mass tends to $+\infty$ outside the domain [ALMR19]; its non-relativistic limit as the interior mass $m \to \infty$ recovers the Dirichlet Laplacian [ALR17].

Spectral geometry for the two-dimensional infinite-mass Dirac operator has advanced rapidly for the principal positive eigenvalue $\lambda_1^+(\Omega; m)$. Benguria, Fournais, Stockmeyer, and Van Den Bosch [BFSV17] established a lower bound of order $|\Omega|^{-1/2}$ on the spectral gap, and Lotoreichik and Ourmières-Bonafos [LO19] proved a sharp upper bound attained only by the disk. Antunes, Benguria, Lotoreichik, and Ourmières-Bonafos [ABLO21] developed a nonlinear variational formulation, proved a Szegő-type inequality, and gave numerical evidence for the Dirac Faber-Krahn conjecture. Recently, Duran, Mas, and Sanz-Perela [DMS26a], [DMS26b] linked quantum-dot Dirac operators to $\bar{\partial}$-Robin Laplacians and proved a sharp Payne-Weinberger bound, and Ammari and Qiu [AQ26] resolved the strict Dirac Faber-Krahn inequality $\lambda_1^+(\Omega; m) \ge \lambda_1^+(B_{|\Omega|}; m)$ on simply connected planar domains for all $m \ge 0$.

Much less is known about the global spectrum and its semiclassical bounds. For the Dirichlet Laplacian on any bounded domain $\Omega \subset \mathbb{R}^d$, Berezin's inequality [Ber72] (equivalently the Li-Yau bound [LY83]) guarantees that the order-1 Riesz mean never exceeds its semiclassical Weyl term, while Pólya's conjecture for the counting function itself holds on Euclidean disks and balls by Filonov, Levitin, Polterovich, and Sher [FLPS23]. Because a Dirac eigenspinor extended by zero across $\partial\Omega$ fails to lie in the operator domain and the Dirac spectrum is unbounded below, Berezin's proof does not carry over. In an earlier paper [Per26], we showed that for the massless ($m = 0$) infinite-mass operator on the unit disk $B_1$ (and the three-dimensional MIT bag on the unit ball), the order-1 Riesz mean still obeys $R_1(k) < W_1(k)$ for all $k > 0$, with a negative curvature drift $R_1(k) = \frac{1}{12}k^3 - \frac{1}{12}k + O(k^{2/3})$, even though the counting function $N(k) - \frac{1}{4}k^2$ oscillates at order $\Omega_\pm(k^{1/2})$ on both sides of the Weyl term.

Two fundamental questions remained open after [Per26]:

1. **Mass dependence on the disk.** For the massive operator $D_m$ ($m > 0$) on $B_1$, do the quadratic Riesz mean $\sum (\mu - k_j(m)^2)_+$ and the true relativistic energy Riesz mean $\sum (\Lambda - E_j(m))_+^\gamma$ satisfy sharp Berezin-Li-Yau bounds for all $m \ge 0$? How does the massless two-term law (which has no boundary-length term) cross over to the non-relativistic Dirichlet Laplacian (which has perimeter term $-\frac{1}{2}k$ in $N$ and satisfies Pólya's inequality)?
2. **Domain universality and topology.** Does a universal order-1 Berezin-Li-Yau inequality $R_1(k; \Omega) \le W_1(k; \Omega)$ hold for the two-dimensional massless infinite-mass Dirac operator across general smooth bounded planar domains $\Omega \subset \mathbb{R}^2$, or does the vanishing of the boundary-length term make the inequality fail once the Euler characteristic $\chi(\Omega)$ drops from $1$ to $0$?

This paper resolves the disk question for all $m \ge 0$ and gives explicit $\chi = 0$ counterexamples on flat cylinders and concentric planar annuli. On the disk, universal quadratic and relativistic energy Berezin-Li-Yau inequalities hold for every $m \ge 0$, yet Pólya's counting inequality fails for every fixed finite $m \ge 0$. On every flat cylinder at $m = 0$, and on concentric planar annuli both in the thin-annulus regime and at five certified radii, the order-1 Berezin-Li-Yau inequality fails: on thin planar annuli the quadratic Riesz-mean ratio climbs to $2\sqrt{3}/\pi \approx 1.1027 > 1$, exactly twice the Dirichlet Laplacian single-band ceiling $\sqrt{3}/\pi \approx 0.5513 < 1$, because the infinite-mass boundary condition halves the lowest transverse confinement frequency from $\pi/W$ to $\pi/(2W)$.

## Setting and main results {#sec.results}

Let $\Omega \subset \mathbb{R}^2$ be a smooth bounded domain (or a flat cylinder $C_{L,W} = (\mathbb{R}/L\mathbb{Z}) \times [0, W]$) with outward unit normal $\mathbf{n} = (n_1, n_2)$ and complex normal $\nu = n_1 + i n_2$. With Pauli matrices $\sigma_1, \sigma_2, \sigma_3$, the two-dimensional Dirac operator with mass $m \ge 0$ and infinite-mass boundary conditions acts on $\psi = (u, v)^T \in L^2(\Omega; \mathbb{C}^2)$ as
$$
D_m = -i(\sigma_1 \partial_1 + \sigma_2 \partial_2) + m\sigma_3 = \begin{pmatrix} m & -2i\partial_z \\ -2i\partial_{\bar z} & -m \end{pmatrix},
\tag{1}
$$
on the $m$-independent domain
$$
\mathrm{Dom}(D_m) = \bigl\{ (u, v)^T \in H^1(\Omega; \mathbb{C}^2) : v = i\nu u \text{ on } \partial\Omega \bigr\}.
\tag{2}
$$
Here $\partial_z = \frac{1}{2}(\partial_1 - i\partial_2)$ and $\partial_{\bar z} = \frac{1}{2}(\partial_1 + i\partial_2)$. The anti-unitary involution $C\psi = \sigma_1 \bar{\psi}$ preserves $\mathrm{Dom}(D_m)$ and anticommutes with $D_m$, so the spectrum is discrete and symmetric about zero. We write $0 < E_1(\Omega; m) \le E_2(\Omega; m) \le \cdots$ for the positive eigenvalues repeated with multiplicity, and $k_j(\Omega; m) = \sqrt{E_j(\Omega; m)^2 - m^2}$ for the radial momenta (shown strictly positive in Proposition \ref{prop.mono} below).

For a domain $\Omega$ of area $|\Omega|$ we define the counting function $N(k; m) = \#\{j : k_j(\Omega; m) < k\}$, the momentum Riesz means $R_\gamma^{\mathrm{mom}}(k; m) = \sum_j (k - k_j(\Omega; m))_+^\gamma$, the quadratic Riesz mean $R_1^{\mathrm{sq}}(\mu; m) = \sum_j (\mu - k_j(\Omega; m)^2)_+$, and the relativistic energy Riesz means $R_\gamma^{\mathrm{en}}(\Lambda; m) = \sum_j (\Lambda - E_j(\Omega; m))_+^\gamma$. Their semiclassical Weyl terms are
$$
W_0(k) = \frac{|\Omega|}{4\pi} k^2, \qquad
W_\gamma^{\mathrm{mom}}(k) = \frac{|\Omega|}{2\pi} \frac{k^{\gamma+2}}{(\gamma+1)(\gamma+2)}, \qquad
W_1^{\mathrm{sq}}(\mu) = \frac{|\Omega|}{8\pi} \mu^2,
\tag{3}
$$
and for energy $\Lambda > m$,
$$
W_\gamma^{\mathrm{en}}(\Lambda; m) = \frac{|\Omega|}{4\pi} \gamma \int_m^\Lambda (\Lambda - E)^{\gamma-1} (E^2 - m^2)\,dE,
\tag{4}
$$
so that on the unit disk ($|\Omega| = \pi$), $W_1^{\mathrm{en}}(\Lambda; m) = \frac{1}{12}(\Lambda - m)^2(\Lambda + 2m)$, $W_1^{\mathrm{sq}}(\mu) = \frac{1}{8}\mu^2$, and $W_1^{\mathrm{mom}}(k) = \frac{1}{12}k^3$. When $m = 0$ we write $R_\gamma(k)$ and $W_\gamma(k)$ for $R_\gamma^{\mathrm{mom}}(k; 0)$ and $W_\gamma^{\mathrm{mom}}(k)$.

```{=latex}
\begin{proposition}[Strict gap and mass monotonicity]\label{prop.mono}
Let $\Omega \subset \mathbb{R}^2$ be any smooth bounded domain (simply or multiply connected) and let $0 < \lambda_1^D(\Omega) \le \lambda_2^D(\Omega) \le \cdots$ be the eigenvalues of the Dirichlet Laplacian on $\Omega$. Then for every $m \ge 0$, $E_1(\Omega; m) > m$. Moreover, for every $j \ge 1$ the map $m \mapsto k_j(\Omega; m)^2 = E_j(\Omega; m)^2 - m^2$ is nondecreasing on $[0, \infty)$ with
\[
k_j(\Omega; 0)^2 \le k_j(\Omega; m)^2 \le \lambda_j^D(\Omega),
\]
and is strictly increasing for $j = 1$. On the unit disk $B_1$ and on every flat cylinder $C_{L,W}$, $m \mapsto k_j(\cdot; m)$ is strictly increasing for every $j \ge 1$.
\end{proposition}
```

<!-- statement
id: prop.mono
label: PROVED
-->

On the unit disk $B_1$, the quadratic Riesz mean obeys the sharp Berezin-Li-Yau bound at $m = 0$, which lifts by monotonicity and convexity to all $m \ge 0$ and all relativistic energy Riesz means of order $\gamma \ge 1$.

```{=latex}
\begin{theorem}[Universal massive disk inequalities and crossover]\label{thm.disk}
Let $D_m$ act on the unit disk $B_1 \subset \mathbb{R}^2$ with infinite-mass boundary conditions and mass $m \ge 0$.
\begin{enumerate}
\item[(a)] \textbf{Quadratic Berezin-Li-Yau inequality.} For every $m \ge 0$ and every $\mu > 0$,
\[
R_1^{\mathrm{sq}}(\mu; m) < \frac{\mu^2}{8} = W_1^{\mathrm{sq}}(\mu), \qquad
\text{and for every } n \ge 1,\quad \sum_{j=1}^n \bigl(E_j(m)^2 - m^2\bigr) > 2 n^2.
\]
\item[(b)] \textbf{Relativistic energy Berezin-Li-Yau inequality.} For every $m \ge 0$, every $\gamma \ge 1$, and every $\Lambda > m$,
\[
R_\gamma^{\mathrm{en}}(\Lambda; m) < W_\gamma^{\mathrm{en}}(\Lambda; m).
\]
In particular, for every $n \ge 1$ and every $m \ge 0$,
\[
\sum_{j=1}^n E_j(m) > \frac{1}{6}\Bigl((4n + m^2)^{3/2} - m^3\Bigr).
\]
\item[(c)] \textbf{Exact massive two-term law.} For every fixed $m \ge 0$, as $k \to \infty$ and $\Lambda = \sqrt{k^2 + m^2} \to \infty$,
\[\begin{aligned}
R_1^{\mathrm{mom}}(k; m) &= \frac{k^3}{12} - \Bigl(\frac{1}{12} + \frac{m}{2}\Bigr)k + O_m(k^{2/3}), \\
R_1^{\mathrm{en}}(\Lambda; m) &= W_1^{\mathrm{en}}(\Lambda; m) - \Bigl(\frac{1}{12} + \frac{m}{2}\Bigr)\Lambda + O_m(\Lambda^{2/3}).
\end{aligned}\]
\item[(d)] \textbf{Persistent P\'olya failure at every finite mass.} For every fixed $m \ge 0$,
\[
\limsup_{k\to\infty} \frac{N(k; m) - k^2/4}{k^{1/2}} > 0, \qquad
\liminf_{k\to\infty} \frac{N(k; m) - k^2/4}{k^{1/2}} < 0.
\]
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm.disk
label: PROVED
certificate: code/out/cert_graphene_mitbag_O2.txt, code/out/crosscheck.txt
-->

Notice that the eigenvalue-sum lower bound of Theorem \ref{thm.disk}(b) reduces at $m = 0$ to $\frac{4}{3}n^{3/2}$ (recovering Corollary 1 of [Per26]) and expands as $m \to \infty$ to $nm + \frac{n^2}{m} - O(n^3/m^3)$, matching the exact non-relativistic Dirichlet Laplacian Li-Yau bound $\sum_{j=1}^n (m + \lambda_j^D/(2m)) > nm + n^2/m$. Part (d) shows that the convergence to the Dirichlet Laplacian as $m \to \infty$ (where Pólya's conjecture $N_D(k) \le k^2/4$ holds for all $k > 0$ [FLPS23]) is strictly non-uniform in $k$: the exact phase-shift integral $-\frac{1}{2}(m + x - \sqrt{x^2 + m^2})$ collapses from the Dirichlet perimeter term $-\frac{1}{2}x$ ($x \ll m$) to the constant $-\frac{1}{2}m$ ($x \gg m$), leaving the coherent inscribed-square oscillation $\Theta(k^{1/2})$ unmasked at every finite mass. Figure \ref{fig.disk} illustrates the massive energy and quadratic deficits on $B_1$.

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{figures/massive_disk_crossover.png}
\caption{Scaled energy Riesz-mean deficit $(W_1^{\mathrm{en}}(\Lambda; m) - R_1^{\mathrm{en}}(\Lambda; m))/\Lambda$ with exact limits $\frac{1}{12} + \frac{m}{2}$ dashed (left), and quadratic Berezin-Li-Yau margin $(W_1^{\mathrm{sq}}(k^2) - R_1^{\mathrm{sq}}(k^2; m))/k^2$ (right), on the unit disk $B_1$ for $m \in \{0, 0.5, 1, 2\}$. Computed in floating point for illustration; not part of any proof.\label{fig.disk}}
\end{figure}

We turn next to geometries of Euler characteristic $\chi = 0$, beginning with the flat cylinder $C_{L,W} = (\mathbb{R}/L\mathbb{Z}) \times [0, W]$ with periodic boundary condition in $x$ and infinite-mass boundary conditions on $y \in \{0, W\}$.

Define the critical Riesz order $\gamma_*(\Omega) = \inf\{\gamma \ge 0 : R_\gamma(k; \Omega) \le W_\gamma(k; \Omega)\ \text{for all } k > 0\}$ (with $\inf \emptyset = +\infty$), and define the alternating Epstein zeta constant
$$
\mathcal{E}(r) = \sum_{(p, q) \in \mathbb{Z}^2 \setminus \{(0,0)\}} \frac{(-1)^q}{(p^2 r^2 + q^2)^{3/2}}, \qquad r > 0.
\tag{5}
$$

```{=latex}
\begin{theorem}[Flat-cylinder breakdown, aspect-ratio dichotomy, and mass restoration]\label{thm.cyl}
Let $D_m$ act on the flat cylinder $C_{L,W} = (\mathbb{R}/L\mathbb{Z}) \times [0, W]$ with mass $m \ge 0$ and infinite-mass boundary conditions on $y \in \{0, W\}$.
\begin{enumerate}
\item[(a)] \textbf{Exact spectrum.} For every $m \ge 0$, the positive eigenvalues are $E_{n,j}(m) = \sqrt{(2\pi n/L)^2 + \kappa_j(m)^2 + m^2}$ ($n \in \mathbb{Z}$, $j \in \mathbb{Z}_{\ge 0}$), where $\kappa_j(m)$ is the unique root of $\kappa\cos(\kappa W) + m\sin(\kappa W) = 0$ in $((j+\frac{1}{2})\pi/W, (j+1)\pi/W)$ for $m > 0$ and $\kappa_j(0) = (j + \frac{1}{2})\pi/W$.
\item[(b)] \textbf{Universal breakdown for $\gamma < 3/2$ at $m = 0$.} For every $L, W > 0$ and every $\gamma \in [0, 3/2)$ (in particular $\gamma = 1$),
\[\begin{aligned}
\limsup_{k\to\infty} \frac{R_\gamma(k; C_{L,W}) - W_\gamma(k; C_{L,W})}{k^{1/2}} &> 0, \\
\liminf_{k\to\infty} \frac{R_\gamma(k; C_{L,W}) - W_\gamma(k; C_{L,W})}{k^{1/2}} &< 0.
\end{aligned}\]
\item[(c)] \textbf{Sharp aspect-ratio dichotomy.} The function $\mathcal{E}(r)$ is strictly decreasing on $(0, \infty)$ with a unique zero $r_* \in [0.852515, 0.852522]$, giving the critical aspect ratio $\alpha_* = 2r_* \in [1.705030, 1.705044]$. For every $\gamma > 1$,
\[
R_\gamma(k; C_{L,W}) - W_\gamma(k; C_{L,W}) = \frac{LW}{2\pi (2W)^3}\,\gamma\,\mathcal{E}\!\Bigl(\frac{L}{2W}\Bigr)\,k^{\gamma-1} + O_{\gamma, L, W}\!\bigl(k^{\max(1/2,\,\gamma-3)}\bigr).
\]
Define the positive-spectrum heat trace $\mathrm{Tr}_+(e^{-t|D_0(\Omega)|}) := \sum_{j=1}^\infty e^{-t E_j(\Omega; 0)} = \frac{1}{2}\mathrm{Tr}(e^{-t|D_0(\Omega)|})$ (by charge-conjugation symmetry). Consequently:
\begin{itemize}
\item If $L/W < \alpha_*$, then $\gamma_*(C_{L,W}) = +\infty$ (no Berezin-type inequality $R_\gamma \le W_\gamma$ holds at any order $\gamma \ge 0$), and $\mathrm{Tr}_+(e^{-t|D_0|}) > \frac{LW}{2\pi t^2}$ (equivalently $\mathrm{Tr}(e^{-t|D_0|}) > \frac{LW}{\pi t^2}$) for all sufficiently small $t > 0$.
\item If $L/W \ge \alpha_*$, then $\mathrm{Tr}_+(e^{-t|D_0|}) < \frac{LW}{2\pi t^2}$ (equivalently $\mathrm{Tr}(e^{-t|D_0|}) < \frac{LW}{\pi t^2}$) for all $t > 0$. Moreover, $\frac{3}{2} \le \gamma_*(C_{L,W}) < \infty$ whenever $L/W > \alpha_*$, and $\gamma_*(C_{L,W}) \ge \frac{7}{2}$ when $L/W = \alpha_*$.
\end{itemize}
\item[(d)] \textbf{Mass restoration.} For every $L, W > 0$ and every $m > 0$,
\[
R_1^{\mathrm{mom}}(k; C_{L,W}, m) = \frac{LW}{12\pi} k^3 - \frac{m L}{2\pi} k + O_{m, L, W}\bigl(k^{1/2}\log k\bigr),
\]
so $R_1^{\mathrm{mom}}(k; C_{L,W}, m) < W_1^{\mathrm{mom}}(k)$ and $R_1^{\mathrm{en}}(\Lambda; C_{L,W}, m) < W_1^{\mathrm{en}}(\Lambda; m)$ hold for all sufficiently large $k$ and $\Lambda$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm.cyl
label: PROVED
certificate: code/out/cert_graphene_mitbag_O2.txt, code/out/crosscheck.txt
-->

Figure \ref{fig.cyl} displays the aspect-ratio dichotomy at $\alpha_* \approx 1.7050$ alongside the restoration of the negative linear drift on $C_{1,1}$ once $m > 0$.

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{figures/cylinder_trichotomy.png}
\caption{Left: alternating Epstein zeta constant $\mathcal{E}(\alpha/2)$ versus cylinder aspect ratio $\alpha = L/W$, separating $\gamma_* = \infty$ ($\alpha < \alpha_*$) from $3/2 \le \gamma_* < \infty$ ($\alpha > \alpha_*$). Right: $(R_1^{\mathrm{mom}}(k; m) - W_1(k))/k$ on $C_{1,1}$ for $m = 0$ (oscillating across zero) and $m \in \{0.5, 1\}$ (restored negative drift $-m L/(2\pi)$ dashed). Floating-point illustration only.\label{fig.cyl}}
\end{figure}

Our third main theorem proves that the breakdown of the order-1 Berezin-Li-Yau inequality is not an artifact of the cylindrical manifold topology: it occurs unconditionally on smooth bounded planar Euclidean domains $\Omega \subset \mathbb{R}^2$, namely concentric annuli $A_\rho = \{x \in \mathbb{R}^2 : \rho < |x| < 1\}$ ($0 < \rho < 1$).

```{=latex}
\begin{theorem}[Breakdown of Berezin-Li-Yau on smooth bounded planar annuli]\label{thm.ann}
Let $D_0$ be the massless infinite-mass Dirac operator on the concentric planar annulus $A_\rho = \{\rho < |x| < 1\} \subset \mathbb{R}^2$ ($0 < \rho < 1$), with Weyl terms $W_1(k; A_\rho) = \frac{1-\rho^2}{12}k^3$ and $W_1^{\mathrm{sq}}(\mu; A_\rho) = \frac{1-\rho^2}{8}\mu^2$.
\begin{enumerate}
\item[(a)] \textbf{Analytic thin-annulus breakdown.} Define the closed-form thresholds
\[
\rho_{\mathrm{sq}} = \frac{\frac{\pi}{8} + \frac{3}{2\pi}}{\frac{\sqrt{3}}{2} + \frac{3}{2\pi} - \frac{\pi}{8}} \approx 0.9152, \qquad
\rho_1 = \frac{\frac{\pi}{12} + \frac{1}{\pi}}{\frac{\sqrt{3}}{2} - \frac{1}{4}\log(2 + \sqrt{3}) + \frac{1}{\pi} - \frac{\pi}{12}} \approx 0.9778.
\]
For every $\rho \in (\rho_{\mathrm{sq}}, 1)$, $R_1^{\mathrm{sq}}(\pi^2/(1-\rho)^2; A_\rho) > W_1^{\mathrm{sq}}(\pi^2/(1-\rho)^2; A_\rho)$, with
\[
\liminf_{\rho \to 1^-} \frac{R_1^{\mathrm{sq}}(\pi^2/(1-\rho)^2; A_\rho)}{W_1^{\mathrm{sq}}(\pi^2/(1-\rho)^2; A_\rho)} \ge \frac{2\sqrt{3}}{\pi} \approx 1.10266 > 1.
\]
For every $\rho \in (\rho_1, 1)$, $R_1(\pi/(1-\rho); A_\rho) > W_1(\pi/(1-\rho); A_\rho)$, with
\[
\liminf_{\rho \to 1^-} \frac{R_1(\pi/(1-\rho); A_\rho)}{W_1(\pi/(1-\rho); A_\rho)} \ge \frac{3\bigl(2\sqrt{3} - \log(2 + \sqrt{3})\bigr)}{2\pi} \approx 1.02519 > 1.
\]
In particular, there is no universal order-1 Berezin-Li-Yau inequality (linear or quadratic) with the semiclassical constant for the two-dimensional massless infinite-mass Dirac operator on smooth bounded planar domains.
\item[(b)] \textbf{Certified violations across thick, medium, and near-disk annuli (computer-assisted).} For every $\rho \in \{0.10, 0.30, 0.50, 0.70, 0.85\}$, there exists an explicit momentum $k$ (given in Table \ref{tab.ann}) at which both $R_1(k; A_\rho) > W_1(k; A_\rho)$ and $R_1^{\mathrm{sq}}(k^2; A_\rho) > W_1^{\mathrm{sq}}(k^2; A_\rho)$ hold strictly.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm.ann
label: PROVED
certificate: code/out/cert_graphene_mitbag_O2.txt, code/out/crosscheck.txt
-->

The contrast between Theorems \ref{thm.disk} and \ref{thm.ann} is stark: even punching a circular hole of radius $\rho = 0.10$ (just $1\%$ of the disk area) breaks both $R_1(k) \le W_1(k)$ and $R_1^{\mathrm{sq}}(k^2) \le W_1^{\mathrm{sq}}(k^2)$ already at $k = 10.85$. Figure \ref{fig.ann} displays the topological crossing between the solid disk ($\chi = 1$) and planar annuli ($\chi = 0$), together with the single-band excess over Weyl as $\rho \to 1^-$.

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{figures/annulus_breakdown.png}
\caption{Left: $R_1(k; \Omega) - W_1(k; \Omega)$ for the unit disk $B_1$ (black, strictly negative) versus planar annuli $A_\rho$ ($\rho = 0.3, 0.5, 0.7$), with certified violations marked by circles. Right: analytic single-band lower bounds on $R_1^{\mathrm{sq}}/W_1^{\mathrm{sq}}$ and $R_1/W_1$ at $k = \pi/(1-\rho)$ approaching $2\sqrt{3}/\pi \approx 1.1027$ and $1.0252$, contrasted with the Dirichlet Laplacian single-band ceiling $\sqrt{3}/\pi \approx 0.5513$.\label{fig.ann}}
\end{figure}

**Structure of the paper.** Section \ref{sec.mono} proves Proposition \ref{prop.mono} on general smooth bounded domains and derives the massive disk Prüfer equation. Section \ref{sec.disk} proves Theorem \ref{thm.disk}: the convexity lift from $R_1^{\mathrm{sq}}$ to $R_\gamma^{\mathrm{en}}$, the exact phase-shift addition identity for the massive two-term law, persistent Pólya failure, and the analytic tail and C99 certificate for $R_1^{\mathrm{sq}}(\mu; 0) < \mu^2/8$. Section \ref{sec.cyl} proves Theorem \ref{thm.cyl} via 2D Poisson summation, the Chowla-Selberg monotonicity formula, and the Jacobi single-sign-change argument. Section \ref{sec.ann} proves Theorem \ref{thm.ann} via the radial quadratic-form comparison and the Taylor-2 sub-solution Prüfer ODE certificate. Section \ref{sec.cert} summarizes the zero-libm C99 certificate audit, independent `mpmath` cross-check, and Lean 4 formalization.

# General domains: strict gap and mass monotonicity {#sec.mono}

We begin with the quadratic form of $D_m^2 - m^2$ on an arbitrary smooth bounded planar domain $\Omega \subset \mathbb{R}^2$.

*Proof of Proposition \ref{prop.mono}.* Let $\psi = (u, v)^T \in \mathrm{Dom}(D_m)$. Since $D_0 = -i(\sigma_1\partial_1 + \sigma_2\partial_2)$ anticommutes with $\sigma_3$ in $\Omega$, integration by parts gives
$$
\|D_m \psi\|_{L^2(\Omega)}^2 - m^2\|\psi\|_{L^2(\Omega)}^2 = \|D_0\psi\|_{L^2(\Omega)}^2 + m \int_{\partial\Omega} \langle -i(\sigma\cdot\mathbf{n})\psi, \sigma_3\psi\rangle\,ds.
\tag{6}
$$
On $\partial\Omega$, the infinite-mass condition $v = i\nu u$ is equivalent to $-i\sigma_3(\sigma\cdot\mathbf{n})\psi = \psi$, hence $-i(\sigma\cdot\mathbf{n})\psi = \sigma_3\psi$ and $\langle -i(\sigma\cdot\mathbf{n})\psi, \sigma_3\psi\rangle = |\sigma_3\psi|^2 = |\psi|^2$. Substituting into (6) yields the $m$-independent form identity
$$
\mathcal{Q}_m[\psi] := \|D_m\psi\|_{L^2(\Omega)}^2 - m^2\|\psi\|_{L^2(\Omega)}^2 = \|D_0\psi\|_{L^2(\Omega)}^2 + m\int_{\partial\Omega} |\psi|^2\,ds.
\tag{7}
$$
Both terms on the right-hand side of (7) are nonnegative for $m \ge 0$. Suppose $\mathcal{Q}_m[\psi] = 0$. Then $D_0\psi = 0$ in $\Omega$, so $\partial_{\bar z} u = 0$ and $\partial_z v = 0$; hence both $u$ and $\bar v$ are holomorphic on $\Omega$, and therefore $f = u\bar v$ is holomorphic on $\Omega$. On the oriented boundary $\partial\Omega$ with arc-length parameter $s$, the complex tangent is $\tau = i\nu$, so $dz = i\nu\,ds$. Since $\bar v = -i\bar\nu \bar u$ on $\partial\Omega$, we obtain $u\bar v\,dz = (-i\bar\nu|u|^2)(i\nu\,ds) = |u|^2\,ds$. By Cauchy's theorem (valid on any smooth bounded domain regardless of connectivity),
$$
\int_{\partial\Omega} |u|^2\,ds = \oint_{\partial\Omega} u\bar v\,dz = 0.
$$
Thus $u = 0$ and $v = i\nu u = 0$ on $\partial\Omega$, forcing $u \equiv 0$ and $v \equiv 0$ in $\Omega$. This proves $\mathcal{Q}_m[\psi] > 0$ for all nonzero $\psi \in \mathrm{Dom}(D_m)$, so $E_1(\Omega; m) > m$.

Because $C\psi = \sigma_1\bar\psi$ anticommutes with $D_m$ and preserves $\mathrm{Dom}(D_m)$, the eigenvalues of the nonnegative self-adjoint operator $D_m^2 - m^2$ are $k_1(\Omega; m)^2 \le k_1(\Omega; m)^2 \le k_2(\Omega; m)^2 \le k_2(\Omega; m)^2 \le \cdots$, each $k_j^2$ appearing with multiplicity two. For $0 \le m_1 \le m_2$, the form domain $\mathrm{Dom}(D_0)$ is fixed and $\mathcal{Q}_{m_1}[\psi] \le \mathcal{Q}_{m_2}[\psi]$, so the min-max principle gives $k_j(\Omega; m_1)^2 \le k_j(\Omega; m_2)^2$ for every $j \ge 1$. Moreover, $H_0^1(\Omega; \mathbb{C}^2) \subset \mathrm{Dom}(D_m)$ and on $H_0^1(\Omega; \mathbb{C}^2)$ the boundary term vanishes while $\|D_0\psi\|^2 = \|\nabla\psi\|^2$, yielding $k_j(\Omega; m)^2 \le \lambda_j^D(\Omega)$ by min-max comparison with $(-\Delta_D) \oplus (-\Delta_D)$.

For strict monotonicity of $k_1(\Omega; m)$ when $m_1 < m_2$, let $\psi \in \mathrm{Dom}(D_0)$ be a normalized eigenspinor of $D_{m_2}$ with eigenvalue $E_1(\Omega; m_2)$. If $\psi|_{\partial\Omega} = 0$, then the tangential derivative $\partial_\tau\psi$ vanishes on $\partial\Omega$, and $(D_{m_2} - E_1)\psi = 0$ on $\partial\Omega$ forces $-i(\sigma\cdot\mathbf{n})\partial_n\psi = 0$, hence $\partial_n\psi = 0$ on $\partial\Omega$. Since $(-\Delta - k_1^2)\psi = 0$ in $\Omega$, elliptic unique continuation from zero Cauchy data gives $\psi \equiv 0$, a contradiction. Therefore $\int_{\partial\Omega}|\psi|^2\,ds > 0$ and $k_1(\Omega; m_1)^2 \le \mathcal{Q}_{m_1}[\psi] < \mathcal{Q}_{m_2}[\psi] = k_1(\Omega; m_2)^2$. Strict monotonicity for every $j \ge 1$ on the unit disk $B_1$ and on flat cylinders $C_{L,W}$ follows from the explicit mode equations proved in Sections \ref{sec.disk} and \ref{sec.cyl}. $\square$

# Massive unit disk: universal inequalities and Weyl crossover {#sec.disk}

On the unit disk $B_1$, separation of variables in polar coordinates $(r, \theta)$ writes the eigenspinor in angular momentum channel $n \in \mathbb{Z}$ as
$$
\psi(r, \theta) = \begin{pmatrix} J_n(kr)\,e^{in\theta} \\ i\alpha J_{n+1}(kr)\,e^{i(n+1)\theta} \end{pmatrix}, \qquad
k = \sqrt{E^2 - m^2} > 0, \qquad
\alpha = \frac{k}{E + m} = \sqrt{\frac{E - m}{E + m}} \in (0, 1].
\tag{8}
$$
The boundary condition $v(1, \theta) = i e^{i\theta} u(1, \theta)$ reads $\alpha J_{n+1}(k) = J_n(k)$. Grouping $n = \ell \ge 0$ with $n = -\ell - 1 < 0$ via $J_{-\ell} = (-1)^\ell J_\ell$ and putting $\kappa = \ell + \frac{1}{2} \in \{\frac{1}{2}, \frac{3}{2}, \frac{5}{2}, \dots\}$, the two sub-families in mode $\kappa$ satisfy
$$
\frac{J_{\kappa+1/2}(k)}{J_{\kappa-1/2}(k)} = \frac{1}{\alpha} \quad (n = \ell \ge 0), \qquad
\frac{J_{\kappa+1/2}(k)}{J_{\kappa-1/2}(k)} = -\alpha \quad (n = -\ell - 1 < 0).
\tag{9}
$$
Let $u = \sqrt{x}\,J_{\kappa-1/2}(x)$, $v = \sqrt{x}\,J_{\kappa+1/2}(x)$, and let $\theta_\kappa(x) = \arg(u + iv)$ be the continuous Prüfer angle with $\theta_\kappa(0^+) = 0$. As in [Per26, Section 2], $\theta_\kappa$ satisfies $\theta_\kappa'(x) = 1 - \frac{\kappa}{x}\sin 2\theta_\kappa(x)$, stays in $(0, \frac{\pi}{4})$ on $(0, \kappa]$, and increases strictly on $(\kappa, \infty)$. Define
$$
\delta_m(x) := \frac{1}{2}\arctan\!\Bigl(\frac{m}{x}\Bigr) \in \Bigl[0, \frac{\pi}{4}\Bigr).
$$
Then $\tan(\frac{\pi}{4} + \delta_m(x)) = \frac{1 + \tan\delta_m}{1 - \tan\delta_m} = \sqrt{\frac{1 + \sin 2\delta_m}{1 - \sin 2\delta_m}} = \frac{1}{\alpha}$ and $\tan(\frac{3\pi}{4} + \delta_m(x)) = -\cot(\frac{\pi}{4} + \delta_m(x)) = -\alpha$. Consequently, the positive momenta $k_{\kappa, r}(m)$ ($r = 0, 1, 2, \dots$) of mode $\kappa$ are precisely the roots of
$$
\theta_\kappa(k) - \delta_m(k) = \frac{\pi}{4} + \frac{r\pi}{2}, \qquad r \in \mathbb{Z}_{\ge 0}.
\tag{10}
$$
Since $\theta_\kappa(x) < \frac{\pi}{4} \le \frac{\pi}{4} + \delta_m(x)$ on $(0, \kappa]$, every root satisfies $k_{\kappa, r}(m) > \kappa$, where $\theta_\kappa'(k) \ge 1 - \kappa/k > 0$. Differentiating (10) implicitly with respect to $m$ yields
$$
\frac{\partial k_{\kappa, r}(m)}{\partial m} = \frac{k}{2(k^2 + m^2)\theta_\kappa'(k) + m} > 0,
\tag{11}
$$
completing the proof of strict mass monotonicity for every eigenvalue on $B_1$ in Proposition \ref{prop.mono}.

## From quadratic to relativistic energy Riesz means {#sec.disk.convex}

The key structural bridge between the quadratic bound of Theorem \ref{thm.disk}(a) and the relativistic energy inequalities of Theorem \ref{thm.disk}(b) is convexity in the squared momentum $u = k^2$.

```{=latex}
\begin{lemma}[Quadratic-to-energy lift]\label{lem.lift}
Let $0 < k_1 \le k_2 \le \cdots$ be any sequence tending to $+\infty$ such that $R_1^{\mathrm{sq}}(\mu) := \sum_j (\mu - k_j^2)_+ < \frac{\mu^2}{8}$ for every $\mu > 0$. Then for every $m \ge 0$, every $\gamma \ge 1$, and every $\Lambda > m$, with $E_j = \sqrt{k_j^2 + m^2}$,
\[
\sum_j (\Lambda - E_j)_+^\gamma < W_\gamma^{\mathrm{en}}(\Lambda; m).
\]
\end{lemma}
```

<!-- statement
id: lem.lift
label: PROVED
-->

*Proof of Lemma \ref{lem.lift}.* By Aizenman and Lieb [AL78], it suffices to prove the case $\gamma = 1$, since for $\gamma > 1$,
$$
R_\gamma^{\mathrm{en}}(\Lambda; m) - W_\gamma^{\mathrm{en}}(\Lambda; m) = \gamma(\gamma - 1) \int_m^\Lambda (\Lambda - E)^{\gamma - 2} \bigl(R_1^{\mathrm{en}}(E; m) - W_1^{\mathrm{en}}(E; m)\bigr)\,dE.
$$
Fix $m \ge 0$ and $\Lambda > m$, and set $\mu_0 = \Lambda^2 - m^2 > 0$. Define $\psi(u) = \Lambda - \sqrt{u + m^2}$, which belongs to $C^2([0, \mu_0])$ for $m > 0$ and to $C^0([0, \mu_0]) \cap C^2((0, \mu_0])$ for $m = 0$. On $(0, \mu_0]$, its derivatives are $\psi'(u) = -\frac{1}{2}(u + m^2)^{-1/2}$ and $\psi''(u) = \frac{1}{4}(u + m^2)^{-3/2} > 0$, with $\psi(\mu_0) = 0$ and $\psi'(\mu_0) = -\frac{1}{2\Lambda}$. Write $N_{\mathrm{sq}}(u) = \#\{j : k_j^2 < u\}$ and $W_{\mathrm{sq}, 0}(u) = \frac{1}{4}u$, so that $R_1^{\mathrm{sq}}(u) = \int_0^u N_{\mathrm{sq}}(t)\,dt$ and $W_1^{\mathrm{sq}}(u) = \int_0^u W_{\mathrm{sq}, 0}(t)\,dt = \frac{1}{8}u^2$. When $m > 0$, integrating by parts twice on $[0, \mu_0]$ yields (12) directly; when $m = 0$, since $R_1^{\mathrm{sq}}(u) = 0$ for $u \le k_1^2$ and $W_1^{\mathrm{sq}}(u) = \frac{1}{8}u^2$, integrating by parts twice on $[\varepsilon, \mu_0]$ for $0 < \varepsilon < \min(\mu_0, k_1^2)$ gives boundary terms at $\varepsilon$ equal to $-\psi'(\varepsilon)(R_1^{\mathrm{sq}}(\varepsilon) - W_1^{\mathrm{sq}}(\varepsilon)) = -\frac{1}{16}\varepsilon^{3/2} \to 0$ as $\varepsilon \to 0^+$, while the integrand in (12) equals $-\frac{1}{32}u^{1/2}$ near $u = 0$, so (12) holds as a convergent improper integral at $m = 0$ as well:
$$
\begin{aligned}
R_1^{\mathrm{en}}(\Lambda; m) - W_1^{\mathrm{en}}(\Lambda; m)
&= -\int_0^{\mu_0} \psi'(u)\bigl(N_{\mathrm{sq}}(u) - W_{\mathrm{sq}, 0}(u)\bigr)\,du \\
&= \frac{1}{2\Lambda}\bigl(R_1^{\mathrm{sq}}(\mu_0) - W_1^{\mathrm{sq}}(\mu_0)\bigr)
+ \int_0^{\mu_0} \frac{R_1^{\mathrm{sq}}(u) - W_1^{\mathrm{sq}}(u)}{4(u + m^2)^{3/2}}\,du.
\end{aligned}
\tag{12}
$$
Both terms on the right-hand side of (12) are strictly negative by hypothesis. $\square$

## Proof of Theorem \ref{thm.disk}(a) and (b) {#sec.disk.proofab}

By (11), $k_j(m) \ge k_j(0)$ for every $j \ge 1$ and $m \ge 0$, so $R_1^{\mathrm{sq}}(\mu; m) \le R_1^{\mathrm{sq}}(\mu; 0)$ for all $\mu > 0$. It therefore suffices to prove $R_1^{\mathrm{sq}}(k^2; 0) < \frac{1}{8}k^4$ for all $k > 0$. Once this is proved, Lemma \ref{lem.lift} yields $R_\gamma^{\mathrm{en}}(\Lambda; m) < W_\gamma^{\mathrm{en}}(\Lambda; m)$ for all $m \ge 0$, $\gamma \ge 1$, and $\Lambda > m$. Taking $\gamma = 1$ and choosing $\Lambda = \sqrt{4n + m^2}$ (where $W_0^{\mathrm{en}}(\Lambda; m) = \frac{1}{4}(\Lambda^2 - m^2) = n$) in $\sum_{j=1}^n (\Lambda - E_j(m)) \le R_1^{\mathrm{en}}(\Lambda; m) < \frac{1}{12}(\Lambda - m)^2(\Lambda + 2m)$ gives
$$
\sum_{j=1}^n E_j(m) > n\Lambda - \frac{1}{12}(\Lambda - m)^2(\Lambda + 2m) = \frac{1}{6}(\Lambda^3 - m^3) = \frac{1}{6}\Bigl((4n + m^2)^{3/2} - m^3\Bigr),
$$
and taking $\mu = 4n$ in $\sum_{j=1}^n (\mu - k_j(m)^2) < \frac{1}{8}\mu^2$ gives $\sum_{j=1}^n k_j(m)^2 > 2n^2$. Both algebraic steps are formally verified in Lean 4 (`energy_sum_from_riesz` and `quadratic_sum_from_riesz`).

To prove $R_1^{\mathrm{sq}}(k^2; 0) < \frac{1}{8}k^4$ for all $k > 0$, integrate $R_1^{\mathrm{sq}}(k^2; 0) = 2\int_0^k t N(t; 0)\,dt$ by parts:
$$
R_1^{\mathrm{sq}}(k^2; 0) - \frac{k^4}{8} = 2k\bigl(R_1(k) - W_1(k)\bigr) - \bigl(R_2(k) - W_2(k)\bigr),
\tag{13}
$$
where $R_2(k) - W_2(k) = 2\int_0^k (R_1(t) - W_1(t))\,dt$. We combine the upper bound on $R_1(k) - W_1(k)$ from [Per26] with a new direct lower bound on $R_2(k) - W_2(k)$ that avoids exponential sums completely.

```{=latex}
\begin{lemma}[Mode constant at $\kappa = 1/2$ and direct lower bound on $R_2$]\label{lem.r2}
Let $\mathcal{J}_\kappa(t) = \sum_r (t - r)_+ - f_\kappa(t)$ be the massless one-mode remainder of [Per26, Section 3] with asymptotic mean $\mathcal{J}_\kappa^\infty$.
\begin{enumerate}
\item[(a)] For $\kappa = 1/2$, $\mathcal{J}_{1/2}^\infty \ge -\frac{3}{4\pi}$.
\item[(b)] For every $k \ge 500$, $R_2(k) - W_2(k) \ge -\frac{1}{12}k^2 - L_2(k)$, where $L_2(k)/k^2$ is bounded above by an explicit function decreasing in $k$ that satisfies $L_2(11000)/11000^2 \le 0.014679$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem.r2
label: PROVED
certificate: code/out/cert_graphene_mitbag_O2.txt
-->

*Proof of Lemma \ref{lem.r2}.* (a) By [Per26, Lemma 4], $\mathcal{J}_{1/2}^\infty = -\frac{2}{\pi}\int_0^\infty r(1 - \cos U)\,dz$, where $r = \sqrt{z^2 + \frac{1}{4}}$ and $U$ solves $U' = \frac{1}{2r^2} - \frac{2r}{z}\sin U$ with $U(0) = 0$. Set $R = \sqrt{z^2 + 1}$ and $V(z) = \frac{3z}{2R^3}$. Then $0 < V(z) \le \frac{1}{\sqrt{3}}$, so $\sin V \ge V(1 - \frac{1}{6}V^2) \ge \frac{17}{18}V$, whence
$$
r^2\Bigl(V' + \frac{2r}{z}\sin V\Bigr) \ge \frac{3 r^2(1 - 2z^2)}{2 R^5} + \frac{17 r^3}{6 R^3}.
$$
Put $t = z^2 \ge 0$, so $r^2 = t + \frac{1}{4}$ and $R^2 = t + 1$. On $t \in [0, 0.15]$, the sum is at least $\frac{3(1/4)(0.7)}{2(1.15)^3} + \frac{17}{48} > 0.52 > \frac{1}{2}$; on $t \in [0.15, \frac{1}{2}]$, the first term is nonnegative and the second is at least $\frac{17}{6}(0.40/1.15)^{3/2} > 0.58 > \frac{1}{2}$. For $t \ge \frac{1}{2}$, write the right-hand side as $\frac{r^2}{R^2}\bigl(\frac{17 r}{6 R} - \frac{3(2t - 1)}{2 R^3}\bigr)$. On $t \in [\frac{1}{2}, 1]$, $\frac{r^2}{R^2} \ge \frac{1}{2}$, $\frac{17 r}{6 R} \ge \frac{17}{6\sqrt{2}} > 2.00$, and $\frac{3(2t-1)}{2R^3} \le \frac{3}{4\sqrt{2}} < 0.54$, giving $> 0.73 > \frac{1}{2}$. On $t \ge 1$, $\frac{r^2}{R^2} \ge \frac{5}{8}$, $\frac{17 r}{6 R} \ge \frac{17\sqrt{5}}{6\sqrt{8}} > 2.239$, and $\frac{3(2t-1)}{2R^3} \le \frac{3t}{R^3} \le \frac{2}{\sqrt{3}} < 1.16$, giving $> 0.67 > \frac{1}{2}$. By the comparison principle of [Per26, Lemma 4], $0 < U(z) \le V(z)$ for all $z > 0$, so $1 - \cos U \le \frac{1}{2}V^2$ and
$$
\mathcal{J}_{1/2}^\infty \ge -\frac{1}{\pi}\int_0^\infty r V(z)^2\,dz \ge -\frac{9}{4\pi}\int_0^\infty \frac{z^2}{(z^2 + 1)^{5/2}}\,dz = -\frac{3}{4\pi}.
$$

(b) Decompose $R_2(k) - W_2(k) = 2\int_0^k (\sum_{\kappa < t} f_\kappa(t) - \frac{1}{12}t^3)\,dt + 2\sum_{\kappa < k}\int_\kappa^k \mathcal{J}_\kappa(t)\,dt$. By [Per26, Lemma 5], the smooth term is at least $-\frac{1}{24}k^2 - 0.0104 k(1 + \log\frac{2k}{0.1925}) - 0.5$. For each mode $\kappa < k$, put $d_0 = \kappa^{1/3}$ and $t_0 = \min(k, \kappa + d_0)$. On $[\kappa, t_0]$, since $\mathcal{J}_\kappa(t) \ge -f_\kappa(t)$ and $G'(x) = \sqrt{x^2-\kappa^2}/x \le \sqrt{2 t_0 (x-\kappa)}/\kappa$, integrating twice gives $f_\kappa(t) \le \frac{8}{15\pi}\frac{\sqrt{2t_0}}{\kappa}(t - \kappa)^{5/2}$ and hence
$$
2\int_\kappa^{t_0} \mathcal{J}_\kappa(t)\,dt \ge -\frac{32}{105\pi}\frac{\sqrt{2t_0}}{\kappa}(t_0 - \kappa)^{7/2}.
$$
When $t_0 < k$, on $[t_0, k]$ we apply [Per26, Lemma 2] (with $\Phi$ itself, so the error coefficient is $0.2790 + 0.0802 + 0.0115 = 0.3707$), together with [Per26, Lemma 4] for $\kappa \ge 1$ and part (a) for $\kappa = \frac{1}{2}$:
$$
\mathcal{J}_\kappa(t) \ge -\frac{w(t)}{12\pi} - c_\kappa + \frac{\pi}{2} w(t) S(\Phi(t)) - 0.3707 q(t),
$$
where $c_\kappa = \frac{1}{2\pi\kappa} + \frac{3}{4\pi\kappa^2}$ for $\kappa \ge 1$ and $c_{1/2} = \frac{2}{3\pi}$. Integrating each term over $[t_0, k]$:
- $2\int_{t_0}^k \bigl(-\frac{w(t)}{12\pi}\bigr)\,dt = -\frac{\sqrt{k^2 - \kappa^2}}{6\pi} + \frac{\sqrt{t_0^2 - \kappa^2}}{6\pi}$. Summing the first term over $\kappa < k$ exceeds $-\frac{1}{24}k^2$ by at most the concave midpoint error $0.15\sqrt{k}$; keeping the positive second term helps the lower bound.
- Using $1 = w\varphi' + \frac{g}{2}\sin 2\varphi$ and $\varphi' S(\Phi) = \frac{\pi}{2}(S_2(\Phi))'$, we get $\frac{\pi}{2}w S(\Phi) = \frac{\pi^2}{4}w^2 (S_2(\Phi))' + \frac{\pi}{4}q\sin 2\varphi\,S(\Phi)$. Since $w^2$ decreases to $1$, integration by parts bounds $\bigl|2\int_{t_0}^k \frac{\pi}{2}w S(\Phi)\,dt\bigr| \le \pi^2 \max|S_2|\,w(t_0)^2 + \frac{\pi}{48}\int_{t_0}^k q(t)\,dt$, with $\max|S_2| = \sqrt{3}/216$.
- Since $t^2 \le t^2 + \kappa^2$, $\int_{t_0}^k q(t)\,dt \le \int_{t_0}^\infty \kappa\frac{t^2+\kappa^2}{(t^2-\kappa^2)^2}\,dt = \frac{\kappa t_0}{t_0^2 - \kappa^2}$.
- By the Lean-verified rational inequalities `disk_turning_zone_bounds`, $w(t_0)^2 = \frac{t_0^2}{t_0^2-\kappa^2} < \frac{1}{2}\kappa^{2/3} + 1$ and $\frac{\kappa t_0}{t_0^2-\kappa^2} < \frac{1}{2}\kappa^{2/3} + \frac{1}{2}$ for all $\kappa > 0$.

Summing over $\kappa < k$ produces the explicit decreasing upper bound $L_2(k)/k^2$ evaluated in `cert_graphene_mitbag.c`, giving $L_2(11000)/11000^2 \le 0.014679$. $\square$

*Completion of the proof of Theorem \ref{thm.disk}(a) and (b).* By [Per26, Proposition 1] (with $a = 0.6$, $\lambda = 0.9$, $H = 60$), $R_1(k) - W_1(k) \le -\frac{1}{12}k + U(k)$ where $U(k)/k$ is nonincreasing for $k \ge 11000$. By (13) and Lemma \ref{lem.r2}(b), for all $k \ge 11000$,
$$
\frac{R_1^{\mathrm{sq}}(k^2; 0) - k^4/8}{k^2} \le -\frac{1}{12} + 2\frac{U(k)}{k} + \frac{L_2(k)}{k^2} \le -\frac{1}{12} + 2\frac{U(11000)}{11000} + \frac{L_2(11000)}{11000^2} \le -0.002682 < 0,
$$
certified in Part 1c of `cert_graphene_mitbag.c`. For bounded $k \in (0, 11000]$:

- On $(0, 700]$, Part 1a certifies lower bounds $r_j^- \le r_j$ on the dyadic grid $2^{-28}\mathbb{Z}$ for all $122{,}492$ positive roots via downward interval recurrence for $J_{\kappa+1/2}/J_{\kappa-1/2}$ [Per26, Section 6]. Below the first root ($k \in (0, r_1^-]$ with $r_1^- \ge 1.4346$), there are no eigenvalues, so $R_1^{\mathrm{sq}}(k^2; 0) = 0 < k^4/8$ with normalized margin $(W_1^{\mathrm{sq}} - R_1^{\mathrm{sq}})/k^2 = k^2/8 > 0$ (tending to $0$ as $k \to 0^+$). On $[r_1^-, 700]$, Part 1a checks the exact minimum of $\frac{1}{8}\mu - n + \mu^{-1}\sum_{j=1}^n (r_j^-)^2$ on every root interval, certifying $(W_1^{\mathrm{sq}} - R_1^{\mathrm{sq}})/k^2 \ge 0.014483020$ (attained on the one-root interval whose left endpoint is $r_1^- \approx 1.4347$, with interior minimum near $k = (8(r_1^-)^2)^{1/4} \approx 2.01443$).
- On $[700, 11000]$, Part 1b sums the one-mode upper bounds of [Per26, Lemmas 2, 3, 4] (including every half-integer mode $\kappa = m + \frac{1}{2} < k$ and tightening turning-zone modes on $[700, 5500]$ by certifying zero roots or a first-root lower bound via `count_iv`), adds $\frac{1}{12} + L_2(k)/k^2$, and covers each cell $[k_1, k_2]$ using the exact convexity remainder $(k_2^2 - k_1^2)^2 / 32$ of $\mu \mapsto R_1^{\mathrm{sq}}(\mu) - \frac{1}{8}\mu^2$, dividing negative cell upper bounds by the upper square $k_2^2$. Table \ref{tab.disk} summarizes the certified margins. This proves Theorem \ref{thm.disk}(a) and (b). $\square$

The ranges, the certification method on each, and the resulting certified bounds are collected in the following table.

| Range of $k$ | Method | Certified bound on $(R_1^{\mathrm{sq}} - W_1^{\mathrm{sq}})/k^2$ |
|---|---|---|
| $(0, 1.4346]$ | $0$ roots below $r_1^-$ | $= -k^2/8 < 0$ |
| $[1.4346, 700]$ | $122{,}492$ certified roots on $2^{-28}\mathbb{Z}$ | $\le -0.014483020$ (`-0x1.da94615c6b9fep-7`) |
| $[700, 1500]$ | grid step $0.25$ | $\le -0.005862$ (`-0x1.802f31922fd0fp-8`) |
| $[1500, 3000]$ | grid step $0.30$ | $\le -0.020357$ (`-0x1.4d87c005cea2dp-6`) |
| $[3000, 5500]$ | grid step $0.40$ | $\le -0.023297$ (`-0x1.7db607dd0c4fcp-6`) |
| $[5500, 7500]$ | grid step $0.30$ | $\le -0.005007$ (`-0x1.482fe79523e0bp-8`) |
| $[7500, 11000]$ | grid step $0.35$ | $\le -0.007804$ (`-0x1.ff7ab93720c4ep-8`) |
| $[11000, \infty)$ | monotone analytic tail | $\le -0.002682$ (`-0x1.5f9fc3388073fp-9`) |

: Certified margins for $R_1^{\mathrm{sq}}(k^2; 0) < k^4/8$ on the unit disk across $(0, \infty)$ from `cert_graphene_mitbag.c`.\label{tab.disk}

Every range overlaps its neighbours and yields a strictly negative upper bound on $(R_1^{\mathrm{sq}} - W_1^{\mathrm{sq}})/k^2$, completing the proof of Theorem \ref{thm.disk}(a) and (b).

## Massive two-term law and persistent Pólya failure {#sec.disk.weyl}

We now prove Theorem \ref{thm.disk}(c) and (d) via an exact trigonometric cancellation identity for the massive phase shifts. Recall the transformed Prüfer angle $\varphi$ of [Per26, Section 2], defined for $x > \kappa$ by $\tan\varphi = \sqrt{\frac{1+s}{1-s}}\tan(\theta_\kappa - \frac{\pi}{4})$ with $s = \kappa/x$ and $D = \sqrt{x^2 - \kappa^2}$. By (10), the even roots ($n = \ell \ge 0$) occur where $\varphi(x) = j\pi + \varphi_1(x)$ and the odd roots ($n = -\ell - 1 < 0$) occur where $\varphi(x) = (j + \frac{1}{2})\pi + \varphi_2(x)$, with
$$
\varphi_1(x) = \arctan\!\Bigl(\sqrt{\frac{1+s}{1-s}}\tan\delta_m(x)\Bigr), \qquad
\varphi_2(x) = \arctan\!\Bigl(\sqrt{\frac{1-s}{1+s}}\tan\delta_m(x)\Bigr).
\tag{14}
$$

```{=latex}
\begin{lemma}[Exact phase-shift addition and Weyl crossover integral]\label{lem.phase}
For all $x > \kappa > 0$ and all $m \ge 0$,
\[
\varphi_1(x) + \varphi_2(x) = \arctan\!\Bigl(\frac{m}{\sqrt{x^2 - \kappa^2}}\Bigr).
\]
Furthermore, for all $x > 0$ and all $m \ge 0$,
\[
-\frac{1}{\pi}\int_0^x \arctan\!\Bigl(\frac{m}{\sqrt{x^2 - \kappa^2}}\Bigr)\,d\kappa = -\frac{1}{2}\Bigl(m + x - \sqrt{x^2 + m^2}\Bigr).
\]
\end{lemma}
```

<!-- statement
id: lem.phase
label: PROVED
certificate: code/out/crosscheck.txt
-->

*Proof of Lemma \ref{lem.phase}.* Put $a = \sqrt{\frac{1+s}{1-s}}$ and $t = \tan\delta_m(x) \in [0, 1)$. Then $\tan\varphi_1 \tan\varphi_2 = (at)(a^{-1}t) = t^2 < 1$, so $\varphi_1 + \varphi_2 \in [0, \frac{\pi}{2})$. Moreover, since $\frac{2t}{1-t^2} = \tan 2\delta_m(x) = \frac{m}{x}$ and $a + a^{-1} = \frac{2}{\sqrt{1-s^2}} = \frac{2x}{D}$, the tangent addition formula gives
$$
\tan(\varphi_1 + \varphi_2) = \frac{(a + a^{-1})t}{1 - t^2} = \frac{2x}{D} \cdot \frac{m}{2x} = \frac{m}{D},
$$
formally checked in Lean 4 (`phase_shift_addition_identity`). For the integral, substitute $\kappa = x\sin\alpha$ ($\alpha \in [0, \frac{\pi}{2}]$) and put $I(b) = \int_0^{\pi/2}\arctan(\frac{b}{\cos\alpha})\cos\alpha\,d\alpha$ for $b = m/x \ge 0$. Differentiating under the integral sign gives
$$
I'(b) = \int_0^{\pi/2} \frac{\cos^2\alpha}{\cos^2\alpha + b^2}\,d\alpha = \frac{\pi}{2}\Bigl(1 - \frac{b}{\sqrt{1 + b^2}}\Bigr),
$$
and integrating from $0$ to $b$ with $I(0) = 0$ gives $I(b) = \frac{\pi}{2}(b + 1 - \sqrt{1 + b^2})$, whence $-\frac{x}{\pi}I(m/x) = -\frac{1}{2}(m + x - \sqrt{x^2 + m^2})$. $\square$

*Proof of Theorem \ref{thm.disk}(c) and (d).* Fix $m > 0$ and put $d = \frac{1}{2}k^{1/3}$. We compare $R_1^{\mathrm{mom}}(k; m)$ directly with $R_1^{\mathrm{mom}}(k; 0)$ by pairing consecutive even and odd roots in each mode $\kappa < k$:
$$
R_1^{\mathrm{mom}}(k; m) - R_1^{\mathrm{mom}}(k; 0) = -\sum_{\kappa < k} \sum_{r_j(0) < k} \bigl(\min(k, r_j(m)) - r_j(0)\bigr).
\tag{15}
$$
For the $O(k^{1/3})$ turning-zone modes $\kappa \in (k - d, k)$, Lemma 3 of [Per26] shows that each mode has at most one root below $k$, contributing at most $d$ per mode and $O(k^{2/3})$ in total. Now fix a mode $\kappa \le k - d$. By [Per26, Lemma 3], at most one root lies in $(\kappa, t_\kappa]$ where $t_\kappa = \kappa + \kappa^{1/3}$; if present, its shift satisfies $r_0(m) - r_0(0) \le m / (2 r_0(0) \inf_{[r_0(0), r_0(m)]}\theta_\kappa')$. Since $r_0(0) \ge \kappa + c_0 \kappa^{1/3}$ for a positive constant $c_0$ (from the Airy lower bound on the first root of $\theta_\kappa = \frac{\pi}{4}$), we have $\theta_\kappa'(x) \ge 1 - \kappa/x \ge c_1 \kappa^{-2/3}$ on $[r_0(0), r_0(m)]$, whence $r_0(m) - r_0(0) = O_m(\kappa^{-1/3})$ and summing over $\kappa < k$ contributes $O_m(k^{2/3})$.

For roots $r \in (t_\kappa, k)$, equation (14) shows that the even root $r_{2j}(m)$ satisfies $\varphi(r_{2j}(m)) - \varphi_1(r_{2j}(m)) = j\pi = \varphi(r_{2j}(0))$ and the odd root $r_{2j+1}(m)$ satisfies $\varphi(r_{2j+1}(m)) - \varphi_2(r_{2j+1}(m)) = (j+\frac{1}{2})\pi = \varphi(r_{2j+1}(0))$. Differentiating $\tan\varphi = \sqrt{\frac{1+s}{1-s}}\tan(\theta_\kappa - \frac{\pi}{4})$ directly via $\theta_\kappa' = 1 - s\cos 2(\theta_\kappa - \frac{\pi}{4})$ gives the exact identity
$$
\varphi'(x) = \frac{1}{w(x)}\Bigl(1 - \frac{\kappa x}{2 D(x)^3}\sin 2\varphi(x)\Bigr), \qquad |\varphi''(x)| = O\!\Bigl(\frac{\kappa x}{D(x)^4} + \frac{\kappa}{x D(x)}\Bigr).
$$
On $x \ge t_\kappa = \kappa + \kappa^{1/3}$ ($\kappa \ge \frac{1}{2}$), $D(x)^2 \ge 2\kappa^{4/3}$ implies $\frac{\kappa x}{2 D(x)^3} \le \frac{1}{2\sqrt{2}} < \frac{1}{2}$ uniformly, so $\frac{1}{2 w(x)} \le \varphi'(x) \le \frac{3}{2 w(x)}$. Since $\tan\varphi_i(x) \le \frac{m}{D(x)}$ and $\varphi' \ge \frac{1}{2w}$, each root shift satisfies $\Delta r_j := r_j(m) - r_j(0) = O_m(r_j / D(r_j)^2)$ (in particular $O_m(\kappa^{-1/3})$ near $t_\kappa$, so $D(r_j(m)) \asymp D(r_j)$ uniformly), and $|\varphi_i'(x)| = O_m(\frac{\kappa}{D^3} + \frac{1}{x D})$. Expanding $\varphi(r_j(m)) - \varphi(r_j(0)) = \varphi_i(r_j(m))$ and replacing $\varphi'(r_j)^{-1}$ by $w(r_j)$ (relative error $O(\frac{\kappa r_j}{D^3})$) and $\varphi_i(r_j(m))$ by $\varphi_i(r_j)$ yields uniformly
$$
r_{2j}(m) - r_{2j}(0) = w(r_{2j})\varphi_1(r_{2j}) + O_m\!\Bigl(\frac{\kappa r_{2j}^2}{D^5} + \frac{r_{2j}}{D^4} + \frac{\kappa r_{2j}^4}{D^9}\Bigr),
$$
and the analogous expression for $r_{2j+1}(m) - r_{2j+1}(0)$ with $\varphi_2$. Since the root spacing is $\asymp w(r) = r/D$, summing the Taylor remainder over $(t_\kappa, k)$ is bounded uniformly by $\int_{t_\kappa}^k O_m(\frac{\kappa r}{D^4} + \frac{1}{D^3} + \frac{\kappa r^3}{D^8})\,dr = O_m(\kappa^{-1/3})$. For the sum-to-integral comparison, on each consecutive root pair $[r_{2j}, r_{2j+2}] \subset (t_\kappa, k)$ we have $\frac{1}{\pi}\int_{r_{2j}}^{r_{2j+2}}\varphi'(x)\,dx = 1$ and $|(w\varphi_2)'(x)| = O_m(\frac{\kappa x}{D^4} + \frac{1}{D^2})$. Replacing $w(r_{2j+1})\varphi_2(r_{2j+1})$ by $w(r_{2j})\varphi_2(r_{2j})$ and applying Lemma \ref{lem.phase} gives $\varphi_1 + \varphi_2 = \arctan(m/D)$, while comparing $w(r_{2j})\arctan(m/D(r_{2j}))$ with $\frac{1}{\pi}\int_{r_{2j}}^{r_{2j+2}}\arctan(m/D(x))\,dx$ via $\frac{1}{\pi}\int_{r_{2j}}^{r_{2j+2}}\varphi'(x)\,dx = 1$ incurs per-pair error $O_m(\frac{\kappa r^2}{D^5} + \frac{r}{D^3} + \frac{r^3}{D^5})$. Summing against density $D/r$ over $(t_\kappa, k)$ gives $\int_{t_\kappa}^k O_m(\frac{\kappa r}{D^4} + \frac{1}{D^2} + \frac{r^2}{D^4})\,dr = O_m(\kappa^{-1/3} + \frac{\log k}{\kappa})$, and allowing $O(1)$ unpaired or truncated boundary roots near $k$ and $t_\kappa$ yields
$$
\sum_{r_j(0) \in (t_\kappa, k)} \bigl(\min(k, r_j(m)) - r_j(0)\bigr)
= \frac{1}{\pi}\int_{t_\kappa}^k \arctan\!\Bigl(\frac{m}{\sqrt{x^2 - \kappa^2}}\Bigr)\,dx + O_m\!\Bigl(\frac{k}{D(k)^2} + \kappa^{-1/3} + \frac{\log k}{\kappa}\Bigr).
\tag{16}
$$
Summing the error term over $\kappa \le k - d$ contributes $O_m(\log k + k^{2/3} + \log^2 k) = O_m(k^{2/3})$. Moreover, $\int_\kappa^{t_\kappa} \arctan(m/\sqrt{x^2-\kappa^2})\,dx \le \int_\kappa^{t_\kappa} \frac{m}{\sqrt{2\kappa(x-\kappa)}}\,dx = O_m(\kappa^{-1/3})$, whose sum over $\kappa < k$ is $O_m(k^{2/3})$. To sum the main integral over $\kappa < k$, define for $\kappa \in [0, k]$
$$
F_k(\kappa) := \frac{1}{\pi}\int_\kappa^k \arctan\!\Bigl(\frac{m}{\sqrt{x^2 - \kappa^2}}\Bigr)\,dx = \frac{1}{\pi}\int_0^{\sqrt{k^2 - \kappa^2}} \frac{y\arctan(m/y)}{\sqrt{y^2 + \kappa^2}}\,dy,
$$
via $y = \sqrt{x^2 - \kappa^2}$. Since both the upper limit $\sqrt{k^2 - \kappa^2}$ and the positive integrand are decreasing in $\kappa \in [0, k]$, $F_k$ is nonnegative and strictly decreasing on $[0, k]$ with $F_k(k) = 0$ and $F_k(0) = \frac{1}{\pi}\int_0^k \arctan(m/y)\,dy = \frac{k}{\pi}\arctan(m/k) + \frac{m}{2\pi}\log(1 + k^2/m^2) = O_m(\log(2 + k))$. Comparing the half-integer sum ($\kappa = j + \frac{1}{2}$) with the integral via $\int_{j+1/2}^{\min(k, j+3/2)} F_k \le F_k(j + \frac{1}{2}) \le \int_{\max(0, j-1/2)}^{j+1/2} F_k$ for $j \ge 1$ (together with $0 \le F_k(\frac{1}{2}) \le F_k(0)$) gives $\bigl|\sum_{\kappa < k} F_k(\kappa) - \int_0^k F_k(\kappa)\,d\kappa\bigr| \le F_k(0) = O_m(\log(2 + k))$. Applying Fubini's theorem and Lemma \ref{lem.phase} yields
$$
-\frac{1}{\pi}\sum_{\kappa < k}\int_\kappa^k \arctan\!\Bigl(\frac{m}{\sqrt{x^2 - \kappa^2}}\Bigr)\,dx
= -\frac{1}{2}\int_0^k \bigl(m + x - \sqrt{x^2 + m^2}\bigr)\,dx + O_m(\log(2 + k))
= -\frac{m}{2}k + O_m(\log(2 + k)).
$$
Combining with the massless two-term law $R_1(k; 0) = \frac{1}{12}k^3 - \frac{1}{12}k + O(k^{2/3})$ [Per26, Theorem 2] yields
$$
R_1^{\mathrm{mom}}(k; m) = \frac{k^3}{12} - \Bigl(\frac{1}{12} + \frac{m}{2}\Bigr)k + O_m(k^{2/3}).
\tag{17}
$$
For the energy Riesz mean, integrating $R_1^{\mathrm{en}}(\Lambda; m) - W_1^{\mathrm{en}}(\Lambda; m) = \int_0^k \frac{t}{\sqrt{t^2+m^2}}(N(t; m) - \frac{t^2}{4})\,dt$ by parts gives
$$
R_1^{\mathrm{en}}(\Lambda; m) - W_1^{\mathrm{en}}(\Lambda; m)
= \frac{k}{\Lambda}\bigl(R_1^{\mathrm{mom}}(k; m) - W_1^{\mathrm{mom}}(k)\bigr)
- \int_0^k \frac{m^2}{(t^2 + m^2)^{3/2}}\bigl(R_1^{\mathrm{mom}}(t; m) - W_1^{\mathrm{mom}}(t)\bigr)\,dt.
$$
Since $R_1^{\mathrm{mom}}(t; m) - W_1^{\mathrm{mom}}(t) = O_m(t)$, the integral is $O_m(\log(2 + k))$, while $\frac{k}{\Lambda} = 1 - O_m(k^{-2})$, yielding $R_1^{\mathrm{en}}(\Lambda; m) = W_1^{\mathrm{en}}(\Lambda; m) - (\frac{1}{12} + \frac{m}{2})\Lambda + O_m(\Lambda^{2/3})$.

Finally, for part (d), let $\chi \ge 0$ be smooth, nonzero, and supported in $(1, 2)$, put $\chi_K(k) = \chi(k/K)$, and set $\omega = 4\sqrt{2}$ (the length of the inscribed square). By (17), $\int (N(k; m) - W_0(k))\chi_K(k)\,dk = O_m(K)$. Meanwhile, in $I_m = \int (N(k; m) - W_0(k))\chi_K(k)e^{i\omega k}\,dk$, Proposition \ref{prop.mono} gives $k_j(m) \ge k_j(0)$ for every $j \ge 1$, so $N(k; m) \le N(k; 0)$ pointwise for all $k > 0$. Hence by (17) and its massless case,
$$
\int_K^{2K} |N(k; 0) - N(k; m)|\,dk
= \int_K^{2K} \bigl(N(k; 0) - N(k; m)\bigr)\,dk
= \bigl(R_1^{\mathrm{mom}}(2K; 0) - R_1^{\mathrm{mom}}(2K; m)\bigr) - \bigl(R_1^{\mathrm{mom}}(K; 0) - R_1^{\mathrm{mom}}(K; m)\bigr)
= \frac{m}{2}K + O_m(K^{2/3}).
$$
Consequently, $|I_m - I_0| \le \|\chi\|_\infty \int_K^{2K} |N(k; 0) - N(k; m)|\,dk = O_m(K) = o(K^{3/2})$. By [Per26, Section 6], the massless integral satisfies $|I_0| \ge c_0 K^{3/2}$ for large $K$, so $|I_m| \ge \frac{1}{2}c_0 K^{3/2}$ for all large $K$. As in [Per26, Section 6], combining $\int |N - W_0|\chi_K \ge |I_m| \ge c K^{3/2}$ with $\int (N - W_0)\chi_K = O_m(K)$ forces both $\limsup (N(k; m) - W_0(k))/k^{1/2} > 0$ and $\liminf (N(k; m) - W_0(k))/k^{1/2} < 0$. $\square$

# Flat cylinders: breakdown, aspect-ratio dichotomy, and mass restoration {#sec.cyl}

On the flat cylinder $C_{L,W} = (\mathbb{R}/L\mathbb{Z}) \times [0, W]$, separation of variables with $\psi(x, y) = e^{i p_n x}\phi(y)$ ($p_n = 2\pi n/L$, $n \in \mathbb{Z}$) reduces $D_m\psi = E\psi$ to the first-order system
$$
\phi'(y) = M \phi(y), \qquad M = \begin{pmatrix} -p_n & E + m \\ m - E & p_n \end{pmatrix},
\tag{18}
$$
with infinite-mass boundary conditions $\phi_2(0) = \phi_1(0)$ at $y = 0$ ($\mathbf{n} = (0, -1)$) and $\phi_2(W) = -\phi_1(W)$ at $y = W$ ($\mathbf{n} = (0, 1)$).

*Proof of Theorem \ref{thm.cyl}(a).* Notice $\mathrm{tr}(M) = 0$ and $\det(M) = E^2 - m^2 - p_n^2 =: \kappa^2$, so $M^2 = -\kappa^2 I_2$. Starting from $\phi(0) = (1, 1)^T$, the solution of (18) is $\phi(y) = \cos(\kappa y)(1, 1)^T + \frac{\sin(\kappa y)}{\kappa} M(1, 1)^T$. Since $M(1, 1)^T = (E + m - p_n,\, m - E + p_n)^T$, the sum of its two components is $2m$, independent of both $p_n$ and $E$. The boundary condition $\phi_1(W) + \phi_2(W) = 0$ therefore simplifies identically to
$$
\kappa \cos(\kappa W) + m \sin(\kappa W) = 0.
\tag{19}
$$
For imaginary $\kappa = i\gamma$ ($\gamma > 0$), (19) becomes $\gamma\cosh(\gamma W) + m\sinh(\gamma W) = 0$, which has no solution for $m \ge 0$ (and $\kappa = 0$ gives $1 + mW = 0$, impossible). For $m = 0$, the positive roots are $\kappa_j(0) = (j + \frac{1}{2})\pi/W$ ($j \ge 0$). For $m > 0$, $\cot(\kappa W) = -m/\kappa$ has a unique root $\kappa_j(m)$ in each interval $((j + \frac{1}{2})\pi/W, (j + 1)\pi/W)$, strictly increasing in $m$ because $\partial_m \kappa_j = \frac{\kappa_j}{W(\kappa_j^2 + m^2) + m} > 0$ (obtained by differentiating (19) implicitly and substituting $\cos(\kappa_j W) = -\frac{m}{\kappa_j}\sin(\kappa_j W)$). This proves part (a) and completes the cylinder claim of Proposition \ref{prop.mono}. $\square$

## Exact 2D Poisson summation for $m = 0$ {#sec.cyl.poisson}

At $m = 0$, the symmetry $j \mapsto -j - 1$ extends the sum over $j \ge 0$ to all $j \in \mathbb{Z}$ with a factor $\frac{1}{2}$:
$$
R_\gamma(k; C_{L,W}) = \frac{1}{2} \sum_{(n, j) \in \mathbb{Z}^2} \biggl(k - \sqrt{\Bigl(\frac{2\pi n}{L}\Bigr)^2 + \Bigl(\frac{(j + \frac{1}{2})\pi}{W}\Bigr)^2}\biggr)_+^\gamma.
\tag{20}
$$
For $f_\gamma(\xi) = (k - |\xi|)_+^\gamma$ on $\mathbb{R}^2$, its radial Fourier transform at $|\eta| = r > 0$ is
$$
\widehat{f_\gamma}(\eta) = \int_{\mathbb{R}^2} (k - |\xi|)_+^\gamma e^{-i\xi\cdot\eta}\,d\xi = 2\pi k^{\gamma + 2} \mathcal{I}_\gamma(k r), \qquad
\mathcal{I}_\gamma(R) := \int_0^1 (1 - t)^\gamma t J_0(R t)\,dt.
\tag{21}
$$

```{=latex}
\begin{lemma}[Asymptotics of $\mathcal{I}_\gamma(R)$]\label{lem.igamma}
For every $\gamma > 1/2$, as $R \to \infty$,
\[
\mathcal{I}_\gamma(R) = \frac{\gamma}{R^3} - \frac{9\binom{\gamma}{3}}{R^5} + \Gamma(\gamma + 1)\sqrt{\frac{2}{\pi}} \frac{\cos\!\bigl(R - \frac{(2\gamma+3)\pi}{4}\bigr)}{R^{\gamma + 3/2}} + O_\gamma\!\bigl(R^{-\min(7,\,\gamma + 5/2)}\bigr),
\]
where $\binom{\gamma}{3} = \frac{1}{6}\gamma(\gamma - 1)(\gamma - 2)$. In particular, $|\mathcal{I}_\gamma(R)| \le C_\gamma R^{-\min(3,\,\gamma+3/2)}$ for all $R \ge 1$.
\end{lemma}
```

<!-- statement
id: lem.igamma
label: PROVED
-->

*Proof of Lemma \ref{lem.igamma}.* Insert a smooth cutoff $\eta \in C_c^\infty([0, 1))$ with $\eta \equiv 1$ near $0$ and $\eta \equiv 0$ near $1$, splitting $\mathcal{I}_\gamma(R) = \int_0^1 \eta(t)(1-t)^\gamma t J_0(Rt)\,dt + \int_0^1 (1-\eta(t))(1-t)^\gamma t J_0(Rt)\,dt$. For the first integral, expand $(1-t)^\gamma = 1 - \gamma t + \binom{\gamma}{2} t^2 - \binom{\gamma}{3} t^3 + O(t^4)$ and use the distributional Hankel moments $\lim_{\epsilon \to 0^+} \int_0^\infty t^s e^{-\epsilon t} J_0(Rt)\,dt$, which vanish for odd $s$ and equal $-R^{-3}$ for $s = 2$ and $+9 R^{-5}$ for $s = 4$ (by repeated differentiation of $\int_0^\infty e^{-\epsilon t} J_0(Rt)\,dt = (\epsilon^2 + R^2)^{-1/2}$ with respect to $\epsilon$). Integrating by parts repeatedly on the smooth compactly supported remainder gives $\frac{\gamma}{R^3} - \frac{9\binom{\gamma}{3}}{R^5} + O_\gamma(R^{-7})$. For the second integral, substitute $u = 1 - t$ (so $t = 1 - u$) and insert the Hankel symbol representation $J_0(z) = \mathrm{Re}\bigl(\sqrt{\frac{2}{\pi z}} e^{i(z - \pi/4)}(1 + \psi(z))\bigr)$, where $\psi(z)$ is a symbol of order $-1$ on $[1, \infty)$ ($|\psi^{(m)}(z)| \le C_m z^{-1-m}$ for every $m \ge 0$). Carrying the radial factor $t = 1 - u$ against $(1-u)^{-1/2}$ gives the amplitude $\rho(u) := (1 - \eta(1-u))(1-u)^{1/2}$ on the support of $1 - \eta(1-\cdot)$ (where $1 - u \ge c_0 > 0$), with $\rho(u) = 1 + O(u)$ near $u = 0$, and error amplitude $a_R(u) := \rho(u)\psi(R(1-u))$ satisfying $|\partial_u^m a_R(u)| \le C_m R^{-1}$ for every $m \ge 0$. Writing $\rho(u) = 1 + (\rho(u) - 1)$ (with the $e^{-\epsilon u}$, $\epsilon \to 0^+$ regularization), the constant $1$ contributes $\Gamma(\gamma+1) R^{-\gamma-1} e^{-i(\gamma+1)\pi/2}$ when integrated against $u^\gamma e^{-iRu}$. For both the remainder $\rho(u) - 1$ (which is $O(u)$ near $0$ and equals $-1$ for $u \ge 1 - c_0$) and $a_R(u)$, splitting the $u$-integral at $u = 1/R$ gives $O_\gamma(R^{-\gamma-2})$ on $[0, 1/R]$, while on $[1/R, \infty)$ (valid for both fractional and integer $\gamma$) integrating by parts $M = \lceil \gamma \rceil + 2$ times away from zero bounds all boundary terms at $u = 1/R$ and the remaining bulk integral by $O_\gamma(R^{-\gamma-2})$. Multiplying by $\sqrt{\frac{2}{\pi R}}e^{i(R - \pi/4)}$ and taking the real part yields the stated oscillatory leading term with remainder $O_\gamma(R^{-\gamma-5/2})$. $\square$

For every $\gamma > \frac{1}{2}$, Lemma \ref{lem.igamma} shows $\widehat{f_\gamma}(\eta) = O_\gamma(|\eta|^{-\min(3, \gamma+3/2)})$, which is absolutely summable over $\mathbb{Z}^2$ since $\min(3, \gamma + \frac{3}{2}) > 2$. The dual lattice to $(\frac{2\pi}{L}\mathbb{Z}) \times (\frac{\pi}{W}(\mathbb{Z} + \frac{1}{2}))$ consists of $(p L, 2q W)$ with phase $(-1)^q$ and covolume $\frac{2\pi^2}{LW}$. Hence 2D Poisson summation holds absolutely for every $\gamma > \frac{1}{2}$ and $k > 0$:
$$
R_\gamma(k; C_{L,W}) - W_\gamma(k; C_{L,W}) = \frac{LW}{2\pi} k^{\gamma + 2} \sum_{(p,q) \ne (0,0)} (-1)^q\,\mathcal{I}_\gamma(k r_{p,q}), \qquad r_{p,q} = \sqrt{p^2 L^2 + 4 q^2 W^2}.
\tag{22}
$$

## Proof of Theorem \ref{thm.cyl}(b), (c), and (d) {#sec.cyl.proof}

*Proof of Theorem \ref{thm.cyl}(b).* Fix $L, W > 0$. For any $\gamma \in (\frac{1}{2}, \frac{3}{2})$, substituting Lemma \ref{lem.igamma} into (22) yields
$$
R_\gamma(k; C_{L,W}) - W_\gamma(k; C_{L,W}) = k^{1/2}\,\Psi_{L,W,\gamma}(k) + O_{\gamma, L, W}\bigl(k^{\max(\gamma - 1,\, -1/2)}\bigr),
\tag{23}
$$
where
$$
\Psi_{L,W,\gamma}(k) = \frac{LW}{2\pi}\Gamma(\gamma + 1)\sqrt{\frac{2}{\pi}} \sum_{(p,q) \ne (0,0)} \frac{(-1)^q}{r_{p,q}^{\gamma + 3/2}} \cos\!\Bigl(k r_{p,q} - \frac{(2\gamma + 3)\pi}{4}\Bigr).
$$
Because $\gamma + \frac{3}{2} > 2$, the series converges absolutely and uniformly on $\mathbb{R}$, so $\Psi_{L,W,\gamma}$ is a continuous Bohr almost-periodic function with mean zero. It is not identically zero: grouping terms by the distinct positive lengths $r > 0$, the smallest length $r_1 = \min(L, 2W)$ has a nonzero Fourier coefficient (if $L < 2W$, only $(\pm 1, 0)$ achieve $r_1$ with total weight $+2$; if $L > 2W$, only $(0, \pm 1)$ achieve $r_1$ with weight $-2$; if $L = 2W$, then $(\pm 1, 0)$ and $(0, \pm 1)$ cancel at $r = L$, and the next shortest length is $\sqrt{2}L$ achieved by $(\pm 1, \pm 1)$ with all four signs equal to $-1$, total weight $-4 \ne 0$). A nonzero mean-zero Bohr almost-periodic function attains values arbitrarily close to $\sup \Psi > 0$ and $\inf \Psi < 0$ at arbitrarily large $k$, which proves part (b) for all $\gamma \in (\frac{1}{2}, \frac{3}{2})$.

For $\gamma \in [0, \frac{1}{2}]$, let $\Delta_\beta(k) := R_\beta(k) - W_\beta(k)$, let $\chi \ge 0$ be smooth, nonzero, and supported in $(1, 2)$ (so $\mathrm{supp}(\chi) \subset [1+\eta, 2-\eta]$ for some $\eta > 0$), set $\psi_K(k) := \chi(k/K) e^{i r_{\mathrm{coh}} k}$, and let $r_{\mathrm{coh}}$ be the shortest dual length with nonzero weight ($r_1$, or $\sqrt{2}L$ when $L = 2W$). By (23) at $\gamma = 1$, $\int_K^{2K} \Delta_1(k)\psi_K(k)\,dk = c_1 K^{3/2} + o(K^{3/2})$ with $c_1 \ne 0$. On the other hand, $\Delta_1(k) = c_\gamma^{\mathrm{RL}}\int_0^k (k-t)^{-\gamma}\Delta_\gamma(t)\,dt$ with $c_\gamma^{\mathrm{RL}} = \frac{1}{\Gamma(1-\gamma)\Gamma(1+\gamma)}$ for $\gamma \in (0, \frac{1}{2}]$ (and $\Delta_1(k) = \int_0^k \Delta_0(t)\,dt$ at $\gamma = 0$), so Fubini's theorem gives
$$
\int_K^{2K} \Delta_1(k)\psi_K(k)\,dk = \int_0^{2K} \Delta_\gamma(t)\,\Phi_K(t)\,dt, \qquad
\Phi_K(t) := c_\gamma^{\mathrm{RL}}\int_t^{2K} (k-t)^{-\gamma}\psi_K(k)\,dk
$$
(with $c_0^{\mathrm{RL}} = 1$). On $t \in [0, K]$, every $k \in \mathrm{supp}(\psi_K)$ satisfies $k - t \ge \eta K$, so $4$ integrations by parts against $e^{i r_{\mathrm{coh}} k}$ give $|\Phi_K(t)| = O(K^{-3-\gamma})$, and hence $\int_0^K |\Delta_\gamma(t)\Phi_K(t)|\,dt = O(K^{\gamma+3} K^{-3-\gamma}) = O(1)$ using the trivial bound $|\Delta_\gamma(t)| = O(t^{\gamma+2})$. On $t \in [K, 2K]$, substituting $k = t + s$, inserting a cutoff $\phi \in C_c^\infty([0, 2))$ with $\phi \equiv 1$ on $[0, 1]$ (since $\chi(\frac{t+s}{K}) = 0$ for $s \ge K$), and expanding $\chi(\frac{t+s}{K}) = \sum_{j=0}^3 \frac{s^j}{j! K^j}\chi^{(j)}(\frac{t}{K}) + R_4(t, s)$ with $|R_4^{(m)}(t, s)| \le C_m K^{-4} s^{4-m}$ ($0 \le m \le 4$) yields
$$
\Phi_K(t) = e^{i r_{\mathrm{coh}} t}\biggl[\sum_{j=0}^3 \frac{c_{j,\gamma}}{K^j}\chi^{(j)}\!\Bigl(\frac{t}{K}\Bigr) + O(K^{-3-\gamma})\biggr], \qquad
c_{0,\gamma} = c_\gamma^{\mathrm{RL}}\Gamma(1-\gamma)(-i r_{\mathrm{coh}})^{\gamma-1} = \frac{(-i r_{\mathrm{coh}})^{\gamma-1}}{\Gamma(1+\gamma)}
$$
(where $\int_0^\infty s^{j-\gamma}\phi(s/K) e^{i r_{\mathrm{coh}} s}\,ds = \Gamma(1+j-\gamma)(-i r_{\mathrm{coh}})^{\gamma-1-j} + O(K^{j-\gamma-4})$ and $4$ integrations by parts bound the $R_4$ contribution by $O(K^{-3-\gamma})$). Since all $\chi^{(j)}(t/K)$ vanish outside $[K, 2K]$ and the $O(K^{-3-\gamma})$ remainder integrates against $|\Delta_\gamma(t)| = O(K^{\gamma+2})$ to $O(1)$, we obtain $|c_1| K^{3/2} - o(K^{3/2}) \le C_\gamma \int_K^{2K} |\Delta_\gamma(t)|\,dt + O(1)$, so $\int_K^{2K} |\Delta_\gamma(t)|\,dt \ge c_\gamma' K^{3/2}$ for large $K$ with $c_\gamma' > 0$. Meanwhile, for $\gamma \in [0, \frac{1}{2})$ we have $\gamma + 1 \in [1, \frac{3}{2}) \subset (\frac{1}{2}, \frac{3}{2})$, so (23) gives $\Delta_{\gamma+1}(k) = O(k^{1/2})$, while at $\gamma = \frac{1}{2}$ the open range of (23) excludes $\gamma + 1 = \frac{3}{2}$ and applying (26) below directly at order $\frac{3}{2} > 1$ (which depends only on Lemma \ref{lem.igamma} and (22)) likewise gives $\Delta_{3/2}(k) = O(k^{1/2})$. Hence $\int_K^{2K} \Delta_\gamma(t)\,dt = \frac{\Delta_{\gamma+1}(2K) - \Delta_{\gamma+1}(K)}{\gamma+1} = O(K^{1/2})$. Combining this with $\int_K^{2K} |\Delta_\gamma(t)|\,dt \ge c_\gamma' K^{3/2}$ forces both $\limsup (R_\gamma - W_\gamma)/k^{1/2} > 0$ and $\liminf (R_\gamma - W_\gamma)/k^{1/2} < 0$ for every $\gamma \in [0, \frac{1}{2}]$. $\square$

*Proof of Theorem \ref{thm.cyl}(c).* Let $r = L/(2W) > 0$. Applying 1D Poisson summation to the $q$-sum for each $p \ne 0$ in (5), using $\int_{\mathbb{R}} (a^2 + x^2)^{-3/2} e^{-2\pi i \xi x}\,dx = \frac{4\pi|\xi|}{a} K_1(2\pi a|\xi|)$, gives the Chowla-Selberg identity
$$
\mathcal{E}(r) = -\frac{3}{2}\zeta(3) + 16\pi \sum_{p=1}^\infty \sum_{m=0}^\infty \frac{m + \frac{1}{2}}{p r}\,K_1\!\bigl(2\pi p r(m + \tfrac{1}{2})\bigr).
\tag{24}
$$
Since $x \mapsto x^{-1} K_1(x)$ is positive and strictly decreasing on $(0, \infty)$, every term in the double sum is positive and strictly decreasing in $r$, with $\mathcal{E}(r) \sim 2\zeta(3)r^{-3} \to +\infty$ as $r \to 0^+$ and $\mathcal{E}(r) \to -\frac{3}{2}\zeta(3) < 0$ as $r \to \infty$. Thus $\mathcal{E}(r)$ has a unique zero $r_* > 0$.

To certify $r_*$ and analyze the heat trace simultaneously, we use the Gamma-function identity $A^{-3/2} = \frac{2}{\sqrt{\pi}}\int_0^\infty \sqrt{u}\,e^{-Au}\,du$. For every $s \ge 0$, define
$$
\mathcal{F}(r, s) := \sum_{(p,q) \ne (0,0)} \frac{(-1)^q}{(s^2 + p^2 r^2 + q^2)^{3/2}} = \frac{2}{\sqrt{\pi}}\int_0^\infty \sqrt{u}\,e^{-u s^2}\,g_r(u)\,du,
\tag{25}
$$
where $g_r(u) := \theta_3(0, e^{-u r^2})\theta_4(0, e^{-u}) - 1$. In Part 2a of `cert_graphene_mitbag.c`, evaluating $\mathcal{E}(r) = \mathcal{F}(r, 0)$ by certified midpoint-derivative interval quadrature gives $\mathcal{E}(0.852515) \ge 2.629 \times 10^{-5} > 0$ and $\mathcal{E}(0.852522) \le -2.523 \times 10^{-5} < 0$, certifying $r_* \in [0.852515, 0.852522]$ and $\alpha_* = 2r_* \in [1.705030, 1.705044]$.

For $\gamma > 1$, inserting Lemma \ref{lem.igamma} into (22) yields
$$
\begin{aligned}
R_\gamma(k; C_{L,W}) - W_\gamma(k; C_{L,W}) &= \frac{LW}{2\pi (2W)^3}\,\gamma\,\mathcal{E}(r)\,k^{\gamma - 1} - \frac{9 LW}{2\pi (2W)^5}\binom{\gamma}{3} Z_5(r)\,k^{\gamma - 3} \\
&\quad + O_{\gamma, L, W}\bigl(k^{\max(1/2,\,\gamma - 5)}\bigr),
\end{aligned}
\tag{26}
$$
where $Z_5(r) = \sum_{(p,q)\ne(0,0)} (-1)^q (p^2 r^2 + q^2)^{-5/2}$. Since the 2D Fourier transform of $e^{-t|\xi|}$ is $2\pi t (t^2 + |\eta|^2)^{-3/2}$ and (20) sums half of the $\mathbb{Z}^2$ lattice to cover the positive spectrum $E_j > 0$ (which is half of the full symmetric spectrum of $|D_0|$ by charge conjugation $C\psi = \sigma_1\bar\psi$), 2D Poisson summation yields the exact positive-spectrum heat-trace identity
$$
\mathrm{Tr}_+\bigl(e^{-t|D_0(C_{L,W})|}\bigr) - \frac{LW}{2\pi t^2}
= \frac{1}{2}\mathrm{Tr}\bigl(e^{-t|D_0(C_{L,W})|}\bigr) - \frac{LW}{2\pi t^2}
= \frac{LW}{2\pi(2W)^3}\,t\,\mathcal{F}\!\Bigl(r, \frac{t}{2W}\Bigr) \qquad (\forall t > 0),
\tag{27}
$$
and equivalently $\mathrm{Tr}(e^{-t|D_0(C_{L,W})|}) - \frac{LW}{\pi t^2} = \frac{LW}{\pi(2W)^3}\,t\,\mathcal{F}(r, \frac{t}{2W})$. We now treat the three regimes of $L/W = 2r$:

- *Case $L/W < \alpha_*$ ($r < r_*$):* Here $\mathcal{E}(r) > 0$. By (26), for every $\gamma > 3/2$ we have $R_\gamma(k) - W_\gamma(k) \sim c k^{\gamma-1} \to +\infty$, and combined with part (b) (and Aizenman-Lieb monotonicity in $\gamma$), $R_\gamma \le W_\gamma$ fails for every $\gamma \ge 0$, so $\gamma_*(C_{L,W}) = +\infty$. By (27), $\mathcal{F}(r, t/(2W)) \to \mathcal{E}(r) > 0$ as $t \to 0^+$, so $\mathrm{Tr}_+(e^{-t|D_0|}) > \frac{LW}{2\pi t^2}$ (and $\mathrm{Tr}(e^{-t|D_0|}) > \frac{LW}{\pi t^2}$) for all small $t > 0$.
- *Heat trace for $L/W \ge \alpha_*$ ($r \ge r_*$):* By the same Chowla-Selberg expansion as (24) with $a_p = \sqrt{s^2 + p^2 r^2}$, $r \mapsto \mathcal{F}(r, s)$ is strictly decreasing for every fixed $s \ge 0$. It therefore suffices to prove $\mathcal{F}(r_*, s) < 0$ for all $s > 0$. For $u \ge 2.6$ and $r \in [0.852515, 0.852522]$, $\theta_3(e^{-ur^2}) > 1 + 2 e^{-ur^2}$ and $\theta_4(e^{-u}) > 1 - 2e^{-u}$, so $g_r(u) > 2 e^{-u r^2}(1 - e^{-u(1-r^2)} - 2 e^{-u}) > 0$. For $u \in (0, 0.05]$, the Jacobi modular transformation gives $\theta_3\theta_4 \le \frac{2.2\pi}{r u} e^{-\pi^2/(4u)} < 10^{-10}$, so $g_r(u) < 0$. Part 2b of `cert_graphene_mitbag.c` certifies for all $r \in [0.852515, 0.852522]$ that $g_r(u) \le -0.04966 < 0$ on $[0.05, 1.50]$, $g_r'(u) \ge 0.24426 > 0$ on $[1.50, 1.75]$, and $g_r(u) \ge 0.02787 > 0$ on $[1.75, 2.60]$. Hence $g_{r_*}$ has a unique zero $u_0 \in (1.50, 1.75)$ with $g_{r_*} < 0$ on $(0, u_0)$ and $g_{r_*} > 0$ on $(u_0, \infty)$. By the pointwise Karlin inequality (`karlin_pointwise_nonpos` in Lean 4), $(e^{(u_0 - u)s^2} - 1) g_{r_*}(u) < 0$ everywhere on $(0, \infty) \setminus \{u_0\}$ for every $s > 0$, whence
  $$
  e^{u_0 s^2}\mathcal{F}(r_*, s) = e^{u_0 s^2}\mathcal{F}(r_*, s) - \mathcal{F}(r_*, 0) = \frac{2}{\sqrt{\pi}}\int_0^\infty \sqrt{u}\bigl(e^{(u_0 - u)s^2} - 1\bigr) g_{r_*}(u)\,du < 0.
  $$
  Thus $\mathcal{F}(r, s) < 0$ for all $r \ge r_*$ and all $s > 0$, proving $\mathrm{Tr}_+(e^{-t|D_0|}) < \frac{LW}{2\pi t^2}$ (and $\mathrm{Tr}(e^{-t|D_0|}) < \frac{LW}{\pi t^2}$) for all $t > 0$.
- *Critical order for $L/W > \alpha_*$ and $L/W = \alpha_*$:* When $L/W = \alpha_*$ ($r = r_*$), $\mathcal{E}(r_*) = 0$ and the leading $k^{\gamma-1}$ drift in (26) vanishes; for all $\gamma \in (\frac{1}{2}, \frac{7}{2})$, $k^{1/2}$ dominates $k^{\gamma - 3}$, so the same almost-periodic argument as in part (b) forces $\gamma_*(C_{L,W}) \ge \frac{7}{2}$. When $L/W > \alpha_*$ ($r > r_*$), we already have $\gamma_* \ge \frac{3}{2}$ from part (b). To prove $\gamma_* < \infty$, put $t = \gamma/k \in (0, \infty)$ in (22):
  $$
  \frac{R_\gamma(k) - W_\gamma(k)}{W_\gamma(k)} = \frac{(\gamma + 1)(\gamma + 2)}{\gamma^2} \sum_{(p,q) \ne (0,0)} (-1)^q\,\gamma^2 \mathcal{I}_\gamma\!\Bigl(\frac{\gamma}{t} r_{p,q}\Bigr).
  $$
  For $\gamma > 2$ and $x > 0$, substituting $s = u/\gamma$ and integrating by parts twice using $\frac{d}{du}(u J_1(xu)) = x u J_0(xu)$ and $\frac{d}{du} J_0(xu) = -x J_1(xu)$ gives
  $$
  \gamma^2 \mathcal{I}_\gamma(\gamma x) = \frac{1}{x^2}\int_0^\gamma f_\gamma(u)\,J_0(xu)\,du, \qquad f_\gamma(u) := \Bigl(1 - \frac{u}{\gamma}\Bigr)^{\gamma-1} - \frac{\gamma-1}{\gamma} u\Bigl(1 - \frac{u}{\gamma}\Bigr)^{\gamma-2},
  $$
  extended by $0$ for $u \ge \gamma$. Comparing with $f_\infty(u) := (1 - u)e^{-u}$, which satisfies $f_\infty(0) = f_\gamma(0) = 1$ and $\frac{1}{x^2}\int_0^\infty f_\infty(u) J_0(xu)\,du = \int_0^\infty u e^{-u} J_0(xu)\,du = (1 + x^2)^{-3/2}$, and integrating by parts once more against $F_x(u) := \int_u^\infty J_0(xv)\,dv = \frac{1}{x}\int_{xu}^\infty J_0(w)\,dw$ (bounded uniformly by $|F_x(u)| \le C_0/x$) yields
  $$
  \Bigl|\gamma^2 \mathcal{I}_\gamma(\gamma x) - \frac{1}{(1 + x^2)^{3/2}}\Bigr| \le \frac{C_0}{x^3}\int_0^\infty |f_\gamma'(u) - f_\infty'(u)|\,du = \frac{o_{\gamma\to\infty}(1)}{x^3}
  $$
  uniformly in $x > 0$, by dominated convergence since $|f_\gamma'(u)| \le (2 + u)e^{-u/2}$ for $\gamma \ge 6$. Setting $x = r_{p,q}/t$ and summing over $(p,q) \ne (0,0)$ gives
  $$
  \frac{R_\gamma(\gamma/t) - W_\gamma(\gamma/t)}{W_\gamma(\gamma/t)} = \frac{(\gamma + 1)(\gamma + 2)}{\gamma^2}\,t^3\biggl[\frac{1}{(2W)^3}\mathcal{F}\!\Bigl(r, \frac{t}{2W}\Bigr) + o_{\gamma\to\infty}(1)\biggr]
  $$
  uniformly in $t > 0$. Since $\mathcal{F}(r, 0) = \mathcal{E}(r) < 0$ (as $r > r_*$) and $\mathcal{F}(r, s) < 0$ for all $s > 0$ by the heat-trace bound above, continuity gives $\max_{t \in [0, 1]} \mathcal{F}(r, t/(2W)) < 0$, so $R_\gamma(\gamma/t) < W_\gamma(\gamma/t)$ for all $t \in (0, 1]$ once $\gamma$ is sufficiently large. For $t \ge 1$, the bound $(1 - \lambda_j/k)_+^\gamma \le e^{-\gamma \lambda_j/k} = e^{-t\lambda_j}$ yields $\frac{R_\gamma(\gamma/t)}{W_\gamma(\gamma/t)} \le \frac{(\gamma + 1)(\gamma + 2)}{\gamma^2}\frac{2\pi t^2}{LW}\mathrm{Tr}_+(e^{-t|D_0|})$. Since $\frac{2\pi t^2}{LW}\mathrm{Tr}_+(e^{-t|D_0|}) < 1$ for all $t > 0$ and decays exponentially as $t \to \infty$ (because $\lambda_1 = \frac{\pi}{2W} > 0$), its supremum over $t \ge 1$ is strictly less than $1$, so $R_\gamma(\gamma/t) < W_\gamma(\gamma/t)$ for all $t \ge 1$ once $\gamma$ is sufficiently large. Thus there exists $\gamma_0 < \infty$ such that $R_{\gamma_0}(k) < W_{\gamma_0}(k)$ for every $k > 0$, proving $\gamma_*(C_{L,W}) \le \gamma_0 < \infty$. $\square$

*Proof of Theorem \ref{thm.cyl}(d).* Fix $m > 0$ and $L, W > 0$. By (19), each transverse wavenumber is $\kappa_j(m) = \kappa_j(0) + \delta_j$, where $\delta_j = \frac{1}{W}\arctan(\frac{m}{\kappa_j(m)}) \in (0, \frac{\pi}{2W})$. For $\kappa_j(0) \ge 1$, $\delta_j = \frac{m}{W \kappa_j(0)} + O_m(\kappa_j(0)^{-3})$. Let $p_n = \frac{2\pi n}{L}$, $r_{n,j} = \sqrt{p_n^2 + \kappa_j(0)^2}$, and $r_{n,j}(m) = \sqrt{p_n^2 + \kappa_j(m)^2}$. By the mean value theorem, whenever $r_{n,j}(m) < k$,
$$
\begin{aligned}
r_{n,j}(m) - r_{n,j} &= \frac{\kappa_j(0)}{r_{n,j}} \cdot \frac{m}{W \kappa_j(0)} + O_m\!\Bigl(\frac{1}{r_{n,j}\kappa_j(0)^2} + \frac{1}{r_{n,j}^3}\Bigr) \\
&= \frac{m}{W r_{n,j}} + O_m\!\Bigl(\frac{1}{r_{n,j}\kappa_j(0)^2} + \frac{1}{r_{n,j}^3}\Bigr).
\end{aligned}
\tag{28}
$$
Notice that the factor $\kappa_j(0)$ cancels identically in the leading term! Summing (28) over all $(n, j) \in \mathbb{Z} \times \mathbb{Z}_{\ge 0}$ with $r_{n,j} < k$ (the boundary shell $r_{n,j} < k \le r_{n,j}(m)$ has width $O_m(1/k)$, containing at most $O_{m,L,W}(1 + k)$ lattice points each contributing $O_m(1/k)$ to $R_1$, hence total error $O_{m,L,W}(1)$):

- The main shift is $-\frac{m}{W} \sum_{r_{n,j} < k} \frac{1}{r_{n,j}}$. Comparing with the upper half-disk integral in $(p_x, \kappa)$ (cell area $\frac{2\pi^2}{LW}$) gives
  $$
  -\frac{m}{W} \cdot \frac{LW}{2\pi^2} \int_0^k \int_0^\pi \frac{1}{r}\,r\,d\theta\,dr + O_{m, L, W}(k^{1/2}) = -\frac{m L}{2\pi} k + O_{m, L, W}(k^{1/2}).
  $$
- The remainder $\sum_{r_{n,j} < k} \bigl(\frac{1}{r_{n,j}\kappa_j(0)^2} + \frac{1}{r_{n,j}^3}\bigr)$ is $O_{m, L, W}(\log k)$ (since $\sum_{j \ge 0} \kappa_j(0)^{-2} < \infty$ and $\sum_{|n| < kL/(2\pi)} (1 + |n|)^{-1} = O(\log k)$).

Combining with (23) at $\gamma = 1$ (which gives $R_1(k; C_{L,W}, 0) - W_1(k) = O(k^{1/2})$) yields $R_1^{\mathrm{mom}}(k; C_{L,W}, m) = \frac{LW}{12\pi}k^3 - \frac{m L}{2\pi}k + O_{m, L, W}(k^{1/2}\log k)$, and integration by parts as in Section \ref{sec.disk.weyl} transfers the negative linear drift to $R_1^{\mathrm{en}}(\Lambda; C_{L,W}, m) - W_1^{\mathrm{en}}(\Lambda; m) = -\frac{m L}{2\pi}\Lambda + O_{m, L, W}(\Lambda^{1/2}\log\Lambda)$. $\square$

# Smooth bounded planar annuli: analytic and certified breakdown {#sec.ann}

Consider now the concentric planar annulus $A_\rho = \{x \in \mathbb{R}^2 : \rho < |x| < 1\} \subset \mathbb{R}^2$ ($0 < \rho < 1$) with $m = 0$. In polar coordinates, writing $\psi(r, \theta) = r^{-1/2}(U(r)e^{in\theta},\, i V(r)e^{i(n+1)\theta})^T$ and $\kappa = n + \frac{1}{2} \in \mathbb{Z} + \frac{1}{2}$, the operator $D_0$ decomposes orthogonally over $\kappa \in \mathbb{Z} + \frac{1}{2}$ into the self-adjoint radial operators on $L^2([\rho, 1], dr; \mathbb{C}^2)$ given by
$$
H_\kappa \begin{pmatrix} U \\ V \end{pmatrix} = \begin{pmatrix} V' + \frac{\kappa}{r}V \\ -U' + \frac{\kappa}{r}U \end{pmatrix}
\tag{29}
$$
on the self-adjoint domain $\mathrm{Dom}(H_\kappa) = \{(U, V) \in H^1([\rho, 1]; \mathbb{C}^2) : V(\rho) = -U(\rho),\ V(1) = U(1)\}$.

## Analytic thin-annulus breakdown {#sec.ann.thin}

*Proof of Theorem \ref{thm.ann}(a).* For every $(U, V) \in \mathrm{Dom}(H_\kappa)$, expanding $\|H_\kappa(U, V)\|_{L^2(\rho, 1)}^2$ and integrating the cross term by parts gives
$$
\|H_\kappa(U, V)\|^2 = \int_\rho^1 \Bigl(|U'|^2 + |V'|^2 + \frac{\kappa^2}{r^2}(|U|^2 + |V|^2)\Bigr)\,dr
+ \Bigl[\frac{\kappa}{r}(|V|^2 - |U|^2)\Bigr]_\rho^1 + \int_\rho^1 \frac{\kappa}{r^2}(|V|^2 - |U|^2)\,dr.
$$
Because $|V| = |U|$ at both $r = \rho$ and $r = 1$, the boundary term vanishes identically, leaving
$$
\|H_\kappa(U, V)\|^2 = \int_\rho^1 \Bigl(|U'|^2 + |V'|^2 + \frac{\kappa^2 - \kappa}{r^2}|U|^2 + \frac{\kappa^2 + \kappa}{r^2}|V|^2\Bigr)\,dr.
\tag{30}
$$
For every $\kappa = \ell + \frac{1}{2} > 0$ ($\ell \ge 0$) and every $r \in [\rho, 1]$, the Lean-verified inequality `annulus_centrifugal_upper` gives $\frac{\kappa^2 \pm \kappa}{r^2} \le \frac{(\ell + 1)^2}{\rho^2}$. Charge conjugation $C\psi = \sigma_1\bar\psi$ maps eigenspinors of $H_\kappa$ with eigenvalue $-E < 0$ bijectively onto eigenspinors of $H_{-\kappa}$ with eigenvalue $+E > 0$, so the eigenvalues of $H_\kappa^2$ (with multiplicity) are $\{k_{\kappa, j}^2 : j \ge 0\} \cup \{k_{-\kappa, j}^2 : j \ge 0\}$, precisely the squared positive eigenvalues of the paired block $H_\kappa \oplus H_{-\kappa}$. Compare $H_\kappa^2$ with the flat constant-coefficient operator $H_{\mathrm{flat}}(p)^2$ for $H_{\mathrm{flat}}(p) = \bigl(\begin{smallmatrix} 0 & \partial_r + p \\ -\partial_r + p & 0 \end{smallmatrix}\bigr)$ on the identical domain $\mathrm{Dom}(H_\kappa)$, whose quadratic form is $\int_\rho^1 (|U'|^2 + |V'|^2 + p^2(|U|^2 + |V|^2))\,dr$ and whose squared eigenvalues are $p^2 + ((j + \frac{1}{2})\pi/(1-\rho))^2$ ($j \ge 0$), each with multiplicity $2$. Applying the min-max principle to $H_\kappa^2 \le H_{\mathrm{flat}}(p)^2$ with $p = (\ell + 1)/\rho$ shows that the $(2j+1)$-st and $(2j+2)$-nd positive eigenvalues $\tilde{k}_{\ell, j}^{(1)}(A_\rho) \le \tilde{k}_{\ell, j}^{(2)}(A_\rho)$ of the paired block $H_{\ell+1/2} \oplus H_{-(\ell+1/2)}$ both obey
$$
\bigl(\tilde{k}_{\ell, j}^{(i)}(A_\rho)\bigr)^2 \le \frac{(\ell + 1)^2}{\rho^2} + \Bigl(\frac{(j + \frac{1}{2})\pi}{1 - \rho}\Bigr)^2 \qquad (i \in \{1, 2\},\ \forall \ell, j \in \mathbb{Z}_{\ge 0}).
\tag{31}
$$
Now set $W = 1 - \rho$, take $k = \pi/W$, and retain only the lowest radial band $j = 0$ across all paired channels $m = \ell + 1 \ge 1$ (two positive eigenvalues $\tilde{k}_{\ell, 0}^{(1)}, \tilde{k}_{\ell, 0}^{(2)}$ per $m$). We have $k^2 - (\frac{\pi}{2W})^2 = \frac{3\pi^2}{4W^2}$, so both $\bigl(\tilde{k}_{\ell, 0}^{(1)}\bigr)^2$ and $\bigl(\tilde{k}_{\ell, 0}^{(2)}\bigr)^2$ lie below $k^2$ whenever $m \le M := \lfloor X \rfloor$ with $X = \frac{\sqrt{3}\pi\rho}{2W}$. For the quadratic Riesz mean, since $t \mapsto \frac{3\pi^2}{4W^2} - \frac{t^2}{\rho^2}$ is positive and decreasing on $[0, X]$, comparing the sum with the integral over $[1, X]$ gives
$$
R_1^{\mathrm{sq}}\!\Bigl(\frac{\pi^2}{W^2}; A_\rho\Bigr) \ge 2\sum_{m=1}^M \Bigl(\frac{3\pi^2}{4W^2} - \frac{m^2}{\rho^2}\Bigr)
\ge 2\int_1^X \Bigl(\frac{3\pi^2}{4W^2} - \frac{t^2}{\rho^2}\Bigr)\,dt
> \frac{\sqrt{3}\pi^3}{2}\frac{\rho}{W^3} - \frac{3\pi^2}{2W^2}.
$$
Comparing with $W_1^{\mathrm{sq}}(\pi^2/W^2; A_\rho) = \frac{1-\rho^2}{8}\frac{\pi^4}{W^4} = \frac{(1+\rho)\pi^4}{8W^3}$ and dividing by $\pi^3/W^3$, we see that $R_1^{\mathrm{sq}} > W_1^{\mathrm{sq}}$ whenever
$$
\frac{\sqrt{3}}{2}\rho - \frac{3}{2\pi}(1 - \rho) > \frac{\pi}{8}(1 + \rho) \iff \rho > \rho_{\mathrm{sq}} = \frac{\frac{\pi}{8} + \frac{3}{2\pi}}{\frac{\sqrt{3}}{2} + \frac{3}{2\pi} - \frac{\pi}{8}} \approx 0.9152,
$$
and letting $\rho \to 1^-$ gives $\liminf_{\rho \to 1^-} R_1^{\mathrm{sq}}/W_1^{\mathrm{sq}} \ge \frac{\sqrt{3}/2}{\pi/4} = \frac{2\sqrt{3}}{\pi} \approx 1.10266 > 1$ (proved $> 1$ in Lean 4 as `thin_annulus_single_band_exceeds_one`).

For the linear Riesz mean $R_1(\pi/W; A_\rho)$, the function $f(t) = \frac{\pi}{W} - \sqrt{(t/\rho)^2 + (\frac{\pi}{2W})^2}$ is positive and decreasing on $[0, X]$ with $f(0) = \frac{\pi}{2W}$. Thus
$$
R_1\!\Bigl(\frac{\pi}{W}; A_\rho\Bigr) \ge 2\sum_{m=1}^M f(m) \ge 2\int_0^X f(t)\,dt - 2 f(0)
= \frac{\pi^2\rho}{W^2}\Bigl(\frac{\sqrt{3}}{2} - \frac{1}{4}\log(2 + \sqrt{3})\Bigr) - \frac{\pi}{W}.
$$
Comparing with $W_1(\pi/W; A_\rho) = \frac{(1+\rho)\pi^3}{12W^2}$ and dividing by $\pi^2/W^2$ yields $R_1 > W_1$ for every $\rho > \rho_1 \approx 0.9778$, with limiting ratio $\frac{3(2\sqrt{3} - \log(2+\sqrt{3}))}{2\pi} \approx 1.02519 > 1$. $\square$

## Certified violations across thick, medium, and near-disk annuli {#sec.ann.cert}

To prove Theorem \ref{thm.ann}(b) across $\rho \in \{0.10, 0.30, 0.50, 0.70, 0.85\}$, we rewrite the eigenvalue equation $H_\kappa(U, V) = k(U, V)$ in the radial Prüfer angle $\theta(r) = \arg(U(r) + i V(r))$ and logarithmic variable $u = \log r \in [\log\rho, 0]$:
$$
\frac{d\theta}{du} = F(u, \theta) := k e^u - \kappa \sin 2\theta, \qquad \theta(\log\rho) = -\frac{\pi}{4}.
\tag{32}
$$
At $u = 0$ ($r = 1$), the outer boundary condition $V(1) = U(1)$ holds precisely when $\theta(0; k) \in \frac{\pi}{4} + \pi\mathbb{Z}$. Moreover, differentiating $H_\kappa(U, V) = k(U, V)$ with respect to $k$ gives the Sturm-Hamiltonian identity
$$
\frac{\partial \theta_\kappa(0; k)}{\partial k} = \frac{1}{U(1)^2 + V(1)^2}\int_\rho^1 \bigl(U(r)^2 + V(r)^2\bigr)\,dr > 0.
\tag{33}
$$
At $k = 0$, $U(r) = r^\kappa$ and $V(r) = -\rho^{2\kappa} r^{-\kappa}$, so $V(1)/U(1) = -\rho^{2\kappa} < 0$ and $\theta_\kappa(0; 0) \in (-\frac{\pi}{2}, 0)$. Hence the positive eigenvalues of channel $\kappa$ are the unique roots $k_{\kappa, j}$ of $\theta_\kappa(0; k) = \frac{\pi}{4} + j\pi$ ($j \ge 0$), and any certified lower bound $\underline{\theta}_\kappa(0; \bar{k}) > \frac{\pi}{4} + j\pi$ proves rigorously that $k_{\kappa, j} < \bar{k}$.

*Proof of Theorem \ref{thm.ann}(b).* For any step $[u_n, u_{n+1}]$ of length $h > 0$, differentiating (32) twice along a solution gives $F^{(1)}(u, \theta) = k e^u - 2\kappa k e^u \cos 2\theta + \kappa^2\sin 4\theta$ and
$$
F^{(2)}(u, \theta) = k e^u(1 - 2\kappa\cos 2\theta) + (k e^u - \kappa\sin 2\theta)(4\kappa k e^u\sin 2\theta + 4\kappa^2\cos 4\theta).
$$
With $E_n = k e^{u_{n+1}}$ and $K = |\kappa|$, the triangle inequality yields the global bound $|F^{(2)}(u, \theta)| \le M_2(E_n, K) := E_n(1 + 2K) + 4K(E_n + K)^2$ valid for every $\theta \in \mathbb{R}$ and $u \in [u_n, u_{n+1}]$. By uniqueness for the scalar ODE (32), if $\underline{\theta}_n \le \theta(u_n)$ and $\tilde\theta$ solves (32) with $\tilde\theta(u_n) = \underline{\theta}_n$, then $\tilde\theta(u_{n+1}) \le \theta(u_{n+1})$, and Taylor's theorem at the single point $(u_n, \underline{\theta}_n)$ gives
$$
\theta(u_{n+1}) \ge \tilde\theta(u_{n+1}) \ge \underline{\theta}_n + h F(u_n, \underline{\theta}_n) + \frac{h^2}{2} F^{(1)}(u_n, \underline{\theta}_n) - \frac{h^3}{6} M_2(E_n, K) =: \underline{\theta}_{n+1}.
$$
Iterating this single-point sub-solution step in outward-rounded zero-libm interval arithmetic incurs zero wrapping effect. Since omitting any uncertified eigenvalue only decreases $R_1(k; A_\rho)$ and $R_1^{\mathrm{sq}}(k^2; A_\rho)$, summing $(k - \bar{k}_{\kappa, j})$ and $(k^2 - \bar{k}_{\kappa, j}^2)$ over certified upper bounds $\bar{k}_{\kappa, j} < k$ on distinct $(\kappa, j)$ pairs yields certified lower bounds on $R_1(k; A_\rho)$ and $R_1^{\mathrm{sq}}(k^2; A_\rho)$. Part 3 of `cert_graphene_mitbag.c` executes this certification for all five annuli in Table \ref{tab.ann}, proving Theorem \ref{thm.ann}(b). $\square$

| Inner radius $\rho$ | Cutoff $k$ | Certified roots | Certified $R_1 - W_1$ | Certified $R_1/W_1$ | Certified $R_1^{\mathrm{sq}} - W_1^{\mathrm{sq}}$ |
|---|---|---|---|---|---|
| $0.85$ | $24.00$ | $40$ | $\ge +10.344846$ | $\ge 1.032360$ | $\ge +905.6789$ |
| $0.70$ | $11.90$ | $18$ | $\ge +2.283358$ | $\ge 1.031881$ | $\ge +101.9884$ |
| $0.50$ | $20.15$ | $76$ | $\ge +1.245827$ | $\ge 1.002436$ | $\ge +78.7873$ |
| $0.30$ | $4.35$ | $5$ | $\ge +0.078971$ | $\ge 1.012651$ | $\ge +3.8816$ |
| $0.10$ | $10.85$ | $30$ | $\ge +0.019906$ | $\ge 1.000188$ | $\ge +5.7230$ |

: Certified violations of both order-1 linear and quadratic Berezin-Li-Yau inequalities on smooth bounded planar annuli $A_\rho \subset \mathbb{R}^2$ from Part 3 of `cert_graphene_mitbag.c`.\label{tab.ann}

These five certified domains span from a thin ring ($\rho = 0.85$, exceeding Weyl by more than $3.2\%$) down to a punctured disk whose hole removes just $1\%$ of the area ($\rho = 0.10$), where $30$ certified eigenvalues already surpass both $W_1$ and $W_1^{\mathrm{sq}}$.

# Verification, certificates, and formalization {#sec.cert}

All computer-assisted steps are verified by three independent layers distributed in `code/` and `lean/`:

1. **Strict zero-libm C99 interval certificate (`code/cert_graphene_mitbag.c`).** Written in pure ISO C99 with zero `#include <math.h>`, zero `-lm`, and hand-enclosed elementary functions (`iv_sqrt`, `iv_atan01`, `iv_acos01`, `iv_log`, `iv_exp`, `iv_sincos` using degree-19/18 Taylor polynomials with rigorous remainder $< 2 \times 10^{-20} \ll 2^{-53}$) using IEEE binary64 operations widened outward at every intermediate step by $2^{-52}|x| + 10^{-300}$, with exact rational enclosures of all decimal inputs and quadrature widths/midpoints. Compiled with `gcc` under `-std=c99`, `-fno-fast-math`, `-ffp-contract=off`, `-frounding-math`, `-mno-fma`, `-fno-builtin`, and `-Wall -Wextra -Werror` at both `-O2` and `-O0`, both binaries are audited with `objdump` and `ldd` to confirm $0$ FMA instructions, $0$ hardware square roots, $0$ x87 instructions, and $0$ `libm` linkage, and produce byte-identical outputs (`diff` exit $0$).
2. **Independent 40-digit `mpmath` cross-check (`code/crosscheck.py`).** Independently recomputes the massive disk eigenvalues, monotonicity, Legendre bounds, and exact phase-shift integral (to $< 10^{-30}$); computes $r_* = 0.85251859571012939738\ldots$ and $\alpha_* = 1.7050371914202587948\ldots$ via direct Chowla-Selberg $K_1$ summation (independent of the C99 Jacobi-theta quadrature); and recomputes all five planar annulus violations via the exact Bessel-Wronskian secular determinant (independent of the C99 radial Prüfer ODE stepper).
3. **Standalone Lean 4 formalization (`lean/GrapheneDirac/Core.lean`).** Formalizes $11$ algebraic, convexity, trigonometric, and comparison theorems over any ordered field in pure Lean 4.36.0 (zero Mathlib, zero `sorry`, zero `native_decide`), verified by `lake build`, `lake env leanchecker GrapheneDirac` (exit $0$), and live `#print axioms` output depending only on `[propext, Classical.choice, Quot.sound]`. These cover the algebraic, convexity, and rational comparison steps, not the spectral or analytic theorems themselves.

All three verification layers reproduce cleanly from `code/run_all.sh` and are verified against their recorded SHA-256 digests in `code/SHA256SUMS`.

# Concluding remarks {#sec.concl}

For the two-dimensional infinite-mass Dirac operator, the validity of Berezin-type Riesz-mean inequalities is governed jointly by topology and mass. On the simply connected disk ($\chi = 1$), both the quadratic bound $R_1^{\mathrm{sq}}(\mu; m) < \mu^2/8$ and the relativistic energy bounds $R_\gamma^{\mathrm{en}}(\Lambda; m) < W_\gamma^{\mathrm{en}}(\Lambda; m)$ hold universally for every mass $m \ge 0$ and every $\gamma \ge 1$, backed by the negative drift $-(\frac{1}{12} + \frac{m}{2})k$, even though the counting function violates Pólya's inequality in both directions at every finite mass. Once the Euler characteristic drops to zero at $m = 0$, the negative curvature drift vanishes and the half-integer transverse confinement quantization doubles the single-band density of states relative to the Dirichlet Laplacian, breaking order-1 Berezin-Li-Yau inequalities across flat cylinders (with a sharp Epstein-zeta dichotomy at $\alpha_* \approx 1.7050$) and on concentric planar annuli at the five certified radii $\rho \in \{0.10, 0.30, 0.50, 0.70, 0.85\}$ and in the thin-annulus regime $\rho \to 1^-$ (limiting quadratic ratio $2\sqrt{3}/\pi \approx 1.1027$).

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/graphene-2d-mit-bag-dirac (DOI: 10.5281/zenodo.25641765).

All verification programs and outputs are archived in `code/` and `lean/` alongside this manuscript: `code/cert_graphene_mitbag.c` (strict zero-libm C99 interval certificate), `code/crosscheck.py` (40-digit `mpmath` cross-check), `code/run_all.sh` (end-to-end reproduction script verifying `-O0 == -O2` byte-identity and assembly cleanliness), `code/SHA256SUMS` (digests of all certificate outputs), `figures/make_figures.py` (figure generator), and `lean/GrapheneDirac/Core.lean` (standalone Lean 4.36.0 formalization).

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

[ABLO21] P. R. S. Antunes, R. D. Benguria, V. Lotoreichik and T. Ourmières-Bonafos, *A variational formulation for Dirac operators in bounded domains. Applications to spectral geometric inequalities*, Comm. Math. Phys. 386 (2021), no. 2, 781-818. https://doi.org/10.1007/s00220-021-03959-6

[AL78] M. Aizenman and E. H. Lieb, *On semi-classical bounds for eigenvalues of Schrödinger operators*, Phys. Lett. A 66 (1978), no. 6, 427-429. https://doi.org/10.1016/0375-9601(78)90385-7

[ALMR19] N. Arrizabalaga, L. Le Treust, A. Mas and N. Raymond, *The MIT bag model as an infinite mass limit*, J. Éc. polytech. Math. 6 (2019), 329-365. https://doi.org/10.5802/jep.95

[ALR17] N. Arrizabalaga, L. Le Treust and N. Raymond, *On the MIT bag model in the non-relativistic limit*, Comm. Math. Phys. 354 (2017), no. 2, 641-669. https://doi.org/10.1007/s00220-017-2916-8

[AQ26] H. Ammari and J. Qiu, *On the Dirac Faber-Krahn conjecture*, preprint (2026). https://arxiv.org/abs/2610.08665

[Ber72] F. A. Berezin, *Covariant and contravariant symbols of operators*, Izv. Akad. Nauk SSSR Ser. Mat. 36 (1972), 1134-1167; English translation in Math. USSR Izv. 6 (1972), 1117-1151. https://doi.org/10.1070/IM1972v006n05ABEH001913

[BFSV17] R. D. Benguria, S. Fournais, E. Stockmeyer and H. Van Den Bosch, *Spectral gaps of Dirac operators describing graphene quantum dots*, Math. Phys. Anal. Geom. 20 (2017), no. 2, article 11. https://doi.org/10.1007/s11040-017-9242-4

[BM87] M. V. Berry and R. J. Mondragon, *Neutrino billiards: time-reversal symmetry-breaking without magnetic fields*, Proc. R. Soc. Lond. A 412 (1987), no. 1842, 53-74. https://doi.org/10.1098/rspa.1987.0080

[CJJTW74] A. Chodos, R. L. Jaffe, K. Johnson, C. B. Thorn and V. F. Weisskopf, *New extended model of hadrons*, Phys. Rev. D 9 (1974), no. 12, 3471-3495. https://doi.org/10.1103/PhysRevD.9.3471

[DMS26a] J. Duran, A. Mas and T. Sanz-Perela, *A connection between quantum dot Dirac operators and $\bar{\partial}$-Robin Laplacians in the context of shape optimization problems*, J. Funct. Anal. 290 (2026), no. 10, article 111398. https://doi.org/10.1016/j.jfa.2026.111398

[DMS26b] J. Duran, A. Mas and T. Sanz-Perela, *A Payne-Weinberger inequality for quantum dot Dirac operators*, preprint (2026). https://arxiv.org/abs/2609.02325

[FLPS23] N. Filonov, M. Levitin, I. Polterovich and D. A. Sher, *Pólya's conjecture for Euclidean balls*, Invent. Math. 234 (2023), no. 1, 129-169. https://doi.org/10.1007/s00222-023-01198-1

[LO19] V. Lotoreichik and T. Ourmières-Bonafos, *A sharp upper bound on the spectral gap for graphene quantum dots*, Math. Phys. Anal. Geom. 22 (2019), no. 2, article 13. https://doi.org/10.1007/s11040-019-9310-z

[LY83] P. Li and S. T. Yau, *On the Schrödinger equation and the eigenvalue problem*, Comm. Math. Phys. 88 (1983), no. 3, 309-318. https://doi.org/10.1007/BF01213210

[Per26] M. Perreault, *Riesz means and counting functions of the massless MIT bag Dirac operator on the disk and the ball*, preprint (2026). https://doi.org/10.5281/zenodo.25571375
