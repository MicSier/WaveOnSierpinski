## Mathematical Background

### Calculus on Fractals

On smooth domains (like the real line or a surface), calculus is defined using limits of differences over smaller and smaller distances. Fractals unlike manifolds lack coordinate charts and differential structure, so classical calculus breaks down.

In such a limited case we can still define quadratic form and use it to define a “graph Laplacian” as an analogue of the Laplace operator. This operator encodes how functions diffuse or vibrate over the fractal.

## Relation Between the Laplacian and Energy Quadratic Form

The Laplacian matrix $L$ encodes how function values vary between neighboring nodes on the fractal graph. It is closely related to the **energy quadratic form** defined on functions over the fractal.

For a function $u$ defined on the nodes, the energy quadratic form is:

$
\mathcal{E}(u) = \frac{1}{2} \sum_{i<j} A_{ij} (u_i - u_j)^2
$

where $A_{ij}$ is the adjacency matrix (1 if nodes $i$ and $j$ are connected, 0 otherwise).

This can be rewritten using the Laplacian matrix as:

$
\mathcal{E}(u) = \frac{1}{2} u^\top L u
$

Intuitively:

- $\mathcal{E}(u)$ measures the **“roughness”** or **“tension”** of $u$ over the fractal.
- Smaller energy means $u$ varies little between connected nodes (smoother function).
- Larger energy means bigger differences between neighbors (more oscillatory).

This quadratic form serves as the **potential energy** in the wave equation.

---

### Physical Interpretation

- The kinetic energy is given by $\frac{1}{2} \|\dot{u}\|^2$, representing motion.
- The potential energy $\frac{1}{2} u^\top L u$ represents stored energy due to the "elastic tension" of the function $u$ across the fractal.
- The total energy $E(t)$ combines both and is conserved in the ideal wave propagation.

This connection between the graph Laplacian and the energy quadratic form allows the Laplacian to act as the fractal analogue of the classical Laplace operator governing waves and diffusion.


---

## How We Build the Laplacian

To simulate waves on the Sierpinski gasket, we construct a graph approximation:

- Each node = one point on the fractal
- Edges connect neighboring points

Given an adjacency matrix $ A $ for the graph:

$
A_{ij} =
\begin{cases}
1 & \text{if nodes } i,j \text{ are connected}\\
0 & \text{otherwise}
\end{cases}
$

We define the **graph Laplacian**:

$
L = D - A
$

where $ D $ is the degree matrix:

$
D_{ii} = \text{number of neighbors of node } i
$

---

### Renormalization

Because the Sierpinski gasket shrinks distances at each level of its construction, the Laplacian also rescales. A key constant is the **renormalization factor**:

$
r = \frac{3}{5}
$

If we build the gasket to level $ \ell $, we multiply the Laplacian by:

$
\frac{1}{r^\ell}
$

This ensures the Laplacian approximates the continuum operator as the mesh becomes finer.

(This rescales the *energy*. The time direction also needs a *measure* — a mass for each node — otherwise the frequencies still drift with $\ell$; see [The d'Alembertian](#the-dalembertian) below.)

---

## The Wave Equation on a Fractal

We solve the wave equation:

$
\frac{\partial^2 u}{\partial t^2} = - L u
$

where:
- $ u $ = vector of values at each node
- $ L $ = Laplacian matrix of the fractal graph

This models how vibrations or waves propagate over the fractal.

---

## Spectral Solution

We diagonalize $ L $:

$
L \, \phi_k = \lambda_k \, \phi_k
$

Each eigenvector $ \phi_k $ describes a **mode** of vibration with frequency $ \sqrt{\lambda_k} $.

Given initial displacement $ f $ and velocity $ v $, we expand them:

$
f_k = \langle f, \phi_k \rangle
\quad
v_k = \langle v, \phi_k \rangle
$

Then the solution is:

$
u(t) = \sum_k
\left[
f_k \cos(\sqrt{\lambda_k}\, t)
+
\frac{v_k}{\sqrt{\lambda_k}} \sin(\sqrt{\lambda_k}\, t)
\right]
\phi_k
$

If $ \lambda_k = 0 $, the term becomes:

$
u_k(t) = f_k + v_k \cdot t
$

---

## Initial Conditions: Gaussian Bumps

Instead of exciting just one vertex, we use smooth **Gaussian bumps**:

$
f(x) =
A \cdot \exp
\left(
- \frac{\| x - x_{\text{source}} \|^2}{2\sigma^2}
\right)
$

Similarly for $v(x)$. This excites multiple eigenmodes, making waves visible.

---

## Energy

The total energy is:



$
E(t) =
\frac{1}{2} \left\| \dot{u}(t) \right\|^2
+
\frac{1}{2} \, u(t)^\top L \, u(t)
$


- Kinetic energy = $\frac{1}{2} | \dot{u} |^2$
- Potential energy = $\frac{1}{2} u^\top L u$

Energy should remain nearly constant over time (numerical errors may introduce tiny drifts).

---

## The d'Alembertian

### From the energy form to the action

$L$ is the operator of the energy form, $\mathcal{E}(u) = \frac{1}{2} u^\top L u$. The d'Alembertian is the operator of the **action** on time × gasket, built the same way:

$$
S[u] = \int dt \left[ \frac{1}{2}\, \dot{u}^\top M \dot{u} - \frac{1}{2}\, u^\top L u \right]
$$

where $M = \mathrm{diag}(m_i)$ holds the node masses of the kinetic energy (the sections above use $M = I$). Varying $S$ gives $M\ddot{u} + L u = 0$, that is

$$
\Box u = 0, \qquad \Box = \partial_t^2 + M^{-1} L .
$$

So the wave equation above already is $\Box u = 0$. The only new ingredient is $M$.

If time is discretised too, with step $\tau$ and $L_T$ the Laplacian of the path graph of time slices ($\partial_t^2 \approx -L_T/\tau^2$), the two space-time operators on the product graph (time × gasket) are

$$
\text{Euclidean: } \frac{1}{\tau^2} L_T \otimes I + I \otimes M^{-1} L,
\qquad
\text{Lorentzian: } \Box \approx -\frac{1}{\tau^2} L_T \otimes I + I \otimes M^{-1} L .
$$

The Lorentzian signature is just a negative weight on the time edges.

### Why Poincaré's invariance does not carry over

On $\mathbb{R}^{1+n}$, $\Box$ is invariant because boosts $x' = \gamma(x - vt)$ mix time with *space translations*. The gasket has no translations (its only isometries are the 6 symmetries of the triangle), so there is nothing to boost with.

Scaling breaks it as well. Halving lengths multiplies the measure-normalised Laplacian by 5, not 4, so $\partial_t^2 \sim M^{-1}L$ forces $t \sim (\text{length})^{d_w/2}$ with $d_w = \log 5/\log 2 \approx 2.32$. That is anisotropic scaling with exponent $z = d_w/2 \approx 1.16$ instead of the relativistic $z = 1$, and waves have no fixed speed: on the gasket with its standard measure the wave equation has **infinite propagation speed** [1].

So on a fractal, relativity cannot be a symmetry of $\Box$. What can survive is the **causal structure**: light cones.

### The measure decides causality: choosing $M$

Every level-$\ell$ cell $C$ carries a measure $\mu(C)$, and each node gets a third of the measure of every cell it belongs to:

$$
m_i = \frac{1}{3} \sum_{C \ni i} \mu(C).
$$

- **Uniform (self-similar) measure**, $\mu(C) = 3^{-\ell}$. This is also what `main.py` is missing: with $M = I$ the first nonzero eigenvalue of the renormalised $L$ shrinks about 3× per level (0.62, 0.22, 0.074, 0.025 for $\ell = 3,\dots,6$), so the unit of time changes with the level. With uniform masses it converges (27.08, 27.11, 27.11, 27.11 for $\ell = 4,\dots,7$).
- **Kusuoka (energy) measure.** Take the harmonic functions $h_1, h_2$ with corner values $(1,-1,0)/\sqrt{6}$ and $(1,1,-2)/\sqrt{18}$, so that $h_j^\top L h_k = \delta_{jk}$, and let $\nu(C)$ be the part of $h_1^\top L h_1 + h_2^\top L h_2$ coming from the three edges of $C$. The map $\Phi = (h_1, h_2)$ draws the gasket in the plane as the *harmonic gasket*, and $d_H$ is the shortest-path distance in that picture (edge length $|\Phi(p) - \Phi(q)|$).

Kigami showed that with $\nu$ the heat kernel has **Gaussian** bounds in $d_H$, as on a Riemannian manifold (walk dimension 2), despite the fractal [2, 6]. Gaussian (Davies–Gaffney) bounds are equivalent to finite propagation speed for the wave equation [3]; see [5] for this heat-kernel route to wave speed on fractals. The prediction is therefore: **with Kusuoka masses waves have light cones, of speed 1 in $d_H$ for this normalisation of $h_1, h_2$; with uniform masses they have none.**

### Experiment: `lightcone.py`

Solve $M\ddot{u} + L u = 0$ with $u(0) = 0$ and $\dot{u}(0) = v$, a tent function supported in the level-2 corner cell (the same continuum function at every level $\ell$), through the generalised eigenproblem $L\phi_k = \lambda_k M \phi_k$ (in the script the renormalised $L$ is called `K`). For each node record the arrival time $T_\varepsilon$, the first $t$ with $|u(t)| \ge \varepsilon \max|u|$, and compare it with $d_H$ to the source cell.

- Finite speed $c$: $T_\varepsilon \to d_H / c$ as $\varepsilon \to 0$. The curves for different $\varepsilon$ collapse onto one line.
- Infinite speed: $T_\varepsilon \to 0$ as $\varepsilon \to 0$. The curves keep fanning out.

![Light-cone experiment](lightcone.png)

Apparent speed, the median of $d_H / T_\varepsilon$ over nodes with $d_H > 0.3 \max d_H$ (figure and table from `python lightcone.py 8`; the default run stops at level 7):

| masses | $\ell$ | $\varepsilon = 10^{-2}$ | $10^{-4}$ | $10^{-6}$ | $10^{-8}$ |
|---|---|---|---|---|---|
| uniform | 4 | 1.213 | 1.675 | 2.179 | 2.808 |
| uniform | 5 | 1.192 | 1.545 | 1.889 | 2.201 |
| uniform | 6 | 1.188 | 1.516 | 1.749 | 1.937 |
| uniform | 7 | 1.194 | 1.509 | 1.703 | 1.855 |
| uniform | 8 | 1.193 | 1.507 | 1.694 | 1.830 |
| Kusuoka | 4 | 0.881 | 1.211 | 1.536 | 1.927 |
| Kusuoka | 5 | 0.861 | 1.100 | 1.285 | 1.481 |
| Kusuoka | 6 | 0.856 | 1.037 | 1.154 | 1.259 |
| Kusuoka | 7 | 0.855 | 1.003 | 1.082 | 1.147 |
| Kusuoka | 8 | 0.854 | 0.986 | 1.043 | 1.084 |

Reading it:

- **Kusuoka masses.** The excess over 1 halves with every level. It is the precursor that every graph wave equation has (on a graph the wave equation never has finite propagation speed [4]), and it disappears as $\ell \to \infty$. Extrapolating the geometric decay of the level-to-level differences gives about 0.97, 1.00 and 1.00 for $\varepsilon = 10^{-4}, 10^{-6}, 10^{-8}$: a light cone of speed 1, as predicted.
- **Uniform masses.** The values converge in $\ell$ but stay fanned out in $\varepsilon$ (extrapolated about 1.51, 1.69 and 1.82 for $\varepsilon = 10^{-4}, 10^{-6}, 10^{-8}$): no $\varepsilon$-independent front, consistent with [1]. In the top-left panel the arrival time stops growing with $d_H$ beyond about 0.4, so $d_H$ is not the causal distance for this measure.

Caveats: masses are lumped (each cell gives a third of its measure to each corner), $d_H$ is measured along chords at level $\ell$, and the numerics are evidence, not proof.

### Energy current and conservation laws: `current.py`

The wave visibly moves although the gasket has no translations. What moves is energy. With edge weights $w_{ij} = A_{ij}/r^\ell$ (the off-diagonal entries of the renormalised $L$, with opposite sign), split the energy over the nodes and define the current on the edges:

$$
e_i = \frac{1}{2} m_i \dot{u}_i^2 + \frac{1}{4}\sum_j w_{ij}(u_i - u_j)^2,
\qquad
J_{ij} = \frac{1}{2} w_{ij}(u_i - u_j)(\dot{u}_i + \dot{u}_j) .
$$

$M\ddot{u} + L u = 0$ gives, exactly,

$$
\dot{e}_i = -\sum_j J_{ij} ,
$$

the discrete form of $\partial_t T^{00} + \nabla\cdot T^{0i} = 0$. This needs no symmetry, and it holds for any $M$. In relativity $T^{0i}$ is also the momentum density, so the wave's momentum exists as a density on the edges. Its total is

$$
P = \sum_{\text{edges}} J_{ij}\,(y_j - y_i),
$$

where $y_i$ is the position of node $i$. On a flat lattice this is exactly the discrete $-\int \dot{u}\,\nabla u$.

**Which totals are conserved is decided by Noether's theorem**, i.e. by the symmetries of $S$:

- $t \to t + a$ leaves $S$ unchanged, so $E = \sum_i e_i$ is conserved.
- $P$ is conserved only if some translation of space leaves $L$ and $M$ unchanged. On the gasket only the 6 symmetries of the triangle do, so $P$ is not conserved: junctions exchange momentum with the geometry, like beads on a string.

There is a precise sense in which local translations do exist. With the Kusuoka measure the gasket has martingale dimension 1 [7], and this index is the dimension of the tangent space [8]. So almost every point has exactly one direction of motion, and locally the wave is a 1+1-dimensional wave. These local translations do not join up into a global symmetry, because junctions are everywhere.

**Experiment.** $u(0)$ is the level-2 tent at $A = (1/4, 0)$ and $\dot{u}(0)$ the level-2 tent at $B = (1/2, 0)$. These are finite-energy functions, the same at every level $\ell$, and the pair has no symmetry. $P$ is measured in harmonic coordinates, $y = \Phi$, for Kusuoka masses (the geometry in which the light-cone experiment found speed 1), and in plane coordinates for uniform masses. The control is a flat triangular-lattice torus with the same kind of data. (A Gaussian from the plane restricted to the gasket is *not* a valid test: its energy grows like $(5/4)^\ell$.)

![Energy current](current.png)

| system | $\max\lvert E/E(0) - 1\rvert$ | local balance residual | $\lvert P(0)\rvert/E$ | $P\cdot\hat{P}(0)/E$ range | $\max \lvert P\rvert/E$ |
|---|---|---|---|---|---|
| flat torus | 7e-15 | 5e-8 | 0.458 | 0.458 … 0.458 | 0.458 |
| gasket, Kusuoka masses, $\ell = 7$ | 4e-12 | 7e-10 | 0.045 | −0.14 … 0.60 | 0.61 |
| gasket, uniform masses, $\ell = 7$ | 3e-13 | 2e-9 | 0.063 | −0.41 … 0.61 | 0.76 |

Reading it:

- The local balance $\dot{e}_i = -\sum_j J_{ij}$ holds to the accuracy of the time difference used to compute $\dot{e}_i$ (the residual falls like $h^2$).
- Energy is conserved to round-off in every system.
- Momentum is conserved exactly on the flat lattice. On the gasket it grows from $0.05\,E$ to $0.6\,E$ and changes sign. The Kusuoka curves converge with the level (rms difference to level 7: 0.117, 0.056, 0.027 for $\ell = 4, 5, 6$), so this is the behaviour of the continuum, not of the grid.
- With Kusuoka masses $\lvert P\rvert$ stays below $E$ at all times (at most $0.61\,E$), consistent with the relativistic bound $\lvert P\rvert \le E/c$ for the same $c = 1$.

**The link to the light cone.** By AM–GM, $\lvert J_{ij}\rvert \le (c_{ij}/\ell_{ij})\times$(energy next to the edge), with edge length $\ell_{ij}$ and local speed $c_{ij} = \ell_{ij}\sqrt{w_{ij}/m_i}$. A light cone means the current is bounded by the energy density with a speed that does not blow up.

- Uniform masses: $w/m \sim 5^\ell$, so a constant local speed forces $\ell_{ij} \sim 5^{-\ell/2}$. A corner-to-corner path has $2^\ell$ edges, so its length is $(2/\sqrt{5})^\ell \to 0$. Measured by how fast energy can travel, the gasket collapses to a point: infinite speed.
- Kusuoka masses: $m_i \approx w \sum_j \lvert\Phi_i - \Phi_j\rvert^2$, so $\ell_{ij} = \lvert\Phi_i - \Phi_j\rvert$ gives $c_{ij} \lesssim 1$. That is $d_H$.

### Where this leaves the relativity question

- **Boosts and Lorentz invariance** are not available on the gasket, for the two reasons above.
- **Conservation laws:** energy is conserved (time translation), and the energy current obeys a local continuity equation. Momentum exists as a density but its total is not conserved, because there is no global spatial symmetry. With Kusuoka masses the momentum stays below the energy, as $\lvert P\rvert \le E/c$ requires.
- **Causal structure** is available, and it is a choice of measure: the same $\mathcal{E}$ gives infinite speed with the uniform measure and speed-1 light cones with the Kusuoka measure. "Special relativity on the gasket" is then the pair $(\mathcal{E}, \nu)$ with the metric $d_H$.
- **Next questions:** does Huygens' principle hold (sharp back edge of the front)? How does energy flow through the cone? How do the Kusuoka modes $\phi_k$ differ from the uniform ones?

---

## Fractal time

Now swap the roles: space is the real line and time is a fractal of dimension $d < 1$. The line $[0,1]$ is approximated by a family of such fractals, and each fractal by a graph.

### Time as a Cantor set, and its graph

A connected set with more than one point has dimension at least 1, so time of dimension $d < 1$ is necessarily a dust. Take the middle-gap Cantor set $C_a \subset [0,1]$: keep the two outer pieces of length $a$ at every step. Its dimension is

$$
d = \frac{\log 2}{\log(1/a)},
$$

and $a \to 1/2$ gives $d \to 1$ and $C_a \to [0,1]$. The Cantor measure $\mu$ gives every level-$n$ piece mass $2^{-n}$.

The level-$n$ time graph has $2^n$ nodes, at the centres of the level-$n$ pieces, with masses $m_i = 2^{-n}$. Consecutive nodes are joined by time edges of length $\Delta t_i$ (weight $1/\Delta t_i$); these edges include the gaps. $L_T$ is the Laplacian of this graph and $M_T = \mathrm{diag}(m_i)$. For $a = 1/2$ it is the uniform grid with $m_i = \Delta t_i = 2^{-n}$.

### The d'Alembertian with the fractal in the time factor

This is the same product-graph construction as above, with the graph now in the time slot:

$$
S[u] = \int dx \left[ \frac{1}{2}\, u^\top L_T\, u - \frac{1}{2}\, (\partial_x u)^\top M_T\, (\partial_x u) \right]
\quad\Longrightarrow\quad
L_T u + M_T\, \partial_x^2 u = 0 ,
$$

that is $\Box u = 0$ with $\Box = -M_T^{-1}L_T - \partial_x^2$, which is $\partial_t^2 - \partial_x^2$ for $a = 1/2$. For a Fourier mode $u = \hat{u}\,e^{ikx}$ this is a march in time:

$$
v \leftarrow v - k^2 m_i\, \hat{u} \quad \text{(kick at node } i\text{)}, \qquad
\hat{u} \leftarrow \hat{u} + \Delta t_i\, v \quad \text{(drift along edge } i\text{)} .
$$

During a drift, which includes every gap, nothing couples different points $x$: each point coasts. Space is coupled only through the Cantor mass.

**What is conserved.** Kick and drift are shears with determinant 1, so the transfer matrix $T(k,t)$ that takes $(\hat{u}, v)$ from time 0 to time $t$ has $\det T = 1$ at every level. The symplectic form $\int (u\,w_t - w\,u_t)\,dx$ is therefore conserved exactly. The energy $E = \frac{1}{2}\int (u_t^2 + u_x^2)\,dx$ is not: in the continuum

$$
dE = \int u_t\, u_{xx}\, dx \,\big(d\mu - dt\big),
$$

because the kinetic term lives on Lebesgue time $dt$ and the potential term on $\mu$. They agree only for $a = 1/2$. It is the same lesson as on the gasket: conservation needs both energies on one measure.

**Exact limit.** Self-similarity gives the $n \to \infty$ transfer matrix over $[0,1]$ exactly: $T(k) = A\,G\,A$ with $A = D\,T(k')\,D^{-1}$, $k'^2 = (a/2)\,k^2$, $D = \mathrm{diag}(1, 1/a)$, and $G = \begin{pmatrix} 1 & 1-2a \\ 0 & 1 \end{pmatrix}$ the drift across the middle gap. The recursion starts from the Taylor series of $T$ in $k^2$, whose coefficients follow from the same identity order by order. The level-18 graph agrees with it to $2\cdot10^{-6}$ or better, and $a = 1/2$ reproduces $\cos k$ to $10^{-14}$.

### Experiment: `cantor_time.py`

![Cantor time](cantor_time.png)

**1. At coarse scales there is still a light cone.** A Gaussian pulse ($\sigma = 0.15$, $u_t(0) = 0$) splits and reaches $x \approx 1$ at $t = 1$ for every $a$ (peak at 1.00, 1.00, 1.00, 0.99, 0.94 for $d = 1, 0.97, 0.87, 0.76, 0.63$). Over a whole Cantor block the mass $\mu([0,1]) = 1$ equals the elapsed time, so long waves see an averaged medium with speed 1. Inside the gaps nothing propagates (the vertical stripes for $d = 0.63$).

**2. At fine scales the propagation speed is zero.** The support of $u(\cdot, t)$ spreads by the exponential type of $T_{11}(k,t)$ in $k$ (Paley–Wiener), so $\log\lvert T_{11}(i\kappa)\rvert/\kappa$ is the speed seen at spatial resolution $1/\kappa$:

| $\kappa$ | 1 | $10^2$ | $10^4$ | $10^6$ | $10^8$ | $10^{10}$ |
|---|---|---|---|---|---|---|
| $d = 1$ | 0.434 | 0.993 | 1.000 | 1.000 | 1.000 | 1.000 |
| $d = 0.97$ | 0.434 | 0.987 | 0.946 | 0.886 | 0.830 | 0.777 |
| $d = 0.87$ | 0.434 | 0.921 | 0.695 | 0.503 | 0.363 | 0.262 |
| $d = 0.76$ | 0.433 | 0.813 | 0.457 | 0.242 | 0.128 | 0.067 |
| $d = 0.63$ | 0.431 | 0.670 | 0.259 | 0.092 | 0.032 | 0.011 |

For $d = 1$ it tends to 1. For every $d < 1$ it rises, peaks and falls to 0. This is Krein's theorem for strings: the exponential type is $\int \sqrt{d\mu_{ac}/dt}\,dt$, which vanishes for the singular Cantor measure [10]. Data with compact support, when the problem can be solved for them at all, never spread.

**3. Fine structure is amplified.** $\log\lvert T_{11}(i\kappa)\rvert$ grows like $\kappa^{2d/(1+d)}$; the fitted exponents are 0.9856, 0.9294, 0.8614, 0.7737, 0.6667 against $2d/(1+d) =$ 0.9856, 0.9294, 0.8614, 0.7737, 0.6667 for $d = 0.97, 0.87, 0.76, 0.63, 0.5$. This is twice the exponent $d/(1+d)$ of eigenvalue counting for the Krein–Feller operator of a self-similar measure [11]. Along real $k$ the largest energy gain grows with the same exponent (fitted 0.945, 0.865, 0.764 for $d = 0.87, 0.76, 0.63$), so the pulse's energy rises to $E(1)/E(0) =$ 1.04, 1.64, 8.1, 163. The kick–drift march is a leapfrog integrator with step sizes at every scale; a gap longer than a mode's wavelength breaks the CFL condition for that mode.

**4. The limit $d \to 1$.** For every fixed mode, energy conservation returns linearly in $1 - d$:

| $1-d$ | 0.0014 | 0.0029 | 0.0057 | 0.0143 | 0.0283 | 0.0556 | 0.0820 | 0.1319 |
|---|---|---|---|---|---|---|---|---|
| pulse: $\max\lvert E/E(0) - 1\rvert / (1-d)$ | 1.09 | 1.09 | 1.10 | 1.13 | 1.30 | 1.91 | 2.70 | 5.23 |
| mode $k = 2$: (gain − 1)/(1 − d) | 0.91 | 0.91 | 0.92 | 0.93 | 0.94 | 0.97 | 1.00 | 1.07 |
| mode $k = 5$ | 1.75 | 1.76 | 1.77 | 1.81 | 1.87 | 2.00 | 2.15 | 2.49 |
| mode $k = 10$ | 8.37 | 8.45 | 8.60 | 9.08 | 9.96 | 12.14 | 15.04 | 24.13 |

The coefficient grows with $k$, so the limit is not uniform. At any $d < 1$, modes with large enough $k$ are amplified without bound, and the scale below which conservation and the light cone fail shrinks to 0 only as $d \to 1$.

Swapping the names of $x$ and $t$, the equation $\frac{d}{d\mu}\frac{d}{dt}u = u_{xx}$ is the one-dimensional fractal-Laplacian wave equation of [9], solved here in the other direction.

### Voigt's test: periodic Cantor time, `voigt.py`

Voigt's argument for the Lorentz transformation starts from plane waves $e^{i(kx - \theta t)}$ and asks which linear changes of $(t, x)$ keep them plane waves with the same dispersion relation. A boost with velocity $v$ sends $(\theta, k) \to \gamma\,(\theta - v k,\; k - v\theta)$. It maps the curve $\theta(k)$ into itself only when $\theta = k$: for $\theta = k(1 + \beta k^2)$, matching the $k^3$ terms forces $v = 0$ unless $\beta = 0$. So a boost needs two things: plane waves, and the light cone as dispersion relation.

Cantor time has no shifts, so there are no plane waves in $t$. Repeat the block, so that time is $C_a + \mathbb{Z}$; shifting by whole blocks is then a symmetry. With $T(k)$ the one-block transfer matrix ($\det T = 1$):

- **band**, $\lvert\operatorname{tr} T\rvert < 2$: the mode is a Bloch wave $e^{i(kx - \theta t)}\,p(t)$ with $p$ periodic, and $\cos\theta = \tfrac12 \operatorname{tr} T$. This $\theta(k)$ is the dispersion relation, unfolded by counting the turning points of $\operatorname{tr} T$ (one per gap).
- **gap**, $\lvert\operatorname{tr} T\rvert > 2$: the mode grows like $e^{\Lambda t}$ with $\cosh\Lambda = \tfrac12\lvert\operatorname{tr} T\rvert$.

This is a photonic time crystal [12] whose unit cell is a Cantor set: the gaps are gaps in $k$, at $k \approx n\pi$ (Bragg reflection in time).

![Voigt's test](voigt.png)

**Long waves: Voigt's argument holds approximately.** Two errors, both small:

- Dispersion: $\theta/k - 1 = \beta k^2$ with $\beta = \frac{1}{24} - \big(k^4\text{-coefficient of } \tfrac12\operatorname{tr} T\big)$. The exact values $\beta =$ 1.48e-7, 1.48e-5, 3.71e-4, 1.49e-3, 4.17e-3 for $d =$ 0.997, 0.97, 0.87, 0.76, 0.63 match the fit to all printed digits, and $\beta \approx 0.018\,(1-d)^2$ as $d \to 1$.
- Shape: the Bloch factor $p$ is not constant. Its relative deviation at $k = 1$ is $\eta =$ 1.5e-4, 1.5e-3, 7.3e-3, 1.4e-2, 2.3e-2 for the same $d$, i.e. $\eta \approx 0.05\,(1-d)$, and 5.5 to 6 times larger at $k = 2$. This is first order in $1 - d$, so it is the leading violation: a boosted Bloch wave is no longer a plane wave.

**Momentum gaps: Voigt's argument fails.** In a gap $\theta$ stays at $n\pi$ while $k$ moves, and no boost maps a flat piece of the curve into the light cone. The first gap sits at $k \approx \pi$ with width $\approx 2.2\,(1-d)$:

| $d$ | gap at $k \approx \pi$ | $\Lambda_{\max}$ | gap at $k \approx 3\pi$ | $\Lambda_{\max}$ |
|---|---|---|---|---|
| 0.997 | [3.139, 3.145] | 0.003 | [9.415, 9.434] | 0.009 |
| 0.97 | [3.110, 3.173] | 0.032 | [9.325, 9.521] | 0.098 |
| 0.87 | [2.988, 3.308] | 0.160 | [8.860, 9.952] | 0.566 |
| 0.76 | [2.844, 3.496] | 0.328 | [8.301, 10.623] | 1.287 |
| 0.63 | [2.664, 3.799] | 0.573 | [7.832, 11.865] | 2.381 |

Gaps multiply at short wavelengths, and the fraction of $k \in [20, 40]$ in stable bands is 0.98, 0.82, 0.30, 0.11, 0.02. For $d = 0.63$ almost no short wave has a dispersion relation at all.

**Conservation.** In a band, $T$ preserves the quadratic form $Q(x) = x^\top S x$ with $S = \tfrac12 (J T - T^\top J)$, $J = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$, which is positive definite exactly when $\lvert\operatorname{tr} T\rvert < 2$. So a modified energy is conserved from block to block: over 500 blocks $Q$ drifts by less than $2\cdot10^{-13}$, while the ordinary energy swings between 0.21 and 1 times its initial value ($d = 0.63$, $k = 2.5$). In a gap no such form exists, and the energy grows at exactly the predicted rate (measured 0.151 and 0.571 against $\Lambda =$ 0.151 and 0.571 at $k = 3.2$).

So Voigt's argument survives in periodic Cantor time as a long-wave statement. Below the first momentum gap, plane waves keep their form and the light cone holds up to errors of order $(1-d)\,k^2$, and a modified energy is conserved. At the gaps and beyond, both the boost and the conserved energy are lost. Everything becomes exact as $d \to 1$, where the gaps close.

### Where this leaves fractal time

- Waves do propagate at coarse scales, along the ordinary light cone.
- At fine scales the propagation speed is zero and structure finer than the gaps is amplified, so the problem is solvable only for very smooth data.
- Energy is not conserved for $d < 1$, but the symplectic form is, exactly. As $d \to 1$ energy conservation returns linearly in $1 - d$ for every fixed mode, but not uniformly.
- The fix that worked on the gasket, putting both energies on one measure, is available here only by measuring time with $\mu$ itself: edges of length $\Delta t_i = m_i$. That clock is the Cantor function, and in it the gaps disappear and the fractal is invisible.
- With the block repeated periodically, Voigt's boost and a modified energy both survive for long waves, below the first momentum gap, and both fail inside the gaps.

---

## Two particles interacting through waves in Cantor time

Two particles in $\mathbb{R}^3$, time the periodic Cantor graph, and a force that is not instantaneous: it is carried by a scalar wave field $\varphi$.

### The action and the kick–drift march

Kinetic terms live on the time edges (lengths $\Delta t_i$), everything else on the nodes (masses $m_i$), exactly as for the field alone:

$$
S = \sum_{\text{edges}} \left[ \int \frac{(\varphi_{i+1} - \varphi_i)^2}{2\Delta t_i}\, d^3x + \sum_a \frac{M_a\, \lvert X_{a,i+1} - X_{a,i}\rvert^2}{2\Delta t_i} \right]
- \sum_i m_i \left[ \int \frac{1}{2}\lvert\nabla\varphi_i\rvert^2\, d^3x - \sum_a q_a\, \varphi_{\sigma}(X_{a,i}) \right],
$$

where $\varphi_\sigma$ is $\varphi$ averaged over a Gaussian cloud of width $\sigma$, and $\rho = \sum_a q_a\, g_\sigma(x - X_a)$ is the charge density. Field and particles then follow one march:

$$
\text{drift: } \varphi \leftarrow \varphi + \Delta t_i\, \varphi_t, \quad X_a \leftarrow X_a + \Delta t_i\, P_a / M_a;
\qquad
\text{kick: } \varphi_t \leftarrow \varphi_t + m_i(\nabla^2\varphi + \rho), \quad P_a \leftarrow P_a + m_i\, q_a \nabla\varphi_\sigma(X_a).
$$

**Static limit.** A field constant in time has $L_T\varphi = 0$, so the kick vanishes when $\nabla^2\varphi = -\rho$. That is $\varphi = q/(4\pi r)$ and an attractive force $q_a q_b / (4\pi r^2)$ between like charges (scalar exchange attracts, as gravity does), for every Cantor dimension $d$.

**Conservation.** Space is homogeneous, so the total momentum $\sum_a P_a - \int \varphi_t\, \nabla\varphi\, d^3x$ is conserved exactly, at every graph level. A drift changes the field momentum by $-\Delta t_i \int \varphi_t \nabla\varphi_t\, d^3x = 0$. In a kick, field and particles exchange exactly $m_i \sum_a q_a \nabla\varphi_\sigma(X_a)$. Time is not homogeneous, so energy is not conserved. This is the mirror image of the gasket, where space was fractal: there energy was conserved and momentum was not.

### Part 1: the field of a charge that appears at $t = 0$

Per Fourier mode the field is exact: $\hat\varphi(k, t) = \hat\rho(k)\,\big(1 - T_{11}(k, t)\big)/k^2$, with $T$ the transfer matrix of the time graph. For $\sigma = 0.5$:

- **Retardation.** Outside the front, $r > t + 1.5$, the field stays below $1.1\cdot10^{-4}$ of the peak Coulomb value for every $d$: the field is set up behind a light cone.
- **Behind the front**, the deviation from Coulomb is at most 0.1% for $d = 1$ and 0.2–0.5% for $d = 0.972$ up to $t = 24$. For $d = 0.868$ it is 2%, 4.5%, 17% and 140% at $t =$ 4, 8, 16, 24, in ripples of wavelength 2, i.e. $k = \pi$, the first momentum gap.
- **Field energy above the static field**: constant 0.0898 for $d = 1$; 0.0928 at $t = 24$ for $d = 0.972$; 66 at $t = 24$ for $d = 0.868$.

The $1/r^2$ law is therefore established behind a light cone, but the field around a charge is unstable at the momentum-gap wavenumbers.

### Part 2: two bodies, `two_body.py`

Periodic box $16^3$ with the 17 073 field modes $0 < \lvert k\rvert \le 2\pi$, clouds $\sigma = 0.5$, masses 1 and 2, equal charges, separation 4, relative speed 0.25 (a circular orbit for the static force), centre of mass drifting at 0.05, field starting as the static field. Time graph of level 7: the growth rate at $k = \pi$ on the graph equals the exact one at every level $\ge 6$.

![Two bodies](two_body.png)

| $d$ | $\max\lvert E/E(0) - 1\rvert$ | total momentum drift (relative) | growth of the $\lvert k\rvert = \pi$ shell | predicted $2\Lambda(\pi)$ | orbit off the control by > 10% |
|---|---|---|---|---|---|
| 1 | 1.6e-7 | 1.6e-14 | none | 0 | never |
| 0.986 | 6.4e-5 | 8.3e-15 | 0.024 | 0.0315 | not by $t = 150$ |
| 0.972 | 6.1e-3 | 1.0e-14 | 0.060 | 0.063 | not by $t = 150$ |
| 0.868 | 5.6e15 | 1.2e-6 (round-off at momenta ~$3\cdot10^4$) | 0.3195 | 0.3195 | $t = 65$ |

- **Momentum** moves between particles and field (the particles' $P_x$ swings between 0.1365 and 0.15), and the total stays constant to round-off for every $d$.
- **Energy** is pumped into the $\lvert k\rvert = \pi$ shell at the momentum-gap rate. For the two runs near $d = 1$ the measured rate is still approaching $2\Lambda(\pi)$ from below, because that shell also holds non-growing radiation. Near $d = 1$, $\Lambda(\pi) \approx 1.1\,(1-d)$.
- **Orbits.** For $d = 0.986$ and $0.972$ the orbit is indistinguishable from the control for all 150 time units, more than one full revolution. For $d = 0.868$ the gap modes outgrow the binding energy and tear the pair apart at $t = 65$.
- **Particle size matters.** The box keeps only $\lvert k\rvert \le 2\pi$, so only the first gap acts. Smaller clouds couple to higher gaps, whose growth rates are larger ($\Lambda$ grows like $k^{2d/(1+d)}$). For point particles the problem is ill-posed: the smaller the particle, the sooner the breakup.

### Where this leaves the two-body problem

- The static force is exactly $1/r^2$ for every $d$, and it is set up behind a light cone.
- Total momentum is conserved exactly and energy is not: fractal time breaks only the time-translation symmetry.
- Bound orbits live on borrowed time. The field pumps energy in at rate $2\Lambda(\pi) \approx 2.2\,(1-d)$, so the lifetime grows as $d \to 1$ but is finite for every $d < 1$, and it shrinks with the size of the particles.

### How long does a pair survive? `breakup.py`

To see all gaps that a cloud of width $\sigma \approx 0.5$ can reach, use a box $8^3$ that resolves $\lvert k\rvert \le 4\pi$ (gaps near $\pi, 2\pi, 3\pi, 4\pi$), separation 2, masses 1 and 2, relative speed 0.25. Breakup means separation above 1.5 times the initial one. The control ($d = 1$, $\sigma = 0.55$) stays within [0.965, 1.002] times the initial separation for 300 time units, with energy constant to $1.5\cdot10^{-7}$. (The 16³ box of `two_body.py` keeps only $\lvert k\rvert \le 2\pi$, so its breakup time is an upper bound.)

**The law.** The modes of momentum gap $g$ (wavenumber $k_g$, growth rate $\Lambda_g$) are seeded by the orbit with energy $\propto e^{-k_g^2\sigma^2}$, the cloud's form factor squared. They grow like $e^{2\Lambda_g t}$, and they push back on the particles through the form factor once more. So the pair breaks when $e^{2\Lambda_g t - 2k_g^2\sigma^2}$ reaches a fixed ratio $e^{C}$ for the fastest gap:

$$
t_{\text{break}} = \min_g \frac{C + 2\,k_g^2\,\sigma^2}{2\,\Lambda_g} .
$$

| $d$ | $\sigma$ | measured $t_{\text{break}}$ | predicted | fastest gap |
|---|---|---|---|---|
| 0.868 | 0.40 | 44 | 43 | $3\pi$ |
| 0.868 | 0.55 | 65 | 65 | $3\pi$ |
| 0.868 | 0.70 | 93 | 92 | $\pi$ |
| 0.920 | 0.40 | 78 | 78 | $3\pi$ |
| 0.920 | 0.55 | 120 | 119 | $3\pi$ |
| 0.920 | 0.70 | 155 | 159 | $\pi$ |
| 0.950 | 0.40 | 141 | 133 | $3\pi$ |
| 0.950 | 0.55 | 203 | 203 | $3\pi$ |
| 0.950 | 0.70 | 251 | 261 | $\pi$ |
| 0.972 | 0.55 | 382 | 380 | $3\pi$ |

With one constant, $C = 19.8$, the law matches all ten runs to within 6% (rms 2.5% in $\log t$). Fitting the factor in front of $k_g^2\sigma^2$ freely gives 2.05; with 1 instead of 2 the rms error is 8%.

![Breakup](breakup.png)

**Consequences.**

- Near $d = 1$ the growth rates are proportional to $1 - d$ ($\Lambda(\pi) \approx 1.1\,(1-d)$, $\Lambda(3\pi) \approx 3.5\,(1-d)$), so the lifetime grows like $1/(1-d)$.
- Smaller particles reach faster gaps. For $\sigma \le 0.55$ the trigger is the gap at $3\pi$; for $\sigma = 0.7$ it is the first gap at $\pi$. As $\sigma \to 0$ ever higher gaps take over, and since $\Lambda$ grows without bound with $k$, the lifetime goes to 0: point particles break up at once.

### Is there a connection with MOND?

MOND departs from Newtonian dynamics below an acceleration $a_0$, and its deep regime is defined by invariance under $(t, r) \to \lambda\,(t, r)$ [13]. Compare with what Cantor time does:

- **Static force.** Here the static force is exactly $q_a q_b/(4\pi r^2)$ at every distance, for every $d$. There is no regime where it becomes $\propto 1/r$.
- **Where the corrections live.** Every correction found here is short-scale. $\theta/k - 1 = \beta k^2$ vanishes for long waves, and the gaps sit at $k \approx n\pi$, wavelengths of the order of the block length. Slow, large orbits are the most Newtonian ones. MOND corrects the opposite end: slow, large, low-acceleration orbits.
- **Scaling.** Inside one Cantor block (or for time that is self-similar at all scales rather than periodic), Newton's law $d(M\dot{X}) = F\, d\mu$ with $F \propto 1/r^2$ has an exact discrete symmetry, found the same way as the zoom identity for waves. On the first piece $[0, a]$ the measure is halved, and $\lambda\, X(t/a)$ solves the equation whenever $X(t)$ does, provided $\lambda^3 = a/2$. So time scales like $t \propto r^{3/(1+d)}$: Kepler's $t \propto r^{3/2}$ at $d = 1$, and orbital speeds $v \propto r^{(d-2)/(1+d)}$, falling faster than Kepler's $r^{-1/2}$ when $d < 1$. Deep MOND needs $t \propto r$, i.e. $d = 2$: a time measure growing like $\tau^2$, denser than the line, not a fractal of dimension below 1. Such a measure acts like a gravitational coupling that grows in proportion to time, which is a different claim from MOND.
- **The acceleration scale.** Periodic Cantor time has one time scale, the block length $T$, hence one acceleration scale $c/T$. With $T$ of the order of the Hubble time this is of the order of $a_0 \approx cH_0/2\pi$, the coincidence MOND is known for. But then every galaxy lives inside a single block, in the self-similar regime above, where the scaling goes the wrong way.

So there is no MOND-like effect here. Cantor time of dimension below 1 moves dynamics away from MOND's scaling, not towards it.

---

## Confronting the model with observations, `observations.py`

The model has two parameters: the Cantor dimension $d$ and the block length $T$ (the period of Cantor time, now in seconds). The question is whether any choice with $d < 1$ survives the data.

### Assumptions

1. **Universality.** Photons and gravitational waves are waves in the same Cantor time: every Fourier mode evolves with the transfer matrices of `cantor_time.py`, with one pair $(d, T)$.
2. **The model's laws, in physical units**, taken from the experiments above:
   - Long waves ($kcT \ll \pi$): the group velocity exceeds $c$ by $3\beta\,(kcT)^2$ with $\beta \approx 0.0179\,(1-d)^2$ (`voigt.py`). This is a quadratic, superluminal violation of Lorentz invariance.
   - Gaps ($kcT \ge \pi$): modes grow at rate $\Lambda = c_1 (1-d)\, c\, k$. Measured at gap centres in units $c = T = 1$: $c_1 \approx 0.35$ at the first gaps, and $c_1 =$ 2.99, 3.37, 1.27, 1.29 ($1-d = 10^{-3}$) and 3.12, 3.81, 2.76, 1.58 ($1-d = 10^{-5}$) near $k =$ $10^2, 10^4, 10^6, 10^8$. Self-similarity makes the pattern log-periodic in $k$, which is what allows extrapolating it to $kcT \sim 10^{40}$. Below I use $c_1 = 0.35$ for $kcT < 100$ and $c_1 = 1$ above, both conservative.
   - In physical units $T$ drops out of the growth: above the first gap, a wave is amplified by $e^{2\pi c_1 (1-d)}$ per wavelength travelled.
   - Bound pairs: $t_{\text{break}} = \min_g (C + 2k_g^2\sigma^2)/(2\Lambda_g)$ with $C = 19.8$ (`breakup.py`).

### Observations used

| observation | what it fixes | regime and resulting bound |
|---|---|---|
| GRB 221009A, photons 0.2–13 TeV, $z = 0.151$, travel time 1.96 Gyr [14, 15] | below the first gap ($T < \pi\hbar/13\,\text{TeV} = 1.6\cdot10^{-28}$ s): time of flight, $E_{QG,2} > 7.0\cdot10^{11}$ GeV (superluminal) | $(1-d)\,T < 5.0\cdot10^{-36}$ s |
| | above the first gap: the observed spectrum shows no exponential amplification; a 13 TeV photon travels $\sim 2\cdot10^{44}$ wavelengths | $1 - d < 8\cdot10^{-46}$ (up to $2.5\cdot10^{-45}$ just above the threshold) |
| GW170817, speed of gravity within $+7\cdot10^{-16}$ of $c$ over 40 Mpc, $f \approx 100$ Hz [16] | same two regimes, threshold $T = 5$ ms | $1 - d < 1.3\cdot10^{-19}$ for $T \gtrsim 50$ ms |
| Earth's orbit, older than 4.5 Gyr, Earth as a Gaussian cloud of width $R_\oplus$ (the most lenient choice: real bodies have sharp edges and point-like constituents) | breakup law | $1 - d < 9.4\cdot10^{-19}$ for $T \gtrsim 0.1$ s |
| theory: if fields exist down to the Planck length, Planck-scale modes must not grow by more than $e^{100}$ over the age of the universe | gaps at Planck wavenumbers unless $T < \pi t_P$ | $1 - d < 1.2\cdot10^{-59}$ |

![Observations](observations.png)

### Fitting $T$ with $d < 1$

| block length $T$ | largest $1-d$ allowed by the data | set by | with the Planck-scale argument |
|---|---|---|---|
| Planck time, $5.4\cdot10^{-44}$ s | any | — | any |
| $10^{-35}$ s | 0.5 | photon time of flight | $1.2\cdot10^{-59}$ |
| $10^{-30}$ s | $5\cdot10^{-6}$ | photon time of flight | $1.2\cdot10^{-59}$ |
| $10^{-27}$ s | $2.5\cdot10^{-45}$ | photon amplification | $1.2\cdot10^{-59}$ |
| 1 ns, 1 s, 1 year | $8\cdot10^{-46}$ | photon amplification | $1.2\cdot10^{-59}$ |
| $2\pi/H_0 = 2.9\cdot10^{18}$ s (then $c/T = 1.05\cdot10^{-10}$ m/s², MOND's $a_0$) | $8\cdot10^{-46}$ | photon amplification | $1.2\cdot10^{-59}$ |

### Verdict

- **Falsified wherever it can be tested.** For every block length above $1.6\cdot10^{-28}$ s, including the MOND-motivated $T = 2\pi/H_0$, the 13 TeV photons of GRB 221009A require $1 - d < 10^{-45}$. Such a $d$ is indistinguishable from 1 in every other respect.
- **Untestable where it survives.** An order-one $1 - d$ is allowed only for $T \lesssim 5\cdot10^{-36}$ s, about $10^8$ Planck times. If fields exist down to the Planck length, vacuum stability pushes $T$ below $\pi t_P$. The effect on an observed wave is then a velocity shift $\Delta v/c = 0.054\,(1-d)^2 (ET/\hbar)^2$: at most the present time-of-flight sensitivity ($5\cdot10^{-16}$ at 13 TeV) for $T \lesssim 5\cdot10^{-36}$ s, and below $10^{-30}$ once $T < \pi t_P$.
- **Why the data are so strong.** The instability does not depend on $T$ once a wave is above the first gap: it grows by $e^{2\pi c_1 (1-d)}$ per wavelength travelled. Cosmic photons travel up to $10^{44}$ wavelengths.

**Caveats.** If photons and gravity did not live in Cantor time and only some other field did, only observations of that field would constrain it. The model is classical; in photonic time crystals the quantum vacuum is amplified as well [12], which would only strengthen the bounds. The growth coefficient is extrapolated by self-similarity. The values used (0.35 and 1) are at or below every measured value (up to 4.9), so the true bounds are tighter, by up to a factor of about 5, not looser.

## References

1. Y.-T. Lee, *Infinite propagation speed for wave solutions on some p.c.f. fractals*, arXiv:1111.2938.
2. J. Kigami, *Measurable Riemannian geometry on the Sierpinski gasket: the Kusuoka measure and the Gaussian heat kernel estimate*, Math. Ann. 340 (2008), 781–804.
3. T. Coulhon, A. Sikora, *Gaussian heat kernel upper bounds via the Phragmén–Lindelöf theorem*, Proc. London Math. Soc. 96 (2008); arXiv:math/0609429, Theorem 3.4.
4. J. Friedman, J.-P. Tillich, *Wave equations for graphs and the edge-based Laplacian*, Pacific J. Math. 216 (2004).
5. S.-M. Ngai, W. Tang, Y. Xie, *Wave propagation speed on fractals*, J. Fourier Anal. Appl. 26 (2020), article 31.
6. N. Kajino, *Analysis and geometry of the measurable Riemannian structure on the Sierpiński gasket* (survey).
7. S. Kusuoka, *Dirichlet forms on fractals and products of random matrices*, Publ. RIMS 25 (1989), 659–680.
8. M. Hino, *Measurable Riemannian structures associated with strong local Dirichlet forms*, arXiv:1212.6166.
9. J. F.-C. Chan, S.-M. Ngai, A. Teplyaev, *One-dimensional wave equations defined by fractal Laplacians*, arXiv:1406.0207.
10. I. S. Kac, M. G. Krein, *On the spectral functions of the string*, AMS Translations (2) 103 (1974); the type formula for strings goes back to Krein.
11. T. Fujita, *A fractional dimension, self-similarity and a generalized diffusion operator*, in Probabilistic Methods in Mathematical Physics (Katata/Kyoto, 1985), 1987.
12. M. Lyubarov et al., *Amplified emission and lasing in photonic time crystals*, arXiv:2201.12116 (momentum band gaps and their exponential amplification).
13. M. Milgrom, *The MOND limit from space-time scale invariance*, arXiv:0810.4065.
14. LHAASO Collaboration, *Stringent tests of Lorentz invariance violation from LHAASO observations of GRB 221009A*, arXiv:2402.06009.
15. LHAASO Collaboration, *Very high energy gamma-ray emission beyond 10 TeV from GRB 221009A*, arXiv:2310.08845.
16. LIGO Scientific Collaboration, Virgo Collaboration, Fermi GBM, INTEGRAL, *Gravitational waves and gamma-rays from a binary neutron star merger: GW170817 and GRB 170817A*, arXiv:1710.05834.
