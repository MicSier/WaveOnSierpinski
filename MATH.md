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

### References

1. Y.-T. Lee, *Infinite propagation speed for wave solutions on some p.c.f. fractals*, arXiv:1111.2938.
2. J. Kigami, *Measurable Riemannian geometry on the Sierpinski gasket: the Kusuoka measure and the Gaussian heat kernel estimate*, Math. Ann. 340 (2008), 781–804.
3. T. Coulhon, A. Sikora, *Gaussian heat kernel upper bounds via the Phragmén–Lindelöf theorem*, Proc. London Math. Soc. 96 (2008); arXiv:math/0609429, Theorem 3.4.
4. J. Friedman, J.-P. Tillich, *Wave equations for graphs and the edge-based Laplacian*, Pacific J. Math. 216 (2004).
5. S.-M. Ngai, W. Tang, Y. Xie, *Wave propagation speed on fractals*, J. Fourier Anal. Appl. 26 (2020), article 31.
6. N. Kajino, *Analysis and geometry of the measurable Riemannian structure on the Sierpiński gasket* (survey).
7. S. Kusuoka, *Dirichlet forms on fractals and products of random matrices*, Publ. RIMS 25 (1989), 659–680.
8. M. Hino, *Measurable Riemannian structures associated with strong local Dirichlet forms*, arXiv:1212.6166.
