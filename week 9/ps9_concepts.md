---
title: "Modeling and Simulation: Concept Sheet for Problem Sheet 9"
subtitle: "Finite differences for boundary value problems, RK4, Butcher tableaux and adaptive RK45 (WS 2026/27)"
author: "Subhash"
---

This sheet adds only the **new** ideas you need for problem sheet 9. It continues the week 8 concept sheet; ideas that the earlier sheets already explain are **not repeated**. Here is where to find them:

| Already covered | Where |
|:--|:-:|
| Forward difference for a first derivative, programming pattern (grid, arrays, loop) | week 5, sections 8, 9 |
| Series RLC circuit, Kirchhoff's laws, state variables, matrix form $\vec x' = A\vec x$ | week 6, sections 1, 2 |
| Under-, critically and overdamped oscillations, $\alpha = R/(2L)$, $\omega_0$, $\omega_d$ | week 6, section 7 |
| Verification, validation, plausibility; two graphs in one figure | week 6, sections 9, 10 |
| RK2 midpoint method, $k$-vectors for systems, order and cost table, $N \sim \delta^{-1/p}$ | week 7, section 5 |
| Heun's method, derivation of a two-stage RK scheme from Taylor series | week 8, section 3 |
| `solve_ivp` basics: arguments, `t_eval`, `args`, `sol.y` layout, typical mistakes | week 8, section 4 |
| Stability function $R(z)$, stability region of RK4 ($\approx(-2.79, 0)$ on the real axis) | week 8, section 5 |

**New in this sheet:**

| Exercise part | New concepts | Section |
|:--|:--|:-:|
| 1 | boundary value problems vs. initial value problems | 1 |
| 1 | central difference formulas from Taylor series, their order | 2 |
| 1 | finite-difference scheme for a linear BVP: stencil, one equation per node | 3 |
| 1 | Dirichlet, Neumann and Robin conditions; the ghost-point trick | 4 |
| 1 | assembling and solving $A\vec y = \vec b$ in Python (tridiagonal matrices) | 5 |
| 1 | (background) the shooting method | 6 |
| 2 | the classical fourth-order Runge-Kutta method (lecture 9.9) | 7 |
| 2 | Butcher tableaux (lecture 9.10) | 8 |
| 2(a), (b) | writing your own solver with the `solve_ivp` interface: `odefun(t, y)`, lambda functions, $m\times N$ output | 9 |
| 2(c) | RK45 (Dormand-Prince): embedded pairs and adaptive step size control | 10 |
| 1, 2 | measuring the order of a method from two step sizes | 11 |

Slide numbers refer to the lecture *Part 3: Continuous models: Ordinary differential equations*, sections 9.9, 9.10 and 10.

# 1. Boundary value problems

## 1.1 What is different from an initial value problem

All ODE problems so far were **initial value problems (IVP)**: every condition is given at the same point $t_0$, and you march forward step by step (slide 22, item 8).

In a **boundary value problem (BVP)** the conditions are given at **different points**, usually the two ends of an interval $[a, b]$ (slide 80). A second-order ODE needs two conditions, e.g.
$$
y'' = f(x, y, y'), \qquad \text{one condition at } x = a, \quad \text{one condition at } x = b .
$$

The independent variable is now often a **position** $x$, not a time: the deflection of a beam, the temperature along a rod, the potential between two plates.

**Why marching does not work.** To start any IVP method at $x = a$ you need **both** $y(a)$ and $y'(a)$. In a BVP one of them is missing, and the missing information sits at the other end. Two strategies:

| Strategy | Idea | Section |
|:--|:--|:-:|
| **shooting** | guess the missing initial value, integrate as an IVP, correct the guess until the far condition holds | 6 |
| **finite differences** | replace all derivatives by difference quotients at **all** grid points at once, giving one linear system | 3 to 5 |

Existence and uniqueness are **not** guaranteed for BVPs in general (slide 80); e.g. $y'' + \pi^2 y = 0$, $y(0) = 0$, $y(1) = 0$ has infinitely many solutions $y = c\sin\pi x$. For the linear problems in this course a unique solution exists, and you see it as a **non-singular matrix**.

## 1.2 Example of how a BVP arises

A rod of length 1 is held at temperature 1 at its right end, and at the left end it loses heat to the surroundings in proportion to its own temperature. The heat flux at the left end is then proportional to $y(0)$, which gives a condition of the form $y'(0) = \beta\,y(0)$. Together with $y(1) = 1$ this is a BVP. The coefficient $(1 + x)$ in front of $y''$ in exercise 1 would describe a conductivity that grows along the rod.

# 2. Central difference formulas (slides 28, 29)

## 2.1 Derivation from forward and backward Taylor series

Week 5 used the **forward** difference $f'(x) \approx \big(f(x + h) - f(x)\big)/h$ with error $\mathcal O(h)$. Write the Taylor series in **both** directions:
$$
\begin{aligned}
f(x + h) &= f + h f' + \tfrac{h^2}{2} f'' + \tfrac{h^3}{6} f''' + \tfrac{h^4}{24} f'''' + \dots\\
f(x - h) &= f - h f' + \tfrac{h^2}{2} f'' - \tfrac{h^3}{6} f''' + \tfrac{h^4}{24} f'''' - \dots
\end{aligned}
$$

**Subtract** them: the even terms cancel.
$$
f(x + h) - f(x - h) = 2h f' + \tfrac{h^3}{3} f''' + \dots
\quad\Rightarrow\quad
\boxed{\,f'(x) \approx \frac{f(x + h) - f(x - h)}{2h}\,} + \mathcal O(h^2) .
$$

**Add** them: the odd terms cancel.
$$
f(x + h) + f(x - h) = 2f + h^2 f'' + \tfrac{h^4}{12} f'''' + \dots
\quad\Rightarrow\quad
\boxed{\,f''(x) \approx \frac{f(x + h) - 2f(x) + f(x - h)}{h^2}\,} + \mathcal O(h^2) .
$$

The second formula is the same expression that gives the Verlet scheme (slide 74).

## 2.2 Overview and order

| Formula | Points used | Error |
|:--|:--|:-:|
| forward $f' \approx (f_{i+1} - f_i)/h$ | $i,\ i+1$ | $\mathcal O(h)$ |
| backward $f' \approx (f_i - f_{i-1})/h$ | $i-1,\ i$ | $\mathcal O(h)$ |
| **central** $f' \approx (f_{i+1} - f_{i-1})/(2h)$ | $i-1,\ i+1$ | $\mathcal O(h^2)$ |
| **central** $f'' \approx (f_{i+1} - 2f_i + f_{i-1})/h^2$ | $i-1,\ i,\ i+1$ | $\mathcal O(h^2)$ |
| forward $f'' \approx (f_i - 2f_{i+1} + f_{i+2})/h^2$ | $i,\ i+1,\ i+2$ | $\mathcal O(h)$ |

Central formulas are **symmetric** about $x_i$, which is why the errors of odd order cancel. Halving $h$ reduces their error by a factor of 4.

**Quick check with numbers.** $f = e^x$ at $x = 0$, $h = 0.1$: forward $f' \approx 1.0517$ (error $5\cdot10^{-2}$), central $f' \approx 1.0017$ (error $1.7\cdot10^{-3}$), central $f'' \approx 1.0008$ (error $8\cdot10^{-4}$).

# 3. Finite-difference scheme for a linear BVP (slides 85 to 87)

## 3.1 The recipe

1. **Grid.** $x_i = a + i\,h$, $i = 0, 1, \dots, N$, $h = (b - a)/N$. The unknowns are $y_i \approx y(x_i)$: there are $N + 1$ of them, including the boundary values.
2. **Interior equations.** At each interior node insert the central formulas into the ODE. Every node gives **one linear equation** that couples $y_{i-1}$, $y_i$, $y_{i+1}$ (a **three-point stencil**).
3. **Boundary equations.** Turn each boundary condition into one more equation (section 4).
4. **Linear system.** Collect the $N + 1$ equations as $A\,\vec y = \vec b$ and solve (section 5).

The method is called **global**: all values are computed at once, not one after the other as in an IVP method.

## 3.2 General linear second-order ODE

For $p(x)\,y'' + q(x)\,y' + r(x)\,y = s(x)$ the equation at node $i$ is, after multiplying by $h^2$:
$$
p_i\,(y_{i+1} - 2y_i + y_{i-1}) + \frac{h}{2}\,q_i\,(y_{i+1} - y_{i-1}) + h^2 r_i\,y_i = h^2 s_i ,
$$
and sorted by unknowns:
$$
\boxed{\;
\underbrace{\Big(p_i - \frac h2 q_i\Big)}_{a_i} y_{i-1}
+ \underbrace{\big(-2p_i + h^2 r_i\big)}_{b_i} y_i
+ \underbrace{\Big(p_i + \frac h2 q_i\Big)}_{c_i} y_{i+1}
= h^2 s_i
\;}
$$
with $p_i = p(x_i)$ etc. **Bring every term to the left side before you read off $q$ and $r$**: for an equation written as $p\,y'' = (\dots)$, terms on the right change sign.

**Sanity checks on the coefficients:**

- For $q = 0$, $r = 0$ (pure $y'' = s$) the row is $1, -2, 1$.
- Without the first-derivative term the row is symmetric ($a_i = c_i$).
- If $p$ depends on $x$, every row has different numbers. **Evaluate $p$, $q$, $r$ at $x_i$** of that row, not at $x_{i\pm1}$.
- Diagonal dominance $|b_i| \ge |a_i| + |c_i|$ holds when $p > 0$, $r \le 0$ and $h\,|q|/2 < p$. Then the system is well behaved; a too coarse grid can destroy this.

## 3.3 Worked example (Dirichlet at the left, Neumann at the right)

$y'' = 2y$, $y(0) = 1$, $y'(1) = 0$, with $h = 0.5$ (nodes $x_0 = 0$, $x_1 = 0.5$, $x_2 = 1$).

Interior/node equation: $y_{i+1} - 2y_i + y_{i-1} = 2h^2 y_i = 0.5\,y_i$.

- Node 1: $y_0 - 2.5\,y_1 + y_2 = 0$ with $y_0 = 1$.
- Node 2 needs $y_3$, which is outside the grid. The condition $y'(1) = 0$ with the central formula gives $(y_3 - y_1)/(2h) = 0$, so $y_3 = y_1$ (section 4.2). Then: $2y_1 - 2.5\,y_2 = 0$.

Solving: $y_2 = 0.8\,y_1$ and $1 - 2.5\,y_1 + 0.8\,y_1 = 0$, so $y_1 = 0.5882$, $y_2 = 0.4706$. Exact solution $y = \cosh\big(\sqrt2(1 - x)\big)/\cosh\sqrt2$: $y(0.5) = 0.5787$, $y(1) = 0.4591$. Already 2.5 % accurate with only two unknowns.

# 4. Boundary conditions in a finite-difference scheme

## 4.1 Three types

| Type | Form at $x = a$ | Example |
|:--|:--|:--|
| **Dirichlet** (value) | $y(a) = \gamma$ | fixed temperature, clamped end, $y(1) = 1$ |
| **Neumann** (derivative) | $y'(a) = \gamma$ | insulated end ($\gamma = 0$), given heat flux |
| **Robin** (mixed) | $\alpha\,y(a) + \beta\,y'(a) = \gamma$ | heat loss by convection, $y'(0) = y(0)/2$ |

**Dirichlet** is easy: the value is known. Either use the row $1\cdot y_0 = \gamma$ in the matrix, or move the known value to the right-hand side and drop that unknown. Both give the same numbers.

**Neumann and Robin** contain $y'$ at the boundary. A central difference there needs a point **outside** the interval.

## 4.2 The ghost-point (fictitious node) trick

Add a ghost node $x_{-1} = a - h$ (or $x_{N+1} = b + h$ on the right). It is not part of the solution; it only exists to write the boundary derivative centrally.

**Step 1.** Write the boundary condition with the central formula and solve it for the ghost value. Left end, Robin condition $y'(a) = \beta\,y(a) + \gamma$:
$$
\frac{y_1 - y_{-1}}{2h} = \beta\,y_0 + \gamma
\quad\Rightarrow\quad
y_{-1} = y_1 - 2h\,(\beta\,y_0 + \gamma) .
$$

**Step 2.** Also write the **ODE** at the boundary node $i = 0$ (it holds there too). It contains $y_{-1}$. Substitute step 1. The result involves only $y_0$ and $y_1$:
$$
a_0\,y_{-1} + b_0\,y_0 + c_0\,y_1 = h^2 s_0
\;\Rightarrow\;
\big(b_0 - 2h\beta\,a_0\big)\,y_0 + \big(a_0 + c_0\big)\,y_1 = h^2 s_0 + 2h\gamma\,a_0 .
$$

At the **right** end the same steps give $y_{N+1} = y_{N-1} + 2h\,y'(b)$; the lecture example (slide 86, 87) does exactly this with $y'(5) = 3 \Rightarrow y_6 = y_4 + 6$.

**Why not simply a one-sided difference?** $y'(a) \approx (y_1 - y_0)/h$ is easier, but it is only $\mathcal O(h)$. One first-order equation spoils the $\mathcal O(h^2)$ accuracy of the whole solution. The ghost point keeps everything second order. (A second-order one-sided alternative is $y'(a) \approx (-3y_0 + 4y_1 - y_2)/(2h)$; it breaks the tridiagonal structure in that row.)

**Effect on the matrix.** For a Robin condition $y'(a) = \beta\,y(a)$ with $\beta > 0$ (heat leaving through the left end), the term $-2h\beta\,a_0$ makes the diagonal entry of row 0 even larger in magnitude than $b_0$, so the row stays diagonally dominant. A sign error in the ghost value usually shows up as a boundary row that is not.

## 4.3 Counting equations and unknowns

| | Count |
|:--|:-:|
| unknowns $y_0, \dots, y_N$ | $N + 1$ |
| ODE at interior nodes $i = 1, \dots, N-1$ | $N - 1$ |
| ODE at a Neumann/Robin node (ghost point eliminated) | 1 per such boundary |
| Dirichlet row ($y = \gamma$) | 1 per such boundary |

The total must be $N + 1$. If you get $N$ or $N + 2$, an equation is missing or a boundary node got two equations. This matches slide 85: "2 boundary + $(N - 1)$ interior equations for $N + 1$ values".

# 5. Assembling and solving $A\vec y = \vec b$ in Python

## 5.1 The structure of the matrix

Every row has at most three non-zero entries, on the diagonal and its two neighbours: the matrix is **tridiagonal**.
$$
\begin{pmatrix}
\tilde b_0 & \tilde c_0 & & & \\
a_1 & b_1 & c_1 & & \\
 & \ddots & \ddots & \ddots & \\
 & & a_{N-1} & b_{N-1} & c_{N-1}\\
 & & & 0 & 1
\end{pmatrix}
\begin{pmatrix} y_0\\ y_1\\ \vdots\\ y_{N-1}\\ y_N\end{pmatrix}
=
\begin{pmatrix} \tilde s_0\\ h^2 s_1\\ \vdots\\ h^2 s_{N-1}\\ \gamma_b\end{pmatrix}
$$
(first row: Robin/Neumann with ghost point eliminated; last row: Dirichlet).

## 5.2 Building it with a loop

```python
A = np.zeros((N + 1, N + 1))
rhs = np.zeros(N + 1)
for i in range(1, N):                 # interior rows
    A[i, i - 1] = p(x[i]) - h / 2 * q(x[i])
    A[i, i]     = -2 * p(x[i]) + h**2 * r(x[i])
    A[i, i + 1] = p(x[i]) + h / 2 * q(x[i])
    rhs[i] = h**2 * s(x[i])
# row 0: boundary condition at x = a (section 4); row N: boundary condition at x = b
y = np.linalg.solve(A, rhs)
```

Alternatives with the same result: `np.diag(main) + np.diag(lower, -1) + np.diag(upper, 1)` builds the matrix from three vectors.

## 5.3 Solving

| Function | When |
|:--|:--|
| `np.linalg.solve(A, b)` | general dense solver (Gaussian elimination / LU). The standard choice for a few hundred unknowns. |
| `np.linalg.inv(A) @ b` | works, but slower and less accurate. Slide 87 writes $Y = A^{-1}B$ as mathematics, **not** as an algorithm. |
| `scipy.linalg.solve_banded((1, 1), ab, b)` | tridiagonal (Thomas) algorithm, cost $\mathcal O(N)$ instead of $\mathcal O(N^3)$; for very fine grids. |
| Gauss-Seidel, relaxation (slide 85) | iterative; mainly for the huge sparse systems of PDEs. |

The sheet says "solve it using Matlab functions": in Python the counterpart of MATLAB's `A\b` is `np.linalg.solve(A, b)`.

**Checks after solving:**

- **Residual:** `np.max(np.abs(A @ y - b))` should be around $10^{-15}$.
- **Boundary values:** `y[-1]` must equal the Dirichlet value exactly; for the Robin end, $(y_1 - y_{-1})/(2h)$ with the ghost value must equal the prescribed combination.
- `LinAlgError: Singular matrix` means two rows are dependent or a row is all zeros: usually a forgotten boundary row.

# 6. The shooting method (slides 81 to 84), for orientation

The other way to solve a BVP: make it an IVP.

1. Guess the missing initial value $s$ (e.g. $y'(a) = s$).
2. Solve the IVP from $a$ to $b$ with any method (RK4, `solve_ivp`).
3. Measure the miss at the far end: $R(s) = y(b; s) - y_b$.
4. Find the root of $R(s)$ with the secant method,
$$
s_{k+1} = s_k - R(s_k)\,\frac{s_k - s_{k-1}}{R(s_k) - R(s_{k-1})} ,
$$
which needs two starting guesses (slide 84).

For a **linear** ODE, $R(s)$ is a straight line in $s$, so the secant method hits the exact root after **one** correction. Shooting is the natural choice for non-linear BVPs with a good IVP solver; finite differences are the natural choice for linear BVPs. Both should give the same curve, a useful cross-check.

# 7. The classical fourth-order Runge-Kutta method (lecture 9.9)

## 7.1 The scheme (slide 65)

$$
\boxed{\;
\begin{aligned}
k_1 &= f(t_n,\ y_n)\\
k_2 &= f\big(t_n + \tfrac h2,\ y_n + \tfrac h2\,k_1\big)\\
k_3 &= f\big(t_n + \tfrac h2,\ y_n + \tfrac h2\,k_2\big)\\
k_4 &= f\big(t_n + h,\ y_n + h\,k_3\big)\\
y_{n+1} &= y_n + \tfrac h6\,\big(k_1 + 2k_2 + 2k_3 + k_4\big)
\end{aligned}
\;}
$$

Four evaluations of $f$ per step; local error $\mathcal O(h^5)$, global error $\mathcal O(h^4)$ (slide 67).

## 7.2 What the four slopes mean (slide 66)

| Slope | Evaluated at time | at the point | built from |
|:-:|:-:|:--|:--|
| $k_1$ | $t_n$ | $y_n$ | the start (Euler slope) |
| $k_2$ | $t_n + h/2$ | $y_n + \tfrac h2 k_1$ | half a step with $k_1$ |
| $k_3$ | $t_n + h/2$ | $y_n + \tfrac h2 k_2$ | half a step with the **better** slope $k_2$ |
| $k_4$ | $t_n + h$ | $y_n + h\,k_3$ | a full step with $k_3$ |

Every predictor point starts again from $y_n$; only the slope used changes. The final slope is a weighted average with weights $\tfrac16, \tfrac26, \tfrac26, \tfrac16$ (sum 1, required for consistency).

**Connection with Simpson's rule.** If $f$ depends only on $t$, then $k_2 = k_3 = f(t_n + h/2)$ and the update is
$$
y_{n+1} - y_n = \frac h6\Big[f(t_n) + 4f(t_n + \tfrac h2) + f(t_n + h)\Big] \approx \int_{t_n}^{t_n + h} f\,dt ,
$$
which is exactly **Simpson's rule**, the same way Heun corresponds to the trapezoidal rule (week 8). That is where the weights 1, 2, 2, 1 come from.

## 7.3 Worked example by hand

$y' = -2y$, $y_0 = 1$, $h = 0.1$ (the running example of weeks 6 to 8):
$$
k_1 = -2,\quad k_2 = -2(1 - 0.1) = -1.8,\quad k_3 = -2(1 - 0.09) = -1.82,\quad k_4 = -2(1 - 0.182) = -1.636,
$$
$$
y_1 = 1 + \frac{0.1}{6}\,(-2 - 3.6 - 3.64 - 1.636) = 0.818733 .
$$
Exact: $e^{-0.2} = 0.818731$. Error $2.6\cdot10^{-6}$, compared with $1.3\cdot10^{-3}$ for Heun/midpoint ($0.82$) and $1.9\cdot10^{-2}$ for Euler ($0.8$). The factor $0.818733 = 1 + z + z^2/2 + z^3/6 + z^4/24$ at $z = -0.2$, the RK4 stability function from week 8, section 5.2.

## 7.4 RK4 for a system: the slopes are vectors

For $\vec y' = \vec f(t, \vec y)$ with $m$ components, every $k_j$ is a **vector** of length $m$. Compute **all components** of $k_1$ before any component of $k_2$, and so on (as in week 7, section 5.2).

In week 7 and 8 we wrote one line per component (`k1v`, `k1i`, ...). With NumPy arrays this is unnecessary: if `odefun` returns an array, the vector operations do all components at once.

```python
k1 = odefun(t[n], y[:, n])                     # array of length m
k2 = odefun(t[n] + h / 2, y[:, n] + h / 2 * k1)  # works for any m
```

This only works if `odefun` returns a **NumPy array**. If it returns a Python list, `h / 2 * k1` raises a `TypeError` (and `2 * k1` would repeat the list instead of doubling it). Wrap the result in `np.array(...)` or convert with `np.asarray(odefun(...))`.

# 8. Butcher tableaux (lecture 9.10, slides 68, 69)

## 8.1 Reading a tableau

An $s$-stage Runge-Kutta method is fully described by three sets of numbers, written as a table:
$$
\begin{array}{c|cccc}
c_1 & a_{11} & a_{12} & \cdots & a_{1s}\\
c_2 & a_{21} & a_{22} & \cdots & a_{2s}\\
\vdots & \vdots & & \ddots & \vdots\\
c_s & a_{s1} & a_{s2} & \cdots & a_{ss}\\ \hline
 & b_1 & b_2 & \cdots & b_s
\end{array}
\qquad
\begin{aligned}
k_i &= f\Big(t_n + c_i h,\ y_n + h\sum_{j} a_{ij}\,k_j\Big)\\
y_{n+1} &= y_n + h\sum_i b_i\,k_i
\end{aligned}
$$

- **$c_i$**: at which fraction of the step stage $i$ is evaluated.
- **row $i$ of $A$**: how the earlier slopes are combined for the predictor point of stage $i$.
- **$b_i$**: weights of the final average.

(The lecture puts the factor $h$ into $k_i$; then $y_{n+1} = y_n + \sum b_i k_i$. Same method, different bookkeeping.)

**Explicit** methods have $a_{ij} = 0$ for $j \ge i$ (strictly lower-triangular $A$): each stage uses only earlier stages. A non-zero entry on or above the diagonal makes the method **implicit**.

**Consistency conditions:** $\sum_i b_i = 1$ and $\sum_j a_{ij} = c_i$ (each row sums to its $c$, slide 69).

## 8.2 The methods of the lecture as tableaux

$$
\underset{\text{Forward Euler}}{
\begin{array}{c|c} 0 & \\ \hline & 1 \end{array}}
\qquad
\underset{\text{Midpoint (RK2)}}{
\begin{array}{c|cc} 0 & & \\ \tfrac12 & \tfrac12 & \\ \hline & 0 & 1 \end{array}}
\qquad
\underset{\text{Heun (RK2)}}{
\begin{array}{c|cc} 0 & & \\ 1 & 1 & \\ \hline & \tfrac12 & \tfrac12 \end{array}}
\qquad
\underset{\text{classical RK4}}{
\begin{array}{c|cccc} 0 & & & & \\ \tfrac12 & \tfrac12 & & & \\ \tfrac12 & 0 & \tfrac12 & & \\ 1 & 0 & 0 & 1 & \\ \hline & \tfrac16 & \tfrac13 & \tfrac13 & \tfrac16 \end{array}}
$$

Implicit examples: backward Euler is $\begin{array}{c|c} 1 & 1\\ \hline & 1\end{array}$, the trapezoidal method is $\begin{array}{c|cc} 0 & 0 & 0\\ 1 & \tfrac12 & \tfrac12\\ \hline & \tfrac12 & \tfrac12\end{array}$.

**How to use this:** write any scheme as a tableau and check the two consistency conditions, or go the other way: a tableau and the general formula above are all you need to code a method. A generic RK solver needs only `A`, `b`, `c` as arrays.

## 8.3 Order barriers

| Stages $s$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|:--|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| max. order of an explicit RK method | 1 | 2 | 3 | 4 | 4 | 5 | 6 |

Up to four stages you get order = number of stages; beyond that you pay extra stages for each order (slide 71). This is why RK4 is the classical "sweet spot". Implicit methods can reach order $2s$ with $s$ stages (slide 69).

# 9. Writing your own solver with the `solve_ivp` interface

## 9.1 The right-hand-side function

`solve_ivp` expects a function with the signature **`fun(t, y)`**, where `y` is a 1D array of the current values and the return value is a 1D array (or list) of the derivatives, in the same order. Writing your own solver with the **same** interface means: one `odefun`, two solvers, guaranteed to solve the same problem.

```python
def odefun(t, y):
    y1, y2 = y                         # unpack the state (order = order of y0!)
    return np.array([f1(t, y1, y2),    # dy1/dt
                     f2(t, y1, y2)])   # dy2/dt
```

`t` must be in the signature even if the system is autonomous and `t` is never used.

## 9.2 Lambda (anonymous) functions

A `lambda` is a one-expression function without a name:
```python
odefun = lambda t, y: np.array([y[1], -k * y[0]])
```
is the same as a `def` returning that array. Lambdas are handy for short right-hand sides; for anything with intermediate variables, `def` with comments is clearer.

**Parameters in the function.** `odefun` uses `R`, `L`, `C` without having them as arguments. Python looks them up in the surrounding (global) scope **at the time of the call**. So changing `R` after defining `odefun` changes the result, which is convenient in a loop over parameters but a source of confusion. Alternative: `solve_ivp(..., args=(R,))` with `def odefun(t, y, R)` (week 8); your own solver would then need an `args` parameter too.

## 9.3 The output layout: one row per variable

`solve_ivp` returns `sol.y` with shape `(m, N)`: **row** $k$ = variable $k$, **column** $n$ = time $t_n$. Mimic this in your own solver:

```python
y = np.zeros((len(y0), len(tspan)))   # m x N
y[:, 0] = y0                           # first column = initial state
...
y[:, n + 1] = y[:, n] + ...            # whole column at once
```

Then `i, v = y` unpacks the rows, exactly as `i, v = sol.y`.

## 9.4 Calling conventions side by side

| | own solver | `solve_ivp` |
|:--|:--|:--|
| call | `tout, y = rk4(odefun, tspan, y0)` | `sol = solve_ivp(odefun, [t0, tfinal], y0, t_eval=tspan)` |
| time argument | **all** output times (grid = steps) | only the **interval**; `t_eval` = output times |
| step size | fixed, $h$ = spacing of `tspan` | chosen automatically |
| result | tuple `(tout, y)` | object with `sol.t`, `sol.y`, `sol.nfev`, `sol.success` |

## 9.5 `np.arange` and floating point

`np.arange(t0, tfinal + h, h)` is the usual idiom for "from $t_0$ to $t_{final}$ inclusive". Because $0.01$ is not exact in binary, the number of points can in rare cases be one too many (last point slightly beyond `tfinal`). Check `len(tspan)` and `tspan[-1]`; `np.linspace(t0, tfinal, N + 1)` avoids the issue. Inside the solver, compute the step as `tspan[n+1] - tspan[n]` so it works for any grid.

# 10. RK45: embedded pairs and adaptive step size (lecture slide 67)

Week 8 introduced `solve_ivp(method="RK45")` as a black box. Here is what happens inside.

## 10.1 Embedded Runge-Kutta pair

The **Dormand-Prince** method computes, from **one** set of slopes $k_1, \dots, k_7$, **two** results:
$$
y_{n+1} = y_n + h\sum b_i k_i \quad(\text{order 5}),\qquad
\hat y_{n+1} = y_n + h\sum \hat b_i k_i \quad(\text{order 4}) .
$$
Same $c_i$ and $a_{ij}$, two rows of weights in the tableau. The difference
$$
\text{err} = \|y_{n+1} - \hat y_{n+1}\|
$$
estimates the local error **almost for free** (no extra evaluations of $f$). The 5th-order result is used to continue ("local extrapolation"), the 4th-order one only for the error estimate. That is the meaning of "5(4)".

Because the last stage $k_7$ is evaluated at the new point $(t_{n+1}, y_{n+1})$, it can be reused as $k_1$ of the next step (**FSAL**, "first same as last"): 6 new evaluations per accepted step.

## 10.2 Step size control

For each component a tolerance scale is formed, $\text{sc} = \text{atol} + \text{rtol}\cdot|y|$, and the error is normalised: $E = \text{RMS}(\text{err}/\text{sc})$.

- $E \le 1$: step **accepted**.
- $E > 1$: step **rejected** and repeated with a smaller $h$.
- In both cases the next step size is
$$
h_{new} = h\cdot \min\Big(f_{max},\ \max\big(f_{min},\ 0.9\cdot E^{-1/5}\big)\Big) ,
$$
because the local error of the order-4 estimate scales like $h^5$. The safety factor 0.9 and the limits ($f_{min} \approx 0.2$, $f_{max} \approx 10$) avoid oscillating step sizes.

Consequences you can see in practice:

- The step size is **small** where the solution changes fast and **large** where it is smooth.
- `sol.nfev` (number of evaluations of $f$) measures the cost; compare it with $4N$ for your fixed-step RK4.
- `rtol`, `atol` control the **local** error per step, not the global error. The defaults ($10^{-3}$, $10^{-6}$) are loose: the result can be **less accurate** than a fixed-step RK4 with modest $h$, even though RK45 has the higher order.
- **`t_eval` does not set the step size.** The output values at the requested times are obtained by interpolation (a built-in "dense output" polynomial). A plot with markers at `t_eval` therefore does not show the solver's actual steps; those are available without `t_eval` in `sol.t`.

## 10.3 Fixed step versus adaptive step

| | fixed-step RK4 | adaptive RK45 |
|:--|:--|:--|
| you control | $h$ | tolerance |
| error | unknown, check by halving $h$ | estimated in every step |
| cost | exactly $4N$ evaluations | depends on the problem |
| best for | teaching, uniform output grids, smooth problems | general use, solutions with fast and slow phases |

# 11. Measuring the order of a method

If the global error behaves like $e(h) \approx K h^p$, two runs with $h$ and $h/2$ give
$$
\frac{e(h)}{e(h/2)} \approx 2^p
\qquad\Longrightarrow\qquad
p_{obs} = \log_2\frac{e(h)}{e(h/2)} .
$$

| Method | expected ratio when $h$ is halved |
|:--|:-:|
| Euler | 2 |
| midpoint, Heun, central finite differences | 4 |
| RK4 | 16 |

**How to measure $e(h)$:** the maximum difference to an exact solution on the common grid points. For a linear system $\vec y' = A\vec y$ the exact solution is $e^{At}\vec y_0$ (`scipy.linalg.expm`, used in week 8). For linear BVPs with variable coefficients, exact solutions often involve special functions (`scipy.special`); if none is available, use a run with a much smaller $h$ as reference.

**When the observed order is wrong:**

- lower than expected: a first-order boundary formula (section 4.2), a wrong stage (e.g. `k3` built from `k1`), or the time argument of a stage evaluated at the wrong point;
- the ratio stops improving at very small $h$: round-off has taken over (errors near $10^{-12}$ or below);
- the ratio is erratic at large $h$: the step is not yet in the asymptotic range (or near the stability limit).

# Self-check before you start

1. Why can't you start RK4 at $x = 0$ for a BVP with conditions at $x = 0$ and $x = 1$? *(One of $y(0)$, $y'(0)$ is not given.)*
2. What is the error order of $(y_{i+1} - y_{i-1})/(2h)$, and why is it better than the forward difference? *(Second order: the $h^2$ terms of the forward and backward Taylor series cancel.)*
3. For $(1 + x)y'' + y' - 8y = 0$, what are $p$, $q$, $r$? *($p = 1 + x$, $q = 1$, $r = -8$; all terms moved to the left.)*
4. How many equations does a grid with $N = 10$ intervals need, and where does the ghost value disappear to? *(11; it is eliminated with the boundary condition and the ODE at the boundary node.)*
5. In RK4, from which point does the predictor for $k_3$ start, and with which slope? *(From $y_n$, half a step with $k_2$.)*
6. What does the row $c_i$, $a_{i1}, \dots$ of a Butcher tableau tell you? *(Time and predictor point of stage $i$.)*
7. What shape must the output `y` of your `rk4` have for two ODEs and 101 time points? *(`(2, 101)`: one row per variable.)*
8. Does `t_eval=tspan` make `solve_ivp` use the step size $h$? *(No; it only chooses where the interpolated output is reported.)*
9. Your RK4 error drops by a factor 4 when $h$ is halved. What is likely wrong? *(A stage is computed wrongly, so the method is only second order.)*
