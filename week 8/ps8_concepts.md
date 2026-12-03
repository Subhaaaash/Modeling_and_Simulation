---
title: "Modeling and Simulation: Concept Sheet for Problem Sheet 8"
subtitle: "Circuits with a source, Heun's method, solve_ivp and stability regions (WS 2026/27)"
author: "Subhash"
---

This sheet adds only the **new** ideas you need for problem sheet 8. Ideas that the earlier concept sheets already explain are **not repeated**. Here is where to find them:

| Already covered | Where |
|:--|:-:|
| The five-step workflow (abstraction, model, discretization, programming, interpretation) | week 5, section 5 |
| Forward Euler, programming pattern (grid, arrays, loop) | week 5, sections 7, 9 |
| Circuit elements, Kirchhoff's laws, sign conventions, state variables | week 6, section 1 |
| A circuit as a system of two first-order ODEs, matrix form | week 6, section 2 |
| Test equation $y' = \lambda y$, amplification factor, A-stability, eigenvalues of systems | week 6, section 6 |
| Under-, critically and overdamped oscillations, $\alpha$, $\omega_0$, $\omega_d$ | week 6, section 7 |
| Verification, validation, plausibility | week 6, section 9 |
| RK2 midpoint method, $k$-vectors for systems, order and cost table | week 7, section 5 |
| Energy factor per step for oscillators ($\operatorname{Re}\lambda = 0$) | week 7, section 6 |

**New in this sheet:**

| Exercise part | New concepts | Section |
|:--|:--|:-:|
| 1(a), (b) | a circuit with a DC source and a switch, KCL at a node, parallel branches, initial and final values | 1 |
| 1(b), (e) | the parallel RLC circuit: damping rate, critical resistance, step response formulas | 2 |
| 1(c), (d) i | Heun's method (lecture 9.8): derivation, predictor-corrector, systems | 3 |
| 1(d) ii | `scipy.integrate.solve_ivp` | 4 |
| 1(d) iii | a $2\times3$ grid of subplots | 6 |
| 2(a) | the stability function $R(z)$ of a Runge-Kutta method, stability region in the complex plane | 5 |
| 2(b) | plotting a stability region with a grid, `imshow` and `contour` | 6 |

Slide numbers refer to the lecture *Part 3: Continuous models: Ordinary differential equations*, sections 9.3 and 9.8 to 9.11. The rest of that lecture (Verlet, boundary value problems, optimization) is not needed for this sheet; a short orientation is in section 7.

# 1. Circuits with a source and a switch

## 1.1 What is new compared with week 6

In week 6 the circuit had **no source**: the energy stored in $L$ and $C$ at $t = 0$ simply died away. Now a DC source $u$ is switched on at $t = 0$. The circuit is driven to a new **steady state**, and the response on the way there is called the **step response**.

Mathematically the source adds a **constant term** to the right-hand side: the system becomes $\vec x' = A\vec x + \vec b$ instead of $\vec x' = A\vec x$ (inhomogeneous, lecture slide "linear ODE"). All numerical methods work unchanged: the constant simply appears inside $f$.

## 1.2 Nodes and parallel branches: Kirchhoff's current law

Elements that are connected **between the same two nodes** are in **parallel**. They have the **same voltage**. Elements in a single path are in **series** and carry the **same current**.

At a node, **KCL**: the sum of the currents flowing in equals the sum of the currents flowing out (slide 8: $\sum_l I_l = 0$). Example: a node $N$ fed by $i_L$ with a resistor and a capacitor to ground:
$$
i_L = i_R + i_C = \frac{v}{R} + C\,\frac{dv}{dt} .
$$

**How to choose the equations.** One equation per energy-storing element:

| State variable | Comes from | Equation you solve for |
|:--|:--|:--|
| capacitor voltage $v_C$ | **KCL** at the node where the capacitor sits | $C\,\dfrac{dv_C}{dt} =$ (current into the capacitor) |
| inductor current $i_L$ | **KVL** around a loop through the inductor | $L\,\dfrac{di_L}{dt} =$ (voltage across the inductor) |

Resistor quantities ($v_R$, $i_R$) are **not** state variables. Express them with Ohm's law in terms of $v_C$ and $i_L$.

## 1.3 Initial values and final values

**At $t = 0^+$ (just after switching):** capacitor voltages and inductor currents cannot jump (that would need infinite current or voltage). So they keep their values from before: $v_C(0) = v_{C0}$, $i_L(0) = i_{L0}$. Other quantities **can** jump, e.g. $v_L(0^+) = u - v_C(0) = u$.

**At $t \to \infty$ (DC steady state):** nothing changes any more, so all derivatives are zero:

- $\dfrac{dv_C}{dt} = 0 \Rightarrow i_C = 0$: the capacitor acts like an **open circuit**;
- $\dfrac{di_L}{dt} = 0 \Rightarrow v_L = 0$: the inductor acts like a **short circuit** (a wire).

Setting the right-hand side of the ODE system to zero gives the steady state directly. This is the single most useful plausibility check for 1(e).

**Worked example.** Source $u = 10$ V, inductor in series, then $R = 2\ \Omega$ parallel to $C$. Final state: inductor = wire, capacitor = open, so $v = u = 10$ V and $i_L = i_R = 10/2 = 5$ A.

# 2. The parallel RLC circuit

## 2.1 One second-order equation

Differentiate the KCL equation once and insert $L\,\dot i_L = u - v$:
$$
C\,\ddot v + \frac{1}{R}\,\dot v + \frac{1}{L}\,(v - u) = 0
\quad\Longleftrightarrow\quad
\ddot v + 2\alpha\,\dot v + \omega_0^2\,v = \omega_0^2\,u ,
$$
with
$$
\alpha = \frac{1}{2RC}, \qquad \omega_0 = \frac{1}{\sqrt{LC}} .
$$

This is the same equation as in week 6, section 7, so the same three cases appear. **Watch the direction:** in the **series** circuit $\alpha = R/(2L)$, a **larger** $R$ damps **more**. In the **parallel** circuit $\alpha = 1/(2RC)$, a **larger** $R$ damps **less** (a very large $R$ is almost an open circuit, so no current is wasted in it).

**Critical resistance** ($\alpha = \omega_0$):
$$
R_{crit} = \frac{1}{2}\sqrt{\frac{L}{C}} .
$$
$R < R_{crit}$: overdamped. $R = R_{crit}$: critically damped. $R > R_{crit}$: underdamped.

## 2.2 Step response from rest

For $v(0) = 0$ and $\dot v(0) = 0$ (which holds when $v_{C0} = 0$ and $i_{L0} = 0$):

| Case | $v(t)$ |
|:--|:--|
| underdamped | $u\left[1 - e^{-\alpha t}\left(\cos\omega_d t + \dfrac{\alpha}{\omega_d}\sin\omega_d t\right)\right]$, $\ \omega_d = \sqrt{\omega_0^2 - \alpha^2}$ |
| critically damped | $u\left[1 - (1 + \alpha t)\,e^{-\alpha t}\right]$ |
| overdamped | $u\left[1 - \dfrac{s_2 e^{s_1 t} - s_1 e^{s_2 t}}{s_2 - s_1}\right]$, $\ s_{1,2} = -\alpha \pm\sqrt{\alpha^2 - \omega_0^2}$ |

Numbers you can read off a plot and check against these formulas:

- **Underdamped:** the first maximum is at $t_p = \pi/\omega_d$, and the overshoot is $v_{max} - u = u\,e^{-\alpha\pi/\omega_d}$.
- **Critically damped:** the fastest approach to the final value **without** overshoot.
- **Overdamped:** the slow root $s_1$ (closest to 0) decides how long it takes. The time constant is $\tau = 1/|s_1|$; after $5\tau$ the remaining deviation is below 1 %.

The eigenvalues of the system matrix are exactly $s_{1,2}$ (complex $-\alpha \pm i\omega_d$ in the underdamped case). They are also what decides the numerical stability (section 5.4).

# 3. Heun's method, second-order explicit Runge-Kutta (lecture 9.8)

## 3.1 Idea

The trapezoidal method (week 6) averages the slope at the start and at the end of a step:
$$
y_{n+1} = y_n + \frac h2\Big[f(t_n, y_n) + f(t_{n+1}, \underbrace{y_{n+1}}_{\text{unknown}})\Big] .
$$
That makes it implicit. Heun's idea: replace the unknown $y_{n+1}$ inside $f$ by a **forward Euler prediction**. Then everything is known:
$$
\boxed{\;
\begin{aligned}
k_1 &= f(t_n,\ y_n) && \text{slope at the start}\\
k_2 &= f(t_n + h,\ y_n + h\,k_1) && \text{slope at the predicted end point}\\
y_{n+1} &= y_n + \frac h2\,(k_1 + k_2) && \text{average slope}
\end{aligned}
\;}
$$

This is a **predictor-corrector** method: forward Euler predicts, the trapezoidal rule corrects. It is explicit, needs two evaluations of $f$ per step, and is second order (local error $\mathcal O(h^3)$, global error $\mathcal O(h^2)$).

## 3.2 Why it is second order (slides 60, 61)

Taylor: $y(t+h) = y + h\,y' + \frac{h^2}{2}y'' + \mathcal O(h^3)$, and by the chain rule $y'' = f_t + f_y\,f$. Expanding $k_2$ in two variables:
$$
k_2 = f(t + h,\ y + hf) = f + h\,f_t + h\,f_y\,f + \mathcal O(h^2) .
$$
So $\frac h2(k_1 + k_2) = h f + \frac{h^2}{2}(f_t + f_y f) + \mathcal O(h^3)$, which matches the Taylor series up to $h^2$. The first neglected term is of order $h^3$.

The general construction (slides 70, 71) gives the conditions $a + b = 1$, $b\alpha = b\beta = \tfrac12$ for a two-stage scheme. Heun is $a = b = \tfrac12$, $\alpha = \beta = 1$. The midpoint method (week 7) is $a = 0$, $b = 1$, $\alpha = \beta = \tfrac12$.

## 3.3 Heun for a system of two ODEs

Exactly as for the midpoint method (week 7, section 5.2): compute **all** components of $k_1$, then the **predicted point** for all variables, then all components of $k_2$:

```python
k1v = f_v(v[n], i[n]);       k1i = f_i(v[n], i[n])          # 1. slopes at the start
v_p = v[n] + h * k1v;        i_p = i[n] + h * k1i           # 2. predictor (full Euler step!)
k2v = f_v(v_p, i_p);         k2i = f_i(v_p, i_p)            # 3. slopes at the predicted end
v[n + 1] = v[n] + 0.5 * h * (k1v + k2v)                     # 4. corrector
i[n + 1] = i[n] + 0.5 * h * (k1i + k2i)
```

**Differences to the midpoint method, the usual mix-ups:**

| | Midpoint (9.7) | Heun (9.8) |
|:--|:--|:--|
| predictor step | **half** step, $y_n + \tfrac h2 k_1$ | **full** step, $y_n + h\,k_1$ |
| time of $k_2$ | $t_n + h/2$ | $t_n + h$ |
| update | $y_n + h\,k_2$ | $y_n + \tfrac h2(k_1 + k_2)$ |

## 3.4 Worked example by hand

$y' = -2y$, $y_0 = 1$, $h = 0.1$ (same as week 6 and week 7):
$$
k_1 = -2y_n,\quad y_p = y_n + 0.1\,k_1 = 0.8\,y_n,\quad k_2 = -1.6\,y_n,\quad
y_{n+1} = y_n + 0.05\,(-3.6\,y_n) = 0.82\,y_n .
$$

This is the **same** factor 0.82 as the midpoint method, so the table of week 7, section 5.3 applies ($y(0.3) \approx 0.5514$, exact 0.5488). For **linear** problems with constant coefficients all two-stage second-order RK methods give the same numbers, because they all reproduce $1 + z + z^2/2$ (section 5.2). For non-linear $f$ or time-dependent sources they differ slightly, but both remain second order.

**Checking the order in a program.** Halve $h$ and compare with an exact solution: for a second-order method the maximum error must drop by a factor of about $2^2 = 4$.

# 4. `scipy.integrate.solve_ivp`

`solve_ivp` is SciPy's general solver for initial value problems $\vec y' = \vec f(t, \vec y)$. You give it the right-hand side; it chooses the step sizes itself.

```python
from scipy.integrate import solve_ivp

def rhs(t, y, R):                 # signature: t first, then the state vector, then extra parameters
    v, iL = y
    return [(iL - v / R) / C, (u - v) / L]

t = np.linspace(0, 600, 30001)    # the times at which you want the result
sol = solve_ivp(rhs, (0, 600), [vC0, iL0], method="RK45", t_eval=t,
                args=(R,), rtol=1e-8, atol=1e-10)
v_ivp, iL_ivp = sol.y             # sol.y has shape (2, len(t)): one ROW per variable
```

| Argument | Meaning |
|:--|:--|
| `fun` | right-hand side, **`fun(t, y, ...)`** (time first!), returns a list/array with one entry per variable |
| `t_span` | `(t_start, t_end)` |
| `y0` | initial values, in the same order as the variables in `fun` |
| `method` | `"RK45"` (default, explicit adaptive Runge-Kutta of order 5(4)); `"Radau"`, `"BDF"` are implicit methods for stiff problems |
| `t_eval` | output times. **Without it** you only get the solver's own (irregular) step points |
| `args` | tuple of extra parameters passed to `fun`, e.g. `args=(R,)` (note the comma) |
| `rtol`, `atol` | relative and absolute error tolerance. Defaults $10^{-3}$ and $10^{-6}$ are coarse |

**What RK45 does.** In each step it computes a 4th- and a 5th-order Runge-Kutta result from the same slopes (Dormand-Prince). Their difference estimates the error; if it is too large the step is repeated with a smaller $h$, if it is very small the next step is larger (the "intelligent adaptive step size" from slide 67).

**Typical mistakes.**

- `fun(y, t)`: wrong argument order (that is the convention of the older `odeint`).
- Forgetting `t_eval`, then plotting `sol.y` against your own `t`: the lengths differ.
- Using `sol.y[:, 0]` for the first variable. That is the state at the **first time**. The first **variable** is `sol.y[0]`.
- Checking `sol.success` is good practice; `sol.message` says why it failed.
- With default tolerances, `solve_ivp` can be **less** accurate than your own fixed-step method with small $h$. If you use it as a reference for verification, tighten `rtol`/`atol`.

# 5. Stability regions of Runge-Kutta methods (lecture 9.3)

## 5.1 Stability function $R(z)$

Apply a one-step method to the Dahlquist equation $y' = \lambda y$ (week 6, section 6). Every Runge-Kutta method turns it into
$$
y_{n+1} = R(z)\,y_n, \qquad z = h\lambda \in \mathbb C ,
$$
so $y_n = R(z)^n\,y_0$. The lecture calls $R(z)$ the stability function (week 6 called it $G$). The **stability region** is (slide 40)
$$
S = \{\,z \in \mathbb C : |R(z)| < 1\,\} .
$$

**Recipe to find $R(z)$:** insert $f(t, y) = \lambda y$ into each stage and write everything as a multiple of $y_n$, replacing $h\lambda$ by $z$.

*Example, forward Euler (slide 41):* $y_{n+1} = y_n + h\lambda y_n = (1 + z)\,y_n$, so $R(z) = 1 + z$.

## 5.2 Explicit RK methods give polynomials

Every explicit Runge-Kutta method gives a **polynomial** $R(z)$. A method of order $p$ matches the exact factor $e^z$ up to $z^p$:

| Method | $R(z)$ | real interval of $S$ |
|:--|:--|:-:|
| exact | $e^z = 1 + z + \tfrac{z^2}{2} + \tfrac{z^3}{6} + \dots$ | $(-\infty, 0)$ |
| Forward Euler | $1 + z$ | $(-2, 0)$ |
| any 2-stage RK of order 2 (midpoint, Heun) | $1 + z + \tfrac{z^2}{2}$ | $(-2, 0)$ |
| RK4 | $1 + z + \tfrac{z^2}{2} + \tfrac{z^3}{6} + \tfrac{z^4}{24}$ | $\approx(-2.79, 0)$ |
| Backward Euler (implicit) | $\dfrac{1}{1 - z}$ | $(-\infty, 0)$ |
| Trapezoidal (implicit) | $\dfrac{1 + z/2}{1 - z/2}$ | $(-\infty, 0)$ |

**Consequence:** a polynomial grows without limit for large $|z|$, so the stability region of an explicit method is always a **bounded** set. **No explicit Runge-Kutta method is A-stable.** Only implicit methods (rational $R(z)$) can be.

## 5.3 From $|R(z)| < 1$ to a region in the plane

Write $z = x + i\,y$ and compute $|R|^2 = (\operatorname{Re}R)^2 + (\operatorname{Im}R)^2$. The condition $|R|^2 < 1$ is then an inequality in the two real numbers $x$, $y$.

*Example, Euler:* $|1 + x + iy|^2 = (1 + x)^2 + y^2 < 1$: the inside of the circle with centre $(-1, 0)$ and radius 1.

**How to describe the region in words (what an exam answer needs):**

1. **Real axis** ($y = 0$, real $\lambda$, pure decay): solve $|R(x)| < 1$, a 1D inequality.
2. **Imaginary axis** ($x = 0$, undamped oscillation): compute $|R(iy)|^2$. If it is $> 1$ for $y \ne 0$, the method slowly amplifies oscillations (week 7, section 6.2).
3. **A few special points** (e.g. the centre line $x = -1$), and symmetry: $R$ has real coefficients, so $|R(\bar z)| = |R(z)|$ and $S$ is **symmetric about the real axis**.

## 5.4 Using the region: the step size limit

For a system $\vec x' = A\vec x + \vec b$ the method is stable when $h\lambda_k \in S$ for **every** eigenvalue $\lambda_k$ of $A$ (week 6, section 6.3). For real negative eigenvalues and a method with real interval $(-2, 0)$:
$$
h < \frac{2}{|\lambda_{max}|} .
$$
The **largest** $|\lambda|$ (the fastest process) sets the limit, even if you are only interested in the slow part of the solution. Systems with very different $|\lambda|$ are called **stiff**; for them implicit methods (or `solve_ivp(..., method="Radau")`) are better.

*Example:* $\lambda = -40$: forward Euler and Heun need $h < 0.05$. RK4 allows $h < 2.79/40 \approx 0.07$, backward Euler any $h$.

# 6. Plotting: subplot grids and stability regions

## 6.1 A $2\times3$ grid

```python
fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex=True)   # axes has shape (2, 3)
for col, R in enumerate(R_values):
    axes[0, col].plot(t, v_heun, label="Heun")                # row 0: voltage
    axes[0, col].plot(t, v_ivp, "--", label="solve_ivp")
    axes[1, col].plot(t, i_heun, label="Heun")                # row 1: current
    ...
fig.tight_layout()
```

- `axes[row, col]` addresses one panel. With `plt.subplot(2, 3, k)` (the older style) the panels are numbered $k = 1 \dots 6$ row by row.
- When two curves lie exactly on top of each other, draw the first **thick and solid** and the second **thin and dashed** in another colour, otherwise the reader cannot see that both are there.
- A dotted horizontal line at the expected final value (`ax.axhline`) makes the plausibility check visible in the plot.

## 6.2 Plotting a region $\{z : |R(z)| < 1\}$

The sample code from PANDA tests every point of a grid and stores 1 (stable) or 0 (unstable) in an array, then shows the array as an image:

```python
x = np.linspace(-4, 4, 401); y = np.linspace(-4, 4, 401)
z = np.zeros((len(y), len(x)))          # rows = y, columns = x
for i in range(len(x)):
    for j in range(len(y)):
        if abs_R(x[i], y[j]) < 1:
            z[j, i] = 1                  # note the order: z[row = y index, column = x index]
plt.imshow(z, extent=[x[0], x[-1], y[0], y[-1]], origin='lower', aspect='equal')
```

- **`origin='lower'`**: without it, row 0 is drawn at the top and the picture is upside down.
- **`aspect='equal'`**: circles must look round (as in week 7).
- The same array without loops: `X, Y = np.meshgrid(x, y); Z = X + 1j*Y; stable = np.abs(R(Z)) < 1`. Python handles complex numbers directly (`1j` is the imaginary unit), which is a good cross-check of a hand-derived real formula.
- **`plt.contour(X, Y, abs_R(X, Y), levels=[1])`** draws only the boundary curve $|R| = 1$. It is the easiest way to show the boundary of one method on top of another method's region.

# 7. The rest of the lecture, for orientation

These topics are in the same slides but are not used in problem sheet 8:

| Lecture section | Key idea in one line |
|:--|:--|
| 9.9 RK4 | four slopes, weights $\tfrac16(1, 2, 2, 1)$, global error $\mathcal O(h^4)$; stability function in section 5.2 |
| 9.11 Higher order | for error $\delta$ the number of steps grows like $\delta^{-1/p}$ (week 7, section 5.4) |
| 9.12 Verlet | $y_{i+1} = 2y_i - y_{i-1} + h^2 f$ for $y'' = f$, two-step, not self-starting; velocity Verlet is self-starting |
| 10 Boundary value problems | shooting: guess the missing initial value and correct it with Newton/secant; or finite differences, which give a linear system $A\vec y = \vec b$ |
| 11 Optimization | Newton on $f'$, gradient descent $\vec x_{i+1} = \vec x_i - \gamma\nabla f$, genetic algorithms |

# Self-check before you start

1. Which law gives the ODE for the capacitor voltage, and which the ODE for the inductor current? *(KCL at the capacitor's node; KVL around a loop through the inductor.)*
2. What do $L$ and $C$ act like in the DC steady state? *(Wire and open circuit.)*
3. In a parallel RLC circuit, does a larger $R$ give more or less damping? *(Less: $\alpha = 1/(2RC)$.)*
4. In Heun's method, how far does the predictor step go, and at which time is $k_2$ evaluated? *(A full step $h$; at $t_n + h$.)*
5. What does `sol.y[1]` contain after `solve_ivp(rhs, ..., [v0, i0], t_eval=t)`? *(The inductor current at all times in `t`.)*
6. Why can no explicit Runge-Kutta method be A-stable? *($R(z)$ is a polynomial, so $|R(z)| \to \infty$ for large $|z|$.)*
7. For $\lambda = -10$, what is the largest stable step size for Heun's method? *($h < 0.2$.)*
