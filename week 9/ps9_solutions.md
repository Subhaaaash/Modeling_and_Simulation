---
title: "Modeling and Simulation: Problem Sheet 9"
subtitle: "High-order Runge-Kutta and finite-difference methods for the solution of ODEs (WS 2026/27)"
author: "Subhash"
---

Slide references point to the lecture *Part 3: Continuous models: Ordinary differential equations*, sections 9.9, 9.10 and 10.2. The background is in the concept sheets: `week 9/ps9_concepts.md` (central differences, finite-difference scheme, ghost points, RK4, Butcher tableaux, the `solve_ivp` interface, RK45), `week 8/ps8_concepts.md` (`solve_ivp` basics, stability regions) and `week 6/ps6_concepts.md` (series RLC circuit, damping cases).

**Files to submit** (rename `MATRNR` to your matriculation number):

1. `ps9_ex1_MATRNR.pdf`: the hand-written derivation of exercise 1 (sections 1.1 to 1.4 below, copied onto paper and photographed).
2. `ps9_ex1_MATRNR.ipynb`: the program of exercise 1.
3. `ps9_ex2_MATRNR.ipynb`: the program of exercise 2.

# Exercise 1: Finite differences for a boundary value problem

$$
(1 + x)\,y'' = -y' + 8y, \qquad y'(0) = \frac{y(0)}{2}, \qquad y(1) = 1, \qquad 0 \le x \le 1 .
$$

## 1.1 Classification

- **Second order, linear, homogeneous**, with a **variable coefficient** $1 + x$ in front of $y''$.
- It is a **boundary value problem**: one condition at $x = 0$, one at $x = 1$ (concept sheet, section 1). At $x = 0$ the condition is of **Robin** type (it links $y$ and $y'$), at $x = 1$ of **Dirichlet** type.
- In the standard form $p\,y'' + q\,y' + r\,y = 0$ (all terms on the left):
$$
p(x) = 1 + x, \qquad q = 1, \qquad r = -8 .
$$

## 1.2 Grid and difference formulas

Grid: $x_i = i\,h$, $i = 0, 1, \dots, N$ with $h = 1/N$. The program uses $h = 0.1$, $N = 10$ (this grid reproduces figure 1 of the sheet, $y(0) \approx 0.18$). Unknowns $y_i \approx y(x_i)$.

Central differences (slide 29), both with error $\mathcal O(h^2)$:
$$
y'(x_i) \approx \frac{y_{i+1} - y_{i-1}}{2h}, \qquad
y''(x_i) \approx \frac{y_{i+1} - 2y_i + y_{i-1}}{h^2} .
$$

## 1.3 Discretised ODE at node $i$

Insert into $(1 + x_i)\,y'' + y' - 8y = 0$:
$$
(1 + x_i)\,\frac{y_{i+1} - 2y_i + y_{i-1}}{h^2} + \frac{y_{i+1} - y_{i-1}}{2h} - 8y_i = 0 .
$$
Multiply by $h^2$ and sort by unknowns:
$$
\boxed{\;
\underbrace{\Big[(1 + x_i) - \frac h2\Big]}_{a_i}\,y_{i-1}
+ \underbrace{\Big[-2(1 + x_i) - 8h^2\Big]}_{b_i}\,y_i
+ \underbrace{\Big[(1 + x_i) + \frac h2\Big]}_{c_i}\,y_{i+1} = 0
\;}
\qquad (1)
$$

For $h = 0.1$ and $x_i = 0.1\,i$:
$$
a_i = 0.95 + 0.1\,i, \qquad b_i = -2.08 - 0.2\,i, \qquad c_i = 1.05 + 0.1\,i .
$$

Equation (1) is used at the nodes $i = 0, 1, \dots, N - 1$. At $i = 0$ it contains the ghost value $y_{-1}$.

## 1.4 Boundary conditions

**Left end, $y'(0) = y(0)/2$ (Robin).** Central difference with the ghost node $x_{-1} = -h$ (concept sheet, section 4.2):
$$
\frac{y_1 - y_{-1}}{2h} = \frac{y_0}{2}
\quad\Rightarrow\quad
y_{-1} = y_1 - h\,y_0 . \qquad (2)
$$
Equation (1) at $i = 0$ ($x_0 = 0$):
$$
\Big(1 - \frac h2\Big)\,y_{-1} + \big(-2 - 8h^2\big)\,y_0 + \Big(1 + \frac h2\Big)\,y_1 = 0 .
$$
Insert (2):
$$
\boxed{\;
\Big[-2 - 8h^2 - h\Big(1 - \frac h2\Big)\Big]\,y_0 + 2\,y_1 = 0
\;}
$$
For $h = 0.1$: $\ -2.175\,y_0 + 2\,y_1 = 0$.

**Right end, $y(1) = 1$ (Dirichlet):** $\ y_N = y_{10} = 1$.

**Count:** 1 (left boundary row) + 9 (interior nodes $i = 1 \dots 9$) + 1 (Dirichlet row) = 11 equations for the 11 unknowns $y_0, \dots, y_{10}$.

## 1.5 The linear system for $h = 0.1$

$$
\left(\begin{array}{ccccccccccc}
-2.175 & 2 & & & & & & & & & \\
1.05 & -2.28 & 1.15 & & & & & & & & \\
 & 1.15 & -2.48 & 1.25 & & & & & & & \\
 & & 1.25 & -2.68 & 1.35 & & & & & & \\
 & & & 1.35 & -2.88 & 1.45 & & & & & \\
 & & & & 1.45 & -3.08 & 1.55 & & & & \\
 & & & & & 1.55 & -3.28 & 1.65 & & & \\
 & & & & & & 1.65 & -3.48 & 1.75 & & \\
 & & & & & & & 1.75 & -3.68 & 1.85 & \\
 & & & & & & & & 1.85 & -3.88 & 1.95\\
 & & & & & & & & & 0 & 1
\end{array}\right)
\begin{pmatrix} y_0\\ y_1\\ y_2\\ y_3\\ y_4\\ y_5\\ y_6\\ y_7\\ y_8\\ y_9\\ y_{10}\end{pmatrix}
=
\begin{pmatrix} 0\\ 0\\ 0\\ 0\\ 0\\ 0\\ 0\\ 0\\ 0\\ 0\\ 1\end{pmatrix}
$$

The matrix is tridiagonal and diagonally dominant in every row, so it is non-singular and `np.linalg.solve` (the Python counterpart of MATLAB's `A\b`) solves it directly.

## 1.6 Program

(`ps9_ex1_MATRNR.py`, also as the executed notebook `ps9_ex1_MATRNR.ipynb`.) The function `build_system` assembles $A$ and $\vec b$ for any $h$ with a `for` loop; the exact solution and the order check at the end are only for verification (section 1.8) and can be left out of the submission.

```python
"""Problem sheet 9, exercise 1.

Linear boundary value problem, solved with the finite-difference method:

    (1 + x) y'' = -y' + 8 y,      0 <= x <= 1
    y'(0) = y(0) / 2              (Robin condition at the left end)
    y(1)  = 1                     (Dirichlet condition at the right end)
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import iv, kv   # modified Bessel functions, only for the exact check

# ---------------- grid ----------------
h = 0.1                          # step size
N = int(round(1.0 / h))          # number of intervals (10)
x = np.linspace(0.0, 1.0, N + 1) # grid points x_0 = 0 ... x_N = 1


# ---------------- set up the linear system A y = b ----------------
def build_system(x, h):
    N = len(x) - 1
    A = np.zeros((N + 1, N + 1))
    b = np.zeros(N + 1)
    for i in range(N):                       # rows 0 ... N-1: the ODE at x_i
        a_i = (1 + x[i]) - h / 2             # coefficient of y_{i-1}
        b_i = -2 * (1 + x[i]) - 8 * h**2     # coefficient of y_i
        c_i = (1 + x[i]) + h / 2             # coefficient of y_{i+1}
        if i == 0:
            # ghost point y_{-1} = y_1 - h*y_0 from the Robin condition
            A[0, 0] = b_i - h * a_i
            A[0, 1] = a_i + c_i
        else:
            A[i, i - 1] = a_i
            A[i, i] = b_i
            A[i, i + 1] = c_i
    A[N, N] = 1.0                            # last row: y_N = 1
    b[N] = 1.0
    return A, b


A, b = build_system(x, h)
y = np.linalg.solve(A, b)

# ... print-out, exact solution and order check: see the .py file ...

# ---------------- plot ----------------
fig, ax = plt.subplots(figsize=(6.5, 4.5))
ax.plot(x, y, "-", color="tab:blue", lw=2, label=f"finite differences, h = {h}")
ax.plot(x, y, "o", color="tab:blue", ms=5)
ax.plot(xf, y_exact, "--", color="tab:orange", lw=1.2, label="exact (Bessel functions)")
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_xlim(0, 1)
ax.set_title("(1+x) y'' = -y' + 8y,  y'(0) = y(0)/2,  y(1) = 1")
ax.grid(alpha=0.3); ax.legend()
fig.tight_layout()
plt.show()
```

## 1.7 Result

| $i$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|:--|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| $x_i$ | 0.0 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 1.0 |
| $y_i$ | 0.1805 | 0.1963 | 0.2244 | 0.2646 | 0.3175 | 0.3843 | 0.4666 | 0.5665 | 0.6867 | 0.8300 | 1.0000 |

![Finite-difference solution with $h = 0.1$ (blue, including both boundary points) and the exact solution (orange dashed). The curve matches figure 1 of the problem sheet.](ps9_ex1_plot.png){width=75%}

## 1.8 Checks

- **Boundary conditions.** $y_{10} = 1$ exactly. At the left end the ghost value is $y_{-1} = y_1 - 0.1\,y_0 = 0.17829$, and $(y_1 - y_{-1})/(2h) = 0.0903 = y_0/2$. The first row of the system is exactly this condition.
- **Shape.** With $r = -8 < 0$, the ODE says $y'' = (8y - y')/(1 + x)$: the solution is convex and grows towards the right end, like $\cosh$. The slope at $x = 0$ is small and positive, as required by $y'(0) = y(0)/2 \approx 0.09$.
- **Exact solution.** With $s = 1 + x$ the ODE becomes $s\,y'' + y' - 8y = 0$, whose solutions are the modified Bessel functions $I_0\big(2\sqrt{8s}\big)$ and $K_0\big(2\sqrt{8s}\big)$. Fitting the two constants to the boundary conditions gives $y(0) = 0.180688$; the finite-difference value is $0.180544$. The maximum error on the grid is $4.7\cdot10^{-4}$.
- **Order.** Halving $h$ divides the maximum error by 4 (second order), which also confirms that the ghost-point boundary row is second order:

| $h$ | 0.2 | 0.1 | 0.05 | 0.025 |
|:--|:-:|:-:|:-:|:-:|
| max. error | $1.84\cdot10^{-3}$ | $4.69\cdot10^{-4}$ | $1.18\cdot10^{-4}$ | $2.94\cdot10^{-5}$ |
| ratio | | 3.92 | 3.97 | 4.01 |

# Exercise 2: RK4 and `solve_ivp` for a series RLC circuit

$$
i' = -\frac RL\,i - \frac1L\,v, \quad i(0) = 0, \qquad
v' = \frac1C\,i, \quad v(0) = 1,
$$
with $R = 50\ \Omega$, $L = 5$ H, $C = 10^{-4}$ F, $0 \le t \le 1$ s, $h = 0.01$ s.

## 2.1 What to expect (model check before programming)

This is the source-free series RLC circuit of problem sheet 6: KVL $L\,i' + R\,i + v = 0$ and $C\,v' = i$, with the capacitor charged to 1 V at $t = 0$. In matrix form $\vec y\,' = A\vec y$ with $\vec y = (i, v)^T$ and
$$
A = \begin{pmatrix} -R/L & -1/L\\ 1/C & 0\end{pmatrix}
= \begin{pmatrix} -10 & -0.2\\ 10^4 & 0\end{pmatrix} .
$$
Damping and frequencies (week 6, section 7):
$$
\alpha = \frac{R}{2L} = 5\ \text{s}^{-1}, \qquad
\omega_0 = \frac{1}{\sqrt{LC}} = 44.72\ \text{s}^{-1}, \qquad
\omega_d = \sqrt{\omega_0^2 - \alpha^2} = 44.44\ \text{s}^{-1} .
$$
$\alpha < \omega_0$: **underdamped**, eigenvalues $-5 \pm 44.44\,i$, period $2\pi/\omega_d = 0.141$ s, envelope $e^{-5t}$ (after 1 s it is $e^{-5} = 0.7\,\%$).

**Stability of RK4 with $h = 0.01$:** $h\lambda = -0.05 \pm 0.444\,i$, $|h\lambda| = 0.45$. This lies well inside the RK4 stability region (week 8, section 5.2), which reaches $\approx \pm2.8\,i$ along the imaginary axis.

## 2.2 (a) The ODE function

```python
def odefun(t, y):
    """Derivatives [di/dt, dv/dt] for the state y = [i, v] (solve_ivp format)."""
    i, v = y
    didt = -(R / L) * i - (1 / L) * v
    dvdt = (1 / C) * i
    return np.array([didt, dvdt])

# the same function as a lambda (anonymous function) would be:
# odefun = lambda t, y: np.array([-(R / L) * y[0] - y[1] / L, y[0] / C])
```

- Input 1: scalar time `t` (not used, the system is autonomous, but required by the interface).
- Input 2: array `y` of length 2, in the order of `y0`: `y[0]` = current $i$, `y[1]` = voltage $v$.
- Output: array of length 2 with the derivatives in the same order. It is a NumPy array (not a list), so that `rk4` can do vector arithmetic with it.
- `R`, `L`, `C` are taken from the main script (global variables).

## 2.3 (b) The RK4 function

```python
def rk4(odefun, tspan, y0):
    """Classical RK4 on the fixed grid tspan.

    Returns tout (= tspan) and y with shape (number of ODEs, len(tspan)):
    row k = variable k, column n = time tspan[n]  (same layout as solve_ivp's sol.y).
    """
    tout = np.asarray(tspan, dtype=float)
    N = len(tout)
    y = np.zeros((len(y0), N))
    y[:, 0] = y0
    for n in range(N - 1):
        h = tout[n + 1] - tout[n]          # step size (works for any grid)
        tn, yn = tout[n], y[:, n]
        k1 = odefun(tn, yn)                              # slope at the start
        k2 = odefun(tn + h / 2, yn + h / 2 * k1)         # slope at the midpoint, using k1
        k3 = odefun(tn + h / 2, yn + h / 2 * k2)         # slope at the midpoint, using k2
        k4 = odefun(tn + h, yn + h * k3)                 # slope at the end, using k3
        y[:, n + 1] = yn + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return tout, y
```

This is the scheme of slide 65 written for vectors: each `k` is an array with the slopes of $i$ and $v$, and the update works on a whole column of `y` at once. The function does not know how many ODEs there are; it works for any length of `y0`.

## 2.4 (c) Main script

(`ps9_ex2_MATRNR.py`, also as the executed notebook `ps9_ex2_MATRNR.ipynb`.) The part that computes the exact solution with `expm` and the order check are additions for the verification in 2.6.

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# ---------------- parameters ----------------
R = 50.0        # resistance in Ohm
L = 5.0         # inductance in H
C = 1e-4        # capacitance in F
i0 = 0.0        # initial inductor (loop) current in A
v0 = 1.0        # initial capacitor voltage in V
t0 = 0.0        # start time in s
tfinal = 1.0    # end time in s
h = 0.01        # time step in s

tspan = np.arange(t0, tfinal + h, h)   # time points, as required by the sheet
y0 = np.array([i0, v0])                # state vector y = [i, v]

# odefun and rk4 as in 2.2 and 2.3

# ---------------- solve with both methods ----------------
tout, y_rk4 = rk4(odefun, tspan, y0)
sol = solve_ivp(odefun, [t0, tfinal], y0, method='RK45', t_eval=tspan)
i_rk4, v_rk4 = y_rk4            # row 0 = current, row 1 = voltage
i_ivp, v_ivp = sol.y

# ---------------- plot ----------------
fig, axes = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
title = "Solution of a system of ODEs for RLC circuit in series by Runge-Kutta methods of different order"

ax = axes[0]
ax.plot(tout, v_rk4, "-", color="tab:blue", lw=2, label="4th order RK (rk4, my own)")
ax.plot(sol.t, v_ivp, "--o", color="tab:green", lw=1, ms=3, label="5th order RK (solve_ivp, RK45)")
ax.set_title(title, fontsize=11)
ax.set_ylabel("Voltage v (V)")
ax.grid(alpha=0.3)
ax.legend(loc="upper right")

ax = axes[1]
ax.plot(tout, i_rk4 * 1e3, "-", color="tab:red", lw=2, label="4th order RK (rk4, my own)")
ax.plot(sol.t, i_ivp * 1e3, "--o", color="tab:orange", lw=1, ms=3, label="5th order RK (solve_ivp, RK45)")
ax.set_title(title, fontsize=11)
ax.set_xlabel("Time t (s)")
ax.set_ylabel("Current i (mA)")
ax.set_xlim(t0, tfinal)
ax.grid(alpha=0.3)
ax.legend(loc="upper right")

fig.tight_layout()
plt.show()
```

`np.arange(0, 1.01, 0.01)` gives 101 points with `tspan[-1] = 1.0` (checked in the program). The current is plotted in mA so that the axis labels stay readable; figure 2 of the sheet shows the same curve in A with a $10^{-3}$ factor.

**Output:**

```text
solve_ivp: success = True, number of f evaluations = 356
rk4      : number of f evaluations = 400
alpha = 5.000 1/s, omega0 = 44.721 1/s, omega_d = 44.441 1/s, period = 0.1414 s
eigenvalues of A: [-5.+44.44097209j -5.-44.44097209j]
|h*lambda| = 0.447  (RK4 real stability limit ~2.79)

max |v_rk4 - v_exact| = 1.11e-03 V
max |v_ivp - v_exact| = 9.11e-04 V
max |i_rk4 - i_exact| = 5.11e-06 A
max |i_ivp - i_exact| = 4.10e-06 A
max |v_rk4 - v_ivp|   = 2.00e-03 V
max |i_rk4 - i_ivp|   = 8.93e-06 A

   h       max|v_rk4 - v_exact|
 0.0200   1.861e-02
 0.0100   1.115e-03
 0.0050   6.948e-05
 0.0025   4.295e-06
```

![Capacitor voltage (top) and loop current (bottom). Solid: own RK4 with $h = 0.01$ s; dashed with markers: `solve_ivp` (RK45) reported at the same times. The figure matches figure 2 of the sheet.](ps9_ex2_plot.png)

## 2.5 Observations (also as comments in the main script)

**What the circuit does.** At $t = 0$ the capacitor is charged to 1 V and no current flows. The capacitor discharges through $L$ and $R$, so the current first becomes **negative** (slope $i'(0) = -v_0/L = -0.2$ A/s), reaching $-3.8$ mA at $t = 0.03$ s. The inductor keeps the current flowing after $v = 0$ and charges the capacitor the other way: $v$ reaches $-0.70$ V at $t = 0.07$ s, i.e. at half a period $\pi/\omega_d$, where the exact value is $-e^{-\alpha\pi/\omega_d} = -0.702$ V. The energy swings between $C$ and $L$ and is dissipated in $R$: a damped oscillation with period 0.141 s and envelope $e^{-5t}$, almost zero after 1 s ($v(1) = 6\cdot10^{-3}$ V).

**Comparison of the two methods.**

- The two solutions lie on top of each other in both plots. The largest difference is $2\cdot10^{-3}$ V and $9\cdot10^{-6}$ A, about 0.2 % of the amplitude.
- **Accuracy** (compared with the exact solution $e^{At}\vec y_0$): RK4 $1.1\cdot10^{-3}$ V, RK45 $0.9\cdot10^{-3}$ V. So both are equally accurate here. The higher order of RK45 does **not** make it more accurate automatically: `solve_ivp` works to its default tolerances ($\text{rtol} = 10^{-3}$) and chooses its steps accordingly.
- **Cost:** RK4 with 100 fixed steps uses 400 evaluations of `odefun`; RK45 needs 356, with 47 adaptive steps between 0.003 s and 0.027 s (the values at `t_eval` are interpolated, not computed by steps of 0.01 s).
- **Order of RK4:** halving $h$ reduces the error by factors 16.7, 16.0, 16.2, as expected for a fourth-order method (concept sheet, section 11). With $h = 0.005$ s RK4 is already 13 times more accurate than `solve_ivp` with default settings.
- **Errors of the two methods have different signs** at many times, which is why their mutual difference ($2\cdot10^{-3}$ V) is larger than each of their errors.

## 2.6 Verification and plausibility

- **Initial values and slopes:** $v(0) = 1$ V with zero slope (because $i(0) = 0$ and $v' = i/C$), $i(0) = 0$ with slope $-0.2$ A/s: both visible in the plot.
- **Period and decay** agree with $\omega_d$ and $\alpha$ from 2.1: maxima of $v$ at $t \approx 0.14$, $0.28$, $0.42$ s, each about $e^{-5\cdot0.141} = 0.49$ times the previous one (1, 0.49, 0.24, 0.12 in the plot).
- **Final state:** $v \to 0$, $i \to 0$, the only steady state of a circuit without a source.
- **Three independent solutions** (own RK4, SciPy RK45, exact matrix exponential) agree to $\le 2\cdot10^{-3}$ V, and the RK4 error shows the theoretical order 4.
