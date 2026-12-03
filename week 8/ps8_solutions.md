---
title: "Modeling and Simulation: Problem Sheet 8"
subtitle: "Ordinary differential equations and A-stability: driven parallel RLC circuit with Heun's method (WS 2026/27)"
author: "Subhash"
---

Slide references point to the lecture *Part 3: Continuous models: Ordinary differential equations*, sections 9.3 and 9.8. The background is in the concept sheets: `week 8/ps8_concepts.md` (circuits with a source, parallel RLC, Heun's method, `solve_ivp`, stability regions), `week 7/ps7_concepts.md` (RK2 midpoint) and `week 6/ps6_concepts.md` (circuit laws, stability, damping cases, verification and validation).

# 1(a) Abstraction

![Circuit with all labels. The switch closes at $t = 0$. Currents are counted in the direction of the arrows; every element uses the passive sign convention (the current enters at $+$).](ps8_ex1a_circuit.png){width=85%}

**Circuit.** An ideal DC source $u$ is connected through a switch (closed at $t = 0$) and an inductor $L$ to node $N$. Between $N$ and the bottom wire (reference node, 0 V) there are two parallel branches: a resistor $R$ and a capacitor $C$. The output terminals are connected across the capacitor.

**Labels and conventions:**

- **Inductor current $i_L$**, from the source through $L$ into node $N$. Voltage $v_L$ with $+$ on the source side.
- **Branch currents** $i_R$ and $i_C$, from $N$ downwards through $R$ and $C$.
- **Voltages** $v_R$ and $v_C$ with $+$ at node $N$. Because $R$ and $C$ are in parallel between the same two nodes:
$$
v = v_R = v_C .
$$
So the **output voltage $v$ is the capacitor voltage**, and it is one of the two state variables.
- **Initial values:** $v_C(0) = v_{C0} = 0$ V, $i_L(0) = i_{L0} = 0$ A (the circuit is at rest before the switch closes).

**Quantities and parameters:**

| Symbol | Meaning | Unit | Value in (d) |
|:-:|:--|:-:|:-:|
| $t$ | time (independent variable) | s | $0 \le t \le 600$ |
| $v(t) = v_C(t)$ | output voltage = capacitor voltage (state variable) | V | |
| $i_L(t)$ | inductor current (state variable) | A | |
| $u$ | source voltage (constant for $t \ge 0$) | V | 15 |
| $R$ | resistance | Ω | 0.5, 5, 15 |
| $L$ | inductance | H | 50 |
| $C$ | capacitance | F | 0.5 |
| $v_{C0}$, $i_{L0}$ | initial values | V, A | 0, 0 |

**Assumptions:** ideal linear elements ($R$, $L$, $C$ constant), ideal source (no internal resistance), ideal switch that closes instantly at $t = 0$, wires without resistance, lumped circuit (Kirchhoff's laws hold at every instant), nothing connected to the output terminals (no load current).

**Goal:** compute the output voltage $v(t)$ and the inductor current $i_L(t)$ for $0 \le t \le 600$ s, for the three values of $R$, and identify the type of response.

# 1(b) Mathematical model

**Element laws** (slide 8), passive sign convention:
$$
v_R = R\,i_R, \qquad v_L = L\,\frac{di_L}{dt}, \qquad i_C = C\,\frac{dv_C}{dt} .
$$

**Kirchhoff's current law at node $N$:** the inductor current splits into the two branches,
$$
i_L = i_R + i_C = \frac{v}{R} + C\,\frac{dv}{dt} .
$$

**Kirchhoff's voltage law** around the loop source → switch → $L$ → $C$ → back to the source (for $t \ge 0$, switch closed):
$$
u = v_L + v = L\,\frac{di_L}{dt} + v .
$$

Solving the KCL equation for $dv/dt$ and the KVL equation for $di_L/dt$ gives the **closed set of two first-order ODEs**:
$$
\boxed{\;
\begin{aligned}
\frac{dv}{dt} &= \frac{1}{C}\left(i_L - \frac{v}{R}\right), & v(0) &= v_{C0} = 0,\\[4pt]
\frac{di_L}{dt} &= \frac{1}{L}\,\big(u - v\big), & i_L(0) &= i_{L0} = 0 .
\end{aligned}
\;}
$$

Two equations, two unknown functions $v$, $i_L$: the set is closed. $v_R$, $v_L$, $i_R$, $i_C$ follow from them algebraically.

**Matrix form** with $\vec x = (v, i_L)^T$:
$$
\vec x\,' = A\,\vec x + \vec b,\qquad
A = \begin{pmatrix} -\dfrac{1}{RC} & \dfrac1C\\[6pt] -\dfrac1L & 0\end{pmatrix},\qquad
\vec b = \begin{pmatrix} 0\\ \dfrac uL\end{pmatrix}.
$$
The system is linear, autonomous and inhomogeneous (the source term $\vec b$).

**Properties that we use later to check the results:**

- *Steady state* ($\vec x\,' = 0$): $v = u$ and $i_L = v/R = u/R$.
- *Second-order form* (concept sheet, section 2): $\ddot v + 2\alpha\dot v + \omega_0^2 v = \omega_0^2 u$ with $\alpha = \dfrac{1}{2RC}$, $\omega_0 = \dfrac{1}{\sqrt{LC}}$. Eigenvalues of $A$: $\lambda_{1,2} = -\alpha \pm\sqrt{\alpha^2 - \omega_0^2}$.

For the given values, $\omega_0 = 1/\sqrt{25} = 0.2$ s$^{-1}$ and $R_{crit} = \tfrac12\sqrt{L/C} = \tfrac12\sqrt{100} = 5\ \Omega$:

| $R$ | $\alpha = 1/(2RC)$ (s$^{-1}$) | eigenvalues (s$^{-1}$) | expected type |
|:-:|:-:|:-:|:--|
| 0.5 Ω | 2.000 | $-3.990,\ -0.0100$ | overdamped ($\alpha > \omega_0$) |
| 5 Ω | 0.200 | $-0.200$ (double) | critically damped ($\alpha = \omega_0$) |
| 15 Ω | 0.0667 | $-0.0667 \pm 0.1886\,i$ | underdamped ($\alpha < \omega_0$) |

# 1(c) Discretization with Heun's method

Grid: $t_n = n\,h$, $n = 0, 1, \dots, N$ with $N = 600/h$; $v_n \approx v(t_n)$, $i_n \approx i_L(t_n)$.

Right-hand sides:
$$
f_v(v, i) = \frac1C\left(i - \frac vR\right),\qquad f_i(v, i) = \frac1L\,(u - v) .
$$

**Heun's method** (slide 61: $k_1 = f(t_i, y_i)$, $k_2 = f(t_i + h, y_i + h k_1)$, $y_{i+1} = y_i + \tfrac h2(k_1 + k_2)$), applied to both components:

**Step 1, slopes at the start:**
$$
k_1^v = \frac1C\left(i_n - \frac{v_n}{R}\right),\qquad k_1^i = \frac1L\,(u - v_n)
$$

**Step 2, predictor (full forward Euler step):**
$$
\tilde v_{n+1} = v_n + h\,k_1^v,\qquad \tilde i_{n+1} = i_n + h\,k_1^i
$$

**Step 3, slopes at the predicted end point:**
$$
k_2^v = \frac1C\left(\tilde i_{n+1} - \frac{\tilde v_{n+1}}{R}\right),\qquad k_2^i = \frac1L\,(u - \tilde v_{n+1})
$$

**Step 4, corrector (average slope):**
$$
\boxed{\;
v_{n+1} = v_n + \frac h2\left(k_1^v + k_2^v\right),\qquad
i_{n+1} = i_n + \frac h2\left(k_1^i + k_2^i\right)
\;}
$$

**Initial conditions:** $v_0 = v_{C0} = 0$, $i_0 = i_{L0} = 0$, $t_0 = 0$.

The same in matrix form (useful for checking): with $\vec F_n = A\vec x_n + \vec b$,
$$
\vec x_{n+1} = \vec x_n + h\,\vec F_n + \frac{h^2}{2}\,A\,\vec F_n .
$$

**First two steps by hand** ($R = 15\ \Omega$, $h = 0.02$ s):

| | $k_1^v$ | $k_1^i$ | $\tilde v$ | $\tilde i$ | $k_2^v$ | $k_2^i$ | $v_{n+1}$ | $i_{n+1}$ |
|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| $n = 0$ | 0 | 0.3 | 0 | 0.006 | 0.012 | 0.3 | 0.000120 | 0.006000 |
| $n = 1$ | 0.011984 | 0.2999976 | 0.00035968 | 0.01199995 | 0.0239519 | 0.2999928 | 0.000479359 | 0.011999904 |

The program reproduces these numbers exactly.

# 1(d) Programming

(`ps8_ex1d_MATRNR.py`, also as the executed notebook `ps8_ex1d_MATRNR.ipynb`; rename `MATRNR` to your matriculation number before uploading.)

- **(i)** The function `heun(R)` implements the four steps of 1(c) with a `for` loop over the arrays `v`, `iL`.
- **(ii)** `solve_ivp` with `RK45` solves the same system (`rhs(t, y, R)`), with the results stored on the same grid via `t_eval`. The tolerances are tightened to `rtol=1e-8`, `atol=1e-10` so that it can serve as a reference (with the defaults its error is about 0.04 V, larger than Heun's).
- **(iii)** One figure with $2\times3$ subplots: top row $v(t)$, bottom row $i_L(t)$, one column per resistance, both methods in every panel with a legend.
- In addition, the program computes the exact solution $\vec x(t) = \vec x_{ss} + e^{At}(\vec x_0 - \vec x_{ss})$ with `scipy.linalg.expm`. It is only used for the verification in 1(e).

```python
"""Problem sheet 8, exercise 1(d).

Parallel RC load fed through an inductor from a DC source u (switch closes at t = 0).

State variables: v  = capacitor voltage = output voltage (R and C are in parallel)
                 iL = inductor current

    dv/dt  = ( iL - v/R ) / C        (KCL at node N)
    diL/dt = ( u  - v   ) / L        (KVL around the source-inductor-capacitor loop)

    v(0) = vC0 = 0 V,  iL(0) = iL0 = 0 A

Solved with
    (i)  the 2nd order explicit Runge-Kutta (Heun's) method, own implementation
    (ii) scipy.integrate.solve_ivp (RK45) for comparison
for R = 0.5, 5 and 15 Ohm.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.linalg import expm   # only for the exact reference solution

# ---------------- parameters ----------------
R_values = [0.5, 5.0, 15.0]   # resistances in Ohm (the only parameter that changes)
L = 50.0                      # inductance in H
C = 0.5                       # capacitance in F
u = 15.0                      # DC source voltage in V
vC0 = 0.0                     # initial capacitor voltage in V
iL0 = 0.0                     # initial inductor current in A
h = 2e-2                      # time step in s
t_end = 600.0                 # end time in s

# time grid t = 0 : h : 600 (round() avoids losing the last point to round-off)
N = int(round(t_end / h))     # number of steps
t = np.linspace(0.0, N * h, N + 1)


# ---------------- right-hand side of the ODE system ----------------
def f_v(v, iL, R):
    """dv/dt from KCL at node N: iL = v/R + C dv/dt."""
    return (iL - v / R) / C


def f_i(v, iL):
    """diL/dt from KVL: u = L diL/dt + v."""
    return (u - v) / L


def rhs(t, y, R):
    """Same system in the form needed by solve_ivp, y = [v, iL]."""
    v, iL = y
    return [f_v(v, iL, R), f_i(v, iL)]


# ---------------- Heun's method (2nd order explicit Runge-Kutta) ----------------
def heun(R):
    v = np.zeros(N + 1)       # v[n]  approximates v(t_n)
    iL = np.zeros(N + 1)      # iL[n] approximates iL(t_n)
    v[0] = vC0                # initial conditions
    iL[0] = iL0
    for n in range(N):
        # k1: slopes at the start of the step (predictor = forward Euler slope)
        k1v = f_v(v[n], iL[n], R)
        k1i = f_i(v[n], iL[n])
        # predicted values at t_{n+1} with a full forward Euler step
        v_pred = v[n] + h * k1v
        i_pred = iL[n] + h * k1i
        # k2: slopes at the predicted end point
        k2v = f_v(v_pred, i_pred, R)
        k2i = f_i(v_pred, i_pred)
        # corrector: average of the two slopes (trapezoidal rule)
        v[n + 1] = v[n] + 0.5 * h * (k1v + k2v)
        iL[n + 1] = iL[n] + 0.5 * h * (k1i + k2i)
    return v, iL


# ---------------- exact solution (only used for the verification print-out) ----------------
def exact(R):
    """Exact solution x(t) = x_ss + exp(A t) (x0 - x_ss) on the same grid.

    exp(A h) is computed once with scipy.linalg.expm and applied step by step,
    which is exact (up to round-off) also in the critically damped case.
    """
    A = np.array([[-1.0 / (R * C), 1.0 / C],
                  [-1.0 / L, 0.0]])
    x_ss = np.array([u, u / R])                    # steady state: v = u, iL = u/R
    P = expm(A * h)                                # exact propagator for one step
    x = np.zeros((2, N + 1))
    x[:, 0] = [vC0, iL0]
    for n in range(N):
        x[:, n + 1] = x_ss + P @ (x[:, n] - x_ss)
    return x[0], x[1], np.linalg.eigvals(A)


# ---------------- run all three cases ----------------
results = []
print(f"{'R':>5} {'alpha':>7} {'omega0':>7} {'type':>18} {'eigenvalues':>28}"
      f" {'max|v-v_ivp|':>13} {'max|v-v_ex|':>12} {'max|iL-iL_ex|':>14}"
      f" {'v(600)':>8} {'iL(600)':>8}")
for R in R_values:
    v_h, i_h = heun(R)

    # solve_ivp: RK45 with adaptive step size, results stored on the same grid
    sol = solve_ivp(rhs, (0.0, t[-1]), [vC0, iL0], method="RK45", t_eval=t,
                    args=(R,), rtol=1e-8, atol=1e-10)
    v_s, i_s = sol.y

    v_ex, i_ex, lam = exact(R)

    alpha = 1.0 / (2.0 * R * C)                    # damping rate of the parallel RLC
    omega0 = 1.0 / np.sqrt(L * C)                  # natural angular frequency
    if np.isclose(alpha, omega0):
        kind = "critically damped"
    elif alpha > omega0:
        kind = "overdamped"
    else:
        kind = "underdamped"

    lam_txt = ", ".join(f"{z.real:.4f}{z.imag:+.4f}j" for z in lam)
    print(f"{R:>5} {alpha:>7.4f} {omega0:>7.4f} {kind:>18} {lam_txt:>28}"
          f" {np.max(np.abs(v_h - v_s)):>13.2e} {np.max(np.abs(v_h - v_ex)):>12.2e}"
          f" {np.max(np.abs(i_h - i_ex)):>14.2e} {v_h[-1]:>8.4f} {i_h[-1]:>8.4f}")
    results.append((R, kind, v_h, i_h, v_s, i_s))

# ---------------- plot: 2 x 3 subplots ----------------
# top row: output voltage v, bottom row: inductor current iL, one column per R
fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
for col, (R, kind, v_h, i_h, v_s, i_s) in enumerate(results):
    ax = axes[0, col]
    ax.plot(t, v_h, "-", color="tab:blue", lw=2.5, label="Heun (own code)")
    ax.plot(t, v_s, "--", color="tab:orange", lw=1.5, label="solve_ivp (RK45)")
    ax.axhline(u, color="k", lw=0.8, ls=":", label=f"steady state u = {u:g} V")
    ax.set_title(f"Output voltage v, R = {R:g} Ω ({kind})")
    ax.set_ylabel("v (V)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")

    ax = axes[1, col]
    ax.plot(t, i_h, "-", color="tab:green", lw=2.5, label="Heun (own code)")
    ax.plot(t, i_s, "--", color="tab:red", lw=1.5, label="solve_ivp (RK45)")
    ax.axhline(u / R, color="k", lw=0.8, ls=":", label=f"steady state u/R = {u / R:g} A")
    ax.set_title(f"Inductor current iL, R = {R:g} Ω ({kind})")
    ax.set_xlabel("t (s)")
    ax.set_ylabel("iL (A)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")

fig.suptitle("Problem sheet 8, 1(d): step response of the circuit, Heun (h = 0.02 s) vs. solve_ivp",
             fontsize=13)
fig.tight_layout()
fig.savefig("ps8_ex1d_plot.png", dpi=150)
plt.show()

# ---------------- additional figure for 1(e): zoom on the first 100 s ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
colors = ["tab:purple", "tab:blue", "tab:red"]
for (R, kind, v_h, i_h, v_s, i_s), c in zip(results, colors):
    mask = t <= 100
    axes[0].plot(t[mask], v_h[mask], color=c, lw=2, label=f"R = {R:g} Ω ({kind})")
    axes[1].plot(t[mask], i_h[mask] / (u / R), color=c, lw=2, label=f"R = {R:g} Ω ({kind})")
axes[0].axhline(u, color="k", lw=0.8, ls=":")
axes[1].axhline(1.0, color="k", lw=0.8, ls=":")
axes[0].set_title("Output voltage v, first 100 s (Heun)")
axes[1].set_title("Inductor current relative to its final value, iL / (u/R)")
axes[0].set_ylabel("v (V)"); axes[1].set_ylabel("iL / (u/R)")
for ax in axes:
    ax.set_xlabel("t (s)"); ax.grid(alpha=0.3); ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig("ps8_ex1e_zoom.png", dpi=150)
plt.show()
```

**Output:**

```text
    R   alpha  omega0               type                  eigenvalues  max|v-v_ivp|  max|v-v_ex|  max|iL-iL_ex|   v(600)  iL(600)
  0.5  2.0000  0.2000         overdamped -3.9900+0.0000j, -0.0100+0.0000j      1.57e-05     1.57e-05       7.80e-08  14.9633  29.9267
  5.0  0.2000  0.2000  critically damped -0.2000+0.0000j, -0.2000+0.0000j      1.85e-05     1.85e-05       1.24e-06  15.0000   3.0000
 15.0  0.0667  0.2000        underdamped -0.0667+0.1886j, -0.0667-0.1886j      4.39e-05     4.39e-05       4.69e-06  15.0000   1.0000
```

![Output voltage (top) and inductor current (bottom) for the three resistances. Thick solid line: own Heun implementation; thin dashed line: `solve_ivp` (RK45). Dotted: expected steady state.](ps8_ex1d_plot.png)

# 1(e) Interpretation

![Additional figure: the first 100 s of all three cases in one plot. Right: current divided by its final value $u/R$, so that the three cases can be compared on one scale.](ps8_ex1e_zoom.png)

## What the circuit does

When the switch closes, the full source voltage first lies across the inductor ($v_L(0^+) = u - v(0) = 15$ V), so $i_L$ starts to rise with the slope $u/L = 0.3$ A/s. This current charges the capacitor, $v$ rises, and $v_L = u - v$ shrinks. In the end the inductor behaves like a wire and the capacitor like an open circuit: $v = u = 15$ V for every $R$, and the whole inductor current flows through the resistor, $i_L = u/R$ (30 A, 3 A, 1 A). How the circuit gets there depends on the damping $\alpha = 1/(2RC)$, i.e. on $R$:

| $R$ | type | what the graphs show |
|:-:|:--|:--|
| 0.5 Ω | **overdamped** | $v$ and $i_L$ rise monotonically and **very slowly**. The small resistor almost shorts the capacitor, so most of the current flows into $R$ and $v$ can only grow as fast as $i_L$ grows ($v \approx R\,i_L$). The slow eigenvalue $-0.0100$ s$^{-1}$ gives a time constant of about 100 s; 98 % of the final voltage is reached only after 390 s, and at 600 s the remaining gap is still 0.04 V ($v = 14.963$ V, $i_L = 29.93$ A). |
| 5 Ω | **critically damped** | the fastest rise **without overshoot**: 98 % of the final value after 29 s, practically settled after 50 s. This is the boundary case $R = R_{crit} = \tfrac12\sqrt{L/C}$. |
| 15 Ω | **underdamped** | a **damped oscillation** around the final value: $v$ overshoots to 19.94 V (33 % above 15 V) at $t = 16.7$ s, $i_L$ peaks at 1.76 A at $t = 10.1$ s. The period is $2\pi/\omega_d = 33.3$ s, the envelope decays with $e^{-t/15\,\text{s}}$; after about 56 s $v$ stays within 2 % of 15 V. |

In a **parallel** RLC circuit a **larger** resistance gives **less** damping: a large $R$ draws little current, so energy swings back and forth between $L$ and $C$ with little loss. This is the opposite of the series circuit in problem sheet 6, where $\alpha = R/(2L)$.

## Plausibility

- **Initial values:** both curves start at 0. $v$ starts with zero slope (no current into $C$ at $t = 0$, because $i_L(0) = 0$), and $i_L$ starts with slope $u/L = 0.3$ A/s. Both are visible in the zoom plot and in the hand calculation of 1(c).
- **Final values:** $v \to 15$ V and $i_L \to u/R$ in all three cases, exactly the DC steady state (dotted lines).
- **Shape:** no oscillation for $R \le 5\ \Omega$, oscillation for $R = 15\ \Omega$, as predicted by the eigenvalues in 1(b) (real vs. complex).
- **Overshoot:** a voltage above the source voltage is possible because the inductor keeps pushing current after $v = u$ is reached (its stored energy discharges into $C$). It disappears for $R \le R_{crit}$.

## Verification

- **Two independent solvers agree:** the maximum difference between the own Heun code and `solve_ivp` is $1.6\cdot10^{-5}$ V, $1.9\cdot10^{-5}$ V and $4.4\cdot10^{-5}$ V for the three cases. In the plots the curves are indistinguishable.
- **Exact solution:** the difference to $\vec x_{ss} + e^{At}(\vec x_0 - \vec x_{ss})$ is the same $\le 4.4\cdot10^{-5}$ V. So practically all of the Heun–`solve_ivp` difference is Heun's own error; `solve_ivp` with tight tolerances is accurate to about $2\cdot10^{-7}$ V.
- **Analytic numbers:** for $R = 15\ \Omega$ the formulas of concept sheet section 2.2 predict the first maximum at $t_p = \pi/\omega_d = 16.66$ s with $v_{max} = 15\,(1 + e^{-\alpha\pi/\omega_d}) = 19.94$ V. The program gives 16.66 s and 19.94 V. For $R = 0.5\ \Omega$ the overdamped formula gives $v(600) = 14.963$ V, as computed.
- **Order of the method:** halving $h$ reduces the maximum error for $R = 15\ \Omega$ from $7.0\cdot10^{-4}$ ($h = 0.08$) to $1.8\cdot10^{-4}$ ($0.04$), $4.4\cdot10^{-5}$ ($0.02$), $1.1\cdot10^{-5}$ ($0.01$): a factor of 4 each time, as expected for a second-order method.
- **Stability:** the largest $|h\lambda|$ is $0.02\cdot3.99 = 0.08$ (for $R = 0.5\ \Omega$), far inside Heun's stability interval $(-2, 0)$ from exercise 2. Heun would become unstable here only for $h > 2/3.99 \approx 0.5$ s.

## Validation

The model is the textbook model of an ideal parallel RLC circuit, and the results show the known physics (steady state, three damping regimes, overshoot formula). Limits of validity:

- The component values ($L = 50$ H, $C = 0.5$ F) are unrealistically large; they are chosen so that the transient takes minutes instead of microseconds. Real coils have a winding resistance, real capacitors a leakage resistance, and a real source has an internal resistance. Each of these would add damping and change $R_{crit}$. With 30 A for $R = 0.5\ \Omega$, a real coil would also heat up or saturate.
- A real switch bounces and may spark when opened; the model only describes closing at $t = 0$.
- To **validate** the model one would build the circuit (with realistic values) and compare measured $v(t)$ with the simulation, e.g. the overshoot and the period for the underdamped case.

## Conclusions

- The output always settles at $v = u = 15$ V and $i_L = u/R$; the resistance only decides **how** it gets there: overdamped (0.5 Ω, very slow), critically damped (5 Ω, fastest without overshoot), underdamped (15 Ω, 33 % overshoot, period 33 s).
- Heun's method with $h = 0.02$ s is stable and accurate to about $10^{-5}$ V, and it agrees with `solve_ivp` and with the exact solution. Its error falls with $h^2$.

# 2(a) Stability region of Heun's method

**Insert the test equation** $y' = \lambda y$, i.e. $f(t, y) = \lambda y$, into the three steps:
$$
\begin{aligned}
k_1 &= \lambda\,y_i ,\\
k_2 &= \lambda\,(y_i + h\,k_1) = \lambda\,(1 + h\lambda)\,y_i ,\\
y_{i+1} &= y_i + \frac h2\,(k_1 + k_2) = y_i + \frac h2\big(\lambda + \lambda + h\lambda^2\big)\,y_i
= \Big(1 + h\lambda + \frac{(h\lambda)^2}{2}\Big)\,y_i .
\end{aligned}
$$

With $z = h\lambda$:
$$
\boxed{\;y_{i+1} = R(z)\,y_i,\qquad R(z) = 1 + z + \frac{z^2}{2}\;}
$$

These are the first three terms of $e^z$, as expected for a second-order method. By recursion $y_n = R(z)^n\,y_0$, which goes to 0 if and only if $|R(z)| < 1$. **Stability region:**
$$
S = \Big\{\,z \in \mathbb C : \Big|1 + z + \frac{z^2}{2}\Big| < 1\,\Big\}.
$$

**As a condition on $x = \operatorname{Re} z$ and $y = \operatorname{Im} z$.** With $z = x + iy$, $z^2 = x^2 - y^2 + 2ixy$:
$$
\operatorname{Re}R = 1 + x + \frac{x^2 - y^2}{2},\qquad \operatorname{Im}R = y + xy = y\,(1 + x),
$$
$$
\boxed{\;\Big(1 + x + \frac{x^2 - y^2}{2}\Big)^2 + y^2\,(1 + x)^2 < 1\;}
$$

A shorter form: with $w = 1 + z$ we have $R = \tfrac12(1 + w^2)$, so the condition is $|1 + w^2| < 2$. With $w = (1 + x) + iy$, $|w|^2 = (1+x)^2 + y^2$, this becomes
$$
\big((1 + x)^2 + y^2\big)^2 + 2\big((1 + x)^2 - y^2\big) < 3 .
$$

**Shape of the region:**

- *Symmetry:* only $y^2$ appears, so $S$ is symmetric about the real axis; it is also symmetric about the line $x = -1$ (only $(1 + x)^2$ appears).
- *Real axis* ($y = 0$, real $\lambda$, pure decay): $R(x) = \tfrac12\big((1 + x)^2 + 1\big) \ge \tfrac12 > 0$, so $|R| < 1 \iff (1 + x)^2 < 1 \iff -2 < x < 0$. **The real stability interval is $-2 < h\lambda < 0$, the same as for forward Euler**, so for a real negative eigenvalue: $h < 2/|\lambda|$.
- *Line $x = -1$:* $R = \tfrac12(1 - y^2)$, so $|R| < 1 \iff |y| < \sqrt3 \approx 1.73$. This is the widest point (Euler: 1).
- *Imaginary axis* ($x = 0$, undamped oscillation, $\operatorname{Re}\lambda = 0$): $|R(iy)|^2 = \big(1 - \tfrac{y^2}{2}\big)^2 + y^2 = 1 + \tfrac{y^4}{4} > 1$ for $y \ne 0$. The imaginary axis is **not** in $S$ (it only touches it at $z = 0$).

**A-stability:** $S$ is a bounded set (because $R$ is a polynomial, $|R(z)| \to \infty$ for $|z| \to \infty$), so it cannot contain the whole left half-plane. **Heun's method is not A-stable**; it is conditionally stable: for every $\lambda$ with $\operatorname{Re}\lambda < 0$ there is a small enough $h$ with $h\lambda \in S$, but not for every $h$.

(The RK2 midpoint method from the lecture has the **same** $R(z)$: $k_2 = \lambda(1 + \tfrac z2)y_i$, $y_{i+1} = (1 + z + \tfrac{z^2}{2})\,y_i$. So it has the same stability region.)

# 2(b) Plot and comparison with explicit Euler

(`ps8_ex2b_MATRNR.py`, also as the executed notebook `ps8_ex2b_MATRNR.ipynb`.) The program follows the sample code from PANDA (grid of $401\times401$ points in $[-4, 4]^2$, test $|R| < 1$ in a double loop, `imshow` with `origin='lower'`) and puts both methods into one figure with `subplots`. The formula of 2(a) is cross-checked against Python's complex arithmetic (`assert`). The boundary of the Euler region is drawn as a red dashed line in both panels for comparison.

```python
"""Problem sheet 8, exercise 2(b).

Stability regions for the Dahlquist test equation y' = lambda*y, z = lambda*h:

    explicit Euler:            R(z) = 1 + z                stable if |R(z)| < 1
    explicit RK2 (Heun):       R(z) = 1 + z + z^2/2        stable if |R(z)| < 1

With z = x + j*y:
    |1 + z|^2           = (1 + x)^2 + y^2
    |1 + z + z^2/2|^2   = (1 + x + (x^2 - y^2)/2)^2 + (y*(1 + x))^2

Structure follows the sample code from PANDA (grid of the complex plane, loop,
imshow with origin='lower').
"""
import numpy as np
import matplotlib.pyplot as plt

# Define the complex plane of h*lambda.
x = np.linspace(-4, 4, 401)    # real part of z = lambda*h
y = np.linspace(-4, 4, 401)    # imaginary part of z

# |R(z)| for both methods, written with real arithmetic (z = x + j y)
f_euler = lambda x, y: np.sqrt((1 + x)**2 + y**2)
f_heun = lambda x, y: np.sqrt((1 + x + 0.5 * (x**2 - y**2))**2 + (y * (1 + x))**2)

# z_euler[j, i] = 1 if the point (x[i], y[j]) is in the stability region, else 0
z_euler = np.zeros((len(y), len(x)))
z_heun = np.zeros((len(y), len(x)))

for i in range(len(x)):
    for j in range(len(y)):
        if f_euler(x[i], y[j]) < 1:
            z_euler[j, i] = 1
        if f_heun(x[i], y[j]) < 1:
            z_heun[j, i] = 1

# Cross-check of the real-arithmetic formula with complex numbers.
X, Y = np.meshgrid(x, y)
Z = X + 1j * Y
assert np.array_equal(z_heun == 1, np.abs(1 + Z + Z**2 / 2) < 1)

# Size of the regions (area = number of cells times cell area)
dA = (x[1] - x[0]) * (y[1] - y[0])
print(f"area of stability region, explicit Euler: {z_euler.sum() * dA:.3f}  (exact: pi = {np.pi:.3f})")
print(f"area of stability region, Heun (RK2)    : {z_heun.sum() * dA:.3f}")
real_axis = y.size // 2                         # index of the row with Im(z) = 0
xs = x[z_heun[real_axis] == 1]
print(f"Heun, stable part of the real axis      : {xs.min():.2f} ... {xs.max():.2f}  (exact: -2 < z < 0)")

# ---------------- plot: two subplots side by side ----------------
fig, axes = plt.subplots(1, 2, figsize=(12, 5.8), sharey=True)
panels = [(axes[0], z_euler, "Explicit Euler method,  R(z) = 1 + z"),
          (axes[1], z_heun, "Explicit RK2 (Heun's) method,  R(z) = 1 + z + z²/2")]

for ax, z, title in panels:
    # origin='lower' makes the y-axis increase from bottom to top.
    ax.imshow(z, extent=[x[0], x[-1], y[0], y[-1]], origin='lower',
              aspect='equal', interpolation='nearest', cmap='Blues', vmin=0, vmax=1.4)
    # boundary |R(z)| = 1 of the Euler region in both panels, for comparison
    ax.contour(X, Y, f_euler(X, Y), levels=[1], colors='tab:red',
               linestyles='--', linewidths=1.5)
    ax.axhline(0, color='k', lw=0.6)
    ax.axvline(0, color='k', lw=0.6)
    ax.set_title(title)
    ax.set_xlabel('Re(lambda*h)')
    ax.grid(alpha=0.25)

# Heun boundary in the right panel
axes[1].contour(X, Y, f_heun(X, Y), levels=[1], colors='navy', linewidths=1.5)
axes[0].set_ylabel('Im(lambda*h)')

# legend with proxy artists (imshow and contour have no automatic labels)
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
handles = [Patch(facecolor=plt.cm.Blues(1 / 1.4), label='stable: |R(z)| < 1'),
           Line2D([], [], color='tab:red', ls='--', label='boundary of the explicit Euler region'),
           Line2D([], [], color='navy', label="boundary of the Heun region")]
fig.legend(handles=handles, loc='lower center', ncol=3, fontsize=10)
fig.suptitle("Problem sheet 8, 2(b): stability regions for y' = lambda*y", fontsize=13)
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig("ps8_ex2b_plot.png", dpi=150)
plt.show()
```

**Output:**

```text
area of stability region, explicit Euler: 3.134  (exact: pi = 3.142)
area of stability region, Heun (RK2)    : 5.852
Heun, stable part of the real axis      : -1.98 ... -0.02  (exact: -2 < z < 0)
```

![Stability regions (blue: $|R(z)| < 1$). Left: explicit Euler, the disc $|1 + z| < 1$. Right: Heun's method, $|1 + z + z^2/2| < 1$; the red dashed circle is the Euler boundary.](ps8_ex2b_plot.png)

**Comparison:**

| | Explicit Euler | Heun (RK2) |
|:--|:--|:--|
| $R(z)$ | $1 + z$ | $1 + z + z^2/2$ |
| shape | disc, centre $-1$, radius 1 | oval, centre $-1$, extends to $\pm\sqrt3\,i$ at $x = -1$ |
| real interval | $-2 < z < 0$ | $-2 < z < 0$ (same) |
| area | $\pi \approx 3.14$ | $\approx 5.85$ (numerically) |
| imaginary axis | $\lvert R(iy)\rvert^2 = 1 + y^2$ | $\lvert R(iy)\rvert^2 = 1 + y^4/4$ |
| A-stable | no | no |

- **The Euler disc lies completely inside the Heun region** (red circle inside the blue oval). Every step size that is stable for Euler is also stable for Heun. Proof: for $|w| = |1 + z| < 1$, $|1 + w^2| \le 1 + |w|^2 < 2$.
- **For real negative $\lambda$ (pure decay, e.g. the overdamped circuit) both methods have the same limit $h < 2/|\lambda|$.** The advantage of Heun is in the complex directions: **damped oscillations** with $\lambda = -\alpha \pm i\omega_d$ remain stable for larger $h$.
- **Neither region contains the imaginary axis.** For an undamped oscillation both methods amplify the amplitude in every step, Euler by $1 + (h\omega)^2$, Heun only by $1 + (h\omega)^4/4$ (same result as week 7, section 6.2). For small $h\omega$, Heun is much better.
- **Both are only conditionally stable.** For stiff problems (large $|\lambda|$) an A-stable implicit method (backward Euler, trapezoidal, the left half-plane in the lecture plots) allows much larger steps. Heun's advantage over Euler is accuracy (order 2), not stability on the real axis.
