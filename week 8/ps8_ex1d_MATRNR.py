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
