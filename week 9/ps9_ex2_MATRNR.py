"""Problem sheet 9, exercise 2.

Series RLC circuit without source (capacitor charged to 1 V at t = 0):

    di/dt = -(R/L) i - (1/L) v        i(0) = 0 A
    dv/dt =  (1/C) i                  v(0) = 1 V

Solved with
    (a) one right-hand-side function odefun(t, y) in the format of solve_ivp
    (b) an own 4th-order Runge-Kutta function rk4(odefun, tspan, y0)
    (c) scipy.integrate.solve_ivp (RK45, Dormand-Prince) for comparison
on t = 0 ... 1 s with h = 0.01 s, R = 50 Ohm, L = 5 H, C = 1e-4 F.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.linalg import expm   # only for the exact reference solution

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


# ---------------- (a) right-hand side of the ODE system ----------------
def odefun(t, y):
    """Derivatives [di/dt, dv/dt] for the state y = [i, v] (solve_ivp format)."""
    i, v = y
    didt = -(R / L) * i - (1 / L) * v
    dvdt = (1 / C) * i
    return np.array([didt, dvdt])

# the same function as a lambda (anonymous function) would be:
# odefun = lambda t, y: np.array([-(R / L) * y[0] - y[1] / L, y[0] / C])


# ---------------- (b) own 4th-order Runge-Kutta method ----------------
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


# ---------------- (c) solve with both methods ----------------
tout, y_rk4 = rk4(odefun, tspan, y0)
sol = solve_ivp(odefun, [t0, tfinal], y0, method='RK45', t_eval=tspan)
i_rk4, v_rk4 = y_rk4            # row 0 = current, row 1 = voltage
i_ivp, v_ivp = sol.y

# exact solution y(t) = exp(A t) y0 (linear system, A = system matrix)
A = np.array([[-R / L, -1 / L],
              [1 / C, 0.0]])
Ph = expm(A * h)                          # exact propagator for one step
y_ex = np.zeros_like(y_rk4)
y_ex[:, 0] = y0
for n in range(len(tspan) - 1):
    y_ex[:, n + 1] = Ph @ y_ex[:, n]

alpha = R / (2 * L)
omega0 = 1 / np.sqrt(L * C)
omega_d = np.sqrt(omega0**2 - alpha**2)
print(f"solve_ivp: success = {sol.success}, number of f evaluations = {sol.nfev}")
print(f"rk4      : number of f evaluations = {4 * (len(tspan) - 1)}")
print(f"alpha = {alpha:.3f} 1/s, omega0 = {omega0:.3f} 1/s, omega_d = {omega_d:.3f} 1/s, "
      f"period = {2 * np.pi / omega_d:.4f} s")
print(f"eigenvalues of A: {np.linalg.eigvals(A)}")
print(f"|h*lambda| = {h * abs(np.linalg.eigvals(A)[0]):.3f}  (RK4 real stability limit ~2.79)")
print()
print(f"max |v_rk4 - v_exact| = {np.max(np.abs(v_rk4 - y_ex[1])):.2e} V")
print(f"max |v_ivp - v_exact| = {np.max(np.abs(v_ivp - y_ex[1])):.2e} V")
print(f"max |i_rk4 - i_exact| = {np.max(np.abs(i_rk4 - y_ex[0])):.2e} A")
print(f"max |i_ivp - i_exact| = {np.max(np.abs(i_ivp - y_ex[0])):.2e} A")
print(f"max |v_rk4 - v_ivp|   = {np.max(np.abs(v_rk4 - v_ivp)):.2e} V")
print(f"max |i_rk4 - i_ivp|   = {np.max(np.abs(i_rk4 - i_ivp)):.2e} A")

# order check of the own rk4: halve h, the error should drop by 2^4 = 16
print("\n   h       max|v_rk4 - v_exact|")
for hh in [0.02, 0.01, 0.005, 0.0025]:
    ts = np.linspace(t0, tfinal, int(round((tfinal - t0) / hh)) + 1)
    _, yy = rk4(odefun, ts, y0)
    Pe = expm(A * hh)
    ye = y0.copy()
    err = 0.0
    for n in range(1, len(ts)):
        ye = Pe @ ye
        err = max(err, abs(yy[1, n] - ye[1]))
    print(f"{hh:7.4f}   {err:.3e}")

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
fig.savefig("ps9_ex2_plot.png", dpi=150)
plt.show()

# ---------------- comments: comparison of the two methods ----------------
# * Both curves lie on top of each other: a damped oscillation of v and i with
#   period 2*pi/omega_d = 0.141 s and envelope exp(-alpha t), alpha = R/(2L) = 5 1/s.
#   v starts at 1 V with zero slope (i(0) = 0), i starts at 0 and first becomes
#   negative (di/dt(0) = -v0/L = -0.2 A/s): the capacitor discharges through L and R.
# * Own RK4 (h = 0.01 s, 400 f evaluations) has a max. voltage error of 1.1e-3 V
#   compared with the exact solution; its error falls by 16 when h is halved (order 4).
# * solve_ivp (RK45) chooses its own step sizes (356 f evaluations here); with the
#   default tolerances (rtol = 1e-3, atol = 1e-6) its max. voltage error is 0.9e-3 V,
#   about the same as RK4, although it uses a 5th-order formula. t_eval only selects
#   the output times, it does not fix the internal step size.
# * The largest difference between the methods (2e-3 V, 9e-6 A) is 0.2 % of the
#   amplitude, too small to be seen in the plot.
