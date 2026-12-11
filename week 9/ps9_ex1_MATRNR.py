"""Problem sheet 9, exercise 1.

Linear boundary value problem, solved with the finite-difference method:

    (1 + x) y'' = -y' + 8 y,      0 <= x <= 1
    y'(0) = y(0) / 2              (Robin condition at the left end)
    y(1)  = 1                     (Dirichlet condition at the right end)

Central differences on the grid x_i = i*h, i = 0..N:
    y'(x_i)  ~ (y_{i+1} - y_{i-1}) / (2h)
    y''(x_i) ~ (y_{i+1} - 2 y_i + y_{i-1}) / h^2

Interior / left node i (0 <= i <= N-1), multiplied by h^2:
    a_i y_{i-1} + b_i y_i + c_i y_{i+1} = 0
    a_i = (1 + x_i) - h/2,  b_i = -2 (1 + x_i) - 8 h^2,  c_i = (1 + x_i) + h/2

Left boundary, central difference with a ghost point y_{-1}:
    (y_1 - y_{-1}) / (2h) = y_0 / 2   ->   y_{-1} = y_1 - h y_0
Inserted into the equation for i = 0:
    (b_0 - h a_0) y_0 + (a_0 + c_0) y_1 = 0

Right boundary: y_N = 1 (one more row of the matrix: 1 * y_N = 1).

The (N+1) x (N+1) linear system A y = b is solved with numpy.linalg.solve.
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

np.set_printoptions(precision=4, suppress=True, linewidth=120)
print("Matrix A:")
print(A)
print("Right-hand side b:", b)
print()
print(" i    x_i      y_i")
for i in range(N + 1):
    print(f"{i:2d}  {x[i]:5.2f}  {y[i]:8.5f}")


# ---------------- check 1: exact solution with Bessel functions ----------------
# With s = 1 + x the ODE is  s y'' + y' - 8 y = 0, whose solutions are
# I0(2 sqrt(8 s)) and K0(2 sqrt(8 s)).
def basis(xx):
    q = 2 * np.sqrt(8 * (1 + xx))
    dq = 16 / q                                 # dq/dx = 16 / q
    # value and derivative of I0(q(x)) and K0(q(x)); I0' = I1, K0' = -K1
    return iv(0, q), kv(0, q), iv(1, q) * dq, -kv(1, q) * dq


I0_0, K0_0, dI0_0, dK0_0 = basis(0.0)
I0_1, K0_1, _, _ = basis(1.0)
# two conditions for the constants P, Q in y = P I0 + Q K0
M = np.array([[dI0_0 - I0_0 / 2, dK0_0 - K0_0 / 2],   # y'(0) - y(0)/2 = 0
              [I0_1, K0_1]])                           # y(1) = 1
P, Q = np.linalg.solve(M, [0.0, 1.0])
xf = np.linspace(0, 1, 201)
I0f, K0f, _, _ = basis(xf)
y_exact = P * I0f + Q * K0f
I0g, K0g, _, _ = basis(x)
err = np.max(np.abs(y - (P * I0g + Q * K0g)))
print(f"\nmax |y_FD - y_exact| on the grid (h = {h}): {err:.2e}")

# ---------------- check 2: order of the method ----------------
print("\n   h      y(0) FD     max error")
for hh in [0.2, 0.1, 0.05, 0.025]:
    xx = np.linspace(0, 1, int(round(1 / hh)) + 1)
    AA, bb = build_system(xx, hh)
    yy = np.linalg.solve(AA, bb)
    I0x, K0x, _, _ = basis(xx)
    print(f"{hh:6.3f}   {yy[0]:.6f}   {np.max(np.abs(yy - (P * I0x + Q * K0x))):.2e}")
print(f"exact y(0) = {P * I0_0 + Q * K0_0:.6f}")

# ---------------- plot ----------------
fig, ax = plt.subplots(figsize=(6.5, 4.5))
ax.plot(x, y, "-", color="tab:blue", lw=2, label=f"finite differences, h = {h}")
ax.plot(x, y, "o", color="tab:blue", ms=5)
ax.plot(xf, y_exact, "--", color="tab:orange", lw=1.2, label="exact (Bessel functions)")
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_xlim(0, 1)
ax.set_title("(1+x) y'' = -y' + 8y,  y'(0) = y(0)/2,  y(1) = 1")
ax.grid(alpha=0.3)
ax.legend()
fig.tight_layout()
fig.savefig("ps9_ex1_plot.png", dpi=150)
plt.show()
