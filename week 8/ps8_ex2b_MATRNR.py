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
