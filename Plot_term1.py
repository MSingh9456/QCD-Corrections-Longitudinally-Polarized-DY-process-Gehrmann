import numpy as np
import matplotlib.pyplot as plt

# Load data from file
# Assuming columns: Q2  cross_section
data = np.loadtxt("Eqn_14_Term1_sigmaDY_vs_xf.txt")

x_F = data[:, 0]
cross_section = data[:, 1]

# Plot
plt.figure(figsize=(8,6))
plt.plot(x_F, cross_section, marker='o', linestyle='-', color='b', label=r"$\frac{d\sigma}{dMdx_F}$")

plt.xlabel(r"$x_F$", fontsize=14)
plt.ylabel(r"$\frac{d\sigma}{dMdx_F} \,(\mathrm{nb/GeV})$", fontsize=14)
plt.title("Differential Cross Section Term 1", fontsize=16)
#plt.yscale("log")   # <-- log scale on y-axis
plt.grid(True, linestyle="--", alpha=0.6)
plt.legend()
plt.tight_layout()
plt.show()

