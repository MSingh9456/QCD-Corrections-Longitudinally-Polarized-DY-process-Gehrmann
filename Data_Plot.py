import matplotlib.pyplot as plt
import math

# Update this with the path to your .txt file
filename = 'Eqn_14_Final.txt'

# Read the data from file
column1 = []
column11 = []

with open(filename, 'r') as file:
    for line in file:
        if line.strip():  # Skip empty lines
            parts = line.split()
            if len(parts) >= 10:
                try:
                    x_val = float(parts[0])
                    y_val = float(parts[10])
                    column1.append(x_val)
                    column11.append(y_val)
                except ValueError:
                    continue

# Plot the data
plt.figure(figsize=(10, 6))
plt.plot(column1, column11, marker='o', linestyle='-')
plt.xlabel(r'$x_F$')
plt.ylabel(r'$\frac{d\sigma}{dM dx_F}(\text{nb/GeV})$')
plt.title(r'Drell-Yan Cross Section with CT10nlo PDF Set ')
plt.yscale('log')  # Log scale on y-axis
#plt.grid(False, which='both', linestyle='--', linewidth=0.5)
plt.tight_layout()
plt.show()


