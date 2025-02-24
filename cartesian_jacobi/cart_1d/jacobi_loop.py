import numpy as np
import matplotlib.pyplot as plt

# Load x values from file
x = np.loadtxt("x.dat")

# Load u values from main_loop.dat (each row is u at a different iteration)
u_data = np.loadtxt("Jacobi_loop.dat")

# Determine number of iterations (each row in u_data is a timestep)
num_iterations = u_data.shape[0]
num_iterations = 100
# Create a plot
# plt.figure(figsize=(8, 6))

# Plot u(x) at different iterations
for i in range(num_iterations):
    plt.plot(x, u_data[i], label=f"Iteration {i+1}")

print("number of cells used =", len(x))
# Customize plot
plt.xlabel("x")
plt.ylabel("u")
plt.title("Jacobi loop evolution of u(x)")
plt.legend()
plt.grid(True)

# Show plot
plt.show()
