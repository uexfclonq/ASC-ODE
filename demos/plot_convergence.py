import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("errors.txt")
tau = data[:, 0]

plt.figure(figsize=(7, 5))
plt.loglog(tau, data[:, 1], "o-", label="Explicit Euler (O(tau))")
plt.loglog(tau, data[:, 2], "s-", label="Improved Euler (O(tau^2))")
plt.loglog(tau, data[:, 3], "^-", label="Implicit Euler (O(tau))")
plt.loglog(tau, data[:, 4], "d-", label="Crank-Nicolson (O(tau^2))")

plt.loglog(tau, tau, "k:", alpha=0.6, label="slope 1")
plt.loglog(tau, tau**2, "k--", alpha=0.6, label="slope 2")

plt.xlabel(r"time step $\tau$")
plt.ylabel(r"error $\|y_N - y(T)\|$")
plt.title("Convergence Order (Mass-Spring, T = 2pi)")
plt.legend()
plt.grid(True, which="both", alpha=0.3)
plt.tight_layout()
plt.savefig("convergence.png", dpi=150)
plt.show()