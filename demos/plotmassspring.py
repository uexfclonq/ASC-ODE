import sys
import numpy as np
import matplotlib.pyplot as plt

filename = sys.argv[1] if len(sys.argv) > 1 else "output_ee.txt"
data = np.loadtxt(filename)

t = data[:, 0]
pos = data[:, 1]
vel = data[:, 2]

exact_pos = np.cos(t)
exact_vel = -np.sin(t)

# Time Evolution Plot
plt.figure(figsize=(8, 4))
plt.plot(t, exact_pos, "k--", label="exact solution")
plt.plot(t, pos, label="position")
plt.plot(t, vel, label="velocity")
plt.xlabel("time t")
plt.ylabel("value")
plt.title(f"Mass-Spring Time Evolution ({filename})")
plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig("massspring_time.png", dpi=150)

# Phase Plot
plt.figure(figsize=(5, 5))
plt.plot(exact_pos, exact_vel, "k--", label="exact solution")
plt.plot(pos, vel, label="numerical")
plt.scatter([pos[0]], [vel[0]], color="tab:blue", zorder=5, label="start")
plt.xlabel("position")
plt.ylabel("velocity")
plt.title(f"Mass-Spring Phase Plot ({filename})")
plt.axis("equal")
plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig("massspring_phase.png", dpi=150)

plt.show()