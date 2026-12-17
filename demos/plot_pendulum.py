"""Plot the explicit-Euler pendulum output.

Run the demo from the build directory, then run this script there:
    ./test_pendulum
    python ../demos/plot_pendulum.py
The figure is saved to docs/pictures/autodiff_pendulum.png.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
OUTPUT = Path("output_test_pendulum.txt")


def main():
    data = np.loadtxt(OUTPUT, ndmin=2)
    if data.shape[1] != 3:
        raise ValueError(f"{OUTPUT} must contain time, angle, and angular velocity")

    time, angle, angular_velocity = data.T
    fig, axes = plt.subplots(3, 1, figsize=(7, 8), dpi=150)

    axes[0].plot(time, angle, color="#2a78d6", linewidth=1.5)
    axes[0].set_ylabel("angle θ (rad)")
    axes[0].set_title("Explicit Euler pendulum (τ = 0.1)", loc="left")

    axes[1].plot(time, angular_velocity, color="#eb6834", linewidth=1.5)
    axes[1].set_ylabel("angular velocity ω (rad/s)")

    axes[2].plot(angle, angular_velocity, color="#1baf7a", linewidth=1.2)
    axes[2].set_xlabel("angle θ (rad)")
    axes[2].set_ylabel("angular velocity ω (rad/s)")
    axes[2].set_title("phase portrait", loc="left")

    for ax in axes:
        ax.grid(True, color="#e6e6e6")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[1].set_xlabel("time t (s)")
    axes[0].set_xticklabels([])

    fig.tight_layout()
    destination = HERE.parent / "docs" / "pictures" / "autodiff_pendulum.png"
    fig.savefig(destination)
    print(f"saved figure to {destination}")


if __name__ == "__main__":
    main()
