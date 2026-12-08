import matplotlib.pyplot as plt
import numpy as np


def main():
    data = np.loadtxt("demos/output_legendre.txt", comments="#", delimiter=" ", ndmin=2)

    x, ys = data[:, 0], data[:, 1:]

    fig1, ax1 = plt.subplots()
    fig2, ax2 = plt.subplots()

    # Plot Legendre polynomials
    for i in range(1, ys.shape[1] + 1, 2):
        ax1.plot(x, ys[:, i], label=f"P_{i-1}(x)")

    ax1.set_xlabel("x")
    ax1.set_ylabel("y")
    ax1.set_title("Legendre Polynomials")
    if ys.shape[1] > 1:
        ax1.legend()
    ax1.grid(True, alpha=0.3)
    fig1.tight_layout()
    fig1.savefig("docs/pictures/legendre.png", dpi=150)

    # Plot derivatives
    for i in range(2, ys.shape[1], 2):
        ax2.plot(x, ys[:, i], label=f"P_{i-1}'(x)")

    ax2.set_xlabel("x")
    ax2.set_ylabel("y")
    ax2.set_title("Legendre Derivatives")
    if ys.shape[1] > 1:
        ax2.legend()
    ax2.grid(True, alpha=0.3)
    fig2.tight_layout()
    fig2.savefig("docs/pictures/legendre_derivatives.png", dpi=150)


if __name__ == "__main__":
    main()