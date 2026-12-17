import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "build" / "mechsystem"))
from mass_spring import DistanceConstraint, Fix, Mass, MassSpringSystem3d, Spring


GRAVITY = 9.81
PENDULUM_LENGTH = 1.0
INITIAL_ANGLE = 0.1
PERIOD = 2 * math.pi * math.sqrt(PENDULUM_LENGTH / GRAVITY)


def pendulum_energy(angle, angular_velocity):
    return (
        0.5 * PENDULUM_LENGTH**2 * angular_velocity**2
        + GRAVITY * PENDULUM_LENGTH * (1 - math.cos(angle))
    )


def pendulum_rhs(angle, angular_velocity):
    return angular_velocity, -GRAVITY / PENDULUM_LENGTH * math.sin(angle)


def solve_implicit_step(angle, angular_velocity, step_size, crank_nicolson):
    old_angle = angle
    old_velocity = angular_velocity
    old_acceleration = -GRAVITY / PENDULUM_LENGTH * math.sin(old_angle)
    theta = old_angle + step_size * old_velocity
    velocity = old_velocity + step_size * old_acceleration
    weight = 0.5 if crank_nicolson else 1.0

    for _ in range(12):
        acceleration = -GRAVITY / PENDULUM_LENGTH * math.sin(theta)
        if crank_nicolson:
            residual_angle = (
                theta - old_angle - 0.5 * step_size * (old_velocity + velocity)
            )
            residual_velocity = (
                velocity
                - old_velocity
                - 0.5 * step_size * (old_acceleration + acceleration)
            )
        else:
            residual_angle = theta - old_angle - step_size * velocity
            residual_velocity = velocity - old_velocity - step_size * acceleration

        if max(abs(residual_angle), abs(residual_velocity)) < 1e-12:
            break

        jacobian_00 = 1.0
        jacobian_01 = -weight * step_size
        jacobian_10 = (
            weight
            * step_size
            * GRAVITY
            / PENDULUM_LENGTH
            * math.cos(theta)
        )
        jacobian_11 = 1.0
        determinant = jacobian_00 * jacobian_11 - jacobian_01 * jacobian_10
        delta_angle = (
            jacobian_11 * residual_angle - jacobian_01 * residual_velocity
        ) / determinant
        delta_velocity = (
            jacobian_00 * residual_velocity - jacobian_10 * residual_angle
        ) / determinant
        theta -= delta_angle
        velocity -= delta_velocity

    return theta, velocity


def simulate_pendulum(method, periods=1000, steps_per_period=100):
    step_size = PERIOD / steps_per_period
    steps = periods * steps_per_period
    angle = INITIAL_ANGLE
    angular_velocity = 0.0
    acceleration = -GRAVITY / PENDULUM_LENGTH * math.sin(angle)
    times = np.empty(steps + 1)
    energies = np.empty(steps + 1)
    times[0] = 0.0
    energies[0] = pendulum_energy(angle, angular_velocity)

    for step in range(1, steps + 1):
        if method == "explicit Euler":
            angle_rate, velocity_rate = pendulum_rhs(angle, angular_velocity)
            angle += step_size * angle_rate
            angular_velocity += step_size * velocity_rate
        elif method == "implicit Euler":
            angle, angular_velocity = solve_implicit_step(
                angle, angular_velocity, step_size, False
            )
        elif method == "Crank-Nicolson":
            angle, angular_velocity = solve_implicit_step(
                angle, angular_velocity, step_size, True
            )
        else:
            angle += step_size * angular_velocity + 0.5 * step_size**2 * acceleration
            next_acceleration = -GRAVITY / PENDULUM_LENGTH * math.sin(angle)
            angular_velocity += 0.5 * step_size * (acceleration + next_acceleration)
            acceleration = next_acceleration

        times[step] = step * step_size
        energies[step] = pendulum_energy(angle, angular_velocity)

    return times / PERIOD, energies


def plot_pendulum_energy():
    fig, ax = plt.subplots()
    initial_energy = pendulum_energy(INITIAL_ANGLE, 0.0)
    for method in (
        "explicit Euler",
        "implicit Euler",
        "Crank-Nicolson",
        "Störmer-Verlet",
    ):
        periods, energy = simulate_pendulum(method)
        ax.plot(periods, energy / initial_energy, label=method)
    ax.set_xlabel("periods")
    ax.set_ylabel("energy / initial energy")
    ax.set_title("Pendulum energy over 1000 periods")
    ax.set_yscale("log")
    ax.grid(True)
    ax.legend()
    return fig


def make_chain(initial_mode, amplitude, stiffness):
    system = MassSpringSystem3d()
    system.gravity = (0, 0, 0)
    anchor = system.add(Fix((0, 0, 0)))
    previous = anchor
    for index, displacement in enumerate(initial_mode):
        position = (index + 1 + amplitude * displacement, 0, 0)
        current = system.add(Mass(1, position))
        system.add(Spring(1, stiffness, (previous, current)))
        previous = current
    return system


def chain_verlet_stability():
    mass_count = 12
    stiffness = 10.0
    amplitude = 1e-5
    stiffness_matrix = np.diag(np.full(mass_count, 2.0 * stiffness))
    stiffness_matrix[-1, -1] = stiffness
    for index in range(mass_count - 1):
        stiffness_matrix[index, index + 1] = -stiffness
        stiffness_matrix[index + 1, index] = -stiffness

    eigenvalues, eigenvectors = np.linalg.eigh(stiffness_matrix)
    highest_mode = eigenvectors[:, -1]
    predicted_step = 2.0 / math.sqrt(eigenvalues[-1])

    def remains_bounded(step_size):
        system = make_chain(highest_mode, amplitude, stiffness)
        for _ in range(20):
            system.simulateVerlet(step_size * 20, 20)
            displacements = [
                mass.pos[0] - (index + 1)
                for index, mass in enumerate(system.masses)
            ]
            if not np.all(np.isfinite(displacements)):
                return False
            if max(abs(value) for value in displacements) > 100 * amplitude:
                return False
        return True

    low = 0.8 * predicted_step
    high = 1.2 * predicted_step
    for _ in range(12):
        middle = 0.5 * (low + high)
        if remains_bounded(middle):
            low = middle
        else:
            high = middle

    print("Mass-spring chain linearized eigenvalues:", eigenvalues)
    print(f"Predicted Verlet limit: {predicted_step:.9f}")
    print(f"Measured Verlet limit:  {low:.9f}")
    print(f"Relative difference:    {(low - predicted_step) / predicted_step:.3%}")
    fig, ax = plt.subplots()
    ax.bar(
        ["eigenvalue prediction", "measured"],
        [predicted_step, low],
        color=["tab:blue", "tab:orange"],
    )
    ax.set_ylabel("maximum stable time step")
    ax.set_title("Störmer-Verlet stability limit for the spring chain")
    ax.grid(axis="y")
    fig.tight_layout()
    return predicted_step, low


def make_pendulum_system():
    system = MassSpringSystem3d()
    system.gravity = (0, 0, -GRAVITY)
    x = PENDULUM_LENGTH * math.sin(INITIAL_ANGLE)
    z = PENDULUM_LENGTH * math.cos(INITIAL_ANGLE)
    mass = system.add(Mass(1, (x, 0, z), (0, 0, 0)))
    anchor = system.add(Fix((0, 0, 0)))
    system.add(DistanceConstraint(PENDULUM_LENGTH, (anchor, mass)))
    return system


def simulate_constrained_pendulum(rhoinf, duration=3.0, step_size=0.01):
    system = make_pendulum_system()
    steps = round(duration / step_size)
    times = np.arange(steps + 1) * step_size
    constraint = np.empty(steps + 1)
    multiplier = np.empty(steps + 1)

    def record(index):
        x, _, z = system.masses[0].pos
        constraint[index] = x * x + z * z - PENDULUM_LENGTH**2
        multiplier[index] = system.getConstraintMultipliers()[0]

    record(0)
    for step in range(1, steps + 1):
        system.simulate(step_size, 1, rhoinf)
        record(step)
    return times, constraint, multiplier


def plot_constrained_pendulum():
    fig, (constraint_ax, multiplier_ax) = plt.subplots(2, 1, sharex=True)
    for rhoinf in (1.0, 0.8):
        times, constraint, multiplier = simulate_constrained_pendulum(rhoinf)
        constraint_ax.plot(times, constraint, label=rf"$\rho^\infty={rhoinf}$")
        multiplier_ax.plot(times, multiplier, label=rf"$\rho^\infty={rhoinf}$")

    constraint_ax.set_ylabel(r"$c(x)$")
    constraint_ax.set_title("Constrained pendulum: constraint and multiplier")
    constraint_ax.grid(True)
    constraint_ax.legend()
    multiplier_ax.set_xlabel("time")
    multiplier_ax.set_ylabel(r"$\lambda$")
    multiplier_ax.grid(True)
    multiplier_ax.legend()
    return fig


if __name__ == "__main__":
    plot_pendulum_energy()
    chain_verlet_stability()
    plot_constrained_pendulum()
    plt.show()
