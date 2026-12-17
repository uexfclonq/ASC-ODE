# Mechanical systems

The `mechsystem` part of the project models point masses connected by springs
and fixed-distance constraints. The C++ implementation is in
`mechsystem/mass_spring.hpp`; `mechsystem/bind_mass_spring.cpp` exposes the
three-dimensional system to Python.

## Mass-spring systems

A `MassSpringSystem<D>` stores masses, fixed points, springs, constraints, and
gravity. A connector returned by `addMass` or `addFix` identifies an endpoint
for a spring or constraint.

```python
from mass_spring import *

mss = MassSpringSystem3d()
mss.gravity = (0, 0, -9.81)

mass = mss.add(Mass(1.0, (1, 0, 0)))
anchor = mss.add(Fix((0, 0, 0)))
mss.add(Spring(1.0, 10.0, (anchor, mass)))

mss.simulate(0.1, 10)
print(mss.getState())
```

`Spring(length, stiffness, connectors)` connects two masses, or a mass and a
fixed point. `getState()` returns the mass positions as a flat vector, with
`D` coordinates per mass.

The system's right-hand side, `MSS_Function`, evaluates gravity, spring forces,
and any constraint forces. Its exact Jacobian includes the derivatives of the
spring forces and the constraint terms.

## Distance constraints

A distance constraint keeps two connectors at a fixed distance `length`.
For endpoints \(p_1\) and \(p_2\), the implementation uses

\[
c(x) = |p_2-p_1|^2 - l^2 = 0.
\]

One Lagrange multiplier is added to the solver state for each constraint. The
augmented state is ordered as mass positions followed by multipliers. The
mass function is a `Projector`: it acts on the mass coordinates and is zero
on the multiplier coordinates. `MSS_Function` returns the constraint equation
in each multiplier row and applies the corresponding constraint force to the
mass rows. `MassSpringSystem` packs this augmented state for the solver and
copies the resulting positions, velocities, accelerations, and multipliers
back afterward.

Use the generalized-\(\alpha\) solver for constrained systems:

```python
mss.simulate(tend=1.0, steps=100, rhoinf=0.8)
```

The optional `rhoinf` parameter controls high-frequency numerical damping.
The default is `0.8`; setting it to `1.0` removes this damping. Constraint
multipliers can be inspected with `getConstraintMultipliers()`.

The explicit Störmer-Verlet method does not solve the constraint equations.
When constraints are present, the Python `simulateVerlet` binding instead
routes the call through generalized-\(\alpha\); without constraints it uses
Störmer-Verlet as usual.

## Exact derivative check

The small C++ executable `test_mass_spring_derivative` compares
`MSS_Function::evaluateDeriv` with a centered finite-difference Jacobian for a
system containing both a spring and a distance constraint. Build and run it
from the project root:

```sh
cmake -S . -B build
cmake --build build --target test_mass_spring_derivative
./build/mechsystem/test_mass_spring_derivative
```

The executable prints the maximum absolute difference and returns a failing
status if it is at least \(10^{-6}\).

## Mechanical examples

`mechsystem/test_mass_spring.py` contains setup functions for a spring
double-pendulum, a constrained double-pendulum, a spring chain, a constrained
pendulum, a crane-like beam structure, and a spinning top made from three
distance-constrained masses. The spinning top starts with tangential velocities
consistent with rotation.

Build the Python extension and run the crane trajectory example with:

```sh
cmake -S . -B build
cmake --build build --target mass_spring
cd mechsystem
python test_mass_spring.py
```

The script plots the mass trajectories in the \(xz\) plane. Other structures
can be simulated by passing their setup function to `simulate`, for example
`simulate(setup_spinning_top, 5, 500)`.

The following figure shows each setup over a short simulation. Gravity-driven
systems are projected into the \(xz\) plane; the spinning top is shown in the
\(xy\) plane so its rotation is visible. The top and crane use different
durations to show their motion clearly.

```{image} pictures/mechanical_setup_trajectories.png
:alt: Trajectories of masses in six mechanical setups
:width: 100%
:align: center
```

In the spring double-pendulum and chain, gravity stretches the springs and
the masses move differently as the connected system responds. The constrained
double pendulum instead moves along linked arcs while maintaining both fixed
lengths; the single constrained pendulum follows a circular arc. In the
spinning top, the three masses rotate around the center while preserving the
triangular shape. The crane-like structure has much stiffer beams, so its
trajectories show only small deflections and vibrations around the initial
shape.

## Energy and stability exercises

`mechsystem/exercise_mechanics.py` runs the numerical comparisons and plots
described below. Run it from the project root after building the extension:

```sh
python mechsystem/exercise_mechanics.py
```

The script compares the pendulum energy over 1000 periods for explicit Euler,
implicit Euler, Crank-Nicolson, and Störmer-Verlet. It also simulates a
fixed-end spring chain with Störmer-Verlet, computes the eigenvalues of its
linearized stiffness matrix, and compares the predicted stability limit
\(\tau_{\max}=2/\sqrt{\lambda_{\max}}\) with a numerically measured limit.

The energy plot shows the long-time behavior of the four methods:

```{image} pictures/mechanical_pendulum_energy.png
:alt: Pendulum energy over 1000 periods for four time-stepping methods
:width: 80%
:align: center
```

For the chain used in the example, the predicted and measured Verlet
stability limits agree:

```{image} pictures/mechanical_verlet_stability.png
:alt: Predicted and measured Störmer-Verlet stability limits for a spring chain
:width: 80%
:align: center
```

Finally, it plots the squared-distance constraint \(c(x)\) and the Lagrange
multiplier for the constrained pendulum for \(\rho^\infty=1\) and
\(\rho^\infty=0.8\). The constraint should remain close to zero in both
cases; the multiplier is more strongly damped for \(\rho^\infty=0.8\).

```{image} pictures/mechanical_pendulum_constraint.png
:alt: Constraint residual and Lagrange multiplier for two generalized-alpha parameters
:width: 80%
:align: center
```
