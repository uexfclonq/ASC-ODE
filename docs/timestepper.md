# Timestepping methods
# §17 Time-Stepping Methods: Euler, Crank-Nicolson & Convergence

This page documents the implementation, convergence analysis, and stability study of four single-step ODE solvers for autonomous systems $y'(t) = f(y(t))$ in `ASC-ODE`: **Explicit Euler**, **Improved Euler**, **Implicit Euler**, and **Crank-Nicolson**.

---

## 1. Methods Overview

All steppers inherit from `ASC_ode::TimeStepper` in `src/timestepper.hpp` and implement `doStep(double tau, VectorView<double> y)`.

| Method | Update Formula | Type | Order |
| :--- | :--- | :--- | :---: |
| **Explicit Euler** | $y_{n+1} = y_n + \tau f(y_n)$ | Explicit | $1$ |
| **Improved Euler** | $\tilde{y} = y_n + \frac{\tau}{2} f(y_n), \quad y_{n+1} = y_n + \tau f(\tilde{y})$ | Explicit | $2$ |
| **Implicit Euler** | $y_{n+1} - y_n - \tau f(y_{n+1}) = 0$ | Implicit | $1$ |
| **Crank-Nicolson** | $y_{n+1} - y_n - \frac{\tau}{2}\big(f(y_n) + f(y_{n+1})\big) = 0$ | Implicit | $2$ |

For the implicit methods, the nonlinear equation $F(y) = 0$ is assembled once using the **function algebra** (`IdentityFunction`, `ConstantFunction`, `Parameter`) so that `NewtonSolver` automatically obtains the exact Jacobian $F'(y)$ without hand-coded derivative formulas.

---

## 2. How to Build and Run

From the repository root:

```bash
# Configure and build all targets
cmake -B build
cmake --build build

# 1. Run mass-spring time evolution and convergence study
./build/test_ode

# 2. Run RC circuit simulations (non-stiff and stiff cases)
./build/test_rc

# 3. Run the automated Catch2 convergence order tests
ctest --test-dir build --output-on-failure
```

## 3. Convergence results

For the mass-spring problem $m=k=1$, $y(0)=(1,0)$, $T=2\pi$, `test_ode.cpp` computes the error $\|y_N-y(T)\|$ for $N=2^4,\ldots,2^{12}$. The measured convergence orders are the expected first or second order:

| Method | Expected order | Measured order from automated test |
| :--- | :---: | :---: |
| Explicit Euler | 1 | 1.00 |
| Improved Euler | 2 | 2.00 |
| Implicit Euler | 1 | 1.00 |
| Crank-Nicolson | 2 | 2.00 |

![Mass-spring convergence](pictures/convergence.png.PNG)

The measured implementation also follows the stability properties of the methods: explicit Euler injects energy as $T$ increases, improved Euler is also affected by long-time phase and energy errors, implicit Euler damps the solution, and Crank-Nicolson preserves the amplitude of this conservative linear oscillator much better over long integration intervals.

## 4. RC-circuit results and stiffness

`test_rc.cpp` augments the state with time to obtain an autonomous system

$$
U_C'(t)=\frac{U_0(t)-U_C(t)}{RC},\qquad U_0(t)=\cos(100\pi t),\qquad t'(t)=1.
$$

For $R=C=1$, $RC=1$ and the homogeneous time scale is not extreme; this is the non-stiff case. For $R=100$, $C=10^{-6}$, $RC=10^{-4}$ and the homogeneous eigenvalue is $-10^4$, so the stiff case has a fast transient even though the forcing frequency is moderate.

The two parameter sets are simulated with explicit Euler, implicit Euler and Crank-Nicolson. The stiff case is expected to be stable only for sufficiently small explicit Euler steps, while implicit Euler strongly damps fast components and Crank-Nicolson remains oscillatory without artificial damping.

![RC-circuit results](pictures/rc_circuit.png.PNG)

## 5. Automated verification

`test_convergence.cpp` uses Catch2 to compare $N=1024$ and $N=2048$ and verifies

$$
p=\log_2\left(e(\tau)/e(\tau/2)\right)
$$

for each method. It passes with a tolerance of $\pm0.1$ for all four expected orders.
