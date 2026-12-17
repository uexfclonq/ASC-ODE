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
