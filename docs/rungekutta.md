# Runge-Kutta methods

*Exercises 19.5 of the [lecture notes](https://jschoeberl.github.io/IntroSC/ODEs/RungeKutta.html). Author of this part: Sacha Dubois.*

A Runge-Kutta method with $s$ stages is given by its Butcher tableau $(a, b, c)$:

$$k_j = f\Big(y_n + \tau \sum_{l=1}^{s} a_{jl}\, k_l\Big), \qquad
y_{n+1} = y_n + \tau \sum_{j=1}^{s} b_j\, k_j .$$

If $a$ is strictly lower triangular, the stages can be computed one after the other
(explicit method). Otherwise all stages are coupled and a non-linear system is solved by
Newton's method (`ImplicitRungeKutta` in `src/implicitRK.hpp`).

## How to run

```bash
cd build
cmake ..
make
./rk_tableaus       # Butcher tableaus from computeABfromC
./rk_gausspoints    # Gauss points with AutoDiff + Newton
./rk_convergence    # orders of convergence
./rk_compare        # long-time behaviour
python ../demos/plot_rk.py
```

## Butcher tableaus from the nodes

`computeABfromC(c)` computes $a$ and $b$ from the nodes $c$, such that the quadrature rules
$\sum_l a_{jl}\,p(c_l) = \int_0^{c_j} p$ and $\sum_j b_j\,p(c_j) = \int_0^1 p$ are exact for
polynomials $p$ of degree $< s$. `rk_tableaus` compares the result with the tabulated tableaus
of Gauss-Legendre 2 and 3, and Radau IIA 2 and 3
(e.g. Radau IIA 2: $c = (1/3, 1)$, $a = \begin{pmatrix} 5/12 & -1/12 \\ 3/4 & 1/4 \end{pmatrix}$,
$b = (3/4, 1/4)$):

| method | max $\lvert a - a_{tab}\rvert$ | max $\lvert b - b_{tab}\rvert$ |
|---|---|---|
| Gauss-Legendre 2 | $1.1\cdot10^{-16}$ | $1.1\cdot10^{-16}$ |
| Radau IIA 2 | $1.1\cdot10^{-16}$ | $1.1\cdot10^{-16}$ |
| Gauss-Legendre 3 | $1.1\cdot10^{-16}$ | $2.2\cdot10^{-16}$ |
| Radau IIA 3 | $1.1\cdot10^{-16}$ | $1.1\cdot10^{-16}$ |

The tableaus are recovered up to rounding errors. The nodes from `GaussLegendre` and
`GaussRadau` also agree with the tabulated ones.

## Computing the Gauss points ourselves

The Gauss nodes on $[0,1]$ are the roots of the Legendre polynomial $P_s$ on $[-1,1]$,
mapped by $c = (1+z)/2$. `rk_gausspoints.cpp` evaluates $P_s$ by the recurrence
$k P_k = (2k-1)\,x\,P_{k-1} - (k-1)\,P_{k-2}$ for the type `AutoDiff<1>`, which gives
$P_s(z)$ and $P_s'(z)$ at the same time, and applies Newton's method
$z \leftarrow z - P_s(z)/P_s'(z)$ with the initial guesses
$z_i = \cos\big(\pi\,(i+0.75)/(s+0.5)\big)$.
The same template works for `double` and for `AutoDiff`, thanks to the operators of section 18.

For $s = 1,\dots,8$ the nodes agree with `GaussLegendre` up to $1.1\cdot 10^{-16}$.

## Explicit Runge-Kutta

`src/explicitRK.hpp` contains `ExplicitRungeKutta` with the same constructor as
`ImplicitRungeKutta`, so both can be exchanged:

```cpp
ExplicitRungeKutta stepper(rhs, RK4A, RK4B, RK4C);    // classical RK4
ImplicitRungeKutta stepper(rhs, Gauss2a, Gauss2b, Gauss2c);
```

The constructor throws if $a$ is not strictly lower triangular. In `doStep`, stage $j$ uses
only the slopes $k_1,\dots,k_{j-1}$, so no Newton iteration is needed.
Tableaus are provided for the explicit Euler, mid-point, Heun and the classical RK4 method.

## Order of convergence

Mass-spring system $x'' = -x$, $x(0) = 1$, $x'(0) = 0$, up to $T = 2\pi$,
error $\lvert y_N - (\cos T, -\sin T)\rvert$, with $N = 8, 16, \dots, 131072$ steps
(`rk_convergence.cpp`). The observed order is $\log_2(e(\tau)/e(\tau/2))$ for the smallest $\tau$
where the error is still above $10^{-11}$:

| method | stages | expected order | observed |
|---|---|---|---|
| Gauss-Legendre | 1, 2, 3, 4 | $2s$ = 2, 4, 6, 8 | 2.00, 4.00, 6.00, 7.98 |
| Radau IIA | 1, 2, 3, 4 | $2s-1$ = 1, 3, 5, 7 | 1.00, 3.00, 5.00, 6.99 |
| explicit Euler, mid-point, Heun, RK4 | 1, 2, 2, 4 | 1, 2, 2, 4 | 1.00, 2.00, 2.00, 4.00 |

![convergence](pictures/rk_convergence.png)

We observe the orders $2s$ (Gauss-Legendre) and $2s-1$ (Radau IIA).
Mid-point and Heun give exactly the same errors here: for a linear ODE, both methods compute
$y_{n+1} = (1 + \tau A + \tfrac{\tau^2}{2}A^2)\,y_n$.

**Very small time-steps.** The error does not go below about $10^{-14}$: in every step,
rounding errors of size $10^{-16}$ are made. Once the discretization error is smaller,
these rounding errors dominate. With more steps they add up, so the error even grows slightly
again ($\approx 3\cdot10^{-14}$ with 131072 steps). High-order methods reach this limit already with
few steps (Gauss 4: about 128 steps), so very small time-steps only cost time.
For implicit methods, Newton's method stops at a residual of $10^{-10}$, but it converges
quadratically, so the last iteration is already much more accurate.

## Long-time behaviour

Mass-spring system over 50 periods with the large time-step $\tau = 0.5$
(`rk_compare.cpp`), energy $E = \tfrac12(x^2 + v^2)$, exact value $0.5$:

| method | energy at the end |
|---|---|
| RK4 (explicit) | 0.438 |
| Gauss-Legendre 2 | 0.500 |
| Radau IIA 2 | 0.173 |
| Gauss-Legendre 3 | 0.500 |
| Radau IIA 3 | 0.4987 |

![energy](pictures/rk_energy.png)

* **Gauss-Legendre** keeps the energy exactly: its stability function satisfies
  $\lvert R(i y)\rvert = 1$ on the imaginary axis (like Crank-Nicolson, which is Gauss-Legendre 1).
* **Radau IIA** damps the oscillation ($\lvert R(i y)\rvert < 1$). This numerical damping is
  wanted for stiff problems (L-stability), but it is wrong for undamped oscillations.
  With more stages (order 5) the damping is much smaller.
* **RK4** also loses energy slowly, because $\lvert R(i y)\rvert < 1$ for small $y$; for
  $\tau > 2\sqrt 2$ it would become unstable.
