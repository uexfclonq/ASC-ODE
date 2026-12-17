# Automatic step-size control

*Exercise 20.6 of the [lecture notes](https://jschoeberl.github.io/IntroSC/ODEs/adaptive.html).*

Some ODEs have local features which need small time-steps, while other regions can be passed
with large steps. The step-size control chooses $\tau$ automatically, so that the estimated
error of every step stays below a tolerance. The code is in `src/adaptive.hpp` (interface,
step-size control) and `src/embeddedRK.hpp` (embedded Runge-Kutta methods).

## How to run

```bash
cd build
cmake ..
make
./adaptive_orders       # orders of the Bogacki-Shampine pair
./adaptive_tolerance    # error at the end time against tol
./adaptive_arenstorf    # Arenstorf orbit, 1 km accuracy, comparison with RK4
./adaptive_oregonator   # stiff Oregonator, explicit against implicit pair
./test_adaptive         # automatic tests (Catch2)
python ../demos/plot_adaptive.py
```

`adaptive_oregonator` takes optional arguments `atol rtol` (default `1e-12 1e-6`).

## Implementation

### Interface

A time-stepper which provides an error estimate extends `EmbeddedTimeStepper`:

```cpp
class EmbeddedTimeStepper : public TimeStepper {
  // advances y by tau, returns the estimated local error
  virtual double doStepWithError(double tau, VectorView<double> y) = 0;
  // order p of the method used for the error estimate
  virtual int order() const = 0;
};
```

The estimated error is the norm of the difference of two solutions, a method of order $p$ and
a more accurate one. We continue with the more accurate solution (*local extrapolation*), and
`order()` is the order $p$ of the less accurate one, so the error estimate behaves like
$C\tau^{p+1}$. The norm is the Euclidean norm, or the scaled norm
$\big(\tfrac1d\sum_k ((y_{2,k}-y_{1,k})/(\mathrm{atol}+\mathrm{rtol}\max(|y_{\mathrm{old},k}|,|y_{\mathrm{new},k}|)))^2\big)^{1/2}$
after `setScaledNorm(atol, rtol)`. Two implementations:

* `EmbeddedExplicitRK` (`embeddedRK.hpp`): an explicit Runge-Kutta method with the weights $b$ and
  $\hat b$ sharing all stages, so the error estimate $\tau\lVert\sum_j(b_j-\hat b_j)k_j\rVert$ costs no
  additional evaluation of $f$. Tableaus: Heun-Euler (2,1) and Bogacki-Shampine (3,2),
  `makeBogackiShampine(rhs)`. If the last row of $a$ equals $b$ (*first same as last*), the last
  stage is reused as first stage of the next step, if that step starts at the last accepted
  solution. Bogacki-Shampine then needs 3 instead of 4 evaluations of $f$ per step; `nEvals()`
  counts them.
* `PairedTimeStepper` (`adaptive.hpp`): two independent `TimeStepper` objects, e.g.
  `ImplicitEuler` ($p=1$) and a 2-stage Radau IIA method (order 3). It throws what the
  `NewtonSolver` throws, and leaves `y` unchanged in that case.

### The adaptive loop

```cpp
AdaptiveStats SolveODE_Adaptive(EmbeddedTimeStepper &stepper, double tend, double tau,
                                double tol, VectorView<double> y,
                                std::function<void(double, VectorView<double>)> callback = nullptr,
                                AdaptiveOptions opt = AdaptiveOptions());
```

In every step:

1. $\tau$ is cut to `tend - t`, so we never step beyond `tend`.
2. `y` is saved and `doStepWithError` is called. If Newton did not converge
   (`std::domain_error`), `y` is restored and $\tau \leftarrow \tau/2$.
3. The step is accepted if $\text{errest} \le \tau\cdot\text{tol}$ (error per unit time, as in the
   lecture; with `opt.perUnitStep = false`: $\text{errest}\le\text{tol}$ per step). Otherwise `y` is
   restored. `nan` and `inf` count as too large.
4. The new step is $\tau_{new} = \tau\,\big(0.9\,\text{limit}/\text{errest}\big)^{1/(p+1-q)}$, with
   $q=1$ for the error per unit time ($\tau_{new}=\tau(0.9\,\tau\,\text{tol}/\text{errest})^{1/p}$
   as in the lecture) and $q=0$ per step. The factor is limited to $[0.2, 5]$.

`callback(t, y)` is called for the initial value and after every accepted step. The function
returns `AdaptiveStats` with the number of accepted and rejected steps (and of Newton failures),
which is the main measure of efficiency. If $\tau$ becomes smaller than
$10^{-14}(t_{end}-t_0)$, an exception is thrown instead of looping forever.

## Orders of the Bogacki-Shampine pair

Pendulum $\theta''=-\sin\theta$, $\theta(0)=1$, $\omega(0)=0$, $T=5$, constant steps
(`adaptive_orders.cpp`). Reference: classical RK4 with $2^{17}$ steps. The order is
$\log_2(e(\tau\cdot 2)/e(\tau))$ with respect to the previous row:

| $N$ | error with $b$ | order | error with $\hat b$ | order |
|---|---|---|---|---|
| 20 | $2.4\cdot10^{-3}$ | 3.03 | $5.0\cdot10^{-3}$ | 2.09 |
| 80 | $3.6\cdot10^{-5}$ | 3.02 | $3.3\cdot10^{-4}$ | 1.97 |
| 320 | $5.6\cdot10^{-7}$ | 3.00 | $2.1\cdot10^{-5}$ | 1.99 |
| 1280 | $8.7\cdot10^{-9}$ | 3.00 | $1.3\cdot10^{-6}$ | 2.00 |
| 10240 | $1.7\cdot10^{-11}$ | 3.00 | $2.1\cdot10^{-8}$ | 2.00 |

![orders](pictures/adaptive_orders.png)

The weights $b$ give order 3, $\hat b$ order 2. The estimated error of one step behaves like
$\tau^3 = \tau^{p+1}$: the sum over all steps decreases with order 2.

## Error against the tolerance

Pendulum, $T=20$, start step $\tau=0.1$ (`adaptive_tolerance.cpp`).

| tol | steps | error with extrapolation | error without extrapolation |
|---|---|---|---|
| $10^{-3}$ | 94 | $9.5\cdot10^{-3}$ | $9.3\cdot10^{-3}$ |
| $10^{-4}$ | 289 | $3.1\cdot10^{-4}$ | $1.3\cdot10^{-3}$ |
| $10^{-5}$ | 911 | $9.8\cdot10^{-6}$ | $1.4\cdot10^{-4}$ |
| $10^{-6}$ | 2880 | $3.1\cdot10^{-7}$ | $1.5\cdot10^{-5}$ |
| $10^{-7}$ | 9108 | $9.7\cdot10^{-9}$ | $1.5\cdot10^{-6}$ |
| $10^{-8}$ | 28799 | $3.1\cdot10^{-10}$ | $1.5\cdot10^{-7}$ |

![tolerance](pictures/adaptive_tolerance.png)

* **Without local extrapolation** (we continue with $\hat y$, the solution whose error is
  estimated), the error is proportional to tol: the slope in the log-log plot is $1.00$ and the
  error is about $15\cdot\text{tol}$. In every step, the error is about $\tau\cdot\text{tol}$ and
  the sum over $T/\tau$ steps is proportional to tol.
* **With local extrapolation** (default, as in the lecture) the error is much smaller, but it does
  **not** decrease like tol: the slope is $1.50$. We continue with the more accurate solution of
  order $q>p$, whose global error behaves like $\tau^q$, while the error control gives
  $\tau\sim \text{tol}^{1/p}$. So the error behaves like $\text{tol}^{q/p}$, which is
  $\text{tol}^{3/2}$ for Bogacki-Shampine ($q=3$, $p=2$). The error decreases at least
  proportionally to tol, so the tolerance is a safe upper bound, but "proportional to tol" is
  exactly true only without extrapolation.
* **Implicit Euler + Radau IIA 2** ($p=1$, $q=3$): slope $1.00$ without and $3.00$ with
  extrapolation ($q/p=3$). For tol $\le 10^{-4}$ the error with extrapolation is already at the level
  $10^{-11}$-$10^{-10}$ of the absolute Newton tolerance and does not decrease any more. Since implicit Euler
  has order 1, $\tau\sim$ tol, so this pair needs very many steps for a non-stiff problem
  (957 steps for $\text{tol}=10^{-2}$, 9568 for $10^{-3}$, 95674 for $10^{-4}$).

## Arenstorf orbit

The orbit is periodic with $T=17.0652165601\ldots$, so the error at $T$ is
$\lvert x(T)-x(0)\rvert$, in km with 384000 km per unit (`adaptive_arenstorf.cpp`).
Bogacki-Shampine with step-size control, Euclidean norm of all four components:

| tol | accepted steps | rejected | evaluations of $f$ | error [km] |
|---|---|---|---|---|
| $10^{-3}$ | 637 | 45 | 2092 | 3289 |
| $10^{-4}$ | 2516 | 15 | 7609 | 118 |
| $10^{-5}$ | 8060 | 6 | 24205 | 4.00 |
| $3.2\cdot10^{-6}$ | 14338 | 6 | 43039 | **0.71** |
| $10^{-6}$ | 25498 | 6 | 76519 | 0.13 |
| $10^{-7}$ | 80634 | 7 | 241931 | 0.004 |

The largest tolerance of this list with an error below 1 km is $\text{tol}=3.2\cdot10^{-6}$ with
14338 steps (43039 evaluations of $f$).

![arenstorf](pictures/adaptive_arenstorf.png)

The step is about $10^{-2}$ on the long smooth parts. It falls to $1.5$-$2\cdot10^{-3}$ at the four
closest approaches to the earth ($t\approx1.1,\ 6.0,\ 11.1,\ 15.9$), and to about $10^{-6}$ close to
the moon, where the orbit starts and ends ($x_1(0)=0.994$ is only about 2400 km from the centre of the moon).

**Classical RK4 with constant step.** The smallest number of steps with an error below 1 km is
$N=107027$ (found by bisection, all $N$ up to $107226$ are fine), which means 428108 evaluations
of $f$:

| $N$ | evaluations of $f$ | error [km] |
|---|---|---|
| 12800 | 51200 | 4723 |
| 25600 | 102400 | 361 |
| 51200 | 204800 | 20.3 |
| 102400 | 409600 | 1.20 |
| 107027 | 428108 | 1.00 |

Adaptive Bogacki-Shampine needs about 10 times fewer evaluations of $f$ for the same accuracy, though
only order 3 against order 4: RK4 must use the small step needed near the moon on the whole orbit.
For small $N$ the error of RK4 is not even monotone ($N=800$: $8\cdot10^5$ km, $N=1600$:
$3\cdot10^7$ km), a constant step is too coarse for the fast passage close to the moon.
The period given in the lecture notes, $17.0652166$, differs from the exact one by $4\cdot10^{-8}$,
which changes $x(T)$ by less than 0.1 km, so the result does not depend on it.

## Oregonator

Stiff system with $c_3$ down to $10^{-11}$ and $c_1\approx0.05$, on $[0,300]$ with the scaled norm,
$\text{atol}=10^{-12}$, $\text{tol}=1$ per step (`adaptive_oregonator.cpp`), start $\tau=10^{-6}$.
Explicit pair: Bogacki-Shampine. Implicit pair: implicit Euler ($p=1$) and Radau IIA with
2 stages (order 3), whose Butcher tableau comes from `GaussRadau` and `computeABfromC`.

| rtol | explicit: accepted (rejected) | explicit time | implicit: accepted (rejected) | implicit time |
|---|---|---|---|---|
| $10^{-3}$ | 12 639 668 (319) | 2.1 s | 3 618 (223) | 0.02 s |
| $10^{-4}$ | 12 639 850 (244) | 2.1 s | 10 250 (38) | 0.05 s |
| $10^{-6}$ | 12 640 439 (233) | 2.3 s | 63 460 (0) | 0.28 s |
| $10^{-8}$ | 12 640 710 (230) | 2.2 s | 225 188 (0) | 0.93 s |

![oregonator](pictures/adaptive_oregonator.png)

* The number of steps of the explicit method does **not** depend on the tolerance: the
  step is limited by stability, not by accuracy (the eigenvalues of the Jacobian reach $-4\cdot10^5$).
  The error estimator detects the beginning instability and reduces $\tau$, so that $\tau\lambda$
  stays inside the stability region, even when the solution is smooth. In the plot of $\tau(t)$,
  the step is about $5\cdot10^{-6}$ right after each peak and then grows to about $4\cdot10^{-2}$ before the next one.
* The implicit pair needs 200 times fewer steps for $\text{rtol}=10^{-6}$ (63460 against
  12.6 million), and a step is more expensive (Newton with a $10\times10$ matrix), but still
  it is about 8 times faster. Its step is determined by accuracy, so the number of steps grows
  when the tolerance is decreased. No Newton failure occured.
* Both methods give the same solution at $t=300$ up to $10^{-4}$ relative error, except for $c_3$,
  which is tiny ($4\cdot10^{-11}$) and differs by 1 %.
* The scaled norm is meant for components of very different size ($10^{-11}$ to $10^{-1}$): the
  Euclidean norm only sees the large components, as the lecture notes say.
* The lecture mentions about 300 steps on $[0,50]$ for the implicit method. That is for the
  3-stage Radau IIA method of scipy with its own error estimator of higher order. With implicit
  Euler as estimator ($p=1$), as required here, the step is smaller: $\tau\sim\text{tol}^{1/2}$ per step.

## Limits

* `NewtonSolver` stops at the absolute residual $10^{-10}$. The error estimate of an implicit pair cannot
  be smaller than that, so very small tolerances (tol $\lesssim10^{-9}$ per unit time, or atol
  $\lesssim10^{-10}$) make the steps shrink until the exception "step size too small" is thrown.
  The tolerance of Newton is not an argument of `ImplicitEuler` and `ImplicitRungeKutta`.
* The right-hand side is autonomous, the code uses $y'=f(y)$ only.
