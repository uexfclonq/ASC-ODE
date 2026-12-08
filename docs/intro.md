# Welcome to ASC-ODE's documentation!


ASC-ODE is a C++ library for solving ordinary differential equations (ODEs).
The equation is defined by the right hand side function.
ASC-ODE provides various time-steppers which may be used for odes with right hand sides
given by a function object.

A small demo for solving a mass-spring model as first order ODE
$$
\begin{aligned}
y_0^\prime & = y_1 \\
y_1^\prime & = -\frac{k}{m} y_0
\end{aligned}
$$
is here:

```cpp
double tend = 4*std::numbers::pi;
int steps = 100;
double tau = tend/steps;

Vector<> y = { 1, 0 };  // initial conditions
std::shared_ptr<NonlinearFunction> rhs = std::make_shared<MassSpring>(mass, stiffness);
  
ExplicitEuler stepper(rhs);

std::cout << 0.0 << "  " << y(0) << " " << y(1) << std::endl;
for (int i = 0; i < steps; i++)
  {
     stepper.doStep(tau, y);
     std::cout << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
  }
```    

The result of this simulation in phase space is shown here:

```{image} pictures/massspring_phase.png
:width: 50%
:align: center
```




## Installation

install XXX-odesolver via git-clone:

    git clone https://github.com/my-github-clone/my-ode-solver.git


To configure and build some tests do

    cd my-ode-solver
    git submodule update --init
    mkdir build
    cd build
    cmake ..
    make
    

## Available time-stepping methods are
...

## Autodiff class

The purpose of the autodiff class is to calculate values and gradients of a given function.

The calculation of the derivates is accomplished by using a set of templates that implement the differentiation rule of each used operator. The existing autodiff class was extended with the following operators

 - `-` between two AutoDiff objects
 - `/` between two AutoDiff objects (quotient rule)
 - `/` (division by a constant)
 - `cos`, `log`, `exp`


### Usage

The following code snippet shows a simple example of how to use the class. 

```C++
// function definition
template <typename T>
T func1(T x, T y) {
  return x * y;
}

// definition of the variables
double x = 1.0;
double y = 2.0;
AutoDiff<2> adx = Variable<0>(x);
AutoDiff<2> ady = Variable<1>(y);

// calculation of the function value and gradient
AutoDiff<2> result = func1(adx, ady);
```

First, the function is defined as a template. The variables are defined as a double and converted to an `AutoDiff<N>` object where `N` represents the dimension. `Variable<I>` initializes the I'th variable. When the function is assigned to the Autodiff object, the function value and the gradient get calculated.

```
result = = Value: 2, Deriv: [2, 1]
```

The values can be independently accessed with

```C++
ad.value();   // numerical function value
ad.deriv()[i]; // partial derivative i
```

### Demo

A demonstration for the Autodiff class can be found in `demos/demo_legendre.cpp`. A separate function computes the legendre polynomials in a form that can be used by the autodiff function. The legendre polynomials and their derivates then get evaluated between -1 and 1. A small python script (`demos/legendre.py`) then plots the values.

```{image} pictures/legendre.png
:width: 50%
:align: center
```

```{image} pictures/legendre_derivatives.png
:width: 50%
:align: center
```

