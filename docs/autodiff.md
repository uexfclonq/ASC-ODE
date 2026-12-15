# Autodiff class

The purpose of the autodiff class is to calculate values and gradients of a given function.

The calculation of the derivates is accomplished by using a set of templates that implement the differentiation rule of each used operator. The existing autodiff class was extended with the following operators

 - `-` between two AutoDiff objects
 - `/` between two AutoDiff objects (quotient rule)
 - `/` (division by a constant)
 - `cos`, `log`, `exp`


## Usage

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

## Demo

A few small examples are implemented in `demos/demo_autodiff.cpp`.

A concrete demonstration for the can be found in `demos/demo_legendre.cpp`. A separate function computes the legendre polynomials in a form that can be used by the autodiff function. The legendre polynomials and their derivates then get evaluated between -1 and 1. A small python script (`demos/legendre.py`) then plots the values.

```{image} pictures/legendre.png
:width: 50%
:align: center
```

```{image} pictures/legendre_derivatives.png
:width: 50%
:align: center
```

