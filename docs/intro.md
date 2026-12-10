# Welcome to ASC-ODE's documentation!


ASC-ODE is a C++ library for solving ordinary differential equations (ODEs). This is a fork of the [original](https://github.com/TUWien-ASC/ASC-ODE) and has been extended for exercise purposes.

An equation is defined by the right hand side function.
ASC-ODE provides various time-steppers which may be used for odes with right hand sides given by a function object.

## Installation

install via git-clone:

    git clone https://github.com/uexfclonq/ASC-ODE


To build some tests do

    cd ASC-ODE
    git submodule update --init
    cmake -S . -B build
    cmake --build build
    