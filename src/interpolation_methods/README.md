# Interpolation Methods


## Introduction

In this folder the following Interpolation Methods are built:
- Linear Interpolation
- Quadratic Interpolation Given Extremum

For each method a class is defined in its own isolated file and tests are also written for each class.

[[_TOC_]]


## Linear Interpolation

The LinearInterpolation class provides methods to perform linear interpolation between two points $(x_A,y_A)$ and $(x_B,y_B)$ using a linear polynomial,
$$
\begin{align*}
y(x) = m x + b .
\end{align*}
$$
It includes functionality to calculate the slope and $y$ intercept of the line defined by these two points, evaluate the line at any given $x$ coordinate, and determine the $x$ coordinate at which the line crosses the $y$ axis (zero-crossing).

In order to obtain the necessary parameters to define the interpolation function, consider the two user provided points:
$$
\begin{align*}
y_A = y(x_A) = m x_A + b ,
\\
y_B = y(x_B) = m x_B + b .
\end{align*}
$$
Solving this system yields the following solutions for the parameters $m$ (slope parameter) and $b$ ($y$ intercept parameter):
$$
\begin{align*}
m = \frac{ y_A - y_B }{ x_A - x_B },
\\
b = \frac{ x_A y_B - x_B y_A }{ x_A - x_B } .
\end{align*}
$$

The zero-crossing point is easily obatined via the interpolation parameters:
$$
\begin{align*}
y( x_0 ) = 0 = m x_0 + b \rightarrow x_0 = - \frac{b}{m} = \frac{ x_B y_A - x_A y_B }{ y_A - y_B }.
\end{align*}
$$

### Tests

A testing class for the LinearInterpolation class is also provided, LinearInterpolationTests. In this class several methods are provided to test the LinearInterpolation methods. This includes verifying the correctness of slope and y-intercept calculations, evaluating interpolated values, and handling edge cases.

Features:
- Boundary and Edge Case Testing: Methods to ensure robustness by testing the behavior of the LinearInterpolation class at boundaries and edge cases.
- Hardcoded Tests: Predefined tests with known inputs and expected outputs to verify fundamental functionality.
- Parameterized Tests: Methods that accept parameters to test a wide range of input scenarios.
- Randomized Testing: A method that uses parameterized tests to run a series of tests with randomly generated inputs, increasing test coverage.



## Quadratic Interpolation Given Extremum

The QuadraticInterpolationGivenExtremum class provides methods to perform quadratic interpolation given two points $(x_A,y_A)$ and $(x_B,y_B)$, and an extremum point $(x_\mathrm{Extremum}​,y_\mathrm{Extremum}​)$. It calculates the coefficients, $a$, $b$ and $c$ of the quadratic equation $y=ax^2+bx+cy$ and evaluates the quadratic function at any given $x$ coordinate, as well as at the extremum ordinate.


## How to run

In order to use these methods in a code, copy the folder...


## How to execute the tests

In order to execute the tests for each class...
