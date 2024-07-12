#include <cmath>
#include <iostream>
#include <cstdlib>
#include <vector>
#include "interpolation_methods/LinearInterpolation.h"
#include "interpolation_methods/QuadraticInterpolationGivenExtremum.h"

using namespace std;


double QuadraticInterpolationGivenExtremum::secondOrderCoefficient()
{
	double A = (yA - yB)/( (xA - xB)*(xA + xB - 2.0*xExtremum ) );
	return A;
}

double QuadraticInterpolationGivenExtremum::firstOrderCoefficient()
{	
	double B = -2.0*secondOrderCoefficient()*xExtremum;
	return B;
}

double QuadraticInterpolationGivenExtremum::zerothOrderCoefficient()
{
	double C = ( -xB*(xB - 2.0*xExtremum)*yA + xA*(xA - 2.0*xExtremum)*yB )/( (xA - xB)*(xA + xB - 2.0*xExtremum) );
	return C;
}

double QuadraticInterpolationGivenExtremum::evaluate(double x)
{	
	double a = secondOrderCoefficient();
	double b = firstOrderCoefficient();
	double c = zerothOrderCoefficient();

	double y = a*x*x + b*x + c;

	return y;
}

double QuadraticInterpolationGivenExtremum::evaluateExtremumOrdinate()
{	
	double numerator = pow(xA-xExtremum, 2)*yB - pow(xB-xExtremum, 2)*yA;
	double denominator = ( xA - xB )*( xA + xB - 2.0*xExtremum );
	
	double yExtremum = numerator/denominator;

	return yExtremum;
}

double QuadraticInterpolationGivenExtremumTests::quadraticPolynomial(double a, double b, double c, double x)
{
	double y = a*x*x + b*x + c;
	return y;
}

void QuadraticInterpolationGivenExtremumTests::testSecondOrderCoefficient(double xA, double yA, double xB, double yB, double xExtremum, double expected, double absError) 
{
    QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yB, xExtremum);
    double result = interp.secondOrderCoefficient();
    if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testSecondOrderCoefficient PASSED\n";
    } 
	else 
	{
        std::cout << "testSecondOrderCoefficient FAILED: Expected " << expected << ", got " << result << "\n";
    }
}

void QuadraticInterpolationGivenExtremumTests::testFirstOrderCoefficient(double xA, double yA, double xB, double yB, double xExtremum, double expected, double absError) 
{
    QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yB, xExtremum);
    double result = interp.firstOrderCoefficient();
    if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testFirstOrderCoefficient PASSED\n";
    } 
	else 
	{
        std::cout << "testFirstOrderCoefficient FAILED: Expected " << expected << ", got " << result << "\n";
    }
}

void QuadraticInterpolationGivenExtremumTests::testZerothOrderCoefficient(double xA, double yA, double xB, double yB, double xExtremum, double expected, double absError) 
{
    QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yB, xExtremum);
    double result = interp.zerothOrderCoefficient();
    if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testZerothOrderCoefficient PASSED\n";
    } 
	else 
	{
        std::cout << "testZerothOrderCoefficient FAILED: Expected " << expected << ", got " << result << "\n";
    }
}

void QuadraticInterpolationGivenExtremumTests::testEvaluate(double xA, double yA, double xB, double yB, double xExtremum, double x, double expected, double absError)
{
    QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yB, xExtremum);
    double result = interp.evaluate(x);
    if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testEvaluate PASSED\n";
    } 
	else 
	{
        std::cout << "testEvaluate FAILED: Expected " << expected << ", got " << result << "\n";
    }
}

void QuadraticInterpolationGivenExtremumTests::testEvaluateExtremumOrdinate(double xA, double yA, double xB, double yB, double xExtremum, double expected, double absError)
{
    QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yB, xExtremum);
    double result = interp.evaluateExtremumOrdinate();
    if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testEvaluateExtremumOrdinate PASSED\n";
    } 
	else 
	{
        std::cout << "testEvaluateExtremumOrdinate FAILED: Expected " << expected << ", got " << result << "\n";
    }
}

void QuadraticInterpolationGivenExtremumTests::testBoundaryCases(double xA, double yA, double xB, double yB, double xExtremum)
{
    // Test with points where xA == xB, should throw an exception
    try 
	{
        QuadraticInterpolationGivenExtremum interp(xA, yA, xA, yB, xExtremum);
        std::cout << "testBoundaryCases FAILED: Expected exception for identical x values (xA == xB).\n";
    } 
	catch (const std::invalid_argument& e) 
	{
        std::cout << "testBoundaryCases PASSED for identical x values (xA == xB)\n";
    }

	// Test where xA == xExtremum, should throw an exception
    try 
	{
        QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yB, xA);
        std::cout << "testBoundaryCases FAILED: Expected exception for identical x values (xA == xExtremum).\n";
    } 
	catch (const std::invalid_argument& e) 
	{
        std::cout << "testBoundaryCases PASSED for identical x values (xA == xExtremum)\n";
    }

	// Test where xB == xExtremum, should throw an exception
    try 
	{
        QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yB, xB);
        std::cout << "testBoundaryCases FAILED: Expected exception for identical x values (xB == xExtremum).\n";
    } 
	catch (const std::invalid_argument& e) 
	{
        std::cout << "testBoundaryCases PASSED for identical x values (xB == xExtremum)\n";
    }

	// Test where xA + xB == 2 * xExtremum, should throw an exception
    try 
	{
        QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yB, (xA+xB)/2.0);
        std::cout << "testBoundaryCases FAILED: Expected exception for xA + xB == 2 * xExtremum.\n";
    } 
	catch (const std::invalid_argument& e) 
	{
        std::cout << "testBoundaryCases PASSED for xA + xB == 2 * xExtremum\n";
    }

	// Test where yA == yB, should throw an exception
    try 
	{
        QuadraticInterpolationGivenExtremum interp(xA, yA, xB, yA, xExtremum);
        std::cout << "testBoundaryCases FAILED: Expected exception for identical y values (yA == yB).\n";
    } 
	catch (const std::invalid_argument& e) 
	{
        std::cout << "testBoundaryCases PASSED for identical y values (yA == yB)\n";
    }
}

void QuadraticInterpolationGivenExtremumTests::testAllHardcodedExample()
{	
	double absError, xA, yA, xB, yB, xExtremum, expected, x;
	absError = 1E-12;
	xA = 1.0;
	yA = 2.0;
	xB = 3.0;
	yB = 4.0;
	xExtremum = 5.0;

	expected = -1.0/6.0;
	testSecondOrderCoefficient(xA, yA, xB, yB, xExtremum, expected, absError);

	expected = 5.0/3.0;
	testFirstOrderCoefficient(xA, yA, xB, yB, xExtremum, expected, absError);

	expected = 0.5;
	testZerothOrderCoefficient(xA, yA, xB, yB, xExtremum, expected, absError);

	x = 3.0;
	expected = 4.0;
	testEvaluate(xA, yA, xB, yB, xExtremum, x, expected, absError);

	expected = 14.0/3.0;
	testEvaluateExtremumOrdinate(xA, yA, xB, yB, xExtremum, expected, absError);
	
	testBoundaryCases(xA, yA, xB, yB, xExtremum);
}

void QuadraticInterpolationGivenExtremumTests::testAllGivenParameters(double a, double b, double c, double xA, double alpha, double xToEvaluateAt, double absError)
{		
	//make sure a is not zero
	bool aDiffZero = (a<0 || a>0);
	if ( !aDiffZero )
	{ 
		cout << "The parameter a cannot be equal to zero! It must be second order polynomial! Aborting!\n";
		abort(); 
	}
	
	//alpha cannot be equal to 0, 1 2
	bool fDiffZero = (alpha<0 || alpha>0);
	bool fDiffOne = (alpha<1 || alpha>1);
	bool fDiffTwo = (alpha<2 || alpha>2);
	if ( !fDiffZero || !fDiffOne || !fDiffTwo )
	{ 
		cout << "The parameter alpha cannot be equal to 0 or 1!\n";
		abort();
	}
	
	//evaluate necessary quantities
	double xExtremum = -b/(2.0*a);
	double xB = xA + alpha*( xExtremum - xA );
	double yA = quadraticPolynomial(a, b, c, xA);
	double yB = quadraticPolynomial(a, b, c, xB);
	double yExtremum = quadraticPolynomial(a, b, c, xExtremum);

	testSecondOrderCoefficient(xA, yA, xB, yB, xExtremum, a, absError);
	testFirstOrderCoefficient(xA, yA, xB, yB, xExtremum, b, absError);
	testZerothOrderCoefficient(xA, yA, xB, yB, xExtremum, c, absError);
	testEvaluate(xA, yA, xB, yB, xExtremum, xToEvaluateAt, quadraticPolynomial(a, b, c, xToEvaluateAt), absError);
	testEvaluateExtremumOrdinate(xA, yA, xB, yB, xExtremum, yExtremum, absError);
	testBoundaryCases(xA, yA, xB, yB, xExtremum);
}

void QuadraticInterpolationGivenExtremumTests::testAllGivenParametersHardcoded(double absError)
{	
	double a, b, c, xA, alpha, xToEvaluateAt;

	a = 1.0;
	b = 2.0;
	c = 3.0;
	xA = -3.14159;
	alpha = 0.5;
	xToEvaluateAt = 3.0;
	testAllGivenParameters(a, b, c, xA, alpha, xToEvaluateAt, absError);
}
