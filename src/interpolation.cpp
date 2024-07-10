#include <cmath>
#include <iostream>
#include <cstdlib>
#include <vector>
#include "interpolation.h"

using namespace std;


double LinearInterpolation::slopeParameter()
{	
	double m = ( yA - yB )/( xA - xB );

	return m;
}

double LinearInterpolation::yInterceptParameter()
{	
	double b = ( -xB*yA + xA*yB )/( xA - xB );

	return b;
}

double LinearInterpolation::evaluate(double x)
{	
	double m = slopeParameter();
	double b = yInterceptParameter();

	double y = m*x + b;

	return y;
}

// x = -(b/m) = ( xB*yA - xA*yB )/( yA - yB )
double LinearInterpolation::evaluteZeroCrossing()
{	
	double x = 1.0/0.0;

	// In order to have a zero crossing, yA and yB cannot be equal
	if ( yA<yB || yA>yB )
	{
		if ( yA*yB>0 ) //case where there is no obvious zero crossing, since both endpoints have the same sign
		{	
			//cout << "Region in-between data points provided to Liner Interpolation class have the same sign! Returning inf for the zero crossing.\n";
			x = 1.0/0.0;
		}
		else if ( yA*yB<0 ) //case when there is a zero crossing, since the endpoints change sign
		{
			x = ( xB*yA - xA*yB )/( yA - yB );
		}
		else // exceptional case when one of the endpoints is already zero
		{
			if ( pow(yA,2)>0 ){ x = xB; }
			else if ( pow(yB,2)>0 ){ x = xA; }
			else{ x = 1.0/0.0; }
		}
	}

	return x;
}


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

double LinearInterpolationTests::linearPolynomial(double m, double b, double x)
{
	double y = m*x + b;
	return y;
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testSlopeParameter(double xA, double yA, double xB, double yB, double expected, double absError) 
{
    LinearInterpolation interp(xA, yA, xB, yB);
	double result = interp.slopeParameter();
	if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testSlopeParameter PASSED\n";
		return PASSED;
    } 
	else 
	{
        std::cout << "testSlopeParameter FAILED: Expected " << expected << ", got " << result << "\n";
		return FAILED;
    }
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testYInterceptParameter(double xA, double yA, double xB, double yB, double expected, double absError) 
{
    LinearInterpolation interp(xA, yA, xB, yB);
    double result = interp.yInterceptParameter();
    if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testYInterceptParameter PASSED\n";
		return PASSED;
    } 
	else 
	{
        std::cout << "testYInterceptParameter FAILED: Expected " << expected << ", got " << result << "\n";
		return FAILED;
    }
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testEvaluate(double xA, double yA, double xB, double yB, double x, double expected, double absError) 
{
    LinearInterpolation interp(xA, yA, xB, yB);
    double result = interp.evaluate(x);
    if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testEvaluate PASSED\n";
		return PASSED;
    } 
	else 
	{
        std::cout << "testEvaluate FAILED: Expected " << expected << ", got " << result << "\n";
		return FAILED;
    }
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testEvaluateZeroCrossing(double xA, double yA, double xB, double yB, double expected, double absError) 
{
 	LinearInterpolation interp(xA, yA, xB, yB);
	double result = interp.evaluteZeroCrossing();
    if ( fabs(result-expected)<absError ) 
	{
        std::cout << "testEvaluateZeroCrossing PASSED\n";
		return PASSED;
    } 
	else 
	{
    	std::cout << "testEvaluateZeroCrossing FAILED: Expected " << expected << ", got " << result << "\n";
		return FAILED;
	}
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testEvaluateNoZeroCrossing(double xA, double yA, double xB, double yB) 
{
    LinearInterpolation interp(xA, yA, xB, yB);
    double result = interp.evaluteZeroCrossing();
    if ( std::isinf(result) ) 
	{
        std::cout << "testEvaluateNoZeroCrossing PASSED\n";
		return PASSED;
    } 
	else 
	{
        std::cout << "testEvaluateNoZeroCrossing FAILED: Expected infinity, got " << result << "\n";
		return FAILED;
    }
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testBoundaryCases(double xA, double yA, double xB, double yB) 
{	
	// Test with points where xA == xB, should handle division by zero
	TestResult result_test1;
    try 
	{
        LinearInterpolation interp(xA, yA, xA, yB);
        interp.slopeParameter();
        std::cout << "testBoundaryCases FAILED: Expected exception for identical x values.\n";
		result_test1 = FAILED;
    } 
	catch (...) 
	{
        std::cout << "testBoundaryCases PASSED for identical x values\n";
		result_test1 = PASSED;
    }

    // Test where yA == yB, no zero crossing
	TestResult result_test2;
    LinearInterpolation interp2(xA, yA, xB, yA);
    double result = interp2.evaluteZeroCrossing();
    if ( std::isinf(result) ) 
	{
        std::cout << "testBoundaryCases PASSED for identical y values\n";
		result_test2 = PASSED;
    } 
	else 
	{
        std::cout << "testBoundaryCases FAILED: Expected infinity, got " << result << "\n";
		result_test2 = FAILED;
    }

	if ( result_test1==PASSED && result_test2==PASSED )
	{
		return PASSED;
	}
	else
	{
		return FAILED;
	}
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testAllHardcodedExample()
{	
	double absError = 1E-12;
	double xA, yA, xB, yB, expected;

	xA = 1.0; yA = 2.0; xB = 3.0; yB = 4.0;
	expected = 1.0;
    TestResult result_testSlopeParameter = testSlopeParameter(xA, yA, xB, yB, expected, absError);

	xA = 1.0; yA = 2.0; xB = 3.0; yB = 4.0;
	expected = 1.0;
    TestResult result_testYInterceptParameter = testYInterceptParameter(xA, yA, xB, yB, expected, absError);

	double x = 2.0;
	xA = 1.0; yA = 2.0; xB = 3.0; yB = 4.0;
	expected = 3.0;
    TestResult result_testEvaluate = testEvaluate(xA, yA, xB, yB, x, expected, absError);
    
	xA = 1.0; yA = -1.0; xB = 3.0; yB = 1.0;
	expected = 2.0;
	TestResult result_testEvaluateZeroCrossing = testEvaluateZeroCrossing(xA, yA, xB, yB, expected, absError);

	xA = 1.0; yA = 2.0; xB = 3.0; yB = 4.0;
	TestResult result_testEvaluateNoZeroCrossing = testEvaluateNoZeroCrossing(xA, yA, xB, yB);

	xA = 1.0; yA = 2.0; xB = 3.0; yB = 4.0;
    TestResult result_testBoundaryCases = testBoundaryCases(xA, yA, xB, yB);

	if ( result_testSlopeParameter==PASSED && 
		 result_testYInterceptParameter==PASSED &&
		 result_testEvaluate==PASSED &&
		 result_testEvaluateZeroCrossing==PASSED &&
		 result_testEvaluateNoZeroCrossing==PASSED &&
		 result_testBoundaryCases==PASSED )
	{	
		std::cout << "testAllHardcodedExample PASSED" << "\n";
		return PASSED;
	}
	else
	{	
		std::cout << "testAllHardcodedExample FAILED" << "\n";
		return FAILED;
	}
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testAllGivenParameters(double m, double b, double xA, double alpha, double xToEvaluateAt, double absError)
{
	//validate that m is not zero
	bool mDiffZero = (m<0 || m>0);
	if ( !mDiffZero )
	{ 
		throw std::invalid_argument("The parameter m cannot be equal to zero! It must be a first order polynomial!\n"); 
	}
	
	//validate that alpha in ]0,1[
	if( !(alpha>0 && alpha<1) )
	{
		throw std::invalid_argument("The parameter alpha mus belong to the interval ]0,1[!\n");
	}

	//evaluate the root of the linear equation x0 = -b/m
	double x0 = -b/m;

	double delta = alpha*fabs( xA - x0 );
	double xB, xBTilde;
	if ( xA<x0 )
	{
		xB = x0 + delta;
		xBTilde = x0 - delta;
	}
	else
	{
		xB = x0 - delta;
		xBTilde = x0 + delta;
	}

	double yA = linearPolynomial(m, b, xA);
	double yB = linearPolynomial(m, b, xB);
	double yBTilde = linearPolynomial(m, b, xBTilde);

	TestResult result_testSlopeParameter = testSlopeParameter(xA, yA, xB, yB, m, absError);
	TestResult result_testYInterceptParameter = testYInterceptParameter(xA, yA, xB, yB, b, absError);
	TestResult result_testEvaluate = testEvaluate(xA, yA, xB, yB, xToEvaluateAt, linearPolynomial(m, b, xToEvaluateAt), absError);
	TestResult result_testEvaluateZeroCrossing = testEvaluateZeroCrossing(xA, yA, xB, yB, x0, absError);
	TestResult result_testEvaluateNoZeroCrossing = testEvaluateNoZeroCrossing(xA, yA, xBTilde, yBTilde);
	TestResult result_testBoundaryCases = testBoundaryCases(xA, yA, xB, yB);

	if ( result_testSlopeParameter==PASSED && 
		 result_testYInterceptParameter==PASSED &&
		 result_testEvaluate==PASSED &&
		 result_testEvaluateZeroCrossing==PASSED &&
		 result_testEvaluateNoZeroCrossing==PASSED &&
		 result_testBoundaryCases==PASSED )
	{	
		std::cout << "testAllGivenParameters PASSED" << "\n";
		return PASSED;
	}
	else
	{	
		std::cout << "testAllGivenParameters FAILED" << "\n";
		return FAILED;
	}
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testAllGivenParametersHardcoded(double absError)
{	
	double m, b, xA, alpha, xToEvaluateAt;

	m = 0.5;
	b = 2.0;
	xA = -1.0;
	alpha = 0.5;
	xToEvaluateAt = 4.0;

	return testAllGivenParameters(m, b, xA, alpha, xToEvaluateAt, absError);
}

LinearInterpolationTests::TestResult LinearInterpolationTests::testAllGivenParametersRandom(int numberOfTests, double absError)
{	
	srand(static_cast<unsigned int>(time(0))); // Seed the random number generator

	std::vector<TestResult> result;
	
	for (int i = 0; i < numberOfTests; i++)
	{
		double mSign = + 1;
		double bSign = + 1;
		double xASign = + 1;
		double xToEvaluateAtSign = + 1;
		if( (rand() % 2)==0 ){ mSign = -1.0; }
		if( (rand() % 2)==0 ){ bSign = -1.0; }
		if( (rand() % 2)==0 ){ xASign = -1.0; }
		if( (rand() % 2)==0 ){ xToEvaluateAtSign = -1.0; }
		
		double m = mSign*( rand() % 10 + ( 1.0 + rand() % 99 )/1E2 );
		double b = bSign*( rand() % 10 + ( 1.0 + rand() % 99 )/1E2 );
		double xA = xASign*( rand() % 10 + ( 1.0 + rand() % 99 )/1E2 );
		double alpha = ( 1.0 + rand() % 99999 )/1E5;
		double xToEvaluateAt = xToEvaluateAtSign*( rand() % 10 + ( 1.0 + rand() % 99 )/1E2 );

		cout << "m=" << m << "\n";
		cout << "b=" << b << "\n";
		cout << "xA=" << xA << "\n";
		cout << "alpha=" << alpha << "\n";
		cout << "xToEvaluateAt=" << xToEvaluateAt << "\n";

		result.push_back( testAllGivenParameters(m, b, xA, alpha, xToEvaluateAt, absError) );
	}

	TestResult totalResult = PASSED;
	for (int i = 0; i < int(result.size()); i++)
	{	
		if ( result[i]==PASSED )
		{
			totalResult = PASSED;
		}
		else
		{
			totalResult = FAILED;
			break;
		}
	}

	return totalResult;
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
	if ( !aDiffZero ){ throw std::invalid_argument("The parameter a cannot be equal to zero! It must be second order polynomial!\n"); }
	
	//alpha cannot be equal to 0, 1 2
	bool fDiffZero = (alpha<0 || alpha>0);
	bool fDiffOne = (alpha<1 || alpha>1);
	bool fDiffTwo = (alpha<2 || alpha>2);
	if ( !fDiffZero || !fDiffOne || !fDiffTwo ){ throw std::invalid_argument("The parameter alpha cannot be equal to 0 or 1!\n"); }
	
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
