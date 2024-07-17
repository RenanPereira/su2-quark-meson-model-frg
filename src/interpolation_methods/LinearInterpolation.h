#ifndef LINEARINTERPOLATION_H
#define LINEARINTERPOLATION_H

#include <iostream>


// Linear interpolation between 2 points: y = m*x + b
class LinearInterpolation
{	
private:
    double xA = 1.0/0.0;
    double yA = 1.0/0.0;
    
    double xB = 1.0/0.0;
    double yB = 1.0/0.0;
	
public:
    LinearInterpolation(double xAAux, double yAAux, double xBAux, double yBAux)
    {   
        // Make sure that the provided points do not have the same x coordinate
        if ( xAAux<xBAux || xAAux>xBAux )
        {
            xA = xAAux;
            yA = yAAux;

            xB = xBAux;
            yB = yBAux;
        }
        else
        {
            throw std::invalid_argument("Problem! xA==xB! I cannot define the LinearInterpolation if the points have the same x value!\n");
        }
    };

    double slopeParameter();
    double yInterceptParameter();
    double evaluate(double );
    double evaluateZeroCrossing();
};


class LinearInterpolationTests
{
public:
    enum TestResult { FAILED, PASSED };

public:
    static double linearPolynomial(double , double , double );
    static TestResult testSlopeParameter(double , double , double , double , double , double );
    static TestResult testYInterceptParameter(double , double , double , double , double , double );
    static TestResult testEvaluate(double , double , double , double , double , double , double );
    static TestResult testEvaluateZeroCrossing(double , double , double , double , double , double );
    static TestResult testEvaluateNoZeroCrossing(double , double , double , double );
    static TestResult testBoundaryCases(double , double , double , double );
    static TestResult testAllHardcodedExample();
    static TestResult testAllGivenParameters(double , double , double , double , double , double );
    static TestResult testAllGivenParametersHardcoded(double );
    static TestResult testAllGivenParametersRandom(int , double );
};


#endif