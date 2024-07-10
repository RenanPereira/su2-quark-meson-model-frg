#ifndef INTERPOLATION_H
#define INTERPOLATION_H


//linear interpolation between 2 points: y = m*x + b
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
    double evaluteZeroCrossing();

};


//quadratic interpolation between 2 points + extrema: y = A*x^2 + B*x + C
class QuadraticInterpolationGivenExtremum
{	
private:
    double xA = 1.0/0.0;
    double xB = 1.0/0.0;

    double yA = 1.0/0.0;
    double yB = 1.0/0.0;

    double xExtremum = 1.0/0.0;
	
public:
    QuadraticInterpolationGivenExtremum(double xAAux, double yAAux, double xBAux, double yBAux, double xExtremumAux)
    {   
        bool xADiffxB = (xAAux<xBAux || xAAux>xBAux);
        bool xADiffxE = (xAAux<xExtremumAux || xAAux>xExtremumAux);
        bool xBDiffxE = (xBAux<xExtremumAux || xBAux>xExtremumAux);
        bool xAPlusxBDiff2xE = ( (xAAux+xBAux)<2.0*xExtremumAux || (xAAux+xBAux)>2.0*xExtremumAux );
        bool yADiffyB = (yAAux<yBAux || yAAux>yBAux);

        // Make sure that the provided points do not have the same x coordinate
        if ( xADiffxB && xADiffxE && xBDiffxE && xAPlusxBDiff2xE && yADiffyB )
        {
            xA = xAAux;
            yA = yAAux;

            xB = xBAux;
            yB = yBAux;

            xExtremum = xExtremumAux;
        }
        else
        {   
            std::string issues = "";
            if ( !xADiffxB )       { issues = issues + " xA=xB"; }else{ issues = issues + ""; }
            if ( !xADiffxE )       { issues = issues + " xA=xE"; }else{ issues = issues + ""; }
            if ( !xBDiffxE )       { issues = issues + " xB=xE";  }else{ issues = issues + ""; }
            if ( !xAPlusxBDiff2xE ){ issues = issues + " xA+xB=2xE"; }else{ issues = issues + ""; }
            if ( !yADiffyB )       { issues = issues + " yA=yB"; }else{ issues = issues + ""; }
            issues = "Problem! I cannot define the QuadraticInterpolationGivenExtremum:" + issues + "\n";
            throw std::invalid_argument(issues);
        }
    };

    double secondOrderCoefficient();
    double firstOrderCoefficient();
    double zerothOrderCoefficient();
    double evaluate(double );
    double evaluateExtremumOrdinate();
};


namespace LinearInterpolationTests 
{
    enum TestResult { FAILED, PASSED };

    double linearPolynomial(double , double , double );
    TestResult testSlopeParameter(double , double , double , double , double , double );
    TestResult testYInterceptParameter(double , double , double , double , double , double );
    TestResult testEvaluate(double , double , double , double , double , double , double );
    TestResult testEvaluateZeroCrossing(double , double , double , double , double , double );
    TestResult testEvaluateNoZeroCrossing(double , double , double , double );
    TestResult testBoundaryCases(double , double , double , double );
    TestResult testAllHardcodedExample();
    TestResult testAllGivenParameters(double , double , double , double , double , double );
    TestResult testAllGivenParametersHardcoded(double );
    TestResult testAllGivenParametersRandom(int , double );
}

namespace QuadraticInterpolationGivenExtremumTests 
{  
    double quadraticPolynomial(double , double , double , double);
    void testSecondOrderCoefficient(double , double , double , double , double , double , double );
    void testFirstOrderCoefficient(double , double , double , double , double , double , double );
    void testZerothOrderCoefficient(double , double , double , double , double , double , double );
    void testEvaluate(double , double , double , double , double , double , double , double );
    void testEvaluateExtremumOrdinate(double , double , double , double , double , double , double );
    void testBoundaryCases(double , double , double , double , double );
    void testAllHardcodedExample();
    void testAllGivenParameters(double , double , double , double , double , double , double );
    void testAllGivenParametersHardcoded(double );
}

#endif