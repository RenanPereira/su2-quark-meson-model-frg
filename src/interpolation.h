#ifndef INTERPOLATION_H
#define INTERPOLATION_H


//linear interpolation between 2 points: y = m*x + b
class LinearInterpolation
{	
private:
    double xA = 0;
    double yA = 0;
    
    double xB = 0;
    double yB = 0;
	
public:
    LinearInterpolation(double xAAux, double yAAux, double xBAux, double yBAux)
    {
        xA = xAAux;
        yA = yAAux;

        xB = xBAux;
        yB = yBAux;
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
    double xA = 0.0;
    double xB = 0.0;

    double yA = 0.0;
    double yB = 0.0;

    double xExtremum = 0.0;
	
public:
    QuadraticInterpolationGivenExtremum(double xAAux, double yAAux, double xBAux, double yBAux, double xExtremumAux)
    {
        xA = xAAux;
        xB = xBAux;
        
        yA = yAAux;
        yB = yBAux;

        xExtremum = xExtremumAux;
    };

    double secondOrderCoefficient();
    double firstOrderCoefficient();
    double zerothOrderCoefficient();
    double evaluate(double );
    double evaluateExtremumOrdinate();
};


#endif