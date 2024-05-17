#include <cmath>
#include <iostream>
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
	double x = 0.0;
	if ( yA*yB>0 ) //case where there is no obvious zero crossing, since both endpoints have the same sign
	{	
		cout << "Region in-between data points provided to Liner Interpolation class have the same sign! Returning inf for the zero crossing.\n";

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
	double A = secondOrderCoefficient();
	double B = firstOrderCoefficient();
	double C = zerothOrderCoefficient();

	double y = A*pow(x,2) + B*x + C;

	return y;
}

double QuadraticInterpolationGivenExtremum::evaluateExtremumOrdinate()
{	
	double numerator = pow(xA-xExtremum, 2)*yB - pow(xB-xExtremum, 2)*yA;
	double denominator = ( xA - xB )*( xA + xB - 2.0*xExtremum );
	
	double yExtremum = numerator/denominator;

	return yExtremum;
}