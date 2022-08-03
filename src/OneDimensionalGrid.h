#ifndef ONEDIMENSIONALGRID_H
#define ONEDIMENSIONALGRID_H

#include <vector>

using namespace std;


enum DifferentiationMethod1D { NONE,
							   FiniteDifferences3PointRule,
							   FiniteDifferences5PointRule, 
							   FiniteDifferences7PointRule,
							   FiniteDifferences9PointRule
							 };

class OneDimensionalGrid
{	
private:
	double gridMin = 0;
	double gridMax = 0;
	int gridLength = 0;
	double gridDelta = 0;
	vector<double> gridPoints;
	DifferentiationMethod1D derivativeMethod1D;

private:
	void setDerivativeMethod1D(DifferentiationMethod1D );
	
public:
	DifferentiationMethod1D getDerivativeMethod1D(){ return derivativeMethod1D; }
	string toStringDerivativeMethod1D()
	{ 	
		string methodName = "";
		if     ( derivativeMethod1D==NONE ){ methodName="NONE"; }
		else if( derivativeMethod1D==FiniteDifferences3PointRule ){ methodName="FiniteDifferences3PointRule"; }
		else if( derivativeMethod1D==FiniteDifferences5PointRule ){ methodName="FiniteDifferences5PointRule"; }
		else if( derivativeMethod1D==FiniteDifferences7PointRule ){ methodName="FiniteDifferences7PointRule"; }
		else if( derivativeMethod1D==FiniteDifferences9PointRule ){ methodName="FiniteDifferences9PointRule"; }
		return methodName; 
	}

	OneDimensionalGrid(){};
	OneDimensionalGrid(double , double , int );
	OneDimensionalGrid(double , double , int , DifferentiationMethod1D );

	double getGridMin(){ return gridMin; }
	double getGridMax(){ return gridMax; }
	int getGridLength(){ return gridLength; }
	double getGridDelta(){ return gridDelta; }
	double getGridPoint(int i){ return gridPoints[i]; }
	vector<double> getGridPoints(){ return gridPoints; }

	vector<double> calculate1stDerivative(vector<double> );
	vector<double> calculate2ndDerivative(vector<double> );
	void test1stDerivative();
	void test2ndDerivative();
};



#endif