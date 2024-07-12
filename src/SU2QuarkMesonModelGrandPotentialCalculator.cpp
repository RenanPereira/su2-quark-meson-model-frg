#include <cmath>
#include <algorithm>
#include "SU2QuarkMesonModelGrandPotential.h"
#include "SU2QuarkMesonModelGrandPotentialCalculator.h"
#include "interpolation_methods/LinearInterpolation.h"
#include "interpolation_methods/QuadraticInterpolationGivenExtremum.h"


using namespace std;


void SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedTempListOfQuarkChemPot(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, SU2QuarkMesonModelInterpolation interpolation, int numberThreads, double temperature, vector<double> &cpQuark)
{	
	sort(cpQuark.begin(), cpQuark.end());
	SU2QuarkMesonModelGrandPotential grandPotFixedTemp(modelParams, sigmaGrid, flowParams, interpolation, numberThreads, temperature, cpQuark, cpQuark);

	//print results in the screen
	for (int i = 0; i < grandPotFixedTemp.getLength(); i++)
	{	
		printf("%.8f\t", grandPotFixedTemp.getTemperature(i));
		printf("%.8f\t", grandPotFixedTemp.getChemicalPotentialUpQuark(i));
		printf("%.8f\t", grandPotFixedTemp.getChemicalPotentialDownQuark(i));
		printf("%i\t", grandPotFixedTemp.getNumberOfExtrema(i));
		printf("%i\t", grandPotFixedTemp.getBranchIdentifier(i));
		printf("%.8f\t", grandPotFixedTemp.getSigmaExtremum(i));
		
		printf("\n");
	}

	//save results to file
	double cpMin = cpQuark[0];
	double cpMax = cpQuark[int(cpQuark.size())-1];
	string fileName = "T"+to_string(temperature)+"_CpMin"+to_string(cpMin)+"_CpMax"+to_string(cpMax)+"_"+interpolation.getInterpolationMethodName();
	grandPotFixedTemp.logGrandPotentialToFile(fileName);
}


void SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedTempRangeOfQuarkChemPot(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, SU2QuarkMesonModelInterpolation interpolation, int numberThreads, double temperature, double cpQuarkMin, double cpQuarkMax, int N)
{	
	if ( fabs(cpQuarkMax-cpQuarkMin)>0 && N==1 )
	{
		cout << "Warning: The maximum and minimum chemical potentials are different, but N==1! Only the minimum value will be calculated!\n";
	}

	double deltaCpQuark = 0;
	if ( N>1 ){ deltaCpQuark = (cpQuarkMax-cpQuarkMin)/( N-1 ); }
	
	vector<double> cpQuark;
	for (int i = 0; i < N; i++)
	{
		cpQuark.push_back( cpQuarkMin + i*deltaCpQuark );
	}

	SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedTempListOfQuarkChemPot(modelParams, sigmaGrid, flowParams, interpolation, numberThreads, temperature, cpQuark);
}


void SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedQuarkChemPotListOfTemp(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, SU2QuarkMesonModelInterpolation interpolation, int numberThreads, vector<double> &temperature, double cpQuark)
{	
	sort(temperature.begin(), temperature.end());
	SU2QuarkMesonModelGrandPotential grandPotFixedTemp(modelParams, sigmaGrid, flowParams, interpolation, numberThreads, temperature, cpQuark, cpQuark);

	//print results in the screen
	for (int i = 0; i < grandPotFixedTemp.getLength(); i++)
	{	
		printf("%.8f\t", grandPotFixedTemp.getTemperature(i));
		printf("%.8f\t", grandPotFixedTemp.getChemicalPotentialUpQuark(i));
		printf("%.8f\t", grandPotFixedTemp.getChemicalPotentialDownQuark(i));
		printf("%i\t", grandPotFixedTemp.getNumberOfExtrema(i));
		printf("%i\t", grandPotFixedTemp.getBranchIdentifier(i));
		printf("%.8f\t", grandPotFixedTemp.getSigmaExtremum(i));
		
		printf("\n");
	}

	//save results to file
	double tempMin = temperature[0];
	double tempMax = temperature[int(temperature.size())-1];
	string fileName = "TempMin"+to_string(tempMin)+"_TempMax"+to_string(tempMax)+"_Cp"+to_string(cpQuark);
	grandPotFixedTemp.logGrandPotentialToFile(fileName);
}


void SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedQuarkChemPotpRangeOfTemp(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, SU2QuarkMesonModelInterpolation interpolation, int numberThreads, double temperatureMin, double temperatureMax, double cpQuark, int N)
{	
	vector<double> temperature;

	double deltaTemperature = (temperatureMax-temperatureMin)/( N-1 );
	for (int i = 0; i < N; i++)
	{
		temperature.push_back( temperatureMin + i*deltaTemperature );
	}

	SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedQuarkChemPotListOfTemp(modelParams, sigmaGrid, flowParams, interpolation, numberThreads, temperature, cpQuark);
}


void SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedTempRangeOfQuarkChemPot(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, vector<SU2QuarkMesonModelInterpolation> interpolation, int numberThreads, double temperature, double cpQuarkMin, double cpQuarkMax, int N)
{	
	if ( fabs(cpQuarkMax-cpQuarkMin)>0 && N==1 )
	{
		cout << "Warning: The maximum and minimum chemical potentials are different, but N==1! Only the minimum value will be calculated!\n";
	}

	double deltaCpQuark = 0;
	if ( N>1 ){ deltaCpQuark = (cpQuarkMax-cpQuarkMin)/( N-1 ); }
	
	vector<double> cpQuark;
	for (int i = 0; i < N; i++)
	{
		cpQuark.push_back( cpQuarkMin + i*deltaCpQuark );
	}

	vector <SU2QuarkMesonModelEffectiveAction> actionList(int(cpQuark.size()));
	#pragma omp parallel num_threads(numberThreads)
	{
		#pragma omp for nowait
		for (int i = 0; i < int(cpQuark.size()); i++)
		{
			//quark-meson model parameters
			double Lambda = modelParams.getModelCutoff();
			double gS = modelParams.getYukawaCoupling();
			double m = modelParams.getC2UVPotential();
			double lambda = modelParams.getC4UVPotential();
			double c = modelParams.getC1SymmetryBreaking();
			SU2QuarkMesonModelParameters modelParamsAux(Lambda, gS, m, lambda, c, temperature, cpQuark[i], cpQuark[i]);	

			actionList[i] = SU2QuarkMesonModelEffectiveAction(modelParamsAux, sigmaGrid, flowParams);
			actionList[i].solveFlowEqsLPA();
		}
	}
	
	for (int j = 0; j < int(interpolation.size()); j++)
	{
		SU2QuarkMesonModelGrandPotential grandPotFixedTempPrivate;
		for (int i = 0; i < int(cpQuark.size()); i++)
		{
			SU2QuarkMesonModelGrandPotential grandPot(actionList[i], interpolation[j]);
			grandPotFixedTempPrivate.addExtrema( grandPot.getExtrema() );
		}

		//sort the calculations
		grandPotFixedTempPrivate.sortBySigmaAndUpQuarkChemicalPotentialInTheHighBranch();


		//save results to file
		double cpMin = cpQuark[0];
		double cpMax = cpQuark[int(cpQuark.size())-1];
		string fileName = "T"+to_string(temperature)+"_CpMin"+to_string(cpMin)+"_CpMax"+to_string(cpMax)+"_"+interpolation[j].getInterpolationMethodName();
		grandPotFixedTempPrivate.logGrandPotentialToFile(fileName);


		//print results in the screen
		for (int i = 0; i < grandPotFixedTempPrivate.getLength(); i++)
		{	
			printf("%.8f\t", grandPotFixedTempPrivate.getTemperature(i));
			printf("%.8f\t", grandPotFixedTempPrivate.getChemicalPotentialUpQuark(i));
			printf("%.8f\t", grandPotFixedTempPrivate.getChemicalPotentialDownQuark(i));
			printf("%i\t", grandPotFixedTempPrivate.getNumberOfExtrema(i));
			printf("%i\t", grandPotFixedTempPrivate.getBranchIdentifier(i));
			printf("%.8f\t", grandPotFixedTempPrivate.getSigmaExtremum(i));
			printf("\n");
		}
	}
}


void SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedTempRangeOfQuarkChemPot(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, int numberThreads, double temperature, double cpQuarkMin, double cpQuarkMax, int N)
{	
	//create vector containing all the interpolation methods defined in the SU2QuarkMesonModelInterpolation class
	int numberOfInterpolations = SU2QuarkMesonModelInterpolation::getNumberOfInterpolationMethods();
	vector<SU2QuarkMesonModelInterpolation> interpolation(numberOfInterpolations);
	for (int i = 0; i < numberOfInterpolations; i++)
	{	
		interpolation[i] = SU2QuarkMesonModelInterpolation( SU2QuarkMesonModelInterpolation::getInterpolationMethod(i) );
		//cout << SU2QuarkMesonModelInterpolation::getInterpolationMethodName(SU2QuarkMesonModelInterpolation::getInterpolationMethod(i)) << "\n";
	}
	
	SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedTempRangeOfQuarkChemPot(modelParams, sigmaGrid, flowParams, interpolation, numberThreads, temperature, cpQuarkMin, cpQuarkMax, N);
}
