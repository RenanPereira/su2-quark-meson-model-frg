#ifndef SU2QUARKMESONMODELPHASEDIAGRAM_H
#define SU2QUARKMESONMODELPHASEDIAGRAM_H

#include <vector>
#include "SU2QuarkMesonModelEffectiveAction.h"
#include "SU2QuarkMesonModelGrandPotential.h"

using namespace std;

class SU2QuarkMesonModelPhaseDiagramAtFixedTemperature
{
private:
	SU2QuarkMesonModelGrandPotential grandPotential;
	InterpolationMethod interpolationMethodAux;
	RootFindingMethod rootFindingMethodAux = brent;
	double rootFindingPrecision = 1E-8;

public:
	SU2QuarkMesonModelPhaseDiagramAtFixedTemperature(SU2QuarkMesonModelGrandPotential , InterpolationMethod );
	SU2QuarkMesonModelPhaseDiagramAtFixedTemperature(string , InterpolationMethod );

	void setRootFindingMethod(RootFindingMethod method){ rootFindingMethodAux = method; }
	void setRootFindingPrecision(double precision){ rootFindingPrecision = precision; }

	void checkIfTemperatureIsFixed();
	bool checkNumberOf3Solutions();

	double calculateUpQuarkChemicalPotentialOfPhaseTransition();
	vector<double> calculateUpQuarkChemicalPotentialOfSpinodals();
};



#endif