#ifndef SU2QUARKMESONMODELPHASEDIAGRAM_H
#define SU2QUARKMESONMODELPHASEDIAGRAM_H

#include <vector>
#include "effectiveAction.h"

using namespace std;

class SU2QuarkMesonModelPhaseDiagramAtFixedTemperature
{
private:
	SU2QuarkMesonModelGrandPotential grandPotential;
	InterpolationMethod interpolationMethodAux;
	RootFindingMethod rootFindingMethodAux = brent;
	double rootFindingPrecision = 1E-8;

public:
	SU2QuarkMesonModelPhaseDiagramAtFixedTemperature(SU2QuarkMesonModelGrandPotential );
	SU2QuarkMesonModelPhaseDiagramAtFixedTemperature(string );

	void setInterpolationMethod(InterpolationMethod method){ interpolationMethodAux = method; }

	void checkIfTemperatureIsFixed();
	bool checkNumberOf3Solutions();

	double calculateUpQuarkChemicalPotentialOfPhaseTransition();
	vector<double> calculateUpQuarkChemicalPotentialOfSpinodals();
};



#endif