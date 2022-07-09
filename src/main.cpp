//Renan Câmara Pereira 2022

//Everything is in GeV and c=hbar=1
//The UV potential is defined as U(sigma) = (1/2) m^2 sigma^2 + (1/4) lambda sigma^4

#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <omp.h>
#include <algorithm>
#include "OneDimensionalGrid.h"
#include "effectiveAction.h"
#include "OneVariableFunction.h"
#include "rootSolverGSL.h"
#include "Interpolation1DimGSL.h"

using namespace std;


int main(void)
{	
	//START COUNTING TIME
    double start_s = omp_get_wtime();

/*
	//quark-meson model parameters
	double Lambda = 1.0;
	double gS = 4.2;
	double m = 0.969*Lambda;
	double lambda = 0.001;
	double c = 0.00175*pow(Lambda,3);
	double temp = 0.010;
	double cpu = 0.0;
	double cpd = 0.0;
	SU2QuarkMesonModelParameters qmParams(Lambda, gS, m, lambda, c, temp, cpu, cpd);


	//grid parameters
	double sMin = 0.002;
	double sMax = 0.122;
	int Ns = 80;
	OneDimensionalGrid gridParams(sMin, sMax, Ns, FiniteDifferences5PointRule);


	//create action
	SU2QuarkMesonModelEffectiveAction action(qmParams, gridParams);
	action.printPotentialVsSigmaOnConsole();

	cout << "\n";


	//flow parameters
	double kUV = Lambda;
	double kIR = 0.080;
	QuarkMesonFlowParameters flowParams(kUV, kIR);

	cout << action.getNumberIterativeSteps() << "\n";

	action.solveFlowEqsLPA(flowParams);

	cout << action.getNumberIterativeSteps() << "\n";

	cout << "\n";

	action.addExplicitSymmetryBreakingTerm();

	action.printPotentialVsSigmaOnConsole();

	cout << "\n";

	SU2QuarkMesonModelGrandPotential grandPotential(action);

	grandPotential.numberOfExtrema();
	*/





	//STOP CLOCK AND PRINT RUN TIME
    double stop_s = omp_get_wtime();
    double run_time = (stop_s-start_s);
    std::cout << "Run Time: " << run_time << std::endl;

	return 0;
}



