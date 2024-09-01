//Renan Câmara Pereira 2022-OnGoing

//Everything is in GeV and c=hbar=1
//The UV potential is defined as U(sigma) = (1/2) m^2 sigma^2 + (1/4) lambda sigma^4

#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <omp.h>
#include "OneDimensionalGrid.h"
#include "SU2QuarkMesonModelEffectiveAction.h"
#include "OneVariableFunction.h"
#include "SU2QuarkMesonModelGrandPotential.h"
#include "SU2QuarkMesonModelGrandPotentialCalculator.h"
#include "SU2QuarkMesonModelPhaseDiagram.h"
#include "IniFileParser.h"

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
	double temp = 0.080;
	double cpu = 0.0;
	double cpd = 0.0;
	temp = 0.020;
	cpu = 0.3458;
	cpd = 0.3458;
	SU2QuarkMesonModelParameters qmParams(Lambda, gS, m, lambda, c, temp, cpu, cpd);

	//grid parameters
	double sMin = 0.002;
	double sMax = 0.122;
	int Ns = 80;
	OneDimensionalGrid gridParams(sMin, sMax, Ns, FiniteDifferences5PointRule);

	//flow parameters
	double kUV = Lambda;
	double kIR = 0.080;
	QuarkMesonFlowParameters flowParams(kUV, kIR);

	//create action
	SU2QuarkMesonModelEffectiveAction action(qmParams, gridParams, flowParams);
	action.printPotentialVsSigmaOnConsole();
	action.solveFlowEqsLPA();
	
	//action.logAllToFiles("configOG");
	
	action.printPotentialVsSigmaOnConsole();

	
	SU2QuarkMesonModelGrandPotential grandPotential(action);
	vector<SU2QuarkMesonModelActionExtremum> extrema = grandPotential.getExtrema();
	cout << extrema.size() << "\n";
	for (int i = 0; i < int(extrema.size()); i++)
	{
		cout << extrema[i].temperature << "\t";
		cout << extrema[i].chemicalPotentialUpQuark << "\t";
		cout << extrema[i].chemicalPotentialDownQuark << "\t";
		cout << extrema[i].numberOfExtrema << "\t";
		cout << extrema[i].sigmaExtrema << "\t";
		cout << "\n";
	}
*/


	// Open configuration file
	IniFileParser config("test_config.ini");

    // Get the file type
    string fileTypeStr = config.getValue("file_type", "type");
	cout << fileTypeStr << "\n";

	// Model parameters (single section usage)
    double Lambda = config.getDouble("ModelParameters", "Lambda");
    double gS = config.getDouble("ModelParameters", "gS");
    double m = config.getDouble("ModelParameters", "m") * Lambda;
    double lambda = config.getDouble("ModelParameters", "lambda");
    double c = config.getDouble("ModelParameters", "c") * pow(Lambda, 3);
    SU2QuarkMesonModelParameters qmParams(Lambda, gS, m, lambda, c, 0.0, 0.0, 0.0);

    std::cout << "Model Parameters:" << std::endl;
    std::cout << "Lambda = " << Lambda << std::endl;
    std::cout << "gS = " << gS << std::endl;
    std::cout << "m = " << m << std::endl;
    std::cout << "lambda = " << lambda << std::endl;
    std::cout << "c = " << c << std::endl;

    // Grid parameters
    double sMin = config.getDouble("GridParameters", "sMin");
    double sMax = config.getDouble("GridParameters", "sMax");
    int Ns = config.getInt("GridParameters", "Ns");
	OneDimensionalGrid gridParams(sMin, sMax, Ns, FiniteDifferences5PointRule);

    std::cout << "\nGrid Parameters:" << std::endl;
    std::cout << "sMin = " << sMin << std::endl;
    std::cout << "sMax = " << sMax << std::endl;
    std::cout << "Ns = " << Ns << std::endl;

	// Flow parameters
    double kUV = config.getDouble("FlowParameters", "kUV");
    double kIR = config.getDouble("FlowParameters", "kIR");
	QuarkMesonFlowParameters flowParams(kUV, kIR);

    std::cout << "\nFlow Parameters:" << std::endl;
    std::cout << "kUV = " << kUV << std::endl;
    std::cout << "kIR = " << kIR << std::endl;

	// Interpolation parameters from ini file
    std::string interpolationMethod = config.getValue("Interpolation", "type");

	// Print interpolation type
	std::cout << "\nInterpolation:" << std::endl;
    std::cout << "type = " << interpolationMethod << std::endl;
	SU2QuarkMesonModelInterpolation interpolation(SU2QuarkMesonModelInterpolation::getInterpolationMethod(interpolationMethod));

	// Temperature and chemical potentials
    std::vector<std::map<std::string, std::string>> temperatureData = config.getSectionData("TemperatureAndChemicalPotential");

    std::cout << "\nTemperature and Chemical Potentials:" << std::endl;
    for (size_t i = 0; i < temperatureData.size(); ++i) 
	{
        const auto& section = temperatureData[i];

        double temperature = config.getDouble(section, "temperature");
        double cpMin = config.getDouble(section, "cpMin");
        double cpMax = config.getDouble(section, "cpMax");
        int numberCp = config.getInt(section, "numberCp");

        // Print temperature and chemical potential parameters
        std::cout << "Set " << i + 1 << ":" << std::endl;
        std::cout << "Temperature = " << temperature << std::endl;
        std::cout << "cpMin = " << cpMin << std::endl;
        std::cout << "cpMax = " << cpMax << std::endl;
        std::cout << "numberCp = " << numberCp << std::endl;

        // Call the function that performs the calculations
		SU2QuarkMesonModelGrandPotentialCalculator::evalGrandPotentialFixedTempRangeOfQuarkChemPot(qmParams, gridParams, flowParams, interpolation, 16, temperature, cpMin, cpMax, numberCp);
    }




/*	
	SU2QuarkMesonModelPhaseDiagramAtFixedTemperature grandPot("grandPotential_T0.020000_CpMin0.342000_CpMax0.348000.dat", akima);
	cout << grandPot.calculateUpQuarkChemicalPotentialOfPhaseTransition() << "\n";
	vector<double> aux = grandPot.calculateUpQuarkChemicalPotentialOfSpinodals();
	for (int i = 0; i < int(aux.size()); i++)
	{
		cout << aux[i] << "\n";
	}
*/

/*
	double temperatureMin = 0.010;
	double temperatureMax = 0.100;
	double cp = 0.100;
	int numberTemperature = 10;
	runPhaseDiagramAtFixedDegenerateChemicalPotential(qmParams, gridParams, flowParams, cubic, 7, temperatureMin, temperatureMax, cp, numberTemperature);
*/

	//STOP CLOCK AND PRINT RUN TIME
    double stop_s = omp_get_wtime();
    double run_time = (stop_s-start_s);
    std::cout << "Run Time: " << run_time << std::endl;

	return 0;
}



