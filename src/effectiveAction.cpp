#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <omp.h>
#include <algorithm>
#include "SU2QuarkMesonModelFlowEquations.h"
#include "effectiveAction.h"

using namespace std;


vector<double> vectorFromSet(vector<vector<double>*> setOfVectors, const int index)
{	
	const int length = setOfVectors.size();
	if ( index < 0 || index >= length ){ cout << "Index in readVector out of range!\n"; }
	vector<double> vector = *setOfVectors[index];
	
	return vector;
}


//function that calculates the sum of two vectors as: sum = u + alpha*v
vector<double> vectorSum(vector<double> &u, double alpha, vector<double> &v)
{	
	const int Nu = u.size();
	const int Nv = v.size();
	if ( Nu!=Nv ){ cout << "Trying to sum vectors of different dimensions!\n"; abort(); }
	else
	{
		if ( alpha>0.0 || alpha<0.0 )
		{ 	
			vector<double> vectorAux(Nu,0);
			for (int i = 0; i < Nu; ++i)
			{ 
				vectorAux[i] = u[i] + alpha*v[i]; 
			}
			
			return vectorAux;
		}
		else{ return u; }
	}
}


//Runge-Kutta 4th order method: function evaluation at the next step
double yStepRK4(double y, double dt, double k1, double k2, double k3, double k4)
{	
    double yNext = y + dt*( 1.0*k1 + 2.0*k2 + 2.0*k3 + 1.0*k4 )/6.0;

    return yNext;
}


//Runge-Kutta 4th order method: time step
double tStep(double t, double dt)
{
    double tNext = t + dt;

    return tNext;
}


SU2QuarkMesonModelParameters::SU2QuarkMesonModelParameters(double Lambda, double gS, double m, double lambda, double c, double T, double cpu, double cpd)
{	
	modelCutoff = Lambda;
	yukawaCoupling = gS;

	c2UVPotential = m;
	c4UVPotential = lambda;
	c1SymmetryBreaking = c;

	temperature = T;
	chemicalPotentialUpQuark = cpu;
	chemicalPotentialDownQuark = cpd;
}


SU2QuarkMesonModelParameters::SU2QuarkMesonModelParameters(SU2QuarkMesonModelParameters* modelParams)
{
	modelCutoff = ((class SU2QuarkMesonModelParameters *)(modelParams))->modelCutoff;
	yukawaCoupling = ((class SU2QuarkMesonModelParameters *)(modelParams))->yukawaCoupling;

	c2UVPotential = ((class SU2QuarkMesonModelParameters *)(modelParams))->c2UVPotential;
	c4UVPotential = ((class SU2QuarkMesonModelParameters *)(modelParams))->c4UVPotential;
	c1SymmetryBreaking = ((class SU2QuarkMesonModelParameters *)(modelParams))->c1SymmetryBreaking;

	temperature = ((class SU2QuarkMesonModelParameters *)(modelParams))->temperature;
	chemicalPotentialUpQuark = ((class SU2QuarkMesonModelParameters *)(modelParams))->chemicalPotentialUpQuark;
	chemicalPotentialDownQuark = ((class SU2QuarkMesonModelParameters *)(modelParams))->chemicalPotentialDownQuark;
};


QuarkMesonFlowParameters::QuarkMesonFlowParameters(double kUV, double kIR)
{	
	uvMomentumCutoff = kUV;
	irMomentumCutoff = kIR;
}


void SU2QuarkMesonModelEffectiveAction::setUVPotential()
{	
	const double m = modelParams.getC2UVPotential();
	const double lambda = modelParams.getC4UVPotential();
	const int N = sigmaGrid.getGridLength();

	for (int i = 0; i < N; ++i)
	{	
		potential[i] = su2QuarkMesonModelUVPotential(m, lambda, sigma[i]);
	}
}


SU2QuarkMesonModelEffectiveAction::SU2QuarkMesonModelEffectiveAction(SU2QuarkMesonModelParameters modelParamsAux, OneDimensionalGrid sigmaGridAux, QuarkMesonFlowParameters flowParamsAux)
{	
	modelParams = modelParamsAux;
	sigmaGrid = sigmaGridAux;
	flowParams = flowParamsAux;

	int N = sigmaGrid.getGridLength();

	//set sigma field in vector
	setSigmaField();

	//set potential field in vector
	potential.assign(N, 0);
	setUVPotential();

	//set entropy field in vector
	entropy.assign(N, 0);

	//set potential field in vector
	potentialWithSymmetryBreakingTerm.assign(N, 0);

}


void SU2QuarkMesonModelEffectiveAction::solveFlowEqsLPA()
{
	//parameters
	const double Lambda = modelParams.getModelCutoff();
	const double kUV = flowParams.getUVMomentumCutoff();
	const double kIR = flowParams.getIRMomentumCutoff();


	//renormalization group "time" parameters
    double t = log(kUV/Lambda); //initial momentum scale converted to time
    double dt = flowParams.getInitialRKStepSize();


    //auxiliar accumulators
    int saveFlowAux = 0; //auxiliar accumulator used to save the flow results


    //apply the Runge-Kutta method until the IR momentum is reached
	while( Lambda*exp(t) >= kIR )
    {  
        //calculate the optimal step size and compare with previous step Yokota et. al.
		dt = -optimalStepYokota(t, dt);


		//solve the flow equations using the Runge-Kutta method
		if ( flowParams.getSolveEntropyFlow() == true )
		{
			calculateNextStepFromRK4PotentialEntropy(t, dt, potential, entropy);
		}
		else
		{
			calculateNextStepFromRK4Potential(t, dt, potential);
		}

        t = tStep(t, dt);


        //save flow properties at specific momentum shells
        if ( flowParams.getSaveFlowEvolution()==true ){ saveFlowPropertiesAtThisMomentumScale(Lambda, t, saveFlowAux); }


        //increase the accumulator for the number of iterative steps
		setNumberIterativeSteps( getNumberIterativeSteps() + 1 );


        //if "displayRKStepsOnConsole" is true, print the current scale and Runge-Kutta step size
        if ( flowParams.getDisplayIterativeStepsOnConsole()==true ){ printf("k = %.15f \t t = %.15f \t dt = %.15f \n", Lambda*exp(t), t, dt); }
    }
	
	addExplicitSymmetryBreakingTerm();
}


void SU2QuarkMesonModelEffectiveAction::saveFlowPropertiesAtThisMomentumScale(double Lambda, double t, int &saveFlowAux)
{	
	//convert renormalization time to momentum
	const double k = Lambda*exp(t);

    if ( k < Lambda-saveFlowAux*flowParams.getSaveFlowEvolutionAtEachDeltaK() )
    {	
        scaleEvolution.push_back( k );
        potentialEvolution.push_back( potential );
        if ( flowParams.getSolveEntropyFlow() == true ){ entropyEvolution.push_back( entropy ); }
        
        saveFlowAux = saveFlowAux + 1;
    }
}


double SU2QuarkMesonModelEffectiveAction::optimalStepYokota(double t, double dt)
{	
	//necessary grid parameters
	const int N = sigmaGrid.getGridLength();
	const double sigmaDelta = sigmaGrid.getGridDelta();

	//necessary model parameters
	const double Lambda = modelParams.getModelCutoff();
	const double T = modelParams.getTemperature();

	//convert renormalization time to momentum
	const double k = Lambda*exp(t);


	//calculate potential derivatives
	vector<double> dUdsigma = sigmaGrid.calculate1stDerivative(potential);
	vector<double> d2Udsigma2 = sigmaGrid.calculate2ndDerivative(potential);


	//define F(sigma) and G(sigma): Threshold functions for numerical stabilities
	vector<double> F(N,0);
	vector<double> G(N,0);

	//calculate F(sigma) and G(sigma)
	if ( T>0 )
	{
		for (int i = 0; i < N; ++i)
		{	
			double Esigma = su2QuarkMesonModelEnergySigma(k, d2Udsigma2[i]);
			double Epion = su2QuarkMesonModelEnergyPion(k, sigma[i], dUdsigma[i]);
			F[i] = su2QuarkMesonModelOptimalStepYokotaF(T, k, Epion, sigma[i]);
			G[i] = su2QuarkMesonModelOptimalStepYokotaG(T, k, Esigma);
		}
	}
	else
	{
		for (int i = 0; i < N; ++i)
		{	
			double Esigma = su2QuarkMesonModelEnergySigma(k, d2Udsigma2[i]);
			double Epion = su2QuarkMesonModelEnergyPion(k, sigma[i], dUdsigma[i]);
			F[i] = su2QuarkMesonModelOptimalStepYokotaFVacuum(k, Epion, sigma[i]);
			G[i] = su2QuarkMesonModelOptimalStepYokotaGVacuum(k, Esigma);
		}	
	}

	//CHECK IF THE MODULUS OF THE NEXT CALCULATED STEP IS SMALLER THAN THE MODULUS OF THE PREVIOUS STEP
	double condition1, condition2;
	dt = fabs(dt);

	//CYCLE TO CHOOSE THE SMALLEST STEP SIZE NEEDED TO PROCEDE IN A STABLE WAY
	for (int i = 0; i < N; ++i)
	{	
		condition1 = 2*fabs(G[i])/pow(F[i],2); //condition 1 proposed by YOKOTA ET AL
		if ( condition1 < dt )
		{
			dt = condition1;
		}
		condition2 = pow(sigmaDelta,2)/( 2*fabs(G[i]) ); //condition 2 proposed by YOKOTA ET AL
		if ( condition2 < dt )
		{
			dt = condition2;
		}
	}

	return dt;
}


void SU2QuarkMesonModelEffectiveAction::calculateNextStepFromRK4Potential(double t, double dt, vector<double> &U)
{
	const int N = sigmaGrid.getGridLength();

	const double c1 = 0.0; 
	const double c2 = 0.5; 
	const double c3 = 0.5; 
	const double c4 = 1.0; 

	vector<double> k1U(N,0);
	vector<double> k2U(N,0);
	vector<double> k3U(N,0);
	vector<double> k4U(N,0);

	calculateRHSFlowEqsPotential(tStep(t, c1*dt), vectorSum(U, c1*dt, k1U), k1U);
	calculateRHSFlowEqsPotential(tStep(t, c2*dt), vectorSum(U, c2*dt, k1U), k2U);
	calculateRHSFlowEqsPotential(tStep(t, c3*dt), vectorSum(U, c3*dt, k2U), k3U);
	calculateRHSFlowEqsPotential(tStep(t, c4*dt), vectorSum(U, c4*dt, k3U), k4U);

	for (int i = 0; i < N; ++i)
    {
    	U[i] = yStepRK4(U[i], dt, k1U[i], k2U[i], k3U[i], k4U[i]);
    }
}


void SU2QuarkMesonModelEffectiveAction::calculateNextStepFromRK4PotentialEntropy(double t, double dt, vector<double> &U, vector<double> &S)
{
	const int N = sigmaGrid.getGridLength();

	const double c1 = 0.0; 
	const double c2 = 0.5; 
	const double c3 = 0.5; 
	const double c4 = 1.0; 

	vector<double> k1U(N,0);
	vector<double> k2U(N,0);
	vector<double> k3U(N,0);
	vector<double> k4U(N,0);

	vector<double> k1S(N,0);
	vector<double> k2S(N,0);
	vector<double> k3S(N,0);
	vector<double> k4S(N,0);

	calculateRHSFlowEqsPotentialEntropy(tStep(t, c1*dt), vectorSum(U, c1*dt, k1U), k1U, vectorSum(S, c1*dt, k1S), k1S);
	calculateRHSFlowEqsPotentialEntropy(tStep(t, c2*dt), vectorSum(U, c2*dt, k1U), k2U, vectorSum(S, c2*dt, k1S), k2S);
	calculateRHSFlowEqsPotentialEntropy(tStep(t, c3*dt), vectorSum(U, c3*dt, k2U), k3U, vectorSum(S, c3*dt, k2S), k3S);
	calculateRHSFlowEqsPotentialEntropy(tStep(t, c4*dt), vectorSum(U, c4*dt, k3U), k4U, vectorSum(S, c4*dt, k3S), k4S);

	for (int i = 0; i < N; ++i)
    {
	    U[i] = yStepRK4(U[i], dt, k1U[i], k2U[i], k3U[i], k4U[i]);
        S[i] = yStepRK4(S[i], dt, k1S[i], k2S[i], k3S[i], k4S[i]);
    }
}


void SU2QuarkMesonModelEffectiveAction::calculateRHSFlowEqsPotential(double t, vector<double> U, vector<double> &rhsU)
{	
	//necessary grid parameters
	const int N = sigmaGrid.getGridLength();

	//necessary model parameters
	const double Lambda = modelParams.getModelCutoff();
	const double gS = modelParams.getYukawaCoupling();
	const double T = modelParams.getTemperature();
	const double cpu = modelParams.getChemicalPotentialUpQuark();
	const double cpd = modelParams.getChemicalPotentialDownQuark();

	//convert renormalization time to momentum
	const double k = Lambda*exp(t);

	//calculate potential derivatives
	vector<double> dUdsigma = sigmaGrid.calculate1stDerivative(U);
	vector<double> d2Udsigma2 = sigmaGrid.calculate2ndDerivative(U);

	if ( T>0 )
	{
		for (int i = 0; i < N; ++i)
		{	
			double Esigma = su2QuarkMesonModelEnergySigma(k, d2Udsigma2[i]);
			double Epion = su2QuarkMesonModelEnergyPion(k, sigma[i], dUdsigma[i]);
			double Equark = su2QuarkMesonModelEnergyQuark(k, sigma[i], gS);

			rhsU[i] = su2QuarkMesonModelRHSFlowEqPotential(T, cpu, cpd, k, Esigma, Epion, Equark);
		}
	}
	else
	{
		for (int i = 0; i < N; ++i)
		{	
			double Esigma = su2QuarkMesonModelEnergySigma(k, d2Udsigma2[i]);
			double Epion = su2QuarkMesonModelEnergyPion(k, sigma[i], dUdsigma[i]);
			double Equark = su2QuarkMesonModelEnergyQuark(k, sigma[i], gS);

			rhsU[i] = su2QuarkMesonModelRHSFlowEqPotentialVacuum(k, Esigma, Epion, Equark);
		}	
	}
}


void SU2QuarkMesonModelEffectiveAction::calculateRHSFlowEqsPotentialEntropy(double t, vector<double> U, vector<double> &rhsU, vector<double> S, vector<double> &rhsS)
{	
	//necessary grid parameters
	const int N = sigmaGrid.getGridLength();

	//necessary model parameters
	const double Lambda = modelParams.getModelCutoff();
	const double gS = modelParams.getYukawaCoupling();
	const double T = modelParams.getTemperature();
	const double cpu = modelParams.getChemicalPotentialUpQuark();
	const double cpd = modelParams.getChemicalPotentialDownQuark();

	//convert renormalization time to momentum
	const double k = Lambda*exp(t);

	//calculate potential derivatives
	vector<double> dUdsigma = sigmaGrid.calculate1stDerivative(U);
	vector<double> d2Udsigma2 = sigmaGrid.calculate2ndDerivative(U);

	//calculate entropy derivatives
	vector<double> dSdsigma = sigmaGrid.calculate1stDerivative(S);
	vector<double> d2Sdsigma2 = sigmaGrid.calculate2ndDerivative(S);

	if ( T>0 )
	{
		for (int i = 0; i < N; ++i)
		{
			double Esigma = su2QuarkMesonModelEnergySigma(k, d2Udsigma2[i]);
			double Epion = su2QuarkMesonModelEnergyPion(k, sigma[i], dUdsigma[i]);
			double Equark = su2QuarkMesonModelEnergyQuark(k, sigma[i], gS);

			rhsU[i] = su2QuarkMesonModelRHSFlowEqPotential(T, cpu, cpd, k, Esigma, Epion, Equark);
			rhsS[i] = su2QuarkMesonModelRHSFlowEqEntropy(T, cpu, cpd, k, Esigma, Epion, Equark, sigma[i], dSdsigma[i], d2Sdsigma2[i]);
		}
	}
	else
	{
		cout << "No alternative to the finite temperature flow equation for the entropy is found!\n"; 
		abort();
	}
}


void SU2QuarkMesonModelEffectiveAction::addUVContributionFromHighMomentumModes(){}


void SU2QuarkMesonModelEffectiveAction::addExplicitSymmetryBreakingTerm()
{	
	//necessary grid parameters
	const int N = sigmaGrid.getGridLength();
	
	//necessary model parameters
	const double cBreaking = modelParams.getC1SymmetryBreaking();

	//simply add the symmetry braking term
	for (int i = 0; i < N; ++i){ potentialWithSymmetryBreakingTerm[i] = potential[i] - cBreaking*sigma[i]; }
}


void SU2QuarkMesonModelEffectiveAction::logFlowEvolutionToFile(string fileName)
{	
	int dataPrecision = 15;
	int colW = 25;

	std::ofstream fileFlowEvol;
    fileFlowEvol.open("flowEvolution_"+fileName+".dat", std::fstream::in | std::ofstream::out | std::ios::trunc);
    fileFlowEvol.precision(dataPrecision);

	fileFlowEvol.width(colW); fileFlowEvol << "k-scale[GeV]";
	fileFlowEvol.width(colW); fileFlowEvol << "sigma[GeV]";
    fileFlowEvol.width(colW); fileFlowEvol << "pot[GeV^4]";
	if( flowParams.getSolveEntropyFlow() ){ fileFlowEvol.width(colW); fileFlowEvol << "entropy[GeV^3]"; }
	fileFlowEvol << "\n";
	fileFlowEvol << "\n\n";

	const int flowLength = scaleEvolution.size();
	const int N = sigmaGrid.getGridLength();

	for (int i = 0; i < flowLength; ++i)
    {   
		for (int j = 0; j < N; j++)
		{	
			fileFlowEvol.width(colW); fileFlowEvol << scaleEvolution[i];
			fileFlowEvol.width(colW); fileFlowEvol << sigma[j];
        	fileFlowEvol.width(colW); fileFlowEvol << potentialEvolution[i][j];

			if( flowParams.getSolveEntropyFlow() ){ fileFlowEvol.width(colW); fileFlowEvol << entropyEvolution[i][j]; }

        	fileFlowEvol << "\n";
		}
		fileFlowEvol << "\n\n";
    }

	fileFlowEvol.close();

}


void SU2QuarkMesonModelEffectiveAction::logParametersToFile(string fileName)
{	
	int dataPrecision = 15;

	ofstream fileLog;
    fileLog.open("parameters_"+fileName+".dat", std::fstream::in | std::ofstream::out | std::ios::trunc);
    fileLog.precision(dataPrecision);
	
	const double cutoff = modelParams.getModelCutoff();

	fileLog << "SU2 Quark-Meson model parameters:\n";
    fileLog << "modelCutoff[GeV] = " << cutoff << "\n";
	fileLog << "yukawaCoupling = " << modelParams.getYukawaCoupling() << "\n";
	fileLog << "c2UVPotential/modelCutoff = " << modelParams.getC2UVPotential()/cutoff << "\n";
	fileLog << "c4UVPotential = " << modelParams.getC4UVPotential() << "\n";
	fileLog << "c1SymmetryBreaking/modelCutoff^3 = " << modelParams.getC1SymmetryBreaking()/( pow(cutoff,3) ) << "\n";
	fileLog << "temperature[GeV] = " << modelParams.getTemperature() << "\n";
	fileLog << "chemicalPotentialUpQuark[GeV] = " << modelParams.getChemicalPotentialUpQuark() << "\n";
	fileLog << "chemicalPotentialDownQuark[GeV] = " << modelParams.getChemicalPotentialDownQuark() << "\n";
	
	fileLog << "\n\n\n";

	fileLog << "OneDimensionalGrid parameters:\n";
    fileLog << "gridMin[GeV] = " << sigmaGrid.getGridMin() << "\n";
    fileLog << "gridMax[GeV] = " << sigmaGrid.getGridMax() << "\n";
	fileLog << "gridLength = " << sigmaGrid.getGridLength() << "\n";
	fileLog << "gridDelta[GeV] = " << sigmaGrid.getGridDelta() << "\n";
	fileLog << "DerivativeMethod1D = " << sigmaGrid.toStringDerivativeMethod1D() << "\n";

	fileLog << "\n\n\n";

	fileLog << "Flow parameters:\n";
    fileLog << "uvMomentumCutoff[GeV] = " << flowParams.getUVMomentumCutoff() << "\n";
	fileLog << "irMomentumCutoff[GeV] = " << flowParams.getIRMomentumCutoff() << "\n";
	fileLog << "initialRKStepSize[adimensional] = " << flowParams.getInitialRKStepSize() << "\n";
	fileLog << "saveFlowEvolution = " << flowParams.getSaveFlowEvolution() << "\n";
	fileLog << "saveFlowEvolutionAtEachDeltaK[GeV] = " << flowParams.getSaveFlowEvolutionAtEachDeltaK() << "\n";
	fileLog << "solveEntropyFlow = " << flowParams.getSolveEntropyFlow() << "\n";

	fileLog << "\n\n\n";

	fileLog << "Flow properties:\n";
	fileLog << "numberIterativeSteps = " << getNumberIterativeSteps() << "\n";

	fileLog.close();
}


void SU2QuarkMesonModelEffectiveAction::logEffectiveActionToFile(string fileName)
{	
	/*
	Explicit symmetry breaking is done after the flow is solved, however this method can be used at any scale.
	So, here we calculate the potential with explicit chiral symmetry braking for the cases where this method 
	is called before the infrared is reached.
	*/
	addExplicitSymmetryBreakingTerm();

	int dataPrecision = 15;
	int colW = 25;

    std::ofstream fileSol;
    fileSol.open("effectiveAction_"+fileName+".dat", std::fstream::in | std::ofstream::out | std::ios::trunc);
    fileSol.precision(dataPrecision);

	fileSol.width(colW); fileSol << "sigma";
    fileSol.width(colW); fileSol << "pot";
	fileSol.width(colW); fileSol << "potSymBroken";
	if( flowParams.getSolveEntropyFlow() ){ fileSol.width(colW); fileSol << "entropy"; }
	fileSol << "\n";

	for (int i = 0; i < sigmaGrid.getGridLength(); ++i)
    {   
        fileSol.width(colW); fileSol << sigma[i];
        fileSol.width(colW); fileSol << potential[i];
		fileSol.width(colW); fileSol << potentialWithSymmetryBreakingTerm[i];

		if( flowParams.getSolveEntropyFlow() ){ fileSol.width(colW); fileSol << entropy[i]; }

        fileSol << "\n";
    }

	fileSol.close();
}


void SU2QuarkMesonModelEffectiveAction::logAllToFiles(string fileName)
{	
	logParametersToFile(fileName);
	logEffectiveActionToFile(fileName);
	if( flowParams.getSaveFlowEvolution() ){ logFlowEvolutionToFile(fileName); }
}


void SU2QuarkMesonModelEffectiveAction::printPotentialVsSigmaOnConsole()
{	
	const int N = sigmaGrid.getGridLength();
	
	for (int i = 0; i < N; ++i)
	{ 
		printf("%i \t %.10f \t %.10f \n", i, sigma[i], potential[i]);
	}
}


branchIdentifier identifySolution(int a)
{
	if	    (a==0){ return singleSolution; }
	else if (a==1){ return highSolution; }
	else if (a==2){ return middleSolution; }
	else if (a==3){ return lowSolution; }
	else{ cout << "No such type of branch exists!"; abort(); }
}


SU2QuarkMesonModelGrandPotential::SU2QuarkMesonModelGrandPotential(SU2QuarkMesonModelEffectiveAction effectiveAction, InterpolationMethod method)
{ 	
	double temperature = effectiveAction.getModelParams().getTemperature();
	double chemicalPotentialUpQuark = effectiveAction.getModelParams().getChemicalPotentialUpQuark();
	double chemicalPotentialDownQuark = effectiveAction.getModelParams().getChemicalPotentialDownQuark();
	double g = effectiveAction.getModelParams().getYukawaCoupling();
	
	Interpolation1DimGSL sigmaVsPotential(method, effectiveAction.getSigmaField(), effectiveAction.getPotential());
	Interpolation1DimGSL sigmaVsBrokenPotential(method, effectiveAction.getSigmaField(), effectiveAction.getPotentialWithSymmetryBreakingTerm());
	Interpolation1DimGSL sigmaVsEntropy(method, effectiveAction.getSigmaField(), effectiveAction.getEntropy());

	vector<double> sigmaExtrema = sigmaVsBrokenPotential.findRoots1stDerivative(brent, 1E-8);
	sort(sigmaExtrema.begin(), sigmaExtrema.end());
	
	for (int i = 0; i < int(sigmaExtrema.size()); i++)
	{	
		SU2QuarkMesonModelActionExtremum sol;

		sol.setTemperature(temperature);
		sol.setChemicalPotentialUpQuark(chemicalPotentialUpQuark);
		sol.setChemicalPotentialDownQuark(chemicalPotentialDownQuark);
		sol.setNumberOfExtrema( int(sigmaExtrema.size()) );
		
		if ( sol.getNumberOfExtrema()==1 ){ sol.setBranchIdentifier( singleSolution ); }
		else
		{
			if ( i==0 ){ sol.setBranchIdentifier( lowSolution ); }
			else if ( i==1 ){ sol.setBranchIdentifier( middleSolution ); }
			else if ( i==2 ){ sol.setBranchIdentifier( highSolution ); }
		}
		
		sol.setSigmaExtremum(sigmaExtrema[i]);
		sol.setQuarkMassExtremum(g*sigmaExtrema[i]);
		sol.setPionCurvMass2Extremum( (sigmaVsPotential.evaluate1stDerivative( sigmaExtrema[i] ))/(sigmaExtrema[i]) );
		sol.setSigmaCurvMass2Extremum( sigmaVsPotential.evaluate2ndDerivative( sigmaExtrema[i] ) );
		sol.setGrandPotentialExtremum( sigmaVsBrokenPotential.evaluate( sigmaExtrema[i] ) );

		//Include entropy if calculated
		if( effectiveAction.getFlowParams().getSolveEntropyFlow() )
		{	
			sol.setEntropyExtremum( sigmaVsEntropy.evaluate( sigmaExtrema[i] ) );
		}

		grandPotential.push_back( sol );
	}
}


void SU2QuarkMesonModelGrandPotential::addExtrema(vector<SU2QuarkMesonModelActionExtremum> grandPotentialAux)
{
	grandPotential.insert(grandPotential.end(), grandPotentialAux.begin(), grandPotentialAux.end());
}
	

void SU2QuarkMesonModelGrandPotential::sortBySigma()
{	
	sort(
		grandPotential.begin(), grandPotential.end(), 
	    [](SU2QuarkMesonModelActionExtremum & a, SU2QuarkMesonModelActionExtremum & b) -> bool
		{ 	
			return a.getSigmaExtremum() > b.getSigmaExtremum(); 
		}
		);
}


void SU2QuarkMesonModelGrandPotential::sortBySigmaAndUpQuarkChemicalPotentialInTheHighBranch()
{	
	sortBySigma();
	
	vector<SU2QuarkMesonModelActionExtremum> highBranch;
	for (int i = 0; i < getLength(); i++)
	{
		if ( getExtrema()[i].getBranchIdentifier()==singleSolution )
		{
			highBranch.push_back( grandPotential[i] );
		}
		else if( getExtrema()[i].getBranchIdentifier()==highSolution )
		{
			highBranch.push_back( grandPotential[i] );
		}
		else{ break; }	
	}

	sort(
		highBranch.begin(), highBranch.end(), 
	    [](SU2QuarkMesonModelActionExtremum & a, SU2QuarkMesonModelActionExtremum & b) -> bool
		{ 	
			//return a->getSigmaExtrema() > b->getSigmaExtrema();
			return a.getChemicalPotentialUpQuark() < b.getChemicalPotentialUpQuark(); 
		}
		);

	grandPotential.erase(grandPotential.begin(),grandPotential.begin()+highBranch.size());	
	grandPotential.insert(grandPotential.begin(), highBranch.begin(), highBranch.end());
}


void SU2QuarkMesonModelGrandPotential::logGrandPotentialToFile(string fileName)
{	
	int dataPrecision = 15;
	int colW = 25;

    std::ofstream fileGrandPotential;
    fileGrandPotential.open("grandPotential_"+fileName+".dat", std::fstream::in | std::ofstream::out | std::ios::trunc);
    fileGrandPotential.precision(dataPrecision);

	fileGrandPotential.width(colW); fileGrandPotential << "T[GeV]";
    fileGrandPotential.width(colW); fileGrandPotential << "Cpu[GeV]";
	fileGrandPotential.width(colW); fileGrandPotential << "Cpd[GeV]";

	fileGrandPotential.width(colW); fileGrandPotential << "Nextrema";
    fileGrandPotential.width(colW); fileGrandPotential << "BranchID";
	fileGrandPotential.width(colW); fileGrandPotential << "sigma[GeV]";

	fileGrandPotential.width(colW); fileGrandPotential << "Mquark[GeV]";
    fileGrandPotential.width(colW); fileGrandPotential << "Mpion^2[GeV^2]";
	fileGrandPotential.width(colW); fileGrandPotential << "Msigma^2[GeV^2]";

	fileGrandPotential.width(colW); fileGrandPotential << "Omega[GeV^4]";
	fileGrandPotential.width(colW); fileGrandPotential << "Entropy[GeV^3]";

	fileGrandPotential << "\n";

	for (int i = 0; i < getLength(); i++)
    {   
        fileGrandPotential.width(colW); fileGrandPotential << getTemperature(i);
        fileGrandPotential.width(colW); fileGrandPotential << getChemicalPotentialUpQuark(i);
		fileGrandPotential.width(colW); fileGrandPotential << getChemicalPotentialDownQuark(i);
		
		fileGrandPotential.width(colW); fileGrandPotential << getNumberOfExtrema(i);
		fileGrandPotential.width(colW); fileGrandPotential << getBranchIdentifier(i);
		fileGrandPotential.width(colW); fileGrandPotential << getSigmaExtremum(i);

		fileGrandPotential.width(colW); fileGrandPotential << getQuarkMassExtremum(i);
		fileGrandPotential.width(colW); fileGrandPotential << getPionCurvMass2Extremum(i);
		fileGrandPotential.width(colW); fileGrandPotential << getSigmaCurvMass2Extremum(i);

		fileGrandPotential.width(colW); fileGrandPotential << getGrandPotentialExtremum(i);
		fileGrandPotential.width(colW); fileGrandPotential << getEntropyExtremum(i);

        fileGrandPotential << "\n";
    }

	fileGrandPotential.close();
}


SU2QuarkMesonModelGrandPotential::SU2QuarkMesonModelGrandPotential(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, InterpolationMethod method, int numberThreads, double temperature, vector<double> cpUpQuark, vector<double> cpDownQuark)
{	
	if( int(cpUpQuark.size())!=int(cpDownQuark.size()) )
	{ 
		cout << "The size of the lists of chemical potentials for the up and down quarks are not the same!";
		abort();
	}

	#pragma omp parallel num_threads(numberThreads)
	{
		SU2QuarkMesonModelGrandPotential grandPotFixedTempPrivate;
		#pragma omp for nowait
		for (int i = 0; i < int(cpUpQuark.size()); i++)
		{
			//quark-meson model parameters
			double Lambda = modelParams.getModelCutoff();
			double gS = modelParams.getYukawaCoupling();
			double m = modelParams.getC2UVPotential();
			double lambda = modelParams.getC4UVPotential();
			double c = modelParams.getC1SymmetryBreaking();
			SU2QuarkMesonModelParameters modelParamsAux(Lambda, gS, m, lambda, c, temperature, cpUpQuark[i], cpDownQuark[i]);	

			SU2QuarkMesonModelEffectiveAction action(modelParamsAux, sigmaGrid, flowParams);
			action.solveFlowEqsLPA();

			SU2QuarkMesonModelGrandPotential grandPot(action, method);

			grandPotFixedTempPrivate.addExtrema( grandPot.getExtrema() );
		}

		#pragma omp critical
		{
			addExtrema( grandPotFixedTempPrivate.getExtrema() );
		}
	}

	//sort the calculations
	sortBySigmaAndUpQuarkChemicalPotentialInTheHighBranch();
}


void runPhaseDiagramAtFixedTemperature(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, InterpolationMethod method, int numberThreads, double temperature, vector<double> &cpQuark)
{	
	sort(cpQuark.begin(), cpQuark.end());
	SU2QuarkMesonModelGrandPotential grandPotFixedTemp(modelParams, sigmaGrid, flowParams, method, numberThreads, temperature, cpQuark, cpQuark);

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
	string fileName = "T"+to_string(temperature)+"_CpMin"+to_string(cpMin)+"_CpMax"+to_string(cpMax);
	grandPotFixedTemp.logGrandPotentialToFile(fileName);
}


void runPhaseDiagramAtFixedTemperature(SU2QuarkMesonModelParameters modelParams, OneDimensionalGrid sigmaGrid, QuarkMesonFlowParameters flowParams, InterpolationMethod method, int numberThreads, double temperature, double cpQuarkMin, double cpQuarkMax, int N)
{	
	vector<double> cpQuark;

	double deltaCpQuark = (cpQuarkMax-cpQuarkMin)/( N-1 );
	for (int i = 0; i < N; i++)
	{
		cpQuark.push_back( cpQuarkMin + i*deltaCpQuark );
	}

	runPhaseDiagramAtFixedTemperature(modelParams, sigmaGrid, flowParams, method, numberThreads, temperature, cpQuark);
}


SU2QuarkMesonModelGrandPotential::SU2QuarkMesonModelGrandPotential(string fileName)
{	
	double col[11];

    std::ifstream cin(fileName);
    std::string line;
    int lineCounter = 0; //line number counter
    while (std::getline(cin, line)) 
    {
        std::istringstream ss(line);
        
		if( lineCounter>0 )
		{	
			ss >> col[0] >> col[1] >> col[2] >> col[3] >> col[4] >> col[5] >> col[6] >> col[7] >> col[8] >> col[9] >> col[10];
		
			SU2QuarkMesonModelActionExtremum actionExtremum;
			actionExtremum.setTemperature(col[0]);
			actionExtremum.setChemicalPotentialUpQuark(col[1]);
			actionExtremum.setChemicalPotentialDownQuark(col[2]);
			actionExtremum.setNumberOfExtrema(col[3]);
			actionExtremum.setBranchIdentifier( identifySolution(int(col[4])) );
			actionExtremum.setSigmaExtremum(col[5]);
			actionExtremum.setQuarkMassExtremum(col[6]);
			actionExtremum.setPionCurvMass2Extremum(col[7]);
			actionExtremum.setSigmaCurvMass2Extremum(col[8]);
			actionExtremum.setGrandPotentialExtremum(col[9]);
			actionExtremum.setEntropyExtremum(col[10]);

			vector<SU2QuarkMesonModelActionExtremum> actionExtremumAux;
			actionExtremumAux.push_back( actionExtremum );

			addExtrema( actionExtremumAux );
		}

        lineCounter = lineCounter + 1;
    }
    cin.close();
}
