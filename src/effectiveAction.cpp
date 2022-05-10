#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <omp.h>
#include <algorithm>
#include "effectiveAction.h"

using namespace std;


//Calculate the first derivative of the function f with finite differences (5 point rule)
vector<double> calculate1stDerivative5PointRule(const double dx, const int N, vector<double> &f)
{	
	vector<double> dfdx(N,0);

    //Calculate the first derivative of the points f[2] to f[N-3] with the 5 point rule
    for (int i = 2; i <= N-3; ++i)
    {
        dfdx[i] = ( f[i-2] - 8*f[i-1] + 8*f[i+1] - f[i+2] )/( 12*dx );
    }

    //Calculate the derivatives at the edges
    int j;

    //Calculate the first derivative at the points f[0] to f[1] with the 5 point rule 
    j = 1;
    dfdx[j] = ( - 3*f[j-1] - 10*f[j] + 18*f[j+1] - 6*f[j+2] + f[j+3] )/( 12*dx );
    j = 0;
    dfdx[j] = ( - 25*f[j] + 48*f[j+1] - 36*f[j+2] + 16*f[j+3] - 3*f[j+4] )/( 12*dx );

    //Calculate the first derivative at the points f[N-2] to f[N-1] with the 5 point rule 
    j = N - 2;
    dfdx[j] = ( 3*f[j+1] + 10*f[j] - 18*f[j-1] + 6*f[j-2] - f[j-3] )/( 12*dx );
    j = N - 1;
    dfdx[j] = ( 25*f[j] - 48*f[j-1] + 36*f[j-2] - 16*f[j-3] + 3*f[j-4] )/( 12*dx );

    return dfdx;
}


//Calculate the second derivative of the function f with finite differences (5 point rule)
vector<double> calculate2ndDerivative5PointRule(const double dx, const int N, vector<double> &f)
{	
	vector<double> d2fdx2(N,0);

    //Calculate the second derivative of the points f[2] to f[N-3] with the 5 point rule
    for (int i = 2; i <= N-3; ++i)
    {
        d2fdx2[i] = ( - f[i-2] + 16*f[i-1] - 30*f[i] + 16*f[i+1] - f[i+2] )/( 12*pow(dx,2) );
    }

    //Calculate the derivatives at the edges
    int j;

    //Calculate the second derivative at the points f[0] to f[1] with the 5 point rule 
    j = 1;
    d2fdx2[j] = ( 11*f[j-1] - 20*f[j] + 6*f[j+1] + 4*f[j+2] - f[j+3] )/( 12*pow(dx,2) );
    j = 0;
    d2fdx2[j] = ( 35*f[j] - 104*f[j+1] + 114*f[j+2] - 56*f[j+3] + 11*f[j+4] )/( 12*pow(dx,2) );

    //Calculate the second derivative at the points f[N-2] to f[N-1] with the 5 point rule 
    j = N-2;
    d2fdx2[j] = ( 11*f[j+1] - 20*f[j] + 6*f[j-1] + 4*f[j-2] - f[j-3] )/( 12*pow(dx,2) );
    j = N-1;
    d2fdx2[j] = ( 35*f[j] - 104*f[j-1] + 114*f[j-2] - 56*f[j-3] + 11*f[j-4] )/( 12*pow(dx,2) );
	
	return d2fdx2;
}


vector<double> OneDimensionalGrid::calculate1stDerivative(vector<double> &f)
{	
	const int N = getGridLength();
	const double dx = getGridDelta();
	const DifferentiationMethod1D method = getDerivativeMethod1D();

	const int Nf = f.size();
	if ( Nf!=N )
	{
		cout << "Trying to calculate 1st derivative in a grid with a different overall size when compared with the size of the given vector!\n";
		abort();
	}

	vector<double> dfdx;

	if ( method==FiniteDifferences5PointRule ){ dfdx = calculate1stDerivative5PointRule(dx, N, f); }

    return dfdx;
}


vector<double> OneDimensionalGrid::calculate2ndDerivative(vector<double> &f)
{	
	const int N = getGridLength();
	const double dx = getGridDelta();
	const DifferentiationMethod1D method = getDerivativeMethod1D();

	const int Nf = f.size();
	if ( Nf!=N )
	{
		cout << "Trying to calculate 2nd derivative in a grid with a different overall size when compared with the size of the given vector!\n";
		abort();
	}

	vector<double> d2fdx2;

	if ( method==FiniteDifferences5PointRule ){ d2fdx2 = calculate2ndDerivative5PointRule(dx, N, f); }

    return d2fdx2;
}


void modifyVariable(double &oldValue, double newValue){ oldValue = newValue; }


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


//Fermi-Dirac distribution function
double fermiDistribution(double temperature, double energy)
{
    double n = 1.0/( exp( energy/temperature ) + 1.0 );

    return n;
}


//Bose-Einstein distribution
double boseDistribution(double temperature, double energy)
{
    double n = 1.0/( exp( energy/temperature ) - 1.0 );

    return n;
}


double su2QuarkMesonModelUVPotential(double m, double lambda, double sigma)
{	
	double uvPotential = 0.5*pow(m, 2)*pow(sigma, 2) + 0.25*lambda*pow(sigma, 4);

	return uvPotential;
}


double su2QuarkMesonModelEnergySigma(double k, double d2Udsigma2)
{	
	double Esigma = sqrt( pow(k,2) + d2Udsigma2 );

	return Esigma;
}


double su2QuarkMesonModelEnergyPion(double k, double sigma, double dUdsigma)
{	
	double Epion = sqrt( pow(k,2) + dUdsigma/sigma  );

	return Epion;
}


double su2QuarkMesonModelEnergyQuark(double k, double sigma, double h)
{
	double Equark = sqrt( pow(k,2) + pow(h,2)*pow(sigma,2) );

	return Equark;
}


double su2QuarkMesonModelOptimalStepYokotaFVacuum(double k, double Epion, double sigma)
{
	double F = -pow(k,5)/( 8*pow(M_PI,2)*sigma*pow(Epion,3) );

	return F;
}


double su2QuarkMesonModelOptimalStepYokotaF(double T, double k, double Epion, double sigma)
{
	double auxF = ( 1 + 2*boseDistribution(T, Epion) ) + ( Epion/(2*T) )*( 4*boseDistribution(T, Epion)*( 1 + boseDistribution(T, Epion) ) );
	double F = -pow(k,5)*auxF/( 8*pow(M_PI,2)*sigma*pow(Epion,3) );

	return F;
}


double su2QuarkMesonModelOptimalStepYokotaGVacuum(double k, double Esigma)
{
	double G = -pow(k,5)/( 24*pow(M_PI,2)*pow(Esigma,3) );

	return G;
}


double su2QuarkMesonModelOptimalStepYokotaG(double T, double k, double Esigma)
{
	double aux_G = ( 1 + 2*boseDistribution(T, Esigma) ) + (Esigma/(2*T))*( 4*boseDistribution(T, Esigma)*( 1 + boseDistribution(T, Esigma) ) );		
	double G = -pow(k,5)*aux_G/( 24*pow(M_PI,2)*pow(Esigma,3) );

	return G;
}


double su2QuarkMesonModelRHSFlowEqPotentialVacuum(double k, double Esigma, double Epion, double Equark)
{	
	const double Nc = 3.0;

	double rhs = 0.0;
	rhs = ( pow(k,5)/( 12.0*pow(M_PI,2) ) )*( 1.0/Esigma + 3.0/Epion - 8.0*Nc/Equark ); 

	return rhs;
}


double su2QuarkMesonModelRHSFlowEqPotential(double T, double cpu, double cpd, double k, double Esigma, double Epion, double Equark)
{	
	const double Nc = 3.0;

	double rhs = 0.0;
	rhs = + 1.0*( 1.0 + 2.0*boseDistribution(T, Esigma) )/( Esigma ) 
		  + 3.0*( 1.0 + 2.0*boseDistribution(T, Epion)  )/( Epion ) 
		  - 4.0*Nc*( 1.0 - fermiDistribution(T, Equark + cpu) - fermiDistribution(T, Equark - cpu) )/( Equark )
		  - 4.0*Nc*( 1.0 - fermiDistribution(T, Equark + cpd) - fermiDistribution(T, Equark - cpd) )/( Equark );     
	rhs = ( pow(k,5)/( 12.0*pow(M_PI,2) ) )*rhs;

	return rhs;
}


double su2QuarkMesonModelRHSFlowEqEntropy(double T, double cpu, double cpd, double k, double Esigma, double Epion, double Equark, double sigma, double dSdsigma, double d2Sdsigma2)
{	
	const double Nc = 3.0;

	double rhs = 0.0;
	rhs = + 2.0*boseDistribution(T, Esigma)*( 1.0 + boseDistribution(T, Esigma) )*( 1.0/pow(T,2) + d2Sdsigma2/( 2.0*T*pow(Esigma,2) ) )
		  + 1.0*( 1.0 + 2.0*boseDistribution(T, Esigma) )*d2Sdsigma2/( 2.0*pow(Esigma,3) )
		  + 6.0*boseDistribution(T, Epion)*( 1.0 + boseDistribution(T, Epion) )*( 1.0/pow(T,2) + dSdsigma/( 2.0*T*pow(Epion,2)*sigma ) )
		  + 3.0*( 1.0 + 2.0*boseDistribution(T, Epion) )*dSdsigma/( 2.0*pow(Epion,3)*sigma )
		  + 8*Nc*( Equark + cpu )*fermiDistribution(T, Equark + cpu )*( 1.0 - fermiDistribution(T, Equark + cpu ) )/( 2.0*pow(T,2)*Equark )
		  + 8*Nc*( Equark - cpu )*fermiDistribution(T, Equark - cpu )*( 1.0 - fermiDistribution(T, Equark - cpu ) )/( 2.0*pow(T,2)*Equark )
		  + 8*Nc*( Equark + cpd )*fermiDistribution(T, Equark + cpd )*( 1.0 - fermiDistribution(T, Equark + cpd ) )/( 2.0*pow(T,2)*Equark )
		  + 8*Nc*( Equark - cpd )*fermiDistribution(T, Equark - cpd )*( 1.0 - fermiDistribution(T, Equark - cpd ) )/( 2.0*pow(T,2)*Equark );
	rhs = -( pow(k,5)/( 12.0*pow(M_PI,2) ) )*rhs;

	return rhs;
}


double su2QuarkMesonModelRHSFlowEqDensity(double T, double cpf, double k, double Esigma, double Epion, double Equark, double sigma, double dRhofdsigma, double d2Rhofdsigma2)
{	
	const double Nc = 3.0;

	double rhs = 0.0;
	rhs = + ( d2Rhofdsigma2/( 2.0*pow(Esigma,2) ) )*( ( 1.0 + 2.0*boseDistribution(T, Esigma) )/Esigma + 2.0*boseDistribution(T, Esigma)*( 1.0 + boseDistribution(T, Esigma) )/T )
		  + ( dRhofdsigma/( 2.0*pow(Epion,2)*sigma ) )*( 3.0*( 1.0 + 2.0*boseDistribution(T, Epion))/Epion + 6.0*boseDistribution(T, Epion)*( 1.0 + boseDistribution(T, Epion) )/T )
		  - 4*Nc*fermiDistribution(T, Equark + cpf )*( 1.0 - fermiDistribution(T, Equark + cpf ) )/( T*Equark )
		  + 4*Nc*fermiDistribution(T, Equark - cpf )*( 1.0 - fermiDistribution(T, Equark - cpf ) )/( T*Equark );
	rhs = -( pow(k,5)/( 12.0*pow(M_PI,2) ) )*rhs;

	return rhs;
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


OneDimensionalGrid::OneDimensionalGrid(double min, double max, int N)
{	
	gridMin = min;
	gridMax = max;
	gridLength = N;
	gridDelta = (gridMax - gridMin)/( gridLength - 1 );
}


QuarkMesonFlowParameters::QuarkMesonFlowParameters(double kUV, double kIR)
{	
	uvMomentumCutoff = kUV;
	irMomentumCutoff = kIR;
}


void SU2QuarkMesonModelEffectiveAction::setSigmaField()
{	
	const int N = sigmaGrid.getGridLength();
	const double sigmaMin = sigmaGrid.getGridMin();
	const double sigmaDelta = sigmaGrid.getGridDelta();

	for (int i = 0; i < N; ++i)
	{
		sigma[i] = sigmaMin + i*sigmaDelta;
	}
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


SU2QuarkMesonModelEffectiveAction::SU2QuarkMesonModelEffectiveAction(SU2QuarkMesonModelParameters modelParamsAux, OneDimensionalGrid sigmaGridAux)
{	
	modelParams = modelParamsAux;
	sigmaGrid = sigmaGridAux;

	int N = sigmaGrid.getGridLength();

	//set sigma field in vector
	sigma.assign(N, 0);
	setSigmaField();

	//set potential field in vector
	potential.assign(N, 0);
	setUVPotential();

	//set entropy field in vector
	entropy.assign(N, 0);

}


void SU2QuarkMesonModelEffectiveAction::solveFlowEqsLPA(QuarkMesonFlowParameters flowParams)
{
	//parameters
	const double Lambda = modelParams.getModelCutoff();
	const double kUV = flowParams.getUVMomentumCutoff();
	const double kIR = flowParams.getIRMomentumCutoff();


	//renormalization group "time" parameters
    double t = log(kUV/Lambda); //initial momentum scale converted to time
    double dt = flowParams.getInitialRKStepSize();


    //auxiliar accumulators
    int iterativeStepsAux = getNumberIterativeSteps(); //accumulator for the number of iterative steps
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
        if ( flowParams.getSaveFlowEvolution()==true ){ saveFlowPropertiesAtThisMomentumScale(Lambda, flowParams, t, saveFlowAux); }


        //increase the accumulator for the number of iterative steps
        iterativeStepsAux = iterativeStepsAux + 1;


        //if "displayRKStepsOnConsole" is true, print the current scale and Runge-Kutta step size
        if ( flowParams.getDisplayIterativeStepsOnConsole()==true ){ printf("k = %.15f \t t = %.15f \t dt = %.15f \n", Lambda*exp(t), t, dt); }
    }

    setNumberIterativeSteps(iterativeStepsAux);
}


void SU2QuarkMesonModelEffectiveAction::saveFlowPropertiesAtThisMomentumScale(double Lambda, QuarkMesonFlowParameters &flowParams, double t, int &saveFlowAux)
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


void SU2QuarkMesonModelEffectiveAction::breakSymmetryExplicitly(){}


void SU2QuarkMesonModelEffectiveAction::printEffectiveActionVsSigmaOnConsole()
{	
	const int N = sigmaGrid.getGridLength();
	
	for (int i = 0; i < N; ++i)
	{ 
		printf("%i \t %.10f \t %.10f \n", i, sigma[i], potential[i]);
	}
}



