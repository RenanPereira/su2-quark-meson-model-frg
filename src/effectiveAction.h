#ifndef EFFECTIVEACTION
#define EFFECTIVEACTION

using namespace std;

vector<double> calculate1stDerivative5PointRule(const double , const int , vector<double> &);

vector<double> calculate2ndDerivative5PointRule(const double , const int , vector<double> &);


void modifyVariable(double &, double );

vector<double> vectorFromSet(vector<vector<double>*> , const int );

vector<double> vectorSum(vector<double> &, double , vector<double> &);


double fermiDistribution(double , double );

double boseDistribution(double , double );


double su2QuarkMesonModelUVPotential(double , double , double );

double su2QuarkMesonModelEnergySigma(double , double );

double su2QuarkMesonModelEnergyPion(double , double , double );

double su2QuarkMesonModelEnergyQuark(double , double , double );

double su2QuarkMesonModelOptimalStepYokotaFVacuum(double , double , double );

double su2QuarkMesonModelOptimalStepYokotaF(double , double , double , double );

double su2QuarkMesonModelOptimalStepYokotaGVacuum(double , double );

double su2QuarkMesonModelOptimalStepYokotaG(double , double , double );

double su2QuarkMesonModelRHSFlowEqPotentialVacuum(double , double , double , double );

double su2QuarkMesonModelRHSFlowEqPotential(double , double , double , double , double , double , double );

double su2QuarkMesonModelRHSFlowEqEntropy(double , double , double , double , double , double , double , double , double , double );

double su2QuarkMesonModelRHSFlowEqDensity(double , double , double , double , double , double , double , double , double );


double yStepRK4(double , double , double , double , double , double );

double tStep(double , double );


class SU2QuarkMesonModelParameters
{	
private:
	double modelCutoff = 0.0;
	double yukawaCoupling = 0.0;
	
	double c2UVPotential = 0.0;
	double c4UVPotential = 0.0;
	double c1SymmetryBreaking = 0.0;

	double temperature = 0.0;
	double chemicalPotentialUpQuark = 0.0;
	double chemicalPotentialDownQuark = 0.0;

public:
	SU2QuarkMesonModelParameters(){};
	SU2QuarkMesonModelParameters(SU2QuarkMesonModelParameters* );
	SU2QuarkMesonModelParameters(double, double, double, double, double, double, double, double);

	double getModelCutoff(){ return modelCutoff; }
	double getYukawaCoupling(){ return yukawaCoupling; }

	double getC2UVPotential(){ return c2UVPotential; }
	double getC4UVPotential(){ return c4UVPotential; }
	double getC1SymmetryBreaking(){ return c1SymmetryBreaking; }
	
	double getTemperature(){ return temperature; }
	double getChemicalPotentialUpQuark(){ return chemicalPotentialUpQuark; }
	double getChemicalPotentialDownQuark(){ return chemicalPotentialDownQuark; }
};


enum DifferentiationMethod1D { FiniteDifferences5PointRule, 
							   FiniteDifferences7PointRule,
							   FiniteDifferences9PointRule };


class OneDimensionalGrid
{	
private:
	double gridMin = 0;
	double gridMax = 0;
	int gridLength = 0;
	double gridDelta = 0;
	DifferentiationMethod1D derivativeMethod1D = FiniteDifferences5PointRule;

public:
	OneDimensionalGrid(){};
	OneDimensionalGrid(double, double, int);

	double getGridMin(){ return gridMin; }
	double getGridMax(){ return gridMax; }
	int getGridLength(){ return gridLength; }
	double getGridDelta(){ return gridDelta; }

	DifferentiationMethod1D getDerivativeMethod1D(){ return derivativeMethod1D; }
	void setDerivativeMethod1D(DifferentiationMethod1D derivativeMethod1DAux){ derivativeMethod1D = derivativeMethod1DAux; }

	vector<double> calculate1stDerivative(vector<double> &);
	vector<double> calculate2ndDerivative(vector<double> &);
};


class QuarkMesonFlowParameters
{	
private:
	double uvMomentumCutoff = 0;
	double irMomentumCutoff = 0;

	double initialRKStepSize = -1E-3;
    
    bool displayIterativeStepsOnConsole = false;
    
    bool saveFlowEvolution = false;
    double saveFlowEvolutionAtEachDeltaK = 0.020;
    
    bool solveEntropyFlow = false;

public:
	QuarkMesonFlowParameters(){};
	QuarkMesonFlowParameters(double, double );
	
	double getUVMomentumCutoff(){ return uvMomentumCutoff; }
	double getIRMomentumCutoff(){ return irMomentumCutoff; }
	
	double getInitialRKStepSize(){ return initialRKStepSize; }
	void setInitialRKStepSize(double initialRKStepSizeAux){ initialRKStepSize = initialRKStepSizeAux;}
	
	bool getDisplayIterativeStepsOnConsole(){ return displayIterativeStepsOnConsole; }
	void setDisplayIterativeStepsOnConsole(bool displayIterativeStepsOnConsoleAux){ displayIterativeStepsOnConsole = displayIterativeStepsOnConsoleAux; }
	
	bool getSaveFlowEvolution(){ return saveFlowEvolution; }
	
	double getSaveFlowEvolutionAtEachDeltaK(){ return saveFlowEvolutionAtEachDeltaK; }
	void setSaveFlowEvolutionAtEachDeltaK(int saveFlowEvolutionAtEachDeltaKAux){ saveFlowEvolutionAtEachDeltaK = saveFlowEvolutionAtEachDeltaKAux; }

	bool getSolveEntropyFlow(){ return solveEntropyFlow; }
	void setSolveEntropyFlow(bool solveEntropyFlowAux){ solveEntropyFlow = solveEntropyFlowAux; }
};


class SU2QuarkMesonModelEffectiveAction
{
private:
	SU2QuarkMesonModelParameters modelParams;
	OneDimensionalGrid sigmaGrid;

	vector<double> sigma;
	vector<double> potential;
	vector<double> entropy;

	vector<double> scaleEvolution;
	vector<vector<double>> potentialEvolution;
	vector<vector<double>> entropyEvolution;

	int numberIterativeSteps = 0;

public:
	SU2QuarkMesonModelEffectiveAction(SU2QuarkMesonModelParameters, OneDimensionalGrid );
	void setSigmaField();
	void setUVPotential();
	
	int getNumberIterativeSteps(){ return numberIterativeSteps; }
	void setNumberIterativeSteps(int numberIterativeStepsAux){ numberIterativeSteps = numberIterativeStepsAux; }
	
	void solveFlowEqsLPA(QuarkMesonFlowParameters );

	double optimalStepYokota(double, double );

	void calculateNextStepFromRK4Potential(double , double , vector<double> & );
	void calculateNextStepFromRK4PotentialEntropy(double , double , vector<double> & , vector<double> &  );

	void calculateRHSFlowEqsPotential(double , vector<double> , vector<double> &);
	void calculateRHSFlowEqsPotentialEntropy(double , vector<double> , vector<double> &, vector<double> , vector<double> &);

	void saveFlowPropertiesAtThisMomentumScale(double , QuarkMesonFlowParameters &, double , int &);

	void addUVContributionFromHighMomentumModes();

	void breakSymmetryExplicitly();



	void printEffectiveActionVsSigmaOnConsole();
};



#endif

