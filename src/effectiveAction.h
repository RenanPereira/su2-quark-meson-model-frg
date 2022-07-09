#ifndef EFFECTIVEACTION_H
#define EFFECTIVEACTION_H

using namespace std;

void modifyVariable(double &, double );

vector<double> vectorFromSet(vector<vector<double>*> , const int );

vector<double> vectorSum(vector<double> &, double , vector<double> &);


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
	
	vector<double> potentialWithSymmetryBreakingTerm;

	vector<double> scaleEvolution;
	vector<vector<double>> potentialEvolution;
	vector<vector<double>> entropyEvolution;

	int numberIterativeSteps = 0;

private:
	void setUVPotential();
	void setSigmaField(){ sigma = sigmaGrid.getGridPoints(); }
	void setNumberIterativeSteps(int numberIterativeStepsAux){ numberIterativeSteps = numberIterativeStepsAux; }

	void calculateNextStepFromRK4Potential(double , double , vector<double> & );
	void calculateNextStepFromRK4PotentialEntropy(double , double , vector<double> & , vector<double> &  );

	void saveFlowPropertiesAtThisMomentumScale(double , QuarkMesonFlowParameters &, double , int &);
	void calculateRHSFlowEqsPotential(double , vector<double> , vector<double> &);
	void calculateRHSFlowEqsPotentialEntropy(double , vector<double> , vector<double> &, vector<double> , vector<double> &);

public:
	SU2QuarkMesonModelEffectiveAction(){};
	SU2QuarkMesonModelEffectiveAction(SU2QuarkMesonModelParameters, OneDimensionalGrid );
	
	SU2QuarkMesonModelParameters getModelParams(){ return modelParams; }
	OneDimensionalGrid getSigmaGrid(){ return sigmaGrid; }

	int getNumberIterativeSteps(){ return numberIterativeSteps; }
	vector<double> getPotential(){ return potential; }
	vector<double> getEntropy(){ return entropy; }
	vector<double> getPotentialWithSymmetryBreakingTerm(){ return potentialWithSymmetryBreakingTerm; }
	double getPotential(int i){ return potential[i]; }
	double getEntropy(int i){ return entropy[i]; }
	double getPotentialWithSymmetryBreakingTerm(int i){ return potentialWithSymmetryBreakingTerm[i]; }
	
	void solveFlowEqsLPA(QuarkMesonFlowParameters );

	double optimalStepYokota(double, double );

	void addUVContributionFromHighMomentumModes();
	void addExplicitSymmetryBreakingTerm();

	void printPotentialVsSigmaOnConsole();
};


class SU2QuarkMesonModelGrandPotential
{
private:
	SU2QuarkMesonModelEffectiveAction effectiveAction;

public:
	SU2QuarkMesonModelGrandPotential(SU2QuarkMesonModelEffectiveAction effectiveActionAux){ effectiveAction = effectiveActionAux; };
	void numberOfExtrema();
};


#endif

