#ifndef EFFECTIVEACTION_H
#define EFFECTIVEACTION_H

#include <tuple>
#include "OneDimensionalGrid.h"
#include "Interpolation1DimGSL.h"

using namespace std;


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
	QuarkMesonFlowParameters flowParams;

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

	void saveFlowPropertiesAtThisMomentumScale(double , double , int &);
	void calculateRHSFlowEqsPotential(double , vector<double> , vector<double> &);
	void calculateRHSFlowEqsPotentialEntropy(double , vector<double> , vector<double> &, vector<double> , vector<double> &);

	void addUVContributionFromHighMomentumModes();
	void addExplicitSymmetryBreakingTerm();

public:
	SU2QuarkMesonModelEffectiveAction(){};
	SU2QuarkMesonModelEffectiveAction(SU2QuarkMesonModelParameters , OneDimensionalGrid , QuarkMesonFlowParameters );
	
	SU2QuarkMesonModelParameters getModelParams(){ return modelParams; }
	OneDimensionalGrid getSigmaGrid(){ return sigmaGrid; }
	QuarkMesonFlowParameters getFlowParams(){ return flowParams; }

	int getNumberIterativeSteps(){ return numberIterativeSteps; }
	vector<double> getSigmaField(){ return sigma; }
	vector<double> getPotential(){ return potential; }
	vector<double> getEntropy(){ return entropy; }
	vector<double> getPotentialWithSymmetryBreakingTerm(){ return potentialWithSymmetryBreakingTerm; }
	double getSigmaField(int i){ return sigma[i]; }
	double getPotential(int i){ return potential[i]; }
	double getEntropy(int i){ return entropy[i]; }
	double getPotentialWithSymmetryBreakingTerm(int i){ return potentialWithSymmetryBreakingTerm[i]; }
	
	void solveFlowEqsLPA();

	double optimalStepYokota(double, double );

	void logParametersToFile(string );
	void logEffectiveActionToFile(string );
	void logFlowEvolutionToFile(string );
	void logAllToFiles(string );

	void printPotentialVsSigmaOnConsole();
};


enum branchIdentifier { singleSolution, highSolution, middleSolution, lowSolution };


branchIdentifier identifySolution(int );


class SU2QuarkMesonModelActionExtremum
{
private:
	double temperature = 0.0;
	double chemicalPotentialUpQuark = 0.0;
	double chemicalPotentialDownQuark = 0.0;
	
	int numberOfExtrema = 0;
	branchIdentifier extremumId;
	double sigmaExtremum = 0.0;

	double quarkMassExtremum = 0.0;
	double pionCurvMass2Extremum = 0.0;
	double sigmaCurvMass2Extremum = 0.0;

	double grandPotentialExtremum = 0.0;
	double entropyExtremum = 0.0;

public:
	SU2QuarkMesonModelActionExtremum(){};
	
	void setTemperature(double temperatureAux){ temperature = temperatureAux; }
	void setChemicalPotentialUpQuark(double chemicalPotentialUpQuarkAux){ chemicalPotentialUpQuark = chemicalPotentialUpQuarkAux; }
	void setChemicalPotentialDownQuark(double chemicalPotentialDownQuarkAux){ chemicalPotentialDownQuark = chemicalPotentialDownQuarkAux; }
	void setNumberOfExtrema(int numberOfExtremaAux){ numberOfExtrema = numberOfExtremaAux; }
	void setBranchIdentifier(branchIdentifier extremumIdAux){ extremumId = extremumIdAux; }
	void setSigmaExtremum(double sigmaExtremumAux){ sigmaExtremum = sigmaExtremumAux; }
	void setQuarkMassExtremum(double quarkMassExtremumAux){ quarkMassExtremum = quarkMassExtremumAux; }
	void setPionCurvMass2Extremum(double pionCurvMass2ExtremumAux){ pionCurvMass2Extremum = pionCurvMass2ExtremumAux; }
	void setSigmaCurvMass2Extremum(double sigmaCurvMass2ExtremumAux){ sigmaCurvMass2Extremum = sigmaCurvMass2ExtremumAux; }
	void setGrandPotentialExtremum(double grandPotentialExtremumAux){ grandPotentialExtremum = grandPotentialExtremumAux; }
	void setEntropyExtremum(double entropyExtremumAux){ entropyExtremum = entropyExtremumAux; }
	
	double getTemperature(){ return temperature; }
	double getChemicalPotentialUpQuark(){ return chemicalPotentialUpQuark; }
	double getChemicalPotentialDownQuark(){ return chemicalPotentialDownQuark; }
	int getNumberOfExtrema(){ return numberOfExtrema; }
	branchIdentifier getBranchIdentifier(){ return extremumId; }
	double getSigmaExtremum(){ return sigmaExtremum; }
	double getQuarkMassExtremum(){ return quarkMassExtremum; }
	double getPionCurvMass2Extremum(){ return pionCurvMass2Extremum; }
	double getSigmaCurvMass2Extremum(){ return sigmaCurvMass2Extremum; }
	double getGrandPotentialExtremum(){ return grandPotentialExtremum; }
	double getEntropyExtremum(){ return entropyExtremum; }
};


class SU2QuarkMesonModelGrandPotential
{
private:
	vector<SU2QuarkMesonModelActionExtremum> grandPotential;

public:
	SU2QuarkMesonModelGrandPotential(){};
	SU2QuarkMesonModelGrandPotential(SU2QuarkMesonModelEffectiveAction , InterpolationMethod );
	SU2QuarkMesonModelGrandPotential(vector<SU2QuarkMesonModelActionExtremum> grandPotentialAux){ grandPotential = grandPotentialAux; }
	SU2QuarkMesonModelGrandPotential(SU2QuarkMesonModelParameters , OneDimensionalGrid , QuarkMesonFlowParameters , InterpolationMethod , int , double , vector<double> , vector<double> );
	SU2QuarkMesonModelGrandPotential(string );
	
	vector<SU2QuarkMesonModelActionExtremum> getExtrema(){ return grandPotential; }
	SU2QuarkMesonModelActionExtremum getExtremum(int i){ return grandPotential[i]; }
	int getLength(){ return int(grandPotential.size()); }
	
	double getTemperature(int i){ return grandPotential[i].getTemperature(); }
	double getChemicalPotentialUpQuark(int i){ return grandPotential[i].getChemicalPotentialUpQuark(); }
	double getChemicalPotentialDownQuark(int i){ return grandPotential[i].getChemicalPotentialDownQuark(); }
	int getNumberOfExtrema(int i){ return grandPotential[i].getNumberOfExtrema(); }
	branchIdentifier getBranchIdentifier(int i){ return grandPotential[i].getBranchIdentifier(); }
	double getSigmaExtremum(int i){ return grandPotential[i].getSigmaExtremum(); }
	double getQuarkMassExtremum(int i){ return grandPotential[i].getQuarkMassExtremum(); }
	double getPionCurvMass2Extremum(int i){ return grandPotential[i].getPionCurvMass2Extremum(); }
	double getSigmaCurvMass2Extremum(int i){ return grandPotential[i].getSigmaCurvMass2Extremum(); }
	double getGrandPotentialExtremum(int i){ return grandPotential[i].getGrandPotentialExtremum(); }
	double getEntropyExtremum(int i){ return grandPotential[i].getEntropyExtremum(); }

	void addExtrema(vector<SU2QuarkMesonModelActionExtremum> );
	
	void sortBySigma();
	void sortByUpQuarkChemicalPotential();
	void sortBySigmaAndUpQuarkChemicalPotentialInTheHighBranch();

	void logGrandPotentialToFile(string );
};


void runPhaseDiagramAtFixedTemperature(SU2QuarkMesonModelParameters , OneDimensionalGrid , QuarkMesonFlowParameters , InterpolationMethod , int , double , vector<double> &);
void runPhaseDiagramAtFixedTemperature(SU2QuarkMesonModelParameters , OneDimensionalGrid , QuarkMesonFlowParameters , InterpolationMethod , int , double , double , double , int );


#endif

