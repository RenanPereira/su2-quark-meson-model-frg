SHELL := /bin/bash
#CXX = g++ -std=c++11 -fopenmp
#CXX = g++ -O3 -std=c++11 -fopenmp
CXX = g++ -O3 -Wall -Wextra -Wfloat-equal -Wundef -Wlogical-op -Wmissing-declarations -Wredundant-decls -Wshadow -std=c++11 -fopenmp
#CXX = g++ -Wall -Wextra -Wfloat-equal -Wundef -Wlogical-op -Wmissing-declarations -Wredundant-decls -Wshadow -std=c++11 -fopenmp

DEPS = src/derivativeByFiniteDifferences.h src/interpolation.h src/OneDimensionalGrid.h src/SU2QuarkMesonModelFlowEquations.h src/SU2QuarkMesonModelEffectiveAction.h src/rootSolverGSL.h src/InterpolationGSL1Dim.h src/OneVariableFunction.h src/SU2QuarkMesonModelGrandPotential.h src/SU2QuarkMesonModelGrandPotentialCalculator.h src/SU2QuarkMesonModelPhaseDiagram.h
OBJ =  obj/main.o obj/derivativeByFiniteDifferences.o obj/interpolation.o obj/OneDimensionalGrid.o obj/SU2QuarkMesonModelFlowEquations.o obj/SU2QuarkMesonModelEffectiveAction.o obj/rootSolverGSL.o obj/InterpolationGSL1Dim.o obj/OneVariableFunction.o obj/SU2QuarkMesonModelGrandPotential.o obj/SU2QuarkMesonModelGrandPotentialCalculator.o obj/SU2QuarkMesonModelPhaseDiagram.o


obj/%.o: src/%.cpp $(DEPS)
	$(CXX) $< -Iinclude -c -o $@

run: $(OBJ) 
	$(CXX) $(OBJ) -Iinclude -L/usr/local/lib -lgsl -lgslcblas -o bin/qmFRG.out

clean: 
	rm -f bin/qmFRG.out $(OBJ)


