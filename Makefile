SHELL := /bin/bash
#CXX = g++ -std=c++11 -fopenmp
#CXX = g++ -O3 -std=c++11 -fopenmp
CXX = g++ -O3 -Wall -Wextra -Wfloat-equal -Wundef -Wlogical-op -Wmissing-declarations -Wredundant-decls -Wshadow -std=c++11 -fopenmp
#CXX = g++ -Wall -Wextra -Wfloat-equal -Wundef -Wlogical-op -Wmissing-declarations -Wredundant-decls -Wshadow -std=c++11 -fopenmp

INCLUDE_DIRS = -Isrc -Isrc/interpolation_methods -Isrc/ini_file_parser -Isrc/su2_quark_meson_model

DEPS = src/derivative_finite_differences.h \
	   src/OneDimensionalGrid.h \
	   src/root_solver_gsl.h \
	   src/InterpolationGSL1Dim.h \
	   src/OneVariableFunction.h \
	   src/SU2QuarkMesonModelFlowEquations.h \
	   src/SU2QuarkMesonModelEffectiveAction.h \
	   src/SU2QuarkMesonModelGrandPotential.h \
	   src/SU2QuarkMesonModelGrandPotentialCalculator.h \
	   src/SU2QuarkMesonModelPhaseDiagram.h \
	   src/interpolation_methods/LinearInterpolation.h \
	   src/interpolation_methods/QuadraticInterpolationGivenExtremum.h \
	   src/ini_file_parser/IniFileParser.h \
	   src/su2_quark_meson_model/SU2QuarkMesonModelGrandPotentialFileParser.h \
	   src/command_line_processor.h

OBJ =  obj/main.o \
	   obj/derivative_finite_differences.o \
	   obj/OneDimensionalGrid.o \
	   obj/root_solver_gsl.o \
	   obj/InterpolationGSL1Dim.o \
	   obj/OneVariableFunction.o \
	   obj/SU2QuarkMesonModelFlowEquations.o \
	   obj/SU2QuarkMesonModelEffectiveAction.o \
	   obj/SU2QuarkMesonModelGrandPotential.o \
	   obj/SU2QuarkMesonModelGrandPotentialCalculator.o \
	   obj/SU2QuarkMesonModelPhaseDiagram.o \
	   obj/interpolation_methods/LinearInterpolation.o \
	   obj/interpolation_methods/QuadraticInterpolationGivenExtremum.o \
	   obj/ini_file_parser/IniFileParser.o \
	   obj/su2_quark_meson_model/SU2QuarkMesonModelGrandPotentialFileParser.o \
	   obj/command_line_processor.o


obj/%.o: src/%.cpp $(DEPS)
	$(CXX) $(INCLUDE_DIRS) -c $< -o $@

obj/interpolation_methods/%.o: src/interpolation_methods/%.cpp $(DEPS)
	@mkdir -p $(dir $@)
	$(CXX) $(INCLUDE_DIRS) -c $< -o $@

obj/ini_file_parser/%.o: src/ini_file_parser/%.cpp $(DEPS)
	@mkdir -p $(dir $@)
	$(CXX) $(INCLUDE_DIRS) -c $< -o $@

obj/su2_quark_meson_model/%.o: src/su2_quark_meson_model/%.cpp $(DEPS)
	@mkdir -p $(dir $@)
	$(CXX) $(INCLUDE_DIRS) -c $< -o $@

run: $(OBJ) 
	$(CXX) $(OBJ) $(INCLUDE_DIRS) -L/usr/local/lib -lgsl -lgslcblas -o bin/qmFRG.out

clean: 
	rm -f bin/qmFRG.out $(OBJ)
