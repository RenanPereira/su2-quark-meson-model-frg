SHELL := /bin/bash
CXX = g++ -O3 -Wall -Wextra -Wfloat-equal -Wundef -Wlogical-op -Wmissing-declarations -Wredundant-decls -Wshadow -std=c++11 -fopenmp

INCLUDE_DIRS = -Isrc

DEPS = LinearInterpolation.h \
	   LinearInterpolationTests.h \
	   QuadraticInterpolationGivenExtremum.h \
	   QuadraticInterpolationGivenExtremumTests.h

OBJ =  main_tests.o \
	   LinearInterpolation.o \
	   LinearInterpolationTests.o \
	   QuadraticInterpolationGivenExtremum.o \
	   QuadraticInterpolationGivenExtremumTests.o


%.o: %.cpp $(DEPS)
	$(CXX) $(INCLUDE_DIRS) -c $< -o $@

run: $(OBJ) 
	$(CXX) $(OBJ) $(INCLUDE_DIRS)  -o runTests.out

clean: 
	rm -f runTests.out $(OBJ)
