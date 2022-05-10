SHELL := /bin/bash
#CXX = g++ -std=c++11 -fopenmp
CXX = g++ -O3 -std=c++11 -fopenmp
#CXX = g++ -Wall -Wextra -Wfloat-equal -Wundef -Wlogical-op -Wmissing-declarations -Wredundant-decls -Wshadow -std=c++11 -fopenmp

DEPS = src/parameters.h src src/effectiveAction.h
OBJ =  obj/main.o obj/effectiveAction.o


obj/%.o: src/%.cpp $(DEPS)
	$(CXX) $< -Iinclude -c -o $@

run: $(OBJ) 
	$(CXX) $(OBJ) -Iinclude -L/usr/local/lib -lgsl -lgslcblas -o bin/qmFRG.out

clean: 
	rm -f bin/qmFRG.out $(OBJ)


