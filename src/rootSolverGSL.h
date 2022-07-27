#ifndef ROOTSOLVERGSL_H
#define ROOTSOLVERGSL_H

#include <gsl/gsl_vector.h>

enum multiRootFindingMethod { hybrids, hybrid, dnewton, broyden };

void multiDimensionalRootFind(int , double , double* , void* , int (const gsl_vector*, void*, gsl_vector*), multiRootFindingMethod );

enum rootFindingMethod { brent, bisection, falsepos };

double OneDimensionalRootFind(double , double , double , void* , double placeholder_f (double, void*), rootFindingMethod );

#endif