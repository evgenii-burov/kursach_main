#pragma once

#include "../FEM/FEM.h"
#include <iosfwd>

class Test
{
public:
    static void run();
    static double calculateMaxError(const FEM& fem);
    static double calculateL2Error(const FEM& fem);
    static double calculateOrder(double previousError, double error, double previousH, double h);
    static void writeHeader(std::ostream& out);
    static double saveResults(std::ostream& out, const FEM& fem, const std::string& scenario,
                              bool hasExact, double previousH = 0, double previousError = 0);
    static bool study(const GaussSeidel& solver, std::ostream& out);
    static bool studyPolynomials(const GaussSeidel& solver, std::ostream& out);

private:
    static void testMatrix();
    static void testMesh();
    static void testBasis(int p);
    static void testSolver();
    static void testLocalMatrices();
    static void testAssembly();
    static void testPolynomial();
    static void testBoundaryConditions();
};
