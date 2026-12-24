#pragma once

#include "../Math/ProfileMatrix.h"

class GaussSeidel
{
public:
    GaussSeidel(double eps, int maxIterations);
    bool solve(const ProfileMatrix& A, const std::vector<double>& b, std::vector<double>& q);
    int getIterations() const { return iterations; }
    double getResidual() const { return residual; }
    bool isConverged() const { return converged; }
    double getEps() const { return eps; }
    int getMaxIterations() const { return maxIterations; }

private:
    double eps;
    int maxIterations;
    int iterations = 0;
    double residual = 0;
    bool converged = false;

    static double norm(const std::vector<double>& v);
    static double calculateResidual(const ProfileMatrix& A, const std::vector<double>& b,
                                    const std::vector<double>& q, std::vector<double>& work);
};
