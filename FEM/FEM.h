#pragma once

#include "Mesh.h"
#include "Basis.h"
#include "../Problem/Problem.h"
#include "../Solvers/GaussSeidel.h"

class FEM
{
public:
    FEM(const Mesh& mesh, int degree, const Problem& problem, const GaussSeidel& solver);
    void clear();
    void calculateLocalSystem(int k);
    void assemble();
    void applyBoundaryConditions();
    bool solve();
    bool run();

    double getValue(double r) const;
    double getElementValue(int k, double xi) const;
    double getExact(double r) const;
    bool isNormalized() const { return normalized; }
    const Mesh& getMesh() const { return mesh; }
    const Basis& getBasis() const { return basis; }
    const GaussSeidel& getSolver() const { return solver; }
    const std::vector<double>& getSolution() const { return q; }
    const ProfileMatrix& getMatrix() const { return A; }
    const std::vector<double>& getRhs() const { return b; }
    const Matrix& getLocalG() const { return localG; }
    const Matrix& getLocalM() const { return localM; }
    const std::vector<double>& getLocalB() const { return localB; }
    void saveSolution(const std::string& path) const;
    void printSystem() const;
    void printLocalSystem() const;

private:
    Mesh mesh;
    Basis basis;
    Problem problem;
    GaussSeidel solver;
    ProfileMatrix A;
    std::vector<double> b, q;
    Matrix localG, localM;
    std::vector<double> localB, F;
    bool normalized = false;

    void calculateLocalG(double R, double h, double left, double right);
    void calculateLocalM(double R, double h, double left, double right);
    void calculateLocalB(int k, double R, double h);
    void addLocalSystem(int k);
    void applyType1(int i, double ug);
    void applyType2(int i, double r, double theta);
    void applyType3(int i, double r, double beta, double uBeta);
};
