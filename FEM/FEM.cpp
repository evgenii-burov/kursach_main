#include "FEM.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

FEM::FEM(const Mesh& mesh, int degree, const Problem& problem, const GaussSeidel& solver)
    : mesh(mesh), basis(degree), problem(problem), solver(solver),
      b(mesh.getNodeCount(degree)), q(b.size()),
      localG(basis.getSize(), basis.getSize()), localM(basis.getSize(), basis.getSize()),
      localB(basis.getSize()), F(basis.getSize())
{
    A.generatePortrait(mesh.getElementCount(), degree);
}

void FEM::clear()
{
    A.clear();
    std::fill(b.begin(), b.end(), 0.0);
    std::fill(q.begin(), q.end(), 0.0);
    normalized = false;
}

void FEM::calculateLocalG(double R, double h, double left, double right)
{
    if (!(left > 0 && right > 0 && std::isfinite(left) && std::isfinite(right)))
        throw std::invalid_argument("Lambda must be finite and positive");
    // (R + h*xi) * (left + (right-left)*xi) = a0 + a1*xi + a2*xi^2.
    const double a0 = R * left;
    const double a1 = h * left + R * (right - left);
    const double a2 = h * (right - left);
    for (int i = 0; i < basis.getSize(); ++i)
        for (int j = 0; j < basis.getSize(); ++j)
            localG(i, j) = (a0 * basis.getD(0)(i, j) + a1 * basis.getD(1)(i, j)
                          + a2 * basis.getD(2)(i, j)) / h;
}

void FEM::calculateLocalM(double R, double h, double left, double right)
{
    if (!(left >= 0 && right >= 0 && std::isfinite(left) && std::isfinite(right)))
        throw std::invalid_argument("Gamma must be finite and nonnegative");
    const double c0 = R * left;
    const double c1 = h * left + R * (right - left);
    const double c2 = h * (right - left);
    for (int i = 0; i < basis.getSize(); ++i)
        for (int j = 0; j < basis.getSize(); ++j)
            localM(i, j) = h * (c0 * basis.getC(0)(i, j) + c1 * basis.getC(1)(i, j)
                              + c2 * basis.getC(2)(i, j));
}

void FEM::calculateLocalB(int k, double R, double h)
{
    for (int j = 0; j < basis.getSize(); ++j)
        F[j] = problem.f(mesh.getNode(k, j, basis.getDegree()));

    for (int i = 0; i < basis.getSize(); ++i)
    {
        localB[i] = 0;
        for (int j = 0; j < basis.getSize(); ++j)
            localB[i] += h * (R * basis.getC(0)(i, j) + h * basis.getC(1)(i, j)) * F[j];
    }
}

void FEM::calculateLocalSystem(int k)
{
    const double R = mesh.getR(k);
    const double h = mesh.getH(k);
    // Даже для p = 3 коэффициенты интерполируются только по концам.
    const double right = mesh.getNode(k, basis.getDegree(), basis.getDegree());
    calculateLocalG(R, h, problem.lambda(R), problem.lambda(right));
    calculateLocalM(R, h, problem.gamma(R), problem.gamma(right));
    calculateLocalB(k, R, h);
}

void FEM::addLocalSystem(int k)
{
    const int p = basis.getDegree();
    for (int i = 0; i <= p; ++i)
    {
        const int row = mesh.getGlobalIndex(k, i, p);
        b[row] += localB[i];
        for (int j = 0; j <= p; ++j)
            A.add(row, mesh.getGlobalIndex(k, j, p), localG(i, j) + localM(i, j));
    }
}

void FEM::assemble()
{
    clear();
    for (int k = 0; k < mesh.getElementCount(); ++k)
    {
        calculateLocalSystem(k);
        addLocalSystem(k);
    }
}

void FEM::applyType1(int i, double ug)
{
    // У граничного узла есть соседи только в одном элементе.
    const int first = i == 0 ? 0 : i - basis.getDegree();
    for (int j = first; j <= first + basis.getDegree(); ++j)
        if (j != i)
            b[j] -= A.get(j, i) * ug;
    A.clearRow(i);
    A.clearColumn(i);
    A.set(i, i, 1);
    b[i] = ug;
}

void FEM::applyType2(int i, double r, double theta)
{
    b[i] += r * theta;
}

void FEM::applyType3(int i, double r, double beta, double uBeta)
{
    A.add(i, i, r * beta);
    b[i] += r * beta * uBeta;
}

void FEM::applyBoundaryConditions()
{
    const int last = A.getSize() - 1;
    const auto& left = problem.getLeftBC();
    const auto& right = problem.getRightBC();
    bool fixed = false;
    for (int i : {0, last})
    {
        const auto& bc = i == 0 ? left : right;
        const double r = i == 0 ? mesh.getLeft() : mesh.getRight();
        switch (bc.type)
        {
        case BoundaryType::type1:
            fixed = true;
            break;
        case BoundaryType::type2:
            applyType2(i, r, bc.theta);
            break;
        case BoundaryType::type3:
            applyType3(i, r, bc.beta, bc.uBeta);
            fixed = fixed || bc.beta > 0;
            break;
        }
    }

    if (left.type == BoundaryType::type1) applyType1(0, left.ug);
    if (right.type == BoundaryType::type1) applyType1(last, right.ug);
    if (fixed) return;

    // Положительная реакция хотя бы на одном элементе устраняет ядро констант.
    for (int k = 0; k < mesh.getElementCount(); ++k)
        if (problem.gamma(mesh.getR(k)) > 0) return;
    if (problem.gamma(mesh.getRight()) > 0) return;

    double sum = 0, scale = 0;
    for (double value : b)
    {
        sum += value;
        scale += std::abs(value);
    }
    const double tolerance = 64 * std::numeric_limits<double>::epsilon() * A.getSize() * scale;
    if (!std::isfinite(scale) || std::abs(sum) > tolerance)
        throw std::runtime_error("Incompatible flux and source: sum(b) is nonzero");
    applyType1(0, 0.0);
    normalized = true;
}

bool FEM::solve()
{
    return solver.solve(A, b, q);
}

bool FEM::run()
{
    assemble();
    applyBoundaryConditions();
    return solve();
}

double FEM::getElementValue(int k, double xi) const
{
    const int first = mesh.getGlobalIndex(k, 0, basis.getDegree());
    double value = 0;
    for (int i = 0; i < basis.getSize(); ++i)
        value += q[first + i] * basis.phi(i, xi);
    return value;
}

double FEM::getValue(double r) const
{
    const int k = mesh.findElement(r);
    return getElementValue(k, (r - mesh.getR(k)) / mesh.getH(k));
}

double FEM::getExact(double r) const
{
    return problem.exact(r) - (normalized ? problem.exact(mesh.getLeft()) : 0.0);
}

void FEM::saveSolution(const std::string& path) const
{
    std::ofstream output(path);
    output << std::setprecision(17) << "index r q\n";
    const int p = basis.getDegree();
    for (int k = 0; k < mesh.getElementCount(); ++k)
        for (int i = (k == 0 ? 0 : 1); i <= p; ++i)
        {
            const int index = mesh.getGlobalIndex(k, i, p);
            output << index << ' ' << mesh.getNode(k, i, p) << ' ' << q[index] << '\n';
        }
    output.close();
    if (!output)
        throw std::runtime_error("Cannot save " + path);
}

void FEM::printSystem() const
{
    A.print();
    for (double value : b) std::cout << value << ' ';
    std::cout << '\n';
}

void FEM::printLocalSystem() const
{
    localG.print();
    localM.print();
    for (double value : localB) std::cout << value << ' ';
    std::cout << '\n';
}
