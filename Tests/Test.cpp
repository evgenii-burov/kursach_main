#include "Test.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace
{
    // Для u = r^k и lambda = 1 имеем f = -k^2 r^(k-2).
    // При k = 1 берём lambda = r, чтобы правая часть была постоянной.
    constexpr std::array polynomialProblems{
        "one zero zero one type1 1 type1 1",
        "r zero minusTwo r type1 1 type1 2",
        "one zero minusFour square type1 1 type1 4",
        "one zero minusNineR cube type1 1 type1 8",
        "one zero minus16Square fourth type1 1 type1 16"
    };

    Problem makeProblem(const std::string& data)
    {
        std::istringstream input(data);
        Problem problem;
        problem.load(input);
        return problem;
    }

    void check(bool passed, const char* message)
    {
        if (!passed)
            throw std::runtime_error(message);
    }

    void near(double actual, double expected, const char* message, double tolerance = 1e-12)
    {
        check(std::abs(actual - expected) <= tolerance, message);
    }
}

void Test::testMatrix()
{
    Matrix mat{{1, 2, 3}, {4, 5, 6}};
    const std::vector<double> x{1, 2, -1};
    check(mat * x == std::vector<double>{2, 8}, "Dense matrix product");
    const Matrix twice = 2.0 * mat;
    mat += twice - mat;
    check(((mat + twice) / 4.0) * x == std::vector<double>{2, 8}, "Dense matrix arithmetic");
    mat.clear();
    check(mat.getRows() == 2 && mat.getCols() == 3 && mat(1, 2) == 0, "Dense matrix clear");
}

void Test::testMesh()
{
    Mesh mesh;
    mesh.generate(1, 7, 2);
    check(mesh.getNodeCount(3) == 7 && mesh.getNodeCount(1) == 3, "Node count");
    for (int k = 0; k < 2; ++k)
        for (int i = 0; i <= 3; ++i)
        {
            check(mesh.getGlobalIndex(k, i, 3) == 3 * k + i, "Global index");
            near(mesh.getNode(k, i, 3), 1 + 3 * k + i, "Cubic node");
        }
    check(mesh.findElement(1) == 0 && mesh.findElement(4) == 1 && mesh.findElement(7) == 1,
          "Element lookup");

    for (double rho : {0.5, 1.0, 1.0 + 1e-12, 2.0})
    {
        mesh.generate(1, 8, 3, rho);
        for (int k = 1; k < 3; ++k)
            near(mesh.getH(k) / mesh.getH(k - 1), rho, "Mesh ratio");
        Mesh refined = mesh;
        refined.refine();
        for (int k = 0; k < 3; ++k)
        {
            near(refined.getR(2 * k), mesh.getR(k), "Refinement boundary");
            near(refined.getH(2 * k), mesh.getH(k) / 2, "Refinement step");
        }
    }
}

void Test::testBasis(int p)
{
    Basis basis(p);
    for (int i = 0; i <= p; ++i)
        for (int j = 0; j <= p; ++j)
            near(basis.phi(i, double(j) / p), i == j ? 1.0 : 0.0, "Lagrange node");

    for (double xi : {0.0, 0.1, 0.5, 0.85, 1.0})
    {
        double sum = 0;
        for (int i = 0; i <= p; ++i)
            sum += basis.phi(i, xi);
        near(sum, 1.0, "Partition of unity");
    }

    for (int s = 0; s <= 2; ++s)
    {
        const Matrix& D = basis.getD(s);
        const Matrix& C = basis.getC(s);
        double total = 0;
        for (int i = 0; i <= p; ++i)
        {
            double row = 0;
            for (int j = 0; j <= p; ++j)
            {
                near(D(i, j), D(j, i), "D symmetry");
                near(C(i, j), C(j, i), "C symmetry");
                row += D(i, j);
                total += C(i, j);
            }
            near(row, 0, "D row sum");
        }
        near(total, 1.0 / (s + 1), "C sum");
    }
}

void Test::testSolver()
{
    ProfileMatrix A;
    A.generatePortrait(2, 3);
    check(A.getIa() == std::vector<int>{0, 0, 1, 3, 6, 7, 9, 12}, "Cubic portrait");
    check(A.get(4, 2) == 0 && A.getIndex(3, 6) == 9, "Cubic profile position");

    A.generatePortrait(2, 1);
    A.set(0, 0, 4);
    A.set(1, 1, 5);
    A.set(2, 2, 6);
    A.set(0, 1, 1);
    A.set(1, 0, 2);
    A.set(1, 2, -1);
    A.set(2, 1, 3);
    const std::vector<double> b{6, 9, 24};
    std::vector<double> y;
    A.multiply({1, 2, 3}, y);
    check(y == b, "Profile product");
    GaussSeidel single(1e-14, 1);
    std::vector<double> q{1, 1, 1};
    check(!single.solve(A, b, q) && single.getIterations() == 1, "Iteration limit");
    check(q == std::vector<double>{1.25, 1.5, 3.25}, "Gauss-Seidel first sweep");
    GaussSeidel solver(1e-14, 100);
    check(solver.solve(A, b, q), "Gauss-Seidel convergence");
    for (int i = 0; i < 3; ++i)
        near(q[i], i + 1, "Gauss-Seidel solution");
    q.assign(3, 0.0);
    check(solver.solve(A, {0, 0, 0}, q) && solver.getIterations() == 0, "Zero RHS");
    A.clear();
    A.set(0, 0, 1);
    A.set(1, 1, 1);
    A.set(2, 2, 1);
    check(single.solve(A, b, q) && single.getIterations() == 1, "Convergence at limit");
    check(single.solve(A, {0, 0, 0}, q) && single.getIterations() == 1, "Absolute residual");
}

void Test::testLocalMatrices()
{
    Mesh mesh;
    mesh.generate(1, 2, 1);
    for (int p : {1, 3})
    {
        FEM fem(mesh, p, makeProblem("one zero minusTwo none type1 1 type1 2"),
                GaussSeidel(1e-13, 1000));
        fem.calculateLocalSystem(0);
        for (int i = 0; i <= p; ++i)
            for (int j = 0; j <= p; ++j)
            {
                near(fem.getLocalM()(i, j), 0, "Zero mass");
                if (p == 1)
                    near(fem.getLocalG()(i, j), i == j ? 1.5 : -1.5, "Linear stiffness");
            }
        const auto& load = fem.getLocalB();
        near(std::accumulate(load.begin(), load.end(), 0.0), -3, "Local load sum");
    }
}

void Test::testAssembly()
{
    Mesh mesh;
    mesh.generate(1, 3, 2);
    FEM fem(mesh, 1, makeProblem("one zero minusTwo none type1 1 type1 3"),
            GaussSeidel(1e-13, 1000));
    fem.assemble();
    const auto& A = fem.getMatrix();
    near(A.get(1, 1), 4, "Shared diagonal");
    near(fem.getRhs()[1], -4, "Shared load");
    fem.applyBoundaryConditions();
    near(fem.getRhs()[1], 5, "Elimination of prescribed values");
    for (int i : {0, 2})
    {
        near(A.get(i, 1), 0, "Cleared row");
        near(A.get(1, i), 0, "Cleared column");
        near(A.get(i, i), 1, "Prescribed diagonal");
    }
}

void Test::testPolynomial()
{
    Mesh mesh;
    mesh.generate(1, 2, 4);
    GaussSeidel solver(1e-14, 100000);
    for (int k = 0; k < int(polynomialProblems.size()); ++k)
        for (int p : {1, 3})
        {
            FEM fem(mesh, p, makeProblem(polynomialProblems[k]), solver);
            check(fem.run(), "Polynomial solution convergence");
            const double error = calculateL2Error(fem);
            if (k <= p)
            {
                near(error, 0, "Polynomial reproduction inside elements", 1e-10);
                near(calculateMaxError(fem), 0, "Polynomial reproduction at nodes", 1e-10);
            }
            else
                check(error > 1e-8, "Missing error above the basis degree");

            if (k == 2 && p == 1)
            {
                near(calculateMaxError(fem), 0, "Quadratic solution at linear nodes", 1e-10);
                near(fem.getValue(1.125) - fem.getExact(1.125), 1.0 / 64,
                     "Quadratic error at the first midpoint", 1e-10);
            }
        }

    mesh.generate(1, 2, 4, 1.2);
    for (int p : {1, 3})
    {
        FEM fem(mesh, p, makeProblem("r zero minusTwo r type1 1 type2 2"), solver);
        check(fem.run(), "Linear solution convergence");
        near(calculateMaxError(fem), 0, "Linear solution", 1e-10);
        near(fem.getValue(1.37), 1.37, "Linear interpolation", 1e-10);
    }
    FEM cubic(mesh, 3, makeProblem("r two cubic cube type3 1 -2 type1 8"), solver);
    check(cubic.run(), "Cubic solution convergence");
    near(calculateMaxError(cubic), 0, "Cubic nodal error", 1e-10);
    near(calculateL2Error(cubic), 0, "Cubic L2 error", 1e-10);
    near(cubic.getValue(2), 8, "Right endpoint");

    mesh.generate(1, 2, 1);
    FEM unit(mesh, 1, makeProblem("one zero zero zero type1 1 type1 1"), solver);
    check(unit.run(), "Constant solution convergence");
    near(calculateL2Error(unit), std::sqrt(1.5), "Radial L2 weight");
}

void Test::testBoundaryConditions()
{
    Mesh mesh;
    mesh.generate(1, 2, 3);
    GaussSeidel solver(1e-14, 100000);
    for (const char* conditions : {"type2 -1 type1 2", "type1 1 type3 2 3",
                                   "type2 -1 type2 2", "type3 1 0 type2 2"})
    {
        FEM fem(mesh, 3, makeProblem(std::string("r zero minusTwo r ") + conditions), solver);
        check(fem.run(), "Boundary convergence");
        near(calculateMaxError(fem), 0, "Boundary conditions", 1e-10);
    }
    FEM zeroFlux(mesh, 1, makeProblem("one zero zero none type3 0 4 type2 0"), solver);
    check(zeroFlux.run() && zeroFlux.isNormalized(), "Zero beta normalization");
    FEM incompatible(mesh, 1, makeProblem("one zero zero none type2 1 type2 0"), solver);
    incompatible.assemble();
    try
    {
        incompatible.applyBoundaryConditions();
    }
    catch (const std::runtime_error&)
    {
        return;
    }
    throw std::runtime_error("Incompatible flux accepted");
}

void Test::run()
{
    testMatrix();
    testMesh();
    testBasis(1);
    testBasis(3);
    testSolver();
    testLocalMatrices();
    testAssembly();
    testPolynomial();
    testBoundaryConditions();
    std::cout << "All FEM checks passed (p = 1, 3).\n";
}

namespace
{
    double maxStep(const Mesh& mesh)
    {
        double h = 0;
        for (int k = 0; k < mesh.getElementCount(); ++k)
            h = std::max(h, mesh.getH(k));
        return h;
    }

    // Восьмиточечная квадратура Гаусса на части шаблонного элемента.
    double integrateError(const FEM& fem, int k, double left, double right)
    {
        constexpr double nodes[] = {0.1834346424956498, 0.5255324099163290,
                                    0.7966664774136267, 0.9602898564975363};
        constexpr double weights[] = {0.3626837833783620, 0.3137066458778873,
                                      0.2223810344533745, 0.1012285362903763};
        const double half = (right - left) / 2;
        const double center = (left + right) / 2;
        const double R = fem.getMesh().getR(k);
        const double h = fem.getMesh().getH(k);
        double sum = 0;
        for (int i = 0; i < 4; ++i)
            for (double sign : {-1.0, 1.0})
            {
                const double xi = center + sign * half * nodes[i];
                const double r = R + h * xi;
                const double diff = fem.getExact(r) - fem.getElementValue(k, xi);
                sum += weights[i] * diff * diff * r;
            }
        return sum * half * h;
    }

    double checkedIntegral(const FEM& fem, int k, double a, double b, double whole, int depth)
    {
        const double mid = (a + b) / 2;
        const double left = integrateError(fem, k, a, mid);
        const double right = integrateError(fem, k, mid, b);
        const double sum = left + right;
        if (!std::isfinite(sum))
            throw std::runtime_error("Non-finite error integral");
        if (std::abs(sum - whole) <= 1e-8 * sum + 1e-25 || depth == 0)
            return sum;
        return checkedIntegral(fem, k, a, mid, left, depth - 1)
             + checkedIntegral(fem, k, mid, b, right, depth - 1);
    }
}

double Test::calculateL2Error(const FEM& fem)
{
    double square = 0;
    for (int k = 0; k < fem.getMesh().getElementCount(); ++k)
        square += checkedIntegral(fem, k, 0, 1, integrateError(fem, k, 0, 1), 10);
    return std::sqrt(square);
}

double Test::calculateMaxError(const FEM& fem)
{
    const Mesh& mesh = fem.getMesh();
    const int p = fem.getBasis().getDegree();
    double error = 0;
    for (int k = 0; k < mesh.getElementCount(); ++k)
        for (int i = (k == 0 ? 0 : 1); i <= p; ++i)
        {
            const double r = mesh.getNode(k, i, p);
            const double q = fem.getSolution()[mesh.getGlobalIndex(k, i, p)];
            error = std::max(error, std::abs(fem.getExact(r) - q));
        }
    return error;
}

double Test::calculateOrder(double previousError, double error, double previousH, double h)
{
    if (previousH <= h || h <= 0 || previousError <= 1e-12 || error <= 1e-12)
        return std::numeric_limits<double>::quiet_NaN();
    return std::log(previousError / error) / std::log(previousH / h);
}

void Test::writeHeader(std::ostream& out)
{
    out << "scenario,p,m,n,a,b,h_max,eps,max_iterations,L2,max_error,order,iterations,residual,status,normalized\n";
}

double Test::saveResults(std::ostream& out, const FEM& fem, const std::string& scenario,
                         bool hasExact, double previousH, double previousError)
{
    const Mesh& mesh = fem.getMesh();
    const GaussSeidel& solver = fem.getSolver();
    const int p = fem.getBasis().getDegree();
    const double h = maxStep(mesh);
    out << std::setprecision(17) << scenario << ',' << p << ',' << mesh.getElementCount()
        << ',' << mesh.getNodeCount(p) << ',' << mesh.getLeft() << ',' << mesh.getRight()
        << ',' << h << ',' << solver.getEps() << ',' << solver.getMaxIterations() << ',';

    double error = 0;
    if (hasExact && solver.isConverged())
    {
        error = calculateL2Error(fem);
        const double order = calculateOrder(previousError, error, previousH, h);
        out << error << ',' << calculateMaxError(fem) << ',';
        if (std::isfinite(order)) out << order;
    }
    else
        out << ",,";

    out << ',' << solver.getIterations() << ',' << solver.getResidual() << ','
        << (solver.isConverged() ? "converged" : "limit") << ',' << fem.isNormalized() << '\n';
    return error;
}

bool Test::studyPolynomials(const GaussSeidel& solver, std::ostream& out)
{
    Mesh mesh;
    mesh.generate(1, 2, 4);
    bool converged = true;
    writeHeader(out);
    for (int k = 0; k < int(polynomialProblems.size()); ++k)
        for (int p : {1, 3})
        {
            FEM fem(mesh, p, makeProblem(polynomialProblems[k]), solver);
            if (!fem.run()) converged = false;
            saveResults(out, fem, "r^" + std::to_string(k), true);
        }
    return converged;
}

bool Test::study(const GaussSeidel& solver, std::ostream& out)
{
    bool converged = true;
    auto series = [&](const std::string& name, const Problem& problem, int p,
                      double b, int m, double rho)
    {
        Mesh mesh;
        mesh.generate(1, b, m, rho);
        double previousH = 0, previousError = 0;
        for (int level = 0; level < 4; ++level)
        {
            if (level > 0) mesh.refine();
            mesh.save("Output/study_mesh.txt");
            mesh.load("Output/study_mesh.txt");
            FEM fem(mesh, p, problem, solver);
            if (!fem.run()) converged = false;
            previousError = saveResults(out, fem, name, problem.hasExact(), previousH, previousError);
            previousH = maxStep(mesh);
            std::cout << name << " p=" << p << " m=" << mesh.getElementCount()
                      << " iterations=" << fem.getSolver().getIterations();
            if (fem.getSolver().isConverged()) std::cout << " L2=" << previousError;
            else std::cout << " iteration limit";
            std::cout << '\n';
        }
    };

    Problem logProblem, variable;
    logProblem.load("Input/log.txt");
    variable.load("Input/log_lambda.txt");
    for (int p : {1, 3})
    {
        series("smooth", makeProblem("one zero zero log type1 0 type1 0.6931471805599453"),
               p, 2, 2, 1);
        series("uniform", logProblem, p, 100, 8, 1);
        const double rho = std::pow(100.0, 1.0 / 8);
        series("graded", logProblem, p, 100, 8, rho);
        series("variable_lambda", variable, p, 100, 8, rho);
    }
    return converged;
}
