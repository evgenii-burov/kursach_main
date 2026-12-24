#include "Tests/Test.h"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char* argv[])
{
    try
    {
        const std::string mode = argc > 1 ? argv[1] : "--solve";
        if (mode == "--test" && argc == 2)
        {
            Test::run();
            return 0;
        }
        const bool study = mode == "--study";
        if ((!study && mode != "--solve") || argc > (study ? 3 : 4))
            throw std::invalid_argument("Usage: main_prog [--test | --solve [config [problem]] | --study [config]]");

        const std::string configPath = argc > 2 ? argv[2] : "Input/config.txt";
        std::ifstream config(configPath);
        int p, m = 0, maxIterations;
        double a = 0, b = 0, rho = 1, eps;
        std::string meshMode;
        if (!(config >> p >> meshMode) || (p != 1 && p != 3))
            throw std::invalid_argument("Expected degree 1 or 3 and mesh mode in " + configPath);
        if (meshMode == "generate")
        {
            if (!(config >> a >> b >> m >> rho))
                throw std::invalid_argument("Expected a b m rho in " + configPath);
        }
        else if (meshMode != "load")
            throw std::invalid_argument("Mesh mode must be load or generate");
        if (!(config >> eps >> maxIterations))
            throw std::invalid_argument("Expected eps and maxIterations in " + configPath);
        config >> std::ws;
        if (!config.eof())
            throw std::invalid_argument("Unexpected data in " + configPath);

        GaussSeidel solver(eps, maxIterations);
        std::filesystem::create_directories("Output");
        std::cout << std::setprecision(10);
        if (study)
        {
            std::ofstream results("Output/results.csv");
            results.exceptions(std::ios::badbit | std::ios::failbit);
            Test::writeHeader(results);
            const bool converged = Test::study(solver, results);
            results.close();
            return converged ? 0 : 2;
        }

        Problem problem;
        problem.load(argc > 3 ? argv[3] : "Input/problem.txt");
        Mesh mesh;
        if (meshMode == "generate")
        {
            mesh.generate(a, b, m, rho);
            mesh.save("Input/generated_mesh.txt");
            mesh.load("Input/generated_mesh.txt");
        }
        else
            mesh.load("Input/mesh.txt");

        FEM fem(mesh, p, problem, solver);
        const bool converged = fem.run();
        fem.saveSolution("Output/solution.txt");
        std::ofstream results("Output/solve.csv");
        results.exceptions(std::ios::badbit | std::ios::failbit);
        Test::writeHeader(results);
        const double error = Test::saveResults(results, fem, meshMode, problem.hasExact());
        results.close();

        problem.print();
        std::cout << "p=" << p << " m=" << mesh.getElementCount() << " n=" << mesh.getNodeCount(p)
                  << " iterations=" << fem.getSolver().getIterations()
                  << " residual=" << fem.getSolver().getResidual() << '\n';
        if (fem.isNormalized()) std::cout << "Normalization: q[0] = 0\n";
        if (!converged)
        {
            std::cerr << "Iteration limit reached. Saved the last approximation.\n";
            return 2;
        }
        if (problem.hasExact())
            std::cout << "L2=" << error << " max_error=" << Test::calculateMaxError(fem) << '\n';
        std::cout << "Converged. See Output/solution.txt and Output/solve.csv\n";
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
