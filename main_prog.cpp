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
        if (argc > 3 || (argc > 1 && std::string(argv[1]).starts_with("--")))
            throw std::invalid_argument("Set the mode in the config file. Usage: main_prog [config [problem]]");

        const std::string configPath = argc > 1 ? argv[1] : "Input/config.txt";
        std::ifstream config(configPath);
        if (!config)
            throw std::runtime_error("Cannot open " + configPath);

        std::string mode;
        if (!(config >> mode) || (mode != "solve" && mode != "test" && mode != "study"))
            throw std::invalid_argument("Expected solve, test or study at the start of " + configPath);
        if (mode != "solve" && argc > 2)
            throw std::invalid_argument("A problem file is only used in solve mode");
        if (mode == "test")
        {
            Test::run();
            return 0;
        }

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
        if (mode == "study")
        {
            std::ofstream polynomials("Output/polynomials.csv");
            polynomials.exceptions(std::ios::badbit | std::ios::failbit);
            const bool polynomialsConverged = Test::studyPolynomials(solver, polynomials);
            polynomials.close();
            std::cout << "Polynomial study: Output/polynomials.csv"
                      << (polynomialsConverged ? "\n" : " (iteration limit reached)\n");

            std::ofstream results("Output/results.csv");
            results.exceptions(std::ios::badbit | std::ios::failbit);
            Test::writeHeader(results);
            const bool converged = Test::study(solver, results);
            results.close();
            return polynomialsConverged && converged ? 0 : 2;
        }

        Problem problem;
        problem.load(argc > 2 ? argv[2] : "Input/problem.txt");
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
            std::cin.get();
            return 2;
        }
        if (problem.hasExact())
            std::cout << "L2=" << error << " max_error=" << Test::calculateMaxError(fem) << '\n';
        std::cout << "Converged. See Output/solution.txt and Output/solve.csv\n";
        std::cin.get();
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << '\n';
        std::cin.get();
        return 1;
    }
}
