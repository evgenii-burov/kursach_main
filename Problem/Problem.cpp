#include "Problem.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace
{
    BoundaryCondition readBoundary(std::istream& input)
    {
        BoundaryCondition bc;
        std::string type;
        input >> type;
        if (type == "type1")
        {
            bc.type = BoundaryType::type1;
            input >> bc.ug;
        }
        else if (type == "type2")
        {
            bc.type = BoundaryType::type2;
            input >> bc.theta;
        }
        else if (type == "type3")
        {
            bc.type = BoundaryType::type3;
            input >> bc.beta >> bc.uBeta;
        }
        else
            throw std::invalid_argument("Expected type1, type2 or type3");

        if (!input || bc.beta < 0 || !std::isfinite(bc.beta) || !std::isfinite(bc.uBeta)
            || !std::isfinite(bc.ug) || !std::isfinite(bc.theta))
            throw std::invalid_argument("Invalid boundary parameters");
        return bc;
    }
}

void Problem::load(const std::string& path)
{
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("Cannot open " + path);
    load(input);
}

void Problem::load(std::istream& input)
{
    if (!(input >> lambdaId >> gammaId >> fId >> exactId))
        throw std::invalid_argument("Expected lambda, gamma, f and exact IDs");
    // Проверяем имена до начала сборки.
    lambda(1);
    gamma(1);
    f(1);
    if (hasExact())
        exact(1);
    leftBC = readBoundary(input);
    rightBC = readBoundary(input);
    input >> std::ws;
    if (!input.eof())
        throw std::invalid_argument("Unexpected data after right boundary");
}

double Problem::lambda(double r) const
{
    if (lambdaId == "one") return 1;
    if (lambdaId == "r") return r;
    if (lambdaId == "onePlusLog") return 1 + std::log(r);
    throw std::invalid_argument("Unknown lambda: " + lambdaId);
}

double Problem::gamma(double r) const
{
    if (gammaId == "zero") return 0;
    if (gammaId == "two") return 2;
    if (gammaId == "r") return r;
    throw std::invalid_argument("Unknown gamma: " + gammaId);
}

double Problem::f(double r) const
{
    if (fId == "zero") return 0;
    if (fId == "minusTwo") return -2;
    if (fId == "minusFour") return -4;
    if (fId == "minusNineR") return -9 * r;
    if (fId == "minus16Square") return -16 * r * r;
    if (fId == "cubic") return (2 * r - 12) * r * r;
    if (fId == "minusInvSquare") return -1 / (r * r);
    throw std::invalid_argument("Unknown f: " + fId);
}

double Problem::exact(double r) const
{
    if (exactId == "one") return 1;
    if (exactId == "r") return r;
    if (exactId == "square") return r * r;
    if (exactId == "cube") return r * r * r;
    if (exactId == "fourth") return r * r * r * r;
    if (exactId == "log") return std::log(r);
    if (exactId == "zero") return 0;
    throw std::invalid_argument("Unavailable exact solution: " + exactId);
}

void Problem::print() const
{
    std::cout << "lambda = " << lambdaId << ", gamma = " << gammaId
              << ", f = " << fId << ", exact = " << exactId << '\n';
}
