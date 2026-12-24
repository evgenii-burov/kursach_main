#include "Mesh.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace
{
    constexpr int maxElements = (std::numeric_limits<int>::max() - 1) / 3;

    void checkCount(int m)
    {
        if (m <= 0 || m > maxElements)
            throw std::invalid_argument("Invalid number of elements");
    }
}

void Mesh::setNodes(std::vector<double> coordinates)
{
    double previous = 0.0;
    for (double r : coordinates)
    {
        if (!std::isfinite(r) || r <= previous)
            throw std::invalid_argument("Mesh radii must be finite, positive and strictly increasing");
        previous = r;
    }
    nodes = std::move(coordinates);
}

void Mesh::generate(double a, double b, int m, double rho)
{
    checkCount(m);
    if (!(a > 0.0 && b > a && std::isfinite(b) && rho > 0.0 && std::isfinite(rho)))
        throw std::invalid_argument("Expected 0 < a < b and rho > 0");

    std::vector<double> coordinates(m + 1);
    coordinates[0] = a;
    coordinates[m] = b;
    if (rho == 1.0)
    {
        const double h = (b - a) / m;
        for (int k = 1; k < m; ++k)
            coordinates[k] = a + k * h;
    }
    else
    {
        // Сумма первых k шагов пропорциональна (rho^k - 1)/(rho^m - 1).
        // При rho > 1 делим обе части дроби на rho^m, чтобы избежать переполнения.
        const double t = std::log(rho);
        const double denominator = std::expm1(-m * std::abs(t));
        for (int k = 1; k < m; ++k)
        {
            const double fraction = rho > 1.0
                ? std::exp((k - m) * t) * std::expm1(-k * t) / denominator
                : std::expm1(k * t) / denominator;
            coordinates[k] = a + (b - a) * fraction;
        }
    }
    setNodes(std::move(coordinates));
}

void Mesh::load(const std::string& path)
{
    std::ifstream input(path);
    int m;
    if (!(input >> m) || !std::isspace(input.peek()))
        throw std::runtime_error("Cannot read element count from " + path);
    checkCount(m);

    std::vector<double> coordinates;
    for (int k = 0; k <= m; ++k)
    {
        double r;
        if (!(input >> r))
            throw std::runtime_error("Missing or invalid mesh coordinate in " + path);
        coordinates.push_back(r);
    }
    input >> std::ws;
    if (!input.eof())
        throw std::runtime_error("Extra mesh data in " + path);
    setNodes(std::move(coordinates));
}

void Mesh::save(const std::string& path) const
{
    checkCount(getElementCount());
    std::ofstream output(path);
    output << getElementCount() << '\n' << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (int k = 0; k <= getElementCount(); ++k)
        output << nodes[k] << (k == getElementCount() ? '\n' : ' ');
    output.close();
    if (!output)
        throw std::runtime_error("Cannot save mesh to " + path);
}

void Mesh::refine()
{
    const int m = getElementCount();
    checkCount(2 * m);
    std::vector<double> refined(2 * m + 1);
    for (int k = 0; k < m; ++k)
    {
        refined[2 * k] = nodes[k];
        refined[2 * k + 1] = std::midpoint(nodes[k], nodes[k + 1]);
    }
    refined.back() = nodes.back();
    setNodes(std::move(refined));
}

int Mesh::getElementCount() const
{
    return nodes.empty() ? 0 : static_cast<int>(nodes.size()) - 1;
}

void Mesh::checkElement(int k) const
{
    if (k < 0 || k >= getElementCount())
        throw std::out_of_range("Invalid element index");
}

double Mesh::getR(int k) const
{
    checkElement(k);
    return nodes[k];
}

double Mesh::getH(int k) const
{
    checkElement(k);
    return nodes[k + 1] - nodes[k];
}

int Mesh::getNodeCount(int p) const
{
    if (p != 1 && p != 3)
        throw std::invalid_argument("Basis degree must be 1 or 3");
    checkCount(getElementCount());
    return p * getElementCount() + 1;
}

int Mesh::getGlobalIndex(int k, int i, int p) const
{
    checkElement(k);
    if ((p != 1 && p != 3) || i < 0 || i > p)
        throw std::out_of_range("Invalid degree or local index");
    return p * k + i;
}

double Mesh::getNode(int k, int i, int p) const
{
    getGlobalIndex(k, i, p);
    if (i == p)
        return nodes[k + 1];
    return nodes[k] + getH(k) * (static_cast<double>(i) / p);
}

int Mesh::findElement(double r) const
{
    if (!(r >= getLeft() && r <= getRight()))
        throw std::out_of_range("Radius outside mesh");
    if (r == getRight())
        return getElementCount() - 1;
    auto next = std::upper_bound(nodes.begin(), nodes.end(), r);
    return static_cast<int>(next - nodes.begin()) - 1;
}

void Mesh::print() const
{
    for (int k = 0; k < getElementCount(); ++k)
        std::cout << "k = " << k << "  R = " << getR(k) << "  h = " << getH(k) << '\n';
}
