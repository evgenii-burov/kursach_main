#include "ProfileMatrix.h"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

void ProfileMatrix::generatePortrait(int m, int p)
{
    if (m <= 0 || (p != 1 && p != 3)
        || m > (std::numeric_limits<int>::max() - 2) / (p * (p + 1) / 2))
        throw std::invalid_argument("Invalid profile dimensions");

    n = m * p + 1;
    ia.assign(n + 1, 0);
    for (int i = 1; i < n; ++i)
    {
        // Общий узел двух элементов связан и с узлами левого элемента.
        const int first = p * ((i - 1) / p);
        ia[i + 1] = ia[i] + (i - first);
    }
    di.assign(n, 0.0);
    al.assign(ia[n], 0.0);
    au.assign(ia[n], 0.0);
}

int ProfileMatrix::getIndex(int i, int j) const
{
    if (i < 0 || j < 0 || i >= n || j >= n)
        throw std::out_of_range("Global index outside matrix");
    if (i == j)
        return i;
    const int u = std::max(i, j);
    const int v = std::min(i, j);
    const int t = ia[u + 1] - (u - v);
    return t < ia[u] ? -1 : t;
}

double ProfileMatrix::get(int i, int j) const
{
    const int t = getIndex(i, j);
    if (t < 0) return 0.0;
    if (i == j) return di[i];
    return i > j ? al[t] : au[t];
}

void ProfileMatrix::set(int i, int j, double value)
{
    const int t = getIndex(i, j);
    if (t < 0)
    {
        if (value != 0.0)
            throw std::out_of_range("Nonzero entry outside matrix profile");
        return;
    }
    if (i == j) di[i] = value;
    else if (i > j) al[t] = value;
    else au[t] = value;
}

void ProfileMatrix::add(int i, int j, double value)
{
    set(i, j, get(i, j) + value);
}

void ProfileMatrix::multiply(const std::vector<double>& x, std::vector<double>& y) const
{
    if (x.size() != di.size() || &x == &y)
        throw std::invalid_argument("Invalid matrix-vector product arguments");
    y.resize(n);
    for (int i = 0; i < n; ++i)
        y[i] = di[i] * x[i];

    for (int i = 1; i < n; ++i)
    {
        int j = i - (ia[i + 1] - ia[i]);
        for (int t = ia[i]; t < ia[i + 1]; ++t, ++j)
        {
            y[i] += al[t] * x[j];
            y[j] += au[t] * x[i];
        }
    }
}

void ProfileMatrix::clearLine(int i, bool row)
{
    getIndex(i, i);
    auto& lower = row ? al : au;
    auto& upper = row ? au : al;
    for (int t = ia[i]; t < ia[i + 1]; ++t)
        lower[t] = 0;
    for (int u = i + 1; u < n; ++u)
    {
        const int t = getIndex(u, i);
        if (t < 0) break; // У следующих строк начало профиля не сдвигается влево.
        upper[t] = 0;
    }
}

void ProfileMatrix::clearRow(int i)
{
    clearLine(i, true);
}

void ProfileMatrix::clearColumn(int i)
{
    clearLine(i, false);
}

void ProfileMatrix::clear()
{
    std::fill(di.begin(), di.end(), 0.0);
    std::fill(al.begin(), al.end(), 0.0);
    std::fill(au.begin(), au.end(), 0.0);
}

void ProfileMatrix::print() const
{
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
            std::cout << std::setw(14) << get(i, j) << ' ';
        std::cout << '\n';
    }
}

void ProfileMatrix::printProfile() const
{
    auto show = [](const char* name, const auto& values)
    {
        std::cout << name;
        for (auto v : values)
            std::cout << ' ' << v;
        std::cout << '\n';
    };
    show("ia", ia);
    show("di", di);
    show("al", al);
    show("au", au);
}
