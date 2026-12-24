#include "Basis.h"

#include <stdexcept>

Basis::Basis(int degree) : degree(degree)
{
    if (degree == 1)
        initLinear();
    else if (degree == 3)
        initCubic();
    else
        throw std::invalid_argument("Basis degree must be 1 or 3");
}

double Basis::phi(int i, double xi) const
{
    if (i < 0 || i > degree)
        throw std::out_of_range("Invalid local basis index");
    if (degree == 1)
        return i == 0 ? 1.0 - xi : xi;

    const double x1 = xi - 1.0 / 3.0;
    const double x2 = xi - 2.0 / 3.0;
    const double x3 = xi - 1.0;
    switch (i)
    {
    case 0: return -4.5 * x1 * x2 * x3;
    case 1: return 13.5 * xi * x2 * x3;
    case 2: return -13.5 * xi * x1 * x3;
    default: return 4.5 * xi * x1 * x2;
    }
}

void Basis::initLinear()
{
    D[0] = Matrix{{1, -1}, {-1, 1}};
    D[1] = D[0] / 2.0;
    D[2] = D[0] / 3.0;

    C[0] = Matrix{{2, 1}, {1, 2}} / 6.0;
    C[1] = Matrix{{1, 1}, {1, 3}} / 12.0;
    C[2] = Matrix{{2, 3}, {3, 12}} / 60.0;
}

void Basis::initCubic()
{
    D[0] = Matrix{
        { 148, -189,   54,  -13},
        {-189,  432, -297,   54},
        {  54, -297,  432, -189},
        { -13,   54, -189,  148}
    } / 40.0;

    D[1] = Matrix{
        { 34,  -51,   30,  -13},
        {-51,  270, -297,   78},
        { 30, -297,  594, -327},
        {-13,   78, -327,  262}
    } / 80.0;

    D[2] = Matrix{
        { 100,  -279,   342,  -163},
        {-279,  1782, -2349,   846},
        { 342, -2349,  5184, -3177},
        {-163,   846, -3177,  2494}
    } / 840.0;

    C[0] = Matrix{
        {128,  99, -36,  19},
        { 99, 648, -81, -36},
        {-36, -81, 648,  99},
        { 19, -36,  99, 128}
    } / 1680.0;

    C[1] = Matrix{
        {19,   9,   9,  19},
        { 9, 405, -81, -81},
        { 9, -81, 891, 189},
        {19, -81, 189, 237}
    } / 3360.0;

    C[2] = Matrix{
        { 4,  -9,  18,  15},
        {-9, 162, -81, -72},
        {18, -81, 648, 171},
        {15, -72, 171, 222}
    } / 3360.0;
}
