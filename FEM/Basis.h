#pragma once

#include "../Math/Matrix.h"
#include <array>

class Basis
{
public:
    explicit Basis(int degree);
    int getDegree() const { return degree; }
    int getSize() const { return degree + 1; }
    double phi(int i, double xi) const;
    const Matrix& getD(int s) const { return D.at(s); }
    const Matrix& getC(int s) const { return C.at(s); }

private:
    int degree;
    // Интегралы с весом xi^s от произведений производных (D) и функций (C).
    std::array<Matrix, 3> D, C;

    void initLinear();
    void initCubic();
};
