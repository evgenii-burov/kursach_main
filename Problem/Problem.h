#pragma once

#include "BoundaryCondition.h"
#include <string>
#include <iosfwd>

class Problem
{
public:
    void load(const std::string& path);
    void load(std::istream& input);
    double lambda(double r) const;
    double gamma(double r) const;
    double f(double r) const;
    double exact(double r) const;
    bool hasExact() const { return exactId != "none"; }
    const BoundaryCondition& getLeftBC() const { return leftBC; }
    const BoundaryCondition& getRightBC() const { return rightBC; }
    void print() const;

private:
    std::string lambdaId, gammaId, fId, exactId;
    BoundaryCondition leftBC, rightBC;
};
