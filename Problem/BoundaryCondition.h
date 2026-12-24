#pragma once

enum class BoundaryType { type1, type2, type3 };

struct BoundaryCondition
{
    BoundaryType type = BoundaryType::type1;
    double ug = 0;
    double theta = 0;
    double beta = 0;
    double uBeta = 0;
};
