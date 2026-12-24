#pragma once

#include <string>
#include <vector>

class Mesh
{
public:
    void generate(double a, double b, int m, double rho = 1.0);
    void load(const std::string& path);
    void save(const std::string& path) const;
    void refine();

    int getElementCount() const;
    double getR(int k) const;
    double getH(int k) const;
    double getLeft() const { return getR(0); }
    double getRight() const { return nodes.at(getElementCount()); }
    double getNode(int k, int i, int p) const;
    int getGlobalIndex(int k, int i, int p) const;
    int getNodeCount(int p) const;
    int findElement(double r) const;
    void print() const;

private:
    // Только границы элементов. Внутренние узлы при p = 3 вычисляются по месту.
    std::vector<double> nodes;
    void checkElement(int k) const;
    void setNodes(std::vector<double> coordinates);
};
