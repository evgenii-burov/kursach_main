#pragma once

#include <vector>

class ProfileMatrix
{
public:
    void generatePortrait(int m, int p);
    int getSize() const { return n; }
    const std::vector<double>& getDi() const { return di; }
    const std::vector<double>& getAl() const { return al; }
    const std::vector<double>& getAu() const { return au; }
    const std::vector<int>& getIa() const { return ia; }

    int getIndex(int i, int j) const;
    double get(int i, int j) const;
    void set(int i, int j, double value);
    void add(int i, int j, double value);
    void multiply(const std::vector<double>& x, std::vector<double>& y) const;
    void clearRow(int i);
    void clearColumn(int i);
    void clear();
    void print() const;
    void printProfile() const;

private:
    int n = 0;
    std::vector<double> di, al, au;
    std::vector<int> ia;
    void clearLine(int i, bool row);
};
