#pragma once

#include <initializer_list>
#include <vector>

class Matrix
{
public:
    Matrix() = default;
    Matrix(int rows, int cols);
    Matrix(std::initializer_list<std::initializer_list<double>> values);

    int getRows() const { return rows; }
    int getCols() const { return cols; }
    double& operator()(int i, int j);
    double operator()(int i, int j) const;

    Matrix& operator+=(const Matrix& other);
    Matrix operator+(const Matrix& other) const;
    Matrix operator-(const Matrix& other) const;
    Matrix operator*(double factor) const;
    Matrix operator/(double divisor) const;
    friend Matrix operator*(double factor, const Matrix& matrix) { return matrix * factor; }
    std::vector<double> operator*(const std::vector<double>& x) const;

    void clear();
    void print() const;

private:
    int rows = 0, cols = 0;
    std::vector<double> data;

    std::size_t index(int i, int j) const;
    void checkSize(const Matrix& other) const;
};
