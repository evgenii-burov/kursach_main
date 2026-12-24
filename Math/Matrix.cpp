#include "Matrix.h"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <stdexcept>

Matrix::Matrix(int rows, int cols) : rows(rows), cols(cols)
{
    if (rows <= 0 || cols <= 0 || data.max_size() / rows < static_cast<std::size_t>(cols))
        throw std::invalid_argument("Invalid matrix dimensions");
    data.resize(static_cast<std::size_t>(rows) * cols);
}

Matrix::Matrix(std::initializer_list<std::initializer_list<double>> values)
    : Matrix(static_cast<int>(values.size()),
             values.size() ? static_cast<int>(values.begin()->size()) : 0)
{
    auto dest = data.begin();
    for (const auto& row : values)
    {
        if (row.size() != static_cast<std::size_t>(cols))
            throw std::invalid_argument("Matrix rows have different lengths");
        dest = std::copy(row.begin(), row.end(), dest);
    }
}

std::size_t Matrix::index(int i, int j) const
{
    if (i < 0 || i >= rows || j < 0 || j >= cols)
        throw std::out_of_range("Matrix index out of range");
    return static_cast<std::size_t>(i) * cols + j;
}

double& Matrix::operator()(int i, int j)
{
    return data[index(i, j)];
}

double Matrix::operator()(int i, int j) const
{
    return data[index(i, j)];
}

void Matrix::checkSize(const Matrix& other) const
{
    if (rows != other.rows || cols != other.cols)
        throw std::invalid_argument("Matrix dimensions do not match");
}

Matrix& Matrix::operator+=(const Matrix& other)
{
    checkSize(other);
    for (std::size_t i = 0; i < data.size(); ++i)
        data[i] += other.data[i];
    return *this;
}

Matrix Matrix::operator+(const Matrix& other) const
{
    Matrix result = *this;
    result += other;
    return result;
}

Matrix Matrix::operator-(const Matrix& other) const
{
    checkSize(other);
    Matrix result = *this;
    for (std::size_t i = 0; i < data.size(); ++i)
        result.data[i] -= other.data[i];
    return result;
}

Matrix Matrix::operator*(double factor) const
{
    Matrix result = *this;
    for (double& value : result.data)
        value *= factor;
    return result;
}

Matrix Matrix::operator/(double divisor) const
{
    if (divisor == 0.0)
        throw std::invalid_argument("Division by zero");
    Matrix result = *this;
    for (double& value : result.data)
        value /= divisor;
    return result;
}

std::vector<double> Matrix::operator*(const std::vector<double>& x) const
{
    if (x.size() != static_cast<std::size_t>(cols))
        throw std::invalid_argument("Incompatible matrix and vector dimensions");
    std::vector<double> result(rows);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            result[i] += (*this)(i, j) * x[j];
    return result;
}

void Matrix::clear()
{
    std::fill(data.begin(), data.end(), 0.0);
}

void Matrix::print() const
{
    for (int i = 0; i < rows; ++i)
    {
        for (int j = 0; j < cols; ++j)
            std::cout << std::setw(14) << (*this)(i, j) << ' ';
        std::cout << '\n';
    }
}
