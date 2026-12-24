#include "GaussSeidel.h"

#include <cmath>
#include <stdexcept>

GaussSeidel::GaussSeidel(double eps, int maxIterations)
    : eps(eps), maxIterations(maxIterations)
{
    if (!std::isfinite(eps) || eps <= 0 || maxIterations < 0)
        throw std::invalid_argument("Expected eps > 0 and maxIterations >= 0");
}

double GaussSeidel::norm(const std::vector<double>& v)
{
    double length = 0;
    for (double value : v)
        length = std::hypot(length, value);
    if (!std::isfinite(length))
        throw std::runtime_error("Non-finite vector norm");
    return length;
}

double GaussSeidel::calculateResidual(const ProfileMatrix& A, const std::vector<double>& b,
                                      const std::vector<double>& q, std::vector<double>& work)
{
    A.multiply(q, work);
    for (int i = 0; i < A.getSize(); ++i)
        work[i] = b[i] - work[i];
    return norm(work);
}

bool GaussSeidel::solve(const ProfileMatrix& A, const std::vector<double>& b, std::vector<double>& q)
{
    iterations = 0;
    converged = false;
    const auto& di = A.getDi();
    const auto& al = A.getAl();
    const auto& au = A.getAu();
    const auto& ia = A.getIa();
    const int n = A.getSize();
    if (n == 0 || b.size() != di.size() || q.size() != di.size())
        throw std::invalid_argument("Invalid linear system dimensions");
    for (double value : di)
        if (!std::isfinite(value) || value == 0)
            throw std::runtime_error("Zero or non-finite diagonal");

    const double bNorm = norm(b);
    const double scale = bNorm > 0 ? bNorm : 1.0;
    std::vector<double> work(n);
    while (true)
    {
        // Проверка при k = 0 и после каждого полного прохода, включая последний.
        residual = calculateResidual(A, b, q, work) / scale;
        if (!std::isfinite(residual))
            throw std::runtime_error("Non-finite residual");
        converged = residual < eps;
        if (converged || iterations == maxIterations)
            return converged;

        // au хранится по столбцам. Все компоненты q пока со старой итерации.
        work = b;
        for (int i = 1; i < n; ++i)
        {
            int j = i - (ia[i + 1] - ia[i]);
            for (int t = ia[i]; t < ia[i + 1]; ++t, ++j)
                work[j] -= au[t] * q[i];
        }

        // Прямой ход по строкам (D + L) q_new = b - U q_old.
        for (int i = 0; i < n; ++i)
        {
            int j = i - (ia[i + 1] - ia[i]);
            for (int t = ia[i]; t < ia[i + 1]; ++t, ++j)
                work[i] -= al[t] * q[j];
            q[i] = work[i] / di[i];
        }
        ++iterations;
    }
}
