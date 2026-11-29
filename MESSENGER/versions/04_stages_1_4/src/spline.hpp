#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

// Натуральный кубический сплайн. Берден и Фейрс, раздел 3.5, алгоритм 3.4, стр. 149–150.
class CubicSpline
{
    std::vector<double> x_, a_, b_, c_, d_;

public:
    // Создаёт пустой сплайн, в который позже можно записать результат построения по узлам.
    CubicSpline() = default;

    // По алгоритму 3.4 находит коэффициенты кубических полиномов с нулевыми S'' на краях.
    CubicSpline(std::vector<double> x, std::vector<double> y)
        : x_(std::move(x)), a_(std::move(y)), b_(x_.size()), c_(x_.size()), d_(x_.size())
    {
        if (x_.size() < 3 || x_.size() != a_.size())
        {
            throw std::runtime_error("Invalid spline data");
        }
        const size_t n = x_.size() - 1;
        for (size_t i = 0; i <= n; ++i)
        {
            if (!std::isfinite(x_[i]) || !std::isfinite(a_[i]) ||
                (i > 0 && !(x_[i] > x_[i - 1])))
            {
                throw std::runtime_error("Invalid spline nodes");
            }
        }
        // Шаги 1–2. Длины интервалов и правая часть трёхдиагональной системы.
        std::vector<double> h(n), alpha(n + 1), ell(n + 1), mu(n + 1), z(n + 1);
        for (size_t i = 0; i < n; ++i)
        {
            h[i] = x_[i + 1] - x_[i];
        }
        for (size_t i = 1; i < n; ++i)
        {
            alpha[i] = 3 * (a_[i + 1] - a_[i]) / h[i] -
                       3 * (a_[i] - a_[i - 1]) / h[i - 1];
        }
        // Шаги 3–4. Левое краевое условие и прямой ход прогонки.
        ell[0] = 1.;
        for (size_t i = 1; i < n; ++i)
        {
            ell[i] = 2 * (x_[i + 1] - x_[i - 1]) - h[i - 1] * mu[i - 1];
            mu[i] = h[i] / ell[i];
            z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / ell[i];
        }
        // Шаги 5–6. Правое краевое условие и обратный ход прогонки.
        c_[n] = 0.;
        for (size_t j = n; j-- > 0;)
        {
            c_[j] = z[j] - mu[j] * c_[j + 1];
            b_[j] = (a_[j + 1] - a_[j]) / h[j] -
                    h[j] * (c_[j + 1] + 2 * c_[j]) / 3;
            d_[j] = (c_[j + 1] - c_[j]) / (3 * h[j]);
        }
    }

    // Выбирает интервал и вычисляет его кубический полином по схеме Горнера.
    double operator()(double t) const
    {
        if (x_.empty() || !std::isfinite(t) || t < x_.front() || t > x_.back())
        {
            throw std::runtime_error("Spline epoch outside coverage");
        }
        const auto upper = std::upper_bound(x_.begin(), x_.end(), t);
        const size_t j = upper == x_.end() ? x_.size() - 2 :
                                            static_cast<size_t>(upper - x_.begin() - 1);
        const double dx = t - x_[j];
        return a_[j] + dx * (b_[j] + dx * (c_[j] + dx * d_[j]));
    }
};
