#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

// Натуральный кубический сплайн. Берден и Фейрс, раздел 3.5, алгоритм 3.4, стр. 149–150.
class CubicSpline
{
    double origin_ = 0., span_ = 1.;
    std::vector<double> x_, a_, b_, c_, d_;

    // Проверяет исходный интервал и вычисляет полином в нормированной точке по схеме Горнера.
    double evaluateOffset(double offset) const
    {
        if (x_.empty() || !std::isfinite(offset) || offset < 0. || offset > span_)
        {
            throw std::runtime_error("Spline epoch outside coverage");
        }
        const double u = offset / span_;
        const auto upper = std::upper_bound(x_.begin(), x_.end(), u);
        const size_t j = upper == x_.end() ? x_.size() - 2 :
                                            static_cast<size_t>(upper - x_.begin() - 1);
        const double du = u - x_[j];
        return a_[j] + du * (b_[j] + du * (c_[j] + du * d_[j]));
    }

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
        // Переводим только ось времени: u = (x - x0) / (xN - x0). Значения a_ в своих единицах.
        origin_ = x_.front();
        span_ = x_.back() - origin_;
        if (!std::isfinite(span_) || span_ <= 0.)
        {
            throw std::runtime_error("Invalid spline time span");
        }
        for (size_t i = 0; i <= n; ++i)
        {
            x_[i] = (x_[i] - origin_) / span_;
            if (i > 0 && x_[i] <= x_[i - 1])
            {
                throw std::runtime_error("Spline nodes coincide after scaling");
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

    // Принимает время в исходных единицах, например в днях MJD или секундах от начала дуги.
    double operator()(double t) const
    {
        return evaluateOffset(t - origin_);
    }

    // Производная по исходному времени: du/dt = 1/span.
    double derivative(double t) const
    {
        const double offset = t - origin_;
        if (x_.empty() || !std::isfinite(offset) || offset < 0. || offset > span_)
        {
            throw std::runtime_error("Spline epoch outside coverage");
        }
        const double u = offset / span_;
        const auto upper = std::upper_bound(x_.begin(), x_.end(), u);
        const size_t j = upper == x_.end() ? x_.size() - 2 :
                                            static_cast<size_t>(upper - x_.begin() - 1);
        const double du = u - x_[j];
        return (b_[j] + du * (2 * c_[j] + 3 * du * d_[j])) / span_;
    }

    // Вычитает начало шкалы до прибавления дробной части двухчастной даты.
    double atSplit(double major, double minor) const
    {
        return evaluateOffset((major - origin_) + minor);
    }
};
