#pragma once
#include "trajectory.hpp"

using StateMatrix = std::array<State, 6>;
using PositionMatrix = std::array<State, 3>;
using ExtendedState = std::array<double, 42>;

// Начальное состояние расширенной системы: X(t0), Phi(t0) = I.
inline ExtendedState initialExtendedState(const State& initial)
{
    ExtendedState result{};
    std::copy(initial.begin(), initial.end(), result.begin());
    for (int i = 0; i < 6; ++i)
    {
        result[6 + 6 * i + i] = 1.;
    }
    return result;
}

class VariationalDynamics
{
    const Dynamics& dynamics_;

public:
    explicit VariationalDynamics(const Dynamics& dynamics) : dynamics_(dynamics) {}

    // Якобиан A = df/dX при фиксированной эпохе; производные ускорения — центральные разности.
    StateMatrix jacobian(double t, const State& x) const
    {
        StateMatrix a{};
        for (int i = 0; i < 3; ++i)
        {
            a[i][i + 3] = 1.;
        }
        for (int j = 0; j < 6; ++j)
        {
            const double h = j < 3 ? 0.01 : 0.00001; // км или км/с
            State plus = x, minus = x;
            plus[j] += h;
            minus[j] -= h;
            const Vec ap = j < 3 ? dynamics_.acceleration(t, plus) :
                                    dynamics_.velocityDependentAcceleration(t, plus);
            const Vec am = j < 3 ? dynamics_.acceleration(t, minus) :
                                    dynamics_.velocityDependentAcceleration(t, minus);
            for (int i = 0; i < 3; ++i)
            {
                a[i + 3][j] = (ap[i] - am[i]) / (2 * h);
            }
        }
        return a;
    }

    // Совместная правая часть: X' = f(t,X), Phi' = A(t,X)*Phi.
    ExtendedState operator()(double t, const ExtendedState& y) const
    {
        State x{};
        std::copy_n(y.begin(), 6, x.begin());
        const State dx = dynamics_(t, x);
        const StateMatrix a = jacobian(t, x);
        ExtendedState dy{};
        std::copy(dx.begin(), dx.end(), dy.begin());
        for (int i = 0; i < 6; ++i)
        {
            for (int j = 0; j < 6; ++j)
            {
                for (int k = 0; k < 6; ++k)
                {
                    dy[6 + 6 * i + j] += a[i][k] * y[6 + 6 * k + j];
                }
            }
        }
        return dy;
    }
};

class VariationalTrajectory
{
    double begin_, end_;
    std::array<CubicSpline, 3> coordinates_;
    std::array<CubicSpline, 18> partials_;

    // Переход к относительному времени без потери младшей части эпохи.
    double offset(const Epoch& et) const
    {
        const double t = (et.high - begin_) + et.low;
        if (t < 0 || t > end_ - begin_)
        {
            throw std::runtime_error("Variational trajectory query outside interval");
        }
        return t;
    }

public:
    // Интегрирует 6 компонент состояния и 36 элементов матрицы одним методом RK8.
    VariationalTrajectory(const Dynamics& dynamics, double begin, double end,
                          const State& initial, double step)
        : begin_(begin), end_(end)
    {
        if (!std::isfinite(step) || step <= 0 || end <= begin || begin + step <= begin)
        {
            throw std::runtime_error("Invalid variational trajectory interval");
        }
        const VariationalDynamics rhs(dynamics);
        const ExtendedState initialState = initialExtendedState(initial);
        const int padding = 32;
        std::vector<double> times;
        std::array<std::vector<double>, 21> values;
        const auto append = [&](double t, const ExtendedState& y)
        {
            times.push_back(t - begin);
            for (int i = 0; i < 3; ++i)
            {
                values[i].push_back(y[i]);
            }
            for (int i = 0; i < 18; ++i)
            {
                values[i + 3].push_back(y[i + 6]);
            }
        };
        // Запас узлов для естественных краевых условий сплайна.
        Integrator<VariationalDynamics, ExtendedState> backward(rhs, begin, initialState, step);
        std::array<ExtendedState, padding> before{};
        for (int i = 1; i <= padding; ++i)
        {
            before[i - 1] = backward.to(begin - i * step);
        }
        for (int i = padding; i > 0; --i)
        {
            append(begin - i * step, before[i - 1]);
        }
        Integrator<VariationalDynamics, ExtendedState> forward(rhs, begin, initialState, step);
        append(begin, initialState);
        for (double t = begin + step; t <= end + padding * step; t += step)
        {
            append(t, forward.to(t));
        }
        for (int i = 0; i < 3; ++i)
        {
            coordinates_[i] = CubicSpline(times, values[i]);
        }
        for (int i = 0; i < 18; ++i)
        {
            partials_[i] = CubicSpline(times, values[i + 3]);
        }
    }

    // Барицентрическое положение аппарата.
    Vec operator()(const Epoch& et) const
    {
        const double t = offset(et);
        return pos(ephemeris(199, et, 0)) +
               Vec{coordinates_[0](t), coordinates_[1](t), coordinates_[2](t)};
    }

    // Барицентрическая скорость: производные сплайнов и скорость Меркурия.
    Vec velocity(const Epoch& et) const
    {
        const double t = offset(et);
        return vel(ephemeris(199, et, 0)) +
               Vec{coordinates_[0].derivative(t), coordinates_[1].derivative(t),
                   coordinates_[2].derivative(t)};
    }

    // Первые три строки Phi(t): изохронные производные положения по X(t0).
    PositionMatrix positionPartials(const Epoch& et) const
    {
        const double t = offset(et);
        PositionMatrix result{};
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 6; ++j)
            {
                result[i][j] = partials_[6 * i + j](t);
            }
        }
        return result;
    }
};
