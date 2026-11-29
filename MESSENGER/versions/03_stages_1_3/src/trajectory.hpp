#pragma once
#include "spice.hpp"
#include "integrator.hpp"
#include "spline.hpp"
#include <vector>
#include <limits>

// Численная орбита первого этапа; между узлами — натуральный кубический сплайн.
// Берден и Фейрс, раздел 3.5, алгоритм 3.4, стр. 149–150.
class NumericTrajectory
{
    double begin_, end_, historySeconds_;
    std::array<CubicSpline, 3> coordinates_;

public:
    // Интегрирует орбиту в обе стороны от начального состояния и строит три сплайна.
    NumericTrajectory(const Dynamics& dynamics, double begin, double end, State initial,
                      double step = 60, double historySeconds = 0)
        : begin_(begin), end_(end), historySeconds_(historySeconds)
    {
        if (!std::isfinite(begin) || !std::isfinite(end) || end <= begin ||
            !std::isfinite(step) || step <= 0 || begin + step <= begin ||
            !std::isfinite(historySeconds) || historySeconds < 0)
        {
            throw std::runtime_error("Invalid trajectory interval or step");
        }
        const int paddingSteps = 32;
        const double leftSteps = std::ceil(historySeconds / step) + paddingSteps;
        if (leftSteps >= static_cast<double>(std::numeric_limits<size_t>::max()))
        {
            throw std::runtime_error("Trajectory history requires too many nodes");
        }
        const auto historyNodes = static_cast<size_t>(leftSteps);
        std::vector<double> times;
        std::array<std::vector<double>, 3> positions;
        // Добавляет в таблицу время и координаты очередного узла.
        const auto append = [&](double t, const State& state)
        {
            times.push_back(t - begin);
            for (int j = 0; j < 3; ++j)
            {
                positions[j].push_back(state[j]);
            }
        };

        // Дополнительные узлы уносят искусственные условия S''=0 за рабочий интервал.
        // Предысторию сигнала строим тем же RK8 назад от исходного состояния.
        Integrator<Dynamics> backward(dynamics, begin, initial, step);
        std::vector<State> before;
        for (size_t i = 1; i <= historyNodes; ++i)
        {
            before.push_back(backward.to(begin - i * step));
        }
        for (size_t i = historyNodes; i > 0; --i)
        {
            append(begin - i * step, before[i - 1]);
        }
        // Основное интегрирование стартует с точного переданного начального состояния.
        Integrator<Dynamics> forward(dynamics, begin, initial, step);
        append(begin, initial);
        for (double t = begin + step; t <= end + paddingSteps * step; t += step)
        {
            append(t, forward.to(t));
        }
        for (int j = 0; j < 3; ++j)
        {
            coordinates_[j] = CubicSpline(times, positions[j]);
        }
    }

    // Возвращает положение КА от Меркурия по сплайну численной орбиты.
    Vec mercuryRelative(const Epoch& et) const
    {
        const double t = (et.high - begin_) + et.low;
        if (t < -historySeconds_ || t > end_ - begin_)
        {
            throw std::runtime_error("Trajectory query outside integrated interval");
        }
        return {coordinates_[0](t), coordinates_[1](t), coordinates_[2](t)};
    }

    // Добавляет положение Меркурия от барицентра к рассчитанному положению КА.
    Vec operator()(const Epoch& et) const
    {
        return pos(ephemeris(199, et, 0)) + mercuryRelative(et);
    }
};
