#pragma once
#include "doppler.hpp"
#include "variational.hpp"

// Решение системы из шести нормальных уравнений методом Гаусса–Жордана с выбором ведущего элемента.
inline State solveNormal(StateMatrix matrix, State rhs)
{
    double scale = 0;
    for (int i = 0; i < 6; ++i)
    {
        scale = std::max(scale, std::abs(matrix[i][i]));
    }
    for (int col = 0; col < 6; ++col)
    {
        int pivot = col;
        for (int row = col + 1; row < 6; ++row)
        {
            if (std::abs(matrix[row][col]) > std::abs(matrix[pivot][col]))
            {
                pivot = row;
            }
        }
        if (scale == 0 || std::abs(matrix[pivot][col]) < 1e-14 * scale)
        {
            throw std::runtime_error("Singular least-squares system");
        }
        std::swap(matrix[pivot], matrix[col]);
        std::swap(rhs[pivot], rhs[col]);
        double d = matrix[col][col];
        for (int j = col; j < 6; ++j)
        {
            matrix[col][j] /= d;
        }
        rhs[col] /= d;
        for (int row = 0; row < 6; ++row)
        {
            if (row != col)
            {
                d = matrix[row][col];
                for (int j = col; j < 6; ++j)
                {
                    matrix[row][j] -= d * matrix[col][j];
                }
                rhs[row] -= d * rhs[col];
            }
        }
    }
    return rhs;
}

// Среднеквадратическая невязка, Гц.
inline double rms(const std::vector<double>& values)
{
    if (values.empty())
    {
        throw std::runtime_error("Empty residual vector");
    }
    double sum = 0;
    for (double x : values)
    {
        sum += x * x;
    }
    return std::sqrt(sum / values.size());
}

// Скорость станции в барицентрической системе; вращение Земли учитывается численно.
inline Vec stationVelocity(const Stations& stations, int id, const Epoch& t)
{
    return vel(ephemeris(399, t, 0)) +
           (stations.geocentric(id, t.shifted(.5)) - stations.geocentric(id, t.shifted(-.5)));
}

// Производная двустороннего светового времени по начальному состоянию: (12-12), (12-17), (12-23).
inline State roundtripPartials(const LightPath& path, const Observation& o,
                               const Stations& stations, const VariationalTrajectory& trajectory)
{
    const Epoch t1 = path.transmitTime(), t2 = path.bounceTime(), t3 = path.receive;
    const Vec r1 = stations.barycentric(o.tx, t1), r2 = trajectory(t2),
              r3 = stations.barycentric(o.rx, t3);
    const Vec v1 = stationVelocity(stations, o.tx, t1), v2 = trajectory.velocity(t2);
    const Vec up = (1. / norm(r2 - r1)) * (r2 - r1);
    const Vec down = (1. / norm(r3 - r2)) * (r3 - r2);
    const PositionMatrix phi = trajectory.positionPartials(t2);
    State result{};
    for (int j = 0; j < 6; ++j)
    {
        const Vec dr{phi[0][j], phi[1][j], phi[2][j]};
        // Частные производные задержки Шапиро в этих формулах опущены.
        const double dt2 = dot(down, dr) / (LIGHT_SPEED - dot(down, v2));
        const double dt1 = (dt2 * (LIGHT_SPEED - dot(up, v2)) - dot(up, dr)) /
                           (LIGHT_SPEED - dot(up, v1));
        result[j] = -dt1;
    }
    return result;
}

// Производная модельной частоты: частоты на краях окна передачи и производные светового времени (13-59).
inline State dopplerPartials(const Observation& o, const DopplerGeometry& geometry,
                             const Ramps& ramps, const Stations& stations,
                             const VariationalTrajectory& trajectory)
{
    const State start = roundtripPartials(geometry.start, o, stations, trajectory);
    const State end = roundtripPartials(geometry.end, o, stations, trajectory);
    const double fs = ramps.frequency(o.tx, geometry.transmitStart);
    const double fe = ramps.frequency(o.tx, geometry.transmitStart + geometry.transmitDuration);
    State result{};
    for (int j = 0; j < 6; ++j)
    {
        result[j] = (880. / 749.) * (fe * end[j] - fs * start[j]) / o.count;
    }
    return result;
}

struct FitEvaluation
{
    std::vector<double> computed, residual;
    StateMatrix normal{};
    State rhs{};
};

// Моделирует орбиту, Доплер и матрицу нормальных уравнений для одной итерации.
inline FitEvaluation evaluateFit(const std::vector<Observation>& obs, const Dynamics& dynamics,
                                 const Stations& stations, const Ramps& ramps, double begin,
                                 double end, const State& x, const State& scales, double step)
{
    const VariationalTrajectory trajectory(dynamics, begin, end, x, step);
    const LightTime light(stations, [&](Epoch t) { return trajectory(t); });
    FitEvaluation result;
    result.computed.reserve(obs.size());
    result.residual.reserve(obs.size());
    for (const auto& o : obs)
    {
        DopplerGeometry geometry{};
        const auto doppler = computeDoppler(o, ramps, light, stations, &geometry);
        State row = dopplerPartials(o, geometry, ramps, stations, trajectory);
        // Масштабирование столбцов: километры и м/с; веса наблюдений не меняются.
        for (int j = 0; j < 6; ++j)
        {
            row[j] *= scales[j];
        }
        for (int j = 0; j < 6; ++j)
        {
            result.rhs[j] += row[j] * doppler.residual;
            for (int k = 0; k < 6; ++k)
            {
                result.normal[j][k] += row[j] * row[k];
            }
        }
        result.computed.push_back(doppler.computed);
        result.residual.push_back(doppler.residual);
    }
    return result;
}

// Уточняет шесть компонент начального состояния невзвешенным методом Гаусса–Ньютона.
inline void runFit(const std::string& data, const std::string& out, int points, int iterations,
                   double fitHours, double countScale = .001, double integrationStep = 60)
{
    if (iterations < 1 || iterations > 10 || points < 0)
    {
        throw std::runtime_error("Invalid least-squares options");
    }
    auto all = readObservations(data + "/obs_4.txt", countScale);
    const double begin = taiOffsetToET(all.front().tai - all.front().count) - 3600;
    const double endLimit = fitHours > 0 ? all.front().tai + fitHours * 3600 : all.back().tai;
    std::filesystem::create_directories(out);
    std::ofstream excluded(out + "/excluded.csv");
    excluded << "tai_offset_s,station,observed_hz,reason\n" << std::setprecision(16);
    for (const auto& o : all)
    {
        if (!o.eligible)
        {
            excluded << o.tai << ',' << o.rx << ',' << o.observed << ",extreme_observation\n";
        }
    }
    all.erase(std::remove_if(all.begin(), all.end(), [&](const auto& o)
    {
        return !o.eligible || o.tai > endLimit;
    }), all.end());
    if (all.size() < 12)
    {
        throw std::runtime_error("At least 12 fit observations required");
    }
    const size_t stride = points == 0 ? 1 :
        std::max(size_t(1), (all.size() + static_cast<size_t>(points) - 1) / points);
    std::vector<Observation> obs;
    for (size_t i = 0; i < all.size(); i += stride)
    {
        obs.push_back(all[i]);
    }
    if (obs.size() < 12)
    {
        throw std::runtime_error("At least 12 fit observations required");
    }
    const double end = taiOffsetToET(all.back().tai + all.back().count) + 120;
    const Stations stations(data);
    const Ramps ramps(data + "/ramps_4.txt");
    Gravity gravity(160);
    gravity.load(data + "/HgM009.sha");
    Dynamics dynamics(gravity);
    const State reference = ephemeris(-236, begin);
    State x = reference;
    const State scales{1, 1, 1, .001, .001, .001};

    std::ofstream history(out + "/iterations.csv");
    history << "iteration,rms_hz,dx_m,dy_m,dz_m,dvx_m_s,dvy_m_s,dvz_m_s,"
               "total_dx_m,total_dy_m,total_dz_m,total_dvx_m_s,total_dvy_m_s,total_dvz_m_s\n"
            << std::setprecision(16);
    std::ofstream residualHistory(out + "/residuals_by_iteration.csv");
    residualHistory << "iteration,tai_offset_s,station,observed_hz,computed_hz,residual_hz\n"
                    << std::setprecision(16);

    // Записывает невязки и компоненты поправки после каждой итерации.
    const auto record = [&](int iteration, const State& correction, const FitEvaluation& value)
    {
        history << iteration << ',' << rms(value.residual);
        for (double d : correction) history << ',' << d * 1000;
        for (int j = 0; j < 6; ++j) history << ',' << (x[j] - reference[j]) * 1000;
        history << '\n';
        history.flush();
        for (size_t i = 0; i < obs.size(); ++i)
        {
            residualHistory << iteration << ',' << obs[i].tai << ',' << obs[i].rx << ','
                << obs[i].observed << ',' << value.computed[i] << ',' << value.residual[i] << '\n';
        }
        residualHistory.flush();
    };

    std::cout << "Fitting " << obs.size() << " observations; evaluating initial orbit..." << std::endl;
    auto value = evaluateFit(obs, dynamics, stations, ramps, begin, end, x, scales, integrationStep);
    const auto initial = value;
    const double initialRms = rms(value.residual);
    record(0, {}, value);
    double error = initialRms;
    std::cout << "Initial RMS: " << error << " Hz" << std::endl;
    int performed = 0;
    bool converged = false;
    for (int iteration = 1; iteration <= iterations; ++iteration)
    {
        // (J^T J) delta = J^T (observed - computed), без весов и регуляризации.
        const State step = solveNormal(value.normal, value.rhs);
        State correction{};
        double stepNorm = 0;
        for (int j = 0; j < 6; ++j)
        {
            correction[j] = step[j] * scales[j];
            x[j] += correction[j];
            stepNorm = std::max(stepNorm, std::abs(step[j]));
        }
        std::cout << "Iteration " << iteration << ": integrating updated orbit..." << std::endl;
        auto next = evaluateFit(obs, dynamics, stations, ramps, begin, end, x, scales, integrationStep);
        const double nextRms = rms(next.residual);
        const double change = std::abs(nextRms - error);
        record(iteration, correction, next);
        value = std::move(next);
        error = nextRms;
        performed = iteration;
        std::cout << "Iteration " << iteration << ": RMS " << error << " Hz" << std::endl;
        if (stepNorm < 1e-5 || change < 1e-5)
        {
            converged = true;
            break;
        }
    }

    std::ofstream table(out + "/fit.csv");
    table << "tai_offset_s,station,observed_hz,initial_computed_hz,initial_residual_hz,"
             "computed_hz,residual_hz\n" << std::setprecision(16);
    for (size_t i = 0; i < obs.size(); ++i)
    {
        table << obs[i].tai << ',' << obs[i].rx << ',' << obs[i].observed << ','
              << initial.computed[i] << ',' << initial.residual[i] << ','
              << value.computed[i] << ',' << value.residual[i] << '\n';
    }
    std::ofstream summary(out + "/summary.json");
    summary << std::setprecision(16)
            << "{\n  \"method\": \"Gauss-Newton, unweighted least squares\",\n"
            << "  \"regularization\": false,\n  \"epoch_et\": " << begin
            << ",\n  \"observation_count\": " << obs.size()
            << ",\n  \"stride\": " << stride
            << ",\n  \"fit_hours_option\": " << fitHours
            << ",\n  \"count_scale_seconds\": " << countScale
            << ",\n  \"integration_step_s\": " << integrationStep
            << ",\n  \"trajectory_interpolation\": \"natural cubic spline\",\n"
            << "  \"initial_rms_hz\": " << initialRms
            << ",\n  \"final_rms_hz\": " << error
            << ",\n  \"iterations\": " << performed
            << ",\n  \"converged\": " << (converged ? "true" : "false")
            << ",\n  \"correction_km_and_km_s\": [";
    for (int j = 0; j < 6; ++j)
    {
        if (j) summary << ", ";
        summary << x[j] - reference[j];
    }
    summary << "],\n  \"fitted_state_km_and_km_s\": [";
    for (int j = 0; j < 6; ++j)
    {
        if (j) summary << ", ";
        summary << x[j];
    }
    summary << "]\n}\n";
    std::cout << "Fit complete: RMS " << initialRms << " -> " << error
              << " Hz; converged=" << converged << std::endl;
}
