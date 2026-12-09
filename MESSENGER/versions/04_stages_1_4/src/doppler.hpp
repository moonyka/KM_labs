#pragma once
#include "lighttime.hpp"
#include "trajectory.hpp"
#include <optional>
#include <cstdint>
#include <iostream>
#include <iomanip>

// Общая опорная дата для наблюдений и рампов. Внутри таблиц время хранится в секундах TAI от неё.
inline constexpr double OBS_JD_BASE = 2455643.0;

// Сначала вычитаем опорную дату из старшей части JD, затем добавляем дробную часть.
inline double taiOffset(double jd1, double jd2)
{
    return ((jd1 - OBS_JD_BASE) + jd2) * 86400.;
}

struct Observation
{
    // Середина окна приёма и его длительность в секундах. Опора и измерение в Гц.
    double tai, count, reference, observed;
    // Передающая и принимающая станции DSN. В исходной строке сначала идёт rx.
    int tx, rx;
    // Поле зарезервировано. Текущий читатель заканчивает разбор на obs_frac.
    std::array<double, 6> extra;
    // true означает, что строка войдёт в основную статистику при успешном расчёте.
    bool eligible = true;
};

// Читает наблюдения двухстороннего доплера, декодирует поля и отмечает выбросы.
inline std::vector<Observation> readObservations(const std::string& path, double countScale = 0.001)
{
    if (!std::isfinite(countScale) || countScale <= 0)
    {
        throw std::runtime_error("Count scale must be positive");
    }
    std::ifstream f(path);
    size_t n;
    f >> n;
    if (!f || n == 0)
    {
        throw std::runtime_error("Invalid observation header");
    }
    std::vector<Observation> result;
    std::string line;
    std::getline(f, line);
    for (size_t i = 0; i < n; ++i)
    {
        if (!std::getline(f, line))
        {
            throw std::runtime_error("Truncated observation file");
        }
        std::istringstream r(line);
        double j1, j2, compression, high, low, oh, ol;
        int type;
        Observation o{};
        r >> j1 >> j2 >> type >> compression >> high >> low >> o.rx >> o.tx >> oh >> ol;
        if (!r)
        {
            throw std::runtime_error("Invalid observation row " + std::to_string(i + 2));
        }
        // Код 12 соответствует двухстороннему доплеру. Поля после obs_frac не нужны.
        if (type != 12)
        {
            continue;
        }
        // В выгрузке преподавателя compression дан в мс. Опора и измерение собраны из частей.
        o.tai = taiOffset(j1, j2);
        o.count = compression * countScale;
        o.reference = (high * 16777216. + low) * .001;
        o.observed = oh + ol * 1e-9;
        if (!std::isfinite(o.tai) || !std::isfinite(o.count) || !std::isfinite(o.reference) ||
            !std::isfinite(o.observed) || o.count <= 0)
        {
            throw std::runtime_error("Invalid type 12 observation");
        }
        result.push_back(o);
    }
    std::sort(result.begin(), result.end(),
              [](const auto& a, const auto& b) { return a.tai < b.tai; });
    if (result.empty())
    {
        throw std::runtime_error("No type 12 observations");
    }
    // MAD — медиана абсолютных отклонений измеренной частоты от медианы.
    // Помеченные строки остаются в CSV, но не входят в основную статистику.
    std::vector<double> values;
    for (const auto& o : result)
    {
        values.push_back(o.observed);
    }
    std::sort(values.begin(), values.end());
    const double median = values[values.size() / 2];
    for (auto& v : values)
    {
        v = std::abs(v - median);
    }
    std::sort(values.begin(), values.end());
    const double cutoff = 100 * std::max(values[values.size() / 2], .001);
    for (auto& o : result)
    {
        o.eligible = std::abs(o.observed - median) <= cutoff;
    }
    return result;
}

// Рамп — участок линейного изменения передаваемой частоты одной станции.
class Ramps
{
    struct Segment
    {
        double begin, end, rate, frequency;
    };

    std::map<int, std::vector<Segment>> segments_;

public:
    // Восстанавливает границы, начальную частоту и скорость её изменения из ramps_4.txt.
    explicit Ramps(const std::string& path)
    {
        std::ifstream f(path);
        if (!f)
        {
            throw std::runtime_error("Missing ramp table");
        }
        std::string line;
        while (std::getline(f, line))
        {
            // Строки d — заголовки групп, станция записана также в каждой строке данных.
            if (line.empty() || line[0] == 'd')
            {
                continue;
            }
            std::istringstream r(line);
            double a, b, ri, rf, fg, fi, ff, c, d;
            int station, duplicate;
            r >> a >> b >> station >> ri >> rf >> fg >> fi >> ff >> duplicate >> c >> d;
            if (!r)
            {
                throw std::runtime_error("Invalid ramp row");
            }
            // Эпохи в секундах TAI, скорость изменения в Гц/с, начальная частота в Гц.
            Segment s{taiOffset(a, b), taiOffset(c, d), ri + rf * 1e-9,
                      fg * 1e9 + std::fmod(fi, 1e9) + ff * 1e-9};
            if (station != duplicate || s.end <= s.begin || fg == 0)
            {
                throw std::runtime_error("Invalid ramp interval or non-sky-level frequency");
            }
            segments_[station].push_back(s);
        }
        for (auto& [id, v] : segments_)
        {
            std::sort(v.begin(), v.end(),
                      [](const auto& a, const auto& b) { return a.begin < b.begin; });
        }
    }

    // Частота передатчика в заданную эпоху TAI внутри рампа.
    double frequency(int station, double t) const
    {
        const auto& v = segments_.at(station);
        auto it = std::upper_bound(v.begin(), v.end(), t,
                                   [](double time, const Segment& s) { return time < s.begin; });
        if (it == v.begin())
        {
            throw std::runtime_error("Epoch precedes ramp coverage");
        }
        --it;
        if (t > it->end)
        {
            throw std::runtime_error("Epoch outside ramp coverage");
        }
        return it->frequency + it->rate * (t - it->begin);
    }

    // Интегрирует частоту по Мойеру, §13.3.2.2.2, стр. 13-38–13-39.
    // start — начало интервала t_s, duration — его точная ширина W в секундах.
    double phase(int station, double start, double duration) const
    {
        const auto it = segments_.find(station);
        if (it == segments_.end())
        {
            throw std::runtime_error("Missing ramp station");
        }
        if (!std::isfinite(start) || !std::isfinite(duration) || duration < 0.)
        {
            throw std::runtime_error("Invalid integration interval");
        }
        if (duration == 0.)
        {
            return 0.;
        }

        const auto& v = it->second;
        // Находим первый рамп, содержащий начало интегрирования t_s.
        auto first = std::upper_bound(v.begin(), v.end(), start,
                                      [](double t, const Segment& s) { return t < s.begin; });
        if (first == v.begin())
        {
            throw std::runtime_error("Transmission precedes ramp coverage");
        }
        --first;
        if (start >= first->end)
        {
            throw std::runtime_error("Gap in ramp coverage");
        }

        // Шаги 1–2, формула (13-60): пересчитываем частоту на начало окна.
        const double startFrequency = first->frequency + first->rate * (start - first->begin);
        const double firstWidth = first->end - start;

        // Случай n = 1, формула (13-63): вся ширина W относится к одному рампу.
        if (duration <= firstWidth)
        {
            const double w = duration;
            const double average = startFrequency + 0.5 * first->rate * w; // (13-64)
            return average * w; // (13-65), число циклов
        }

        // Случай n >= 2: первый рамп обрезаем до его конца, формула (13-61).
        double usedWidth = firstWidth;
        double total = (startFrequency + 0.5 * first->rate * firstWidth) * firstWidth;

        for (auto s = first + 1; s != v.end(); ++s)
        {
            // Интеграл определён только при непрерывном покрытии окна таблицей рампов.
            if (s->begin != (s - 1)->end)
            {
                throw std::runtime_error("Gap or overlap in ramp coverage");
            }

            const double fullWidth = s->end - s->begin; // (13-61)
            const double remaining = duration - usedWidth; // (13-62): W_n = W - сумма W_i

            // Последний рамп: используем точный остаток, без вычитания больших эпох.
            if (remaining <= fullWidth)
            {
                const double average = s->frequency + 0.5 * s->rate * remaining;
                return total + average * remaining; // (13-64), (13-65)
            }

            // Промежуточный рамп целиком входит в окно. Прибавляем его вклад в интеграл.
            const double average = s->frequency + 0.5 * s->rate * fullWidth;
            total += average * fullWidth;
            usedWidth += fullWidth;
        }
        throw std::runtime_error("Transmission exceeds ramp coverage");
    }
};

// Возвращает ET минус TAI в секундах с поправкой для положения станции.
inline double etMinusTai(Epoch et, int station, const Stations& stations)
{
    const double ttMinusTdb = ephemeris(1000000001, et, 1000000000)[0];
    const Vec earthVelocity = vel(ephemeris(399, et, 0)), site = stations.geocentric(station, et);
    return 32.184 - ttMinusTdb + dot(earthVelocity, site) / (LIGHT_SPEED * LIGHT_SPEED);
}

// Перевод без поправки станции. Применяется при выборе границ траектории с запасом.
inline double taiOffsetToET(double offset)
{
    const double tt = (OBS_JD_BASE - 2451545.) * 86400. + offset + 32.184;
    double et = tt;
    for (int i = 0; i < 3; ++i)
    {
        et = tt - ephemeris(1000000001, et, 1000000000)[0];
    }
    return et;
}

// Переводит эпоху станции в двухчастное ET. Три уточнения обновляют поправку времени.
inline Epoch stationTAItoET(double offset, int station, const Stations& stations)
{
    const double base = (OBS_JD_BASE - 2451545.) * 86400.;
    Epoch et(base, offset + 32.184);
    for (int i = 0; i < 3; ++i)
    {
        et = Epoch(base, offset + etMinusTai(et, station, stations));
    }
    return et;
}

struct DopplerResult
{
    // Модель и наблюдение минус модель в Гц. Среднее световое время двух краёв окна в секундах.
    double computed, residual, roundtrip;
};

// Световые пути и эпохи передачи на границах окна наблюдения.
struct DopplerGeometry
{
    LightPath start, end;
    double transmitStart, transmitDuration;
};

// Получает одно измерение и вычисляет модель двухстороннего доплера по Мойеру (13–54).
inline DopplerResult computeDoppler(const Observation& o, const Ramps& ramps,
                                    const LightTime& solver, const Stations& stations,
                                    DopplerGeometry* geometry = nullptr)
{
    // Решаем обе световые ветви для каждого из двух краёв окна приёма.
    const double a = o.tai - o.count / 2, b = o.tai + o.count / 2;
    const Epoch eta = stationTAItoET(a, o.rx, stations), etb = stationTAItoET(b, o.rx, stations);
    const auto pa = solver.solve(eta, o.tx, o.rx), pb = solver.solve(etb, o.tx, o.rx);
    const double taua = pa.up_s + pa.down_s, taub = pb.up_s + pb.down_s;
    // Четыре поправки ET−TAI: приём начала и конца, затем передача начала и конца.
    const double da = etMinusTai(eta, o.rx, stations), db = etMinusTai(etb, o.rx, stations),
                 dea = etMinusTai(pa.transmitTime(), o.tx, stations),
                 deb = etMinusTai(pb.transmitTime(), o.tx, stations);
    // Начало и длительность окна передачи в TAI. Работаем с разностями вместо больших эпох J2000.
    const double txStart = a - taua + (da - dea),
                 txDuration = o.count - (taub - taua) + (db - da) - (deb - dea);
    // Делим число циклов на длительность окна приёма. ratio — отношение частот транспондера.
    const double received = ramps.phase(o.tx, txStart, txDuration) / o.count, ratio = 880. / 749.;
    // Декодированная REF_FREQ в этой модели трактуется как опора на передающем уровне.
    const double computed = ratio * (o.reference - received);
    if (geometry)
    {
        *geometry = {pa, pb, txStart, txDuration};
    }
    return {computed, o.observed - computed, .5 * (taua + taub)};
}

// Строит траекторию, обрабатывает наблюдения и пишет доплер, невязки и сводную статистику.
inline void runDoppler(const std::string& data, const std::string& out, int stride,
                       double countScale = 0.001, const std::string& source = "integrated",
                       double integrationStep = 60)
{
    const auto observations = readObservations(data + "/obs_4.txt", countScale);
    const Ramps ramps(data + "/ramps_4.txt");
    const Stations stations(data);
    const double begin = taiOffsetToET(observations.front().tai - observations.front().count),
                 end = taiOffsetToET(observations.back().tai + observations.back().count);
    SpacecraftSpline trajectory(begin, end);
    Gravity gravity(160);
    gravity.load(data + "/HgM009.sha");
    Dynamics dynamics(gravity);
    std::optional<NumericTrajectory> numeric;
    if (source == "integrated")
    {
        // Запас по времени покрывает передачу и переизлучение до первого приёма.
        numeric.emplace(dynamics, begin - 3600, end + 120, ephemeris(-236, begin - 3600),
                        integrationStep);
    }
    LightTime solver(stations, [&](Epoch et) { return numeric ? (*numeric)(et) : trajectory(et); });
    std::filesystem::create_directories(out);
    std::ofstream f(out + "/doppler.csv");
    f << std::setprecision(16)
      << "tai_offset_s,station,count_s,reference_hz,observed_hz,computed_hz,residual_hz,roundtrip_"
         "s,eligible_for_fit\n";
    double sum = 0, sum2 = 0, maxabs = 0, rawSum2 = 0;
    size_t used = 0, skipped = 0, flagged = 0;
    std::ofstream rejected(out + "/rejected.csv");
    rejected << "tai_offset_s,station,reason\n";
    for (size_t i = 0; i < observations.size(); i += stride)
    {
        const auto& o = observations[i];
        try
        {
            const auto r = computeDoppler(o, ramps, solver, stations);
            f << o.tai << ',' << o.rx << ',' << o.count << ',' << o.reference << ',' << o.observed
              << ',' << r.computed << ',' << r.residual << ',' << r.roundtrip << ',' << o.eligible
              << '\n';
            // Считаем RMS для всех вычисленных строк и отдельно для строк без метки выброса.
            rawSum2 += r.residual * r.residual;
            if (o.eligible)
            {
                sum += r.residual;
                sum2 += r.residual * r.residual;
                maxabs = std::max(maxabs, std::abs(r.residual));
                ++used;
            }
            else
            {
                ++flagged;
                rejected << std::setprecision(16) << o.tai << ',' << o.rx
                         << ",extreme_observable_100_MAD\n";
            }
        }
        // Строки с ошибкой расчёта попадают в отдельный файл вместе с причиной.
        catch (const std::runtime_error& e)
        {
            ++skipped;
            rejected << std::setprecision(16) << o.tai << ',' << o.rx << ",\"" << e.what()
                     << "\"\n";
        }
    }
    if (!used)
    {
        throw std::runtime_error("No computable Doppler observations; inspect rejected.csv");
    }
    std::ofstream summary(out + "/summary.json");
    summary
        << std::setprecision(15) << "{\n  \"spacecraft_source\": \"" << source
        << "\",\n  \"time_representation\": \"compensated two-part seconds; SPICE position "
           "corrected by velocity\",\n  \"count_epoch\": \"TAI midpoint (ODF convention)\",\n  "
           "\"count_scale_seconds\": "
        << countScale
        << ",\n  \"eop_epoch_scale\": \"TAI as specified by teacher\",\n  \"tt_tdb_source\": "
           "\"de442t.bsp time ephemeris\",\n  \"reference_convention\": \"Moyer f_REF = (880/749) "
           "* decoded REF_FREQ\",\n  \"turnaround_ratio\": \"880/749\",\n  \"total_type12\": "
        << observations.size() << ",\n  \"stride\": " << stride << ",\n  \"used\": " << used
        << ",\n  \"flagged_extreme_observations\": " << flagged
        << ",\n  \"outlier_rule\": \"abs(observed - median) > 100 * MAD; original rows retained in "
           "doppler.csv\",\n  \"rejected_computations\": "
        << skipped << ",\n  \"raw_residual_rms_hz\": " << std::sqrt(rawSum2 / (used + flagged))
        << ",\n  \"residual_mean_hz\": " << sum / used
        << ",\n  \"residual_rms_hz\": " << std::sqrt(sum2 / used)
        << ",\n  \"residual_max_abs_hz\": " << maxabs << "\n}\n";
    std::cout << "Doppler: used " << used << ", rejected " << skipped << ", mean " << sum / used
              << " Hz, RMS " << std::sqrt(sum2 / used) << " Hz, max " << maxabs << " Hz\n";
}
