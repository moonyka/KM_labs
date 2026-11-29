#pragma once
#include "math.hpp"
#include <fstream>
#include <sstream>
#include <vector>
#include <string>

// Вещественные гармоники с полной нормировкой 4π, без фазы Кондона — Шортли.
// Декартова рекурсия позволяет вычислять поле в том числе на полярной оси.
class Gravity
{
    int degree_;
    std::vector<double> c_, s_, a_, b_;
    mutable std::vector<Jet> v_, w_;
    mutable std::vector<double> p_, dp_;

    // Находит индекс гармоники степени n и порядка m.
    static size_t ix(int n, int m)
    {
        return size_t(n) * (n + 1) / 2 + m;
    }

public:
    std::string coefficientFile;
    double gm = 22031.868551, radius = 2440;

    // Выделяет массивы и рассчитывает коэффициенты рекурсии.
    explicit Gravity(int n = 160)
        : degree_(n), c_(ix(n + 1, 0)), s_(c_.size()), a_(c_.size()), b_(c_.size()), v_(c_.size()),
          w_(c_.size())
    {
        c_[0] = 1;
        for (int m = 0; m <= n; ++m)
        {
            for (int l = m + 2; l <= n; ++l)
            {
                const double ll = double(l) * l, mm = double(m) * m;
                a_[ix(l, m)] = std::sqrt((4 * ll - 1) / (ll - mm));
                b_[ix(l, m)] = std::sqrt((2. * l + 1) * ((l - 1.) * (l - 1) - mm) /
                                         ((2. * l - 3) * (ll - mm)));
            }
        }
    }

    // Возвращает максимальную степень гармоник.
    int degree() const
    {
        return degree_;
    }

    // Записывает косинусный и синусный коэффициенты гармоники.
    void set(int n, int m, double c, double s = 0)
    {
        c_.at(ix(n, m)) = c;
        s_.at(ix(n, m)) = s;
    }

    // Читает коэффициенты поля и проверяет нормировку и полноту.
    void load(const std::string& path)
    {
        coefficientFile = path;
        std::ifstream f(path);
        if (!f)
        {
            throw std::runtime_error("Cannot open gravity file: " + path);
        }
        std::string line;
        std::getline(f, line);
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream h(line);
        double unused;
        int n, m, normalization;
        double fileRadius, fileGM;
        h >> fileRadius >> fileGM >> unused >> n >> m >> normalization;
        if (!h || n < degree_ || m < degree_ || normalization != 1)
        {
            throw std::runtime_error("Unsupported gravity header/degree/normalization");
        }
        size_t loaded = 0;
        while (std::getline(f, line))
        {
            std::replace(line.begin(), line.end(), ',', ' ');
            std::istringstream r(line);
            int l, k;
            double c, s;
            if (!(r >> l >> k >> c >> s))
            {
                continue;
            }
            if (l < 0 || k < 0 || k > l)
            {
                throw std::runtime_error("Invalid gravity coefficient");
            }
            if (l <= degree_)
            {
                set(l, k, c, s);
                ++loaded;
            }
        }
        // В файле коэффициентов нет нулевой степени: центральное притяжение сохраняем явно.
        c_[0] = 1;
        if (loaded + 1 < c_.size())
        {
            throw std::runtime_error("Incomplete gravity coefficients");
        }
    }

    // Рассчитывает потенциал и его декартовы производные.
    Jet potential(const Vec& p) const
    {
        const Jet x = Jet::variable(p[0], 0), y = Jet::variable(p[1], 1),
                  z = Jet::variable(p[2], 2);
        const Jet rr = x * x + y * y + z * z;
        if (rr.v < 1)
        {
            throw std::runtime_error("Invalid gravity position");
        }
        const Jet r = sqrt(rr), X = Jet(radius) * x / rr, Y = Jet(radius) * y / rr,
                  Z = Jet(radius) * z / rr, Q = Jet(radius * radius) / rr;
        v_[0] = Jet(radius) / r;
        w_[0] = Jet(0);
        Jet sum = v_[0];
        for (int m = 0; m <= degree_; ++m)
        {
            if (m > 0)
            {
                const auto prev = ix(m - 1, m - 1), k = ix(m, m);
                const double d = m == 1 ? std::sqrt(3.) : std::sqrt((2. * m + 1) / (2. * m));
                v_[k] = Jet(d) * (X * v_[prev] - Y * w_[prev]);
                w_[k] = Jet(d) * (X * w_[prev] + Y * v_[prev]);
            }
            for (int n = m; n <= degree_; ++n)
            {
                const auto k = ix(n, m);
                if (n == m + 1)
                {
                    v_[k] = Jet(std::sqrt(2. * m + 3)) * Z * v_[ix(m, m)];
                    w_[k] = Jet(std::sqrt(2. * m + 3)) * Z * w_[ix(m, m)];
                }
                if (n >= m + 2)
                {
                    v_[k] = Jet(a_[k]) * Z * v_[ix(n - 1, m)] - Jet(b_[k]) * Q * v_[ix(n - 2, m)];
                    w_[k] = Jet(a_[k]) * Z * w_[ix(n - 1, m)] - Jet(b_[k]) * Q * w_[ix(n - 2, m)];
                }
                if (n > 0)
                {
                    sum = sum + Jet(c_[k]) * v_[k] + Jet(s_[k]) * w_[k];
                }
            }
        }
        return Jet(gm / radius) * sum;
    }

    // Возвращает градиент потенциала, в том числе на полярной оси.
    Vec accelerationCartesian(const Vec& p) const
    {
        return potential(p).d;
    }

    // Вычисляет полное ускорение поля, применяя декартов расчёт у полюсов.
    Vec acceleration(const Vec& point) const
    {
        const double r = norm(point), rho = std::hypot(point[0], point[1]);
        if (r < 1)
        {
            throw std::runtime_error("Invalid gravity position");
        }
        if (rho / r < 1e-8)
        {
            return accelerationCartesian(point);
        }
        if (p_.size() != c_.size())
        {
            p_.resize(c_.size());
            dp_.resize(c_.size());
        }
        const double sn = point[2] / r, cs = rho / r, cl = point[0] / rho, sl = point[1] / rho;
        std::vector<double> powers(size_t(degree_) + 1, 1.);
        for (int n = 1; n <= degree_; ++n)
        {
            powers[n] = powers[n - 1] * radius / r;
        }
        p_[0] = 1;
        dp_[0] = 0;
        double radial = 1, latitude = 0, longitude = 0, cm = 1, sm = 0;
        for (int m = 0; m <= degree_; ++m)
        {
            if (m > 0)
            {
                const double next = cm * cl - sm * sl;
                sm = sm * cl + cm * sl;
                cm = next;
                const size_t k = ix(m, m), prev = ix(m - 1, m - 1);
                const double factor = m == 1 ? std::sqrt(3.) : std::sqrt((2. * m + 1) / (2. * m));
                p_[k] = factor * cs * p_[prev];
                dp_[k] = factor * (-sn * p_[prev] + cs * dp_[prev]);
            }
            for (int n = m; n <= degree_; ++n)
            {
                const size_t k = ix(n, m);
                if (n == m + 1)
                {
                    const size_t prev = ix(m, m);
                    const double factor = std::sqrt(2. * m + 3);
                    p_[k] = factor * sn * p_[prev];
                    dp_[k] = factor * (cs * p_[prev] + sn * dp_[prev]);
                }
                if (n >= m + 2)
                {
                    const size_t prev = ix(n - 1, m), prev2 = ix(n - 2, m);
                    p_[k] = a_[k] * sn * p_[prev] - b_[k] * p_[prev2];
                    dp_[k] = a_[k] * (cs * p_[prev] + sn * dp_[prev]) - b_[k] * dp_[prev2];
                }
                if (n > 0)
                {
                    const double coefficient = c_[k] * cm + s_[k] * sm;
                    radial += (n + 1) * powers[n] * p_[k] * coefficient;
                    latitude += powers[n] * dp_[k] * coefficient;
                    longitude += powers[n] * m * p_[k] * (-c_[k] * sm + s_[k] * cm);
                }
            }
        }
        const double scale = gm / (r * r), ar = -scale * radial, ap = scale * latitude,
                     al = scale * longitude / cs;
        return {ar * cs * cl - ap * sn * cl - al * sl, ar * cs * sl - ap * sn * sl + al * cl,
                ar * sn + ap * cs};
    }
};

