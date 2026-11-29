#pragma once
#include <array>
#include <cmath>
#include <algorithm>
#include <stdexcept>
using Vec = std::array<double, 3>;
// Состояние: три координаты в километрах и три компоненты скорости в км/с.
using State = std::array<double, 6>;

// Складывает два вектора по компонентам.
inline Vec operator+(Vec a, const Vec& b)
{
    for (int i = 0; i < 3; ++i)
    {
        a[i] += b[i];
    }
    return a;
}

// Вычитает второй вектор из первого.
inline Vec operator-(Vec a, const Vec& b)
{
    for (int i = 0; i < 3; ++i)
    {
        a[i] -= b[i];
    }
    return a;
}

// Умножает вектор на число.
inline Vec operator*(double s, Vec a)
{
    for (auto& x : a)
    {
        x *= s;
    }
    return a;
}

// Возвращает скалярное произведение векторов.
inline double dot(const Vec& a, const Vec& b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// Возвращает евклидову длину вектора.
inline double norm(const Vec& a)
{
    return std::sqrt(dot(a, a));
}

// Извлекает три координаты из состояния.
inline Vec pos(const State& s)
{
    return {s[0], s[1], s[2]};
}

// Извлекает три компоненты скорости из состояния.
inline Vec vel(const State& s)
{
    return {s[3], s[4], s[5]};
}

// Умножает матрицу на вектор.
inline Vec mv(const double a[3][3], const Vec& v)
{
    Vec r{};
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            r[i] += a[i][j] * v[j];
        }
    }
    return r;
}

// Умножает транспонированную матрицу на вектор для обратного поворота.
inline Vec mtv(const double a[3][3], const Vec& v)
{
    Vec r{};
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            r[i] += a[j][i] * v[j];
        }
    }
    return r;
}

// Значение скалярной функции и её первые производные по трём декартовым координатам.
struct Jet
{
    double v = 0;
    Vec d{};
    // Создаёт нулевое значение с нулевыми производными.
    Jet() = default;
    // Создаёт постоянную функцию с заданным значением.
    Jet(double x) : v(x) {};

    // Задаёт координату с единичной производной по выбранной оси.
    static Jet variable(double x, int k)
    {
        Jet a(x);
        a.d[k] = 1;
        return a;
    }
};

// Складывает значения функций и их производные.
inline Jet operator+(const Jet& a, const Jet& b)
{
    Jet r(a.v + b.v);
    r.d = a.d + b.d;
    return r;
}

// Вычитает значения функций и их производные.
inline Jet operator-(const Jet& a, const Jet& b)
{
    Jet r(a.v - b.v);
    r.d = a.d - b.d;
    return r;
}

// Умножает значения и применяет правило произведения к производным.
inline Jet operator*(const Jet& a, const Jet& b)
{
    Jet r(a.v * b.v);
    r.d = b.v * a.d + a.v * b.d;
    return r;
}

// Делит значения и применяет правило частного к производным.
inline Jet operator/(const Jet& a, const Jet& b)
{
    Jet r(a.v / b.v);
    r.d = (1 / b.v) * (a.d - (a.v / b.v) * b.d);
    return r;
}

// Вычисляет квадратный корень и его производные.
inline Jet sqrt(const Jet& a)
{
    Jet r(std::sqrt(a.v));
    r.d = (0.5 / r.v) * a.d;
    return r;
}

