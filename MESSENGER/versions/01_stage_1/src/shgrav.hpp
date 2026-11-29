#pragma once
#include "gravity.hpp"
inline constexpr double AU_KM = 149597870.7, DAY_SECONDS = 86400.;
#ifdef MESSENGER_USE_SHTOOLS
#include "grav.h"
#else
struct ShGrav
{
    int lmax;
    double gm, r0;
    Gravity field;
};

// Параметры интерфейса заданы в астрономических единицах и сутках.
inline ShGrav shGravCreate(int lmax, double gm, double radius)
{
    ShGrav value{lmax, gm, radius, Gravity(lmax)};
    value.field.gm = gm * AU_KM * AU_KM * AU_KM / (DAY_SECONDS * DAY_SECONDS);
    value.field.radius = radius * AU_KM;
    return value;
}

// Загружает коэффициенты гармоник.
inline int shGravLoadCoefficients(ShGrav& field, const char* path)
{
    field.field.load(path);
    return 1;
}

// Вычисляет неоднородную часть ускорения в астрономических единицах за сутки в квадрате.
inline void shGravCalculate(const ShGrav& field, double x, double y, double z, double result[3])
{
    const Vec r = AU_KM * Vec{x, y, z};
    const double distance = norm(r);
    const Vec central = (-field.field.gm / (distance * distance * distance)) * r;
    // Возвращаем только неоднородную часть: центральное притяжение отдельно добавляет модель.
    const Vec harmonics = field.field.acceleration(r) - central;
    for (int i = 0; i < 3; ++i)
    {
        result[i] = harmonics[i] * DAY_SECONDS * DAY_SECONDS / AU_KM;
    }
}
#endif

