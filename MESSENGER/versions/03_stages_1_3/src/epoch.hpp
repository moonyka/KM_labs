#pragma once
#include <cmath>

// Две части времени сохраняют малые добавки к большому числу секунд от эпохи.
struct Epoch
{
    double high = 0, low = 0;
    // Создаёт нулевую эпоху.
    Epoch() = default;

    // Записывает время в секундах от J2000.
    Epoch(double value) : high(value)
    {
    }

    // Складывает части эпохи, сохраняя остаток округления.
    Epoch(double a, double b)
    {
        high = a + b;
        const double z = high - a;
        low = (a - (high - z)) + (b - z);
    }

    // Сдвигает эпоху на заданное число секунд и сохраняет малую часть.
    Epoch shifted(double seconds) const
    {
        return Epoch(high, low + seconds);
    }
};

// Возвращает разность эпох в секундах с учётом обеих частей.
inline double difference(const Epoch& a, const Epoch& b)
{
    return (a.high - b.high) + (a.low - b.low);
}

