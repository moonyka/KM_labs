#include "spline.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>

// Выводит реальные узлы EOP и значения того же сплайна, который используется в Stations.
int main(int argc, char** argv)
{
    if (argc != 3)
    {
        std::cerr << "Usage: sample_eop_spline EOP_TABLE OUTPUT_CSV\n";
        return 2;
    }
    try
    {
        std::ifstream input(argv[1]);
        size_t count = 0;
        if (!(input >> count) || count < 3)
        {
            throw std::runtime_error("Invalid EOP table");
        }
        std::vector<double> mjd(count), poleX(count);
        for (size_t i = 0; i < count; ++i)
        {
            double poleY, taiMinusUt1, dx, dy;
            if (!(input >> mjd[i] >> poleX[i] >> poleY >> taiMinusUt1 >> dx >> dy))
            {
                throw std::runtime_error("Truncated EOP table");
            }
        }
        const CubicSpline spline(mjd, poleX);
        // Берём участок вокруг мартовской дуги MESSENGER, сохраняя все узлы при построении.
        const double first = std::max(mjd.front(), 55642.);
        const double last = std::min(mjd.back(), 55650.);
        if (last <= first)
        {
            throw std::runtime_error("EOP table does not cover the demonstration arc");
        }
        const double origin = mjd.front(), span = mjd.back() - origin;
        std::ofstream out(argv[2]);
        out << std::setprecision(17)
            << "mjd_tai,u,mjd_restored_tai,pole_x_mas,is_node\n";
        // Сохраняем исходный MJD, нормированное время и MJD после обратного преобразования.
        const auto writeRow = [&](double date, double pole, int isNode) {
            const double u = (date - origin) / span;
            const double restored = std::fma(u, span, origin);
            out << date << ',' << u << ',' << restored << ',' << pole << ',' << isNode << '\n';
        };
        for (int i = 0; i <= 400; ++i)
        {
            const double date = first + i * (last - first) / 400.;
            writeRow(date, spline(date), 0);
        }
        for (size_t i = 0; i < count; ++i)
        {
            if (mjd[i] >= first && mjd[i] <= last)
            {
                writeRow(mjd[i], poleX[i], 1);
            }
        }
        if (!out)
        {
            throw std::runtime_error("Cannot write spline samples");
        }
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
