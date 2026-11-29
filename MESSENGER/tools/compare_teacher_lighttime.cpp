#include "lighttime.hpp"
#include <iomanip>
#include <iostream>

// Читает целую и дробную части JD отдельно, сохраняя точность в MSVC.
Epoch epochFromJulianDate(const std::string& date)
{
    const auto point = date.find('.');
    const double day = std::stod(date.substr(0, point));
    const double fraction = point == std::string::npos ? 0. : std::stod("0" + date.substr(point));
    return Epoch((day - 2451545.) * 86400., fraction * 86400.);
}

// Сравнивает обе световые ветви и момент передачи с выданным lt_4.txt.
int main(int argc, char** argv)
{
    try
    {
        if (argc < 2 || argc > 3)
        {
            throw std::runtime_error("Expected data directory and optional row stride");
        }
        const int stride = argc == 3 ? std::stoi(argv[2]) : 1;
        if (stride < 1)
        {
            throw std::runtime_error("Invalid row stride");
        }
        const std::string data = argv[1];
        loadKernels(data);
        const Stations stations(data);
        // Читаем координаты КА прямо из SPK, чтобы не смешивать проверку сигнала с ошибкой орбиты.
        const LightTime solver(stations, [](Epoch t) { return pos(ephemeris(-236, t, 0)); });
        std::ifstream input(data + "/lt_4.txt");
        std::string header;
        if (!std::getline(input, header))
        {
            throw std::runtime_error("Missing lt_4.txt or its header");
        }

        std::cout << std::setprecision(16)
                  << "row,station,elapsed_s,down_difference_ns,up_difference_ns,transmit_difference_ns,"
                     "spk_segment_start_et\n";
        std::string receiveJD, transmitJD;
        double down, up;
        int station, row = 0;
        Epoch first;
        while (input >> receiveJD)
        {
            if (!(input >> down >> up >> transmitJD >> station))
            {
                throw std::runtime_error("Incomplete row in lt_4.txt");
            }
            const Epoch receive = epochFromJulianDate(receiveJD);
            if (row == 0)
            {
                first = receive;
            }
            if (row % stride == 0)
            {
                const auto model = solver.solve(receive, station, station);
                SpiceInt handle;
                SpiceDouble descriptor[5];
                SpiceChar segment[81];
                SpiceBoolean found;
                spksfs_c(-236, model.bounceTime().high, 81, &handle, descriptor, segment, &found);
                spiceCheck();
                if (!found)
                {
                    throw std::runtime_error("No SPK segment for reflection epoch");
                }
                // Первые два значения описателя SPK задают начало и конец покрытия сегмента.
                std::cout << row << ',' << station << ',' << difference(receive, first) << ','
                          << (model.down_s - down) * 1e9 << ',' << (model.up_s - up) * 1e9 << ','
                          << difference(model.transmitTime(), epochFromJulianDate(transmitJD)) * 1e9
                          << ',' << descriptor[0] << '\n';
            }
            ++row;
        }
        if (row == 0 || !input.eof())
        {
            throw std::runtime_error("No valid rows or a read error in lt_4.txt");
        }
        kclear_c();
        return 0;
    }
    catch (const std::exception& e)
    {
        kclear_c();
        std::cerr << e.what() << '\n';
        return 1;
    }
}
