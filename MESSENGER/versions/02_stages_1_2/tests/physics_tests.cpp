#include "../src/trajectory.hpp"
#include "../src/lighttime.hpp"
#include <iostream>

// Останавливает тест с объяснением, если проверяемое условие нарушено.
void verify(bool ok, const char* message)
{
    if (!ok)
    {
        throw std::runtime_error(message);
    }
}

// Запускает проверки и возвращает ненулевой код при ошибке.
int main(int argc, char** argv)
{
    try
    {
        // Пример 2 из пособия, стр. 150–151, с точными коэффициентами сплайна.
        const double e = std::exp(1.), e2 = e * e, e3 = e2 * e;
        const double c1 = (-e3 + 6 * e2 - 9 * e + 4) / 5;
        const double c2 = (4 * e3 - 9 * e2 + 6 * e - 1) / 5;
        const CubicSpline example({0., 1., 2., 3.}, {1., e, e2, e3});
        verify(std::abs(example(.5) - (.5 * (1 + e) - c1 / 8)) < 3e-14 &&
                   std::abs(example(1.5) - (.5 * (e + e2) - (c1 + c2) / 8)) < 3e-14 &&
                   std::abs(example(2.5) - (.5 * (e2 + e3) - c2 / 8)) < 3e-14,
               "Spline differs from textbook example 2");

        // Перенос и масштабирование оси сохраняют узлы и значения того же кубического сплайна.
        const CubicSpline normalized({54000., 54004., 54008., 54012.}, {1., e, e2, e3});
        verify(normalized(54000.) == 1. && normalized(54004.) == e &&
                   std::abs(normalized(54012.) - e3) < 3e-14 &&
                   std::abs(normalized(54002.) - example(.5)) < 3e-14,
               "Spline changed under an affine transformation of its time axis");

        // Добавка меньше шага double около MJD 54001, но сохраняется в двухчастной дате.
        const CubicSpline linear({54000., 54001., 54002.}, {0., 86400., 172800.});
        const double fraction = std::ldexp(1., -39);
        verify(54001. + fraction == 54001. &&
                   std::abs((linear.atSplit(54001., fraction) - linear(54001.)) -
                            fraction * 86400.) < 1e-10,
               "Spline evaluation lost the fractional part of a split MJD");

        const Epoch precise(354358512., 1e-9);
        verify(std::abs(difference(precise.shifted(1e-9), precise) - 1e-9) < 1e-18,
               "Split epoch lost a nanosecond shift");
        const std::string data = argc > 1 ? argv[1] : "data";
        loadKernels(data);
        // Здесь отдельно проверяем базовую ориентацию, без либрации.
        // Рассчитанные амплитуды независимо проверяются libration_tests.
        const auto rotationParameters = loadMercuryParameters(
            std::filesystem::path(data).parent_path() / "config" / "mercury_orbit.txt");
        double zeroLibrations[5]{};
        pdpool_c("BODY199_NUT_PREC_PM", 5, zeroLibrations);
        // Штатный IAU_MERCURY из pck00010.tpc проверяет параметры и формулу.
        // Параметры kernel pool не подменяются числами из проверяемой функции.
        double rotationError = 0;
        for (double t : {0., 354358512., -1e8})
        {
            double own[3][3], spice[3][3];
            mercuryRotation(t, own, rotationParameters, 0.);
            pxform_c("J2000", "IAU_MERCURY", t, spice);
            spiceCheck();
            for (int i = 0; i < 3; ++i)
            {
                for (int j = 0; j < 3; ++j)
                {
                    rotationError = std::max(rotationError, std::abs(own[i][j] - spice[i][j]));
                }
            }
        }
        verify(rotationError < 2e-12,
               "Mercury Euler rotation differs from independent CSPICE PCK evaluation");
        kclear_c();
        loadKernels(data);
        Gravity gravity(160);
        gravity.load(data + "/HgM009.sha");
        Dynamics dynamics(gravity);
        const double begin = jdTDBtoET(2455646.83);
        const State initial = ephemeris(-236, begin);
        // Смещаем начальное состояние на метр, чтобы проверить передачу именно этого состояния.
        State perturbed = initial;
        perturbed[0] += .001;
        const NumericTrajectory anchored(dynamics, begin, begin + 600, perturbed, 60, 600);
        verify(norm(anchored.mercuryRelative(begin) - pos(perturbed)) < 1e-10,
               "Numeric trajectory replaced its supplied initial state");
        Integrator<Dynamics> backward(dynamics, begin, perturbed, 5);
        verify(norm(anchored.mercuryRelative(begin - 300) - pos(backward.to(begin - 300))) < 1e-5,
               "Backward history differs from direct integration");
        Integrator<Dynamics> forward(dynamics, begin, perturbed, 60);
        verify(norm(anchored.mercuryRelative(begin + 600) - pos(forward.to(begin + 600))) < 1e-10,
               "Backward history changed the forward solution");

        double pericenter = begin, minRadius = norm(pos(initial));
        for (int j = 1; j <= 1200; ++j)
        {
            const double t = begin + 60 * j, r = norm(pos(ephemeris(-236, t)));
            if (r < minRadius)
            {
                minRadius = r;
                pericenter = t;
            }
        }
        const double arcBegin = pericenter - 300;
        const State arcInitial = ephemeris(-236, arcBegin);
        NumericTrajectory dense(dynamics, arcBegin, arcBegin + 600, arcInitial);
        Integrator<Dynamics> direct(dynamics, arcBegin, arcInitial, 5);
        double interpolationError = 0;
        for (int i = 0; i < 20; ++i)
        {
            const double t = arcBegin + 15 + 30 * i;
            interpolationError = std::max(
                interpolationError, 1000 * norm(dense.mercuryRelative(t) - pos(direct.to(t))));
        }
        verify(interpolationError < 1.0,
               "Cubic trajectory interpolation exceeds 1 m on validation arc");
        Stations stations(data);
        SpacecraftSpline reference(begin, begin + 600);
        LightTime light(stations, [&](Epoch t) { return reference(t); });
        const auto path = light.solve(Epoch(begin, .00000001), 34, 34);
        verify(std::max(std::abs(path.up_closure_s), std::abs(path.down_closure_s)) < 1e-8,
               "Light-time equation does not close");
        std::cout << "PASS: independent PCK rotation error " << rotationError
                  << ", cubic interpolation " << interpolationError
                  << " m, split-epoch two-way light time\n";
        kclear_c();
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
