"""Строит диагностические графики второго этапа по lighttime.csv."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_results(path):
    """Читает численные столбцы таблицы светового времени."""
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = [{key: float(value) for key, value in row.items()}
                for row in csv.DictReader(stream)]
    times = [row["elapsed_s"] for row in rows]
    if len(rows) < 2 or any(a >= b for a, b in zip(times, times[1:])):
        raise ValueError(f"{path}: нужны хотя бы две строго возрастающие эпохи приёма")
    return rows, times


def series(rows, key):
    """Возвращает значения одного столбца в порядке строк."""
    return [row[key] for row in rows]


def save(fig, axes, output, name):
    """Задаёт общие подписи и сохраняет один рисунок."""
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.margins(x=0)
    axes[-1].set_xlabel("Время приёма от начала расчёта, ч")
    fig.savefig(output / name, dpi=170, facecolor="white")
    plt.close(fig)


def draw(rows, seconds, output, reference):
    """Рисует исходные величины и разности на подходящих шкалах."""
    output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})
    t = [value / 3600 for value in seconds]
    up = series(rows, "up_s")
    down = series(rows, "down_s")
    total = series(rows, "roundtrip_s")
    blue, orange, green = "#2258A5", "#BD521A", "#187A69"

    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True, layout="constrained")
    axes[0].plot(t, up, color=blue, label="Земля → аппарат")
    axes[0].plot(t, down, color=orange, linestyle="--", label="Аппарат → Земля")
    axes[0].set(title="Время полёта на каждой ветви", ylabel="Время полёта, с")
    axes[0].legend()
    axes[1].plot(t, total, color=green)
    axes[1].set(title="Полный путь сигнала туда и обратно", ylabel="Суммарное время, с")
    save(fig, axes, output, "01_lighttime_overview.png")

    fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
    ax.plot(t, [1000 * (d - u) for u, d in zip(up, down)], color=green)
    ax.set(title="Разница между световыми ветвями", ylabel="Аппарат → Земля минус Земля → аппарат, мс")
    save(fig, [ax], output, "02_branch_difference.png")

    fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
    fractions = [(s - seconds[0]) / (seconds[-1] - seconds[0]) for s in seconds]
    for values, color, style, label in (
        (up, blue, "-", "Земля → аппарат"),
        (down, orange, "--", "Аппарат → Земля"),
    ):
        residuals = [1000 * (y - (values[0] + fraction * (values[-1] - values[0])))
                     for y, fraction in zip(values, fractions)]
        ax.plot(t, residuals, color=color, linestyle=style, label=label)
    ax.axhline(0, color="#555555", linewidth=0.8)
    ax.set(title="Отклонение от прямой через первую и последнюю точки",
           ylabel="Время полёта минус значение на прямой, мс")
    ax.legend()
    save(fig, [ax], output, "03_deviation_from_trend.png")

    sh_up = series(rows, "up_shapiro_us")
    sh_down = series(rows, "down_shapiro_us")
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True, layout="constrained")
    axes[0].plot(t, [u + d for u, d in zip(sh_up, sh_down)], color=green)
    axes[0].set(title="Задержка Шапиро на обеих ветвях", ylabel="Суммарная задержка, мкс")
    axes[1].plot(t, [1000 * (d - u) for u, d in zip(sh_up, sh_down)], color=orange)
    axes[1].set(title="Разница задержек Шапиро", ylabel="Обратная ветвь минус прямая, нс")
    save(fig, axes, output, "04_shapiro_delay.png")

    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True, layout="constrained")
    axes[0].plot(t, series(rows, "up_closure_ns"), color=blue, linewidth=0.8,
                 label="Земля → аппарат")
    axes[0].plot(t, series(rows, "down_closure_ns"), color=orange, linewidth=0.8,
                 alpha=0.8, label="Аппарат → Земля")
    axes[0].set(title="Невязки уравнений светового времени", ylabel="Знаковая невязка, нс")
    axes[0].legend()
    axes[1].step(t, series(rows, "up_iterations"), color=blue, where="post", label="Земля → аппарат")
    axes[1].step(t, series(rows, "down_iterations"), color=orange, where="post", label="Аппарат → Земля")
    axes[1].set(title="Число уточнений времени полёта", ylabel="Итерации")
    axes[1].locator_params(axis="y", integer=True)
    axes[1].legend()
    save(fig, axes, output, "05_solver_diagnostics.png")

    fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
    ax.plot(t, series(rows, "reference_position_difference_m"), color=green)
    ax.set(title="Расхождение положений MESSENGER по численной орбите и SPK",
           ylabel="Расхождение в момент переизлучения, м")
    save(fig, [ax], output, "06_orbit_position_difference.png")

    if reference is not None:
        expected, ref_times = read_results(reference)
        if ref_times != seconds:
            raise ValueError("Для сравнения орбит нужны одинаковые эпохи приёма")
        fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
        ax.plot(t, [1e6 * (a - b) for a, b in zip(total, series(expected, "roundtrip_s"))], color=green)
        ax.axhline(0, color="#555555", linewidth=0.8)
        ax.set(title="Влияние выбора орбиты на время сигнала туда и обратно",
               ylabel="Численная орбита минус SPK, мкс")
        save(fig, [ax], output, "07_roundtrip_vs_spk.png")


def draw_eop(path, output):
    """Рисует узлы EOP и значения, вычисленные C++ сплайном, на двух шкалах времени."""
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = [{key: float(value) for key, value in row.items()}
                for row in csv.DictReader(stream)]
    nodes = [row for row in rows if row["is_node"]]
    samples = [row for row in rows if not row["is_node"]]
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharey=True, layout="constrained")
    for ax, key, xlabel in (
        (axes[0], "u", "Нормированное время u (фрагмент полной шкалы [0, 1])"),
        (axes[1], "mjd_restored_tai", "Время после обратного перехода в MJD (TAI), сут"),
    ):
        ax.plot(series(samples, key), series(samples, "pole_x_mas"), color="#2258A5",
                label="Кубический сплайн из программы")
        ax.scatter(series(nodes, key), series(nodes, "pole_x_mas"), color="#BD521A",
                   zorder=3, s=22, label="Узлы таблицы EOP")
        ax.set(xlabel=xlabel, ylabel="xₚ, угл. мс")
        ax.ticklabel_format(useOffset=False, axis="x")
        ax.grid(alpha=0.25)
        ax.legend()
    fig.suptitle("Один сплайн движения полюса Земли на двух шкалах времени")
    fig.savefig(output / "08_eop_spline.png", dpi=170, facecolor="white")
    plt.close(fig)


def main():
    """Запускает построение графиков по результатам этапа и выборке сплайна."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="lighttime.csv по численной орбите")
    parser.add_argument("output", type=Path, help="каталог с рисунками")
    parser.add_argument("--reference", type=Path, help="lighttime.csv по SPK на тех же эпохах")
    parser.add_argument("--eop-spline", type=Path, help="CSV из программы sample_eop_spline")
    args = parser.parse_args()
    rows, times = read_results(args.csv)
    draw(rows, times, args.output, args.reference)
    if args.eop_spline is not None:
        draw_eop(args.eop_spline, args.output)


if __name__ == "__main__":
    main()
