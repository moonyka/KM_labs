"""Строит графики двустороннего доплера для численной орбиты и контрольного SPK."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_results(path):
    """Читает измерения, прогноз модели и метку участия в основной статистике."""
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return [{key: float(value) for key, value in row.items()}
                for row in csv.DictReader(stream)]


def column(rows, key):
    """Возвращает последовательность значений одного столбца."""
    return [row[key] for row in rows]


def save(fig, axes, output, filename):
    """Сохраняет рисунок с общей сеткой и читаемыми подписями."""
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.set_axisbelow(True)
    fig.savefig(output / filename, dpi=170, facecolor="white")
    plt.close(fig)


def draw(integrated, reference, output):
    """Сравнивает доплер и невязки на одних и тех же наблюдениях."""
    identity = ("tai_offset_s", "station", "count_s", "reference_hz",
                "observed_hz", "eligible_for_fit")
    if len(integrated) != len(reference) or any(
        any(left[key] != right[key] for key in identity)
        for left, right in zip(integrated, reference)
    ):
        raise ValueError("Для сравнения нужны одни и те же наблюдения в одинаковом порядке")
    samples = [(i, r) for i, r in zip(integrated, reference) if i["eligible_for_fit"] == 1]
    if not samples:
        raise ValueError("В таблицах нет строк для основной статистики")
    output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})
    values, spk = zip(*samples)
    start = min(column(integrated, "tai_offset_s"))
    times = [(row["tai_offset_s"] - start) / 3600 for row in values]
    xlabel = "Время приёма от первой записи, ч"
    stations = sorted({int(row["station"]) for row in values})
    subsets = {station: [i for i, row in enumerate(values) if row["station"] == station]
               for station in stations}
    blue, orange = "#2457A6", "#B6501A"
    selection = (f"На рисунках {len(samples):,} измерений. "
                 f"Строк с меткой вне основной статистики: {len(integrated) - len(samples)}")
    selection = selection.replace(",", " ")

    fig, ax = plt.subplots(figsize=(11, 5), layout="constrained")
    ax.scatter(times, column(values, "observed_hz"), s=10, color=blue,
               linewidths=0, label="Наблюдение")
    ax.scatter(times, column(values, "computed_hz"), s=3, color=orange,
               linewidths=0, label="Модель по численной орбите")
    ax.set(title="Двусторонний доплер", xlabel=xlabel, ylabel="Доплер, Гц")
    ax.legend()
    fig.suptitle(selection, fontsize=10)
    save(fig, [ax], output, "01_doppler_observed_computed.png")

    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True, layout="constrained")
    for ax, rows, title in (
        (axes[0], values, "Невязка на численной орбите"),
        (axes[1], spk, "Невязка на орбите из SPK"),
    ):
        for station, indices in subsets.items():
            ax.scatter([times[i] for i in indices], [rows[i]["residual_hz"] for i in indices],
                       s=5, linewidths=0, alpha=0.6, label=f"DSS-{station}")
        ax.axhline(0, color="#555555", linewidth=0.8)
        ax.set(title=title, ylabel="Наблюдение − модель, Гц")
    axes[0].legend(ncol=min(len(stations), 5), markerscale=2)
    axes[1].set_xlabel(xlabel)
    save(fig, axes, output, "02_doppler_residuals.png")

    fig, ax = plt.subplots(figsize=(11, 5), layout="constrained")
    for rows, shift, color, label in (
        (values, -0.19, blue, "Численная орбита"),
        (spk, 0.19, orange, "Орбита из SPK"),
    ):
        rms = [math.sqrt(math.fsum(rows[i]["residual_hz"] ** 2 for i in indices) / len(indices))
               for indices in subsets.values()]
        bars = ax.bar([i + shift for i in range(len(stations))], rms, width=0.38, color=color,
                      label=label)
        ax.bar_label(bars, fmt="%.3f", padding=3, fontsize=9)
    ax.set_xticks(range(len(stations)), [f"DSS-{s}\nn = {len(subsets[s])}" for s in stations])
    ax.set(title="RMS невязок по принимающим станциям", ylabel="RMS, Гц")
    ax.margins(y=0.18)
    ax.legend()
    save(fig, [ax], output, "03_doppler_rms_by_station.png")

    fig, ax = plt.subplots(figsize=(11, 5), layout="constrained")
    slopes = [left["computed_hz"] - right["computed_hz"] for left, right in samples]
    ax.scatter(times, slopes, color="#187A69", s=5, alpha=0.65, linewidths=0)
    ax.axhline(0, color="#555555", linewidth=0.8)
    ax.set(title="Влияние выбранной орбиты на расчёт доплера", xlabel=xlabel,
           ylabel="Модель на численной орбите − модель на SPK, Гц")
    save(fig, [ax], output, "04_doppler_difference_between_orbits.png")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    for ax, rows, color, title in (
        (axes[0], values, blue, "Численная орбита"),
        (axes[1], spk, orange, "Орбита из SPK"),
    ):
        residuals = column(rows, "residual_hz")
        ax.hist(residuals, bins=55, color=color, alpha=0.85)
        ax.axvline(0, color="#555555", linewidth=0.8)
        ax.axvline(math.fsum(residuals) / len(residuals), color="black", linestyle="--",
                   label="Средняя невязка")
        ax.set(title=title, xlabel="Наблюдение − модель, Гц", ylabel="Число измерений")
        ax.legend()
    fig.suptitle("Распределения невязок на своих шкалах")
    save(fig, axes, output, "05_doppler_residual_distribution.png")


def main():
    """Читает обе таблицы без изменения исходных данных и сохраняет графики."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("integrated", type=Path, help="doppler.csv по численной орбите")
    parser.add_argument("reference", type=Path, help="doppler.csv по SPK")
    parser.add_argument("output", type=Path, help="каталог с рисунками")
    args = parser.parse_args()
    draw(read_results(args.integrated), read_results(args.reference), args.output)


if __name__ == "__main__":
    main()
