from pathlib import Path
import argparse
import numpy as np
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUTPUT_PATH = ROOT / "figures" / "least_squares.png"
COMPARISON_PATH = ROOT / "figures" / "least_squares_compare.png"

nodes, values = np.loadtxt(DATA_DIR / "least_squares_nodes.txt",
                           skiprows=1, unpack=True)
degrees = np.loadtxt(DATA_DIR / "least_squares.txt", skiprows=1,
                     usecols=0, dtype=int)


def load_curve(degree):
    return np.loadtxt(DATA_DIR / f"least_squares_{degree}_values.txt",
                      skiprows=1, unpack=True)


def plot_panel(ax, degree, x, y):
    ax.plot(x, y, color="steelblue", label="Многочлен МНК")
    ax.scatter(nodes, values, color="red", s=15, label="Исходные данные",
               zorder=3, clip_on=False)
    ax.set_title(rf"$n = {degree}$")
    ax.set_xlim(nodes.min(), nodes.max())
    ax.grid(True, ls="--", alpha=0.5)
    ax.label_outer()


def plot_groups():
    curves = [load_curve(degree) for degree in degrees]
    y_min = min(values.min(), min(y.min() for _, y in curves))
    y_max = max(values.max(), max(y.max() for _, y in curves))
    margin = 0.05 * (y_max - y_min)

    styles = (("steelblue", "--"), ("darkorange", "-."), ("seagreen", ":"))
    for start in range(0, len(degrees), 3):
        group = degrees[start:start + 3]
        fig, ax = plt.subplots(figsize=(9, 5))
        ax.scatter(nodes, values, color="red", s=16, label="Исходные узлы",
                   zorder=4, clip_on=False)
        for degree, (x, y), (color, linestyle) in zip(
            group, curves[start:start + 3], styles
        ):
            ax.plot(x, y, color=color, ls=linestyle, label=rf"$P_{{{degree}}}(x)$")
        ax.set(xlabel="x", ylabel="y", xlim=(nodes.min(), nodes.max()),
               ylim=(y_min - margin, y_max + margin),
               title=f"Аппроксимация методом наименьших квадратов (n = {group[0]}–{group[-1]})")
        ax.grid(True, ls="--", alpha=0.5)
        ax.legend(loc="upper right", ncols=2)
        fig.tight_layout()
        output = OUTPUT_PATH.parent / f"least_squares_compare_{group[0]}_{group[-1]}.png"
        fig.savefig(output, dpi=150)


parser = argparse.ArgumentParser()
parser.add_argument("--grouped", action="store_true")
args = parser.parse_args()
OUTPUT_PATH.parent.mkdir(exist_ok=True)

if args.grouped:
    plot_groups()
    plt.show()
    raise SystemExit(0)

fig, axes = plt.subplots(4, 3, figsize=(12, 10), sharex=True, sharey=True)
comparison, comparison_ax = plt.subplots(figsize=(11, 6))
colors = plt.get_cmap("tab20").colors
colors = colors[::2] + colors[1::2]
for ax, degree, color in zip(axes.flat, degrees, colors):
    x, y = load_curve(degree)
    plot_panel(ax, degree, x, y)
    comparison_ax.plot(x, y, color=color, label=rf"$n = {degree}$")

fig.suptitle("Аппроксимация методом наименьших квадратов")
fig.supxlabel("x", y=0.045)
fig.supylabel("y")
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncols=2, frameon=False)
fig.tight_layout(rect=(0, 0.06, 1, 1))

comparison_ax.scatter(nodes, values, color="red", s=24, label="Исходные данные",
                      zorder=3, clip_on=False)
comparison_ax.set(xlabel="x", ylabel="y", xlim=(nodes.min(), nodes.max()),
                  title="Многочлены МНК всех степеней")
comparison_ax.grid(True, ls="--", alpha=0.5)
comparison_ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1))
comparison.tight_layout()

fig.savefig(OUTPUT_PATH, dpi=150)
comparison.savefig(COMPARISON_PATH, dpi=150)
plt.show()
