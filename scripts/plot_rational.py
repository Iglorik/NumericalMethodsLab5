from pathlib import Path
import argparse
import numpy as np
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

parser = argparse.ArgumentParser()
parser.add_argument("--method", choices=("gauss", "lu"), default="gauss")
args = parser.parse_args()

prefix = "rational_lu" if args.method == "lu" else "rational"
OUTPUT_PATH = ROOT / "figures" / f"{prefix}_values.png"

Y_MIN, Y_MAX = -10, 12

plt.figure(figsize=(10, 5.5))

with (DATA_DIR / f"{prefix}_poles.txt").open() as file:
    next(file)
    poles = [tuple(map(float, row.split())) for row in file if row.strip()]

for degree, color, linestyle in (
    (0, "steelblue", "-"),
    (1, "seagreen", "--"),
    (2, "darkorange", "-."),
):
    x, y = np.loadtxt(
        DATA_DIR / f"{prefix}_{degree}_values.txt", skiprows=1, unpack=True
    )
    # Leave a gap at the pole instead of joining the two branches.
    y = np.where((y >= Y_MIN) & (y <= Y_MAX), y, np.nan)
    for pole_degree, pole in poles:
        if pole_degree == degree:
            index = np.searchsorted(x, pole)
            if 0 < index < len(x):
                y[index] = np.nan
            plt.axvline(pole, color=color, ls=":", lw=1.2,
                        label=rf"Полюс $R_{{{degree},{5 - degree}}}$, $x={pole:.5f}$")
    plt.plot(x, y, color=color, ls=linestyle,
             label=rf"$R_{{{degree},{5 - degree}}}(x)$")

nodes, values = np.loadtxt(DATA_DIR / "rational_nodes.txt", skiprows=1, unpack=True)
plt.scatter(nodes, values, color="red", label="Узлы интерполяции",
            zorder=3, clip_on=False)

plt.xlabel("x")
plt.ylabel("$R(x)$")
plt.title("Рациональная интерполяция (LU)" if args.method == "lu"
          else "Рациональная интерполяция")
plt.grid(True, ls="--", alpha=0.5)
plt.legend()
x_left = nodes.min()
x_right = nodes.max()
plt.xticks(np.round(np.arange(x_left, x_right + 0.05, 0.1), 10))
plt.xlim(x_left, x_right)
plt.ylim(Y_MIN, Y_MAX)

OUTPUT_PATH.parent.mkdir(exist_ok=True)
plt.tight_layout()
plt.savefig(OUTPUT_PATH, dpi=150)
plt.show()
