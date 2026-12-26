from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT / "data" / "least_squares_errors.txt"
OUTPUT_PATH = ROOT / "figures" / "least_squares_errors.png"

degrees, errors, is_best = np.loadtxt(DATA_PATH, skiprows=1, unpack=True)
best = is_best == 1

plt.figure(figsize=(9, 5))
plt.plot(degrees, errors, color="steelblue", marker="o")
plt.scatter(degrees[best], errors[best], color="red", zorder=3,
            label=f"Минимум при n = {int(degrees[best][0])}")
plt.xlabel("Степень многочлена")
plt.ylabel("Сумма квадратов отклонений")
plt.title("Ошибка МНК на исходных узлах")
plt.xticks(degrees)
plt.yscale("log")
plt.grid(True, ls="--", alpha=0.5)
plt.legend()

OUTPUT_PATH.parent.mkdir(exist_ok=True)
plt.tight_layout()
plt.savefig(OUTPUT_PATH, dpi=150)
plt.show()
