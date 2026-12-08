import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from sympy import symbols

from .dynamics.bifurcations import logistic, stability
from .dynamics.plot_style import use_book_style


def bifurcation(a_values=None, h_values=None, x_values=None):
    if a_values is None:
        a_values = np.arange(1, 0.1, -0.1)
    if h_values is None:
        h_values = np.arange(1, 0.01, -0.01)
    if x_values is None:
        x_values = np.arange(0.01, 1, 0.01)

    final_xs, final_ys = [], []
    final_x, final_y = [], []
    for a in a_values:
        x_s, y_s = [], []
        x_i, y_i = [], []
        for h in h_values:
            values = logistic(x_values, h, a)
            x_list = [
                x_values[i + 1]
                for i in range(len(values) - 1)
                if (values[i] <= 0 and values[i + 1] >= 0)
                or (values[i] >= 0 and values[i + 1] <= 0)
            ]

            null_points = np.zeros(len(x_list))
            for ind, x in enumerate(x_list):
                if np.sign(logistic(x - 0.02, h, a)) != np.sign(
                    logistic(x + 0.02, h, a)
                ):
                    null_points[ind] = brentq(logistic, x - 0.02, x + 0.02, args=(h, a))
                else:
                    null_points[ind] = x
            for null_point in null_points:
                if stability(null_point, logistic, h, a):
                    x_s.append(h)
                    y_s.append(null_point)
                else:
                    x_i.append(h)
                    y_i.append(null_point)
        final_xs.append(x_s)
        final_ys.append(y_s)
        final_x.append(x_i)
        final_y.append(y_i)
    return final_xs, final_ys, final_x, final_y


X = symbols("X", nonzero=True)


def main():
    use_book_style()
    final_xs, final_ys, final_x, final_y = bifurcation()

    _, ax = plt.subplots()

    ax.scatter(np.concatenate(final_xs), np.concatenate(final_ys), color="g")
    ax.scatter(np.concatenate(final_x), np.concatenate(final_y), color="r")
    plt.show()


if __name__ == "__main__":
    main()
