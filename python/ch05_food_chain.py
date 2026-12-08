import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from .dynamics.plot_style import use_book_style
from .dynamics.systems import food_chain


def main():
    use_book_style()
    _a1, _a2 = 5, 0.1
    _b1, _b2 = 3, 2
    _d1, _d2 = 0.4, 0.01

    t_span = [0, 400]
    t = np.linspace(t_span[0], t_span[1], 1000)
    z0 = [1, 0.5, 8]

    fig = plt.figure()
    ax = fig.add_subplot(121)

    sol = solve_ivp(food_chain, t_span, z0, dense_output=True)
    X = sol.sol(t).T
    x, y, z = X[:, 0], X[:, 1], X[:, 2]
    ax.plot(t, x, label="Plant")
    ax.plot(t, y, label="Herbivoor")
    ax.plot(t, z, label="Carnivoor")
    ax.set(xlabel="Time", ylabel="Population")
    ax.legend(loc="right")

    ax2 = fig.add_subplot(122, projection="3d")
    ax2.plot(x, y, z)

    plt.show()


if __name__ == "__main__":
    main()
