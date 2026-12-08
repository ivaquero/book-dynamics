import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import ArtistAnimation
from scipy.integrate import solve_ivp

from .dynamics.bifurcations import snic
from .dynamics.plot_style import use_book_style


def main():
    use_book_style()
    my_images = []
    t_span = [0, 200]
    t = np.arange(0, 200, 0.01)
    x0 = [0.5, 0]

    fig, ax = plt.subplots()

    for mu in np.arange(-3, 1, 0.1):
        sol = solve_ivp(snic, t_span, x0, args=(mu,), dense_output=True)
        X = sol.sol(t).T
        img = ax.plot(X[:, 0], X[:, 1], "r-")
        my_images.append(img)

    _my_anim = ArtistAnimation(
        fig, artists=my_images, interval=100, blit=False, repeat_delay=100
    )

    plt.show()


if __name__ == "__main__":
    main()
