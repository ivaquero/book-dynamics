import matplotlib.pyplot as plt
import numpy as np

from .dynamics.plot_style import use_book_style
from .dynamics.systems import hamiltonian_fun


def main():
    use_book_style()
    xlist = np.linspace(-10.0, 10.0, 100)
    ylist = np.linspace(-4.0, 4.0, 100)
    X, Y = np.meshgrid(xlist, ylist)
    Z = Y**2 / 2 - 5 * np.cos(X)

    fig = plt.figure()

    ax = fig.add_subplot(121)

    ax.contour(X, Y, Z)
    ax.set(xlabel=r"$θ$", ylabel=r"$ϕ$")

    ax2 = fig.add_subplot(122, projection="3d")

    zs = np.array(
        [hamiltonian_fun(x, y) for x, y in zip(X.flatten(), Y.flatten(), strict=True)]
    )
    Z = zs.reshape(X.shape)

    ax2.plot_surface(X, Y, Z)
    ax2.set(xlabel=r"$θ$", ylabel=r"$ϕ$", zlabel=r"$H(θ, ϕ)$")

    plt.show()


if __name__ == "__main__":
    main()
