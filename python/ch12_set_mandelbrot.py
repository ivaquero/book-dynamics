import matplotlib.pyplot as plt

from .dynamics.fractals import complex_set
from .dynamics.plot_style import use_book_style


def main():
    use_book_style()
    num_iter = 50
    n_points = 1000
    X0 = [-2, 2, -2, 2]

    X, Y, Q = complex_set(num_iter, n_points, X0, "Mandelbrot")

    _, ax = plt.subplots()
    ax.pcolormesh(X, Y, Q, cmap="Greys")
    ax.axis("equal")
    plt.show()


if __name__ == "__main__":
    main()
