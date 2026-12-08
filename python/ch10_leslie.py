import numpy as np
from numpy.linalg import matrix_power

from .dynamics.plot_style import use_book_style


def main():
    use_book_style()
    L = np.array([[0, 3, 1], [0.3, 0, 0], [0, 0.5, 0]])
    X0 = np.array([[1000], [2000], [3000]])
    X_50 = matrix_power(L, 50) @ X0
    X_50 = X_50.round()

    print(f"X(50) = {X_50}")
    # X(50) = [[15696.] [ 4604.] [ 2249.]]


if __name__ == "__main__":
    main()
