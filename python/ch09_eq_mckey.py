from functools import partial

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation

from .dynamics.integrators import euler_delay
from .dynamics.plot_style import use_book_style
from .dynamics.plotting import make_multi_traj_anim
from .dynamics.systems import mckey_glass

ts = np.arange(0, 10, 0.01)
τ = 0.2
n_list = np.arange(1, 10, 1)
L, Vmax = 6, 16


# thin wrapper removed; use `euler_delay` directly in `animate`


def compute_trajs_for_param(n):
    func = partial(mckey_glass, n=n)
    X = euler_delay(func, 2, 0.01, len(ts), τ, history_value=0.5)
    # euler_delay returns 1D array; convert to 2D column so plotting helper can index [:,0]
    return [np.column_stack((ts, X))]


def main():
    use_book_style()
    fig, ax = plt.subplots()

    animate = make_multi_traj_anim(
        ax,
        compute_trajs_for_param,
        xlim=(0, 10),
        ylim=(0, 4),
        xlabel="time",
        ylabel="X",
    )

    anim = FuncAnimation(fig, animate, frames=n_list, interval=200)  # noqa: F841
    plt.show()


if __name__ == "__main__":
    main()
