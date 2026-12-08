"""全书脚本共用的绘图样式与输出约定。

约定：图一律写到 ``images/chNN/<name>.<ext>``，默认矢量格式；
``BOOK_HEADLESS=1`` 时跳过 ``plt.show()``，便于批量重绘与 CI。
"""

import os
from pathlib import Path

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent.parent
IMAGE_DIR = ROOT / "images"

RC = {
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "axes.linewidth": 0.8,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "grid.linewidth": 0.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
    "legend.frameon": False,
    "lines.linewidth": 1.2,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
}


def use_book_style():
    """把 rcParams 设为本书统一样式，在创建 figure 之前调用。"""
    plt.rcParams.update(RC)


def figure_path(name, chapter, fmt="svg"):
    """返回 ``images/chNN/<name>.<fmt>``，父目录不存在时自动创建。

    ``chapter`` 接受 ``16``、``"16"`` 或 ``"ch16"``。
    """
    tag = f"ch{int(str(chapter).removeprefix('ch')):02d}"
    out = IMAGE_DIR / tag / f"{name}.{fmt}"
    out.parent.mkdir(parents=True, exist_ok=True)
    return out


def save(fig, name, chapter, fmt="svg", show=True):
    """保存图片并按 ``BOOK_HEADLESS`` 决定是否弹窗显示。"""
    path = figure_path(name, chapter, fmt)
    fig.savefig(path)
    if show and not os.environ.get("BOOK_HEADLESS"):
        plt.show()
    else:
        plt.close(fig)
    return path
