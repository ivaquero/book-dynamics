"""矢量复刻发酵罐示意图（原 images/fermenter.png 无脚本源）。

保持原图的全部标注与相对位置：罐体、搅拌轴与桨叶、夹套、电机、
曝气口、排气口、酸碱/营养入口、传感器、水夹套、产品出口。
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle, FancyBboxPatch, Rectangle

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "images" / "fermenter.svg"

fig, ax = plt.subplots(figsize=(6.4, 4.56))
ax.set_xlim(0, 10)
ax.set_ylim(0, 7.1)
ax.axis("off")

# 罐体（黄色主容器）
tank = FancyBboxPatch(
    (3.3, 1.2),
    3.5,
    4.2,
    boxstyle="round,pad=0.02,rounding_size=0.45",
    facecolor="#F5D98B",
    edgecolor="#B8860B",
    lw=1.5,
)
ax.add_patch(tank)
# 罐顶圆盖
ax.add_patch(Arc((5.05, 5.4), 3.5, 0.9, theta1=0, theta2=180, color="#B8860B", lw=1.5))

# 电机（顶部方块）
ax.add_patch(
    Rectangle((4.6, 6.35), 0.85, 0.55, facecolor="#E8E0D0", edgecolor="#555", lw=1.2)
)
ax.add_patch(Circle((5.02, 6.62), 0.07, color="#222"))

# 搅拌轴
ax.plot([5.02, 5.02], [6.35, 1.9], color="#5A6B7A", lw=2.2)

# 搅拌桨叶（3x3 紫色方块）
for yy in (2.4, 3.1, 3.8):
    for xx in (4.15, 5.0, 5.85):
        ax.add_patch(
            Rectangle(
                (xx - 0.13, yy - 0.13),
                0.26,
                0.26,
                facecolor="#9B4F96",
                edgecolor="#6A3068",
                lw=0.6,
            )
        )

# 水夹套（罐体两侧浅蓝弧形）
ax.add_patch(
    FancyBboxPatch(
        (3.0, 1.3),
        4.1,
        3.9,
        boxstyle="round,pad=0.02,rounding_size=0.4",
        facecolor="none",
        edgecolor="#6FA8C7",
        lw=3,
    )
)

# 曝气管（右侧红色管）
ax.plot([6.1, 6.1], [1.9, 5.0], color="#B22222", lw=2)
ax.plot([6.1, 6.6], [5.0, 5.0], color="#B22222", lw=2)
ax.plot(6.6, 5.0, marker="o", color="#B22222", ms=5)

# 底部产品出口
ax.add_patch(
    Rectangle((4.75, 0.95), 0.55, 0.3, facecolor="#F5D98B", edgecolor="#B8860B", lw=1)
)
ax.plot([5.02, 5.02], [0.95, 0.6], color="#555", lw=1.5)
ax.plot([4.8, 5.25], [0.6, 0.6], color="#555", lw=2)


# --- 标注（带箭头的引线）---
def label(text, xy, xytext, boxcolor, ha="left", va="center"):
    ax.annotate(
        text,
        xy=xy,
        xytext=xytext,
        fontsize=9,
        ha=ha,
        va=va,
        bbox={
            "boxstyle": "round,pad=0.25",
            "fc": boxcolor,
            "ec": "none",
            "alpha": 0.85,
        },
        arrowprops={"arrowstyle": "-", "color": "#333", "lw": 0.8},
    )


label("Motor", (5.45, 6.62), (7.3, 6.62), "#F5E6C8")
label("Aerator", (6.6, 5.0), (7.3, 5.6), "#F0D8E0")
label("Exhaust outlet", (6.55, 5.2), (7.4, 4.4), "#F5E6C8")
label("Acid / base inlet", (3.9, 5.3), (2.0, 6.1), "#F5E6C8", ha="left")
label("Nutrient inlet", (3.7, 5.0), (1.9, 5.1), "#F5E6C8", ha="left")
label("Stirring paddles", (5.85, 3.1), (7.3, 3.1), "#F0D8E0")
label(
    "Sensor / probe\n(pH, O2, heat, etc.)", (3.3, 3.1), (1.6, 2.6), "#DDEBD8", ha="left"
)
label("Water jacket", (3.0, 1.5), (1.6, 1.1), "#D8E8F0", ha="left")
label("Product outlet", (5.25, 0.65), (7.3, 0.65), "#F5E6C8")

fig.savefig(OUT, format="svg", bbox_inches="tight", facecolor="white")
plt.close(fig)
print(f"生成 {OUT.relative_to(ROOT)}")
