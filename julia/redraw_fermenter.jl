# 矢量复刻发酵罐示意图
# 保持原图全部标注与相对位置：罐体、搅拌轴与桨叶、夹套、电机、
# 曝气口、排气口、酸碱/营养入口、传感器、水夹套、产品出口。

using CairoMakie
using Dynamics

"""生成圆角矩形的轮廓点（逆时针）。"""
function rounded_rect(x, y, w, h, r; n=10)
    pts = Point2f[]
    for (cx, cy, a0) in ((x+w-r, y+h-r, 0.0), (x+r, y+h-r, π/2),
                         (x+r, y+r, π), (x+w-r, y+r, 3π/2))
        for k in 0:n
            a = a0 + (π / 2) * k / n
            push!(pts, Point2f(cx + r * cos(a), cy + r * sin(a)))
        end
    end
    return pts
end

function arc_points(cx, cy, rx, ry, a0, a1; n=40)
    return [Point2f(cx + rx * cos(a0 + (a1 - a0) * k / n),
                    cy + ry * sin(a0 + (a1 - a0) * k / n)) for k in 0:n]
end

function main()
    book_theme!()
    fig = Figure(size=(640, 456))
    ax = Axis(fig[1, 1]; limits=(0, 10, 0, 7.1), aspect=DataAspect())
    hidedecorations!(ax)

    # 罐体（黄色主容器）
    poly!(ax, rounded_rect(3.3, 1.2, 3.5, 4.2, 0.45);
          color="#F5D98B", strokecolor="#B8860B", strokewidth=1.5)
    # 罐顶圆盖
    lines!(ax, arc_points(5.05, 5.4, 1.75, 0.45, 0, π);
           color="#B8860B", linewidth=1.5)

    # 电机（顶部方块）与轴心
    poly!(ax, rounded_rect(4.6, 6.35, 0.85, 0.55, 0.02);
          color="#E8E0D0", strokecolor="#555555", strokewidth=1.2)
    scatter!(ax, [5.02], [6.62]; markersize=7, color="#222222")

    # 搅拌轴
    lines!(ax, [5.02, 5.02], [6.35, 1.9]; color="#5A6B7A", linewidth=2.2)

    # 搅拌桨叶（3×3 紫色方块）
    for yy in (2.4, 3.1, 3.8), xx in (4.15, 5.0, 5.85)
        poly!(ax, rounded_rect(xx - 0.13, yy - 0.13, 0.26, 0.26, 0.01);
              color="#9B4F96", strokecolor="#6A3068", strokewidth=0.6)
    end

    # 水夹套（罐体两侧浅蓝轮廓）
    poly!(ax, rounded_rect(3.0, 1.3, 4.1, 3.9, 0.4);
          color=(:transparent, 0), strokecolor="#6FA8C7", strokewidth=3)

    # 曝气管（右侧红色管）
    lines!(ax, [6.1, 6.1], [1.9, 5.0]; color="#B22222", linewidth=2)
    lines!(ax, [6.1, 6.6], [5.0, 5.0]; color="#B22222", linewidth=2)
    scatter!(ax, [6.6], [5.0]; markersize=10, color="#B22222")

    # 底部产品出口
    poly!(ax, rounded_rect(4.75, 0.95, 0.55, 0.3, 0.01);
          color="#F5D98B", strokecolor="#B8860B", strokewidth=1)
    lines!(ax, [5.02, 5.02], [0.95, 0.6]; color="#555555", linewidth=1.5)
    lines!(ax, [4.8, 5.25], [0.6, 0.6]; color="#555555", linewidth=2)

    # 标注（带引线的文字框）
    function label(text, xy, xytext, boxcolor; align=(:left, :center))
        lines!(ax, [Point2f(xytext...), Point2f(xy...)]; color="#333333", linewidth=0.8)
        lines_text = split(text, "\n")
        w = 0.115 * maximum(length, lines_text) + 0.18
        h = 0.24 * length(lines_text)
        x0 = align[1] == :left ? xytext[1] - 0.04 : xytext[1] - w / 2
        poly!(ax, rounded_rect(x0, xytext[2] - h / 2, w, h, 0.04);
              color=(boxcolor, 0.85), strokecolor=:transparent)
        text!(ax, xytext...; text, fontsize=9, align, color="#222222")
    end

    label("Motor", (5.45, 6.62), (7.3, 6.62), "#F5E6C8")
    label("Aerator", (6.6, 5.0), (7.3, 5.6), "#F0D8E0")
    label("Exhaust outlet", (6.55, 5.2), (7.4, 4.4), "#F5E6C8")
    label("Acid / base inlet", (3.9, 5.3), (2.0, 6.1), "#F5E6C8")
    label("Nutrient inlet", (3.7, 5.0), (1.9, 5.1), "#F5E6C8")
    label("Stirring paddles", (5.85, 3.1), (7.3, 3.1), "#F0D8E0")
    label("Sensor / probe\n(pH, O2, heat, etc.)", (3.3, 3.1), (1.6, 2.6), "#DDEBD8")
    label("Water jacket", (3.0, 1.5), (1.6, 1.1), "#D8E8F0")
    label("Product outlet", (5.25, 0.65), (7.3, 0.65), "#F5E6C8")

    out = Dynamics.save(fig, "fermenter")
    println("生成 ", basename(out))
end

main()
