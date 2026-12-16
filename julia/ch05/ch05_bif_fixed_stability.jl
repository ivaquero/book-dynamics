# 势能图像类比：山顶（不稳定）小球被推离，谷底（稳定）小球被吸引回来
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_fixed_stability.jl
# 输出：images/bif-fixed-stability.png

using CairoMakie
using Dynamics

function schematic_axis(W, H)
    fig = Figure(size=(W, H); backgroundcolor=:transparent, figure_padding=0)
    ax = Axis(fig[1, 1]; backgroundcolor=:transparent,
        limits=(0, W, 0, H), aspect=DataAspect(),
        xgridvisible=false, ygridvisible=false,
        xticksvisible=false, yticksvisible=false,
        xticklabelsvisible=false, yticklabelsvisible=false,
        xlabelvisible=false, ylabelvisible=false,
        leftspinevisible=false, rightspinevisible=false,
        topspinevisible=false, bottomspinevisible=false)
    ax.xminorticksvisible[] = false
    ax.yminorticksvisible[] = false
    return fig, ax
end

# 渐细的实心箭头（蓝色）
function filled_arrow!(ax, tail, tip; color="#00adee", headlen=46.0,
    headwidth=31.0, tailw=4.0, basew=8.0)
    d = tip .- tail
    u = d ./ hypot(d[1], d[2])
    n = (-u[2], u[1])
    base = tip .- headlen .* u
    pts = [tail .+ (tailw / 2) .* n, base .+ (basew / 2) .* n,
        base .+ (headwidth / 2) .* n, tip,
        base .- (headwidth / 2) .* n, base .- (basew / 2) .* n,
        tail .- (tailw / 2) .* n]
    poly!(ax, Point2f.(pts); color=color)
end

function create_stability_plot()
    W, H = 912, 272
    fig, ax = schematic_axis(W, H)
    Y(y) = H - y
    C_DARK, C_GREEN = "#231f20", "#00a551"

    # 左侧：山顶（不稳定），小球在顶部，箭头向外指
    hill = [(85, 237), (95, 208), (105, 183), (115, 163), (125, 146),
        (135, 131), (145, 118), (155, 106), (165, 95), (175, 86),
        (185, 78), (195, 72), (205, 66), (215, 62), (225, 60), (235, 59),
        (245, 60), (255, 63), (265, 67), (275, 72), (285, 78), (295, 85),
        (305, 93), (315, 102), (325, 112), (335, 123), (345, 135),
        (355, 149), (365, 164), (375, 181), (385, 201), (395, 228),
        (401, 241)]
    lines!(ax, first.(hill), Y.(last.(hill)); color=C_DARK, linewidth=4.4)
    scatter!(ax, [Point2f(235, Y(40.6))]; color=C_GREEN, markersize=58)
    filled_arrow!(ax, [173, Y(55)], [93, Y(142)])
    filled_arrow!(ax, [296, Y(58)], [382, Y(140)])

    # 右侧：谷底（稳定），小球在底部，箭头向内指
    valley = [(525, 31), (535, 68), (545, 103), (555, 132), (565, 156),
        (575, 176), (585, 193), (595, 208), (605, 220), (615, 229),
        (625, 237), (635, 244), (645, 248), (655, 251), (665, 253),
        (675, 253), (685, 252), (695, 250), (705, 246), (715, 241),
        (725, 234), (735, 226), (745, 216), (755, 204), (765, 190),
        (775, 174), (785, 156), (795, 136), (805, 113), (815, 87),
        (825, 57), (835, 28)]
    scatter!(ax, [Point2f(673.5, Y(232.7))]; color=C_GREEN, markersize=58)
    lines!(ax, first.(valley), Y.(last.(valley)); color=C_DARK,
        linewidth=4.4)
    filled_arrow!(ax, [581, Y(94)], [625, Y(195)])
    filled_arrow!(ax, [772, Y(94)], [730, Y(190)])
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_stability_plot()
    return fig, Dynamics.save(fig, "bif-fixed-stability")
end

main()
