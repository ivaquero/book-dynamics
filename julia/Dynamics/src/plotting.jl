# 相图绘制原语

"""线性系统导数 `du/dt = [[a b],[c d]] u`，`p = (a=, b=, c=, d=)`。
u 可为标量点 (x, y)，也可为网格矩阵元组 (X, Y)（逐元素广播）。"""
function derivatives(u, p, t=0.0)
    x, y = u
    return [p.a * x + p.b * y, p.c * x + p.d * y]
end

"""FHN 零倾斜线：`W = V(1−V)(V−θ)`、`w = γV`，与 python `fhn_nullclines` 一致。"""
fhn_nullclines(V; theta=DEFAULT_PARAMS.fhn_nullclines.theta,
    gamma_slope=DEFAULT_PARAMS.fhn_nullclines.gamma_slope) =
    (V .* (1 .- V) .* (V .- theta), gamma_slope .* V)

"""生成向量场网格。xy_range = (xmin, xmax, ymin, ymax)，返回 (X, Y) 矩阵，
与 np.meshgrid(..., indexing="xy") 一致。"""
function gen_mesh(xy_range, n_points)
    xs = [range(xy_range[1], xy_range[2]; length=n_points)...]
    ys = [range(xy_range[3], xy_range[4]; length=n_points)...]
    X = repeat(permutedims(xs), n_points, 1)
    Y = repeat(ys, 1, n_points)
    return X, Y
end

"""归一化向量场 + 按模长着色
`color` 给单色（覆盖着色），否则按 |V| 走 jet 色图。"""
function vector_field!(ax, X, Y, U, V; color=nothing, kw...)
    M = hypot.(U, V)
    M = ifelse.(M .== 0, one.(M), M)
    c = color === nothing ? vec(M) : color
    arrows2d!(ax, vec(X), vec(Y), vec(U ./ M), vec(V ./ M);
        normalize=true, color=c, colormap=:jet, kw...)
    return ax
end

"""等间隔采样轨迹点，返回 (xs, ys, idx)"""
function pillar(x, y, v)
    idx = [(i - 1) * v + 1 for i in 1:100]
    return x[idx], y[idx], Float64.(idx)
end

"""轨迹 + 随时间变粗的采样箭头"""
function pillars!(ax, x, y, v; color=:blue)
    xs, ys, t = pillar(x, y, v)
    lines!(ax, x, y; color)
    for i in eachindex(xs, ys, t)
        i == lastindex(t) && break
        arrows2d!(ax, [xs[i]], [ys[i]], [xs[i+1] - xs[i]], [ys[i+1] - ys[i]];
            normalize=false, color, shaftwidth=0.2 + 2.3 * t[i] / t[end])
    end
    return ax
end

"""参数轴上的流动箭头"""
function arrows_param!(ax, param, X_list, func; color=:black, kw...)
    vlines!(ax, [param], minimum(X_list) - 1, maximum(X_list) + 1; color)
    for x in X_list
        arrows2d!(ax, [param], [x], [0.0], [func(x, param)]; normalize=false, color, kw...)
    end
    return ax
end

"""给定 r 处的流动箭头"""
function arrows_with_r!(ax, r_val, X_list, func, func_args...; color=:black, kw...)
    vlines!(ax, [r_val], minimum(X_list) - 1, maximum(X_list) + 1; color)
    for x in X_list
        arrows2d!(ax, [r_val], [x], [0.0], [func(x, func_args..., r_val)];
            normalize=false, color, kw...)
    end
    return ax
end

"""线性系统相图底板：归一化向量场、坐标轴与统一坐标范围。
`mesh_n` 控制场线密度（默认 9×9，箭头醒目、不堆叠）。"""
function base_panel!(ax, coefs; field_color="#4c72b0", mesh_n=9)
    ax.xgridvisible = false
    ax.ygridvisible = false
    X, Y = gen_mesh((-3.5, 3.5, -3.5, 3.5), mesh_n)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    u, v = derivatives((X, Y), p)
    vector_field!(ax, X, Y, u, v; color=field_color,
        shaftwidth=0.9, tipwidth=2.8, tiplength=5.2)
    hlines!(ax, [0.0]; color=:black, linewidth=0.6)
    vlines!(ax, [0.0]; color=:black, linewidth=0.6)
    text!(ax, 3.45, 0.05; text="x", align=(:right, :bottom), fontsize=11)
    text!(ax, 0.1, 3.45; text="y", align=(:left, :top), fontsize=11)
    ax.xticks = -3:3
    ax.yticks = -3:3
    xlims!(ax, -3.5, 3.5)
    ylims!(ax, -3.5, 3.5)
    return ax
end

"""在轨迹线的 `at` 分位处放置沿时间增大方向的切向小箭头（数据坐标）。"""
function trajectory_arrows!(ax, xs, ys; at=(0.35, 0.7), color=:black,
        len=0.85, shaftwidth=1.2, tipwidth=3.2, tiplength=5.0)
    for f in at
        i = clamp(Int(round(f * length(xs))), 2, length(xs) - 1)
        dx, dy = xs[i+1] - xs[i-1], ys[i+1] - ys[i-1]
        l = max(hypot(dx, dy), 1e-12)
        arrows2d!(ax, [xs[i]], [ys[i]], [dx / l * len], [dy / l * len];
            normalize=false, color, shaftwidth, tipwidth, tiplength)
    end
    return ax
end

"""过原点特征方向线 + 两半射线中点处的流动箭头（`sense=+1` 离开原点，`-1` 指向原点）。"""
function eigen_ray!(ax, vertical; color, sense=+1, linewidth=0.9)
    R = 3.5
    xs, ys = vertical ? ([0.0, 0.0], [-R, R]) : ([-R, R], [0.0, 0.0])
    lines!(ax, xs, ys; color, linewidth)
    for s in (+1, -1)
        ox = vertical ? 0.0 : s * R * 0.55
        oy = vertical ? s * R * 0.55 : 0.0
        dx = vertical ? 0.0 : Float64(sense * s)
        dy = vertical ? Float64(sense * s) : 0.0
        arrows2d!(ax, [ox], [oy], [dx * 0.85], [dy * 0.85]; normalize=false,
            color, shaftwidth=1.2, tipwidth=3.2, tiplength=5.0)
    end
    return ax
end

"""多面板图的面板标签（a / b / c），置于 `fig[1, i]`。"""
function panel_label!(fig, i, s)
    Label(fig[1, i]; text=s, fontsize=17, font=:bold, tellwidth=false,
        halign=:left, valign=:bottom)
    return fig
end
