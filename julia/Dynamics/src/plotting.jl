# 相图绘制原语（对应 python/dynamics/plotting.py，纯计算部分 + Makie 绘图）。

"""线性系统导数 `du/dt = [[a b],[c d]] u`，`p = (a=, b=, c=, d=)`。
u 可为标量点 (x, y)，也可为网格矩阵元组 (X, Y)（逐元素广播）。"""
function derivatives(u, p, t=0.0)
    x, y = u
    return [p.a * x + p.b * y, p.c * x + p.d * y]
end

"""FHN 零倾斜线：`W = V(1−V)(V−θ)`、`w = γV`，与 python `fhn_nullclines` 一致。"""
fhn_nullclines(V; theta=0.1, gamma_slope=2.0) =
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

"""归一化向量场 + 按模长着色（对应 python vector_field 的 quiver+cmap=jet）。
`color` 给单色（覆盖着色），否则按 |V| 走 jet 色图。"""
function vector_field!(ax, X, Y, U, V; color=nothing, kw...)
    M = hypot.(U, V)
    M = ifelse.(M .== 0, one.(M), M)
    c = color === nothing ? vec(M) : color
    arrows2d!(ax, vec(X), vec(Y), vec(U ./ M), vec(V ./ M);
              normalize=true, color=c, colormap=:jet, kw...)
    return ax
end

"""等间隔采样轨迹点，返回 (xs, ys, idx)（对应 python/dynamics/bifurcations.py:pillar）。"""
function pillar(x, y, v)
    idx = [(i - 1) * v + 1 for i in 1:100]
    return x[idx], y[idx], Float64.(idx)
end

"""轨迹 + 随时间变粗的采样箭头（python 侧 quiver(lw=time) 的 Makie 替身）。"""
function pillars!(ax, x, y, v; color=:blue)
    xs, ys, t = pillar(x, y, v)
    lines!(ax, x, y; color)
    n = length(xs)
    for i in 1:(n - 1)
        arrows2d!(ax, [xs[i]], [ys[i]], [xs[i + 1] - xs[i]], [ys[i + 1] - ys[i]];
                  normalize=false, color, shaftwidth=0.2 + 2.3 * t[i] / t[n])
    end
    return ax
end

"""参数轴上的流动箭头（对应 python/dynamics/bifurcations.py:arrows_param）。"""
function arrows_param!(ax, param, X_list, func; color=:black, kw...)
    vlines!(ax, [param], minimum(X_list) - 1, maximum(X_list) + 1; color)
    for x in X_list
        arrows2d!(ax, [param], [x], [0.0], [func(x, param)]; normalize=false, color, kw...)
    end
    return ax
end

"""给定 r 处的流动箭头（对应 python/dynamics/plotting.py:arrows_with_r）。"""
function arrows_with_r!(ax, r_val, X_list, func, func_args...; color=:black, kw...)
    vlines!(ax, [r_val], minimum(X_list) - 1, maximum(X_list) + 1; color)
    for x in X_list
        arrows2d!(ax, [r_val], [x], [0.0], [func(x, func_args..., r_val)];
                  normalize=false, color, kw...)
    end
    return ax
end
