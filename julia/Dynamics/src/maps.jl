# 一维/二维映射工具

"""蛛网图的迭代序列，长度 `steps`（含初始点）。"""
function cobweb_points(x_init, r, steps)
    X = Float64[x_init]
    for _ in 1:(steps - 1)
        push!(X, logistic_map(X[end], r))
    end
    return X
end

"""二维映射迭代。`f(state, p)` 返回下一状态 `(xn, yn)`。"""
function iterate_map_2d(f, x0, n_steps, p::NamedTuple=NamedTuple())
    X, Y = Float64[], Float64[]
    state = (Float64(x0[1]), Float64(x0[2]))
    for _ in 1:n_steps
        xn, yn = f(state, p)
        push!(X, xn)
        push!(Y, yn)
        state = (xn, yn)
    end
    return X, Y
end

"""蛛网图数据：`(T_series, X_series, T_curve, X_curve)`，对应 python prepare_cobweb_data。"""
function prepare_cobweb_data(r=4.0, x_init=0.01, steps=50, t_resolution=0.001)
    T_series = collect(0:(steps - 1))
    X_series = cobweb_points(x_init, r, steps)
    # np.arange(0, 1, 0.001) 恰好 1000 点，不含右端点
    T_curve = [t_resolution * i for i in 0:(round(Int, 1 / t_resolution) - 1)]
    X_curve = [logistic_map(t, r) for t in T_curve]
    return T_series, X_series, T_curve, X_curve
end

"""Hénon 映射的 Lyapunov 指数（QR 分解法），与 python 侧逐次归一化顺序一致。"""
function compute_henon_lyapunov_exponents(a=1.2, b=0.4, iterations=490,
                                          initial_x=0.0, initial_y=0.0)
    x, y = Float64(initial_x), Float64(initial_y)
    u1, u2 = (1.0, 0.0), (0.0, 1.0)
    sum1, sum2 = 0.0, 0.0
    par = (a=a, b=b)
    for _ in 1:iterations
        xn, yn = henon((x, y), par)
        j11, j12, j21, j22 = -2 * a * x, 1.0, b, 0.0
        v1 = (j11 * u1[1] + j12 * u1[2], j21 * u1[1] + j22 * u1[2])
        v2 = (j11 * u2[1] + j12 * u2[2], j21 * u2[1] + j22 * u2[2])
        n1 = hypot(v1[1], v1[2])
        u1 = (v1[1] / n1, v1[2] / n1)
        dot = v2[1] * u1[1] + v2[2] * u1[2]
        w2 = (v2[1] - dot * u1[1], v2[2] - dot * u1[2])
        n2 = hypot(w2[1], w2[2])
        u2 = (w2[1] / n2, w2[2] / n2)
        sum1 += log(n1)
        sum2 += log(n2)
        x, y = xn, yn
    end
    return sum1 / iterations, sum2 / iterations
end
