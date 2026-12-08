# 分形集合生成器

"""Mandelbrot / Julia 集合的逃逸计数网格，返回 `(X, Y, Q)`。
Q[j, i] 对应 X[i] + Y[j]·im，与 python `meshgrid(X, Y*1j)` 一致。
python 侧不检查 |z|>2，而是等待复数溢出，因此最少也要约 10 次才停止计数；
这里用 `isfinite(abs(z))` 复现同一规则。"""
function complex_set(num_iter::Integer, n_points::Integer, X0; fractal="Mandelbrot")
    xs = [X0[1] + (X0[2] - X0[1]) * i / (n_points - 1) for i in 0:(n_points - 1)]
    ys = [X0[3] + (X0[4] - X0[3]) * j / (n_points - 1) for j in 0:(n_points - 1)]
    Q = zeros(Float64, n_points, n_points)
    julia_const = complex(-0.835, -0.2321)
    for j in 1:n_points, i in 1:n_points
        c = complex(xs[i], ys[j])
        z = c
        for _ in 1:num_iter
            isfinite(abs(z)) || break
            Q[j, i] += 1
            z = fractal == "Julia" ? z^2 + julia_const : z^2 + c
        end
    end
    return xs, ys, Q
end

"""Julia 集合：`J[ix, iy] = 迭代次数 / max_iter`，对应 python julia_set。"""
function julia_set(C; x_res=200, y_res=200, xmin=-1.5, xmax=1.5,
                   ymin=-1.5, ymax=1.5, z_abs_max=10, max_iter=1000)
    J = zeros(Float64, x_res, y_res)
    width, height = xmax - xmin, ymax - ymin
    for ix in 1:x_res, iy in 1:y_res
        z = complex((ix - 1) / x_res * width + xmin,
                    (iy - 1) / y_res * height + ymin)
        iteration = 0
        while abs(z) <= z_abs_max && iteration < max_iter
            z = z^2 + C
            iteration += 1
        end
        J[ix, iy] = iteration / max_iter
    end
    return J
end
