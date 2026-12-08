# 带捕获 Logistic 模型的平衡点随参数 a 的分支（跨临界分岔）
# 运行（仓库根目录）：julia --project julia/ch04_bif_pitchwork_logistic.jl
# 输出：images/bif-pitchfork-logistic.svg

using CairoMakie
using Dynamics

"""二分法求根，替代 python scipy.optimize.brentq。"""
function bisect(f, lo, hi, args...; tol=1e-12, maxiter=100)
    flo = f(lo, args...)
    for _ in 1:maxiter
        mid = (lo + hi) / 2
        fm = f(mid, args...)
        if abs(fm) < tol || (hi - lo) / 2 < tol
            return mid
        end
        if sign(fm) == sign(flo)
            lo, flo = mid, fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

function bifurcation()
    a_vals = collect(range(1.0, 0.1; length=10))
    h_vals = collect(range(1.0, 0.01; length=100))
    x_vals = collect(range(0.01, 1.0; length=100))
    stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]

    for a in a_vals, h in h_vals
        values = logistic.(x_vals, h, a)
        crossings = [x_vals[i + 1] for i in 1:(length(values) - 1)
                     if (values[i] <= 0 && values[i + 1] >= 0) ||
                        (values[i] >= 0 && values[i + 1] <= 0)]
        for x in crossings
            root = if sign(logistic(x - 0.02, h, a)) != sign(logistic(x + 0.02, h, a))
                bisect(logistic, x - 0.02, x + 0.02, h, a)
            else
                x
            end
            if stability(root, logistic, h, a)
                push!(stable_x, h); push!(stable_y, root)
            else
                push!(unstable_x, h); push!(unstable_y, root)
            end
        end
    end
    return stable_x, stable_y, unstable_x, unstable_y
end

function create_bifurcation_plot()
    sx, sy, ux, uy = bifurcation()
    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="h", ylabel="X")
    scatter!(ax, sx, sy; color=:green, markersize=3)
    scatter!(ax, ux, uy; color=:red, markersize=3)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_bifurcation_plot()
    return fig, Dynamics.save(fig, "bif-pitchfork-logistic")
end

main()
