# 舆论模型的平衡点分支（音叉分岔）
# 运行（仓库根目录）：julia --project julia/ch04_bif_pitchwork_opinion.jl
# 输出：images/bif-pitchfork-opinion.svg

using CairoMakie
using Dynamics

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

function pitchwork(a_vals, x_vals)
    stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]
    for a in a_vals
        values = opinion.(x_vals, a)
        crossings = [x_vals[i + 1] for i in 1:(length(values) - 1)
                     if (values[i] <= 0 && values[i + 1] >= 0) ||
                        (values[i] >= 0 && values[i + 1] <= 0)]
        for x in crossings
            root = bisect(opinion, x - 0.02, x + 0.02, a)
            if stability(root, opinion, a)
                push!(stable_x, a); push!(stable_y, root)
            else
                push!(unstable_x, a); push!(unstable_y, root)
            end
        end
    end
    return stable_x, stable_y, unstable_x, unstable_y
end

function create_pitchfork_plot()
    a_vals = collect(range(-1.0, 2.0; length=301))
    x_vals = collect(range(-1.0, 1.0; length=201))
    sx, sy, ux, uy = pitchwork(a_vals, x_vals)

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="a", ylabel="X")
    scatter!(ax, sx, sy; color=:green, markersize=3)
    scatter!(ax, ux, uy; color=:red, markersize=3)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_pitchfork_plot()
    return fig, Dynamics.save(fig, "bif-pitchfork-opinion")
end

main()
