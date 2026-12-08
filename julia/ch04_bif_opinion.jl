# 舆论模型：a=1.3 时的三个平衡点
# 运行（仓库根目录）：julia --project julia/ch04_bif_opinion.jl
# 输出：images/bif-opinion.svg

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

function create_opinion_plot()
    a = 1.3
    x = collect(range(-1.0, 1.0; length=201))
    values = opinion.(x, a)
    roots = [bisect(opinion, lo, hi, a) for (lo, hi) in ((-1.0, -0.5), (-0.5, 0.5), (0.5, 1.0))]

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="X", ylabel="dX/dt", limits=(-1, 1, -1, 1))
    lines!(ax, x, values)
    lines!(ax, x, zeros(length(x)); color=:black)
    scatter!(ax, roots, opinion.(roots, a); color=:red, markersize=6)

    println("The null points are $(roots[1]), $(roots[2]), and $(roots[3])")
    return fig, ax, roots
end

function main()
    book_theme!()
    fig, _, _ = create_opinion_plot()
    return fig, Dynamics.save(fig, "bif-opinion")
end

main()
