# Lac 操纵子模型的平衡曲线与流箭头（鞍结分岔）
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_saddle_lac.jl
# 输出：images/bif-lac.png

using CairoMakie
using Dynamics

function create_lac_plot()
    X = collect(range(0.001, 10.0; length=2000))
    a = 0.006
    r = (1 ./ X) .* (a .+ X .^ 2) ./ (1 .+ X .^ 2)

    stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]
    for (ri, x) in zip(r, X)
        if stability(x, lac, a, ri)
            push!(stable_x, ri); push!(stable_y, x)
        else
            push!(unstable_x, ri); push!(unstable_y, x)
        end
    end

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="r", ylabel="X", limits=(0, 1, nothing, nothing))
    scatter!(ax, stable_x, stable_y; color=:green, markersize=3)
    scatter!(ax, unstable_x, unstable_y; color=:red, markersize=3)
    lines!(ax, r, X; color=:black)

    for (rv, xs) in ((0.2, [2, 6]), (0.4, [1, 6]), (0.6, [1, 6]))
        arrows_with_r!(ax, rv, xs, lac, a)
    end

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_lac_plot()
    return fig, Dynamics.save(fig, "bif-lac")
end

main()
