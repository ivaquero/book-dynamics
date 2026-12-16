# Logistic 映射 x_{n+1} = r x_n (1 - x_n) 在 r ∈ [2, 4] 的吸引子分岔图
# 转写自 pop.ipynb「Logistic Map」
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_map_logistic.jl
# 输出：images/bif-map-logistic.png

using CairoMakie
using Dynamics

function logistic_series(r, x0=0.2, n=200, burn_in=100)
    x = Vector{Float64}(undef, n)
    x[1] = x0
    for i in 1:(n-1)
        x[i+1] = r * x[i] * (1 - x[i])
    end
    return x[(burn_in+1):end]
end

function create_logistic_bifurcation_plot()
    r_vals = collect(range(2.0, 4.0; length=200))
    xs = Float64[]
    rs = Float64[]
    for r in r_vals
        append!(xs, logistic_series(r))
        append!(rs, fill(r, 100))
    end

    fig = Figure(size=(600, 300); backgroundcolor=:white)
    ax = Axis(fig[1, 1]; xlabel="r", ylabel="X[t]",
        xgridvisible=false, ygridvisible=false,
        topspinevisible=true, rightspinevisible=true,
        xticks=2.0:0.25:4.0)
    scatter!(ax, rs, xs; color="#1f3dbf", markersize=1.2)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_logistic_bifurcation_plot()
    return fig, Dynamics.save(fig, "bif-map-logistic")
end

main()
