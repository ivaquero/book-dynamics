# Logistic 映射：轨道返回图叠加函数曲线
# 运行（仓库根目录）：julia --project julia/ch10_map_logistic.jl
# 输出：images/logistic.svg

using CairoMakie
using Dynamics

function main()
    book_theme!()
    X = cobweb_points(0.4, 4.0, 500)
    X_ = [0.001 * i for i in 0:1000]
    f = [logistic_map(x, 4.0) for x in X_]

    fig = Figure(size=(600, 480))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="T(x)")
    scatter!(ax, X[1:(end - 1)], X[2:end]; markersize=2)
    lines!(ax, X_, f; color=:black)
    return fig, Dynamics.save(fig, "logistic")
end

main()
