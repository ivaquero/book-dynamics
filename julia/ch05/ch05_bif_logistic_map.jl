# 四个参数 r = 2.0 / 3.1 / 3.5 / 3.9：固定点、2 周期、4 周期、混沌
# 转写自 pop.ipynb「Logistic Map」
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_logistic_map.jl
# 输出：images/bif-logistic-map.png

using CairoMakie
using Dynamics

const _ZH = book_zh_enabled()

function logistic_series(r, x0=0.2, n=200, burn_in=100)
    x = Vector{Float64}(undef, n)
    x[1] = x0
    for i in 1:(n-1)
        x[i+1] = r * x[i] * (1 - x[i])
    end
    return x[(burn_in+1):end]
end

function create_logistic_series_plot()
    r_values = [2.0, 3.1, 3.5, 3.9]
    titles = _ZH ?
             ["r = 2.0: 稳定态", "r = 3.1: 2周期",
        "r = 3.5: 4周期", "r = 3.9: 混沌"] :
             ["r = 2.0: fixed point", "r = 3.1: period 2",
        "r = 3.5: period 4", "r = 3.9: chaos"]

    fig = Figure(size=(800, 600); backgroundcolor=:white)
    axs = [Axis(fig[(i-1)÷2+1, (i-1)%2+1]; title=titles[i],
        xlabel=_ZH ? "迭代步 n" : "iteration n", ylabel=L"$X_n$",
        topspinevisible=true, rightspinevisible=true,
        xticks=0:20:100, yticks=0.0:0.2:1.0) for i in 1:4]
    linkyaxes!(axs...)

    for (ax, r) in zip(axs, r_values)
        series = logistic_series(r)
        scatterlines!(ax, 0:99, series; color="#1f77b4", linewidth=1.0,
            markersize=3)
    end
    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_logistic_series_plot()
    return fig, Dynamics.save(fig, "bif-logistic-map")
end

main()
