# 复制子方程：从收益表到向量场
# 运行（仓库根目录）：julia --project julia/ch02/ch02_replicator.jl
# 输出：终端打印 X(400)；images/replicator-eq.png

using CairoMakie
using Dynamics

# 收益表：(A,A)=(0,0), (A,B)=(-1,+1), (B,A)=(+1,-1), (B,B)=(-0.5,-0.5)
# r_A = X - 1, r_B = 1.5X - 0.5
# dot(X) = (r_A - r_B) X (1 - X) = 0.5 (X + 1) X (X - 1)
f(X) = 0.5 * (X + 1) * X * (X - 1)

function rk4(x0, tspan, h)
    t0, t1 = tspan
    n = round(Int, (t1 - t0) / h)
    ts = Float64[t0]
    xs = Float64[x0]
    x = x0
    t = t0
    for _ in 1:n
        k1 = f(x)
        k2 = f(x + h * k1 / 2)
        k3 = f(x + h * k2 / 2)
        k4 = f(x + h * k3)
        x += h * (k1 + 2k2 + 2k3 + k4) / 6
        t += h
        push!(ts, t)
        push!(xs, x)
    end
    return ts, xs
end

function create_replicator_plot()
    ts, xs = rk4(0.6, (0.0, 400.0), 0.01)
    println("X0 = 0.6, t = 400 -> X = ", round(xs[end]; digits=5))

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="Time", ylabel="X", title="Replicator dynamics")
    lines!(ax, ts, xs; color="#1f77b4")
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_replicator_plot()
    return fig, Dynamics.save(fig, "replicator-eq")
end

main()
