using CairoMakie

include("euler_backward.jl")
include("euler_forward.jl")
include("euler_improved.jl")
include("rk.jl")

# 目标方程 y' + 2y = 3 + e^(-t)，y(0) = 1，解析解为
#   y(t) = 3/2 + e^(-t) - 3/2 e^(-2t)
f(t, y) = 3 + exp(-t) - 2y
exact(t) = 3 / 2 + exp(-t) - 3 / 2 * exp(-2t)

t₀, tₙ, h = 0, 10, 0.05
t = t₀:h:tₙ
y₀ = 1.0

methods = [
    ("Euler-Forward", euler_forward(f, t, y₀)),
    ("Euler-Improved", euler_improved(f, t, y₀)),
    ("Euler-Backward", euler_backward(f, t, y₀)),
    ("Runge-Kutta 4", runge_kutta(f, t, y₀)),
]

colors = [:red, :green, :orange, :blue]
fig = Figure(resolution = (600, 400))
ax = Axis(fig[1, 1], xlabel = "t", ylabel = "y(t)",
          title = "y' + 2y - e⁻ᵗ = 3, y(0) = 1, h = 0.05")

for ((name, y), c) in zip(methods, colors)
    lines!(ax, t, y, color = c, linewidth = 1.5, label = name)
end
lines!(ax, t, exact.(t), color = :black, linestyle = :dash, linewidth = 1.2,
       label = "解析解")
axislegend(ax; position = :rb, labelsize = 10)

for (name, y) in methods
    println(name, "  最大误差 = ", maximum(abs.(y - exact.(t))))
end

fig
