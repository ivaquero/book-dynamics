using CairoMakie
using ModelingToolkit
using DifferentialEquations: solve

include("rk.jl")

# y' = 3 + e^(-t) - 2y，把参数 e 取成 ℯ，使符号解与数值解面对同一个方程
@variables ts ys(ts)
@parameters e

D = Differential(ts)
@named runge_kutta_s = ODESystem(D(ys) ~ -2ys + e^(-ts) + 3)

t₀, tₙ, h = 0.0, 10.0, 0.05
t = t₀:h:tₙ
y₀ = 1.0

sys = complete(runge_kutta_s)
prob = ODEProblem(sys, [ys(t₀) => y₀], (t₀, tₙ), [e => ℯ])
sol = solve(prob; rtol = 1e-10, atol = 1e-12)

f(τ, y) = 3 + exp(-τ) - 2y
y = runge_kutta(f, t, y₀)

fig = Figure(resolution = (600, 400))
ax = Axis(fig[1, 1],
    xlabel = "t",
    ylabel = "Solution, y(t)",
    title = "Solutions of: y′ + 2y - e⁻ᵗ = 3, y₀ = 1")

lines!(ax, t, y, linewidth = 1.5, label = "Runge-Kutta Method")
lines!(ax, sol.t, vcat(sol.u...), linewidth = 1.5, linestyle = :dash,
    label = "Analytic solution")
axislegend(ax, position = :rb, labelsize = 12)

fig
