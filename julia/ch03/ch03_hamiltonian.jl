# 哈密顿量 H(θ, ϕ) = ϕ²/2 − 5cos(θ) 的等高线与曲面
# 运行（仓库根目录）：julia --project julia/ch03/ch03_hamiltonian.jl
# 输出：images/hamiltonian.png

using CairoMakie
using Dynamics

function create_hamiltonian_plot()
    X, Y = gen_mesh((-10.0, 10.0, -4.0, 4.0), 100)
    Z = hamiltonian_fun(X, Y)

    fig = Figure(size=(820, 380))
    ax1 = Axis(fig[1, 1]; xlabel="θ", ylabel="ϕ")
    contour!(ax1, X, Y, Z; levels=10)

    ax2 = Axis3(fig[1, 2]; xlabel="θ", ylabel="ϕ", zlabel="H(θ, ϕ)")
    surface!(ax2, X, Y, Z)

    return fig, (ax1, ax2)
end

function main()
    book_theme!()
    fig, _ = create_hamiltonian_plot()
    return fig, Dynamics.save(fig, "hamiltonian")
end

main()
