### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 1
#> section = 1
#> order = 1
#> title = "第 1 章 平面系统"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 3dfa3b76-a111-59e4-8a5a-b055a89543df
md"""
# 第 1 章 平面系统

对应 Typst 源文件：`01-平面系统.typ`。

代码来源：`julia/ch01/ch01_*.jl`（共 8 个脚本）。
"""

# ╔═╡ dba57b99-7de7-54ac-ba2b-a266025c8922
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ c2de9109-e951-573e-807d-8ba5763995cc
begin
    using CairoMakie
    using Dynamics
    using Printf
    using Random
    using LinearAlgebra
    using Base64
    using Statistics
    using Agents
    using CellularAutomata
    using DifferentialEquations
    const DE = DifferentialEquations
end

# ╔═╡ 729ec3a3-6ace-5ddd-8418-970562a1bdc2
begin
    # 课程脚本原本把图写到 images/；在 notebook 中改为临时目录，避免污染成书插图。
    const _FIGURE_TMP = mktempdir()
    function Dynamics.figure_path(name; fmt="png")
        return joinpath(_FIGURE_TMP, "$(name).$(fmt)")
    end
    _show_result(result) = result isa Tuple && !isempty(result) ? first(result) : result
    # 统一绘图主题（字体、网格、框线），后续所有图继承此设置。
    book_theme!()
    _FIGURE_TMP_READY = true
end

# ╔═╡ 81c9d99e-b8a9-5783-b4d9-a97f92451ff5
md"""
### `ch01_critical.jl`
"""

# ╔═╡ aa8b9b0b-9722-50a4-aae6-75f3b02f7f06
let
    _FIGURE_TMP_READY
    # 临界点分类图
    # 运行（仓库根目录）：julia --project julia/ch01/ch01_critical.jl


    function prepare_system_data(coefs=(9 / 7, -4 / 7, 8 / 7, -9 / 7); xy_range=(0, 100, 0, 100), n_points=15)
        A, B = gen_mesh(xy_range, n_points)
        p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
        u, v = derivatives((A, B), p)
        M = [coefs[1] coefs[2]; coefs[3] coefs[4]]
        F = eigen(M)
        vecs = F.vectors[:, sortperm(F.values; rev=true)]  # 与 scipy 列序一致（+1 在前）
        X, Y = (v -> ifelse(isless(v[argmax(abs.(v))], 0), -v, v)).(eachcol(vecs))
        return A, B, u, v, X, Y
    end

    function solve_trajectory(t_span, xy_init, coefs; n_points=5000)
        p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
        traj, _ = solve_traj(derivatives, xy_init, p, t_span, n_points)
        return traj[1, :], traj[2, :]
    end

    function plot_eigenvectors!(ax, X, Y; colors=(:blue, :green))
        arrows2d!(ax, [0, 0], [0, 0], [100X[1], 100X[2]], [100Y[1], 100Y[2]];
            normalize=false, color=collect(colors))
        return ax
    end

    function create_critical_point_plot()
        coefs = (9 / 7, -4 / 7, 8 / 7, -9 / 7)
        A, B, u, v, X, Y = prepare_system_data(coefs)

        fig = Figure(size=(760, 340))
        axs = [Axis(fig[1, i]; aspect=DataAspect()) for i in 1:2]
        for ax in axs
            vector_field!(ax, A, B, u, v)
            xlims!(ax, 0, 100)
            ylims!(ax, 0, 100)
        end

        for (ax, t_span, xy_init, vec, color) in zip(
            axs, [(0, 10), (0, 100)], [[2, 1], [20, 80]], [1, 10], (:blue, :red)
        )
            x, y = solve_trajectory(t_span, xy_init, coefs)
            pillars!(ax, x, y, vec; color)
            plot_eigenvectors!(ax, X, Y)
        end

        return fig, axs
    end

    function main()
        book_theme!()
        fig, _ = create_critical_point_plot()
        return fig, Dynamics.save(fig, "critical-points")
    end

    _show_result(main())
end

# ╔═╡ 7fe41ab3-d7ec-5ee4-a632-ee9e702d1000
md"""
### `ch01_eigen_complex.jl`
"""

# ╔═╡ 7fc966cf-00e2-549a-b5f9-6a7c0bee9fa6
let
    _FIGURE_TMP_READY
    # 分岔课件线性相图（复特征值）：面板 a 不稳定螺点、b 稳定螺点、c 中心。
    # 运行（仓库根目录）：julia --project julia/ch01/ch01_eigen_complex.jl
    # 输出：images/eigen-complex.png

    function create_plot()
        return _be_figure(:complex)
    end

    function main()
        fig = create_plot()
        return fig, Dynamics.save(fig, "eigen-complex")
    end

    _show_result(main())
end

# ╔═╡ f141f36c-02a6-55da-91d3-d95330fa8794
md"""
### `ch01_eigen_real_distinct.jl`
"""

# ╔═╡ b306034d-209e-56aa-93d1-686708648d18
let
    _FIGURE_TMP_READY
    # 分岔课件线性相图（相异实特征值）：面板 a 不稳定结点、b 稳定结点、c 鞍点。
    # 运行（仓库根目录）：julia --project julia/ch01/ch01_eigen_real_distinct.jl
    # 输出：images/eigen-real-distinct.png

    function create_plot()
        return _be_figure(:real)
    end

    function main()
        fig = create_plot()
        return fig, Dynamics.save(fig, "eigen-real-distinct")
    end

    _show_result(main())
end

# ╔═╡ f7357717-d94c-5b8c-9591-45f65afdd0ab
md"""
### `ch01_eigen_repeated.jl`
"""

# ╔═╡ 7ca87650-d84b-5834-b064-9741f5130a08
let
    _FIGURE_TMP_READY
    # 重特征值两情形相图
    # 面板：a 星形结点（λ=1，可对角化 A=I）、b 退化结点（λ=1，亏损 J=[[1,0],[1,1]]）。
    # 运行（仓库根目录）：julia --project julia/ch01/ch01_eigen_repeated.jl
    # 输出：images/eigen-repeated.png

    function create_plot()
        return _be_figure(:repeated)
    end

    function main()
        fig = create_plot()
        return fig, Dynamics.save(fig, "eigen-repeated")
    end

    _show_result(main())
end

# ╔═╡ 2d5b72ea-1113-588b-a4a5-e7eaac48af1b
md"""
### `ch01_orthogonalization.jl`
"""

# ╔═╡ 6298d9f8-d11e-5c68-8a3f-9af153d022c3
let
    _FIGURE_TMP_READY
    # 对称矩阵正交对角化示意（第 1/15 章；对应已删除的 python/ch01_orthogonalization.py）。
    # 运行（仓库根目录）：julia --project julia/ch01/ch01_orthogonalization.jl


    function prepare_system_matrix(a=2, b=1, c=1, d=2)
        m = [a b; c d]
        return m, eigen(m).values
    end

    function plot_panel!(ax, p, ic; n=1000)
        for x0 in ic, y0 in ic
            traj, _ = solve_traj(derivatives, [x0, y0], p, (0, 4), n)
            lines!(ax, traj[1, :], traj[2, :]; color=:red)
            traj, _ = solve_traj(derivatives, [x0, y0], p, (-4, 0), n)
            lines!(ax, traj[1, :], traj[2, :]; color=:red)
        end
        A, B = gen_mesh((-1, 1, -1, 1), 10)
        u, v = derivatives((A, B), p)
        vector_field!(ax, A, B, u, v; color=:blue, lengthscale=0.1)
        return ax
    end

    function create_orthogonalization_plot()
        _, eigs = prepare_system_matrix()
        λs = sort(real.(eigs))

        fig = Figure(size=(720, 320))
        axs = [Axis(fig[1, i]; aspect=DataAspect()) for i in 1:2]
        ic = range(-1, 1; length=5)

        for (i, ax) in enumerate(axs)
            p = i == 1 ? (a=2, b=1, c=1, d=2) : (a=λs[1], b=0, c=0, d=λs[2])
            plot_panel!(ax, p, ic)
            xlims!(ax, -1, 1)
            ylims!(ax, -1, 1)
        end
        axs[1].xlabel, axs[1].ylabel = "x", "y"
        axs[2].xlabel, axs[2].ylabel = "u", "v"
        for ax in axs
            ax.xticks = -1:0.5:1
        end

        return fig, axs
    end

    function main()
        book_theme!()
        fig, _ = create_orthogonalization_plot()
        return fig, Dynamics.save(fig, "orthogonalization")
    end

    _show_result(main())
end

# ╔═╡ 05d70abf-2377-5e6b-82cc-049456ed0e7c
md"""
### `ch01_spiral.jl`
"""

# ╔═╡ f6b0e381-69bf-5f75-b1ac-52d5938cc759
let
    _FIGURE_TMP_READY
    # clarinet 螺旋焦点轨迹
    # 运行（仓库根目录）：julia --project julia/ch01/ch01_spiral.jl


    function create_spiral_plot()
        fig = Figure(size=(480, 400))
        ax = Axis(fig[1, 1])

        for (xy_init, step_size, period) in zip((([0, 0.1], [1.2, 1.2])), (0.1, 0.1), (150, 80))
            traj, _ = euler_fixed(clarinet, xy_init, (a=1,), step_size, period)
            lines!(ax, traj[1, :], traj[2, :])
        end
        xlims!(ax, -2, 2)

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_spiral_plot()
        return fig, Dynamics.save(fig, "spiral-focus")
    end

    _show_result(main())
end

# ╔═╡ 79c3b214-7e80-5735-ab02-27ff2705317c
md"""
### `ch01_switch_collins.jl`
"""

# ╔═╡ b213d6e3-e250-5a2c-abec-db07a0c64cce
let
    _FIGURE_TMP_READY
    # Collins 遗传开关相图
    # 运行（仓库根目录）：julia --project julia/ch01/ch01_switch_collins.jl


    function prepare_vector_field_data(xy_range=(0, 5, 0, 5), n_points=10)
        A, B = gen_mesh(xy_range, n_points)
        u, v = collins((A, B), NamedTuple(), 0.0)
        return A, B, u, v
    end

    function plot_nullclines!(ax; x_range=(0, 5, 0.1))
        t = range(x_range[1], x_range[2]; step=x_range[3])
        nc = 5 ./ (1 .+ t .^ 4)
        lines!(ax, t, nc)
        lines!(ax, nc, t)
        return ax
    end

    function create_switch_collins_plot()
        A, B, u, v = prepare_vector_field_data()

        fig = Figure(size=(480, 420))
        ax = Axis(fig[1, 1])

        vector_field!(ax, A, B, u, v; lengthscale=0.25)
        plot_nullclines!(ax)

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_switch_collins_plot()
        return fig, Dynamics.save(fig, "switch-collins")
    end

    _show_result(main())
end

# ╔═╡ 77fa7ede-0e40-51c1-86fc-9a5537c81576
md"""
### `ch01_td_plane.jl`
"""

# ╔═╡ 48348f2c-8a9d-5c60-97ff-5d42ec47913d
let
    _FIGURE_TMP_READY
    # 迹-行列式平面临界点分类图
    # 输出：images/td-plane.png。
    # 运行（仓库根目录）：julia --project julia/ch01/ch01_td_plane.jl


    COLORS = (
        saddle="#f5ecd4",       # 鞍点
        stable_node="#cfe0ef",  # 稳定结点
        stable_focus="#9dc2de", # 稳定焦点
        unstable_node="#f4d2c6",# 不稳定结点
        unstable_focus="#e3a48f",# 不稳定焦点
    )

    function create_td_plane_plot()
        TT, DD = gen_mesh((-4.0, 4.0, -3.0, 5.0), 600)
        parabola = TT .^ 2 ./ 4
        upper = DD .> 0

        r1 = upper .& (TT .< 0) .& (DD .> parabola)  # 稳定焦点（D > T²/4，共轭复根）
        r2 = upper .& (TT .< 0) .& (DD .< parabola)  # 稳定结点（D < T²/4，两负实根）
        r3 = upper .& (TT .> 0) .& (DD .> parabola)  # 不稳定焦点
        r4 = upper .& (TT .> 0) .& (DD .< parabola)  # 不稳定结点
        code = ifelse.(r1, 1, ifelse.(r2, 2, ifelse.(r3, 3, ifelse.(r4, 4, 0))))  # 0 鞍点

        band_colors = [COLORS.saddle, COLORS.stable_focus, COLORS.stable_node,
            COLORS.unstable_focus, COLORS.unstable_node]

        fig = Figure(size=(540, 460))
        ax = Axis(fig[1, 1])

        contourf!(ax, TT, DD, Float64.(code); levels=-0.5:1.0:4.5, colormap=band_colors)

        T = range(-4, 4; length=600)
        lines!(ax, T, T .^ 2 ./ 4; color="#222222", linewidth=1.4)
        hlines!(ax, [0.0]; color="#222222", linewidth=1.4)
        vlines!(ax, [0.0]; color="#222222", linewidth=0.9, linestyle=:dash)

        # 区域标签：位置手工调过，避开曲线与坐标轴
        text!(ax, -2.45, 3.30; text="stable focus", align=(:center, :center), fontsize=8.5, color="#14304a")
        text!(ax, -2.05, 0.30; text="stable node", align=(:center, :center), fontsize=8.5, color="#14304a")
        text!(ax, 2.45, 3.30; text="unstable focus", align=(:center, :center), fontsize=8.5, color="#5c2416")
        text!(ax, 2.05, 0.30; text="unstable node", align=(:center, :center), fontsize=8.5, color="#5c2416")
        text!(ax, 0.0, -1.7; text="saddle", align=(:center, :center), fontsize=8.5, color="#4a3c10")

        # 中心：纵轴上 D>0 的一段，用圆点标出并加引线说明
        scatter!(ax, [0.0], [1.6]; color="#222222", markersize=6)
        lines!(ax, [0.0, 0.55], [1.6, 2.15]; color="#444444", linewidth=0.7)
        text!(ax, 0.6, 2.15; text="center", align=(:left, :center), fontsize=8.5, color="#1a1a1a")

        xlims!(ax, -4, 4)
        ylims!(ax, -3, 5)
        ax.xlabel = "T = tr(A)"
        ax.ylabel = "D = det(A)"
        ax.xticks = -4:2:4
        ax.yticks = -2:2:4

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_td_plane_plot()
        return fig, Dynamics.save(fig, "td-plane")
    end

    _show_result(main())
end

# ╔═╡ 502363f2-9f18-46b7-87f1-e4f30ef8279d
md"""
## 交互小节：常微分方程组

迁移自 `math_04_ode_system.jl`，保留原有交互控件。
"""

# ╔═╡ 204ef260-3ac7-494d-9a76-99df0c2abc31
begin
    using PlutoUI
    using PlutoUI: Button, Slider
    using Colors
end


# ╔═╡ fdbb1459-252f-4768-ae21-d1b5e4a883fc
md"### Add Packages"

# ╔═╡ 82c41dc5-92e2-45a2-b7c6-fa5b91128f47
md"### Double Pendulum"

# ╔═╡ 4af91618-045a-4162-9a92-19e1657602f8
md"Sources:"

# ╔═╡ 4376758d-82c6-4077-bec3-9f189412b850
md"[Wikipedia Article on Double Pendulum](https://en.wikipedia.org/wiki/Double_pendulum)"

# ╔═╡ 4b0d4fd4-2ab0-4118-89c5-2581dfd59f06
md"[Neumann, Erik (2002). Double Pendulum Simulation at myphysicslab.com.](https://www.myphysicslab.com/pendulum/double-pendulum-en.html)"

# ╔═╡ cee9b9fd-9928-48ce-b9a4-57ce0707f041
md"[Ma, Yingbo; Rackauckas, Chris (2020). \"Differential Equations Models\".](https://nextjournal.com/sosiris-de/diffeq-models)"

# ╔═╡ 5ee5cac2-9128-47d6-8c2f-927d167151ec
md"#### Describe Problem"

# ╔═╡ 2f9d36e4-eba2-482b-a2b2-61bd0cb6f67e
md"##### System of 1st Order ODEs"

# ╔═╡ c16ccf4d-c62e-4712-a0bc-984987b77fea
md"Note: see Numerical Solution Equations for Double Pendulum Simulation at myphysicslab.com."

# ╔═╡ 1c3715a4-04e0-4484-aac1-eebd4354192e
md"Double Pendulum Problem"

# ╔═╡ 79d4efbd-dca8-4eeb-938c-ab5ddcb50db8
md"$f(du, u, p, t) =
\begin{cases}
du[1] = {\theta_1}' = \omega_1 \\
du[2] = {\theta_2}' = \omega_2 \\
du[3] = {\omega_1}' \\
du[4] = {\omega_2}'
\end{cases}$"

# ╔═╡ 0ad13468-f356-414b-a4c7-3d2d4d9b14a0
md"Define Julia Function"

# ╔═╡ 39fde4d6-ef64-4f06-a768-a3abac6f05a4
function double_pendulum(du, u, p, t)
    theta1, theta2, omega1, omega2 = u

    m1, m2, L1, L2, g = p

    c = cos(theta1 - theta2)
    s = sin(theta1 - theta2)

    du[1] = omega1
    du[2] = omega2

    du[3] = (-g * (2 * m1 + m2) * sin(theta1) -
        m2 * g * sin(theta1 - 2 * theta2) -
        2 * s * m2 * (omega2^2 * L2 + omega1^2 * L1 * c)) /
        (L1 * (2 * m1 + m2 - m2 * cos(2 * theta1 - 2 * theta2)))

    du[4] = (2 * s * (omega1^2 * L1 * (m1 + m2) +
        g * (m1 + m2) * cos(theta1) +
        omega2^2 * L2 * m2 * c)) /
        (L2 * (2 * m1 + m2 - m2 * cos(2 * theta1 - 2 * theta2)))
end

# ╔═╡ 99fff659-0cd1-46c4-aa20-4a6297d76bb6
md"#### Assign Variables"

# ╔═╡ ff130654-a553-4341-9677-1a8404c43645
md"##### u: θ1, θ2, ω1 and ω2"

# ╔═╡ 72c1437e-44c6-4313-95b7-c7d7688189dd
ω1 = 0.0

# ╔═╡ 79a5dd65-0cf0-469e-9e40-c3dd8b45268e
ω2 = 0.0

# ╔═╡ 8a62dddd-12ac-42b7-b2d4-bddf1a2c58b7
md"##### p: Parameters m1, m2, L1, L2 and g"

# ╔═╡ a28757c9-bd96-4045-a8ef-3e20e44e212a
md"##### t: Time in Seconds"

# ╔═╡ 20f51c52-54a2-4645-905c-476cf734aa71
t_begin = 0.0

# ╔═╡ c298764e-8e6a-4ac2-ad02-80c96b5a90f3
md"#### Solve Problem"

# ╔═╡ 020b15d1-8e32-4f37-bf01-bcba10367700
md"#### Prep for Plotting"

# ╔═╡ f02b6779-ab9b-44ff-b562-56da73419da6
md"#### Plot Solution"

# ╔═╡ 8693d169-368f-4f2a-9c6f-2d43210e5703
md"###### Control Panel"

# ╔═╡ eb83ea1a-a6df-43e6-a2c4-c2791d7c0ad5
@bind preset Button("Reset")

# ╔═╡ 2eb4f4e3-45b1-4de6-a0e2-b06c89de946c
begin
    preset
    md"Time (s): $(@bind t_end Slider(0.0:0.01:100.0; default=100.0, show_value=true))"
end

# ╔═╡ 5cd10d79-2da0-4934-9fbd-72f2d920324a
tspan = (t_begin, t_end)

# ╔═╡ f1f850f9-f633-4c18-b450-e1cad07560b2
begin
    preset
    md"""
    Initial Conditions ||
    θ1 (deg): $(@bind θ1d Scrubbable(0.0:0.1:180.0, default = 90.0)) |
    θ2 (deg): $(@bind θ2d Scrubbable(0.0:0.1:180.0, default = 120.0))
    """
end

# ╔═╡ 9d10da5e-c785-4463-9c5a-4167a9879510
θ1 = deg2rad(θ1d)

# ╔═╡ e78d4b5f-c5d3-4858-b03c-f5011bb3fe0c
θ2 = deg2rad(θ2d)

# ╔═╡ 83a2acfe-5615-4c6a-b8b5-8dc5e704dbb3
u_begin = [θ1, θ2, ω1, ω2]

# ╔═╡ 590fbf45-5374-431e-bcea-1ed428dcab62
begin
    reset
    md"""
    Parameters ||
    m1 (kg): $(@bind m1 Scrubbable(0.1:0.1:2.0, default = 1.0)) |
    m2 (kg): $(@bind m2 Scrubbable(0.1:0.1:2.0, default = 1.5)) |
    L1 (m): $(@bind L1 Scrubbable(0.1:0.1:2.0, default = 1.5)) |
    L2 (m): $(@bind L2 Scrubbable(0.1:0.1:2.0, default = 2.0)) |
    g (m/s/s): $(@bind g Scrubbable(9.8:0.0001:9.81, default = 9.8067,
    	format = ".4f"))
    """
end

# ╔═╡ b07656a2-c5be-40b3-8efa-711f3c7dc002
pp = [m1, m2, L1, L2, g]

# ╔═╡ b8eb93a9-10a7-4813-84fa-1cf1e693171f
prob = ODEProblem(double_pendulum, u_begin, tspan, pp)

# ╔═╡ 7ac44751-e081-47a9-8bba-b69dab48a76c
sol = solve(prob, Vern7(), reltol=1e-10, abstol=1e-10)

# ╔═╡ 29f1a741-5fc7-4525-ad60-64d5ca4217b2
begin
    fig = Figure()

    ax = Axis(fig[1, 1],
        xlabel="Time")

    for col in range(1, 4)
        lines!(ax, sol.t, sol[col, :], linewidth=2)
    end

    fig
end

# ╔═╡ aa3780ba-9bac-46bf-b452-7e3113898fa1
function polar2cart(sol; vars=(1, 2))
    idx = sol.t[1]:0.01:sol.t[end]

    p1 = map(x -> x[vars[1]], sol.(idx))
    p2 = map(y -> y[vars[2]], sol.(idx))

    x1 = L1 * sin.(p1)
    y1 = -L1 * cos.(p1)

    x2 = L2 * sin.(p2)
    y2 = -L2 * cos.(p2)

    ((x1, y1), (x1 + x2, y1 + y2))
end

# ╔═╡ 1823a5e9-e68d-4089-af80-458677e38b5c
pendulum1, pendulum2 = polar2cart(sol)

# ╔═╡ 4174051f-5062-4a2a-9c38-e1cad7c1429f
x1 = pendulum1[1][end]

# ╔═╡ 14328a52-a694-4dd3-9fd0-998298477bf4
y1 = pendulum1[2][end]

# ╔═╡ b8a20108-c789-437f-8d0c-ec0d55399fa6
x2 = pendulum2[1][end]

# ╔═╡ 799349ca-f1e9-41bb-90a6-2d24c42238e8
y2 = pendulum2[2][end]

# ╔═╡ 65cbc379-b04f-41ef-b765-9e2d7a4952f0
begin
    figx1y1 = Figure()

    axx1y1 = Axis(figx1y1[1, 1],
        title="Double Pendulum Phase Space x2 y2",
        xlabel="x",
        ylabel="y")

    lines!(axx1y1, pendulum1[1], pendulum1[2], linewidth=2)

    figx1y1
end

# ╔═╡ 35fb9160-4c01-4fac-aa49-a50424881d2a
begin
    figx2y2 = Figure()

    axx2y2 = Axis(figx2y2[1, 1],
        title="Double Pendulum Phase Space x2 y2",
        xlabel="x",
        ylabel="y")

    lines!(axx2y2, pendulum2[1], pendulum2[2], linewidth=2)

    lines!(axx2y2, [0, x1, x2], [0, y1, y2], color=:black, linewidth=2)

    for (pair, color) in zip(zip([0, x1, x2], [0, y1, y2]), [:black, :green, :red])
        scatter!(axx2y2, pair[1], pair[2], color=color, markersize=20)
    end

    figx2y2
end

# ╔═╡ 3625a1c6-90c3-48cb-803a-bcc36136e0bc
md"""
Time: $(t_end) ||
x1: $(round(x1; digits = 2)) |
y1: $(round(y1; digits = 2)) ||
x2: $(round(x2; digits = 2)) |
y2: $(round(y2; digits = 2)) ||
"""

# ╔═╡ 51ae1609-556d-4ebe-8b20-778dca30b565
md"### Three-Body Problem"

# ╔═╡ 5db3e76f-849b-45d0-96a1-9bcc8d7f386f
md"Source: [Wikipedia Article on Three-Body Problem](https://en.wikipedia.org/wiki/Three-body_problem)"

# ╔═╡ 8e982b8c-86eb-4aec-8324-6801d43d3d89
md"#### Describe Problem"

# ╔═╡ 96ad789e-52ae-43f4-91c6-c92386a7e2ee
md"##### System of First Order Ordinary Differential Equations"

# ╔═╡ a21692f4-8317-41bc-9c99-cd553114507e
md"$\begin{align}

\mathbf{{\ddot{r}}_1} &=
	-G m_2 \frac{{\mathbf{r_1}} - {\mathbf{r_2}}}
		{{|{\mathbf{r_1}} - {\mathbf{r_2}}|}^3} -
	G m_3 \frac{{\mathbf{r_1}} - {\mathbf{r_3}}}
		{{|{\mathbf{r_1}} - {\mathbf{r_3}}|}^3} \\

\mathbf{{\ddot{r}}_2} &=
	-G m_3 \frac{{\mathbf{r_2}} - {\mathbf{r_3}}}
		{{|{\mathbf{r_2}} - {\mathbf{r_3}}|}^3} -
	G m_1 \frac{{\mathbf{r_2}} - {\mathbf{r_1}}}
		{{|{\mathbf{r_2}} - {\mathbf{r_1}}|}^3} \\

\mathbf{{\ddot{r}}_3} &=
	-G m_1 \frac{{\mathbf{r_3}} - {\mathbf{r_1}}}
		{{|{\mathbf{r_3}} - {\mathbf{r_1}}|}^3} -
	G m_2 \frac{{\mathbf{r_3}} - {\mathbf{r_1}}}
		{{|{\mathbf{r_3}} - {\mathbf{r_1}}|}^3} \\

\end{align}$"

# ╔═╡ aec8ebf0-4c91-473a-aee8-c31b7ff83528
md"where the mass of the body is $m_i$,"

# ╔═╡ 516f5ed6-0239-43eb-8ac1-3a67dce58c3f
md"the position of the body is $\mathbf{r_i} = (x_i, y_i, z_i)$,"

# ╔═╡ de8a35ba-9d8b-48e6-9a43-5c06684a020d
md"and $G$ is the gravitational constant."

# ╔═╡ 949365f7-1c3f-43a4-aaf8-caf027020420
md"###### DifferentialEquations.jl"

# ╔═╡ 3525d241-e00b-440d-b211-1434461139c0
md"$f(du, u, p, t) =

\begin{cases}

du[1] &= vx_1 \\
du[2] &= vy_1 \\
du[3] &= vx_2 \\
du[4] &= vy_2 \\
du[5] &= vx_3 \\
du[6] &= vy_3 \\

du[7] &= {vx_1}' \\
du[8] &= {vy_1}' \\
du[9] &= {vx_2}' \\
du[10] &= {vy_2}' \\
du[11] &= {vx_3}' \\
du[12] &= {vy_3}' \\

\end{cases}$"

# ╔═╡ d6af549a-1ac7-4ad8-be09-169abb92242f
md"Define Julia Function"

# ╔═╡ e528bd8e-c6ec-4b8b-8e81-dcd6def14543
function three_body(du, u, p, t)

    # position, velocity
    x1, y1, x2, y2, x3, y3,
    vx1, vy1, vx2, vy2, vx3, vy3 = u

    # mass
    m1, m2, m3 = p

    # velocity
    du[1] = vx1
    du[2] = vy1

    du[3] = vx2
    du[4] = vy2

    du[5] = vx3
    du[6] = vy3

    # distance from body to body
    r12 = sqrt((x1 - x2)^2 + (y1 - y2)^2)
    r13 = sqrt((x1 - x3)^2 + (y1 - y3)^2)
    r23 = sqrt((x2 - x3)^2 + (y2 - y3)^2)

    # acceleration (set G = 1)
    du[7] = -m2 * ((x1 - x2) / (r12^3)) - m3 * ((x1 - x3) / (r13^3))
    du[8] = -m2 * ((y1 - y2) / (r12^3)) - m3 * ((y1 - y3) / (r13^3))

    du[9] = -m3 * ((x2 - x3) / (r23^3)) - m1 * ((x2 - x1) / (r12^3))
    du[10] = -m3 * ((y2 - y3) / (r23^3)) - m1 * ((y2 - y1) / (r12^3))

    du[11] = -m1 * ((x3 - x1) / (r13^3)) - m2 * ((x3 - x2) / (r23^3))
    du[12] = -m1 * ((y3 - y1) / (r13^3)) - m2 * ((y3 - y2) / (r23^3))
end

# ╔═╡ 2d699a4d-99d0-4b5e-ba79-dae0913e0336
md"#### Assign Variables"

# ╔═╡ 2450f6d7-072a-4a7c-b47b-2cd665fb30ed
md"##### u: x1, y1, x2, y2, x3, y3, vx1, vy1, vx2, vy2, vx3, vy3"

# ╔═╡ 855845a2-9580-4b24-84e1-a9207d8f1ebe
md"##### Initial Positions"

# ╔═╡ b3b5b500-b9d9-4366-8e97-d1f0990c06fc
md"###### Initial Conditions"

# ╔═╡ 5b93f2a0-113d-41b1-aa21-133b204d6851
md"##### p3: Parameters m1, m2, m3"

# ╔═╡ 9aac3782-70ae-4a09-b4b3-fceaaecbf557
md"##### t3: Time"

# ╔═╡ 929662c7-a263-4e8e-8538-ac0458ceb3d7
t3_begin = 0.0

# ╔═╡ c12c76f6-3e47-45ff-a214-4c24c4491c6c
md"#### Solve Problem"

# ╔═╡ 8809af6b-dddd-42ef-8989-44f852272896
md"#### Prep for Plotting"

# ╔═╡ 032562fd-8f6e-429e-9b54-ca49de66e808
md"##### Obtain Position Values from Solution"

# ╔═╡ 5e33dd22-d14e-48da-b576-83e28c706f3c
function values(sol; dt=0.001)
    idx = sol.t[1]:dt:sol.t[end]

    x1_values = map(value -> value[1], sol.(idx))
    y1_values = map(value -> value[2], sol.(idx))
    x2_values = map(value -> value[3], sol.(idx))
    y2_values = map(value -> value[4], sol.(idx))
    x3_values = map(value -> value[5], sol.(idx))
    y3_values = map(value -> value[6], sol.(idx))

    return ([x1_values, x2_values, x3_values],
        [y1_values, y2_values, y3_values])
end

# ╔═╡ 87044401-22df-4d0c-9917-cd39ab3fc9bb
md"#### Plot Solution"

# ╔═╡ ab6952c1-6e9a-421f-b462-0a799e4b9b08
julia = Colors.JULIA_LOGO_COLORS

# ╔═╡ 6b4c766c-7f47-4063-80f8-954f09d60480
md"##### Control Panel"

# ╔═╡ 34b91eb8-f7de-4f16-b180-fb13efb38884
@bind reset3 Button("Reset")

# ╔═╡ d1b193dc-91f2-4325-a64c-a066da362a43
begin
    reset3
    @bind t3_end Slider(0.0:0.001:100.0; default=100.0, show_value=true)
end

# ╔═╡ 487c6674-6d18-4aa9-9505-291a00a8185b
t3span = (t3_begin, t3_end)

# ╔═╡ 8314f6e9-631d-43cb-aaf6-8a91a96dbc15
begin
    reset3
    md"""
    Positions ||
    x1: $(@bind x1_0 Scrubbable(-2.0:0.1:2.0, default = -1.0)) |
    y1: $(@bind y1_0 Scrubbable(-2.0:0.1:2.0, default =  0.0)) |
    x2: $(@bind x2_0 Scrubbable(-2.0:0.1:2.0, default =  1.0)) |
    y2: $(@bind y2_0 Scrubbable(-2.0:0.1:2.0, default =  0.0)) |
    x3: $(@bind x3_0 Scrubbable(-2.0:0.1:2.0, default =  0.0)) |
    y3: $(@bind y3_0 Scrubbable(-2.0:0.1:2.0, default = sqrt(3))) |
    """
end

# ╔═╡ c4fc4ade-5554-4ce8-88f9-0b9742111cef
begin
    reset3
    md"""
    Velocities ||
    vx1: $(@bind vx1_0 Scrubbable(-2.0:0.0001:2.0, default = -0.148 * cosd(60),
    	format = ".4f")) |
    vy1: $(@bind vy1_0 Scrubbable(-2.0:0.0001:2.0, default =  0.148 * sind(60),
    	format = ".4f")) |
    vx2: $(@bind vx2_0 Scrubbable(-2.0:0.0001:2.0, default = -0.148 * cosd(60),
    	format = ".4f")) |
    vy2: $(@bind vy2_0 Scrubbable(-2.0:0.0001:2.0, default = -0.148 * sind(60),
    	format = ".4f")) |
    vx3: $(@bind vx3_0 Scrubbable(-2.0:0.0001:2.0, default =  0.148,
    	format = ".4f")) |
    vy3: $(@bind vy3_0 Scrubbable(-2.0:0.0001:2.0, default =  0.0,
    	format = ".4f")) |
    """
end

# ╔═╡ f97a866f-db6b-44b0-9f25-326817fa1cbd
u3_begin = [
    x1_0, y1_0, x2_0, y2_0, x3_0, y3_0,
    vx1_0, vy1_0, vx2_0, vy2_0, vx3_0, vy3_0,
]

# ╔═╡ 9fc69fac-faa2-4aa1-9b0e-1ae340bc832d
begin
    reset3
    md"""
    Masses ||
    m1: $(@bind m31 Scrubbable(0.01:0.01:2.0, default = 0.1, format = ".2f")) |
    m2: $(@bind m32 Scrubbable(0.01:0.01:2.0, default = 0.1, format = ".2f")) |
    m3: $(@bind m33 Scrubbable(0.01:0.01:2.0, default = 0.1, format = ".2f")) |
    """
end

# ╔═╡ 121ccbf9-8fe5-4c65-a802-ec2bb52ae1b0
p3 = [m31, m32, m33]

# ╔═╡ 1358fb49-308d-4339-8230-822e8844b843
prob3 = ODEProblem(three_body, u3_begin, t3span, p3)

# ╔═╡ acd10daa-fc64-406a-98a8-2bf1b9095eb5
sol3 = solve(prob3, Vern7(), reltol=1e-16, abstol=1e-16)

# ╔═╡ 53ff3656-c4f0-4f78-9f7f-c6522e8b03e3
x_values, y_values = values(sol3)

# ╔═╡ 53f24ed5-996c-43f2-9fc0-6709fad20960
x1_end = x_values[1][end]

# ╔═╡ 6dced5db-9bc2-4b79-9087-b46c4c915f69
y1_end = y_values[1][end]

# ╔═╡ 5ddd3f12-efcd-45b6-aa71-52b47da456d8
x2_end = x_values[2][end]

# ╔═╡ 693e7d64-cedc-42f0-aa5d-a18c2f246234
y2_end = y_values[2][end]

# ╔═╡ 482684b3-1007-4a2c-b986-fb9d136e2e73
x3_end = x_values[3][end]

# ╔═╡ ddd6682d-5a6a-44f2-a72f-492ecca186e9
y3_end = y_values[3][end]

# ╔═╡ b643ab67-d1da-4783-b825-6a2a2ad0129f
x_values[1]

# ╔═╡ 06d8836b-de4f-4f84-99e6-38c992d15465
begin
    fig3xy = Figure()

    ax3xy = Axis(fig3xy[1, 1],
        title="Three-Body Problem",
        xlabel="x",
        ylabel="y")

    colors = [julia.red julia.purple julia.green]

    for (ind, color) in enumerate(colors)
        lines!(ax3xy, x_values[ind], y_values[ind], linewidth=2, color=color)
    end

    for pair in zip([x1_end, x2_end, x3_end], [y1_end, y2_end, y3_end], colors)
        scatter!(ax3xy, pair[1], pair[2], markersize=25, color=pair[3])
    end

    fig3xy
end

# ╔═╡ a3f7996a-b7f0-49eb-8090-1c790fcf524f
begin
    fig3a = Figure()

    ax3a = Axis(fig3a[1, 1],
        xlabel="Time")

    for col in range(1, 4)
        lines!(ax3a, sol3.t, sol3[col, :], linewidth=2)
    end

    fig3a
end

# ╔═╡ 4491d6fa-f393-4cb1-a7b8-d748d48ad6c2
md"""
## 补充小节：分岔课件线性相图共用绘图工具

供前文 `ch01_eigen_complex.jl`、`ch01_eigen_real_distinct.jl` 与 `ch01_eigen_repeated.jl` 三个线性相图小节共用的绘图工具。按原图像素坐标布置，输出透明背景 SVG。
"""

# ╔═╡ 87139351-749d-4f53-a3eb-dadcf1d9ec3a
begin
    # ---- 复现课件相图（原 images/bif-eigen-*.png）共用绘图工具（像素画布 + 解析曲线，透明背景）----
    const _BE_DARK = "#131413"
    const _BE_BLUE = "#4f6892"
    const _BE_RED = "#df3224"
    const _BE_CORAL = "#ea6336"
    const _BE_OCHRE = "#c56f1c"
    const _BE_ORANGE = "#e09c25"
    const _BE_YELLOW = "#f9bc20"
    const _BE_EIG_RED = "#652620"
    const _BE_EIG_OLIVE = "#66511f"

    # 轴对齐矩形多边形裁剪（Sutherland–Hodgman）
    function _be_clip_edge(poly, inside, inter)
        out = Point2f[]
        isempty(poly) && return out
        prev = poly[end]
        pin = inside(prev)
        for cur in poly
            cin = inside(cur)
            if cin
                pin || push!(out, inter(prev, cur))
                push!(out, cur)
            elseif pin
                push!(out, inter(prev, cur))
            end
            prev = cur
            pin = cin
        end
        return out
    end

    function _be_clip_poly(poly, xmin, xmax, ymin, ymax)
        p = poly
        p = _be_clip_edge(p, q -> q[1] >= xmin, (a, b) -> begin
            t = (xmin - a[1]) / (b[1] - a[1])
            Point2f(xmin, a[2] + t * (b[2] - a[2]))
        end)
        p = _be_clip_edge(p, q -> q[1] <= xmax, (a, b) -> begin
            t = (xmax - a[1]) / (b[1] - a[1])
            Point2f(xmax, a[2] + t * (b[2] - a[2]))
        end)
        p = _be_clip_edge(p, q -> q[2] >= ymin, (a, b) -> begin
            t = (ymin - a[2]) / (b[2] - a[2])
            Point2f(a[1] + t * (b[1] - a[1]), ymin)
        end)
        p = _be_clip_edge(p, q -> q[2] <= ymax, (a, b) -> begin
            t = (ymax - a[2]) / (b[2] - a[2])
            Point2f(a[1] + t * (b[1] - a[1]), ymax)
        end)
        return p
    end

    # 线段裁剪（Liang–Barsky）：返回 (t0, t1) 或 nothing
    function _be_clip_segment(p, q, xmin, xmax, ymin, ymax)
        dx, dy = q[1] - p[1], q[2] - p[2]
        t0, t1 = 0.0, 1.0
        for (pp, qq) in ((-dx, p[1] - xmin), (dx, xmax - p[1]),
            (-dy, p[2] - ymin), (dy, ymax - p[2]))
            if pp == 0
                qq < 0 && return nothing
            else
                r = qq / pp
                if pp < 0
                    r > t1 && return nothing
                    r > t0 && (t0 = r)
                else
                    r < t0 && return nothing
                    r < t1 && (t1 = r)
                end
            end
        end
        return (t0, t1)
    end

    # 透明画布：坐标即原图像素坐标（左上角为原点，Y(y) = H - y）
    function _be_canvas(W, H)
        fig = Figure(size=(W, H); backgroundcolor=:transparent, figure_padding=0)
        ax = Axis(fig[1, 1]; backgroundcolor=:transparent,
            limits=(0, W, 0, H), aspect=DataAspect(),
            xgridvisible=false, ygridvisible=false,
            xticksvisible=false, yticksvisible=false,
            xticklabelsvisible=false, yticklabelsvisible=false,
            xlabelvisible=false, ylabelvisible=false,
            leftspinevisible=false, rightspinevisible=false,
            topspinevisible=false, bottomspinevisible=false)
        ax.xminorticksvisible[] = false
        ax.yminorticksvisible[] = false
        return fig, ax
    end

    # 15×15 均匀网格上的向量场箭头（长短随 |V| 线性缩放，固定箭头尺寸，裁剪到面板内）
    function _be_quiver!(ax, pn, M, H; Lmax=0.58)
        x0, x1, y0, y1, cx, cy, s = pn
        xmin, xmax = (x0 - cx) / s, (x1 - cx) / s
        ymin, ymax = (cy - y1) / s, (cy - y0) / s
        a, b, c, d = M
        gx = collect(range(-3, 3; length=15))
        maxmag = maximum(hypot(a * x + b * y, c * x + d * y) for x in gx, y in gx)
        k = Lmax / maxmag
        hl0, hw0, sw0 = 0.255, 0.155, 0.032
        verts = Point2f[]
        faces = CairoMakie.GeometryBasics.TriangleFace{Int}[]
        function emit(poly)
            length(poly) < 3 && return
            base = length(verts)
            append!(verts, poly)
            for i in (firstindex(poly) + 1):(lastindex(poly) - 1)
                push!(faces, CairoMakie.GeometryBasics.TriangleFace{Int}(
                    base + 1, base + i, base + i + 1))
            end
        end
        for x in gx, y in gx
            u = k * (a * x + b * y)
            v = k * (c * x + d * y)
            L = hypot(u, v)
            L < 1e-9 && continue
            ux, uy = u / L, v / L
            nx, ny = -uy, ux
            tip = Point2f(x + u, y + v)
            hl = min(hl0, 0.9 * L)
            hw = hw0 * clamp(hl / hl0, 0.35, 1.0)
            sw = sw0 * clamp(min(1.0, L / hl0), 0.55, 1.0)
            bx, by = tip[1] - hl * ux, tip[2] - hl * uy
            emit(_be_clip_poly([tip,
                Point2f(bx + hw / 2 * nx, by + hw / 2 * ny),
                Point2f(bx - hw / 2 * nx, by - hw / 2 * ny)], xmin, xmax, ymin, ymax))
            if L > hl
                emit(_be_clip_poly([
                    Point2f(x + sw / 2 * nx, y + sw / 2 * ny),
                    Point2f(bx + sw / 2 * nx, by + sw / 2 * ny),
                    Point2f(bx - sw / 2 * nx, by - sw / 2 * ny),
                    Point2f(x - sw / 2 * nx, y - sw / 2 * ny)], xmin, xmax, ymin, ymax))
            end
        end
        pverts = [Point2f(cx + pt[1] * s, H - (cy - pt[2] * s)) for pt in verts]
        mesh!(ax, pverts, faces; color=_BE_BLUE, shading=false)
        return ax
    end

    # 折线裁剪为若干条框内连续子折线
    function _be_clip_polyline(pts, pn, H)
        x0, x1, y0, y1, cx, cy, s = pn
        xmin, xmax = (x0 - cx) / s, (x1 - cx) / s
        ymin, ymax = (cy - y1) / s, (cy - y0) / s
        pieces = Vector{Vector{Point2f}}()
        cur = Point2f[]
        for i in firstindex(pts):(lastindex(pts)-1)
            p, q = pts[i], pts[i+1]
            r = _be_clip_segment(p, q, xmin, xmax, ymin, ymax)
            if r === nothing
                isempty(cur) || (push!(pieces, cur); cur=Point2f[])
                continue
            end
            t0, t1 = r
            a = Point2f(p[1] + t0 * (q[1] - p[1]), p[2] + t0 * (q[2] - p[2]))
            b = Point2f(p[1] + t1 * (q[1] - p[1]), p[2] + t1 * (q[2] - p[2]))
            if isempty(cur)
                cur = Point2f[a, b]
            elseif hypot(cur[end][1] - a[1], cur[end][2] - a[2]) < 1e-6
                push!(cur, b)
            else
                push!(pieces, cur)
                cur = Point2f[a, b]
            end
            if t1 < 1 - 1e-9
                push!(pieces, cur)
                cur = Point2f[]
            end
        end
        isempty(cur) || push!(pieces, cur)
        return [Point2f[Point2f(cx + pt[1] * s, H - (cy - pt[2] * s)) for pt in piece]
                for piece in pieces if length(piece) >= 2]
    end

    function _be_draw_curves!(ax, pn, H, curves; lw=2.6)
        for (pts, color) in curves
            for piece in _be_clip_polyline(pts, pn, H)
                lines!(ax, piece; color=color, linewidth=lw)
            end
        end
        return ax
    end

    # 坐标轴：实特征值面板画半轴着色的特征方向（负 x、正 y 暗红；正 x、负 y 暗橄榄）；
    # 复特征值面板无实特征方向，画普通黑色坐标轴。
    function _be_draw_axes!(ax, pn, H; complex=false)
        x0, x1, y0, y1, cx, cy, s = pn
        if complex
            lines!(ax, [x0, x1], [H - cy, H - cy]; color=_BE_DARK, linewidth=1.2)
            lines!(ax, [cx, cx], [H - y0, H - y1]; color=_BE_DARK, linewidth=1.2)
        else
            lines!(ax, [x0, cx], [H - cy, H - cy]; color=_BE_EIG_RED, linewidth=1.4)
            lines!(ax, [cx, x1], [H - cy, H - cy]; color=_BE_EIG_OLIVE, linewidth=1.4)
            lines!(ax, [cx, cx], [H - y0, H - cy]; color=_BE_EIG_RED, linewidth=1.4)
            lines!(ax, [cx, cx], [H - cy, H - y1]; color=_BE_EIG_OLIVE, linewidth=1.4)
        end
        return ax
    end

    # 重特征值面板坐标轴：a 星形结点所有方向均为特征方向，沿用半轴着色；
    # b 退化结点只有 y 轴为特征方向，x 轴用普通深色，y 轴用不稳定特征色暗红。
    function _be_draw_repeated_axes!(ax, pn, H, pi)
        if pi == 1
            return _be_draw_axes!(ax, pn, H; complex=false)
        end
        x0, x1, y0, y1, cx, cy, s = pn
        lines!(ax, [x0, x1], [H - cy, H - cy]; color=_BE_DARK, linewidth=1.2)
        lines!(ax, [cx, cx], [H - y0, H - y1]; color=_BE_EIG_RED, linewidth=1.4)
        return ax
    end

    # 方框、四边朝内主/次刻度、刻度标签、x/y 轴名与面板标签
    function _be_draw_frame!(ax, pn, H; tickfs=16.0, labfs=16.5, panelfs=35.0,
        xlabel="x", ylabel="y", panel="a", label_dy=0.0, label_dx=10.0)
        x0, x1, y0, y1, cx, cy, s = pn
        lines!(ax, Point2f[(x0, H - y0), (x1, H - y0), (x1, H - y1),
            (x0, H - y1), (x0, H - y0)]; color=_BE_DARK, linewidth=1.0)
        tseg = Point2f[]
        for v in -3:3
            px = cx + v * s
            for (ey, dir) in ((y1, -1), (y0, 1))
                push!(tseg, Point2f(px, H - ey), Point2f(px, H - (ey + dir * 5)))
            end
            py = cy - v * s
            for (ex, dir) in ((x0, 1), (x1, -1))
                push!(tseg, Point2f(ex, H - py), Point2f(ex + dir * 5, H - py))
            end
        end
        for v in range(-3.2, 3.2; step=0.2)
            isapprox(v, round(v); atol=1e-6) && continue
            px = cx + v * s
            for (ey, dir) in ((y1, -1), (y0, 1))
                push!(tseg, Point2f(px, H - ey), Point2f(px, H - (ey + dir * 2.5)))
            end
            py = cy - v * s
            for (ex, dir) in ((x0, 1), (x1, -1))
                push!(tseg, Point2f(ex, H - py), Point2f(ex + dir * 2.5, H - py))
            end
        end
        linesegments!(ax, tseg; color=_BE_DARK, linewidth=0.9)
        for v in -3:3
            txt = (v < 0 ? "−" : "") * string(abs(v))
            text!(ax, Point2f(cx + v * s, H - (y1 + 7)); text=txt,
                align=(:center, :top), fontsize=tickfs, color=_BE_DARK)
            text!(ax, Point2f(x0 - 3, H - (cy - v * s + 1.5)); text=txt,
                align=(:right, :center), fontsize=tickfs, color=_BE_DARK)
        end
        text!(ax, Point2f(x1 + label_dx, H - (cy + 3 + label_dy)); text=xlabel,
            align=(:left, :center), fontsize=labfs, color=_BE_DARK)
        text!(ax, Point2f(cx, H - (y0 - 6)); text=ylabel,
            align=(:center, :bottom), fontsize=labfs, color=_BE_DARK)
        text!(ax, Point2f(x0 - 25, H - (y0 - 45)); text=panel,
            align=(:left, :top), fontsize=panelfs, color=_BE_DARK, font=:bold)
        return ax
    end

    # 实特征值面板的解析轨线：a 不稳定结点 y=±C√|x|；b 稳定结点 y=±C x²；
    # c 鞍点 y=±C/√|x|；右侧两支红色，左上橙红，左下赭色。
    function _be_real_curves(pi)
        xmin, xmax = -3.32, 3.32
        if pi == 1
            C = 1.148
            xs_pos = collect(range(0, xmax; length=320))
            xs_neg = collect(range(xmin, 0; length=320))
            f = x -> C * sqrt(abs(x))
        elseif pi == 2
            C = 0.225
            xs_pos = collect(range(0, xmax; length=260))
            xs_neg = collect(range(xmin, 0; length=260))
            f = x -> C * x^2
        else
            C = 1.707
            xcut = (C / 3.5)^2
            xs_pos = collect(range(xcut, xmax; length=420))
            xs_neg = collect(range(xmin, -xcut; length=420))
            f = x -> C / sqrt(abs(x))
        end
        return [
            ([Point2f(x, f(x)) for x in xs_pos], _BE_RED),
            ([Point2f(x, -f(x)) for x in xs_pos], _BE_RED),
            ([Point2f(x, f(x)) for x in xs_neg], _BE_CORAL),
            ([Point2f(x, -f(x)) for x in xs_neg], _BE_OCHRE),
        ]
    end

    # 重特征值面板的解析轨线：a 星形结点为过原点的直线族（坐标轴另由 _be_draw_axes! 着色，
    # 这里补两对角线）；b 退化结点 J=[[1,0],[1,1]] 的轨线 y = x(C + ln|x|)，x>0 支下凹、
    # x<0 支上凸，均以 y 轴为切线方向。
    function _be_repeated_curves(pi)
        if pi == 1
            return [
                ([Point2f(-3.6, -3.6), Point2f(3.6, 3.6)], _BE_YELLOW),
                ([Point2f(-3.6, 3.6), Point2f(3.6, -3.6)], _BE_RED),
            ]
        end
        out = Tuple{Vector{Point2f},String}[]
        for (C, col_pos, col_neg) in ((-0.37875, _BE_RED, _BE_YELLOW),
            (-1.2280, _BE_ORANGE, _BE_RED))
            xs_pos = collect(range(0.0, 3.6; length=600))
            xs_neg = collect(range(-3.6, 0.0; length=600))
            f = x -> x == 0 ? 0.0 : x * (C + log(abs(x)))
            push!(out, ([Point2f(x, f(x)) for x in xs_pos], col_pos))
            push!(out, ([Point2f(x, f(x)) for x in xs_neg], col_neg))
        end
        return out
    end

    # 复特征值面板的对数螺线束：a 不稳定螺点 r = A e^{-θ}；b 稳定螺点 r = A e^{θ}；
    # c 中心为 r = 1、2、3 的同心圆（原图配色）。
    const _BE_SPIRAL_A = [(1.98, _BE_RED), (6.44, _BE_RED), (14.4, _BE_RED),
        (69.71, _BE_RED), (46.42, _BE_CORAL), (150.22, _BE_OCHRE),
        (2.96, _BE_ORANGE), (332.16, _BE_YELLOW)]
    const _BE_SPIRAL_B = [(2.0, _BE_RED), (6.49, _BE_RED), (68.59, _BE_RED),
        (333.6, _BE_RED), (149.25, _BE_CORAL), (45.9, _BE_OCHRE),
        (3.01, _BE_ORANGE), (14.32, _BE_YELLOW)]

    function _be_complex_curves(pi)
        out = Tuple{Vector{Point2f},String}[]
        if pi == 1
            for (A, col) in _BE_SPIRAL_A
                th = collect(range(log(A / 4.7), log(A / 0.004); length=900))
                r = A .* exp.(-th)
                push!(out, ([Point2f(r[i] * cos(th[i]), r[i] * sin(th[i]))
                             for i in eachindex(th)], col))
            end
        elseif pi == 2
            for (A, col) in _BE_SPIRAL_B
                th = collect(range(log(0.004 / A), log(4.7 / A); length=900))
                r = A .* exp.(th)
                push!(out, ([Point2f(r[i] * cos(th[i]), r[i] * sin(th[i]))
                             for i in eachindex(th)], col))
            end
        else
            th = collect(range(0, 2pi; length=600))
            for (rad, col) in ((1.0, _BE_RED), (2.0, _BE_ORANGE), (3.0, _BE_RED))
                push!(out, ([Point2f(rad * cos(t), rad * sin(t)) for t in th], col))
            end
        end
        return out
    end

    function _be_figure(kind)
        if kind == :real
            W, H = 1194, 419
            panels = [
                (44.0, 373.0, 48.0, 378.0, 208.5, 213.0, 49.5),
                (430.0, 760.0, 48.0, 378.0, 595.0, 213.0, 49.5),
                (826.0, 1156.0, 48.0, 378.0, 991.0, 213.0, 49.5),
            ]
            mats = [(2.0, 0.0, 0.0, 1.0), (-1.0, 0.0, 0.0, -2.0), (2.0, 0.0, 0.0, -1.0)]
            fig, ax = _be_canvas(W, H)
            for (i, pn) in enumerate(panels)
                _be_quiver!(ax, pn, mats[i], H)
                _be_draw_axes!(ax, pn, H; complex=false)
                _be_draw_curves!(ax, pn, H, _be_real_curves(i))
                _be_draw_frame!(ax, pn, H; panel=("a", "b", "c")[i], label_dx=10.0)
            end
            return fig
        elseif kind == :complex
            W, H = 1182, 403
            panels = [
                (38.0, 371.0, 37.0, 371.0, 204.5, 204.0, 49.92),
                (428.0, 761.0, 37.0, 371.0, 594.5, 204.0, 49.92),
                (817.0, 1150.0, 37.0, 371.0, 983.5, 204.0, 49.92),
            ]
            mats = [(1.0, 1.0, -1.0, 1.0), (-1.0, 1.0, -1.0, -1.0), (0.0, 1.0, -1.0, 0.0)]
            fig, ax = _be_canvas(W, H)
            for (i, pn) in enumerate(panels)
                _be_quiver!(ax, pn, mats[i], H)
                _be_draw_axes!(ax, pn, H; complex=true)
                _be_draw_curves!(ax, pn, H, _be_complex_curves(i))
                _be_draw_frame!(ax, pn, H; panel=("a", "b", "c")[i], label_dx=9.0)
            end
            return fig
        elseif kind == :repeated
            W, H = 798, 419
            panels = [
                (44.0, 373.0, 48.0, 378.0, 208.5, 213.0, 49.5),
                (430.0, 760.0, 48.0, 378.0, 595.0, 213.0, 49.5),
            ]
            mats = [(1.0, 0.0, 0.0, 1.0), (1.0, 0.0, 1.0, 1.0)]
            fig, ax = _be_canvas(W, H)
            for (i, pn) in enumerate(panels)
                _be_quiver!(ax, pn, mats[i], H)
                _be_draw_repeated_axes!(ax, pn, H, i)
                _be_draw_curves!(ax, pn, H, _be_repeated_curves(i))
                _be_draw_frame!(ax, pn, H; panel=("a", "b")[i], label_dx=10.0)
            end
            return fig
        else
            error("unknown figure kind: $kind")
        end
    end
end

# ╔═╡ Cell order:
# ╔═╡ 3dfa3b76-a111-59e4-8a5a-b055a89543df
# ╔═╡ dba57b99-7de7-54ac-ba2b-a266025c8922
# ╔═╡ c2de9109-e951-573e-807d-8ba5763995cc
# ╔═╡ 729ec3a3-6ace-5ddd-8418-970562a1bdc2
# ╔═╡ 81c9d99e-b8a9-5783-b4d9-a97f92451ff5
# ╔═╡ aa8b9b0b-9722-50a4-aae6-75f3b02f7f06
# ╔═╡ 7fe41ab3-d7ec-5ee4-a632-ee9e702d1000
# ╔═╡ 7fc966cf-00e2-549a-b5f9-6a7c0bee9fa6
# ╔═╡ f141f36c-02a6-55da-91d3-d95330fa8794
# ╔═╡ b306034d-209e-56aa-93d1-686708648d18
# ╔═╡ f7357717-d94c-5b8c-9591-45f65afdd0ab
# ╔═╡ 7ca87650-d84b-5834-b064-9741f5130a08
# ╔═╡ 2d5b72ea-1113-588b-a4a5-e7eaac48af1b
# ╔═╡ 6298d9f8-d11e-5c68-8a3f-9af153d022c3
# ╔═╡ 05d70abf-2377-5e6b-82cc-049456ed0e7c
# ╔═╡ f6b0e381-69bf-5f75-b1ac-52d5938cc759
# ╔═╡ 79c3b214-7e80-5735-ab02-27ff2705317c
# ╔═╡ b213d6e3-e250-5a2c-abec-db07a0c64cce
# ╔═╡ 77fa7ede-0e40-51c1-86fc-9a5537c81576
# ╔═╡ 48348f2c-8a9d-5c60-97ff-5d42ec47913d
# ╔═╡ 502363f2-9f18-46b7-87f1-e4f30ef8279d
# ╔═╡ 204ef260-3ac7-494d-9a76-99df0c2abc31
# ╔═╡ fdbb1459-252f-4768-ae21-d1b5e4a883fc
# ╔═╡ 82c41dc5-92e2-45a2-b7c6-fa5b91128f47
# ╔═╡ 4af91618-045a-4162-9a92-19e1657602f8
# ╔═╡ 4376758d-82c6-4077-bec3-9f189412b850
# ╔═╡ 4b0d4fd4-2ab0-4118-89c5-2581dfd59f06
# ╔═╡ cee9b9fd-9928-48ce-b9a4-57ce0707f041
# ╔═╡ 5ee5cac2-9128-47d6-8c2f-927d167151ec
# ╔═╡ 2f9d36e4-eba2-482b-a2b2-61bd0cb6f67e
# ╔═╡ c16ccf4d-c62e-4712-a0bc-984987b77fea
# ╔═╡ 1c3715a4-04e0-4484-aac1-eebd4354192e
# ╔═╡ 79d4efbd-dca8-4eeb-938c-ab5ddcb50db8
# ╔═╡ 0ad13468-f356-414b-a4c7-3d2d4d9b14a0
# ╔═╡ 39fde4d6-ef64-4f06-a768-a3abac6f05a4
# ╔═╡ 99fff659-0cd1-46c4-aa20-4a6297d76bb6
# ╔═╡ ff130654-a553-4341-9677-1a8404c43645
# ╔═╡ 72c1437e-44c6-4313-95b7-c7d7688189dd
# ╔═╡ 79a5dd65-0cf0-469e-9e40-c3dd8b45268e
# ╔═╡ 8a62dddd-12ac-42b7-b2d4-bddf1a2c58b7
# ╔═╡ a28757c9-bd96-4045-a8ef-3e20e44e212a
# ╔═╡ 20f51c52-54a2-4645-905c-476cf734aa71
# ╔═╡ c298764e-8e6a-4ac2-ad02-80c96b5a90f3
# ╔═╡ 020b15d1-8e32-4f37-bf01-bcba10367700
# ╔═╡ f02b6779-ab9b-44ff-b562-56da73419da6
# ╔═╡ 8693d169-368f-4f2a-9c6f-2d43210e5703
# ╔═╡ eb83ea1a-a6df-43e6-a2c4-c2791d7c0ad5
# ╔═╡ 2eb4f4e3-45b1-4de6-a0e2-b06c89de946c
# ╔═╡ 5cd10d79-2da0-4934-9fbd-72f2d920324a
# ╔═╡ f1f850f9-f633-4c18-b450-e1cad07560b2
# ╔═╡ 9d10da5e-c785-4463-9c5a-4167a9879510
# ╔═╡ e78d4b5f-c5d3-4858-b03c-f5011bb3fe0c
# ╔═╡ 83a2acfe-5615-4c6a-b8b5-8dc5e704dbb3
# ╔═╡ 590fbf45-5374-431e-bcea-1ed428dcab62
# ╔═╡ b07656a2-c5be-40b3-8efa-711f3c7dc002
# ╔═╡ b8eb93a9-10a7-4813-84fa-1cf1e693171f
# ╔═╡ 7ac44751-e081-47a9-8bba-b69dab48a76c
# ╔═╡ 29f1a741-5fc7-4525-ad60-64d5ca4217b2
# ╔═╡ aa3780ba-9bac-46bf-b452-7e3113898fa1
# ╔═╡ 1823a5e9-e68d-4089-af80-458677e38b5c
# ╔═╡ 4174051f-5062-4a2a-9c38-e1cad7c1429f
# ╔═╡ 14328a52-a694-4dd3-9fd0-998298477bf4
# ╔═╡ b8a20108-c789-437f-8d0c-ec0d55399fa6
# ╔═╡ 799349ca-f1e9-41bb-90a6-2d24c42238e8
# ╔═╡ 65cbc379-b04f-41ef-b765-9e2d7a4952f0
# ╔═╡ 35fb9160-4c01-4fac-aa49-a50424881d2a
# ╔═╡ 3625a1c6-90c3-48cb-803a-bcc36136e0bc
# ╔═╡ 51ae1609-556d-4ebe-8b20-778dca30b565
# ╔═╡ 5db3e76f-849b-45d0-96a1-9bcc8d7f386f
# ╔═╡ 8e982b8c-86eb-4aec-8324-6801d43d3d89
# ╔═╡ 96ad789e-52ae-43f4-91c6-c92386a7e2ee
# ╔═╡ a21692f4-8317-41bc-9c99-cd553114507e
# ╔═╡ aec8ebf0-4c91-473a-aee8-c31b7ff83528
# ╔═╡ 516f5ed6-0239-43eb-8ac1-3a67dce58c3f
# ╔═╡ de8a35ba-9d8b-48e6-9a43-5c06684a020d
# ╔═╡ 949365f7-1c3f-43a4-aaf8-caf027020420
# ╔═╡ 3525d241-e00b-440d-b211-1434461139c0
# ╔═╡ d6af549a-1ac7-4ad8-be09-169abb92242f
# ╔═╡ e528bd8e-c6ec-4b8b-8e81-dcd6def14543
# ╔═╡ 2d699a4d-99d0-4b5e-ba79-dae0913e0336
# ╔═╡ 2450f6d7-072a-4a7c-b47b-2cd665fb30ed
# ╔═╡ 855845a2-9580-4b24-84e1-a9207d8f1ebe
# ╔═╡ b3b5b500-b9d9-4366-8e97-d1f0990c06fc
# ╔═╡ 5b93f2a0-113d-41b1-aa21-133b204d6851
# ╔═╡ 9aac3782-70ae-4a09-b4b3-fceaaecbf557
# ╔═╡ 929662c7-a263-4e8e-8538-ac0458ceb3d7
# ╔═╡ c12c76f6-3e47-45ff-a214-4c24c4491c6c
# ╔═╡ 8809af6b-dddd-42ef-8989-44f852272896
# ╔═╡ 032562fd-8f6e-429e-9b54-ca49de66e808
# ╔═╡ 5e33dd22-d14e-48da-b576-83e28c706f3c
# ╔═╡ 87044401-22df-4d0c-9917-cd39ab3fc9bb
# ╔═╡ ab6952c1-6e9a-421f-b462-0a799e4b9b08
# ╔═╡ 6b4c766c-7f47-4063-80f8-954f09d60480
# ╔═╡ 34b91eb8-f7de-4f16-b180-fb13efb38884
# ╔═╡ d1b193dc-91f2-4325-a64c-a066da362a43
# ╔═╡ 487c6674-6d18-4aa9-9505-291a00a8185b
# ╔═╡ 8314f6e9-631d-43cb-aaf6-8a91a96dbc15
# ╔═╡ c4fc4ade-5554-4ce8-88f9-0b9742111cef
# ╔═╡ f97a866f-db6b-44b0-9f25-326817fa1cbd
# ╔═╡ 9fc69fac-faa2-4aa1-9b0e-1ae340bc832d
# ╔═╡ 121ccbf9-8fe5-4c65-a802-ec2bb52ae1b0
# ╔═╡ 1358fb49-308d-4339-8230-822e8844b843
# ╔═╡ acd10daa-fc64-406a-98a8-2bf1b9095eb5
# ╔═╡ 53ff3656-c4f0-4f78-9f7f-c6522e8b03e3
# ╔═╡ 53f24ed5-996c-43f2-9fc0-6709fad20960
# ╔═╡ 6dced5db-9bc2-4b79-9087-b46c4c915f69
# ╔═╡ 5ddd3f12-efcd-45b6-aa71-52b47da456d8
# ╔═╡ 693e7d64-cedc-42f0-aa5d-a18c2f246234
# ╔═╡ 482684b3-1007-4a2c-b986-fb9d136e2e73
# ╔═╡ ddd6682d-5a6a-44f2-a72f-492ecca186e9
# ╔═╡ b643ab67-d1da-4783-b825-6a2a2ad0129f
# ╔═╡ 06d8836b-de4f-4f84-99e6-38c992d15465
# ╔═╡ a3f7996a-b7f0-49eb-8090-1c790fcf524f
# ╔═╡ 4491d6fa-f393-4cb1-a7b8-d748d48ad6c2
# ╔═╡ 87139351-749d-4f53-a3eb-dadcf1d9ec3a
