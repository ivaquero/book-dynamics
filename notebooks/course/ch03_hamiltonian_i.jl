### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 3
#> section = 1
#> order = 3
#> title = "第 3 章 哈密顿系统 I"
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

# ╔═╡ 34286146-5071-5bc0-a33f-d1dcd9bda44f
md"""
# 第 3 章 哈密顿系统 I

对应 Typst 源文件：`03-哈密顿系统I.typ`。

代码来源：`julia/ch03/ch03_*.jl`（共 2 个脚本）。
"""

# ╔═╡ 050199d6-4d2f-5a65-9fd5-529d5d778665
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 5e97c6d2-c79c-5f71-84b9-a3b9ad1b0e80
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

# ╔═╡ dd7a2adc-2f69-525c-8cc5-978a2b2f2649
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

# ╔═╡ 7132679f-ce80-5209-98cc-e786c6f0df19
md"""
### `ch03_duffing.jl`
"""

# ╔═╡ 0aa8255a-2680-56c5-85a5-c6e0be6c978e
let
    _FIGURE_TMP_READY
    # Duffing 微扰：eps*x³ 项相对简谐振子的累积偏差
    # 运行（仓库根目录）：julia --project julia/ch03/ch03_duffing.jl
    # 输出：images/duffing-perturbation.png


    function create_duffing_plot()
        eps = 0.01
        u0 = [1.0, 0.0]
        tspan = (0.0, 100.0)

        # 细步长积分后每 4 点取 1，得到 2000 个绘图点，贴近 python solve_ivp 的精度
        traj, ts = solve_traj(duffing_simple, u0, (eps=eps,), tspan, 8000)
        idx = 1:4:8000
        t, x = ts[idx], traj[1, idx]
        perturb = x .- cos.(t)

        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="t", ylabel="xₙ − x₀")
        lines!(ax, t, perturb)

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_duffing_plot()
        return fig, Dynamics.save(fig, "duffing-perturbation")
    end

    _show_result(main())
end

# ╔═╡ 17fb2c45-176f-55be-8af7-9d3d37ad69aa
md"""
### `ch03_hamiltonian.jl`
"""

# ╔═╡ 2b69025a-6e46-53f5-8be6-c3c3801d386c
let
    _FIGURE_TMP_READY
    # 哈密顿量 H(θ, ϕ) = ϕ²/2 − 5cos(θ) 的等高线与曲面
    # 运行（仓库根目录）：julia --project julia/ch03/ch03_hamiltonian.jl
    # 输出：images/hamiltonian.png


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

    _show_result(main())
end

# ╔═╡ fa6d21bf-047d-49c9-a4d6-4e800061b555
md"""
## 交互小节：二阶常微分方程

迁移自 `math_03_ode_2nd.jl`，保留原有交互控件。
"""

# ╔═╡ 566e1c62-4f6c-4873-8740-02869220a2e2
begin
    using PlutoUI
    using PlutoUI: Button, Slider
end


# ╔═╡ 0faf2638-2f5b-49c5-9f46-6d02ae88fd65
md"### Add Packages"

# ╔═╡ 34b26c77-9082-4a5c-97e9-65197c0e4499
md"### Projectile Motion"

# ╔═╡ c87baed8-678f-4aa5-8e6a-c48d17ffd944
md"#### Describe Problem"

# ╔═╡ 338dc19a-2f84-4888-a3c1-2ea7d6d0b1f3
md"##### 1st Order Ordinary Differential Equation"

# ╔═╡ 97ad2afd-783b-45d8-91b0-b62be27b53a7
md"##### Relationship between Position, Velocity and Acceleration"

# ╔═╡ ac0df12a-7c35-4a16-9136-02da1b7ad8e7
md"$u = position$"

# ╔═╡ a9aa4f96-19b3-4c19-b935-1835e32cd573
md"First Order Derivative of Position with respect to Time:"

# ╔═╡ 3e79883d-b83c-4c4c-93d4-80e738597b15
md"$\frac{du}{dt} = velocity$"

# ╔═╡ 62666896-c052-4d2b-b141-74d15cb7dde4
md"First Order Derivative of Velocity with respect to Time:"

# ╔═╡ e5e70396-24e4-48ac-b4be-fe7b2ef9939d
md"$\frac{dv}{dt} = acceleration$"

# ╔═╡ ddb8753f-fb41-4009-b723-1974ef22e40c
md"Example: Meters per Second per Second:"

# ╔═╡ da549d49-cb6d-4c15-872d-8eaf1c5429e6
md"$\frac{m}{s^2}$"

# ╔═╡ 30842500-9cf0-47f5-a724-0b081a87c56c
md"##### 2nd Order Ordinary Differential Equation"

# ╔═╡ 1d6265fc-4d07-4d37-afa1-c031573b67f4
md"Second Derivative of Position with respect to Time:"

# ╔═╡ 6b9756d1-542c-4025-bbd5-a903290d0586
md"$\frac{d^2u}{dt^2} = acceleration$"

# ╔═╡ e7c84277-f13f-412c-8545-4d44d529527c
md"##### DifferentialEquations.jl"

# ╔═╡ dc4fbeb0-33dc-4f4c-8982-e7828c153465
md"$\frac{d^2u}{dt^2} = f(du, u, p, t)$"

# ╔═╡ 2c45d760-0904-4d4f-a356-a256954a8c14
md"where $u$ is the unknown function and $du$ is the first derivative of $u$ with respect to $t$."

# ╔═╡ 19df66e2-47e4-42ac-a8aa-134c98a22c22
md"###### Projectile Motion Problem"

# ╔═╡ d1bb5017-3885-4687-8213-843cef2ab67d
md"$f(du, u, p, t) = [0, g]$"

# ╔═╡ 13ddcc8c-da67-4e0d-8fde-331b84ca8fc3
md"where $g$ is the frictionless, free fall gravitational acceleration."

# ╔═╡ f44e1ff2-2d8b-426d-b7c5-ec28b730563e
md"#### Define Function"

# ╔═╡ da27fc1e-0421-4dd8-8ebe-8183287c71c6
md"##### Gravitational Accelerations in $\frac{m}{s^2}$"

# ╔═╡ a2021e5b-006f-41a3-8dd2-c9ade478f056
md"Source: [Wikipedia Article](https://en.wikipedia.org/wiki/Gravitational_acceleration)"

# ╔═╡ b781a1f4-b7cb-4302-9c80-0e5029a9398e
const g_EARTH = -9.8067

# ╔═╡ b3f414b7-adb1-494a-9ac5-5cda511c9e64
const g_MOON = -1.625

# ╔═╡ f90f6334-f115-4377-878f-e1034e531548
const g_MARS = -3.728

# ╔═╡ bcf437e3-20b3-433b-9114-6bf73b118e9a
md"#### Assign Variables"

# ╔═╡ a015c2ba-ebd5-407d-b91b-f84c09564544
md"##### du: Velocity in Meters per Second"

# ╔═╡ 21700171-09ea-4cfd-ba45-8d93274d1df1
md"$\cos θ = \frac{\text{adjacent}}{\text{hypotenuse}} = \frac{vx}{v}$"

# ╔═╡ 9d0609c6-76aa-4f31-8a86-762c3f046e7d
md"$\sin θ = \frac{\text{opposite}}{\text{hypotenuse}} = \frac{vy}{v}$"

# ╔═╡ 2455e072-4c0a-4602-b1a5-209c689a30f4
md"##### u: Position in Meters"

# ╔═╡ 1f9767f5-3a79-4268-bf77-f8731952bb5e
x_begin = 0.0

# ╔═╡ fd6eb80d-6038-46f3-8b31-4a3aed5aeb0e
y_begin = 0.0

# ╔═╡ e9e60ff0-6ba8-4dc2-9cd0-a48a030c4bab
u_begin = [x_begin, y_begin]

# ╔═╡ fa7c8b5c-3bc1-4315-a586-09b7cb449bab
md"##### t: Time in Seconds"

# ╔═╡ f8531ff2-c30b-4130-acc6-52d4ad4df7da
t_begin = 0.0

# ╔═╡ 54ddb0a9-081b-4b96-a7f9-2b589e07b11c
md"#### Define ODE Problem"

# ╔═╡ 4f33788e-c794-4eda-847f-dfed05f7ba7a
md"#### Solve Problem"

# ╔═╡ 5ae8bff0-1bb5-46e8-a185-fbdca05219c9
md"#### Plot Solution"

# ╔═╡ cc1d6c32-2317-4f47-ae06-038c0a2a3ca7
@bind select_g Select(["Earth", "Moon", "Mars"])

# ╔═╡ bff04074-29d6-4d05-8ce6-f3465784437b
if select_g == "Moon"
    g = g_MOON
elseif select_g == "Mars"
    g = g_MARS
else
    g = g_EARTH
end

# ╔═╡ 9a3e1fe7-b615-44a5-bab8-6e3714d7f26b
f(du, u, p, t) = [0, g]

# ╔═╡ d81e1533-73b5-4080-b563-d25627a1f456
md"Seconds: $(@bind t_end Slider(0.0:0.1:20.0; default=20, show_value=true))"

# ╔═╡ f4e61277-9a7c-49d6-8452-4e8e72e86f6c
tspan = (t_begin, t_end)

# ╔═╡ cb87c3bf-4222-49dd-a3dd-bbc98da24cdc
md"Initial Velocity (m/s): $(@bind v_begin Slider(50.0:150.0; default=100, show_value=true))"

# ╔═╡ 3457c9b2-6016-4819-9285-d3a74bd2b6de
md"Angle in Degrees: $(@bind θ Slider(0.0:90.0; default=45, show_value=true))"

# ╔═╡ c7e712b0-52e5-4eb6-ba23-f0f97a19f1ad
vx_begin = cosd(θ) * v_begin

# ╔═╡ 2f243675-5056-4d2a-9285-7e76f35165c8
vy_begin = sind(θ) * v_begin

# ╔═╡ 27013cc9-8f42-4664-ba10-caf290b01096
du_begin = [vx_begin, vy_begin]

# ╔═╡ 2fc4f1d0-ab28-4f46-a4c9-70c67e3aa375
prob = SecondOrderODEProblem(f, du_begin, u_begin, tspan)

# ╔═╡ f7d28e8d-f4eb-4d04-aaf0-d97eb1649c07
sol = solve(prob)

# ╔═╡ dca9fc8d-bde1-4900-9c86-09b768f9018e
sol(20)[1]

# ╔═╡ 02b50130-3ea0-4c18-82b8-019d3b411ee5
sol(20)[4]

# ╔═╡ 41c163e0-6199-4354-b9d1-95c36e42a10d
md"""
x Position (m): $(round(sol(t_end)[3]; digits = 2)) |
y Position (m): $(round(sol(t_end)[4]; digits = 2)) |
x Velocity (m/s): $(round(sol(t_end)[1]; digits = 2)) |
y Velocity (m/s): $(round(sol(t_end)[2]; digits = 2))
"""

# ╔═╡ 9e033be4-c147-449d-9f5c-5b01eee0ba6f
begin
    fig = Figure()

    ax = Axis(fig[1, 1],
        title="Projectile Motion (All Values)",
        xlabel="Time in Seconds",
        ylabel="Velocity (m/s) | Position (m)")

    labels = ["x Velocity", "y Velocity", "x Position", "y Position"]

    for (col, label) in enumerate(labels)
        lines!(ax, sol.t, sol[col, :], linewidth=2, label=label)
    end

    axislegend()
    fig
end

# ╔═╡ c488a542-9547-4b2b-8ead-15b50278c95f
begin
    fig2 = Figure()

    ax2 = Axis(fig2[1, 1],
        title="Projectile Motion (Trajectory)",
        xlabel="x Position (m)",
        ylabel="y Position (m)")

    lines!(ax2, sol[3, :], sol[4, :], linewidth=2)

    fig2
end

# ╔═╡ 6c1fef00-a51e-4700-ae09-ab77159b36ae
md"### Simple Harmonic Motion"

# ╔═╡ aff1b4dc-615c-488d-a65c-6f97a11dd0c7
md"Source: [Wikipedia Article](https://en.wikipedia.org/wiki/Simple_harmonic_motion)"

# ╔═╡ eb9bc6e1-d2c3-435b-b34c-36d1e833ac24
md"#### Describe Problem"

# ╔═╡ 27296f92-9646-4e51-be40-fe56d06b212c
md"##### Second Order Ordinary Differential Equation"

# ╔═╡ 39a5c611-8dab-43e0-adb0-beed2c86ffbf
md"From Hooke's Law:"

# ╔═╡ 3f783d95-9c1e-458c-bd30-bd7fd9fa78bf
md"$F_s = -kx$"

# ╔═╡ d7e2de41-e745-4374-835e-46d397433a0d
md"where $F_s$ is the restoring force of the spring, $k$ is a positive number, characteristic of the spring and $x$ is the displacement from the equilibrium (or mean) position."

# ╔═╡ 0913c926-5158-45f9-b269-abcffe58878f
md"From Newton's Second Law of Motion:"

# ╔═╡ 3b0cea44-50ea-4581-aabd-48359cf2d319
md"$F = ma$"

# ╔═╡ a637d705-3f93-4f84-973c-307df243f0a8
md"where $m$ is the mass of the object and $a$ is the acceleration."

# ╔═╡ b74ac115-09fc-48c7-a775-b381d47c6f4d
md"From the last tutorial:"

# ╔═╡ 4bdfad2e-3165-40d9-a4f5-c1c58c36d91a
md"$a = \frac{d^2x}{dt^2}$"

# ╔═╡ 4334c0fe-237e-4176-a4b4-2aab7d4e8aea
md"where the acceleration, $a$, is the second derivative of position, $x$, with respect to time."

# ╔═╡ 0c97a40e-d80c-4a26-b6f0-a352484b9cdb
md"Combine equations:"

# ╔═╡ 7d9a2100-c797-4406-b52c-865e5717337d
md"$F = m \frac{d^2x}{dt^2} = -kx$"

# ╔═╡ e1ba1c7b-375a-4042-98fd-2018a670c594
md"$\frac{d^2x}{dt^2} = - \frac{k}{m} x$"

# ╔═╡ 35ed624c-089d-498f-a16b-05ace5bc082e
md"\"where $m$ is the inertial mass of the oscillating body, $x$ is the displacement from the equilibrium (or mean) position and $k$ is a constant (the spring constant for a mass on a spring).\" -- Wikipedia"

# ╔═╡ e09681d0-fac8-47e3-a349-012f6584fafc
md"##### DifferentialEquations.jl"

# ╔═╡ 74d798cc-2997-4d11-a816-031593e9d586
md"$\frac{d^2u}{dt^2} = f(du, u, p, t)$"

# ╔═╡ ee1f260c-a02d-41fa-8d65-9899f35ff58e
md"##### Simple Harmonic Motion Problem"

# ╔═╡ ea7f03e7-71b5-441b-a8c0-4e1a86f0dd20
md"$f(du, u, p, t) = - \frac{p[1]}{p[2]} u$"

# ╔═╡ 3704af0b-b6d9-4355-bdca-0b7178fdb3da
md"#### Define Julia Function"

# ╔═╡ ef0fce34-049a-4417-bc29-54c0559ef8a8
function harmonic(du, u, p, t)
    dx = du
    x = u
    k, m = p
    -(k / m) * x
end

# ╔═╡ 1ccf30b3-e778-4511-9b10-fe7015bf90d3
md"#### Assign Variables"

# ╔═╡ 0f599a29-7314-4e03-93b3-e9d9606d2906
md"##### du: Velocity in Meters per Second"

# ╔═╡ eb766fd9-15dd-4308-bb51-4776c5e44809
dx_begin = 0.0

# ╔═╡ 235bed91-7e99-4ea7-8328-b8d3e1f08292
md"##### u: Position in Meters"

# ╔═╡ c28a4990-b6b2-4e71-8b4c-479a3715ca95
md"##### p: Parameters"

# ╔═╡ 598664c1-9b74-4184-bd41-c7c5274c57c7
md"##### k: Spring Constant in Newtons per Meter"

# ╔═╡ 60910bb8-21fe-4d02-b3c0-887c397947ba
md"##### m: Mass in Kilograms"

# ╔═╡ ec9ca172-7933-4dee-be0b-6531f31d5d76
md"##### t: Time in Seconds"

# ╔═╡ 5a15f2b3-c41f-4dd4-9f4c-ea9a2cbb3344
md"#### Define Second Order ODE Problem"

# ╔═╡ 19d101b8-b743-4dbb-b3ad-e020601a8210
md"#### Solve Problem"

# ╔═╡ 71b7802c-2d3d-4532-81ba-ee08e6979eee
md"#### Plot Solution"

# ╔═╡ 129e2a69-7fee-4136-8796-2a4d5a9beec7
@bind reset Button("Reset Sliders")

# ╔═╡ 19c38195-4601-4e8d-94eb-2d2135061291
begin
    reset
    md"""
    Time (seconds): $(@bind tm_end Slider(0.0:0.01:20.0; default=20, show_value=true)) |
    Initial Position (m): $(@bind xx_begin Slider(-0.25:0.01:0.25; default=0.25, show_value=true))
    """
end

# ╔═╡ 010d8b1d-abcd-432a-a7fc-0221d62e7d81
tmspan = (t_begin, tm_end)

# ╔═╡ 78ae071d-0508-4fe7-8e87-8683c2829961
begin
    reset
    md"""
    Spring Constant (N/m): $(@bind k Slider(0.5:0.01:2.0; default=1, show_value=true)) |
    Mass (kg): $(@bind m Slider(0.5:0.01:2.0; default=1.0, show_value=true))
    """
end

# ╔═╡ cc9ced7d-8b18-4f34-abd3-e96e9e9e8418
p = [k, m]

# ╔═╡ fcb2d0e0-5a6f-4b28-9f50-cda65e215068
probm = SecondOrderODEProblem(harmonic, dx_begin, xx_begin, tmspan, p)

# ╔═╡ 797615d0-63f6-41c2-980e-fdd4157ea4c3
solm = solve(probm)

# ╔═╡ af35714f-a776-4fce-b3f8-79eeba3fcef7
position = solm(tm_end)[2]

# ╔═╡ 3bd6f690-cf39-4901-9f3b-4312893b498c
velocity = solm(tm_end)[1]

# ╔═╡ 02fa1c1a-f122-440f-a5f6-5f18edccc5d2
acceleration = -k / m * position

# ╔═╡ 873ef752-3b21-4eb9-a5fa-33f1d03578e1
begin
    fig3 = Figure()

    ax3 = Axis(fig3[1, 1],
        title="Simple Harmonic Motion (All Values)",
        xlabel="Time (seconds)",
        ylabel="Velocity (m/s) | Position (m)")

    labels2 = ["Position", "Velocity"]

    for (col, label) in enumerate(labels2)
        lines!(ax3, solm.t, solm[col, :], linewidth=2, label=label)
    end

    fig3
end

# ╔═╡ 09298b0a-861b-46d8-a086-15abb065d13b
begin
    fig4 = Figure()

    ax4 = Axis(fig4[1, 1],
        title="Simple Harmonic Motion (Phase Space)",
        xlabel="Position (m)",
        ylabel="Velocity (m/s)")

    lines!(ax4, solm[2, :], solm[1, :], linewidth=2)
    scatter!(ax4, position, velocity, color=:red, markersize=10)
    xlims!(ax4, -0.5, 0.5)
    ylims!(ax4, -0.5, 0.5)

    fig4
end

# ╔═╡ 1306eb95-cd08-4fc2-b4c9-f2a35d711767
md"#### Appendix: Period (T)"

# ╔═╡ 958ebd98-5591-402f-88d5-de89931c8a9d
md"$T = 2 π \sqrt{\frac{m}{k}}$"

# ╔═╡ 9ffd8cdf-11d3-40d4-adb4-1c04cf2c2791
period = 2 * pi * sqrt(m / k)

# ╔═╡ 54310816-2a8d-4ae8-b695-00113336b760
md"""
Position (m): $(round(position; digits = 2)) |
Velocity (m/s): $(round(velocity; digits = 2)) |
Acceleration (m/s/s): $(round(acceleration; digits = 2)) |
Period (s): $(round(period; digits = 2))
"""

# ╔═╡ 573b87c7-fd97-4f65-b58e-4d9cf17ec6a3
md"""
Position (m): $(round(position; digits = 2)) |
Velocity (m/s): $(round(velocity; digits = 2)) |
Acceleration (m/s/s): $(round(acceleration; digits = 2)) |
Period (s): $(round(period; digits = 2))
"""

# ╔═╡ Cell order:
# ╔═╡ 34286146-5071-5bc0-a33f-d1dcd9bda44f
# ╔═╡ 050199d6-4d2f-5a65-9fd5-529d5d778665
# ╔═╡ 5e97c6d2-c79c-5f71-84b9-a3b9ad1b0e80
# ╔═╡ dd7a2adc-2f69-525c-8cc5-978a2b2f2649
# ╔═╡ 7132679f-ce80-5209-98cc-e786c6f0df19
# ╔═╡ 0aa8255a-2680-56c5-85a5-c6e0be6c978e
# ╔═╡ 17fb2c45-176f-55be-8af7-9d3d37ad69aa
# ╔═╡ 2b69025a-6e46-53f5-8be6-c3c3801d386c
# ╔═╡ fa6d21bf-047d-49c9-a4d6-4e800061b555
# ╔═╡ 566e1c62-4f6c-4873-8740-02869220a2e2
# ╔═╡ 0faf2638-2f5b-49c5-9f46-6d02ae88fd65
# ╔═╡ 34b26c77-9082-4a5c-97e9-65197c0e4499
# ╔═╡ c87baed8-678f-4aa5-8e6a-c48d17ffd944
# ╔═╡ 338dc19a-2f84-4888-a3c1-2ea7d6d0b1f3
# ╔═╡ 97ad2afd-783b-45d8-91b0-b62be27b53a7
# ╔═╡ ac0df12a-7c35-4a16-9136-02da1b7ad8e7
# ╔═╡ a9aa4f96-19b3-4c19-b935-1835e32cd573
# ╔═╡ 3e79883d-b83c-4c4c-93d4-80e738597b15
# ╔═╡ 62666896-c052-4d2b-b141-74d15cb7dde4
# ╔═╡ e5e70396-24e4-48ac-b4be-fe7b2ef9939d
# ╔═╡ ddb8753f-fb41-4009-b723-1974ef22e40c
# ╔═╡ da549d49-cb6d-4c15-872d-8eaf1c5429e6
# ╔═╡ 30842500-9cf0-47f5-a724-0b081a87c56c
# ╔═╡ 1d6265fc-4d07-4d37-afa1-c031573b67f4
# ╔═╡ 6b9756d1-542c-4025-bbd5-a903290d0586
# ╔═╡ e7c84277-f13f-412c-8545-4d44d529527c
# ╔═╡ dc4fbeb0-33dc-4f4c-8982-e7828c153465
# ╔═╡ 2c45d760-0904-4d4f-a356-a256954a8c14
# ╔═╡ 19df66e2-47e4-42ac-a8aa-134c98a22c22
# ╔═╡ d1bb5017-3885-4687-8213-843cef2ab67d
# ╔═╡ 13ddcc8c-da67-4e0d-8fde-331b84ca8fc3
# ╔═╡ f44e1ff2-2d8b-426d-b7c5-ec28b730563e
# ╔═╡ da27fc1e-0421-4dd8-8ebe-8183287c71c6
# ╔═╡ a2021e5b-006f-41a3-8dd2-c9ade478f056
# ╔═╡ b781a1f4-b7cb-4302-9c80-0e5029a9398e
# ╔═╡ b3f414b7-adb1-494a-9ac5-5cda511c9e64
# ╔═╡ f90f6334-f115-4377-878f-e1034e531548
# ╔═╡ bcf437e3-20b3-433b-9114-6bf73b118e9a
# ╔═╡ a015c2ba-ebd5-407d-b91b-f84c09564544
# ╔═╡ 21700171-09ea-4cfd-ba45-8d93274d1df1
# ╔═╡ 9d0609c6-76aa-4f31-8a86-762c3f046e7d
# ╔═╡ 2455e072-4c0a-4602-b1a5-209c689a30f4
# ╔═╡ 1f9767f5-3a79-4268-bf77-f8731952bb5e
# ╔═╡ fd6eb80d-6038-46f3-8b31-4a3aed5aeb0e
# ╔═╡ e9e60ff0-6ba8-4dc2-9cd0-a48a030c4bab
# ╔═╡ fa7c8b5c-3bc1-4315-a586-09b7cb449bab
# ╔═╡ f8531ff2-c30b-4130-acc6-52d4ad4df7da
# ╔═╡ 54ddb0a9-081b-4b96-a7f9-2b589e07b11c
# ╔═╡ 4f33788e-c794-4eda-847f-dfed05f7ba7a
# ╔═╡ 5ae8bff0-1bb5-46e8-a185-fbdca05219c9
# ╔═╡ cc1d6c32-2317-4f47-ae06-038c0a2a3ca7
# ╔═╡ bff04074-29d6-4d05-8ce6-f3465784437b
# ╔═╡ 9a3e1fe7-b615-44a5-bab8-6e3714d7f26b
# ╔═╡ d81e1533-73b5-4080-b563-d25627a1f456
# ╔═╡ f4e61277-9a7c-49d6-8452-4e8e72e86f6c
# ╔═╡ cb87c3bf-4222-49dd-a3dd-bbc98da24cdc
# ╔═╡ 3457c9b2-6016-4819-9285-d3a74bd2b6de
# ╔═╡ c7e712b0-52e5-4eb6-ba23-f0f97a19f1ad
# ╔═╡ 2f243675-5056-4d2a-9285-7e76f35165c8
# ╔═╡ 27013cc9-8f42-4664-ba10-caf290b01096
# ╔═╡ 2fc4f1d0-ab28-4f46-a4c9-70c67e3aa375
# ╔═╡ f7d28e8d-f4eb-4d04-aaf0-d97eb1649c07
# ╔═╡ dca9fc8d-bde1-4900-9c86-09b768f9018e
# ╔═╡ 02b50130-3ea0-4c18-82b8-019d3b411ee5
# ╔═╡ 41c163e0-6199-4354-b9d1-95c36e42a10d
# ╔═╡ 9e033be4-c147-449d-9f5c-5b01eee0ba6f
# ╔═╡ c488a542-9547-4b2b-8ead-15b50278c95f
# ╔═╡ 6c1fef00-a51e-4700-ae09-ab77159b36ae
# ╔═╡ aff1b4dc-615c-488d-a65c-6f97a11dd0c7
# ╔═╡ eb9bc6e1-d2c3-435b-b34c-36d1e833ac24
# ╔═╡ 27296f92-9646-4e51-be40-fe56d06b212c
# ╔═╡ 39a5c611-8dab-43e0-adb0-beed2c86ffbf
# ╔═╡ 3f783d95-9c1e-458c-bd30-bd7fd9fa78bf
# ╔═╡ d7e2de41-e745-4374-835e-46d397433a0d
# ╔═╡ 0913c926-5158-45f9-b269-abcffe58878f
# ╔═╡ 3b0cea44-50ea-4581-aabd-48359cf2d319
# ╔═╡ a637d705-3f93-4f84-973c-307df243f0a8
# ╔═╡ b74ac115-09fc-48c7-a775-b381d47c6f4d
# ╔═╡ 4bdfad2e-3165-40d9-a4f5-c1c58c36d91a
# ╔═╡ 4334c0fe-237e-4176-a4b4-2aab7d4e8aea
# ╔═╡ 0c97a40e-d80c-4a26-b6f0-a352484b9cdb
# ╔═╡ 7d9a2100-c797-4406-b52c-865e5717337d
# ╔═╡ e1ba1c7b-375a-4042-98fd-2018a670c594
# ╔═╡ 35ed624c-089d-498f-a16b-05ace5bc082e
# ╔═╡ e09681d0-fac8-47e3-a349-012f6584fafc
# ╔═╡ 74d798cc-2997-4d11-a816-031593e9d586
# ╔═╡ ee1f260c-a02d-41fa-8d65-9899f35ff58e
# ╔═╡ ea7f03e7-71b5-441b-a8c0-4e1a86f0dd20
# ╔═╡ 3704af0b-b6d9-4355-bdca-0b7178fdb3da
# ╔═╡ ef0fce34-049a-4417-bc29-54c0559ef8a8
# ╔═╡ 1ccf30b3-e778-4511-9b10-fe7015bf90d3
# ╔═╡ 0f599a29-7314-4e03-93b3-e9d9606d2906
# ╔═╡ eb766fd9-15dd-4308-bb51-4776c5e44809
# ╔═╡ 235bed91-7e99-4ea7-8328-b8d3e1f08292
# ╔═╡ c28a4990-b6b2-4e71-8b4c-479a3715ca95
# ╔═╡ 598664c1-9b74-4184-bd41-c7c5274c57c7
# ╔═╡ 60910bb8-21fe-4d02-b3c0-887c397947ba
# ╔═╡ ec9ca172-7933-4dee-be0b-6531f31d5d76
# ╔═╡ 5a15f2b3-c41f-4dd4-9f4c-ea9a2cbb3344
# ╔═╡ 19d101b8-b743-4dbb-b3ad-e020601a8210
# ╔═╡ 71b7802c-2d3d-4532-81ba-ee08e6979eee
# ╔═╡ 129e2a69-7fee-4136-8796-2a4d5a9beec7
# ╔═╡ 19c38195-4601-4e8d-94eb-2d2135061291
# ╔═╡ 010d8b1d-abcd-432a-a7fc-0221d62e7d81
# ╔═╡ 78ae071d-0508-4fe7-8e87-8683c2829961
# ╔═╡ cc9ced7d-8b18-4f34-abd3-e96e9e9e8418
# ╔═╡ fcb2d0e0-5a6f-4b28-9f50-cda65e215068
# ╔═╡ 797615d0-63f6-41c2-980e-fdd4157ea4c3
# ╔═╡ af35714f-a776-4fce-b3f8-79eeba3fcef7
# ╔═╡ 3bd6f690-cf39-4901-9f3b-4312893b498c
# ╔═╡ 02fa1c1a-f122-440f-a5f6-5f18edccc5d2
# ╔═╡ 873ef752-3b21-4eb9-a5fa-33f1d03578e1
# ╔═╡ 09298b0a-861b-46d8-a086-15abb065d13b
# ╔═╡ 1306eb95-cd08-4fc2-b4c9-f2a35d711767
# ╔═╡ 958ebd98-5591-402f-88d5-de89931c8a9d
# ╔═╡ 9ffd8cdf-11d3-40d4-adb4-1c04cf2c2791
# ╔═╡ 54310816-2a8d-4ae8-b695-00113336b760
# ╔═╡ 573b87c7-fd97-4f65-b58e-4d9cf17ec6a3
