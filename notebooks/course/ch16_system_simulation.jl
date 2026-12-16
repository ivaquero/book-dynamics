### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 16
#> section = 1
#> order = 16
#> title = "第 16 章 系统仿真"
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

# ╔═╡ 10b22f57-431a-505c-826b-11a9771381c3
md"""
# 第 16 章 系统仿真

对应 Typst 源文件：`16-系统仿真.typ`。

代码来源：`julia/ch16/ch16_*.jl`（共 1 个脚本）。
"""

# ╔═╡ d1835eb0-4991-51fc-8965-fee773bc819d
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 6f6a9b5c-e1d7-5c00-9ef0-a6ab053495bb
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
    using PlutoUI
    using PlutoUI: Button, Slider
    using DifferentialEquations
    using StochasticDiffEq
    const DE = DifferentialEquations
end


# ╔═╡ e7163b54-0ea8-52c1-a117-c746a93935ee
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

# ╔═╡ a175ae54-84aa-5e73-9999-6b26b6d39a90
md"""
### `ch16_monte_carlo.jl`
"""

# ╔═╡ 6a95dbee-cbdf-5c08-8c28-9054f5bc6325
let
    _FIGURE_TMP_READY
    # 第 16 章 Monte Carlo 积分算例
    # 估计 ∫₀¹ x² dx，对比梯形法，并扫描 N 验证误差按 O(1/√N) 收敛。
    # 随机数由 Julia 的 MersenneTwister(2024) 生成
    # 运行（仓库根目录）：julia --project julia/ch16/ch16_monte_carlo.jl
    # 输出：images/mc-convergence.png


    SEED = 2024
    N = 10_000
    H = 0.1
    TRUE_VALUE = 1 / 3
    NAME = "mc-convergence"

    f(x) = x .^ 2

    """复合梯形公式，返回积分值与区间数。"""
    function trapezoid(f, a, b, h)
        x = collect(a:h:(b+h/2))
        y = f.(x)
        return h * (y[1] / 2 + sum(y[2:(end-1)]) + y[end] / 2), length(x) - 1
    end

    """均匀抽样估计量 `(b-a)·mean(f(x))`。"""
    monte_carlo(rng, f, a, b, n) = (b - a) * mean(f.(a .+ (b - a) .* rand(rng, n)))

    """逐样本量给出 Monte Carlo 绝对误差。"""
    convergence(rng, f, a, b, ns) = [abs(monte_carlo(rng, f, a, b, n) - TRUE_VALUE) for n in ns]

    function main()
        book_theme!()

        rng = MersenneTwister(SEED)
        mc_value = monte_carlo(rng, f, 0.0, 1.0, N)
        trap_value, n_intervals = trapezoid(f, 0.0, 1.0, H)

        @printf("精确值              = %.6f\n", TRUE_VALUE)
        @printf("Monte Carlo (N=%d) = %.6f，误差 %.2e\n", N, mc_value, abs(mc_value - TRUE_VALUE))
        @printf("梯形法 (h=%.1f, %d 段) = %.6f，误差 %.2e\n",
            H, n_intervals, trap_value, abs(trap_value - TRUE_VALUE))
        @printf("理论误差量级 σ/√N  = %.2e\n", sqrt(4 / 45) / sqrt(N))

        ns = round.(Int, exp10.(range(1, 5; length=25)))
        errs = convergence(MersenneTwister(SEED), f, 0.0, 1.0, ns)

        fig = Figure(size=(760, 330))
        ax_mc = Axis(fig[1, 1]; xscale=log10, yscale=log10,
            xlabel="N", ylabel="absolute error",
            limits=(10, 1e5, 1e-5, 1))
        scatterlines!(ax_mc, ns, errs; color=:blue, markersize=3, label="Monte Carlo")
        ref = errs[1] .* (ns ./ ns[1]) .^ (-0.5)
        lines!(ax_mc, ns, ref; color=:black, linestyle=:dash, linewidth=0.9,
            label=L"O(N^{-1/2})")
        lines!(ax_mc, ns, fill(abs(trap_value - TRUE_VALUE), length(ns));
            color=:orange, linewidth=1.0, label="trapezoid h=$(H) (fixed)")
        axislegend(ax_mc; position=:rt)

        ax_cmp = Axis(fig[1, 2]; xlabel=L"$x^2$", ylabel="density", limits=(0, 1, nothing, nothing))
        samples = rand(rng, 600)
        hist!(ax_cmp, f.(samples); bins=30, normalization=:pdf, color=(:blue, 0.6))
        vlines!(ax_cmp, [TRUE_VALUE]; color=:black, linewidth=1.2, label=L"$1/3$")
        vlines!(ax_cmp, [mc_value]; color=:red, linestyle=:dash, linewidth=1.2, label="estimate")
        axislegend(ax_cmp; position=:rt)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
    end

    _show_result(main())
end

# ╔═╡ 9053538a-c388-4129-96e5-33b4bfed5395
md"""
## 交互小节：随机微分方程

迁移自 `math_06_sde.jl`，保留原有交互控件。
"""

# ╔═╡ a4730083-c395-44ae-81b8-9394b5daa76c
md"Sources:"

# ╔═╡ 4ea26357-ddb7-44d2-9e99-e6830e59319d
md"[Wikipedia Article on Stochastic Differential Equation](https://en.wikipedia.org/wiki/Stochastic_differential_equation)"

# ╔═╡ 38421705-1235-4214-bb74-7cc0adef5707
md"[DifferentialEquations.jl Documentation](https://diffeq.sciml.ai/stable/)"

# ╔═╡ d7f74a67-5df4-4113-80b9-e3467b799983
md"### SDE Version of Verhulst Equation"

# ╔═╡ b3f60567-fa19-4c7d-98f4-66c8151f81e7
md"#### Define Julia Functions"

# ╔═╡ fe83bf9c-3177-4881-940f-a0675330923a
md"##### ODE"

# ╔═╡ 9d1b803b-e204-498e-a327-ed4af06b58e0
function verhulst(uv, p, t)
    N = uv
    r, K = p
    r * N * (1 - (N / K))
end

# ╔═╡ 3b4e4909-f585-4e81-b706-431e41c9cb42
md"##### Noise"

# ╔═╡ dc0cc603-e6f9-49c4-9f54-d2c28545f09a
md"#### Assign Variables"

# ╔═╡ a2d25eb2-cfaf-403b-a614-ff4e00707837
md"##### uv: Population"

# ╔═╡ a5f6214f-c9c7-4a48-8200-77494e95a0cf
md"##### pv: Parameters"

# ╔═╡ 0313b177-9b95-4016-a027-2af9684a4c3e
md"###### $r$: Growth Rate per Month"

# ╔═╡ 2a4621a1-0d6d-4e31-9edb-82c73a2c285d
md"###### $K$: Maximum Population"

# ╔═╡ 20bafadc-5a5c-4d5d-9b7b-86ad2d3ff2e7
md"##### tv: Time in Months"

# ╔═╡ fdcddd29-b909-4180-a85b-f3a238d289f0
tv_begin = 0.0

# ╔═╡ 16b07313-6623-48e0-a3f6-6d2cd57f8da1
md"Note: Time Step is required for SDE."

# ╔═╡ 5db6d190-35bc-4d5b-ad3e-c6f24fe18595
tv_step = 0.01

# ╔═╡ 13313af7-7318-4647-901b-6b71dfebf92f
md"#### Define Problems"

# ╔═╡ bc801dd9-5b08-47f5-a801-84cee3e7ad35
md"##### Define ODE Problem"

# ╔═╡ e335f02e-4a99-45d5-a380-a2d46fca6bfa
md"##### Define SDE Problem"

# ╔═╡ ad3baa5b-d929-4e11-84c4-3cd135782bbb
md"#### Solve Problems"

# ╔═╡ 182c1832-ea5f-4b50-9522-a7a5ae591190
md"##### Solve ODE Problem"

# ╔═╡ 289a0153-13ce-4068-bcea-3e06b44b8dc0
md"##### Solve SDE Problem"

# ╔═╡ d8c455a2-1dad-472e-81fd-0b5bebce2c1e
md"#### Plot Solutions"

# ╔═╡ 7402659f-fadb-40fa-810b-0bc387e10889
md"##### Control Panel"

# ╔═╡ f8bb6682-b21f-43a6-ad40-228be9bf5b25
md"Maximum Population ($K$): $(@bind K Slider(100.0:200.0; default=200.0, show_value=true))"

# ╔═╡ a6720545-25ee-43e3-9208-7c1ebe940bc8
md"Months: $(@bind tv_end Slider(0.0:72.0; default=72.0, show_value=true))"

# ╔═╡ aa58015b-45d1-45e9-8371-c71e4f6a631a
tvspan = (tv_begin, tv_end)

# ╔═╡ 00114e41-eca8-44e5-bf46-bef8b284b012
md"Beginning Population: $(@bind N_begin Slider(1.0:100.0; default=1.0, show_value=true))"

# ╔═╡ 7741df8d-50f3-4d9e-bfc8-782eedc27059
@bind new_solv Button("New Solution")

# ╔═╡ 45297fd6-d512-42db-ac29-10157ddf18ad
md"Growth Rate ($r$): $(@bind r Slider(0.1:0.01:1.0; default=0.14, show_value=true))"

# ╔═╡ f7ada2f8-453d-4fe4-9557-6d689201fd0d
pv = [r, K]

# ╔═╡ 37c9c494-1640-4714-b6a1-ef9489a42f5b
probv_ODE = ODEProblem(verhulst, N_begin, tvspan, pv)

# ╔═╡ 5c30a43b-55c4-4f6c-b26b-02db26582c2a
solv_ODE = solve(probv_ODE)

# ╔═╡ df0204dc-0a37-45b9-bedc-619f3db85600
md"Volatility (beta): $(@bind βv Slider(0.0:0.01:0.1; default=0.0, show_value=true))"

# ╔═╡ af772ad1-797b-442e-9c15-d6c9e2991e8d
gv(uv, p, t) = βv * uv

# ╔═╡ 3d5db13f-b6fc-4444-87a8-6942a0ffa163
probv_SDE = SDEProblem(verhulst, gv, N_begin, tvspan, pv)

# ╔═╡ 203b33ab-23d8-4732-a985-a4ca56c16fa1
begin
    new_solv
    solv_SDE = solve(probv_SDE, EM(), dt=tv_step)
end

# ╔═╡ 2377f4cb-b77e-40e6-816e-a5335bb22999
begin
    figv = Figure()

    axv = Axis(figv[1, 1],
        title="SDE Version of Verhulst Equation",
        xlabel="Time in Months",
        ylabel="Rabbit Population")

    lines!(axv, solv_ODE.t, solv_ODE.u, linewidth=2, label="ODE")
    lines!(axv, solv_SDE.t, solv_SDE.u, linewidth=2, label="SDE")
    axislegend(position=:rb)
    figv
end

# ╔═╡ 87a65e5a-d192-4fa2-9599-8e4d83500579
md"Ending Population: $(round(Int, solv_SDE(tv_end)))"

# ╔═╡ f86b70d4-1a3d-4f57-93c4-ac9bdc48b474
md"""
## 交互小节：偏微分方程

迁移自 `math_07_pde.jl`，保留原有交互控件。
"""

# ╔═╡ 889e63ef-4c0a-4b40-bb47-c39a4a45cf3c
md"Sources:"

# ╔═╡ c7e1cdd9-53fb-45b7-b0f6-fd137e2870cc
md"[Wikipedia Article on Heat Equation](https://en.wikipedia.org/wiki/Heat_equation)"

# ╔═╡ 017bf50a-6c3c-4525-be27-020b09dcaeac
md"[Wikipedia Article on Partial Differential Equation](https://en.wikipedia.org/wiki/Partial_differential_equation)"

# ╔═╡ 9e84d526-42a8-4785-9e9f-109e86cad8f0
md"[Wikipedia Article on Method of Lines](https://en.wikipedia.org/wiki/Method_of_lines)"

# ╔═╡ 28bee4da-3e80-4e54-b05a-1dee4acd611f
md"[SciML Notes on PDEs](https://book.sciml.ai/notes/14-PDEs_Convolutions_and_the_Mathematics_of_Locality/)"

# ╔═╡ fa0c5278-47b2-4a2f-a49c-c5b67bce1042
md"[3Blue1Brown YouTube Video on PDE (DE2)](https://youtu.be/ly4S0oi3Yz8?list=PLZHQObOWTQDNPOjrT6KVlfJuKtYTftqH6)"

# ╔═╡ 4c71ec1b-438f-48ae-996c-d30d4a8c8940
md"### Add Packages"

# ╔═╡ c4ffed7c-6af0-4b13-a8e4-29657c526f30
md"### 1-Dimensional Heat Equation"

# ╔═╡ 8e43ba91-6a5b-4c40-adf2-88d9f6e7eadc
md"#### Describe Problem"

# ╔═╡ 90a306a3-3ee3-4580-9105-8bc3b563729c
md"##### Heat Equation"

# ╔═╡ 94aa5ec2-1a6e-4875-8a8c-c3b6c3de3ecf
md"$\frac{∂ u}{∂ t} = α \frac{∂^2 u}{∂ x^2}$"

# ╔═╡ f11c31c1-b9d9-4470-9f0b-9945e902e122
md"where $u$ is Temperature, $x$ is position, $t$ is time,"

# ╔═╡ 1d5b29c2-5c19-4ee9-9d31-1f7337e6c4d1
md"and $α$ is a positive coefficient called the thermal diffusivity of the medium."

# ╔═╡ 02c3f7a8-bb00-4e1f-927a-0e698181444a
md"$\frac{∂^2 u}{∂ x^2} = \frac{u_{i-1} - 2 u_i + u_{i+1}}{dx^2}$"

# ╔═╡ 8b8f3071-703c-44e1-8427-c6aa771ed7bb
md"##### DifferentialEquations.jl"

# ╔═╡ 0c721347-e702-4db4-8bff-363513cae375
md"$f(du, u, p, t) =
\begin{cases}
du[1] = p[1] \left( \frac{-u[1] + u[2]}{p[2]^2} \right) \\
du[2:(\text{end} - 1)] = p[1] \left( \frac{u[i - 1] - 2 u[i] + u[i + 1]}{p[2]^2} \right) \\
du[\text{end}] = p[1] \left( \frac{u[\text{end} - 1] - u[\text{end}]}{p[2]^2} \right)
\end{cases}$"

# ╔═╡ 88a81357-7499-4239-8922-fe86158884f0
md"where $du[1]$ is the left boundary, $du[\text{end}]$ is the right boundary, $du[2:(\text{end} - 1 )]$ are interior functions,"

# ╔═╡ c021c135-e110-40c3-b18f-c5d755592c3f
md"and $p[1]$ is $\alpha$ and $p[2]$ is $dx$, which is a discrete step in position."

# ╔═╡ e7f2bbbc-caf0-4fe2-93a8-d19548d4000a
md"#### Define Julia Function"

# ╔═╡ 8ee3e4ff-9862-4f1e-a5f4-ad75ae5f7fd5
function heat_equation(du, u, p, t)

    # Parameters
    α, dx = p

    # Left Boundary
    du[1] = α * (-u[1] + u[2]) / dx^2

    # Interior Points
    for i in (firstindex(u) + 1):(lastindex(u) - 1)
        du[i] = α * (u[i-1] - 2 * u[i] + u[i+1]) / dx^2
    end

    # Right Boundary
    du[end] = α * (u[end-1] - u[end]) / dx^2
end

# ╔═╡ a1958ebb-a0f9-40a1-bfd0-a49d96500e6f
md"#### Assign Variables"

# ╔═╡ 65844a9d-fc77-4b67-8094-1132e80c6ea4
md"##### u: Temperature T is a function of position x and time t"

# ╔═╡ 2d23f0b5-f8b4-4245-81c9-b64602401bdb
md"##### Position Along 1-D Wire"

# ╔═╡ fde9d7cc-6831-4f7b-9b00-fed4c83c230e
L = 1.0

# ╔═╡ 0938ac5d-64dd-4f4b-90dc-fef0fd8180ae
dx = 0.01

# ╔═╡ 7bf3f57b-94a3-4d47-9351-9195dca5567e
x = 0.0:dx:L

# ╔═╡ 0a2052c7-63c0-44ae-ad34-cfc7975ac732
md"##### Initial Temperatures Along 1-D Wire"

# ╔═╡ 039ad89c-9545-47c3-9e2b-219a2eb2185a
md"##### p: Parameters α and dx"

# ╔═╡ e400451e-4123-4e5a-bfc3-b31382563cda
md"Note: dx already defined above."

# ╔═╡ a64cc259-8282-40ab-8ce9-0b8c0fd882d0
md"##### t: Time"

# ╔═╡ 8a0ed890-b580-4e83-a11c-a4ce031bc4cd
t_begin = 0.0

# ╔═╡ 54c33ae7-05e8-4f6a-b573-b6764ef05175
md"#### Define System of First Order ODEs Problem"

# ╔═╡ 2613af81-7ed1-40cf-b74a-b0d758158fed
md"#### Solve Problem"

# ╔═╡ 5c8a4d89-7407-49ad-9408-9ca7f2986588
md"#### Plot Solution"

# ╔═╡ 83ed8a11-cff8-4d54-ad0e-7473de1aefd7
md"#### Control Panel"

# ╔═╡ 040e4a94-d86e-4e48-bc3d-451792d95852
@bind reset Button("Reset")

# ╔═╡ a5123f10-1284-432a-94a2-f187ec9b04b6
begin
    reset
    md"Time: $(@bind t_end Slider(0.0:0.001:1.0; default=0.0, show_value=true))"
end

# ╔═╡ 15652abe-b786-48fc-9d64-b18842a49144
tspan = (t_begin, t_end)

# ╔═╡ 7ad6d892-6148-42ac-a5ff-e8065c9b50b8
begin
    reset
    md"""
    Temperature ||
    Left: $(@bind left_temp Slider(0.0:0.01:1.0; default=0.9, show_value=true)) |
    Right: $(@bind right_temp Slider(0.0:0.01:1.0; default=0.1, show_value=true)) ||
    """
end

# ╔═╡ e79eeb34-fd79-4204-9eac-3a9a7ce4f00d
u_begin = [i < L / 2 ? left_temp : right_temp for i in x]

# ╔═╡ 618ba973-ec5b-4a3a-ae27-381275ad4d94
begin
    reset
    md"α: $(@bind α Slider(0.0:0.001:2.0; default=0.5, show_value=true))"
end

# ╔═╡ 3c636565-02a7-4901-ba93-4d828916c38b
p = [α, dx]

# ╔═╡ 14c15721-dd96-44e1-ac62-90ef66525b99
prob = ODEProblem(heat_equation, u_begin, tspan, p)

# ╔═╡ f51c0c16-849f-4daa-9acb-38f4151d1d0f
sol = t_end > 0 ? solve(prob) : nothing

# ╔═╡ 9abb06ca-ec2b-4991-987b-396a385d56eb
T = t_end > 0 ? sol.u[end] : u_begin

# ╔═╡ d539ad36-5cd8-4883-8115-152edcbb1a09
Tleft = T[1]

# ╔═╡ 0fc90d5b-e365-4e56-967f-3ac542fe44b8
T25 = T[25]

# ╔═╡ c97910ae-7861-484a-8507-855ad238073f
T50 = T[50]

# ╔═╡ 70d68408-248c-425d-b3c9-9c9966482a81
T51 = T[51]

# ╔═╡ 981c8785-2531-4ed1-813b-07e02412b07b
T76 = T[76]

# ╔═╡ 40d4b963-5b8a-4e3c-94f5-09c4109834b0
Tright = T[end]

# ╔═╡ 97bc6dc0-dbc9-497b-8de1-6c4d575a2785
md"""
Temperatures along wire ||
Tleft: $(round(Tleft; digits = 2)) |
T25: $(round(T25; digits = 2)) |
T50: $(round(T50; digits = 2)) |
T51: $(round(T51; digits = 2)) |
T76: $(round(T76; digits = 2)) |
Tright: $(round(Tright; digits = 2)) ||
"""

# ╔═╡ c8bf42d7-d57a-476d-b85f-1ee9121f0187
begin
    fig = Figure()

    ax = Axis(fig[1, 1],
        title="1-D Heat Equation",
        xlabel="Position (x)",
        ylabel="Temperature (T)")

    lines!(ax, x, T, linewidth=2)

    fig
end

# ╔═╡ Cell order:
# ╔═╡ 10b22f57-431a-505c-826b-11a9771381c3
# ╔═╡ d1835eb0-4991-51fc-8965-fee773bc819d
# ╔═╡ 6f6a9b5c-e1d7-5c00-9ef0-a6ab053495bb
# ╔═╡ e7163b54-0ea8-52c1-a117-c746a93935ee
# ╔═╡ a175ae54-84aa-5e73-9999-6b26b6d39a90
# ╔═╡ 6a95dbee-cbdf-5c08-8c28-9054f5bc6325
# ╔═╡ 9053538a-c388-4129-96e5-33b4bfed5395
# ╔═╡ a4730083-c395-44ae-81b8-9394b5daa76c
# ╔═╡ 4ea26357-ddb7-44d2-9e99-e6830e59319d
# ╔═╡ 38421705-1235-4214-bb74-7cc0adef5707
# ╔═╡ d7f74a67-5df4-4113-80b9-e3467b799983
# ╔═╡ b3f60567-fa19-4c7d-98f4-66c8151f81e7
# ╔═╡ fe83bf9c-3177-4881-940f-a0675330923a
# ╔═╡ 9d1b803b-e204-498e-a327-ed4af06b58e0
# ╔═╡ 3b4e4909-f585-4e81-b706-431e41c9cb42
# ╔═╡ dc0cc603-e6f9-49c4-9f54-d2c28545f09a
# ╔═╡ a2d25eb2-cfaf-403b-a614-ff4e00707837
# ╔═╡ a5f6214f-c9c7-4a48-8200-77494e95a0cf
# ╔═╡ 0313b177-9b95-4016-a027-2af9684a4c3e
# ╔═╡ 2a4621a1-0d6d-4e31-9edb-82c73a2c285d
# ╔═╡ 20bafadc-5a5c-4d5d-9b7b-86ad2d3ff2e7
# ╔═╡ fdcddd29-b909-4180-a85b-f3a238d289f0
# ╔═╡ 16b07313-6623-48e0-a3f6-6d2cd57f8da1
# ╔═╡ 5db6d190-35bc-4d5b-ad3e-c6f24fe18595
# ╔═╡ 13313af7-7318-4647-901b-6b71dfebf92f
# ╔═╡ bc801dd9-5b08-47f5-a801-84cee3e7ad35
# ╔═╡ e335f02e-4a99-45d5-a380-a2d46fca6bfa
# ╔═╡ ad3baa5b-d929-4e11-84c4-3cd135782bbb
# ╔═╡ 182c1832-ea5f-4b50-9522-a7a5ae591190
# ╔═╡ 289a0153-13ce-4068-bcea-3e06b44b8dc0
# ╔═╡ d8c455a2-1dad-472e-81fd-0b5bebce2c1e
# ╔═╡ 7402659f-fadb-40fa-810b-0bc387e10889
# ╔═╡ f8bb6682-b21f-43a6-ad40-228be9bf5b25
# ╔═╡ a6720545-25ee-43e3-9208-7c1ebe940bc8
# ╔═╡ aa58015b-45d1-45e9-8371-c71e4f6a631a
# ╔═╡ 00114e41-eca8-44e5-bf46-bef8b284b012
# ╔═╡ 7741df8d-50f3-4d9e-bfc8-782eedc27059
# ╔═╡ 45297fd6-d512-42db-ac29-10157ddf18ad
# ╔═╡ f7ada2f8-453d-4fe4-9557-6d689201fd0d
# ╔═╡ 37c9c494-1640-4714-b6a1-ef9489a42f5b
# ╔═╡ 5c30a43b-55c4-4f6c-b26b-02db26582c2a
# ╔═╡ df0204dc-0a37-45b9-bedc-619f3db85600
# ╔═╡ af772ad1-797b-442e-9c15-d6c9e2991e8d
# ╔═╡ 3d5db13f-b6fc-4444-87a8-6942a0ffa163
# ╔═╡ 203b33ab-23d8-4732-a985-a4ca56c16fa1
# ╔═╡ 2377f4cb-b77e-40e6-816e-a5335bb22999
# ╔═╡ 87a65e5a-d192-4fa2-9599-8e4d83500579
# ╔═╡ f86b70d4-1a3d-4f57-93c4-ac9bdc48b474
# ╔═╡ 889e63ef-4c0a-4b40-bb47-c39a4a45cf3c
# ╔═╡ c7e1cdd9-53fb-45b7-b0f6-fd137e2870cc
# ╔═╡ 017bf50a-6c3c-4525-be27-020b09dcaeac
# ╔═╡ 9e84d526-42a8-4785-9e9f-109e86cad8f0
# ╔═╡ 28bee4da-3e80-4e54-b05a-1dee4acd611f
# ╔═╡ fa0c5278-47b2-4a2f-a49c-c5b67bce1042
# ╔═╡ 4c71ec1b-438f-48ae-996c-d30d4a8c8940
# ╔═╡ c4ffed7c-6af0-4b13-a8e4-29657c526f30
# ╔═╡ 8e43ba91-6a5b-4c40-adf2-88d9f6e7eadc
# ╔═╡ 90a306a3-3ee3-4580-9105-8bc3b563729c
# ╔═╡ 94aa5ec2-1a6e-4875-8a8c-c3b6c3de3ecf
# ╔═╡ f11c31c1-b9d9-4470-9f0b-9945e902e122
# ╔═╡ 1d5b29c2-5c19-4ee9-9d31-1f7337e6c4d1
# ╔═╡ 02c3f7a8-bb00-4e1f-927a-0e698181444a
# ╔═╡ 8b8f3071-703c-44e1-8427-c6aa771ed7bb
# ╔═╡ 0c721347-e702-4db4-8bff-363513cae375
# ╔═╡ 88a81357-7499-4239-8922-fe86158884f0
# ╔═╡ c021c135-e110-40c3-b18f-c5d755592c3f
# ╔═╡ e7f2bbbc-caf0-4fe2-93a8-d19548d4000a
# ╔═╡ 8ee3e4ff-9862-4f1e-a5f4-ad75ae5f7fd5
# ╔═╡ a1958ebb-a0f9-40a1-bfd0-a49d96500e6f
# ╔═╡ 65844a9d-fc77-4b67-8094-1132e80c6ea4
# ╔═╡ 2d23f0b5-f8b4-4245-81c9-b64602401bdb
# ╔═╡ fde9d7cc-6831-4f7b-9b00-fed4c83c230e
# ╔═╡ 0938ac5d-64dd-4f4b-90dc-fef0fd8180ae
# ╔═╡ 7bf3f57b-94a3-4d47-9351-9195dca5567e
# ╔═╡ 0a2052c7-63c0-44ae-ad34-cfc7975ac732
# ╔═╡ 039ad89c-9545-47c3-9e2b-219a2eb2185a
# ╔═╡ e400451e-4123-4e5a-bfc3-b31382563cda
# ╔═╡ a64cc259-8282-40ab-8ce9-0b8c0fd882d0
# ╔═╡ 8a0ed890-b580-4e83-a11c-a4ce031bc4cd
# ╔═╡ 54c33ae7-05e8-4f6a-b573-b6764ef05175
# ╔═╡ 2613af81-7ed1-40cf-b74a-b0d758158fed
# ╔═╡ 5c8a4d89-7407-49ad-9408-9ca7f2986588
# ╔═╡ 83ed8a11-cff8-4d54-ad0e-7473de1aefd7
# ╔═╡ 040e4a94-d86e-4e48-bc3d-451792d95852
# ╔═╡ a5123f10-1284-432a-94a2-f187ec9b04b6
# ╔═╡ 15652abe-b786-48fc-9d64-b18842a49144
# ╔═╡ 7ad6d892-6148-42ac-a5ff-e8065c9b50b8
# ╔═╡ e79eeb34-fd79-4204-9eac-3a9a7ce4f00d
# ╔═╡ 618ba973-ec5b-4a3a-ae27-381275ad4d94
# ╔═╡ 3c636565-02a7-4901-ba93-4d828916c38b
# ╔═╡ 14c15721-dd96-44e1-ac62-90ef66525b99
# ╔═╡ f51c0c16-849f-4daa-9acb-38f4151d1d0f
# ╔═╡ 9abb06ca-ec2b-4991-987b-396a385d56eb
# ╔═╡ d539ad36-5cd8-4883-8115-152edcbb1a09
# ╔═╡ 0fc90d5b-e365-4e56-967f-3ac542fe44b8
# ╔═╡ c97910ae-7861-484a-8507-855ad238073f
# ╔═╡ 70d68408-248c-425d-b3c9-9c9966482a81
# ╔═╡ 981c8785-2531-4ed1-813b-07e02412b07b
# ╔═╡ 40d4b963-5b8a-4e3c-94f5-09c4109834b0
# ╔═╡ 97bc6dc0-dbc9-497b-8de1-6c4d575a2785
# ╔═╡ c8bf42d7-d57a-476d-b85f-1ee9121f0187
