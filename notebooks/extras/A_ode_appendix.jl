### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> order = 19
#> title = "附录 A 常微分方程"
#> tags = ["extras", "track_comp", "Pluto", "Dynamics"]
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

# ╔═╡ b0592b84-d25e-5118-980e-751c8c87bf45
md"""
# 附录 A 常微分方程

对应 Typst 源文件：`A-常微分方程.typ`。该文件没有对应的 `julia/ch*.jl` 绘图脚本，此 notebook 仅作为站点导航占位。
"""

# ╔═╡ 64d281b2-b6b0-5695-9069-eaab4b55feea
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 7528bd09-27d8-5013-b210-21b9355c5f15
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

# ╔═╡ aa0ece44-a790-5b2c-b2ca-f0c2ec519533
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

# ╔═╡ 68e56ca1-5b6f-4c9f-86c7-f0df94103a32
md"""
## 交互小节：微积分与数值计算

迁移自 `math_01_calculus.jl`，保留原有交互控件。
"""

# ╔═╡ c3cb3454-6408-407c-aabb-23872698f10b
begin
    using ForwardDiff, ReverseDiff, QuadGK
    using PlutoUI
    using PlutoUI: Slider
end


# ╔═╡ 12736edc-c279-48da-965c-9dd6fba37fbb
md"### Forward Mode Automatic Differentiation"

# ╔═╡ d985fade-73cc-4f7d-9e86-032a8f56f071
md"#### Define Function"

# ╔═╡ 8b04288e-3e49-4613-b0f6-b7ae19ab1df4
f(x) = x^3 - x

# ╔═╡ 2d7a5705-3aaa-4cad-b8bc-63a901ab667e
md"#### Find Derivative"

# ╔═╡ 6098d29d-4e25-46a2-a39a-d46855176d02
md"$\frac{dy}{dx} = f'(x) = \dot{y}$"

# ╔═╡ 0a61d00b-42d7-41de-9db4-192cbf8df15e
md"$f'(x) = \lim_{h → 0} \frac{f(x + h) - f(x)}{h}$"

# ╔═╡ ead9bbc1-214e-41d7-b9a3-c6077f01de1e
md"where $x$ is a fixed value of the function $f(x)$ and $h$ is a number close to zero."

# ╔═╡ 15d5e9a5-bd8c-4348-ba7e-49f67eca1ca9
md"#### Define Tangent Line Segment"

# ╔═╡ a2b582bb-e14d-4477-aad6-4574265f28dd
md"$y = mx + b$"

# ╔═╡ 3543c0cf-f5f5-405c-b241-661bc5ee02e6
md"where $m$ is the slope and $b$ is the y-intercept."

# ╔═╡ d846bb98-9052-4de0-9108-90ab27afea44
x_range = -2.0:0.01:2.0

# ╔═╡ 0dec9eac-c42a-477e-8461-40cc6bca605d
md"#### Control Panel"

# ╔═╡ 2a605aef-c77f-4b1f-b187-e459ebc2b2d5
md"x: $(@bind x Slider(x_range; default=0, show_value=true))"

# ╔═╡ 26b9942e-2a8e-4d53-8cf2-2fa65ca8e9b7
x_left = x - 1

# ╔═╡ 5eb7d10a-1ee2-4114-ba0a-56adab4cb997
x_right = x + 1

# ╔═╡ abdc9803-f384-4227-9732-be7fbdd96165
md"### Reverse Mode Automatic Differentiation"

# ╔═╡ 9dddf97f-2902-47ac-b491-a000f990017c
md"Code Source: [ReverseDiff.jl Gradient Example in GitHub](https://github.com/JuliaDiff/ReverseDiff.jl/blob/master/examples/gradient.jl)"

# ╔═╡ 5cacf183-5c36-46fb-b9d2-72b0334827c0
md"#### Define Function"

# ╔═╡ 7a4b29ba-6244-4069-8dc5-e9724a6c4c12
f(A, B) = sum(A' * B + A * B')

# ╔═╡ a511202e-daf8-4461-93b2-bace7ca2f742
y = f(x)

# ╔═╡ a851d03b-5206-490f-809d-1a0f2ca8b2aa
dydx = slope = ForwardDiff.derivative(f, x)

# ╔═╡ 311d53f8-dc3c-4a27-b029-c3b50fab1e2a
bias = y - slope * x

# ╔═╡ 517bf347-946e-4fd3-8e66-cc2429751755
y_left = slope * x_left + bias

# ╔═╡ 5a5ef384-b82f-4383-beca-8088a9cc961a
y_right = slope * x_right + bias

# ╔═╡ db33a999-2c0f-4cc0-b394-f2c84cbb299c
md"""
x: $(x) | f(x): $(y) | f'(x): $(dydx)
"""

# ╔═╡ eab04037-6e2f-46f0-beb7-432c88ec7c42
begin
    figf = Figure()

    axf = Axis(figf[1, 1],
        title="Relationship between x, f(x) and f'(x)",
        xlabel="x",
        ylabel="f(x)")

    lines!(axf, x_range, f.(x_range))
    lines!(axf, [x_left, x_right], [y_left, y_right], linewidth=2, color=:red)
    scatter!(x, y, markersize=20, strokecolor=:black, strokewidth=2, color=:lightgreen)

    figf
end

# ╔═╡ de016bc2-a5a7-4740-ad0b-4d0f716a38e3
md"#### Generate Inputs by using Random Numbers"

# ╔═╡ 383f2ca4-91ef-498a-b6c2-6f16f4d67986
A, B = rand(100, 100), rand(100, 100)

# ╔═╡ d55891dc-89e8-4573-a769-d30746624750
c = f(A, B)

# ╔═╡ 4214e43f-eac0-40bb-a3ec-f58975ecefd8
inputs = (A, B)

# ╔═╡ cd42ff10-f4eb-47da-b180-5a4e2dc85c35
md"#### Find Gradient"

# ╔═╡ ac8d6292-dd67-484f-806e-8658c9eb0408
md"""
Note: Conceptually, a Gradient is the same as a Derivative, but the term Gradient is typically used for functions with several inputs and a single output.
"""

# ╔═╡ 335cd9b7-96b4-41b5-bd3e-2e0afd76bc59
ReverseDiff.gradient(f, inputs)

# ╔═╡ 5b2b5cae-a7ca-4caf-a09d-690821e4daf7
md"Note: See GitHub repository for more optimal examples."

# ╔═╡ 32601f77-ae9a-4a00-809f-745f3900543e
md"### Numerical Integration"

# ╔═╡ 2e70647a-f6a1-4da4-b1b4-792282b3c7cd
md"#### Define Function"

# ╔═╡ 3a699332-81a8-4635-b624-577d406c7aad
f2(x) = sqrt(x)

# ╔═╡ c2dd44cf-6b61-45ae-8975-61db573a3fd0
md"#### Assign Limits of Integration"

# ╔═╡ eb73180c-b5ba-47b1-b213-3b0d2a608a3f
md"$[a, b]$"

# ╔═╡ 1cd4aed0-fd46-42d2-8da5-06e8c67ce016
md"#### Evaluate Integrals"

# ╔═╡ 31dbc1f2-5d6b-48e0-b837-71d5bc6eacf7
md"#### Area Under a Curve"

# ╔═╡ ec4e70b1-e0aa-4ad1-b12c-1c03ca38f5a1
md"$A = \int_{a}^{b} f(x) \text{d}x$"

# ╔═╡ 018f8db7-283e-4425-a2d9-e9355823c919
md"""
"The integral from a to b of f of x, dx."
"""

# ╔═╡ 3202ad11-cd02-4669-92c6-dd29b71708eb
md"#### Control Panel"

# ╔═╡ a7d555ad-4c22-4c45-a63c-4f997edc855b
md"""
a: $(@bind a Slider(0.0:0.01:4.0; default=0, show_value=true)) |
b: $(@bind b Slider(0.0:0.01:4.0; default=4, show_value=true))
"""

# ╔═╡ d1485e14-3fb7-440e-8c66-2a712bd59bc4
xs = a < b ? (a:0.01:b) : (b:0.01:a)

# ╔═╡ d82455e4-e0d3-4038-b6f1-58e7c9ea5692
ya = round(f2(a), digits=2)

# ╔═╡ 5c29c6b8-f26b-4081-87b8-c3504b968de6
yb = round(f2(b), digits=2)

# ╔═╡ 8f5212ae-be15-4e23-8c80-0a7cbb2c0bd2
dyda = round(ForwardDiff.derivative(f2, a), digits=2)

# ╔═╡ e02dce48-8661-408c-a1e2-a7e6b6f85a3d
dydb = round(ForwardDiff.derivative(f, b), digits=2)

# ╔═╡ accecccc-ad82-40f0-aebf-80c7c751fef7
area, area_error = quadgk(f2, a, b)

# ╔═╡ e6a9e0e8-d731-4f09-b219-3906df9e3ca0
A2 = round(area, digits=2)

# ╔═╡ 567de1f0-dc6d-403d-9323-dc32eab34b13
begin
    figi = Figure()

    axi = Axis(figi[1, 1],
        title="Numerical Integration",
        xlabel="x",
        ylabel="f(x)")

    lines!(axi, xs, f2.(xs), linewidth=10, color=:red)
    band!(axi, xs, 0, f2.(xs), color=:lightblue)
    hlines!([0], linewidth=2, color=:green)
    xlims!(0, 4)
    ylims!(0, 2)

    figi
end

# ╔═╡ f6efcb7e-1334-4103-ad81-442645f52e1f
md"#### Volume of a Solid of Revolution (around x-axis)"

# ╔═╡ 6a43198c-9403-427e-96a9-4dea74647b88
md"$V = \int_{a}^{b} π [f(x)]^2 \text{d}x$"

# ╔═╡ 2aa17a5d-68da-400b-857f-b96dc60c23a3
md"Arc Length"

# ╔═╡ 1563678c-b230-44cf-a37a-54ba46785560
md"$s = \int_{a}^{b} \sqrt{1 + \left( \frac{dy}{dx} \right)^2} \text{d}x$"

# ╔═╡ 20baf2e2-9ba3-45ef-8653-db3208986467
md"Area of a Surface of Revolution (around x-axis)"

# ╔═╡ f4e08428-c37b-405b-b3eb-065e8e350f69
md"$S = \int_{a}^{b} 2 π f(x) \sqrt{1 + \left( \frac{dy}{dx} \right)^2} \text{d}x$"

# ╔═╡ 49c2a9e8-d8cf-4c44-9551-6b859389445f
volume, volume_error = quadgk(x -> π * f2(x)^2, a, b)

# ╔═╡ 1536828c-9378-4a80-96f1-9eb0bf3e0e7b
V = round(volume, digits=2)

# ╔═╡ 49678e95-1c9b-406c-ab65-d7346d80bcb6
md"""
a: $(a) | b: $(b) | f(a): $(ya) | f(b): $(yb) | f'(a): $(dyda) | f'(b): $(dydb) \
Area: $(A2) | Volume (x-axis): $(V)
"""

# ╔═╡ 06064f81-91d9-48ab-bddf-73af22771129
function plotcircles!(ax, a, b)
    for x in LinRange(a, b, 20)
        θ = LinRange(0, 2π, 360)
        lines!(ax,
            fill(x, 360),
            f2(x) * cos.(θ),
            f2(x) * sin.(θ),
            linewidth=2,
            color=:dodgerblue)
    end
end

# ╔═╡ b93420ee-4a7d-41c3-8bc4-8537c5bfbd4e
begin
    figi3 = Figure()

    axi3 = Axis3(figi3[1, 1],
        title="Revolution Around X-Axis",
        xlabel="x",
        ylabel="y",
        zlabel="z",
        aspect=:data,
        azimuth=-0.3π)

    plotcircles!(axi3, a, b)
    lines!(axi3, [0, 4], [0, 0], [0, 0], color=:black)
    xlims!(0, 4),
    ylims!(-2, 2),
    zlims!(-2, 2)

    figi3
end

# ╔═╡ b1b00d8e-eaa7-44af-a3d4-9da483d04bd3
md"#### Arc Length"

# ╔═╡ 301d9000-ad01-4d2a-b9d1-39948807e644
md"$s = ∫_{a}^{b}\sqrt{1 + \left(\frac{dy}{dx}\right)^2} dx$"

# ╔═╡ 186eb074-8080-4890-9bde-5682bf4cd1be
arc_length, arc_error = quadgk(x -> sqrt(1 + ForwardDiff.derivative(f2, x)^2),
    a, b)

# ╔═╡ f70b15a7-2046-4afa-97dd-f6189614813a
s = round(arc_length, digits=2)

# ╔═╡ 2d593935-d48a-41b9-ae3e-f625fe35f115
md"#### Area of a Surface of Revolution (around x-axis)"

# ╔═╡ 3ff291e6-af83-43e1-a2ad-f74d970781b0
md"$S = ∫_{a}^{b} 2πf(x) \sqrt{1 + \left(\frac{dy}{dx}\right)^2}dx$"

# ╔═╡ 7283fd54-f79d-4d85-b2c5-17ac2100599b
surface_area, surface_error = quadgk(x -> 2 * pi * f2(x) * sqrt(1 + ForwardDiff.derivative(f2, x)^2),
    a, b)

# ╔═╡ 48d32297-9c12-4e40-af86-38dd343cc7cc
S = round(surface_area, digits=2)

# ╔═╡ 0bcd0e72-8476-4893-889a-2de6a9f6ff2c
md"""
a: $(a) | b: $(b) | f(a): $(ya) | f(b): $(yb) | f'(a): $(dyda) | f'(b): $(dydb) \
Area: $(A2) | Volume (x-axis): $(V) | Arc Length: $(s) | Surface Area (x-axis): $(S)
"""

# ╔═╡ 1ecf555a-b74b-4fa1-a5f4-e47b62bed0a9
md"""
## 交互小节：一阶常微分方程

迁移自 `math_02_ode_1st.jl`，保留原有交互控件。
"""

# ╔═╡ 4f3f728d-b5a8-4a3a-a3ce-f2273a8266e6
md"### Add Packages"

# ╔═╡ 57bf296d-a71c-4f80-b0a6-a955dfb59bb5
md"### Continuous Compound Interest"

# ╔═╡ f18137df-088d-422d-a610-89309d17cc7f
md"#### Describe Problem"

# ╔═╡ a8abcbc7-4dab-48d8-ad00-26e2973af53a
md"##### ODE in DifferentialEquations.jl"

# ╔═╡ 3a6c1e70-1a9b-4188-954e-b6dbb2503ee6
md"#### Define Function"

# ╔═╡ c5f81fbf-141f-4837-bdf5-3bbfbdffe9f9
md"##### Continuous Compound Interest in Math"

# ╔═╡ fca0e31c-befd-4b5d-87bf-b9490aa09ef0
md"$\frac{du}{dt} = pu$"

# ╔═╡ 021a9fdf-4135-41cf-9d08-ac8b49c61363
md"##### Continuous Compound Interest in Julia"

# ╔═╡ 468f73bf-dc6d-44ca-860d-d9164a15d1db
m02_f(u, p, t) = p * u

# ╔═╡ 8172431d-f0a8-4501-9eae-67a6974815f1
md"#### Assign Variables"

# ╔═╡ ffaa9ba1-383c-4f55-954e-9c2a4da0964c
md"##### u: Bank Account Balance"

# ╔═╡ ee2502bb-e2a2-4027-aa73-b971cfd785d0
md"##### p: Annual Interest Rate"

# ╔═╡ a79ec9c7-6e65-44a8-a3d2-32a1648f3d19
md"##### t: Time in Years"

# ╔═╡ 5cc93607-05e3-4267-aee2-2cbd07b11380
t_begin = 0.0

# ╔═╡ cadc4371-4c70-452a-b39b-969b3944bb84
md"#### Define ODE Problem"

# ╔═╡ d13f83fd-cf34-4d53-a4f0-bfbffe67bce6
md"#### Solve Problem"

# ╔═╡ 6062e598-ba19-4765-805c-f49500ee1114
md"#### Plot Solution"

# ╔═╡ de59d658-6989-4a73-a2aa-aa52dcfec1f4
md"Years: $(@bind t_end Slider(1.0:50.0; default=1, show_value=true))"

# ╔═╡ c1fb5d13-04ab-4be8-83be-f5b8377374f2
tspan = (t_begin, t_end)

# ╔═╡ b71bebcd-74b6-47a8-bfb8-a1c251001f6c
md"Interest Rate: $(@bind p Slider(0.01:0.01:1.0; default=1, show_value=true))"

# ╔═╡ 3bbcb281-b0ad-4e40-a299-656275a2259d
md"Beginning Balance: $(@bind u_begin Slider(1.0:1000.0; default=1, show_value=true))"

# ╔═╡ 4494d459-f3d9-479f-bf8a-4e3f59d55ced
prob = ODEProblem(m02_f, u_begin, tspan, p)

# ╔═╡ 571aa527-2c13-4ed2-80c3-23fdc9824db3
sol = solve(prob)

# ╔═╡ a26f42fb-a0c2-498f-b695-05cb69bd8441
md"Ending Balance: $(round(Int, sol(t_end)))"

# ╔═╡ 1d508839-4d4e-49b6-b23a-79a7eaff5ff0
begin
    fig = Figure()

    ax = Axis(fig[1, 1],
        title="Continuous Compound Interest",
        xlabel="Time in Years",
        ylabel="Account Balance in Dollars")

    lines!(ax, sol, linewidth=2)

    # ax.xlims=0.0:50.0
    # ax.ylims=0.0:1_000_000.0
    fig
end

# ╔═╡ a62bee0a-80f7-4f1a-8167-dd763aa37285
sol(1)

# ╔═╡ be7a38a0-da16-46cb-b395-c0060d381f6c
md"#### Appendix: Euler's Number"

# ╔═╡ d0fc9dee-2e12-4259-a2c5-7eb952d975b3
EULER = ℯ

# ╔═╡ 4dbebbbe-85d0-4a35-b92f-8bc7b2546879
e_est = sol(1)

# ╔═╡ 7498f209-823c-403f-b7a6-4310747b19d0
EULER - e_est

# ╔═╡ eddd4a73-56da-462e-a307-db8165585fc3
md"### Verhulst Equation"

# ╔═╡ b40de35a-6785-43b2-b7f6-cf970d9fd0db
md"Reference: [Wikipedia Article](https://en.wikipedia.org/wiki/Pierre_Fran%C3%A7ois_Verhulst)"

# ╔═╡ 9bbbd23e-df3c-4b17-a667-e22236ee2512
md"#### Define Function"

# ╔═╡ 84ca923a-f42c-461d-bab6-d82949257e7e
md"##### Verhulst Equation in Math"

# ╔═╡ cc893ce8-bc3d-4d80-9a35-8e7605796d12
md"Version of equation popularized by Raymond Pearl and Lowell Reed:"

# ╔═╡ f125459b-6a52-4450-8c70-91dda897f6bd
md"$\frac{dN}{dt} = rN \left( 1 - \frac{N}{K} \right)$"

# ╔═╡ 6805de17-bc13-479d-b313-6cf3e9ff824c
md"where $N$ is the population at any time $t$,"

# ╔═╡ 00614db4-87a5-4d8b-b70b-1f98290b9e0a
md"and $r$ is the growth rate of the population,"

# ╔═╡ 5192afbc-a996-49b0-9353-5436073c0547
md"and $K$ is the maximum population that the environment can support."

# ╔═╡ 59be71cf-7ac2-425d-8b08-32bc3e0939d7
md"##### Verhulst Equation in Julia"

# ╔═╡ fc65df0d-2d76-475d-8828-6192b9b88a00
md"$f(u, p, t) = p[1]u \left( 1 - \frac{u}{p[2]} \right)$"

# ╔═╡ 3ad29700-3051-44c7-ae1a-7e0cd77ff6e1
# f(u, p, t) = p[1] * u * (1 - (u / p[2]))

# ╔═╡ 74b0622b-472f-4a04-8c26-d6af6eb70c0a
function verhulst(u, p, t)
    N = u
    r, K = p
    r * N * (1 - (N / K))
end

# ╔═╡ 35ac7251-e5b4-4f1b-889d-c050aba77fee
md"##### Assign Variables"

# ╔═╡ 214ed120-2835-4538-8b1a-01c7692c8d47
md"##### u: Population"

# ╔═╡ 6fffd834-bd69-4693-b35f-f9927bba84af
md"##### p: Parameters"

# ╔═╡ 542a16de-0317-46d1-ab45-46f0501e7c72
md"##### $r$: Growth Rate per Month"

# ╔═╡ 986f55b7-8250-45ca-b86b-464cb9b77e27
md"##### $K$: Maximum Population"

# ╔═╡ 6f61e04d-aca4-4969-be6e-285caf64e906
md"##### t: Time in Months"

# ╔═╡ 74349a66-234e-4189-946c-6a38f0859e3f
tv_begin = 0.0

# ╔═╡ 3aa1724a-0552-4bdb-a0e3-d3460e762530
md"#### Define ODE Problem"

# ╔═╡ 51eb2b19-44dc-4ae4-9abe-b505b06648b0
md"#### Solve Problem"

# ╔═╡ 3e3fa8af-b570-4ef2-bbca-4ed873ad97b8
md"#### Plot Solution"

# ╔═╡ 6abff375-9f38-4ce2-95f0-abbfbb8300df
md"Maximum Population ($K$): $(@bind K Slider(100.0:200.0; default=200, show_value=true))"

# ╔═╡ 4a990fc0-c7fa-4d7f-93e3-94727bfea8b6
md"Months: $(@bind tv_end Slider(1.0:72.0; default=72, show_value=true))"

# ╔═╡ 6b7acc95-78db-4c10-92ec-891e7738e774
tvspan = (tv_begin, tv_end)

# ╔═╡ 4db7beca-8a8c-4e21-90ff-bcf72490614c
md"Growth Rate ($r$): $(@bind r Slider(0.01:0.01:1.0; default=0.14, show_value=true))"

# ╔═╡ a1f925f1-1f72-463b-8185-37401dacba86
pv = [r, K]

# ╔═╡ e8b64ca3-5635-44f3-b1dd-6459a958da0a
md"Beginning Population: $(@bind N_begin Slider(1.0:20.0; default=1.0, show_value=true))"

# ╔═╡ d268ae4d-1e44-4271-bbc6-3781caa39a58
probv = ODEProblem(verhulst, N_begin, tvspan, pv)

# ╔═╡ 4479b19a-dc41-4615-9593-7a90ba76be97
solv = solve(probv)

# ╔═╡ d9891cd2-8f84-4334-ac85-c3820dd49c3a
md"Ending Population: $(round(Int, sol(tv_end)))"

# ╔═╡ 8cbcd765-7d12-44e2-9196-97dcc1835865
begin
    figv = Figure()

    axv = Axis(figv[1, 1],
        title="Verhulst Equation",
        xlabel="Time in Months",
        ylabel="Rabbit Population")

    lines!(axv, solv, linewidth=2)

    # ax.xlims=0.0:50.0
    # ax.ylims=0.0:1
    figv
end

# ╔═╡ Cell order:
# ╔═╡ b0592b84-d25e-5118-980e-751c8c87bf45
# ╔═╡ 64d281b2-b6b0-5695-9069-eaab4b55feea
# ╔═╡ 7528bd09-27d8-5013-b210-21b9355c5f15
# ╔═╡ aa0ece44-a790-5b2c-b2ca-f0c2ec519533
# ╔═╡ 68e56ca1-5b6f-4c9f-86c7-f0df94103a32
# ╔═╡ c3cb3454-6408-407c-aabb-23872698f10b
# ╔═╡ 12736edc-c279-48da-965c-9dd6fba37fbb
# ╔═╡ d985fade-73cc-4f7d-9e86-032a8f56f071
# ╔═╡ 8b04288e-3e49-4613-b0f6-b7ae19ab1df4
# ╔═╡ 2d7a5705-3aaa-4cad-b8bc-63a901ab667e
# ╔═╡ 6098d29d-4e25-46a2-a39a-d46855176d02
# ╔═╡ 0a61d00b-42d7-41de-9db4-192cbf8df15e
# ╔═╡ ead9bbc1-214e-41d7-b9a3-c6077f01de1e
# ╔═╡ 15d5e9a5-bd8c-4348-ba7e-49f67eca1ca9
# ╔═╡ a2b582bb-e14d-4477-aad6-4574265f28dd
# ╔═╡ 3543c0cf-f5f5-405c-b241-661bc5ee02e6
# ╔═╡ d846bb98-9052-4de0-9108-90ab27afea44
# ╔═╡ 0dec9eac-c42a-477e-8461-40cc6bca605d
# ╔═╡ 2a605aef-c77f-4b1f-b187-e459ebc2b2d5
# ╔═╡ 26b9942e-2a8e-4d53-8cf2-2fa65ca8e9b7
# ╔═╡ 5eb7d10a-1ee2-4114-ba0a-56adab4cb997
# ╔═╡ abdc9803-f384-4227-9732-be7fbdd96165
# ╔═╡ 9dddf97f-2902-47ac-b491-a000f990017c
# ╔═╡ 5cacf183-5c36-46fb-b9d2-72b0334827c0
# ╔═╡ 7a4b29ba-6244-4069-8dc5-e9724a6c4c12
# ╔═╡ a511202e-daf8-4461-93b2-bace7ca2f742
# ╔═╡ a851d03b-5206-490f-809d-1a0f2ca8b2aa
# ╔═╡ 311d53f8-dc3c-4a27-b029-c3b50fab1e2a
# ╔═╡ 517bf347-946e-4fd3-8e66-cc2429751755
# ╔═╡ 5a5ef384-b82f-4383-beca-8088a9cc961a
# ╔═╡ db33a999-2c0f-4cc0-b394-f2c84cbb299c
# ╔═╡ eab04037-6e2f-46f0-beb7-432c88ec7c42
# ╔═╡ de016bc2-a5a7-4740-ad0b-4d0f716a38e3
# ╔═╡ 383f2ca4-91ef-498a-b6c2-6f16f4d67986
# ╔═╡ d55891dc-89e8-4573-a769-d30746624750
# ╔═╡ 4214e43f-eac0-40bb-a3ec-f58975ecefd8
# ╔═╡ cd42ff10-f4eb-47da-b180-5a4e2dc85c35
# ╔═╡ ac8d6292-dd67-484f-806e-8658c9eb0408
# ╔═╡ 335cd9b7-96b4-41b5-bd3e-2e0afd76bc59
# ╔═╡ 5b2b5cae-a7ca-4caf-a09d-690821e4daf7
# ╔═╡ 32601f77-ae9a-4a00-809f-745f3900543e
# ╔═╡ 2e70647a-f6a1-4da4-b1b4-792282b3c7cd
# ╔═╡ 3a699332-81a8-4635-b624-577d406c7aad
# ╔═╡ c2dd44cf-6b61-45ae-8975-61db573a3fd0
# ╔═╡ eb73180c-b5ba-47b1-b213-3b0d2a608a3f
# ╔═╡ 1cd4aed0-fd46-42d2-8da5-06e8c67ce016
# ╔═╡ 31dbc1f2-5d6b-48e0-b837-71d5bc6eacf7
# ╔═╡ ec4e70b1-e0aa-4ad1-b12c-1c03ca38f5a1
# ╔═╡ 018f8db7-283e-4425-a2d9-e9355823c919
# ╔═╡ 3202ad11-cd02-4669-92c6-dd29b71708eb
# ╔═╡ a7d555ad-4c22-4c45-a63c-4f997edc855b
# ╔═╡ d1485e14-3fb7-440e-8c66-2a712bd59bc4
# ╔═╡ d82455e4-e0d3-4038-b6f1-58e7c9ea5692
# ╔═╡ 5c29c6b8-f26b-4081-87b8-c3504b968de6
# ╔═╡ 8f5212ae-be15-4e23-8c80-0a7cbb2c0bd2
# ╔═╡ e02dce48-8661-408c-a1e2-a7e6b6f85a3d
# ╔═╡ accecccc-ad82-40f0-aebf-80c7c751fef7
# ╔═╡ e6a9e0e8-d731-4f09-b219-3906df9e3ca0
# ╔═╡ 567de1f0-dc6d-403d-9323-dc32eab34b13
# ╔═╡ f6efcb7e-1334-4103-ad81-442645f52e1f
# ╔═╡ 6a43198c-9403-427e-96a9-4dea74647b88
# ╔═╡ 2aa17a5d-68da-400b-857f-b96dc60c23a3
# ╔═╡ 1563678c-b230-44cf-a37a-54ba46785560
# ╔═╡ 20baf2e2-9ba3-45ef-8653-db3208986467
# ╔═╡ f4e08428-c37b-405b-b3eb-065e8e350f69
# ╔═╡ 49c2a9e8-d8cf-4c44-9551-6b859389445f
# ╔═╡ 1536828c-9378-4a80-96f1-9eb0bf3e0e7b
# ╔═╡ 49678e95-1c9b-406c-ab65-d7346d80bcb6
# ╔═╡ 06064f81-91d9-48ab-bddf-73af22771129
# ╔═╡ b93420ee-4a7d-41c3-8bc4-8537c5bfbd4e
# ╔═╡ b1b00d8e-eaa7-44af-a3d4-9da483d04bd3
# ╔═╡ 301d9000-ad01-4d2a-b9d1-39948807e644
# ╔═╡ 186eb074-8080-4890-9bde-5682bf4cd1be
# ╔═╡ f70b15a7-2046-4afa-97dd-f6189614813a
# ╔═╡ 2d593935-d48a-41b9-ae3e-f625fe35f115
# ╔═╡ 3ff291e6-af83-43e1-a2ad-f74d970781b0
# ╔═╡ 7283fd54-f79d-4d85-b2c5-17ac2100599b
# ╔═╡ 48d32297-9c12-4e40-af86-38dd343cc7cc
# ╔═╡ 0bcd0e72-8476-4893-889a-2de6a9f6ff2c
# ╔═╡ 1ecf555a-b74b-4fa1-a5f4-e47b62bed0a9
# ╔═╡ 4f3f728d-b5a8-4a3a-a3ce-f2273a8266e6
# ╔═╡ 57bf296d-a71c-4f80-b0a6-a955dfb59bb5
# ╔═╡ f18137df-088d-422d-a610-89309d17cc7f
# ╔═╡ a8abcbc7-4dab-48d8-ad00-26e2973af53a
# ╔═╡ 3a6c1e70-1a9b-4188-954e-b6dbb2503ee6
# ╔═╡ c5f81fbf-141f-4837-bdf5-3bbfbdffe9f9
# ╔═╡ fca0e31c-befd-4b5d-87bf-b9490aa09ef0
# ╔═╡ 021a9fdf-4135-41cf-9d08-ac8b49c61363
# ╔═╡ 468f73bf-dc6d-44ca-860d-d9164a15d1db
# ╔═╡ 8172431d-f0a8-4501-9eae-67a6974815f1
# ╔═╡ ffaa9ba1-383c-4f55-954e-9c2a4da0964c
# ╔═╡ ee2502bb-e2a2-4027-aa73-b971cfd785d0
# ╔═╡ a79ec9c7-6e65-44a8-a3d2-32a1648f3d19
# ╔═╡ 5cc93607-05e3-4267-aee2-2cbd07b11380
# ╔═╡ cadc4371-4c70-452a-b39b-969b3944bb84
# ╔═╡ d13f83fd-cf34-4d53-a4f0-bfbffe67bce6
# ╔═╡ 6062e598-ba19-4765-805c-f49500ee1114
# ╔═╡ de59d658-6989-4a73-a2aa-aa52dcfec1f4
# ╔═╡ c1fb5d13-04ab-4be8-83be-f5b8377374f2
# ╔═╡ b71bebcd-74b6-47a8-bfb8-a1c251001f6c
# ╔═╡ 3bbcb281-b0ad-4e40-a299-656275a2259d
# ╔═╡ 4494d459-f3d9-479f-bf8a-4e3f59d55ced
# ╔═╡ 571aa527-2c13-4ed2-80c3-23fdc9824db3
# ╔═╡ a26f42fb-a0c2-498f-b695-05cb69bd8441
# ╔═╡ 1d508839-4d4e-49b6-b23a-79a7eaff5ff0
# ╔═╡ a62bee0a-80f7-4f1a-8167-dd763aa37285
# ╔═╡ be7a38a0-da16-46cb-b395-c0060d381f6c
# ╔═╡ d0fc9dee-2e12-4259-a2c5-7eb952d975b3
# ╔═╡ 4dbebbbe-85d0-4a35-b92f-8bc7b2546879
# ╔═╡ 7498f209-823c-403f-b7a6-4310747b19d0
# ╔═╡ eddd4a73-56da-462e-a307-db8165585fc3
# ╔═╡ b40de35a-6785-43b2-b7f6-cf970d9fd0db
# ╔═╡ 9bbbd23e-df3c-4b17-a667-e22236ee2512
# ╔═╡ 84ca923a-f42c-461d-bab6-d82949257e7e
# ╔═╡ cc893ce8-bc3d-4d80-9a35-8e7605796d12
# ╔═╡ f125459b-6a52-4450-8c70-91dda897f6bd
# ╔═╡ 6805de17-bc13-479d-b313-6cf3e9ff824c
# ╔═╡ 00614db4-87a5-4d8b-b70b-1f98290b9e0a
# ╔═╡ 5192afbc-a996-49b0-9353-5436073c0547
# ╔═╡ 59be71cf-7ac2-425d-8b08-32bc3e0939d7
# ╔═╡ fc65df0d-2d76-475d-8828-6192b9b88a00
# ╔═╡ 3ad29700-3051-44c7-ae1a-7e0cd77ff6e1
# ╔═╡ 74b0622b-472f-4a04-8c26-d6af6eb70c0a
# ╔═╡ 35ac7251-e5b4-4f1b-889d-c050aba77fee
# ╔═╡ 214ed120-2835-4538-8b1a-01c7692c8d47
# ╔═╡ 6fffd834-bd69-4693-b35f-f9927bba84af
# ╔═╡ 542a16de-0317-46d1-ab45-46f0501e7c72
# ╔═╡ 986f55b7-8250-45ca-b86b-464cb9b77e27
# ╔═╡ 6f61e04d-aca4-4969-be6e-285caf64e906
# ╔═╡ 74349a66-234e-4189-946c-6a38f0859e3f
# ╔═╡ 3aa1724a-0552-4bdb-a0e3-d3460e762530
# ╔═╡ 51eb2b19-44dc-4ae4-9abe-b505b06648b0
# ╔═╡ 3e3fa8af-b570-4ef2-bbca-4ed873ad97b8
# ╔═╡ 6abff375-9f38-4ce2-95f0-abbfbb8300df
# ╔═╡ 4a990fc0-c7fa-4d7f-93e3-94727bfea8b6
# ╔═╡ 6b7acc95-78db-4c10-92ec-891e7738e774
# ╔═╡ 4db7beca-8a8c-4e21-90ff-bcf72490614c
# ╔═╡ a1f925f1-1f72-463b-8185-37401dacba86
# ╔═╡ e8b64ca3-5635-44f3-b1dd-6459a958da0a
# ╔═╡ d268ae4d-1e44-4271-bbc6-3781caa39a58
# ╔═╡ 4479b19a-dc41-4615-9593-7a90ba76be97
# ╔═╡ d9891cd2-8f84-4334-ac85-c3820dd49c3a
# ╔═╡ 8cbcd765-7d12-44e2-9196-97dcc1835865
