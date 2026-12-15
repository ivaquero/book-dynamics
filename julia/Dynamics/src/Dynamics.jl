"""
Dynamics —— 《动力系统入门》配套 Julia 包。

章节脚本（`julia/chNN_*.jl`）仅依赖本包；数值结果以固化的 Julia 字面量基线比对。
签名约定（全书统一）：

- 右端函数一律 out-of-place：`f(u, p, t)`，`p::NamedTuple` 携参数；
- 延迟系统右端为 `f(u, u_lag, p)`（`u_lag` 是 `t - lag*dt` 的状态，见 sections.jl）；
- 教学性积分器（euler 系列）手写保留，不代理给微分方程库；
- 绘图原语基于 CairoMakie，`book_theme!()` 复刻 matplotlib 侧的成书样式。

模块状态：systems / integrators / plotting / style / maps / ca / bifurcations / fractals / physics / symbolic / sections 均已就位。

导出面按实现模块分节列在文件下半部，可与 `include` 顺序一一对照：连续系统右端
(systems)、积分器 (integrators)、绘图原语 (plotting)、成书样式与图片输出 (style)、
离散映射 (maps)、元胞自动机 (ca)、分岔工具 (bifurcations)、分形 (fractals)、
物理模型 (physics)、符号计算 (symbolic)、延迟积分与截面周期判据 (sections)。章节脚本统一 `using Dynamics`，故维持单一扁平导出面；
按主题定位 API 时先看对应分节，再到同名源文件查实现。
"""
module Dynamics

using LinearAlgebra
using Random
using CairoMakie

# 导出表按实现模块分节，与下方 include 顺序一一对应；新增符号请归入所属分节。
# 章节脚本统一 `using Dynamics`，因此这里维持单一扁平导出面（不拆子命名空间）。
export DEFAULT_PARAMS

include("systems.jl")
include("integrators.jl")
include("plotting.jl")
include("style.jl")
include("maps.jl")
include("ca.jl")
include("bifurcations.jl")
include("fractals.jl")
include("physics.jl")
include("symbolic.jl")
include("sections.jl")

# ── systems：连续系统右端函数与默认参数 ──────────────────────────
export clarinet, collins, lotka_volterra, Holling_Tanner, logistic_eq, SIR, SEIR
export duffing_simple, hamiltonian_fun, duffing, hamiltonian_4d
export poincare_derivatives, poincare_dx_dt, homoclinic, lienard
export lorenz, rossler, HPG, HPG2, food_chain, bz_reaction
export mckey_glass, FHN, FHN_coupled, pulsed_FHN, pulsed_FHN_coupled, fhn_lim_derivatives

# ── integrators：教学积分器与单步函数 ────────────────────────────
export euler_fixed, euler_delay, solve_traj, rk4_step, euler_step

# ── plotting：网格、向量场与绘图原语 ─────────────────────────────
export derivatives, gen_mesh, vector_field!, pillar, pillars!, arrows_param!, arrows_with_r!
export base_panel!, panel_label!, fhn_nullclines
export trajectory_arrows!, eigen_ray!

# ── style：成书样式、统一字体、图片路径与共享绘图辅助 ───────────
export book_theme!, figure_path
export book_cjk_font, book_zh_enabled
export save_png!, axis_arrow!

# ── maps：离散映射、蛛网与 Lyapunov ──────────────────────────────
export logistic_map, henon, cobweb_points, iterate_map_2d
export prepare_cobweb_data, compute_henon_lyapunov_exponents

# ── ca：元胞自动机（封装 CellularAutomata.jl）─────────────────────
export DCA, CCA, TCA, Life
export Periodic, Reflecting, ConstantBoundary
export Moore, VonNeumann
export next_state, rollout, rule_lookup_table, neighborhood_offsets, neighborhood_radius
export ca_evolve, ca_seed, ca_lambda

# ── bifurcations：分岔图工具、根求解与 Lambert W ─────────────────
export logistic, budworm, hopf, snic, opinion, lac, allee, stability
export bisect, number_track, track_in_3D, cubic_real_roots, lambertw0

# ── fractals：复平面迭代集与分形构造 ────────────────────────────
export complex_set, julia_set, koch_cmds, turtle_walk, snowflake_cmds
export sierpinski_squares, sierpinski_triangles, barnsley_fern, general_dim_curves

# ── physics：Ising 格点与 Wolff 簇更新 ───────────────────────────
export ising_grid, wolff_step!, ising_wolff_history

# ── symbolic：符号/多项式工具与 Python 打印格式 ──────────────────
export first_order_difference, second_order_linear_closed_form, tent_map_rational
export holling_tanner_fixed_points, holling_tanner_jacobian
export power_series_coefficients, analytic_solution_coefficients
export groebner_lex, polynomial_divrem, s_polynomial, integerize, poly_coeff, constant_coeff
export sympy_poly_string, sympy_reduced_string
export poly_eval, poly_shift, poly_integrate, piecewise_time_coefficients
export piecewise_time_functions, julia_unstable_measure

# ── sections：延迟方程步段积分与 Poincaré 截面周期判据 ────────────
export lv_gestation, dde_rk4, crossings, section_period, cluster_means, local_maxima

end
