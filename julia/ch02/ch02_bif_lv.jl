# 左面板方向场 + 5 条轨线（v·(c/d, a/b)，v = 1..5），右面板 (10, 5) 时间序列。
# 坐标按原图像素布置（透明画布 1000×500）。
# ---------- scipy solve_ivp 默认 RK45 的逐位移植：Dormand–Prince 5(4)、简单步长控制、四次稠密输出 ----------
# 运行（仓库根目录）：julia --project julia/ch02/ch02_bif_lv.jl
# 输出：images/bif-lv.png

using CairoMakie
using Dynamics

RK_C = (0.0, 1/5, 3/10, 4/5, 8/9, 1.0)
RK_A = (
    (1/5,),
    (3/40, 9/40),
    (44/45, -56/15, 32/9),
    (19372/6561, -25360/2187, 64448/6561, -212/729),
    (9017/3168, -355/33, 46732/5247, 49/176, -5103/18656),
)
RK_B = (35/384, 0.0, 500/1113, 125/192, -2187/6784, 11/84)
RK_E = (-71/57600, 0.0, 71/16695, -71/1920, 17253/339200, -22/525, 1/40)
RK_P = (
    (1.0, -8048581381/2820520608, 8663915743/2820520608, -12715105075/11282082432),
    (0.0, 0.0, 0.0, 0.0),
    (0.0, 131558114200/32700410799, -68118460800/10900136933, 87487479700/32700410799),
    (0.0, -1754552775/470086768, 14199869525/1410260304, -10690763975/1880347072),
    (0.0, 127303824393/49829197408, -318862633887/49829197408, 701980252875/199316789632),
    (0.0, -282668133/205662961, 2019193451/616988883, -1453857185/822651844),
    (0.0, 40617522/29380423, -110615467/29380423, 69997945/29380423),
)
_rms(v) = sqrt(sum(abs2, v) / length(v))

function _rk45_init_step(f, t0, y0, t_bound, f0, rtol, atol)
    interval = abs(t_bound - t0)
    scale = atol .+ abs.(y0) .* rtol
    d0 = _rms(y0 ./ scale)
    d1 = _rms(f0 ./ scale)
    h0 = (d0 < 1e-5 || d1 < 1e-5) ? 1e-6 : 0.01 * d0 / d1
    h0 = min(h0, interval)
    f1 = f(t0 + h0, y0 .+ h0 .* f0)
    d2 = _rms((f1 .- f0) ./ scale) / h0
    h1 = (d1 <= 1e-15 && d2 <= 1e-15) ? max(1e-6, h0 * 1e-3) :
         (0.01 / max(d1, d2))^(1 / 5)
    return min(100 * h0, h1, interval)
end

function _rk45_solve(f, tspan, y0; rtol=1e-3, atol=1e-6)
    t, t_bound = float(tspan[1]), float(tspan[2])
    direction = t_bound > t ? 1.0 : -1.0
    y = collect(float.(y0))
    n = length(y)
    K = [zeros(n) for _ in 1:7]
    K[1] .= f(t, y)
    h_abs = _rk45_init_step(f, t, y, t_bound, K[1], rtol, atol)
    seg_t0 = Float64[]
    seg_t1 = Float64[]
    seg_y0 = Vector{Vector{Float64}}()
    seg_Q = Vector{Vector{Float64}}()
    while true
        min_step = 10 * abs(nextfloat(t) - t)
        step_rejected = false
        local t_new, y_new
        while true
            h_abs < min_step && error("required step size is less than spacing between numbers")
            h = h_abs * direction
            t_new = t + h
            if direction * (t_new - t_bound) > 0
                t_new = t_bound
            end
            h = t_new - t
            h_abs = abs(h)
            for s in 1:5
                a = RK_A[s]
                dy = zeros(n)
                for j in 1:s
                    a[j] == 0 && continue
                    @. dy += K[j] * a[j]
                end
                @. dy *= h
                K[s+1] .= f(t + RK_C[s+1] * h, y .+ dy)
            end
            y_new = copy(y)
            for j in 1:6
                RK_B[j] == 0 && continue
                @. y_new += K[j] * (h * RK_B[j])
            end
            K[7] .= f(t + h, y_new)
            scale = atol .+ max.(abs.(y), abs.(y_new)) .* rtol
            err = zeros(n)
            for j in 1:7
                RK_E[j] == 0 && continue
                @. err += K[j] * (RK_E[j] * h)
            end
            error_norm = _rms(err ./ scale)
            if error_norm < 1
                factor = error_norm == 0 ? 10.0 :
                         min(10.0, 0.9 * error_norm^(-0.2))
                step_rejected && (factor = min(1.0, factor))
                h_abs *= factor
                break
            else
                h_abs *= max(0.2, 0.9 * error_norm^(-0.2))
                step_rejected = true
            end
        end
        Q = zeros(n * 4)
        for i in eachindex(K[1]), j in 1:4
            s = 0.0
            for r in 1:7
                RK_P[r][j] == 0 && continue
                s += K[r][i] * RK_P[r][j]
            end
            Q[(i-1)*4+j] = s
        end
        push!(seg_t0, t)
        push!(seg_t1, t_new)
        push!(seg_y0, copy(y))
        push!(seg_Q, Q)
        t = t_new
        y = y_new
        K[1] .= K[7]
        t == t_bound && break
    end
    return seg_t0, seg_t1, seg_y0, seg_Q
end

function _rk45_dense(tq, seg_t0, seg_t1, seg_y0, seg_Q)
    uniq = vcat(seg_t0[1], seg_t1)
    n = length(seg_y0[1])
    out = Matrix{Float64}(undef, n, length(tq))
    for (k, t) in enumerate(tq)
        seg = clamp(searchsortedlast(uniq, t), 1, length(seg_t0))
        t0, t1 = seg_t0[seg], seg_t1[seg]
        h = t1 - t0
        x = (t - t0) / h
        p = (x, x^2, x^3, x^4)
        y0 = seg_y0[seg]
        Q = seg_Q[seg]
        for i in eachindex(y0)
            s = 0.0
            for j in 1:4
                s += Q[(i-1)*4+j] * p[j]
            end
            out[i, k] = y0[i] + h * s
        end
    end
    return out
end

function _solve_lv(u0; a=1.0, b=0.7, c=0.35, d=1.0)
    f(t, u) = [a*u[1] - b*u[1]*u[2], -c*u[2] + d*u[1]*u[2]]
    s0, s1, sy, sQ = _rk45_solve(f, (0.0, 100.0), collect(float.(u0)))
    return _rk45_dense(collect(range(0.0, 100.0; length=1000)), s0, s1, sy, sQ)
end

# ---------- 颜色映射（分段线性插值） ----------
function _pw_col(x, ctrl)
    x = clamp(x, 0.0, 1.0)
    for k in firstindex(ctrl):(lastindex(ctrl) - 1)
        x0, y0 = ctrl[k]
        x1, y1 = ctrl[k+1]
        if x <= x1
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
        end
    end
    return ctrl[end][2]
end

function _jet(x)
    r = _pw_col(x, ((0.0, 0.0), (0.35, 0.0), (0.66, 1.0), (0.89, 1.0), (1.0, 0.5)))
    g = _pw_col(x, ((0.0, 0.0), (0.125, 0.0), (0.375, 1.0), (0.64, 1.0), (0.91, 0.0), (1.0, 0.0)))
    b = _pw_col(x, ((0.0, 0.5), (0.11, 1.0), (0.34, 1.0), (0.65, 0.0), (1.0, 0.0)))
    return RGBf(r, g, b)
end

# ---------- 矩形裁剪（Sutherland–Hodgman） ----------
function _clip_edge(poly, inside, inter)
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

function _clip_rect(poly, xmin, xmax, ymin, ymax)
    p = poly
    p = _clip_edge(p, q -> q[1] >= xmin, (a, b) -> (t=(xmin - a[1]) / (b[1] - a[1]); Point2f(xmin, a[2] + t * (b[2] - a[2]))))
    p = _clip_edge(p, q -> q[1] <= xmax, (a, b) -> (t=(xmax - a[1]) / (b[1] - a[1]); Point2f(xmax, a[2] + t * (b[2] - a[2]))))
    p = _clip_edge(p, q -> q[2] >= ymin, (a, b) -> (t=(ymin - a[2]) / (b[2] - a[2]); Point2f(a[1] + t * (b[1] - a[1]), ymin)))
    p = _clip_edge(p, q -> q[2] <= ymax, (a, b) -> (t=(ymax - a[2]) / (b[2] - a[2]); Point2f(a[1] + t * (b[1] - a[1]), ymax)))
    return p
end



LV_A, LV_B, LV_C, LV_D = 1.0, 0.7, 0.35, 1.0
LV_W, LV_H = 1000, 500

# 版面几何（像素坐标，左上角为原点，y 向下）
L_X0, L_X1, L_Y0, L_Y1 = 51.0, 480.0, 10.0, 453.0   # left panel bbox
R_X0, R_X1 = 554.0, 983.0                           # right panel bbox (rows same)
_lpx(x) = L_X0 + (L_X1 - L_X0) / 5.0 * x
_lpy(y) = L_Y1 - (L_Y1 - L_Y0) / 10.0 * y
_rpx(t) = R_X0 + (R_X1 - R_X0) / 100.0 * t


function create_bif_lv_plot()
    fig = Figure(size=(LV_W, LV_H); backgroundcolor=:transparent, figure_padding=0)
    ax = Axis(fig[1, 1]; backgroundcolor=:transparent,
        limits=(0, LV_W, 0, LV_H), aspect=DataAspect(),
        xgridvisible=false, ygridvisible=false,
        xticksvisible=false, yticksvisible=false,
        xticklabelsvisible=false, yticklabelsvisible=false,
        xlabelvisible=false, ylabelvisible=false,
        leftspinevisible=false, rightspinevisible=false,
        topspinevisible=false, bottomspinevisible=false)
    ax.xminorticksvisible[] = false
    ax.yminorticksvisible[] = false
    # 像素坐标（y 向下）→ 绘图坐标（y 向上）
    P(x, y) = Point2f(x, LV_H - y)

    # ---------------- 数值解 ----------------
    t_eval = collect(range(0.0, 100.0; length=1000))
    x_eq, y_eq = LV_C / LV_D, LV_A / LV_B
    orbits = [_solve_lv([v * x_eq, v * y_eq]) for v in 1:5]
    ts_sol = _solve_lv([10.0, 5.0])
    # 右面板纵轴范围：对两条曲线取自动缩放（上下各留 5% 边距）
    ylo_d = min(minimum(ts_sol[1, :]), minimum(ts_sol[2, :]))
    yhi_d = max(maximum(ts_sol[1, :]), maximum(ts_sol[2, :]))
    pad = 0.05 * (yhi_d - ylo_d)
    ylo, yhi = ylo_d - pad, yhi_d + pad
    _rpy(v) = L_Y1 - (L_Y1 - L_Y0) * (v - ylo) / (yhi - ylo)

    # ---------------- 网格（曲线之下，按原图像素中心对齐） ----------------
    GRID = RGBf(176/255, 176/255, 176/255)
    glw = 0.8 * 100 / 72
    gridsegs = Point2f[]
    for c in (137.5, 223.5, 308.5, 394.5)
        push!(gridsegs, P(c, L_Y0), P(c, L_Y1))
    end
    for r in (364.5, 275.5, 187.5, 98.5)
        push!(gridsegs, P(L_X0, r), P(L_X1, r))
    end
    for c in (640.5, 726.5, 811.5, 897.5)
        push!(gridsegs, P(c, L_Y0), P(c, L_Y1))
    end
    for r in (379.5, 326.5, 273.5, 220.5, 167.5, 114.5, 61.5)
        push!(gridsegs, P(R_X0, r), P(R_X1, r))
    end
    linesegments!(ax, gridsegs; color=GRID, linewidth=glw)

    # ---------------- 方向场箭头 ----------------
    gx = collect(range(0.0, 5.0; length=20))
    gy = collect(range(0.0, 10.0; length=20))
    qpts = collect(Iterators.product(gy, gx))   # 与 meshgrid 相同的逐行 (y, x) 顺序
    X = [q[2] for q in qpts]
    Y = [q[1] for q in qpts]
    U = [LV_A*x - LV_B*x*y for (x, y) in zip(X, Y)]
    V = [-LV_C*y + LV_D*x*y for (x, y) in zip(X, Y)]
    M = hypot.(U, V)
    Mm = copy(M)
    Mm[Mm .== 0] .= 1.0
    Un, Vn = U ./ Mm, V ./ Mm
    N = length(X)
    sn = clamp(sqrt(N), 8.0, 25.0)
    width = 0.06 * 1.0 / sn          # 坐标轴宽度记作 1 个宽度单位
    amean = sum(abs.(complex.(Un, Vn))) / N
    scale = 1.8 * amean * sn / 1.0
    mmin, mmax = minimum(M), maximum(M)
    xq = [0.0, -4.5, -5.0, 0.0]
    yq = 0.5 .* [1.0, 1.0, 3.0, 0.0]
    ii = [1, 2, 3, 4, 3, 2, 1, 1]
    minsh = 1.0 * 5.0
    verts = Point2f[]
    faces = CairoMakie.GeometryBasics.TriangleFace{Int}[]
    vcols = RGBf[]
    function _emit!(poly, col)
        length(poly) < 3 && return
        base = length(verts)
        append!(verts, poly)
        append!(vcols, fill(col, length(poly)))
        for i in (firstindex(poly) + 1):(lastindex(poly) - 1)
            push!(faces, CairoMakie.GeometryBasics.TriangleFace{Int}(base + 1, base + i, base + i + 1))
        end
    end
    clipx0, clipx1, clipy0, clipy1 = L_X0, L_X1, L_Y0, L_Y1
    for k in eachindex(X)
        a = abs(complex(Un[k], Vn[k]))
        L = a * (1.0 / (scale * width))
        if L < 1.0
            th = (0:7) .* (pi / 3.0)
            xv = cos.(th) .* 0.5
            yv = sin.(th) .* 0.5
        else
            xv = xq .+ [0.0, 1.0, 1.0, 1.0] .* L
            yv = copy(yq)
            xv = xv[ii]
            yv = yv[ii]
            yv[4:7] .*= -1
            xv .-= 0.5 * xv[4]
        end
        theta = atan(Vn[k], Un[k])
        ct, st = cos(theta), sin(theta)
        dxx = (xv .* ct .- yv .* st) .* width
        dyy = (xv .* st .+ yv .* ct) .* width
        px = _lpx(X[k]) .+ 429.0 .* dxx
        py = _lpy(Y[k]) .- 429.0 .* dyy
        poly = Point2f[P(px[j], py[j]) for j in eachindex(px, py)]
        _emit!(_clip_rect(poly, clipx0, clipx1, LV_H - clipy1, LV_H - clipy0),
            _jet((M[k] - mmin) / (mmax - mmin)))
    end
    mesh!(ax, verts, faces; color=vcols, shading=false)

    # ---------------- 轨线与时间序列 ----------------
    for orb in orbits
        lines!(ax, [_lpx(orb[1, k]) for k in axes(orb, 2)], [LV_H - _lpy(orb[2, k]) for k in axes(orb, 2)]
            ; color=RGBf(1, 0, 0), linewidth=1.5 * 100 / 72, joinstyle=:round, linecap=:square)
    end
    lines!(ax, _rpx.(t_eval), [LV_H - _rpy(v) for v in ts_sol[1, :]]
        ; color=RGBf(31/255, 119/255, 180/255), linewidth=1.5 * 100 / 72)
    lines!(ax, _rpx.(t_eval), [LV_H - _rpy(v) for v in ts_sol[2, :]]
        ; color=RGBf(255/255, 127/255, 14/255), linewidth=1.5 * 100 / 72)

    # ---------------- 边框与刻度 ----------------
    fsegs = Point2f[]
    for p in ((L_X0 + 0.5, L_Y0 + 0.5), (L_X1 + 0.5, L_Y0 + 0.5), (L_X1 + 0.5, L_Y1 + 0.5), (L_X0 + 0.5, L_Y1 + 0.5))
        push!(fsegs, P(p[1], p[2]))
    end
    for p in ((R_X0 + 0.5, L_Y0 + 0.5), (R_X1 + 0.5, L_Y0 + 0.5), (R_X1 + 0.5, L_Y1 + 0.5), (R_X0 + 0.5, L_Y1 + 0.5))
        push!(fsegs, P(p[1], p[2]))
    end
    BLK = RGBf(0, 0, 0)
    linesegments!(ax, fsegs; color=BLK, linewidth=0.8 * 100 / 72)

    ticklen = 3.5 * 100 / 72
    tsegs = Point2f[]
    for c in (51.5, 137.5, 223.5, 308.5, 394.5, 480.5)
        push!(tsegs, P(c, 453.5), P(c, 453.5 + ticklen))
    end
    for c in (554.5, 640.5, 726.5, 811.5, 897.5, 983.5)
        push!(tsegs, P(c, 453.5), P(c, 453.5 + ticklen))
    end
    for r in (453.5, 364.5, 275.5, 187.5, 98.5, 10.5)
        push!(tsegs, P(51.5, r), P(51.5 - ticklen, r))
    end
    for r in (432.5, 379.5, 326.5, 273.5, 220.5, 167.5, 114.5, 61.5)
        push!(tsegs, P(554.5, r), P(554.5 - ticklen, r))
    end
    linesegments!(ax, tsegs; color=BLK, linewidth=0.8 * 100 / 72)

    # ---------------- 文字 ----------------
    FS = 10 * 100 / 72
    txt(x, y, s; halign=:center, valign=:center, rot=0.0, fs=FS) =
        text!(ax, P(x, y); text=s, align=(halign, valign), rotation=rot,
            fontsize=fs, color=BLK)
    # tick labels
    for (k, s) in enumerate(("0", "1", "2", "3", "4", "5"))
        txt(_lpx(k - 1), 453.5 + ticklen + 1.5, s; halign=:center, valign=:top)
    end
    for (k, s) in enumerate(("0", "20", "40", "60", "80", "100"))
        txt(_rpx(20 * (k - 1)), 453.5 + ticklen + 1.5, s; halign=:center, valign=:top)
    end
    for (k, s) in enumerate(("0", "2", "4", "6", "8", "10"))
        txt(51.5 - ticklen - 5.0, _lpy(2 * (k - 1)) + 0.75, s; halign=:right, valign=:center)
    end
    for (k, s) in enumerate(("0.0", "2.5", "5.0", "7.5", "10.0", "12.5", "15.0", "17.5"))
        txt(554.5 - ticklen - 5.0, _rpy(2.5 * (k - 1)) + 0.75, s; halign=:right, valign=:center)
    end
    # axis labels
    txt((L_X0 + L_X1) / 2, 488.0, "Number of Preys"; halign=:center, valign=:center)
    txt(9.5, (L_Y0 + L_Y1) / 2 + 0.5, "Number of Predators"; halign=:center, valign=:center, rot=pi / 2)
    txt((R_X0 + R_X1) / 2, 488.0, "Time"; halign=:center, valign=:center)
    txt(500.0, (L_Y0 + L_Y1) / 2 + 2.5, "Population"; halign=:center, valign=:center, rot=pi / 2)

    # ---------------- 图例 ----------------
    function _rrect(x0, y0, x1, y1, r)
        pts = Point2f[]
        for (cx, cy, a0) in ((x1 - r, y0 + r, -pi/2), (x1 - r, y1 - r, 0.0),
            (x0 + r, y1 - r, pi/2), (x0 + r, y0 + r, pi))
            for t in 0:8
                a = a0 + (pi/2) * t / 8
                push!(pts, P(cx + r * cos(a), cy + r * sin(a)))
            end
        end
        return pts
    end
    LEG_FACE = RGBAf(1, 1, 1, 0.8)
    LEG_EDGE = RGBAf(204/255, 204/255, 204/255, 0.8)
    # left legend
    poly!(ax, _rrect(355.5, 17.5, 473.5, 126.5, 3.0); color=LEG_FACE, strokecolor=LEG_EDGE, strokewidth=0.8 * 100 / 72)
    # right legend
    poly!(ax, _rrect(859.5, 17.5, 976.5, 63.5, 3.0); color=LEG_FACE, strokecolor=LEG_EDGE, strokewidth=0.8 * 100 / 72)
    labels = ["X0=(0, 1)", "X0=(1, 3)", "X0=(1, 4)", "X0=(1, 6)", "X0=(2, 7)"]
    for k in 1:5
        yc = 28.0 + 21.0 * (k - 1)
        lines!(ax, [P(361.0, yc), P(388.0, yc)]; color=RGBf(1, 0, 0), linewidth=1.5 * 100 / 72,
            linecap=:square)
        txt(400.1, yc + 0.5, labels[k]; halign=:left, valign=:center)
    end
    lines!(ax, [P(865.0, 28.0), P(892.0, 28.0)]; color=RGBf(31/255, 119/255, 180/255),
        linewidth=1.5 * 100 / 72, linecap=:square)
    txt(904.1, 28.5, "Preys"; halign=:left, valign=:center)
    lines!(ax, [P(865.0, 49.0), P(892.0, 49.0)]; color=RGBf(255/255, 127/255, 14/255),
        linewidth=1.5 * 100 / 72, linecap=:square)
    txt(904.1, 49.5, "Predators"; halign=:left, valign=:center)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_bif_lv_plot()
    return fig, Dynamics.save(fig, "bif-lv")
end

main()
