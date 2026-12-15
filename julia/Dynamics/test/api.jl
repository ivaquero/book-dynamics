@testset "exported api surface" begin
    @testset "symbolic helpers" begin
        @test first_order_difference(2, 5) == (5, 2)
        @test second_order_linear_closed_form(3, -2, 1, 3) == (2 // 1, 1 // 1, 2 // 1, -1 // 1)
        @test poly_eval(Rational{Int}[1, 2], 3) == 7
        @test poly_shift(Rational{Int}[1, 2], 1) == Rational{Int}[3, 2]
        @test poly_integrate(Rational{Int}[1, 2]) == Rational{Int}[0, 1, 1]
        cs = piecewise_time_coefficients(2)
        @test length(cs) == 3 && all(c -> c isa Vector{Rational{Int}}, cs)
        fs = piecewise_time_functions(2)
        @test length(fs) == 3 && all(f -> f isa Function, fs)
        @test julia_unstable_measure(0.5, 0.0) ≈ 2 * abs(0.5 + sqrt(complex(0.25 - 0.5)))
        @test cubic_real_roots(0, 1, 0, -1) == [-1.0, 1.0]
        @test bisect(identity, -1.0, 1.0) ≈ 0.0 atol=1e-10
        @test bisect(x -> x^2 - 4, 0.0, 3.0) ≈ 2.0 atol=1e-10
    end

    @testset "polynomial printing" begin
        @polyvar tx ty
        p = tx + 1
        @test sympy_poly_string(p) == "tx + 1"
        @test sympy_reduced_string([p], ty) == "([tx + 1], ty)"
    end

    @testset "mesh and cobweb" begin
        X, Y = gen_mesh((-1.0, 1.0, -2.0, 2.0), 5)
        @test size(X) == (5, 5) && size(Y) == (5, 5)
        @test X[1, 1] == -1.0 && X[1, end] == 1.0
        @test Y[1, 1] == -2.0 && Y[end, 1] == 2.0
        ts, xs, tc, xc = prepare_cobweb_data(4.0, 0.1, 6, 0.01)
        @test xs == cobweb_points(0.1, 4.0, 6)
        @test length(ts) == 6 && length(tc) == 100 && length(xc) == 100
    end

    @testset "plotting primitives" begin
        fig = Figure(size=(240, 240))
        ax = Axis(fig[1, 1])
        @test derivatives((1.0, 2.0), (a=1, b=0, c=0, d=-1), 0.0) == [1.0, -2.0]
        @test base_panel!(ax, (1, 0, 0, -1)) === ax
        @test panel_label!(fig, 1, "a") === fig
        X, Y = gen_mesh((-1.0, 1.0, -1.0, 1.0), 3)
        @test vector_field!(ax, X, Y, X, Y; color=:black) === ax
        @test arrows_param!(ax, 0.5, -1.0:0.5:1.0, (x, p) -> p * x) === ax
        @test arrows_with_r!(ax, 0.5, -1.0:0.5:1.0, (x, a, r) -> a * x + r, 2.0) === ax
        xs, ys = collect(1.0:100.0), collect(1.0:100.0)
        px, py, pt = pillar(xs, ys, 1)
        @test length(px) == 100 && px[1] == 1.0 && px[end] == 100.0
        @test pt == Float64.(1:100)
        @test pillars!(ax, xs, ys, 1) === ax
        @test trajectory_arrows!(ax, xs, ys) === ax
        @test eigen_ray!(ax, false; color=:black, sense=+1) === ax
        @test endswith(figure_path("__probe__"), "__probe__.png")
        @test isabspath(figure_path("__probe__"))
        @test book_theme!() === nothing
        cjk = book_cjk_font()
        @test cjk === nothing || cjk isa AbstractString
        @test book_zh_enabled() == (cjk !== nothing)
        # 字体探测是运行时查询、不在预编译期固化：注入空路径应返回 nothing。
        # find_cjk_font 为内部函数，直接以参数传入路径，避免 mock 全局 fontpaths。
        @test Dynamics.find_cjk_font(String[]) === nothing
        @test Dynamics.find_cjk_font() === cjk
        @test axis_arrow!(ax, (1.0, 1.0), (1.0, 1.0)) === ax  # 零长度不产生 NaN
        @test axis_arrow!(ax, (0.0, 0.0), (1.0, 1.0); head=0.1) === ax
        probe = figure_path("__probe_png__")
        try
            p = save_png!(fig, "__probe_png__"; px=1)
            @test p == probe && isfile(p)
            @test startswith(read(probe, String), "\x89PNG")
        finally
            rm(probe; force=true)
        end
    end
end

