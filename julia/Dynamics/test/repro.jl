# 复刻自 book-probability/python/{fractals,physics}.py 的 API 契约测试。
# 基线固化在 baselines/repro.jl；每个新导出函数都在此直接调用（覆盖不变量）。

@require_baseline repro begin
    @testset "contracts/repro fractals + physics" begin
        # Koch 海龟命令：order n 有 4^n 段 move
        @test count(c -> c[1] == :move, koch_cmds(1.0, 3)) == REPRO.koch_moves_n3
        pts = turtle_walk(koch_cmds(9.0, 0), (1.0, 2.0))
        @test contract_eq(pts[end], REPRO.koch0_end; rtol=0, atol=1e-12)
        @test count(c -> c[1] == :move, snowflake_cmds(1.0, 2)) == REPRO.snowflake_moves_n2

        sq = sierpinski_squares(0.0, 0.0, 1.0, 3)
        @test length(sq) == REPRO.squares_count
        @test contract_eq((sq[1].x, sq[1].y, sq[1].side, sq[1].level), REPRO.squares_first)
        @test sq[end].level == 0
        tr = sierpinski_triangles([(0.0, 0.0), (1.0, 0.0), (0.5, sqrt(3) / 2)], 2)
        @test length(tr) == REPRO.triangles_count

        fx, fy = barnsley_fern(200; seed=1337)
        @test contract_eq((minimum(fx), maximum(fx), maximum(fy)), REPRO.fern_extent; rtol=1e-12)

        c = general_dim_curves(k=500)
        vals = (c.tau[1], c.tau[end], c.dq1[1], c.dq2[end],
            maximum(c.f), c.xa[1], c.xa[end])
        @test contract_eq(vals, REPRO.general_dim; rtol=1e-12)

        @test contract_eq(vec(ising_grid(4, MersenneTwister(7))), REPRO.ising_grid4)
        g = ising_grid(3, MersenneTwister(1337))
        wolff_step!(g, 2.0, MersenneTwister(99))
        @test contract_eq(vec(g), REPRO.wolff_step_out)
        @test contract_eq(ising_wolff_history(; grid_size=3, temperature=2.0,
            num_steps=12, seed=1337), REPRO.ising12)
    end
end
