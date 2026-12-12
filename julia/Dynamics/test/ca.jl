# 第 17 章：演化核来自 CellularAutomata.jl，这里只锁住本书依赖的约定——
# 查表位序、边界语义、输出形状（时间在最末维）与 λ 的取值。
@testset "cellular automata" begin
    # 查表按 000…111 升序，索引 = 左*4 + 中*2 + 右
    @test rule_lookup_table(DCA(30)) == [0, 1, 1, 1, 1, 0, 0, 0]
    @test rule_lookup_table(DCA(18)) == [0, 1, 0, 0, 1, 0, 0, 0]
    @test rule_lookup_table(DCA(110)) == [0, 1, 1, 1, 0, 1, 1, 0]

    # Langton 的 λ（正文 §4 表）：查表中不返回背景态的比例
    @test ca_lambda(18) == 0.25
    @test ca_lambda(30; states=2, radius=1) == 0.5
    @test ca_lambda(110) == 0.625
    @test ca_lambda(250) == 0.75

    # 邻域：Moore(1) 八格、VonNeumann(1) 四格，均不含中心格
    moor = collect(neighborhood_offsets(Moore(1)))
    vneum = collect(neighborhood_offsets(VonNeumann(1)))
    @test length(moor) == 8 && length(vneum) == 4
    @test (0, 0) ∉ moor && (0, 0) ∉ vneum
    @test (1, 1) ∈ moor && (1, 1) ∉ vneum
    @test neighborhood_radius(Moore(1)) == 1 && neighborhood_radius(VonNeumann(1)) == 1

    # 边界语义：240 输出左邻居、170 输出右邻居，据此校验三种边界
    S = [1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1]
    @test next_state(DCA(240), S; boundary=Periodic())[1] == S[end]
    @test next_state(DCA(170), S; boundary=Periodic())[end] == S[1]
    @test next_state(DCA(240), S; boundary=Reflecting())[1] == S[2]
    @test next_state(DCA(170), S; boundary=Reflecting())[end] == S[end - 1]
    @test next_state(DCA(240), S; boundary=ConstantBoundary(0))[1] == 0
    @test next_state(DCA(90), [1, 0, 1, 0, 1]; boundary=Periodic()) == [1, 0, 0, 0, 1]

    # 输出形状：时间恒在最末维，且第一列即初态
    h = rollout(DCA(90), [0, 0, 1, 0, 0], 3; save=true)
    @test size(h) == (5, 4) && h[:, 1] == [0, 0, 1, 0, 0]
    e = ca_evolve(30, [0, 0, 1, 0, 0], 4)
    @test size(e) == (5, 4) && e[:, 1] == [0, 0, 1, 0, 0]
    @test size(ca_seed(90, 5, 1)) == (5, 1)
    @test_throws ArgumentError ca_evolve(30, [0, 1, 0], 0)

    # 单粒初态取第 x0 格，缺省正中
    s = ca_seed(90, 5, 2; x0=1)
    @test s[:, 1] == [1, 0, 0, 0, 0] && s[:, 2] == [0, 1, 0, 0, 1]

    # 规则 18 的严格自相似：活格数 y(t) = 2^s₂(t-1)（图案未触环边界时成立），
    # 故 y(2i) = 2y(i)，前 2^k 行累计活格 S(2^k) = 3^k。n=129 时 t ≤ 65 内有效，
    # 再晚图案与自身平移叠合，等式失效——这正说明环上"无周期"只是有限窗口的结论。
    h18 = ca_seed(18, 129, 33; x0=65)
    y18 = [count(!iszero, h18[:, t]) for t in 1:33]
    s2(m) = count(==(1), digits(m; base=2))
    @test all(y18 .== 2 .^ s2.(0:32))
    @test all(y18[2i] == 2y18[i] for i in 1:16)
    @test all(sum(y18[1:2^k]) == 3^k for k in 1:5)

    # 规则 90 在 GF(2) 上线性，倍时刻构型退化为初态的两个平移之和
    seed90 = [1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0]
    h90 = ca_evolve(90, seed90, 5)
    @test h90[:, 5] == xor.(circshift(seed90, 4), circshift(seed90, -4))

    # 规则 184：自由车流在周期边界下整体右移一格
    @test next_state(DCA(184), [1, 0, 1, 0, 0, 0]; boundary=Periodic()) == [0, 1, 0, 1, 0, 0]

    # 生命游戏的滑翔机：4 代后平移 (1,1)，二维历史为 rows × cols × t
    g = zeros(Int, 8, 8)
    for (i, j) in ((2, 4), (3, 5), (4, 5), (4, 4), (4, 3))
        g[i, j] = 1
    end
    gg = ca_evolve(Life(((3,), (2, 3))), g, 5)
    @test size(gg) == (8, 8, 5) && gg[:, :, 1] == g
    @test gg[:, :, 5] == circshift(g, (1, 1))
end

