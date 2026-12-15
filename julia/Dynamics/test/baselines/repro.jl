# 数值基线（Julia 字面量）：book-probability 的 fractals.py / physics.py 复刻 API。
# 随机源为固定种子的 MersenneTwister，跨版本可复现；缺失时用 git checkout 恢复。
const REPRO = (
    koch_moves_n3 = 64,
    koch0_end = (10.0, 2.0),
    snowflake_moves_n2 = 48,
    squares_count = 40,
    squares_first = (0.0, 0.0, 1.0, 3),
    triangles_count = 13,
    fern_extent = (-2.1371249636827914, 2.3867697199909919, 9.6723360299718006),
    general_dim = (39.999999999999993, -2.1442147857125544,
                   1.9047619047619047, 0.11285340977434498,
                   0.62486101497112012, 0.10721073928562773, 1.9962144214785711),
    ising_grid4 = [-1, 1, -1, 1, 1, 1, -1, -1, 1, 1, -1, 1, 1, 1, 1, 1],
    wolff_step_out = [-1, -1, -1, -1, -1, -1, 1, -1, -1],
    ising12 = [-3, -9, 9, -9, 9, -9, 9, -9, 9, -9, 9, -9],
)
