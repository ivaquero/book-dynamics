# 物理模型：Ising 格点与 Wolff 簇更新

using Random

"""size×size 的随机 ±1 自旋格点。"""
function ising_grid(size::Integer, rng::AbstractRNG)
    return 2 .* rand(rng, 0:1, size, size) .- 1
end

"""原地翻转一个 Wolff 簇；同向键以 `1 - exp(-2/T)` 的概率纳入簇。"""
function wolff_step!(grid::AbstractMatrix{<:Integer}, temperature::Real, rng::AbstractRNG)
    L = size(grid, 1)
    i, j = rand(rng, axes(grid, 1)), rand(rng, axes(grid, 2))
    cluster = Set([(i, j)])
    stack = [(i, j)]
    accept = 1 - exp(-2 / temperature)
    while !isempty(stack)
        ci, cj = pop!(stack)
        for (ni, nj) in ((mod1(ci + 1, L), cj), (mod1(ci - 1, L), cj),
                         (ci, mod1(cj + 1, L)), (ci, mod1(cj - 1, L)))
            if (ni, nj) ∉ cluster && grid[ni, nj] == grid[ci, cj] && rand(rng) < accept
                push!(cluster, (ni, nj))
                push!(stack, (ni, nj))
            end
        end
    end
    for (ci, cj) in cluster
        grid[ci, cj] = -grid[ci, cj]
    end
    return grid
end

"""逐簇更新并返回每步的总磁化强度（种子固定，结果可复现）。"""
function ising_wolff_history(; grid_size::Integer=3, temperature::Real=2.0,
    num_steps::Integer=1000, seed::Integer=1337)
    rng = MersenneTwister(seed)
    grid = ising_grid(grid_size, rng)
    history = Vector{Int}(undef, num_steps)
    for t in 1:num_steps
        wolff_step!(grid, temperature, rng)
        history[t] = sum(grid)
    end
    return history
end
