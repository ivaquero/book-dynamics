"""
    euler_improved(f, t, y₀)

改进 Euler 法（Heun 法）：先用前向 Euler 预测，再取两端斜率的平均。二阶精度，O(h²)。
"""
function euler_improved(f, t, y₀)
    h = t[2] - t[1]
    y = zeros(length(t))
    y[1] = y₀

    for ii in firstindex(t):(lastindex(t) - 1)
        k₁ = f(t[ii], y[ii])
        k₂ = f(t[ii] + h, y[ii] + h * k₁)
        y[ii+1] = y[ii] + h * (k₁ + k₂) / 2
    end

    return y
end
