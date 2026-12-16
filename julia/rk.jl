"""
    runge_kutta(f, t, y₀)

经典四阶 Runge-Kutta 法（RK4）：四斜率加权平均，精度 O(h⁴)。
k₁…k₄ 必须是各自独立的数组，否则赋值语句会让它们指向同一块内存。
"""
function runge_kutta(f, t, y₀)
    h = t[2] - t[1]
    n_steps = length(t) - 1

    k₁ = zeros(n_steps)
    k₂ = zeros(n_steps)
    k₃ = zeros(n_steps)
    k₄ = zeros(n_steps)
    y = zeros(n_steps + 1)
    y[1] = y₀

    for ii in eachindex(k₁)
        k₁[ii] = f(t[ii], y[ii])
        k₂[ii] = f(t[ii] + h / 2, y[ii] + h * k₁[ii] / 2)
        k₃[ii] = f(t[ii] + h / 2, y[ii] + h * k₂[ii] / 2)
        k₄[ii] = f(t[ii] + h, y[ii] + h * k₃[ii])
        y[ii+1] = y[ii] + h * (k₁[ii] + 2k₂[ii] + 2k₃[ii] + k₄[ii]) / 6
    end

    return y
end
