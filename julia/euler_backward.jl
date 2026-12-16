"""
    euler_backward(f, t, y₀; iters=50, tol=1e-12)

后向 Euler 法：y[ii+1] = y[ii] + h * f(t[ii+1], y[ii+1])。
右端含未知量，属隐式格式；此处以前向 Euler 为初值做不动点迭代求解。
迭代收敛要求 h * |∂f/∂y| < 1，因此步长不能无限加大——这正是隐式格式
"稳定但每步更贵"的代价。精度仍是一阶 O(h)，胜在稳定域覆盖整个左半平面。
"""
function euler_backward(f, t, y₀; iters = 50, tol = 1e-12)
    h = t[2] - t[1]
    y = zeros(length(t))
    y[1] = y₀

    for ii in firstindex(t):(lastindex(t) - 1)
        z = y[ii] + h * f(t[ii], y[ii])
        for _ ∈ 1:iters
            z_new = y[ii] + h * f(t[ii+1], z)
            abs(z_new - z) < tol && break
            z = z_new
        end
        y[ii+1] = z
    end

    return y
end
