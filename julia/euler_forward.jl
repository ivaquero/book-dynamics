"""
    euler_forward(f, t, y₀)

前向 Euler 法：y' = f(t, y)，t 为等距网格。一阶精度，O(h)。
"""
function euler_forward(f, t, y₀)
    h = t[2] - t[1]
    y = zeros(length(t))
    y[1] = y₀

    for ii in firstindex(t):(lastindex(t) - 1)
        y[ii+1] = y[ii] + h * f(t[ii], y[ii])
    end

    return y
end
