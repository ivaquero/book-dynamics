# 帐篷映射的有理数迭代（对应 python/sympy/map_tent.py）。
# 忠实复刻原脚本：循环内不更新 x，故十次输出均为 (1/5, 2/5)；
# 文件末尾注释中的轨道需要 x = y 才会出现。
using Dynamics

x, mu = 1 // 5, 2
ratio(v) = replace(string(v), "//" => "/")

for _ in 1:10
    y = tent_map_rational(x, mu)
    println("($(ratio(x)), $(ratio(y)))")
end

# 若按 x = y 迭代，则期望序列为：
# (1/5, 2/5), (2/5, 2/5), (2/5, 4/5), (4/5, 4/5), (4/5, 2/5),
# (2/5, 2/5), (2/5, 4/5), (4/5, 4/5)
