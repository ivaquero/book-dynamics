# 数值基线（Julia 字面量），随 Git 版本库固化，缺失时用 git checkout 恢复
const CH03 = (
    duffing_rhs = [0.0, -0.99],
    duffing_rhs_eps0 = [1.0, -2.0],
    hamiltonian_pts = [-5.0, -3.0, 5.0],
    duffing_end20 = [0.4759500976176464, -0.8767713957293175],
    duffing_end100 = [0.6167588173323357, 0.7844310354979415],
)
