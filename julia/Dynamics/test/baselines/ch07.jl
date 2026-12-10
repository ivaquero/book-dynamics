# 数值基线（Julia 字面量），随 Git 版本库固化，缺失时用 git checkout 恢复
const CH07 = (
    lienard_rhs = [0.0, -1.0],
    lienard_rhs_mu2 = [0.35, -0.25],
    lienard_end5 = [-0.19762042965648355, 1.2360108311240532],
)
