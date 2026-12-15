# 数值基线（Julia 字面量），随 Git 版本库固化，缺失时用 git checkout 恢复
const CH06 = (
    homoclinic_rhs = [1.0, -1.0],
    homoclinic_rhs_c01 = [0.5, -0.4],
    homoclinic_end5 = [0.11329202008343936, 0.6200978854398008],
)
