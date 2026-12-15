# 数值基线（Julia 字面量），随 Git 版本库固化，缺失时用 git checkout 恢复
const CH11 = (
    julia_samples = [0.002, 0.004, 0.005],
    mandel_samples = [50.0, 50.0, 11.0, 11.0],
)
