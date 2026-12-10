# 数值基线（Julia 字面量），随 Git 版本库固化，缺失时用 git checkout 恢复
const CH14 = (
    ogy_x_last = [0.7368421052631577],
    ogy_dr_sum = [0.043408730269492504],
    ogy_captured = [361],
    pyragas_lorenz_end = [8.192189223709073, 8.167817280449558, 26.6749815067869],
    pyragas_lorenz_target = [8.48528137423857, 8.48528137423857, 27.0],
    mg_equilibrium = [0.95305508830666397],
    mg_feedback_end = [1.7115776316641615],
)
