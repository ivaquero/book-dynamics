# 契约测试助手：将 Julia 计算结果与 python 基线（test/baselines/*.jl）比对。
# 基线文件由 `python tests/export_baselines.py` 生成，为 Julia 字面量 NamedTuple。

contract_eq(a::Real, b::Real; rtol=1e-8, atol=1e-12) = isapprox(a, b; rtol, atol)
contract_eq(a::Complex, b::Complex; rtol=1e-8, atol=1e-12) = isapprox(a, b; rtol, atol)

_flatten(x::Real) = Float64[x]
_flatten(x::AbstractArray) = vcat(_flatten.(vec(x))...)

function contract_eq(a::AbstractArray, b::AbstractArray; rtol=1e-8, atol=1e-12)
    aa, bb = _flatten(a), _flatten(b)
    length(aa) == length(bb) && all(isapprox.(aa, bb; rtol, atol))
end

contract_eq(a::Tuple, b::Tuple; kw...) =
    length(a) == length(b) && all(contract_eq(x, y; kw...) for (x, y) in zip(a, b))

contract_eq(a::NamedTuple, b::NamedTuple; kw...) =
    propertynames(a) == propertynames(b) &&
    all(contract_eq(getproperty(a, k), getproperty(b, k); kw...) for k in propertynames(a))

contract_eq(a::AbstractDict, b::AbstractDict; kw...) =
    Set(keys(a)) == Set(keys(b)) &&
    all(contract_eq(a[k], b[k]; kw...) for k in keys(a))

"""
    @require_baseline name begin ... end

加载 `baselines/<name>.jl` 后执行给定的契约测试块。
基线缺失时直接抛错，避免 CI 静默跳过测试而产生假绿。
"""
macro require_baseline(name, body)
    path = joinpath(@__DIR__, "baselines", string(name) * ".jl")
    isfile(path) || error("缺少基线 $path —— 先运行：python tests/export_baselines.py")
    include(path)
    return esc(body)
end
