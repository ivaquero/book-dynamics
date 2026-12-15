# 覆盖率不变量：每个导出的函数符号都必须在测试源码中被直接调用一次。
# 常量（DEFAULT_PARAMS）与模块自引用（Dynamics）非函数，不在此约束内。
# 用 AST 遍历提取 :call 的被调函数名，避免注释/字符串中的字面量造成误判。

"递归收集表达式中 `:call` 节点的被调函数名（Symbol；忽略 `getproperty` 等点号调用目标）。"
function called_names!(set::Set{Symbol}, ex)
    if ex isa Expr && ex.head === :call && !isempty(ex.args)
        f = ex.args[1]
        f isa Symbol && push!(set, f)
    end
    ex isa Expr && foreach(a -> called_names!(set, a), ex.args)
    return set
end

@testset "exported functions are directly exercised" begin
    testdir = @__DIR__
    testfiles = [joinpath(testdir, f) for f in readdir(testdir)
                 if endswith(f, ".jl") && f != "contract.jl"]
    called = Set{Symbol}()
    for f in testfiles
        called_names!(called, Meta.parseall(read(f, String)))
    end
    exported_funcs = [n for n in names(Dynamics) if getfield(Dynamics, n) isa Function]
    uncalled = [string(n) for n in exported_funcs if n ∉ called]
    @test isempty(uncalled)
end
