# 覆盖率不变量：每个导出的函数符号都必须在测试源码中被直接调用一次。
# 常量（DEFAULT_PARAMS）与模块自引用（Dynamics）非函数，不在此约束内。
@testset "exported functions are directly exercised" begin
    testdir = @__DIR__
    testfiles = [joinpath(testdir, f) for f in readdir(testdir)
                 if endswith(f, ".jl") && f != "contract.jl"]
    test_src = join([read(f, String) for f in testfiles], "\n")
    exported_funcs = [n for n in names(Dynamics) if getfield(Dynamics, n) isa Function]
    uncalled = [string(n) for n in exported_funcs if !occursin(string(n) * "(", test_src)]
    @test isempty(uncalled)
end
