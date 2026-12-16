# 图文溯源预检：校验正文 image() 引用与 julia 脚本输出的双向映射。
# 扫描 julia/ 顶层脚本以及 julia/chNN/、julia/sympy/ 子目录（跳过 julia/Dynamics/ 包源码）。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/verify_figures.jl
# 退出码：存在 FAIL 级问题时为 1，否则 0（WARN 不影响）。
#
# 图分三类：正文 image() 引用的图、正文 #companion 清单脚本产出的配图（仅作
# 代码清单配图，不进正文，属预期）、既无引用也不在 companion 清单的孤儿图。
# 后者才报 WARN，避免把有意不入正文的配套图误判为孤儿。

const ROOT = normpath(joinpath(@__DIR__, ".."))
const IMGDIR = "images"

# ---------- 收集正文引用 ----------
function typ_refs()
    refs = Dict{String, Vector{String}}()
    for f in sort(filter(e -> endswith(e, ".typ"), readdir(ROOT)))
        txt = try
            read(joinpath(ROOT, f), String)
        catch
            continue
        end
        for m in eachmatch(r"""image\(\s*"([^"]+?\.(?:svg|png|jpe?g))"""i, txt)
            push!(get!(refs, m.captures[1], String[]), f)
        end
    end
    return refs
end

# ---------- 收集正文 companion 脚本清单 ----------
function companion_scripts()
    scripts = Set{String}()
    for f in sort(filter(e -> endswith(e, ".typ"), readdir(ROOT)))
        txt = try
            read(joinpath(ROOT, f), String)
        catch
            continue
        end
        for m in eachmatch(r"#companion\(\s*(.*?)\s*\)"s, txt)
            for s in eachmatch(r"\x22(julia/[^\x22]+\.jl)\x22", m.captures[1])
                push!(scripts, s.captures[1])
            end
        end
    end
    return scripts
end

# ---------- 收集脚本声明的输出 ----------
function script_outputs()
    outs = Dict{String, Vector{String}}()   # "images/x.png" => ["julia/xxx.jl", ...]
    fmt_re = r"""fmt\s*=\s*\x22(\w+)\x22"""
    jldir = joinpath(ROOT, "julia")
    dirs = String[jldir]
    for sub in sort(readdir(jldir))
        sub == "Dynamics" && continue
        d = joinpath(jldir, sub)
        isdir(d) && push!(dirs, d)
    end
    script_files = String[]
    for d in dirs
        for f in sort(filter(e -> endswith(e, ".jl") && e != "verify_figures.jl", readdir(d)))
            push!(script_files, "julia/" * replace(relpath(joinpath(d, f), jldir), '\\' => '/'))
        end
    end
    for src in script_files
        txt = read(joinpath(ROOT, src), String)
        declare(name, fmt = "png") =
            push!(get!(outs, "$IMGDIR/$(strip(name)).$fmt", String[]), src)
        guess_fmt(tail) = tail === nothing ? "png" :
            (fm = match(fmt_re, string(tail)); fm === nothing ? "png" : fm.captures[1])
        # Dynamics.save(fig, "name"; ... fmt="x")（也接受 const NAME = "..." 变量）
        vars = Dict{AbstractString, String}()
        for v in eachmatch(r"""const\s+(\w+)\s*=\s*\x22([^"\x22]+)\x22""", txt)
            vars[v.captures[1]] = v.captures[2]
        end
        figname(s) = haskey(vars, s) ? vars[s] : s
        for m in eachmatch(r"""Dynamics\.save\([^,()]+,\s*(\x22([^"\x22]+)\x22|([A-Za-z_]\w*))((?:\s*;[^)]*)?)""", txt)
            raw = m.captures[2] === nothing ? figname(string(m.captures[3])) : string(m.captures[2])
            declare(raw, guess_fmt(m.captures[4]))
        end
        # Dynamics.figure_path("name"; fmt="x")
        for m in eachmatch(r"""figure_path\(\s*"([^"]+)"((?:\s*;[^)]*)?)""", txt)
            declare(m.captures[1], guess_fmt(m.captures[2]))
        end
        # Dynamics.save_png!(fig, "name"; ...)（直接落盘 PNG）
        for m in eachmatch(r"""save_png!\([^,()]+,\s*"([^"]+)"(?:\s*;)""", txt)
            declare(m.captures[1], "png")
        end
        # 直接以字符串路径保存（如 CairoMakie.save("images/x.png", fig)）
        for m in eachmatch(r"""(?:CairoMakie\.)?save\(\s*\x22((?:[^\x22\\]|\\.)+\.(?:svg|png))\x22"""i, txt)
            p = replace(m.captures[1], "\\" => "/")
            p = startswith(p, IMGDIR) ? p : joinpath(IMGDIR, basename(p))
            push!(get!(outs, p, String[]), src)
        end
    end
    return outs
end

function main()
    refs = typ_refs()
    outs = script_outputs()
    companion = companion_scripts()
    fails = String[]

    # 1) 引用完整性（FAIL）
    for (path, users) in sort(collect(refs))
        fp = joinpath(ROOT, path)
        if !isfile(fp)
            push!(fails, "缺失：$path（被 " * join(users, ", ") * " 引用）")
        elseif filesize(fp) == 0
            push!(fails, "空文件：$path")
        end
    end

    # 2) 有引用但无脚本产图（WARN，即"历史遗留图"）
    unlinked = sort([p for (p, _) in refs if !haskey(outs, p)])
    # 3) 有脚本产图但正文无引用，按是否列入 companion 清单拆成两类
    unrefed = [p for (p, _) in outs if !haskey(refs, p) && isfile(joinpath(ROOT, p))]
    in_companion = p -> all(s -> s in companion, outs[p])
    companion_only = sort(filter(in_companion, unrefed))  # 配套代码配图，预期行为
    orphans = sort(filter(p -> !in_companion(p), unrefed))  # 真孤儿，WARN
    # 4) 有脚本声明但产物不在盘上（WARN，未运行或已清理）
    notmade = sort([p for (p, _) in outs if !isfile(joinpath(ROOT, p))])

    println("== 图文溯源预检 ==")
    println("正文引用图片：$(length(refs)) 幅；脚本声明输出：$(length(outs)) 个")
    println("匹配（有引用且有源）：$(length(refs) - length(unlinked))")
    println("正文 companion 脚本：$(length(companion)) 个")
    if !isempty(unlinked)
        println("\n[无脚本的在用图] $(length(unlinked)) 幅（历史遗留）：")
        foreach(p -> println("  - $p"), unlinked)
    end
    if !isempty(companion_only)
        println("\n[配套代码配图] $(length(companion_only)) 幅（companion 脚本产出，按设计不入正文）：")
        foreach(p -> println("  - $p  ← " * join(unique(outs[p]), ", ")), companion_only)
    end
    if !isempty(orphans)
        println("\n[孤儿输出：正文无引用且脚本不在 companion 清单] $(length(orphans)) 个：")
        foreach(p -> println("  - $p  ← " * join(unique(outs[p]), ", ")), orphans)
    end
    if !isempty(notmade)
        println("\n[脚本声明但盘上无文件] $(length(notmade)) 个：")
        foreach(p -> println("  - $p  ← " * join(unique(outs[p]), ", ")), notmade)
    end

    foreach(f -> println("FAIL: ", f), fails)
    println(isempty(fails) ? "\n结果：OK（引用完整性通过）" : "\n结果：FAIL（$(length(fails)) 项）")
    return isempty(fails) ? 0 : 1
end

exit(main())
