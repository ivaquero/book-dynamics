# 动力系统入门

![code size](https://img.shields.io/github/languages/code-size/ivaquero/book-dynamics.svg)
![repo size](https://img.shields.io/github/repo-size/ivaquero/book-dynamics.svg)

一本面向高年级本科生与低年级研究生的进阶教材，以 Typst 排版。全书 18 章 + 4 附录，讨论非线性动力系统的定性方法：平面系统、相图与稳定性、分岔、极限环数目、混沌、时滞、控制、从连续模型到数值结果的完整链路，以及第 17–18 章的复杂性专题（元胞自动机与临界现象、多主体建模）；从收益表到向量场的演化博弈已并入第 2 章复制子方程，附录 C 只保留 Nash 均衡与零和博弈鞍点这两处共享数学工具的内容及一道权力指数悖论；附录 B 收录自指与可计算性，并把"复杂性"这一观念的来源拆开来看。四个附录不设习题，唯一内嵌的代码是一段 Julia 奎因。

本书是在既有材料基础上的大幅重写与扩充，不是译本。前言列出四处重点：极限环数目（第 7 章，Hilbert 第十六问题后半问）、复平面迭代（第 11 章，Julia 集与 Mandelbrot 集）、控制视角（第 12 章时滞与第 14 章 OGY / Pyragas 反馈）、数值环节（第 16 章，从插值误差到常微分方程数值解）。前言还给出四组主题的划分、章节依赖关系与两套学时建议（本科选修 48 学时、研究生学位课 64 学时）。每章有导语与本章小结，习题分基础、进阶、挑战三档。

## 构建

需要 [Typst](https://typst.app/) 0.13 或更高版本（CI 使用最新版）。首次编译时 Typst 会自动拉取 `lib/lib.typ` 中声明的 `@preview` 包（qooklet、touying-quick、physica、subpar、rexllent、typed-smiles 等）。

```bash
typst compile --root . dynamics.typ dynamics.pdf
```

`dynamics.typ` 是全书入口：封面、两级目录、前言、18 章正文与 4 个附录按此文件顺序装配，并在每章前重置公式、图、表计数器。公式、图、表按章编号；定理、定义、例题、引理与推论共用一条贯穿全书的连续计数，不分类型也不分章重置，因此正文引用它们一律走标签而非手写序号。参考文献按章分散在章末。

另有一份独立讲义 `slides/lagrange.typ`（拉格朗日插值在羊群追踪中的应用，18 页），不属于正文，需单独编译：

```bash
typst compile --root . slides/lagrange.typ slides/lagrange.pdf
```

章标题与正文中文使用楷体字族。仓库通过 `lib/qooklet-styles.toml`（qooklet 默认样式的仓库副本）把中文字体链扩展为 KaiTi → STKaiti → Noto CJK，并在全部模板调用点注入 `styles: book-styles`。若环境缺少链上某个字体，Typst 会对该缺失名各报一条告警并继续回退——告警不影响输出；要彻底消除，需保证链上至少一个字体可解析（本机与 CI 各余一类链上缺失名的告警属预期现象）。

## 配套代码

`julia/chNN/chNN_*.jl` 是各章绘图与数值实验脚本（共 106 个，按章分置于 `julia/ch01/`–`julia/ch18/` 子目录），`julia/` 顶层保留跨章共用工具与通用示例，`julia/Dynamics/` 是跨章共享的模型、积分器与绘图工具（含 `systems.jl`、`integrators.jl`、`plotting.jl`、`style.jl`、`ca.jl`、`sections.jl` 等模块；元胞自动机的演化核复用 `CellularAutomata.jl`，`ca.jl` 只做输出形状与记号封装；第 18 章的多主体仿真复用 `Agents.jl`，空间、邻居索引、调度与迁移都由该包承担）。依赖声明统一在根目录 `Project.toml`（CairoMakie、DifferentialEquations、DynamicPolynomials、Groebner、Agents 等，以及 PlutoPages 等笔记站依赖），要求 Julia 1.10+（CI 使用 1.13.5，两份 `Manifest.toml` 均锁定 1.13.5）。

从仓库根目录运行单个脚本：

```bash
julia --project julia/ch02/ch02_logistic_eq.jl
```

脚本默认按 `julia/Dynamics/src/style.jl` 的成书样式绘图，并把 SVG 写到 `images/`。章末「配套代码」清单列出该章实际使用的脚本；`chNN` 前缀指主要服务的章节，并非严格一一对应，个别脚本被前后两章共用，以清单为准。

全书 80 幅在用插图中，76 幅可由这些脚本溯源再生，其余 4 幅为历史遗留（图风与成书样式不一致，重制列入后续计划）。`julia/verify_figures.jl` 逐幅核对正文引用与脚本声明：引用了不存在的文件判为致命，在用无源、声明无引用、产物冗余只作提示列出，不阻断：

```bash
julia --project=julia/Dynamics julia/verify_figures.jl
```

## 交互笔记

`notebooks/course/` 收录 19 个 Pluto 笔记本（前言、第 1–18 章），附录 A–D 的 4 个笔记本位于同级的 `notebooks/extras/`；两者与仓库根目录的每个 Typst 源文件一一对应。`ch01`–`ch18` 的 106 个 `julia/chNN/chNN_*.jl` 绘图脚本按章聚合：每章一个 notebook，正文各脚本占一个 `let` 单元格以避免全局变量冲突，末尾以 `_show_result(main())` 内联显示图形；各章「补充小节」中超过 20 行的示例代码不再内联，只在 notebook 中标注脚本路径与输出图，源码统一存放在对应 `julia/chNN/` 脚本中。`Dynamics.figure_path` 在 notebook 中被重定向到临时目录，运行章节代码不会覆盖 `images/` 中的成书插图。`00`、`B`–`D` 没有对应脚本，只保留导航占位页。

发布沿用 `blog-julia/pluto-deployment-environment` 的 PlutoPages 体系：书籍脚本与笔记站共用根目录的 `Project.toml`、`Manifest.toml`，部署配置位于根目录的 `PlutoDeployment.toml`。直接依赖按用途限定为：数学笔记使用的 `Colors`、`ForwardDiff`、`QuadGK`、`ReverseDiff`、`PlutoUI`，课程脚本与 `Dynamics` 包使用的 `Agents`、`CairoMakie`、`CellularAutomata`、`DynamicPolynomials`、`Groebner`、`DifferentialEquations`，框架所需的 `HypertextLiteral`、`Pluto`、`PlutoPages`、`PlutoSliderServer`，以及以本地路径接入的 `Dynamics`。没有引入 `Turing`、`Tidier`、`RDatasets`、`GLM` 等无关包，`Manifest.toml` 只保留必要传递依赖。本地生成：

```bash
julia --project=. notebooks_build.jl
```

`PlutoDeployment.toml` 有两处 Windows 稳定性设置：`Export.number_of_parallel_tasks = 1` 让 notebook 串行导出；`Pluto.evaluation.workspace_use_distributed = false` 关闭 Malt 子进程，避免模板渲染阶段的 `Malt.TerminatedWorkerException` 及其级联 `TaskFailedException`。两者都牺牲少量速度换取可重复的生成结果。产物写入 `_site/`，生成报告写入 `notebooks_generation_report.html`，两者均已 gitignore；缓存位于 `_cache/`。`.github/workflows/notebooks.yml` 在相关文件变更时生成站点，并在 `master` 分支推送（或手动触发）后通过官方 GitHub Actions Pages 流程（`actions/configure-pages`、`actions/upload-pages-artifact`、`actions/deploy-pages`）部署到 `<用户>.github.io/book-dynamics/` 根路径，不再依赖 `gh-pages` 分支；仓库 Pages 设置中的构建类型为 GitHub Actions。

## 测试

```bash
julia --project=julia/Dynamics -e 'using Pkg; Pkg.test()'
```

`julia/Dynamics/test/` 的契约测试比对右端函数、积分终态与符号计算结果，基线以 Julia 字面量固化在 `julia/Dynamics/test/baselines/`。基线覆盖第 1–4、6–14 章及符号计算。第 8、12 两章除右端函数与积分终态外，还固化了 Poincaré 截面周期判据（`dde_rk4`、`crossings`、`section_period`、`cluster_means`、`local_maxima`）：时滞 LV 在 τ = 1、1.2、1.25、1.5 处给出周期 1、2、4、5，Lorenz 在 ρ = 100.0 与 99.96 处的「截面点数 / 每周期绕瓣圈数 / 周期长度」分别为 1/3/1.098 与 2/6/2.197；第 6 章的 Gröbner 基线进一步回代出七个实临界点。逐档数值可用 `julia/ch12/ch12_lv_section.jl` 与 `julia/ch08/ch08_lorenz_window.jl` 复现。

`.github/workflows/build.yml` 在 push、pull_request 与手动触发时依次安装中文字体、运行图文溯源预检、执行 Julia 测试、编译全书与讲义并上传 PDF artifact。`.github/workflows/notebooks.yml` 独立负责 Pluto 笔记站的生成与 Pages 部署。

## 目录结构

```text
dynamics.typ          全书入口与章计数器
00-前言.typ           定位、主题分组、章节依赖与两套学时建议
01–18-*.typ           正文（第 11 章含分形与维数一节，第 17–18 章为复杂性专题：元胞自动机与临界现象、多主体建模）
A-D-*.typ           附录：常微分方程 / 自指与复杂性观念 / 博弈论与社会科学建模 / 主要符号表
slides/lagrange.typ   独立讲义（不进正文）
lib/lib.typ           版式、编号环境与章末参考文献
lib/dynam.bib         参考文献
lib/info.toml         书名、作者、页眉页脚
lib/qooklet-styles.toml  楷体字体链的样式覆盖（见「构建」一节）
julia/                绘图与数值实验脚本：ch01/–ch18/ 按章存放 ch*.jl，顶层为通用工具，Dynamics/ 为共享包
julia/verify_figures.jl  图文溯源预检脚本
notebooks/course/       前言与第 1–18 章的 notebook（含并入的数学交互小节）
notebooks/extras/       附录 A–D 的 notebook（附录 A 含并入的数学交互小节）
notebooks/_includes/    站点布局与精简后的侧栏数据
PlutoDeployment.toml     PlutoPages 部署配置（串行导出、单进程求值）
notebooks_build.jl      PlutoPages 静态站点生成入口
data/                  正文表格数据（CSV，可导入编辑）
julia/Dynamics/test/  契约测试与数值基线
images/               插图资源，扁平存放
articles/             历史 PDF 产物
.github/workflows/    CI：图书构建与 Pluto 笔记站生成/部署
```
