# 动力系统入门

一本面向高年级本科生与低年级研究生的进阶教材，以 Typst 排版。全书 16 章 + 3 附录，讨论非线性动力系统的定性方法：平面系统、相图与稳定性、分岔、极限环数目、混沌、时滞、控制，以及从连续模型到数值结果的完整链路。

本书是在既有材料基础上的大幅重写与扩充，不是译本。第 7 章（Hilbert 第十六问题与极限环数目）、第 11 章（Julia 集与 Mandelbrot 集）、第 12 章（时滞）与第 14 章（混沌控制）写得比同层次教材更深；前言给出了全书四组主题的划分、章节依赖关系与两套学时建议。每章有导语与本章小结，习题分基础、进阶、挑战三档。

## 构建

需要 [Typst](https://typst.app/) 0.13 或更高版本。首次编译时 Typst 会自动拉取 `lib/lib.typ` 中声明的 `@preview` 包（qooklet、physica、subpar、rexllent、typed-smiles 等）。

```bash
typst compile --root . dynamics.typ dynamics.pdf
```

`dynamics.typ` 是全书入口：封面、两级目录、前言、16 章正文与 3 个附录按此文件顺序装配。图、表按章编号，定理、定义、例题与推论只带标签不编号；参考文献按章分散在章末。

另有一份独立讲义 `slides/lagrange.typ`（拉格朗日插值在羊群追踪中的应用，18 页），不属于正文，需单独编译：

```bash
typst compile --root . slides/lagrange.typ slides/lagrange.pdf
```

编译时会有一条 `kaiti sc` 字体未找到的告警，不影响输出；安装楷体或替换 `lib/lib.typ` 中的字体设置即可消除。

## 配套代码

`julia/chXX_*.jl` 是各章绘图与数值实验脚本，`julia/Dynamics/` 是跨章共享的模型、积分器与绘图工具。依赖声明在 `Project.toml`（BifurcationKit、CairoMakie、DifferentialEquations、Symbolics、DynamicPolynomials、Groebner 等）。

从仓库根目录运行单个脚本：

```bash
julia --project julia/ch02_lotka_volterra.jl
```

脚本默认按 `julia/Dynamics/src/style.jl` 的成书样式绘图，并把 SVG 写到 `images/`。

书中插图多数由这些脚本生成。

## 测试

```bash
julia --project=julia/Dynamics -e 'using Pkg; Pkg.test()'
```

`julia/Dynamics/test/` 的契约测试比对右端函数、积分终态与符号计算结果，基线以 Julia 字面量固化在 `julia/Dynamics/test/baselines/`，不需要 Python 环境。`.github/workflows/build.yml` 在推送时编译全书与讲义并跑 Julia 测试。

## 目录结构

```text
dynamics.typ          全书入口与章计数器
00-前言.typ           定位、主题分组、学时建议
01–16-*.typ           正文
A/B/C-*.typ           附录：常微分方程 / 微积分技术 / 自指与可计算性
slides/lagrange.typ   独立讲义（不进正文）
lib/lib.typ           版式、编号环境与章末参考文献
lib/dynam.bib         参考文献
lib/info.toml         书名、作者、页眉页脚
julia/                绘图与数值实验脚本（julia/Dynamics/ 为共享包）
julia/Dynamics/test/  契约测试与数值基线
images/               插图资源，扁平存放
articles/             历史 PDF 产物
```
