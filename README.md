# 动力系统入门

一本面向高年级本科生与低年级研究生的进阶教材，以 Typst 排版。全书 16 章 + 3 附录，讨论非线性动力系统的定性方法：平面系统、相图与稳定性、分岔、极限环数目、混沌、时滞、控制，以及从连续模型到数值结果的完整链路。

本书是在既有材料基础上的大幅重写与扩充，不是译本。第 7 章（Hilbert 第十六问题与极限环数目）、第 11 章（Julia 集与 Mandelbrot 集）、第 12 章（时滞）与第 14 章（混沌控制）写得比同层次教材更深；前言给出了四种阅读路径与两套学时建议。

## 构建

需要 [Typst](https://typst.app/) 0.13 或更高版本。首次编译时 Typst 会自动拉取 `lib/lib.typ` 中声明的 `@preview` 包（qooklet、physica、subpar、rexllent、typed-smiles 等）。

```bash
typst compile dynamics.typ dynamics.pdf
```

`dynamics.typ` 是全书入口：封面、两级目录、前言、16 章正文与 3 个附录按此文件顺序装配。每章的公式、图、表、定理、定义与例题均按章内编号；参考文献按章分散在章末。

编译时会有一条 `kaiti sc` 字体未找到的告警，不影响输出；安装楷体或替换 `lib/lib.typ` 中的字体设置即可消除。

## 配套代码

`python/chXX_*.py` 是各章绘图与数值实验脚本，`python/dynamics/` 是跨章共享的模型、积分器与绘图工具。依赖 numpy、scipy、matplotlib、sympy，由 conda / micromamba 环境承载。

从仓库根目录运行单个脚本：

```bash
python -m python.ch01_critical
```

书中插图多数由这些脚本生成；部分历史图片尚未标注生成脚本，见书中 `genby()` 溯源注。

## 目录结构

```text
dynamics.typ          全书入口与章计数器
00-前言.typ           定位、阅读路径、学时建议
01–16-*.typ           正文
A/B/C-*.typ           附录：常微分方程 / 微积分技术 / 自指与可计算性
lib/lib.typ           版式与编号环境
lib/dynam.bib         参考文献
lib/info.toml         书名、作者、页眉页脚
python/               绘图与数值实验脚本
images/               插图资源
```
