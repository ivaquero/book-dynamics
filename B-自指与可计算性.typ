#import "lib/lib.typ": *
#show: appendix-style.with(title: "自指与可计算性", info: info, styles: book-styles)

= 自我复制
<自我复制>

== Kleene 递归定理
<kleene-递归定理>

在可计算性理论中，Kleene 递归定理（Kleene's recursion theorems）是关于可计算函数应用于自身描述的一对基本结果。该定理由 Stephen Cole Kleene（1909\~1994）于 1938 年首次证明，并出现在他 1952 年出版的《元数学导论》（Introduction to Metamathematics）一书中。递归定理可应用于构造可计算函数上的某些运算的不动点、生成奎因（quine），以及通过递归定义构造函数。

先约定记号：若$F$和$G$是自然数上的偏函数，记号$F ≃ G$表示对每个$n$，$F(n)$与$G(n)$或者都被定义且相等，或者均未定义。

#theorem(ctext("第一递归定理"))[
  形如$ϕ_(i)(x) ≃ F_(i)(x; ϕ_1, …, ϕ_k)$的递推方程组，只要各泛函$F_i$偏递归，且只正地使用未知函数（不通过否定或取补来引用自身），它就存在最小解，并且这组解的索引可由方程组的索引机械地算出。
]

奎因是这一定理最轻巧的应用：把"程序$X$的输出是它自己的源码"写成一条满足上述形式的自指方程，定理保证它的最小解恰好就是这样一段程序——下一节给出的 Julia 代码正是这条方程的解。

#theorem(ctext("第二递归定理"))[
  对于任何偏递归函数$Q (x, y)$，存在一个索引$p$，使得$ϕ_p ≃ λ y⋅Q (p, y)$。
]

== 奎因
<奎因>

奎因是一种计算机程序，它不需要任何输入，只产生一份自己的源码副本作为唯一的输出。这类程序在可计算性理论和计算机科学文献中的标准术语是"自复制程序"。

奎因是执行环境的一个不动点，当执行环境被看作是将程序转化为其输出的函数时，奎因就是执行环境的一个不动点。在任何图灵完整的程序设计语言中都可能出现奎因，这是 Kleene 递归定理的直接结果。

"奎因"（Quine）这个名字是 Douglas Richard Hofstadter（1945\~）在他的科普书《Gödel, Escher, Bach: An Eternal Golden Braid》中提出的，以纪念哲学家 Willard Van Orman Quine（1908\~2000），他对间接自指法进行了广泛的研究，特别是对以下的悖论产生的表达方式，被称为奎因悖论（Quine's paradox）：

`"Yields falsehood when preceded by its quotation" yields falsehood when preceded by its quotation.`

= 代码
<奎因代码>

#let quine = read("julia/quine.jl")
#raw(quine, lang: "julia", block: true)
