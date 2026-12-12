#import "lib/lib.typ": *

#cover(info, styles: book-styles)
#contents(depth: 2, info: info, styles: book-styles)

#include "00-前言.typ"

#let chapter(filename) = {
  counter(math.equation).update(0)
  counter(figure.where(kind: image)).update(0)
  counter(figure.where(kind: table)).update(0)
  include filename
  counter(heading).update(0)
}

#chapter("01-平面系统.typ")
#chapter("02-种群与极限环.typ")
#chapter("03-哈密顿系统I.typ")
#chapter("04-哈密顿系统II.typ")
#chapter("05-分岔理论.typ")
#chapter("06-局部分岔.typ")
#chapter("07-极限环数.typ")
#chapter("08-连续型混沌.typ")
#chapter("09-线性离散.typ")
#chapter("10-离散型混沌.typ")
#chapter("11-复数型混沌.typ")
#chapter("12-延迟效应.typ")
#chapter("13-二元振荡器.typ")
#chapter("14-混沌控制.typ")
#chapter("15-非线性系统.typ")
#chapter("16-系统仿真.typ")
#chapter("17-元胞自动机与临界.typ")
#chapter("18-多主体建模.typ")
#chapter("A-常微分方程.typ")
#chapter("B-自指与可计算性.typ")
#chapter("C-符号表.typ")
#chapter("D-博弈论与社会科学建模.typ")
#chapter("E-复杂性观念小史.typ")
