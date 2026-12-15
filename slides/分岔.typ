#import "../lib/lib.typ": *
#show: touying-quick.with(
  title: "分岔：生态系统的突变与演化",
  info: slide,
  bgimg: bgyellowish,
  theme: "green",
)

= 种群

== 自然界真实的种群变化

#columns()[
  #import "@preview/quan:0.2.2": quan, quan-init, quan-style
  #quan-init(digits: "1-5")
  #quan-style(stroke: 1em)

  #set text(size: 18pt)

  #quan(1) 稳定平衡态

  种群数量长期维持在固定水平，无显著波动

  #quan(2) 规则振荡

  种群呈现周期性波动，如季节性变化导致的数量起伏

  #quan(3) 突然归零

  种群在特定时刻突然崩溃至灭绝，事前无明显征兆

  #quan(4) 混沌乱跳

  种群数量呈现看似随机的剧烈波动，无固定周期

  #colbreak()
  #figure(
    image("../images/pop-mode.png", height: 75%),
    caption: none,
  )
]

== 马尔萨斯模型

#[
  #set text(size: 17pt)
  1798年，马尔萨斯（Thomas Malthus）在《种群原理》中提出：一个国家粮食产量的增加会改善人民的福利，但这种改善是暂时的，因为它导致了种群的增长，而种群的增长又反过来恢复了原来的人均生产水平。这称为 Malthus 陷阱。
]

#columns(gutter: -2em)[
  #set text(size: 17pt)
  令时刻$t$时的总种群为$X(t)$，平均生育率为$b$，平均死亡率为$d$，则有

  $
    dv(X(t), t) = (b - d) X(t)
  $

  令净增长率$r = b - d$，则

  $ frac(X^'(t), X(t)) = r $

  积分得

  $ X(t) = X(0) e^(r t) $

  其中，$X(0)$为初始种群数量。

  #colbreak()
  #figure(
    image("../images/fig-malthus.png", width: 60%),
    caption: "Thomas Malthus (1766~1834)",
    supplement: none,
  )
]

== 马尔萨斯模型的局限性

#[
  Malthus 在写这篇文章时，与 18 世纪欧洲流行的观点相反，后者认为社会是不断进步的，原则上是可改善的。
]

#columns()[
  - 马尔萨斯模型的限制因子
    - 净增长率$r$
  - 马尔萨斯模型的缺陷
    - 提出受到时代局限
    - 未考虑种间竞争的影响
  - 导致不切实际的悲观结论

  #colbreak()
  #figure(
    image("../images/demo-malthusian.png", width: 80%),
    caption: text("不同增长率下的种群曲线", 12pt),
    supplement: none,
  )
]

== 逻辑模型

#[
  逻辑方程（Logistic equation）最初由比利时数学家 Pierre-François Verhulst（1804\~1849）于 1838 年提出的。Logistic 模型揭示了资源限制如何使种群增长从指数模式转变为S型曲线，最终趋于环境容纳量$K$，这一基础框架为理解后续的分岔现象提供了必要的数学语言和生态直觉。
]

#columns()[
  #set text(size: 18pt)
  - 种群初期呈指数增长，出生率远大于死亡率，资源相对充裕，竞争压力较小
    - 随着密度增加，资源竞争加剧，有效增长率线性下降，形成密度制约效应
    - 种群数量逼近环境容纳量$K$时，增长速率趋近于零，系统达到动态平衡

    #figure(
      image("../images/bif-logistic.png", width: 70%),
      caption: link("https://www.geogebra.org/m/kns7epav")[#text(
        "让我们来滑动一下",
        12pt,
      )],
      supplement: none,
    )
]

#pagebreak()

#columns()[
  #set text(size: 17pt)
  对单一种群，设其自然增长率为$r$，令其种内斗争系数为$m$，则有

  $ dv(X(t), t) = r X(t) - m X(t)^2 $ <logistic>

  分离变量，积分后得

  $ X(t) = frac(r X(0), m X(0) + (r - m X(0)) exp(-r t)) $

  不难看出

  $ lim_(x → ∞) X(t) = r / m = K $

  代入@logistic，则有

  $
    dv(X(t), t) = r X(t) (1 - frac(X(t), K))
  $
  #colbreak()

  求解得

  $
    X(t) = (X(0) K e^(r t)) / (K + X(0)(e^(r t) - 1))
  $

  其中，$K$被称为最大环境承载量。

  其简化形式为
  $
    f = frac(K, 1 + A e^(B x))
  $

  #figure(
    image("../images/bif-logistic.png", height: 45%),
    caption: none,
  )
]

== 三位姓马的男人

#[
  #set text(size: 16pt)
  #sgrid(
    figure(
      image("../images/fig-malthus.png", width: 90%),
      caption: "Thomas Malthus (1766~1834)\n“要抑制出生率”",
    ),
    figure(
      image("../images/fig-marx.png", width: 90%),
      caption: "Karl Marx (1818~1883)\n“要提高环境承载力”\n",
    ),
    figure(
      image("../images/fig-maxim.png", width: 90%),
      caption: "Sir Hiram Maxim (1840~1916)\n“不如基数减半”",
    ),
    columns: (240pt,) * 3,
    // gutter: 2pt,
    caption: none,
  )
]

= 平衡

== 平衡点

#columns()[
  通过求导，来判断曲线的变化趋势。在微分方程的语境下，这种点被称为固定点（或平衡点）。

  令导数为0

  $
    0 = r X(t) (1 - frac(X(t), K))
  $

  解得，方程有2个平衡点

  - $X = 0$（不稳定平衡点）
  - $X = K$（稳定平衡点）

  #colbreak()
  #figure(image("../images/bif-fixed-logistic.png", width: 100%), caption: none),
  #figure(
    image("../images/bif-fixed-stability.png", width: 90%),
    caption: none,
  )
]

== 吸引子

#[
  #set text(size: 18pt)
  环境容纳量$K$作为稳定平衡点，具有'吸引子'特性——种群受扰动偏离后会自发回归，这种稳定性源于负反馈机制，是生态系统弹性的数学表现
]

#columns()[
  #set text(size: 18pt)
  - 稳定平衡点对应势能函数的极小值点，如同山谷底部，微小扰动产生恢复力使系统回归。
  - 不稳定平衡点对应势能极大值点，如同山顶，扰动导致系统远离该点，具有排斥性。
  - 生态系统中$K$的稳定性来源于密度制约：低于$K$时资源充裕促进增长，高于$K$时竞争抑制增长。
  - 这种稳定性使生态系统具有一定的"容错能力"，能够吸收小的环境波动而不至于崩溃。
  #colbreak()

  #figure(
    image("../images/attr-lorenz2.png", height: 90%),
    caption: link("https://www.geogebra.org/m/xgtcjtum")[#text("链接", 12pt)],
    supplement: none,
  )
]

== 参数扰动

#columns()[
  #set text(size: 17pt)

  当内禀增长率$r$超过临界值，稳定平衡点$K$失去稳定性，种群出现周期为2的规则振荡，这种参数微小变化导致系统定性行为改变的临界点，正是分岔现象的典型表现。

  - 稳定吸引子：$r$较小时，种群单调或阻尼振荡趋近$K$，系统表现为稳定的定点吸引子。
  - 失稳转变：$r$超过临界值后，K变为不稳定平衡点，种群在$K$附近形成稳定的2周期极限环
  - 分岔本质：这种转变是*连续的参数变化引发的不连续行为改变*，标志着分岔点的到来
  - 生态启示：高繁殖率物种（如昆虫、鱼类）更易出现种群周期波动而非稳定共存

  #colbreak()
  $
    dot(X)(t) = r X(t)(1 - X(t)/K)
    \
    ⇓
    \
    X[t+1] = r X[t](1 - X[t])
  $

  其中，$X[t]$是介于0和1之间的数，表示当前种群数量/人口数量与环境承载力$K$的比值。$r$是正整数，是根据繁殖和死亡率而得出的数。

  #figure(
    image("../images/bif-map-logistic.png", height: 40%),
    caption: none,
  )
]

= 初识分岔

== 什么是分岔？

#columns()[
  #set text(size: 17pt)

  “Bifurcation”（分岔）这一法文单词最早是由法国数学家、物理学家、力学家、哲学家庞加莱于1885年在研究液滴的旋转稳定性时提出的。

  - 连续性悖论

    参数$r$连续变化，但状态$X$的定性行为（如稳定→不稳定）发生跳跃

    - 生态学意义

    环境渐变（如温度缓慢上升、捕捞强度逐年增加）可能导致生态系统突然跳变

    - 不可逆性

    一旦跨越分岔点，即使参数恢复原值，系统也可能无法回到原状态（滞后效应）

    #colbreak()
    #figure(
      image("../images/fig-poincare.png", height: 85%),
      caption: "Henri Poincaré ( 1854~1912)",
      supplement: none,
    )
]

== 水龙头的分岔

#columns()[
  #set text(size: 16pt)

  水流速作为控制参数，在临界值处引发滴落模式的质变，直观展示了参数连续变化导致行为突变的普遍原理。

  - 低流速时水滴周期性滴落，形成稳定的极限环，时间间隔恒定
  - 流速连续增加过程中，可能出现倍周期分岔：滴落周期从T变为2T、4T...
  - 临界流速处系统进入混沌区，滴落时间看似随机，呈现确定性混沌特征
  - 该实验由Robert Shaw等人在1980年代详细研究，成为混沌理论的经典教学案例

  #colbreak()
  #figure(
    image("../images/physics-tap.png", height: 85%),
    caption: none,
  )
]

== 稳定性与'势阱'模型

#columns()[
  #set text(size: 17pt)
  #[
    #set text(size: 15pt)
    _"势函数的几何图像为稳定性提供了直观判据：稳定平衡点对应势阱极小值，参数变化使势阱逐渐变浅，在分岔点处曲率展平，系统失去恢复能力，微小的随机扰动即可导致宏观尺度的状态跃迁。"_
  ]
  \
  \

  - 势函数的极小值对应稳定平衡点，极大值对应不稳定平衡点
  - 系统在势阱底部受微小扰动后，恢复速度与势阱曲率（二阶导数）成正比
  - 参数趋近临界值时，势阱（potential well）曲率趋于零，恢复速度无限减慢（临界慢化）
  - 分岔点处势阱消失或改变拓扑结构，导致吸引子性质的根本改变

  #colbreak()
  #figure(
    image("../images/bif-potential.png", height: 75%),
    caption: none,
  )
]

== 山谷是如何变平的

#columns()[
  #set text(size: 16pt)

  #figure(
    image("../images/physics-valley.png", height: 85%),
    caption: text("势能景观随参数变化：从深谷到平坦再到分岔", 12pt),
    supplement: none,
  )

  #colbreak()
  #[
    #set text(size: 15pt)

    _"分岔并非突然的'跳跃'，而是稳定机制持续弱化直至消失的过程：势阱曲率随参数连续减小，系统弹性逐渐丧失，在临界阈值处稳定边界消失，导致不可逆的状态跃迁或振荡产生。"_
  ]
  \
  \

  - 参数变化前：强稳定性，势阱深且陡，系统对扰动具有高鲁棒性
  - 参数趋近临界：势阱变浅，恢复时间延长（临界慢化现象），系统变得敏感
  - 分岔点时刻：势阱曲率为零，线性稳定性理论失效，系统处于中性稳定
  - 参数超越临界：原平衡点失稳，系统被推向新的吸引子（可能是另一平衡点或极限环）
]

== 鱼群模拟

#block(height: 18em, columns()[
  + 参与者持数字卡片代表当前种群数量$N_(t)$，初始值设为中等密度
  + 主持人依据逻辑斯蒂差分方程$N_(t+1)=r N_(t)·(1-N_(t)/K)$计算下一代数量，取整后通知全场
  + 主持人调整$r$值，观察参与者对'控制感'的变化
])

#block(height: 18em, columns()[
  + 第一轮：r=2.0，种群迅速收敛至$K$的80%，参与者数字稳定，系统呈现强可预测性
  + 第二轮：r=3.1，系统分岔为2周期极限环，奇偶年数字交替，呈现稳定振荡
  + 第三轮：r=3.5，倍周期级联继续，系统进入4周期，数字按4年模式循环
  + 第四轮：r=3.9，系统进入混沌区，数字对初始条件敏感依赖，长期预测失效

  #figure(
    image("../images/bif-logistic-map.png", height: 70%),
    caption: link("https://www.geogebra.org/classic/rxng3yhh")[#text(
      "滑动一下",
      12pt,
    )],
    supplement: none,
  )
])

= 鞍结分岔

== Allée 效应

#columns()[
  阿利效应（Allée effect）指种群密度或大小低于临界值时，种群适合度与密度呈正相关的现象。该效应主要表现为捕食者稀释、改善局部生境、促进交配成功率、降低近亲繁殖和遗传漂变负面影响。当种群密度过低时，配偶搜寻困难、繁殖力下降及群体功能失调等因素共同制约种群增长。

  #colbreak()
  $
    X^' = r X (1 - frac(X, K))(frac(X, a) - 1)
  $

  #figure(
    image("../images/bif-fixed-allee.png", width: 100%),
    caption: none,
  )
]

== 实数平衡点

#columns()[
  #set text(size: 15pt)
  设系统的规范形可对角化，并得到

  $
    dot(x) & = λ_1 x quad dot(y) & = λ_2 y
  $

  则该系统的解为

  $
    x(t) = C_1 e^(λ_1 t) quad y(t) = C_2 e^(λ_2 t)
  $

  其中，$C_1, C_2$为常数。求解如下微分方程可得解的曲线

  $
    dv(y, x) = frac(y, dot(x)) = frac(λ_2 y, λ_1 x)
  $

  #colbreak()
  这类系统的稳定点相当于$X$和$Y$轴稳定点的笛卡尔积。当特征值 < 0，则该轴稳定，反之不稳定。由此可知，

  - 若特征值是不同的正实数，则称临界点为不稳定节点（unstable node）
  - 若特征值是不同的负实数，则称临界点为稳定节点（stable node）
  - 若特征值不同号（积\<0），则称临界点为鞍点（saddle）
]

#[
  #figure(
    image("../images/eigen-real-distinct.png", height: 30%),
    caption: text("不稳定节点、稳定节点、鞍点", 12pt),
    supplement: none,
  )
]

== 鞍结分岔

#columns()[
  #set text(size: 15pt)

  #[
    #set text(size: 15pt)
    "_鞍结分岔（saddle-node bifurcation）是生态系统崩溃的主要数学机制：稳定平衡点与不稳定平衡点随参数变化相互靠近、碰撞并消失，导致种群失去稳定支撑而不可逆地崩溃至灭绝。_"
  ]
  \
  \

  - 生态背景：阿利效应表明，种群密度低于临界值时，个体繁殖成功率反而下降（难以找到配偶）。
  - 数学机制：出生率曲线与死亡率曲线随参数平移，从两个交点变为一个切点（分岔点），最终无交点。
  - 分岔瞬间：稳定平衡点与不稳定平衡点碰撞消失，系统被推向唯一的吸引子：灭绝（$N=0$）。
  - 不可逆性：一旦越过临界捕捞强度或环境退化阈值，即使停止捕捞或恢复环境，种群也可能无法自发恢复。

  #colbreak()
  #figure(
    image("../images/bif-saddle-node.png", height: 75%),
    caption: none,
  )
]

== 数学机理

#[
  #set text(size: 18pt)

  #[
    #set text(size: 14pt)

    _"通过出生率-死亡率曲线的几何分析，清晰展示鞍结分岔的动态过程：参数变化导致曲线相对平移，从双交点共存到临界相切，最终交点消失，系统从双稳态转变为单稳态（灭绝），完成了不可逆的相变。"_
  ]
  \
  \
  === 阶段一 · $R > R_c$


  系统存在两个正平衡点——稳定的$K$（高密度）和不稳定的$a$（临界密度，阿
  利阈值）

  === 阶段二 · $R = R_c$

  两曲线在$a$点*相切*，该点为半稳定平衡点，扰动后要么趋向K要么趋向0

  === 阶段三 · $R < R_c$

  无正平衡点存在，$N=0$成为全局吸引子，种群无论初始密度如何都趋于灭绝

  === 临界阈值 · $R_c$

  *生物学意义*：环境容纳量$K$刚好等于阿利阈值$a$，种群失去恢复能力的临界点
]

== 纽芬兰鳕鱼的崩溃

#[
  #set text(size: 14pt)
  _"1992年纽芬兰大浅滩鳕鱼种群的突然崩溃是鞍结分岔的经典案例：捕捞强度持续增加导致系统跨越临界阈值，即使立即实施禁渔也未能逆转。"_
]
\
\

#columns()[
  #set text(size: 17pt)

  - 历史背景：20世纪60-80年代工业化捕捞导致捕捞死亡率超过种群自然恢复能力
  - 崩溃瞬间：1992年生物量从约20万吨陡降至不足2万吨，过度捕捞导致35,000人失业
  - 管理失败：基于线性模型的最大可持续产量（MSY）管理忽略了阿利效应与分岔风险
  - 长期后果：禁渔三十余年，种群仍未恢复到商业捕捞水平，证实系统已进入不同的稳态（灭绝吸引子）

  #colbreak()
  #figure(
    image("../images/pop-cod-stock.png", height: 60%),
    caption: text("数据来源：加拿大渔业与海洋部（DFO）历史统计", 12pt),
    supplement: none,
  )
]

= 霍普夫分岔

== 复数平衡点

#columns()[
  #set text(size: 16pt)
  若一个系统的形式为

  $
    cases(delim: "{", dot(x) = α x & + β y, dot(y) = -β x & + α y)
  $

  通过进行$x = r cos θ$和$y = r sin θ$的变换，变换为极坐标。得

  $
    cases(delim: "{", dot(r) ̇&= α r, dot(θ) &= -β)
  $

  #colbreak()
  这类系统当稳定点类型取决于$α$和$β$的值，即

  - 若$α > 0$，则临界点被称为不稳定螺点（unstable spiral）
  - 若$α < 0$，则临界点被称为稳定螺点（stable spiral）
  - 若$α = 0$，则临界点被称为中心（center）
]

#figure(
  image("../images/eigen-complex.png", height: 30%),
  caption: text("不稳定螺点、稳定螺点、中心", 12pt),
  supplement: none,
)

== 捕食者-猎物模型

#[
  #set text(size: 18pt)

  Lotka-Volterra（LV）方程，又称猎食者-猎物方程，常用于描述两个物种相互作用的生物系统的动态，其中一个作为猎食者，另一个作为猎物。该方程由 Alfred Lotka（1880\~1949）于 1910 年在其自催化化学反应的研究中首次提出，并在 1925 年进行了拓展。Vito Volterra（1860\~1940）于 1926 年发表了相同的方程，用于研究亚得里亚海的鱼群规模。
]

#columns()[
  #set text(size: 18pt)

  $
    dot(x) & = α x - β x y \
    dot(y) & = - γ x + δ x y
  $

  其中，$α, β$和$γ, δ$均为实数。通过解$dot(x) = dot(y) = 0$来定位临界点。得临界点为

  $
    O = (0, 0), R = (γ / δ, α / β)
  $

  #colbreak()
  #figure(
    image("../images/bif-lv.png", height: 45%),
    caption: none,
  )
]

== 不动点的稳定性

#[
  #set text(size: 18pt)

  线性化得

  $
    𝑱 = mat(delim: "[", α - β y, - β x; δ y, - γ + δ x)
  $
]

#columns()[
  === 第一不动点

  在第一不动点求$𝑱$值可得：

  $
    𝑱 = mat(delim: "[", α, 0; 0, - γ)
  $

  此矩阵的特征值为：

  $
    λ_1 = α, quad λ_2 = - γ
  $

  === 第二不动点

  #colbreak()
  在第二不动点求$𝑱$值可得：

  $
    𝑱 = mat(delim: "[", 0, -(β γ)/δ; (α δ)/β, 0)
  $

  此矩阵的特征值为：

  $
    λ_1 = i sqrt(α γ), quad λ_2 = - i sqrt(α γ)
  $
]

== 数学机理

#[
  #set text(size: 15pt)
  _"霍普夫分岔（Hopf bifurcation）标志着系统从稳定平衡点向稳定周期轨道的质变：参数变化使稳定焦点失稳，同时诞生围绕该点的小振幅极限环，生态学中解释了捕食者-猎物系统为何会表现出持续的周期性波动而非稳定共存。"_
]
\
\

#columns()[
  #set text(size: 16pt)

  - 数学特征：

  雅可比矩阵的特征值从负实部变为复数且实部由负变正，跨越虚轴时分岔发生

  - 几何表现：

  相平面中稳定焦点变为不稳定焦点，同时产生围绕它的孤立闭轨（极限环）
  #colbreak()

  - 振幅关系：

  极限环振幅与参数距临界值的平方根成正比，分岔可以是超临界（稳定环）或
  亚临界（危险）

  - 生态意义：

  LV 模型改进版中，霍普夫分岔解释了为何野外种群常呈现周期振荡而非理论预测的固定比例
]

== 猞猁与野兔的世纪之舞

#[
  #set text(size: 14pt)
  _"哈德逊湾公司1845-1935年的毛皮记录呈现了持续近一个世纪的稳定周期振荡，成为霍普夫分岔存在极限环的铁证，其9-10年周期与捕食者-猎物模型的理论预测高度吻合。"_
]

#columns()[
  #set text(size: 18pt)

  - 数据来源：哈德逊湾公司（Hudson's Bay Company）系统记录的双百年毛皮贸易数据，涵盖加拿大西部大部分地区

  - 周期特征：野兔与猞猁数量呈现同步周期振荡，周期约9-11年，振幅可达数量级的变化

  - 相位关系：野兔数量峰值略早于猞猁，呈现典型的捕食者-猎物相位滞后（约1/4周期）

  - 理论验证：该时间序列与Rosenzweig-MacArthur模型的霍普夫分岔预测一致，证实了生态振荡的内在机制

  #figure(
    image("../images/pop-hare-lynx.png", height: 60%),
    caption: none,
  )
]


= 音叉分岔

== 对称破缺

#[
  #set text(size: 14pt)
  _"音叉分岔（Pitchfork bifurcation）描述了系统从单一对称稳定态向双重破缺稳定态的转变：参数变化使原平衡点失稳，同时诞生两个新的稳定平衡点。"_
]

#columns()[
  #set text(size: 15pt)

  - 物理原型：欧拉压杆失稳

  当压力超过欧拉临界载荷，直杆从垂直平衡分岔为左弯或右弯两个稳定构型。

  - 生态实例：昆虫种群策略分化

  某些昆虫种群（如蝗虫、蝴蝶）在环境压力下出现遗传多态性，分化为迁徙型和居留型两种稳定策略。
  #colbreak()

  - 对称破缺

  分岔前系统具有对称性（如左右对称），分岔后必须选择打破对称的解（向左或向右）。

  - 策略共存与路径依赖

  两个分支都是局部稳定的，种群可能占据任一分支，取决于历史路径和初始扰动方向。
]

#figure(
  image("../images/physics-euler-pole.png", height: 30%),
  caption: none,
)

== 生态启示

#[
  #set text(size: 14pt)
  _"闭眼单脚站立的身体平衡实验直观演示了音叉分岔：支撑基底减小导致垂直平衡失稳，身体必须选择左侧或右侧支
  撑，无法维持中间状态，且选择过程具有突发性和路径依赖性，完美模拟了对称破缺的数学本质。"_
]

#columns()[
  #set text(size: 16pt)
  - 策略替代

  环境压力可能导致种群从单一均匀策略突然转变为多态共存策略，或反之

  - 遗传后果

  行为策略的分岔可能伴随*生殖隔离*，加速物种形成或导致局部适应种群的灭绝风险

  - 管理挑战

  由于转变是潜移的（catastrophic shift），传统监测指标可能在分岔前显示正常

  - 保护建议

  维持景观连通性和环境异质性，防止系统被迫进入不希望的稳定分支（如灭绝）

  #colbreak()
  #figure(
    image("../images/bif-pitchfork.png", height: 70%),
    caption: none,
  )
]

= 分岔与突变

== 从数学模型到自然警示

#[
  混沌不只是数学游戏，它在真实生态中存在。
]

#columns()[
  #set text(size: 15pt)
  🧪 实验室验证

  甲虫实验：_Tribolium_ 在受控实验室条件下，高生长率参数区呈现混沌动态，与逻辑斯蒂模型预测一致。

  📊 流行病学数据

  麻疹数据：1928-1963年纽约、巴尔的摩等大城市麻疹病例呈现低维混沌特征，相空间重构显示奇异吸引子。

  📈 分析方法

  区分混沌与噪声：通过Lyapunov指数和关联维数分析，可识别确定性混沌（正Lyapunov指数）与随机噪声。

  ⌚ 应用局限

  预测局限：混沌系统长期不可预测（蝴蝶效应），但短期预测仍可能，对疾病控制有实际意义。

  #colbreak()
  #figure(
    image("../images/bio-beatle.png", height: 70%),
    caption: text(
      "Tribolium beetles as a model system in evolution and ecology",
      12pt,
    ),
    supplement: none,
  )
]

== 生态哲学启示

#[
  #set text(size: 18pt)
  分岔理论颠覆了传统生态管理的线性思维：确定性非线性系统内在地产生不可预测性，分岔点处的路径依赖赋予历史以决定性作用，而弹性管理优先于响应式管理，因为临界转换往往具有滞后性和不可逆性。
]

#columns()[
  #set text(size: 17pt)

  === 确定性与随机性

  低维确定性模型可产生与随机噪声统计不可区分的复杂动态，挑战了简单归因思维

  === 敏感性与历史

  分岔点处的微小扰动（如随机波动）决定系统进入哪个分支，历史偶然性塑造长期格局

  #colbreak()
  === 弹性与阈值

  生态系统健康应定义为距分岔点的距离（弹性）而非当前状态，管理目标是维持安全边际

  === 预防与干预

  临界转换的不可逆性意味着"等待更多证据"策略可能错失干预窗口，需采取预防
  性原则
]

== 拓展阅读

#columns(4, gutter: 1em)[
  #set text(size: 14pt)
  - 《混沌：开创新科学》
    - James Gleick
    - 豆瓣评分：8.4

  #figure(
    image("../post/book-complex-chaos.png", height: 45%),
    caption: none,
  )

  #colbreak()
  - 《规模》
    - Geoffrey West
    - 豆瓣评分：7.9

  #figure(
    image("../post/book-complex-scale.png", height: 45%),
    caption: none,
  )

  #colbreak()
  - 《同步》
    - Steven Strogatz
    - 豆瓣评分：7.6

  #figure(
    image("../post/book-complex-sync.png", height: 45%),
    caption: none,
  )

  #colbreak()
  - 《复杂》
    - Melanie Mitchell
    - 豆瓣评分：8.8

  #figure(
    image("../post/book-complex-complexity.png", height: 45%),
    caption: none,
  )
]
