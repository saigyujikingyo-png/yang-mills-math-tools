# 第 181 轮　两种环区的交换交比与管内补场

2026-12-17。接 [XL1–4、77–100](math_tools/handoffs/2026-12-15/physical-slab180/README.md)。四维原基本表示 \(SU(2)\) 普通 S1 无界支，沿同一指定相、原历史、原尾和有界 \(c\)。按 [第 168 轮的输入](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md) 保持原 Gauss 全迹和参考外盒、相容细化、扩盒、最后增物理层的先后，共用
\[
 X=K(1)^2/K(2)\longrightarrow\infty,\quad
 X(K(1)K(3)/K(2)^2-1)=O(1),\quad
 M=X+O(1),\qquad La_{\rm lat}=16u,\quad8\mid L .
\]
\(K\) 的空间是 \(u(4,8,32)\)，工作圆的四周长同为 \(16u\)。没有用一处真空替换另一处。只给必要条件及足以否证这一支的实验。

## 主结论

沿 \(x\) 将两张原片分半。对各半用一对固定物理距离的闭壳围住。第一种按原场独立抽两对内外壳。第二种先按真实边缘给第一半落在第二环区的两段原片资料，再取两份条件独立场。读两种实验各自交换外壳的正向交比 \(D_i\)，均为四个环区配分函数的比。记
\[
 T_i(k)=\Pr_i(D_i>k),\qquad \Theta_i(k)=E_i(1-k/D_i)_+ .
\]
[CR44–52](math_tools/handoffs/2026-12-15/physical-cross181/LIST.md) 给
\[
 \begin{array}{ll}
 k_i=o(X^2):&\Theta_1(k_1)+\Theta_2(k_2)\ge1-o(1),\\
 k_i=o(X^3):&\sqrt{\Theta_1(k_1)}+\sqrt{\Theta_2(k_2)}\ge1-o(1).
 \end{array}
\]
两式也都适用于 \(T_i\)。次行允许 \(k_1=o(X^{4-2\alpha}), k_2=o(X^{2+2\alpha})\)，每个固定 \(0<\alpha<1\)。重复报告只用于第一种的证明，未改两项实测条件。特别取 \(k_i=X^2/\log X\)，若任意两路合法交换起点分别有质量 \(s_i\)，且既受原律支配、也受 \(k_i\) 倍交换律支配，那么 \(s_1+s_2\le1+o(1)\)。若在所需全部子列上实证相反的严格余量，即排除此支。只看某次换位的低成功率没有反向含义。

若希望直接查原作用而省去四个配分，用 [TU45–48](math_tools/handoffs/2026-12-15/physical-tube181/README.md) 的逐层交换。每一层的规对齐按该文预先固定，记录跨层面作用总增量 \(d_j\)。每条环区按自己的真双副本算
\[
 v_i=\prod_j\tanh(d_j/2),\qquad
 \Theta_i(k_i)\le\Pr_i\{v_i>(k_i-1)/(k_i+1)\}.
\]
任一满足该规则的对齐都须通过上述必要条件。其右端可能非常接近一。未证明原大环区中有足够多的低代价换层。

## 证明与独立结果

* [CR1–11](math_tools/handoffs/2026-12-15/physical-cross181/ROOT.md) 给出完整有限格几何、同根乘积界与成功路径的支配条件。以远号在原资料上的后验 \(R\) 同时结算两侧。
* [CR12–18](math_tools/handoffs/2026-12-15/physical-cross181/TAILS.md)、[CR19–25](math_tools/handoffs/2026-12-15/physical-cross181/ERROR.md) 比较同条件与独立取两根的和事件，差不超过 \(1/3\)，并保留交换后猜错次数。
* [CR26–34](math_tools/handoffs/2026-12-15/physical-cross181/POWER.md) 用行列分别归一的收缩估计四角。错率只需在真实原圆上平均。[CR35–43](math_tools/handoffs/2026-12-15/physical-cross181/MOMENT.md) 将两次交叉错号放进同一个指数，得两项截断对数按权 \(2,1\) 相加至少 \(4\log M-O(1)\)。
* [CR44–52](math_tools/handoffs/2026-12-15/physical-cross181/LIST.md) 只用第一个内盒内固定有限次的平移。真实配对中极少遇到的名单，换入另一根的外侧号后可高概率识别。固定报告数过完物理层限才令报告数增大。
* [诺特 NZ](math_tools/handoffs/2026-12-15/physical-centre181/README.md) 用中性短圈与接触处的相对符号比较两张壳。只给一片资料也能用跨轴行条件律的近邻质量分配下端。此处主结果用完整原边，不把 CR44 的幂直接搬给删位后交比。
* [EX TU](math_tools/handoffs/2026-12-15/physical-tube181/README.md) 给任意端盖的原窄管收缩，得到两段时间侧墙足以读回原号，真实无条件墙对的交比依概率超过任意 \(o(X^4)\) 门槛。每时刻墙占空间边的比例可趋零，墙数仍增长，未满足 [LV1](math_tools/handoffs/2026-12-15/physical-level179/VECTOR.md) 的条件。
* [狄拉克 DZ](math_tools/handoffs/2026-12-15/physical-thermal181/README.md) 以首谐波和保留原样本的局部作用误差替换双热圆输入。给一对无条件壳的有界检验。只靠四轴热谱的对照允许两项分离。

## 边界与复算

两张壳、有限字母和条件收缩部分可以在很多群上成立，故只靠这些条件不足以区分紧致 \(U(1)\)、三色 Maxwell 与 \(SU(2)\)。方盒 \(x=Y\) 的纵模 \(YE=2\pi\)，固定 \(Y\) 再令 \(x\to\infty\) 时为零。没有在两个次序间交换。含物质的 Banks–Zaks 与热边界超对称共形对照不自动给原 Wilson 条件核，若只用正性和同样的字母假设，抽象推导也不会排除它们。热宽 \(Z_c\) 的三维 Ising 临界可能有强的壳相关，未由固定临界形状推出或排除整条原历史。窄管收缩限于给定尺度，辅助扩散慢窗也没有用作物理质量。尚缺固定物理厚壳的 Wilson 反向上端、零标记堆积排除与单尺度 32 的实证。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-cross181/check.py --lean
~~~

[check.py](math_tools/handoffs/2026-12-15/physical-cross181/check.py) 以 384 张正联合表、1,536 组门槛检查根式与指数矩，80,000 次整数比较及 70 组有理例子检查三分之一界，240 张受扰动的表再查 720 组名单门槛。[Audit.lean](math_tools/handoffs/2026-12-15/physical-cross181/Audit.lean) 仅核 30 条标量引理。四份入口合计 233 条 Lean 4.32 声明。条件律分解、热传递、Haar 换元及限序均须独立审阅。无新增生产链。
