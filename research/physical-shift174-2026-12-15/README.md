# 第 174 轮　首次失配、作用行程和双份慢谱

2026-12-17。沿用 [原框架 (29)、(54)–(60)](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)。四维各向同性基本表示 \(SU(2)\) Wilson，正边概率 Haar，单位三球，实部为基本半迹，正向面各一次。工作圆 \(L^4,\ 8\mid L,\ V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)。

对[普通 S1 无界支](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md)，\(u=2^j u_0,\ X=K_j(1)^2/K_j(2)\to\infty\)，\(X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1)\)，原空间 \(u(4,8,32)\)，工作圆 \(La_{\rm lat}=16u\)。固定有限前缀、布局与精度，先取充分晚的外盒，随后取该盒充分细的相容格。沿[同一提取](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)再扩盒和增长物理层，保留指定支撑相、共同体积减法及完整 Gauss 迹。[原号](math_tools/handoffs/2026-12-15/physical-clock160/README.md) \(h=e_A\) 用间距 \(L/4\) 的两片。用 \(H_0=\beta^{-1}d_\rho^*d\) 的平稳辅助扩散，取 \(m_A\) 为首末号失配达到 \(1/4\) 的第一个整数时刻。

## 1　同一方盒上，早换号的必要事件和晚时上界

[EX 爱因斯坦 EC66–70](math_tools/handoffs/2026-12-15/physical-echo174/SHORT.md) 固定一圈 64 个短胞，每个胞读两片。中心四胞一致时，记录左右三十胞各自是否全同号的两位，中心不一致时两位归零。按中心读数的真实概率平均条件互信息得 \({\cal I}_{64}\)。它由中心、单臂加中心及整圈的同号频率决定。沿 [EC1–5](math_tools/handoffs/2026-12-15/physical-echo174/SETUP.md) 及 [诺特 NR1–96](math_tools/handoffs/2026-12-15/physical-normal174/README.md) 的原壁条件，合并有
\[
 \frac{c XL^2\log X}
      {\sqrt{{\cal I}_{64}}+
        X{\cal I}_{64}/\log(2+X^2{\cal I}_{64})+1/X}
  \ \le\ m_A\ \le\
    \exp\!\big(C L^3\beta^{-509/1000}
            e^{C B^{2/3}(1+\log B)}\big),\qquad B=1+\log\beta .
\]
两侧可各自独立使用。左边只要 \({\cal I}_{64}=O(1/X)\)，即比 [EX96](math_tools/handoffs/2026-12-15/physical-press169/TRIPLE.md) 多一整幂 \(\log X\)。若 \(m_A=O(XL^2\log X)\)，同一方盒上的 \({\cal I}_{64}\) 必为 \((\log X)/X\) 阶。另有[物理零动量方向的必要谱条件与正表反查](math_tools/handoffs/2026-12-15/physical-echo174/README.md)。

右边的关键是用真实非正交面矩阵的对偶处理低频校正，并对正向和反向分别控制 Haar 雅可比以及固定壁通量。依赖 [NV7–14](math_tools/handoffs/2026-12-15/physical-stable172/TILT.md)、[NV21–23](math_tools/handoffs/2026-12-15/physical-stable172/BOARD.md)、[DA8](math_tools/handoffs/2026-12-15/physical-audit149/README.md)、[RT60–67](math_tools/handoffs/2026-12-15/physical-return171/SWAP.md) 和 [RT83–95](math_tools/handoffs/2026-12-15/physical-return171/SMOOTH.md) 等原稿输入。原 [OR2](math_tools/handoffs/2026-12-15/physical-orbit173/ANCHOR.md) 单独不足。

对固定双份 \(T_2=K_{\diamond,C}\)，或任意偶数 \(n\) 份每步均匀重配的 [RT1](math_tools/handoffs/2026-12-15/physical-return171/MATCH.md) 核 \(T_n\)，每对依同名原边各自保和，固定整色或每对独立抽色。对任意有界反对称有限列 \(v\)（换前两份变号），只用上端所列格点条件，当 \(m\) 大于上述指数时有
\[
 \langle v,T_n^m v\rangle\le
 C\big(\exp(-cV/\beta^{40})+m^{-\zeta}\big)\|v\|_\infty^2,\qquad \zeta>0.
\]
[稀壳障碍 D1](math_tools/handoffs/2026-12-15/physical-dirac168/README.md) 仍在，不能丢掉上确界范数和例外。也不能令这里的 \(m\) 直接等于 \(m_A\)。

## 2　恰在首次失配时，副本数怎样收费

\(\Gamma_m^{(n)}\) 按 [SH6](math_tools/handoffs/2026-12-15/physical-shell169/DUAL.md) 读整表的反对称留存，包含换号扣项。[SF1–15](math_tools/handoffs/2026-12-15/physical-shift174/FAMILY.md) 给 \(N=n-1\) 名伙伴使用一次总作用校准。所有局部动作仍逐对。两项真实费用都降为原来的 \(1/N\)，一项是空间流的平方，一项是指数中的储存量平方。时间保持 \(m_A\)。

* [SF16–26](math_tools/handoffs/2026-12-15/physical-shift174/CROSSING.md) 对总作用 \(Y=\beta S\) 用单份流线的实际最大行程。只须在每个可能横过的区间里找到低密度子段。多个峰相隔很远时，不必为整个间距付费。SF25 还给出失效时必须看到的原总作用行程。
* [SF27–31](math_tools/handoffs/2026-12-15/physical-shift174/CROSSING.md) 固定格数，控裸参数整段上的例外长度，或在真正裸点测两个倾斜矩。前者不保证同史指定裸点避开例外。
* [SF32–45](math_tools/handoffs/2026-12-15/physical-shift174/BLOCKS.md) 把低频格胞作用与高频空间流同时放入 SF4。对 \(F(\beta)=V^{-1}\log Z_L(\beta)\)，若原裸点相对小倾斜 \(t\) 的切线余项至多 \(C(t^2+\lambda |t|)\)，则
\[
 N\ge C\big(L^{4/3}d_*^{\,2/3}+V\lambda^2+\log(2+m_A)\big)
 \quad\Longrightarrow\quad 1-\Gamma_{m_A}^{(N+1)}\ge c>0,\qquad
 d_*=\beta^{-3/2}.
\]
附加联合尾时 \(d_*\) 可按 SF44 进一步降低。[DA1](math_tools/handoffs/2026-12-15/physical-audit149/README.md) 给所有指定裸点的 \(\lambda=C(1+\log\beta)^C/\beta^2\)，此档的第二项仍可最大。SF27 非例外点可用 \(\lambda=0\)。这些是充分副本数，不是必要下界。

## 3　固定两份，可去掉哪些高谱读数

[狄拉克 JC1–130](math_tools/handoffs/2026-12-15/physical-current174/README.md) 在测量份的真实流线上以 \(P(H_0)Y\) 代替零格动量的总作用。允许固定热乘子和满足 JC28 的指定多项式。所付差额由原双份内的守恒方向吸收。非零格动量可以按有限时刻的实际面作用差计算。在同一信号权下，只须其中一张 [JC68 有限表](math_tools/handoffs/2026-12-15/physical-current174/VALUES.md) 保有正概率有界集即可给 \(1-\Gamma_{m_A}^{(2)}\) 正下端。

[JC117–130](math_tools/handoffs/2026-12-15/physical-current174/BANDS.md) 另外对单份随机辅助扩散证固定谱带的联合高斯逼近，可同看中段、真号、固定低谱槽和首末失配。这里是随机路径端点。JC68 读确定性预解式流线，控制整个时间区间。前者不能直接替代后者。

## 4　反查和复算

* 三色 Maxwell 能呈现高谱平方和的消去。紧致 \(U(1)\) 没有本轮用到的非交换曲率校正。上述高谱诊断不排除这两种无隙对照。方盒 \(x=Y\) 的自由纵模 \(2\pi Y/x=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 则为零。
* 等边两味伴随 Banks–Zaks 和热边界超对称物质的得分与 (29) 的条件守恒量不同。原纯作用的换元没有给出共形模型的物理隙。辅助时间率、紫外双模和 \(O(1/\beta)\) 裸格项均不足以作这样的判据。
* 四轴同比增长的历史排除了将固定 \(Z_c=1/T_c\) 的解禁闭临界布局当作该序列。没有给三维 Ising 临界处的统一估计。
* 本轮缩小[分支 B](math_tools/handoffs/2026-12-15/physical-quarter169/SLOW.md) 中首次失配时间和双份迟滞可能共存的范围。尚未排除全零动量近零堆积，未得物理单尺度 \(Ye_*\ge32\)、低温 \(X_n J_n=O(1),\ b_n\to0\) 或物理正隙。

四个目录分别执行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[本目录](math_tools/handoffs/2026-12-15/physical-shift174/check.py) 含 192 组共同校准、9,135 组直方图、108 组四维频带、451,584 次原 \(SU(2)\) 面作用和速度检查、336 个二维有限群棋盘例及 7,020 组幂次。有限表未抽生产样本。[Lean](math_tools/handoffs/2026-12-15/physical-shift174/Audit.lean) 只证有限标量，四目录共 122 条。正文的解析估计、上游假设和原历史传递未整体形式化。
