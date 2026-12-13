# 第 92 轮　普通热迹的幂次门槛与两只原圆的返回统计

**本轮得到一个条件正隙定理和若干在原格上可读的充分检验。四维 Wilson 族的低温上端仍待证明。**
选择原构造同一次极限提取，保留普通 Gauss 空间、中心、全部重数及支持中的每一相。
取正物理时间 \(s\)、空间边长 \(T\)，写
\[
      m=T/s,\quad K=K(s,T)=\operatorname{Tr}\mathsf T_s/\|\mathsf T_s\|,
        \qquad \Lambda=K^{-1}.
\]
这里的 \(\mathsf T_s\) 是长度 \(s\) 的正转移。先在有限盒作热迹比较，
再按原限序传到实形状表与相。本文不以底层自由场近似或抽样拟合替代该传递。

## 1　同一张表的一次普通全迹

在 [ROOF](math_tools/handoffs/2026-12-13/physical-spectral92/ROOF.md) 明列的相容实形状、整数缝及逐相传递前提下，
对每个固定的
\[
                  \rho<\rho_*=\frac{3\pi}{\mathrm B(1/2,1/4)}
                             =1.797210352103\ldots
\]
若**一个充分大且有限的** \(m\) 满足 \(K\le m^\rho\)，
则各指定支撑相共用一个正下界 \(\inf_\xi\Delta_\xi>0\)。
同圆纯度 \(\operatorname{Tr}[(\mathsf T_s/\operatorname{Tr}\mathsf T_s)^2]\ge m^{-\rho}\)
也足够，因为它至多为 \(\Lambda\)。这里没有给出充分大的起点。
需要显式起点时可沿用第 89 轮 [LINEAR](math_tools/handoffs/2026-12-13/physical-seed89/LINEAR.md) 的 \(m\ge2^{22}K\)。
固定 \(s\) 后不要求条件沿无限多体积保持。

* [TRIANGLE](math_tools/handoffs/2026-12-13/physical-spectral92/TRIANGLE.md) 把同一根空间边的缝差在热时间上平均，
  旋转热时间，最后用拉普拉斯反演。当两次反演需要在零附近删去缝谱，
  用的是同一枚素数和中心处 \(O(Bm^{-\theta})\) 的实际上端。
  [独立验算](math_tools/handoffs/2026-12-13/physical-audit92/TRIANGLE_AUDIT.md) 和
  [第二次审计](math_tools/handoffs/2026-12-13/physical-roofaudit92/README.md) 分开处理解析估计与首次接触。
  [LIMIT](math_tools/handoffs/2026-12-13/physical-spectral92/LIMIT.md) 只证明当前外部轮廓预算的极限。
  [复极点](math_tools/handoffs/2026-12-13/physical-audit92/POLES.md) 给出了角度内的另一项限制，
  还不足以估计全体极点按重数相加的结果。
* [两枚素数](math_tools/handoffs/2026-12-13/physical-prime92/README.md) 的三次下端独立成立。
  在 \(K\le m^B\)、\(B\) 固定时，若有非零整数动量且其最小能量 \(E_0\) 满足
  \(sE_0\le A\log m\)，记 \(M_s\) 为非零动量的热权和，含所有重数。
  [独立改进](math_tools/handoffs/2026-12-13/physical-audit92/NESTED.md) 给
  \(K e^{sE_0}\ge M_s e^{sE_0}\gg_{A,B}m^3/(\log m)^{12}\)。
  特别是 \(K\le m^{\rho_0}\)、\(\rho_0<3\) 时，任何固定 \(c<3-\rho_0\)
  的低窗 \(sE\le c\log m\) 中只有**精确零动量**。
  该窗内仍可能有很多状态。由 ROOF 第 7 节，若无共同正隙，
  这种窗口在上述大盒至少要有常数倍 \(m^\rho\) 个编号，对每个 \(\rho<\rho_*\) 成立。

## 2　怎样从两只原圆给出 \(K\) 的上端

[RETURN (52)–(57)](math_tools/handoffs/2026-12-13/physical-balance92/RETURN.md) 给出一种从普通原场直接开始的读法。
在相同 \(s,T\) 抽两只独立的平衡圆，各固定一张起点片。
给保持与交换末端配对各一票，联合条件律中两票的概率比为 \(Q(x,y)^2\)，
其中 \(Q\) 是对角归一的长度 \(s\) 转移核。给定两起点，原样本恰为保持票的条件平衡律。

从保持票出发，用保持联合条件律的任意固定更新。只数更新后的标签，
有一种达到 \(n\) 次就停。读 \(Y_n=\sqrt{\text{交换票次数}/n}\)。
每对至多用 \(2n-1\) 步。对任意冻结的非负平方可积函数 \(v\)，令 \(z,z'\) 为两份原圆，有
\[
          \boxed{\displaystyle
          \Lambda\ \ge\
             \frac{\mathbb E[v(z)Y_n v(z')]}{\mathbb E v(z)^2}.}
\]
分母须非零。给定起点后，返回占用直接给 \(\mathbb E Y_n^2\le Q(x,y)^2\)。
上式不需内步混合，外面的两只平衡原圆仍然必需。固定有限格，若内核遍历，
先增加 \(n\)，再优化 \(v\)，可达到等号。没有统一步数结论。

* [DURATION](math_tools/handoffs/2026-12-13/physical-balance92/DURATION.md) 保留相邻返回间依赖，给出未截断负票数的精确方差。
  [RINGS](math_tools/handoffs/2026-12-13/physical-balance92/RINGS.md) 把多条闭路共用到小矩阵上，以独立矩阵元的算法随机性控制误差。
  [SEAMS](math_tools/handoffs/2026-12-13/physical-balance92/SEAMS.md) 证明积分掉更厚的末段能单调改善指定静态检验。
* 在一空间顶点、有限群 \(Q_8\) 的 176 个规范轨道上，保留真实 Wilson 磁面及电权。
  \(b=12\) 的例子里，取 \(n\to\infty\)，只积分最后一步、半条臂、整条臂时，
  认证的首根分别约 \(0.0889,0.8495,0.9327\)。完整参数见 [SEAMS](math_tools/handoffs/2026-12-13/physical-balance92/SEAMS.md)。
  把两张中点片的编号也积掉，[SECH](math_tools/handoffs/2026-12-13/physical-probeaudit92/SECH.md) 在同档用确切半核得到
  \(0.9291923\) 以上。四档都保留了真首根的 \(99.6\%\) 以上。
  该计算检验了下端方向及积分厚度的作用，未使用四维连续群生产样本。
* [RESET](math_tools/handoffs/2026-12-13/physical-balance92/RESET.md) 给出可并行的重开版本和只涉及配对标签的误差式。
  它另需更新作为算子半正定。两种编号与原内部边可一起更新，无需计算半核。
  [CLIP](math_tools/handoffs/2026-12-13/physical-probeaudit92/CLIP.md) 证明若中点等内部变量按真律平均后的起点核
  保留 \(c\Lambda\)，则复用整条路径时每组 \(O(kK/c^4)\) 个原圆
  足以给闭路读数一个固定的成功概率。该假设不能只由整路径范数推出。
  [REVERSAL](math_tools/handoffs/2026-12-13/physical-probeaudit92/REVERSAL.md) 还给出可逆首返的双向鞅证明。

## 3　如果只保留压缩后的报告

[基本 SU(2) 的局部曲率](math_tools/handoffs/2026-12-13/physical-nonabelian92/FRAME.md) 从锚片的短闭路迹恢复模中心的规范标架。
[独立审计第 2 节](math_tools/handoffs/2026-12-13/physical-localaudit92/README.md) 把每顶点的实迹减至 25 个，
每个长度至多十二。按该页的真条件量化规则，每迹约 \(10\log_2(1/a)\) 位。
固定物理盒中，除了每体积消失的误差，还须至多三个全局中心位。
[一般紧连通单群](math_tools/handoffs/2026-12-13/physical-nonabelian92/LOCAL.md) 用局部同时共轭轨道并保留有限中心。
这只说明哪些信息可以舍弃。被保留部分到真实远片的预测费仍须上控。

给两端报告联合密度 \(p(C,D)\)，记 \(\sigma=\|\sqrt p\|_{\rm op}\)，根为逐点根。
若另有同一真条件律的平均 KL 余量上端 \(c\)，可从 \(\sigma\) 或全表得到 \(\Lambda\) 的下端。
厚带的 \(c\) 和原锚片误差要按 [BLOCKS](math_tools/handoffs/2026-12-13/physical-balance92/BLOCKS.md) 的方向分别使用。

* [BATCH](math_tools/handoffs/2026-12-13/physical-balance92/BATCH.md) 不枚举全部输出。每批抽 \(n\) 个潜在真根，
  抽一列，再合并多批。所得平均秩一算子的首值单调逼近 \(\sigma^2\)。
  有限样本最大特征值偏高，需按文中界支付。没有统一的内批大小保证。
  [ANGLE](math_tools/handoffs/2026-12-13/physical-balance92/ANGLE.md) 精确解出只保留 \(\sigma\) 下端和 \(c\) 上端的三矩问题。
* [POSITIVE](math_tools/handoffs/2026-12-13/physical-balance92/POSITIVE.md)、[OPPOSITE](math_tools/handoffs/2026-12-13/physical-balance92/OPPOSITE.md) 和 [MATRIX](math_tools/handoffs/2026-12-13/physical-balance92/MATRIX.md)
  保留两端条件变量，通过半正定矩阵约束增强下端。[COIN](math_tools/handoffs/2026-12-13/physical-balance92/COIN.md) 给有限批下端。
  [ROTOR](math_tools/handoffs/2026-12-13/physical-balance92/ROTOR.md) 列出有限群算例。[搜索器](math_tools/handoffs/2026-12-13/physical-balance92/matrix_search.py) 只产生候选，
  [独立核验](math_tools/handoffs/2026-12-13/physical-balance92/matrix_check.py) 读有理系数，验证全部主元和余量。

## 4　可施加线性转移的情形

若能对完整的转移因子施加独立高斯输入，[PROBE](math_tools/handoffs/2026-12-13/physical-balance92/PROBE.md) 和 [GRAM](math_tools/handoffs/2026-12-13/physical-balance92/GRAM.md) 提供不需归一常数的读法。
令 \(X,Y\) 为两次输出平方，\(D=(X-Y)/(X+Y)\)。
[EVEN](math_tools/handoffs/2026-12-13/physical-balance92/EVEN.md) 与 [VARIANCE](math_tools/handoffs/2026-12-13/physical-balance92/VARIANCE.md) 证明复高斯时
\(K\le(1-\mathbb E D^2)/(2\mathbb E D^2)\)、
\(\operatorname{Var}(D^2)\le5(\mathbb E D^2)^2\)。实高斯相应为 \(1/\mathbb E D^2-1\) 和常数 8。
[PHASES](math_tools/handoffs/2026-12-13/physical-balance92/PHASES.md) 用单位根的有符号组合逐个检验高次热矩。
独立逼近波函数后的平方一般有偏，此处要求能控制真正的线性作用与误差。

## 5　复算

从项目根运行以下命令。主目录的九套结果与 [冻结表](math_tools/handoffs/2026-12-13/physical-balance92/results.json) 逐项相等后再做交叉检验。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/physical-balance92/check.py --jobs 4
~~~

子目录的独立入口、软件要求和本轮材料的边界见 [来源与核验](math_tools/handoffs/2026-12-13/physical-balance92/SOURCES.md)。
复算覆盖整数、有理误差证书和有限例子。连续谱、解析延拓、逐相传递及一般群的推导仍需纸面审阅。
