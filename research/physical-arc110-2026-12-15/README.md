# 第 110 轮　同一 Wilson 圆的片分类、连通网与有限空间光锥

本轮给出三项可分别反查的必要条件。热秩发散时，原圆上必须能从一张空间片读出约 \(X\) 个几乎等概率的类别。在另外一个半移变号的方向，即使只读一张片，原热浴在一段固定比例的扩散时间以后也须留下 \(c/X\) 级自相关。在立方首指数消失的剩余谱上，每根正能量都满足系数一的三维欧氏锥下端。本轮还给出稀疏的低费用检测方法和基本 \(SU(2)\) 的两个局部条件谱估计。**实际低温输入和共同正质量间隙仍未证明。**

所有物理归约均保留[同一原相接口](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)的群、忠实表示、时钟、全 Gauss 谱及中心重数、统一四体积减法和指定支撑相。所有固定有限物理形状、缝和精度均先按同一原历史在原外盒上加细，再按该提取扩外盒。依赖上游纸面命题的推论均以该命题为条件。本轮没有独立重建上游存在性或形式化全部解析桥。若取得严格有限初值，原相接口给同一历史全部指定支撑相一个共同正下端 \(16h/T_0\)。

## 1　一个分类可同时供多张片使用

用 \(u_j=2^j u_0\)。空间 \(u_j^3\)，**普通时间 \(u_j/2\)**。以这个时间为单位，令 \(K(t)\) 为同空间首根归零的热迹，记
\[
        X=K(1)^2/K(2),\qquad Q=X[K(1)K(3)/K(2)^2-1].
\]
在原格 \(l=8d\)，这两量也可由两对径空间片的联合密度的逐点平方根核 \(A\) 读出，\(X=1/\operatorname{Tr}A^4,\ Q=X^3\operatorname{Tr}A^6-X\)。沿用 [B8](math_tools/handoffs/2026-12-14/physical-bath109/ODD.md) 的输入，特别要求 \(\sup_j Q_j<\infty\)。记 \(b_j=u_j^4P(\infty,u_j,u_j,u_j)\)，在这些条件下有界。

* 在任一 \(X_j\to\infty\) 子列上，[片分类 (C1)–(C7)](math_tools/handoffs/2026-12-15/physical-arc110/CLASSES.md) 与[平方估计 (T1)–(T5)](math_tools/handoffs/2026-12-15/physical-arc110/SQUARE.md) 给出 \(r=(1+O(z))X\) 个不交的规范不变片事件，其中
\[
                    z=O\big(b_j(\log X_j)^{-4/3}+X_j^{-1/2}\big).
\]
  每类概率在 \(1/(4X)\) 到 \(2/X\) 之间，与 \(1/X\) 的总绝对差为 \(O(z)\)，任意两时刻不在同一个保留类的概率也为 \(O(z)\)。事件可同时对任意预定有限有理平移群不变。若相邻片距至少为全周的 \(B(\log X)^{-1/3}\)，\(B\) 固定充分大，则多片联合律在总变差下趋近于先均匀抽一类、再按该类真实片边缘独立抽各片的律。可取满这样的整圈。去掉 \(o(X)\) 个例外类别后，余下指标张成的整个线性空间在 \(o(m^{-2})\) 热浴谱窗下近于等距，\(m\) 见下段。
* 证明用预测向量之间的实际距离构造互不相交的类。以向量的张量平方支付高能尾。一个[顶点与边的可解半群](math_tools/handoffs/2026-12-15/physical-arc110/SQUARE.md)让同类失败概率至少为 \((1+o(1))/(4(\log X)^{4/3})\)。这检查了单空间估计的极限，该例没有四维换轴。
* 在同一有界费用下，若无严格初值，[原热浴 (B1)](math_tools/handoffs/2026-12-14/physical-bath109/CHAIN.md) 的任一相碰速率和有界的表，短窗宽度 \(w\)，\(m=\lfloor l/(8w)\rfloor\to\infty\)，有 [单片公式 (S6)](math_tools/handoffs/2026-12-15/physical-arc110/SIGNS.md)
\[
 \liminf_{j\to\infty} X_j\,\underline{\lim}_{\rm orig}
   \sup_{\substack{|f|\le1,\ gf=-f\\ \text{实 Gauss 单片}}}
      \langle f(X_0),e^{-\alpha m^2 H} f(X_0)\rangle >0
\]
  对一段与层无关的 \(0<\alpha\le\alpha_0\) 成立。\(g\) 是任一预定空间轴半移。这里不要求 \(X\) 发散。沿用分析侧提出的外弧两组交错分点，只在原测度上作试函数，配合两端预测的绝对一阶矩和支撑集上热流的漏失估计。若直接测硬窗，新增宏观臂重抽后的结论与原 \(H\) 的预解式分别列在该页末段，符号不可混用。该方向与保持 \(g\) 不变的类别空间严格正交。

## 2　固定物理盒的基本 SU(2) 原格

采用单位球归一、普通各向同性 \(\beta=(11/(3\pi^2)+o(1))\log(1/a)\)、各周期偶数、单边热浴率一。谱隙指固定补场、所列活动原边在条件律下的更新。

1. [共面双边 (P1)–(P3)](math_tools/handoffs/2026-12-15/physical-pair110/README.md) 独核分析侧给出的 \(1/16\) 参数。改用两根合力模的乘积和对角加权，固定有限面集上坏场总面价 \(>10.775\)。充分细时所有共面边对同时有条件隙至少 \(1/7\)，例外概率至多 \(a^{10.775\cdot11/(3\pi^2)-4+o(1)}\)。[证书](math_tools/handoffs/2026-12-15/physical-pair110/PRICE.md)保留不同类型路径共享的面价。
2. [连通开链与三叉网](math_tools/handoffs/2026-12-15/physical-wilson110/README.md) 每集占固定比例的原边，有四向贯穿的连通例。一条开链对任意补场有 \(a^{33/(2\pi^2)+o(1)}\) 的条件隙下端，典型补场提高至 \(a^{11/\pi^2+o(1)}\)。有四向绕圈的三叉网在典型补场有 \(a^{55/(3\pi^2)+o(1)}\) 下端。后两项的同时例外概率为 \(o(a^3)\)。比较采用重叠窗口内解算、在分点压缩，再换成真实全网重抽。[往返 (18)–(20)](math_tools/handoffs/2026-12-15/physical-wilson110/ROUND.md) 及 [(S7)](math_tools/handoffs/2026-12-15/physical-arc110/SIGNS.md) 给出需要在这些大集合的合用中排除的慢行为。两位例子说明，分别证明每个集合上的条件隙尚不足以控制整圆。

## 3　等长四维立方的稀疏检验

改用原圆**四边等长 \(u_0 e^x\)**，热秩和费用 \(X,Q\) 均用这个时间。令
\(D(x)=\log(1+Q(x)),\ A(T)=\int_0^T D(x)\,dx\)。不需上一节的有界费用。若 \(\liminf A(T)/T=0\) 且无严格初值，[奇能量](math_tools/handoffs/2026-12-15/physical-odd110/README.md) 与[模六复核 (A1)–(A6)](math_tools/handoffs/2026-12-15/physical-oddaudit110/README.md) 给一列 \(R\to\infty\)，在整个 \(5R/6\le x\le R\) 上
\[
                       D(x)\ge 8(x-5R/6)-o(R).
\]
因此再加 \(\limsup D(n)/n<4/3\) 即已充分，或仅需低费用前缀可取成 \(T_{i+1}=O(T_i^2)\)。没有把任意稀疏的均值下极限单独作为充分条件。见[原稿审计](math_tools/handoffs/2026-12-15/physical-oddaudit110/AUDIT.md)和[末端加强](math_tools/handoffs/2026-12-15/physical-oddaudit110/ENDPOINT.md)。

## 4　剩余谱和薄层

此节使用[第 109 轮](math_tools/handoffs/2026-12-14/physical-drift109/README.md)的 \(X_nJ_n=O(1)\) 和 \(b_n\to0\) 分支，热量在空间 \(u_n(4,8,32)\) 的同一普通谱上定义。先形成 \(G=\lim(Z_n-h_n)\)，再改变谱窗和形状。其每根正能量在任一固定空间 \(S=(x,Y,Z)\) 满足
\[
                         E\ \ge\ |2\pi\mathbf m/S|_2 .
\]
[证明 (K1)–(K62)](math_tools/handoffs/2026-12-15/physical-cone110/README.md) 先保留两行剪切相位，以实正谱的整数重数控制碰撞与复旋转，取得锥以后再消去转角多项式余项。初稿 K23 的负行列式符号已按[独立审计](math_tools/handoffs/2026-12-15/physical-coneaudit110/README.md)第一种修法更正，同时核正反方向。带额外商格前提的推论另列。

若无严格初值，令 \(P=2\pi m_1/x,\ k_h=2\pi(m_2/Y,m_3/Z)\)。[旁观标记薄层 (B1)](math_tools/handoffs/2026-12-15/physical-coneaudit110/JOINT.md) 给任意固定正比例段 \([\alpha T,\beta T]\)，\(T\ge M\ge M_0\)，对每一预定 \(|k_h|\le H M\)，同时满足
\[
     P\in[\alpha T,\beta T],\qquad
     \delta M^2\le E^2-P^2-|k_h|^2\le M^2
\]
的根数与 \(T^2 M^2\) 同阶。常数和 \(0<\delta<1\) 可依赖正紧形状盒和固定参数。这里两个旁观标记精确，纵向仍是区间。不能把聚点上的锥或高能计数直接当作实际长波的质量下界。

## 5　复算和来源

项目根的主稿入口只需 Python 标准库。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-15/physical-arc110/check.py
~~~

2,310 个有理数外弧矩核验包含多走一步失效的反查。163,840 个三片表项用于核对单片、张量平方、多时联合下界及其归一。包根运行 python3 -B replay-all.py 逐一执行七个目录入口。脚本检验有限代数、几何和指定例子，未在 Lean 形式化本轮的新命题。未增加生产抽样。

外部公开更新沿用 12 月 14 日[第 107 轮版本表](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)及[第 109 轮外部核查](math_tools/handoffs/2026-12-14/physical-drift109/README.md)。本轮没有拿外部共形谱假设或数值迹拟合代替原提取。
