# 角度分开计费与稀疏抽取

## 1　把角度放在直和里

沿用[旋转词表](../corner-team/seed10-explore.md)的物理重构、词稠密性、反射、连续性、相测度及原格匹配前提。这里提出另一组测试。没有要求单个裸词覆盖全谱，也没有给有限格加连续旋转对称性。

在时间和 x 平面取 \(\theta=2\pi/q,\ q\ge5\)。固定物理高度 \(b=3\)，从半径 \(1/2\) 小球中的稠密词取 \(F_j\)，作垂直空间差 \(Y_j=(U_{e_2}-I)F_j\)。用
\[
 Y_{j,l}=R_{l\theta}Y_j,\qquad
 w_{j,q}=\frac{2^{-j}}{1+\sup_{\alpha}\|R_\alpha Y_j\|_b^2},
 \qquad j\le J(q)\to\infty,\quad l\in\mathbb Z/q .
\]
旋转作用于簇内位置和全部标签，范数为高度 b 的 OS 范数。亦可用任何使高度 b 总质量有界且固定 j 权不衰失的正权，须与 l 无关。无需作零角投影或添加平面小位移。每个 j 的反射平方在 l 上**先平方再平均**。

两簇中心在 \(\pm T/2,\ T>2b\)，原截面条件均值 \(m_l\) 按 j 直和，已含权平方根。记 \(D_l(T)=\|m_l\|^2\)，同一记号用于固定布局的原极限。设 \(x=T\tan\theta,\ d=T(\sec\theta-1)\)。对格上趋近 x 的平移 U 测
\[
 A_l=\tfrac12\|m_{l-1}-U m_{l+1}\|^2 .
\]
固定 q 时，先按原构造细化，再做原大盒提取。只在这个极限，旋转整个配对 \(-\theta\) 给出
\[
 \operatorname{Re}\langle m_{l-1},U m_{l+1}\rangle=D_l(T+d).
 \tag{1}
\]
中心向量从 \((T,x)\) 变成 \((T+d,0)\)，左簇用 \(R_{-\theta}\Theta=\Theta R_\theta\)，右簇用 \(R_{-\theta}R_{(l+1)\theta}=R_{l\theta}\)。把两角都写成 l 会在右端留下异角交叉。下文复算给出自由场中这个错误的非零偏差。

写 \((Pz)_l=(z_{l-1}+z_{l+1})/2\)，记 \(E_l=D_l(T)-D_l(T+d)\)。原极限满足
\[
 A=(P-I)D+E,\quad A_l\ge0,\quad E_l\ge0,\quad
 e=\frac{\sum A_l}{\sum D_l}=\frac{\sum E_l}{\sum D_l}.              \tag{2}
\]
并不要求 \(A_l=E_l\)。每个母词只用 q 个交叉配对，省去角平均后再平方的全表。格上逐项以 \((Y_{j,l-1}-UY_{j,l+1})/\sqrt2\) 替换[原式 (1)](ODD.md)的输入即可，试词在负半侧。分母仍用未作横差的 \(D_l\)。

## 2　为何能读出所有指定支撑相的公共谱底

记 \(\Delta\) 为全部支撑相正能谱的下确界，假定正谱非空。垂差消真空，在正能窗中的零集为可数个零谱测度的动量平面。任何逼近 \(\Delta\) 的有权正开窗，在某支撑相由固定 j 的词检测。窗内正连续函数、相连续性与满支撑，把正权传给混合。再用旋转词在 OS 范数中的连续性，零角附近整段弧都有一致正权。角数增加后这段弧仍占固定正比例。因此在高度 b 的正谱平均测度 \(\mu_q\) 中，该窗质量的下极限为正，且 \(\mu_q\) 总质量至多 1。详见[逐相前提](../../../../scalar/phase_support.md)和[动量平面](../../../../scalar/phase_ir_transfer.md)。没有满支撑传递时只能读出实际混合能见的谱底。

按 \(e^{-(T-2b)H}\) 对 \(\mu_q\) 倾斜并归一，能量趋于 \(\Delta\)，一阶矩也收敛。确实，对任意 \(\epsilon>0\)，以低于 \(\Delta+\epsilon/2\) 的固定正质量下端除高于 \(\Delta+\epsilon\) 的尾，上端乘一次能量后仍指数衰减。由 (2)，e 是倾斜后 \(1-e^{-dH}\) 的均值。取两族布局得到
\[
 \begin{array}{ll}
 d>0\ \text{固定},\quad x=d\cot(\theta/2),\quad T=x\cot\theta:
      &e\longrightarrow1-e^{-d\Delta},\\
 x=R>0\ \text{固定},\quad T=R\cot\theta,\quad d=R\tan(\theta/2):
      &(2T/R^2)e\longrightarrow\Delta .
 \end{array}                                                       \tag{3}
\]
更精确地，置 \(b_q=1-e^{-d\Delta}\)。各 \(E_l\ge b_qD_l\)，且固定 d 时 \(e-b_q=o(1)\)，固定 R 时 \(e-b_q=o(1/T)\)。第二式用 \(0\le e-b_q\le d\,\mathbb E_{\rm tilted}(H-\Delta)\)。

## 3　每隔 r 个角度只检验一行

取 \(r\mid q,\ H_r=\{l:r\mid l\},\ M=\lfloor r^2/4\rfloor\)。设对稀疏总和有
\[
                    \sum_{H_r} A_l\ge\eta_q\sum_{H_r}D_l,
                  \qquad 0<\eta_q\le1 .                             \tag{4}
\]
实作只需固定 q 的原极限中，任一组下端 \(R_l\le A_l\) 的齐次差上极限非负，因左边真值有极限。可让试词随格选择。不能把不同格距下各自最有利的单项拼起来。取 \(j=l\bmod r,\ \phi_l=j(r-j)\)，则 \((P-I)\phi=r1_{H_r}-1\)。将 (2) 与 \(\phi\) 配对，
\[
 r\sum_{H_r}D_l\ge\sum D_l-M\sum E_l,\qquad
               e\ge\frac{\eta_q}{r+M\eta_q}.                         \tag{5}
\]
这里允许其他所有角度的响应都不测。

**用谱集中收紧。** 对 \(r\ge2\)，令 \(0<\alpha<\pi/r\) 解
\(\sin\alpha\,\tan(r\alpha/2)=\eta_q\)。左端严格增至无穷。令 \(v_l=\cos(\alpha(j-r/2))\)，则
\[
 (I-P+\eta_q1_{H_r})v=\lambda v,\qquad \lambda=1-\cos\alpha .
\]
在 \(H_r\) 上 v 为同一最小值 \(v_0>0\)，故 (4) 保证
\(\langle v,A\rangle\ge\eta_q\langle v,1_{H_r}D\rangle\)。
代入 (2)，由自伴性
\[
 \lambda\le\frac{\langle v,E\rangle}{\langle v,D\rangle}
         \le b_q+(e-b_q)/v_0 .                                      \tag{6}
\]
固定 r、固定 \(\eta>0\) 时，若 (4) 沿无界 q 成立，固定 d 即给 \(\Delta\ge-\log(\cos\alpha)/d\)。r=1 直接用 (2)。式 (6) 是本轮复核时加入的正特征向量改进。

**例。** 取 \(q=j^2,\ r=j,\ R=1,\ \eta_q=1/j\)，只验 j 个角。式 (5) 给 \(\Delta\ge4/(5\pi)\)。在 (6) 中 \(j\alpha\to t\)，其中 \(t\tan(t/2)=1,\ 0<t<\pi\)，故 \(v_0\to\cos(t/2)>0\)。固定 R 的集中误差乘 T 后仍消失，得更强的 \(\Delta\ge t^2/(2\pi)\)。若 \(v_0\to0\)，须另查误差，仍可用 (5)。例中 (4) 是待证原场输入。

## 4　只测同角的新空间带也可接入

将截面向量按角直和，并用 \((\mathcal Um)_l=U m_{l+2}\)。[前缀投影](../mirror-prefix/MIRROR.md)在每个角上取同一批原链接，故与标签置换对易。扩张投影原封不动等于 \(\mathcal U P_{h+k}\mathcal U^*\)，h 为旧层数，k 为平移格数。该稿 (3) 的错位求和适用于这个直和。固定布局扩盒后，全部角度的平均新增预测量满足
\[
                 \bar V/\sum D_l\le\sqrt{2e-e^2}.
\]
这里 \(\bar V\) 对前缀平均、对角度求和。只需逐角给同角的预测下端，原场中连异角交叉都可省。若仅在 \(H_r\) 证明平均增量总和至少为 \(\eta\sum_{H_r}D_l\)，(5) 的第一式给
\[
 \sqrt{2e-e^2}\ge a(1-Me),\quad a=\eta/r,\quad
 e\ge\frac{a^2}{1+Ma^2+\sqrt{1+(2M-1)a^2}} .
\]
若 \(Me>1\) 下界自动成立，否则平方取小根。这是带预测的充分条件。它不要求所有时间组合的最小预测份额共同为正。有限热圆上仍须保留前缀末端项。上述稀疏假设与[裸面统计试验](MEASURE.md)的角度、源和极限不同。

## 5　只留三个朝向，扣掉朝向变化

稀疏 (4) 可能太贵。取三维 Euclidean 自由场，质量 2，点的内部偏移为沿时间轴 1/4，再沿独立横轴作距离 1 的差。除去共同因子，
\[
 D_l=G(T+\tfrac12\cos(l\theta)),\quad
 G(u)=e^{-2u}/u-e^{-2\sqrt{u^2+1}}/\sqrt{u^2+1}.
\]
两个角标都用 l 时，距离为 \(\sqrt{(T+\cos(l\theta)/2)^2+x^2}\)，一般与 (1) 不同。取固定 R=1、q=j²，G 的前两阶导数与 G 之比在大 u 有界，由 Taylor 得每个 \(A_l/D_l=O(1/q)\) 一致成立。故 j 个角的稀疏条件 \(\eta=1/j\) 最终必败。q=1024 时稀疏平均约 .006155，门槛 .03125，而全角 \(2Te\) 约 2.00607。见[复算](report.json)。

有一个不需要稀疏放大的选项。只保留角度 \(-\theta,0,\theta\) 的三个源，沿用同一个母词表。令
\[
 C_0=\tfrac12(D_{-1}+D_1)-D_0,
 \qquad R_0=2\operatorname{Re}\langle ZX,(F_{-1}-UF_{1})/\sqrt2\rangle-\|ZX\|^2 .
\]
全部按 j 加权求和。用条件独立，精确有
\[
 R_0-C_0=D_0(T)-D_0(T+d)
       -\|(m_{-1}-Um_1)/\sqrt2-ZX\|^2 .                           \tag{7}
\]
在原格右端的第二个 D 先写成异角空间配对，逐布局过极限后才可替换。**相同传播分母的验收只需**
\[
           2T(R_0-C_0)-\delta R^2D_0\ge0 .                          \tag{8}
\]
在固定物理 R 上，若沿无界 q 的原极限齐次行过线，便有 \(\Delta\ge\delta\)。证明沿用 §2，单用零朝向的垂差稠密表即有固定低窗权下端，不须借角平均。这里零朝向指原始方向，没有取零角荷。可将权重固定为上文连续角上确界的版本。对一般原场不可假定 \(C_0\) 为小量或某个符号。

为避免相近大数相减，可以在每次采样先作差。置 \(p=m_0,\ h_\pm=m_{\pm1}-p\)，有
\[
 C_0=\operatorname{Re}\langle p,h_++h_-\rangle
                    +\tfrac12(\|h_+\|^2+\|h_-\|^2).
\]
均可按正反臂交乘读取。自由场对照的 \(C_0/D_0=O(q^{-2})\)，而位移损失为一阶。真场还须支付 ZX 的平方残差。若取完整条件波作试词，(7) 退回原时间差恒等式，对证明没有独立增益。真正希望在负时间侧找到便宜且严格补足响应的局部词。全角式免扣朝向变化，三角式节省测试数，两者各有成本。
