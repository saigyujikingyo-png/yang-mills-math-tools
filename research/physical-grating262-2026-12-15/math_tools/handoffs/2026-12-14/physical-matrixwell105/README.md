# 第 105 轮　空间常模在长时间圆上的矩阵量子力学

本稿计算给定中间格上的概率 Haar 积分。普通 Wilson 权与第 91 轮带符号方向平均的直接面、行平方辅助权均包括在内。后者的格上时间作用可以跨多步。**从原格联合物理极限到这里的长圆辅助配分差是另一项输入。** 本稿不把单层结论直接当成原格结论。

**回传入口。** [HEALTH (H1)–(H5)](HEALTH.md) 保留逐字原行系数和当层实际 \(\beta\)。
取 \(n=(\log H)^{A+o(1)}\)，每隔 \(n\) 格宽 \(n/4\) 的带内用
\(\epsilon(\log\beta)^{P_0}\)，其余面用 \(\epsilon(\log\beta)^{P_1}\)，
任意固定 \(P_1>P_0>1/2\) 都给 (M2)，不另付带数。归一后被截质量小于任意负幂。
保留实际时间和精确的 \(B_{n,\beta}\) 时，显式积分的 (M2) 误差至多
\(\beta^{-1/6+o(1)}\)。只传倍时长比也够，见 [LIMIT (L5)、(L6)](LIMIT.md)。
在 [HEALTH (H6)](HEALTH.md) 中可把无量纲时间缩到 \(\beta^{-1/1000}\)，误差作相对估计。

**三维的附加结论。** [HOT (T1)、(T8)](HOT.md) 给出过渡算子热迹的小时间有限部分，
常数与第 104 轮相符。若取得 (L5)，就有固定 \(0<t_-<t_+\)，
使 \(J_u(r)-J_M(r)\) 在 \(t_-H^{1/3}\) 为正、在 \(t_+H^{1/3}\) 为负。
因而这个固定倍数区间内至少有一次交叉。没有证明交叉唯一。

**中心类的能级劈裂。** [CLUSTER (C1)–(C5)](CLUSTER.md) 在给定格的直接 Wilson
转移上把最低 \(\nu_G\) 个缩放能级之间的差估至 \(e^{-c\beta^{1/8}}\)。
这依赖带标记的热迹。最后一节列明如何用原表的逐类带限制另作回传。

## 1　结论与归一

取原紧矩阵群及颜色度量，实李代数 \(\mathfrak g\) 单且非阿贝尔，\(D=\dim\mathfrak g\)，
\(j_0=1/\operatorname{vol}G\) 为概率 Haar 在颜色正交指数坐标的原点密度。
令
\[
 {\bf a}=(4,8,32),\quad V_s=\prod_i a_i=1024,\quad L_i=n a_i,\quad S=V_s n^3,\qquad
 \epsilon=\beta^{-1/2},\quad d=3D,\quad
 \delta=(n\beta^{1/3})^{-1},\quad \tau=T\delta .
\]
\(T\) 是时间格数，\(\tau\) 可在任意固定正紧区间变化。
允许每个固定 \(n\ge1\)，也允许 \(n=\beta^{o(1)}\ge1\)，各边须为整数。
下述原行数据另需第 2 节的符号条件。
记 \(F=\ker\operatorname{Ad}\)，取可交换三元组集合
\[
 {\cal C}=\{(f_1,f_2,f_3)\in F^3:f_if_j=f_jf_i\}/G,\qquad
 K_f=\bigcap_i C_G(f_i).
\]
商取同时共轭。\(F\) 有限，\(K_f\supset G^\circ\)。
在 \(L^2(\mathfrak g^3,dQ)\) 上取 Friedrichs 算子和有限直和
\[
 {\cal H}=-\frac{1}{2V_s}\Delta_Q+
              \frac{V_s}{2}\sum_{i<j}|[Q_i,Q_j]|^2,\qquad
 {\bf H}=\bigoplus_{[f]\in{\cal C}} {\cal H}\big|_{L^2(\mathfrak g^3)^{K_f}} .
                                                               \tag{M1}
\]
每份限制取同时伴随作用的不变量。这里的 \(\Delta_Q\) 为欧氏 Laplace 算子。
\(Z_{T,b}\) 是时间闭合处把空间平移整格 \(b\) 的 Haar 积分，\(b=0\) 即普通圆。
只扣**同一空间格、同一系数、精确的每步数** \(B_{n,\beta}\)。
有纸面公式
\[
 \boxed{\displaystyle
       e^{-T B_{n,\beta}} Z_{T,b}
         =\operatorname{Tr} e^{-\tau{\bf H}}+o(1).}                \tag{M2}
\]
误差对 \(b\) 一致。特别 \(\beta/H\to c_G,\ T/(nH^{1/3})\to t>0\)
时右端时间是 \(t/c_G^{1/3}\)。\(Q_i=n\beta^{1/3}x_i\)，其中 \(x_i\) 是每条边的常值对数，
未把长边整圈角误当成该边量。若改用 \(\beta^{1/3}\) 倍整圈角 \(Y_i=a_i Q_i\)，
则 (M1) 的动能为 \(-\sum_i a_i^2\Delta_{Y_i}/(2V_s)\)，势能的每一对还要除 \(a_i^2a_j^2\)。

记 \(P_i=e^{ip_i}-1,\ \Delta=\sum_i|P_i|^2\)，\(d_p\) 为与 \(P\) 作外积。
设面二次符号是 \(M(p)\)，普通 Wilson 取 \(M=I\)。
对 \(p\ne0\) 置
\[
 f_M(p)=\log\Delta-\tfrac12\log\det(d_p^\dagger M(p)d_p+P P^\dagger),\quad
 B_{n,\beta}=3S\log j_0+\tfrac{3DS}2\log(2\pi/\beta)
             + D\sum_{k\in\prod_i\mathbb Z/L_i}
                 \int_{-\pi}^{\pi} f_M(2\pi k/L,v)\frac{dv}{2\pi}.       \tag{M3}
\]
在零空间频率仍作整个可积的时间积分。特别普通 Wilson 的末项为
\(-D\sum_k 2\operatorname{arsinh}(\sqrt{\Delta_s(2\pi k/L)}/2)\)。
固定形状的 \(o(1)\) 真空近似乘 \(H^{1/3}\) 未必趋零，故 (M3) 不换成大 \(n\) 的无穷格近似。

**三维。** \(D=3\) 时全群的伴随像和 \(G^\circ\) 的伴随像都是 \(SO(3)\)，且 \(G=G^\circ F\)。
由于 \(G^\circ\) 与 \(F\) 逐元交换，轨道数依 Burnside 计数为
\[
  \nu_G=|{\cal C}|=\frac{N_F}{|F|},\qquad
  N_F=\#\{\text{两两交换的 }F\text{ 中有序四元组}\}.
\]
故是 \(\nu_G\) 份同一个 \(SO(3)\) 投影的热迹。标准 \(SU(2)\) 有八份，
\(SO(3)\) 有一份。一般群仍按 (M1) 计算。时间的最后一个规变取整个 \(K_f\)
的**概率** Haar。把它限制在 \(F\) 中会改变动力学投影。
这些群论事实也见[第 104 轮 §4](../physical-curvature104/README.md)。

## 2　所用格权和输入

* 直接 Wilson 权用 \(\exp[-\frac{\beta}{2}\sum_p q(U_p)^2]\)，
  \(q(g)=\|g-I\|_{\rm Frob}/\sqrt{\mathrm{repDim}}\)，不需要面截断。
* 还可用[第 91 轮 SHAPE §1](../../2026-12-13/physical-renorm91/SHAPE.md)
  及[第 104 轮 §3、11](../physical-curvature104/README.md) 的直接项与完整行平方之和。
  每个朝向对字和面一起变换，按所有带符号置换平均，系数为同一层的同一组，
  行字长截到 \(W\le\beta^{o(1)}\)。设 \(y\ge2,\ y=\beta^{o(1)}\)，
  直接项系数至少 \(y^{-C}\)，行系数各固定字长矩为 \(y^{O(1)}\)，零点的六向面度量为 \(I\)。
  允许截断给这些等式带来小于任意固定 \(\beta^{-m}\) 的误差。
  为排除远离中心的图，另用 \(n\to\infty,\ y^C(1+\log n)=o(n)\) 对所用固定幂成立，
  或直接用 [FAR (F4)](FAR.md) 的真空差下端。普通 Wilson 在所有固定 \(n\) 都有该下端。
  以上条件在 \(n=(\log H)^{A+o(1)}\) 的原行数据成立。
* 两种权均可无截断，或加面截断 \(\max q\le\epsilon L_*\)，
  只需 \(L_*/(y^C\sqrt{\log\beta})\to\infty\) 对下文所用固定幂成立。
  包括原层的 \(n^5\) 和充分大的固定对数幂。原辅助权在截断内用无掩膜公式，
  域外的无截断扩张只为估计这份显式积分。
  若截断内另有逐场指数误差 \(o(1)\)，结论不变。没有对域外的原有效作用作假设。

局部输入沿用 [R91 HOLONOMY §§1、4](../../2026-12-13/physical-renorm91/HOLONOMY.md)
的度量和路径代入及 [SLICE §§1、2](../../2026-12-13/physical-renorm91/SLICE.md)
的指数图换元。用到的十月原定义见
[Slot.eval 与全通道平均](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L38-L244)、
[带符号置换](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Space/Index.lean#L23-L36)、
[沿字的正反步](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Path.lean#L23-L160)。
新增长圆估计见下列分稿，未作 Lean 形式化。

## 3　推导次序

1. [FAR](FAR.md) 用时间规、投影后的面坐标和精确空间扭角能量，排除空间整圈离 \(F\) 超过 \(\beta^{-1/400}\) 的所有背景。包括不可同时放进极大环面的平坦三元组。
2. [SLICE](SLICE.md) 逐时间片作空间 Coulomb 坐标。常值规变的纤维体积和时间边的常值积分抵消。所有非零空间频率给 (M3) 相应的精确项。
3. [SLOW](SLOW.md) 把慢动能的时间卷积变成最近邻平方。带符号平均消去一阶误差，慢变量的 Jacobian 补回 (M3) 的零空间频率。
4. [LIMIT](LIMIT.md) 证明离散桥的耗散、所有截断的去除、(M2) 和真空归一谱的结论。
5. [HEALTH](HEALTH.md) 单列原系数、任意夹取的健康域和误差强度。
6. [HOT](HOT.md) 给出矩阵算子在 \(D=3\) 时的有限部分和 \(D>3\) 时的首项。
   [BANDS](BANDS.md) 另给有限条宏观分离带在保留带内方向时的外部反射。
7. [CLUSTER](CLUSTER.md) 对 \(D=3\) 追踪整段上不变的中心类，并用偶次幂迹控制最低簇的劈裂。

各页中 \(\mathcal P\) 表示 \(C(1+n+y+W+\log\beta)^C=\beta^{o(1)}\)
的一份上界，可以逐式增大固定幂。不会把 \(T\) 并入 \(\mathcal P\)。

## 4　复算与反向检查

从项目根运行

    python3 -B math_tools/handoffs/2026-12-14/physical-matrixwell105/check.py

只需 Python 3 和 NumPy，无网络、不写文件。全部输入在[脚本](check.py)内。

* 精确有理数检查颜色零点度量和 \(\beta S\delta^3=V_s\)。
  枚举 \(F=C_2\times S_3\) 得可交换三元组 384 个、共轭类 168 个、
  可交换四元组 2016 个。若直接算三元组数，非连通时会错。
* 浮点核对两个 Gram 余子式、时间扭转下的慢动能换元、行列式和纯 Wilson 的空间扭角尖点。
  用带跨面槽的具体行表做 \(SU(2)\) 实际群乘法。振幅减半，
  完整 384 通道平均的余项比约 16，单通道的奇部比约 8，
  后者检验 (Q1) 中遗漏方向平均的风险。
* 热桥部分检查交换谷上的分块迹下端和倍时长比中的共同能量消去。
  小时间部分以数值微分检查最大奇异值坐标的 Jacobian，
  以扭转时间差分阵检查两列谐振子，
  两个截断常数数值为 \(0.1931471806+0.8068528194=1\)。
* 两状态的有理矩阵表明，即使各块完全等权，(C3) 中混合误差的平方根通常仍需保留。
  另以不对称的三行列矩阵核验 (C5) 中仅留部分标记时的对角因子相消。

这些有限计算只核对所列恒等式和反向例子。原格的长圆密度比较、渐近尾界和连续谱极限
需要各自的纸面证明。这里没有作出原运行低温质量间隙的结论。
