# 原 Wilson 整列给物理桥保留的条件方差

在时间无限、三维周期空间有限的普通 SU(2) Wilson 真空中，选空间边组 \(S\)，要求任意空间基本面至多含一条选边。在偶盒可选每个空间面恰碰一条的四分之一覆盖，\(|S|=3L^3/4\)，也可用原剪切试验的一轴奇偶颜色。保留全部时间链接和其余空间链接的全时间轨迹，记其生成的条件信息为 \(\mathcal W\)。对任意平方可积的中央截面函数 \(f\)，令
\[
 B_{\mathcal W}(f)=\mathbb E\,\operatorname{Var}(f(X_0)\mid\mathcal W),
 \qquad V_{sa}(f)=\mathbb E\,\operatorname{Var}(f(X_0)\mid X_{-s},X_s).
\]
这里 \(X\) 是空间链接片，\(a\) 为时间格距。以下源、真空及所有条件积分一直采用同一个原作用。开时间规范与显式保留时间链接在规范不变观测上给同一比较。固定空间盒的真空可由开时间段的正最高态构造。[Lüscher 的转移矩阵](https://doi.org/10.1007/BF01614090) · [原列几何及指定格族](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0ee1ef16a2252f655e5bdfdf29570a0aef192d70/research/scalar/column_elimination.md)

设 \(\beta=\beta_t\)，磁耦合 \(\beta_s\ge0\) 任意，定义
\[
 Z(r)=2I_1(r)/r,\quad Z(0)=1,\quad t=\tanh\beta,\quad
 q=\frac{Z(2\beta)-1}{Z(2\beta)+1},\quad
 u_s=q^{\lfloor s/2\rfloor}t^{s\bmod 2}.
\]
有两个体积一致的不等式，分别对应两端预测与一步 Dirichlet 型。\(P_a\) 为真空归一转移。
\[
 V_{sa}(f)\ \ge(1-u_s^2)^2 B_{\mathcal W}(f),\qquad
 \langle f,(I-P_a^s)f\rangle\ \ge(1-u_s) B_{\mathcal W}(f).             \tag{1}
\]
常数对所有空间词和所有传播阶同时有效。也可将第一式的右侧方差换为给定墙及固定外截面 \(\pm m\) 后的方差，\(m>s\)。例如 \(s=8,16\) 时，两端保留因子在 \(\beta=2.299188\) 分别超过 .79038623、.97552589，在 \(\beta=2.510363\) 分别超过 .64491965、.92394031。它们乘在给定墙后的方差上。

## 时间列与双端观测

固定墙，列之间独立。单列的时间键为 \(\exp(\beta x_{j+1}\cdot R_j x_j)\)，其中 \(R_j\) 是墙确定的正交输运。每个空间面只产生一个时刻的线性外场。相邻输运可旋转到普通内积。单步核在任意正端权下的正向及反向振幅收缩系数至多为 \(t\)，来自似然比的四点交比界 \(e^{4\beta}\)。两步核在积分中间链接后为 \(K_h(x,y)=Z(|h+\beta x+\beta y|)\)。此前穿孔闭壳的单边有理界已经对任意 \(h\) 给出了所需不等式，在此认出它恰是时间方向的最坏两步核。[穿孔闭壳原证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0ee1ef16a2252f655e5bdfdf29570a0aef192d70/research/scalar/weighted_local_residual.md)

具体地，\(Z(|v+t'|)Z(|v-t'|)\le Z(|v|)^2Z(|t'|)^2\)。可由 \(s\mapsto\log Z(\sqrt s)\) 凹且在零处消失得到：正级数系数 \(a_j=1/(4^j j!(j+1)!)\)，对数导数为在权 \(a_js^j\) 下对递减数 \(1/[4(j+2)]\) 的均值。因此
\[
 \frac{K_h(x,y)}
 {\sqrt{K_h(x,x)K_h(y,y)}}\ge Z(2\beta)^{-1}.
\]
这里 \(v=h+\beta(x+y),t'=\beta(x-y)\)。核是正 Gram，归一后的同一商至多为一，从而所有四点交比至多 \(Z(2\beta)^2\)。\(h=0\) 时对两个反足方向，取两个对角为分子，即达到此交比；达到 TV 最坏系数还允许任选端权。由正核交比到任意重加权的振幅收缩得 \(q\)，两步一组连乘给 \(u_s\)。\(\,Z(2\beta)<\cosh(2\beta)\) 保证这严格改善 \(t^s\) 的偶数步部分。[正核与概率距离](https://arxiv.org/abs/2309.02413)

对已给定外场的单列，正向及反向条件期望均将振幅缩小至多 \(u_s\)。往返算子 \(K^*K\) 自伴且正，其第 \(n\) 幂将有界零均值函数的上确界范数压到 \(u_s^{2n}\) 乘原振幅。正谱定理和稠密性给中心化 \(L^2\) 上的最大相关至多 \(u_s\)。任意单侧端权或起点先验的单列重加权仍满足此界。固定两端以外的更远截面后为普通开链；送其到无穷时，任意有限列的中央边际与远端初值的差趋零，从而在有限空间的原真空中，给定完整墙的各列仍是独立的唯一一维 Gibbs 链。

中央值给定后两臂条件独立。先读左端，平均后验方差至少保留 \(1-u_s^2\)；再给定左端读右端，中央先验已改变，右臂仍服从同一单列界，故再保留 \(1-u_s^2\)。记 \(\rho_*^2=1-(1-u_s^2)^2\)。在中央各列的条件乘积分布上，将 \(f\) 作正交 ANOVA 分解。给定墙后，双端通道是各列通道的张量积；仅依赖非空指标集 \(D\) 且在其中每个坐标都中心化的项，经双端条件期望后，平方范数至多为 \(\rho_*^{2|D|}\) 乘原平方范数。不同指标集仍正交。这给出比第一式更细的界
\[
 V_{sa}(f)\ge \mathbb E\sum_{D\ne\varnothing}
             (1-\rho_*^{2|D|})\,\|f_D\|^2_{\mathcal W}.
\]
最后用增加墙信息会降低后验方差。对单端有相同的张量论证。全协方差公式的墙均值项由 Cauchy–Schwarz 上控为 \(\operatorname{Var}(f)-B_{\mathcal W}(f)\)，给定墙的协方差项上控为 \(u_s B_{\mathcal W}(f)\)，用时间平稳性便得第二式。[最大相关的张量化](https://web.eng.ucsd.edu/~sukamath/hypercontractivity_data_processing_AGKN2014.pdf)

对非零的去真空源 \(v\)，在同一无限时间真空上，令 \(T=P_a^s\)。若无界的一列 \(n\) 满足 \(B_{\mathcal W}(T^n v)\ge\eta\|T^n v\|^2\)，则由式 (1) 的单端式和正谱矩比有
\[
 \inf\operatorname{supp}\mu_{H,v}\ \ge\
  -\frac{1}{sa}\log\bigl(1-(1-u_s)\eta\bigr).
\]
这里 \(\langle T^n v,T^{n+1}v\rangle/\|T^n v\|^2\) 趋于源的转移谱顶，允许谱顶没有原子。在不同格上共用此式，须检验同一物理步、归一化和相匹配。阶段 265 的整片亲和度另有独立预算。在原 \(12^3\times6\) 的 3457 条弦上，每弦充分预算为 \(7.86510\,10^{-6}\)，八库工作上端约为预算的 20.91 倍。上式把未付部分落在指定源的方差份额上。[阶段 265 的同档对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0ee1ef16a2252f655e5bdfdf29570a0aef192d70/research/scalar/mixed_paired_spatial_affinity.md)

## 固定物理间隔及指定相

在指定轨迹的归一半迹约定下，\(\beta/\log(1/a)\to c=11/(3\pi^2)<1/2\)。该斜率使用基本 SU(2) 在代码内积下的 Casimir 8，可从固定源码的路径估计取对角端点；仅凭外部的正斜率存在命题还不足以推出 \(c<1/2\)。对 \(sa\to\ell>0\)，即使用较粗 \(u_s\le(\tanh\beta)^s\)，也有 \(u_s\le\exp[-\ell a^{-(1-2c)+o(1)}]\)。于是每个固定物理间隔上，双端观测对**给定墙之后的剩余量**能解释的比例趋零，对空间体积与归一源同时成立。[固定构造的斜率](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean) · [实际 Wilson 参数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean)

对于两份可能不同的源，单端证明同时给出
\[
 |\mathrm{Cov}(f(X_0),g(X_s))-
   \mathrm{Cov}(\mathbb E[f(X_0)\mid\mathcal W],\mathbb E[g(X_s)\mid\mathcal W])|
 \le u_s\sqrt{B_{\mathcal W}(f)B_{\mathcal W}(g)}.                       \tag{2}
\]
先在各有限物理盒逐个匹配固定时距的原反射配对，再沿原体积及选相次序传递。式 (2) 直接在同一原测度上去条件化，所有慢关联因而可由墙上条件均值携带。它并未证明这些均值本身衰减，也未将一相的估计传给另一相。

对于原局域截面词，墙读者还有时间局部的版本。若其中心支撑最多含 \(p\) 条选边，在 \([-m,m]\) 内只保留墙并在两端给选边自由 Haar 端权，积出此词得 \(\tilde f_m\)。固定实际端点后，每列中央边际相对自由端中央边际的对数密度振幅至多 \(8\operatorname{artanh}u_m\)（两臂各至多 \(4\operatorname{artanh}u_m\)，自由端是正混合）。空间乘积只需付该词支撑的 \(p\) 列。归一后，条件均值之差的平方由 \((e^{8p\operatorname{artanh}u_m}-1)^2\) 乘真实条件二阶矩上控。对完整墙再用 Jensen 和塔式，得到
\[
 \|\mathbb E[f\mid\mathcal W]-\tilde f_m\|_2
       \le (e^{8p\operatorname{artanh}u_m}-1)\,\|f\|_2.                 \tag{3}
\]
自由端沿几何输运积分保持规范不变。可取 \(m=\lceil e^{2\beta}\log^2(1/a)\rceil\)，此时时间半厚 \(am\to0\)，任意随 \(1/a\) 多项式增长的 \(p\) 和词范数均可支付式 (3)。不同固定时距的有界反射配对可由这种局部墙词替换。这里逼近的是条件均值；原中央读数另有真实的条件方差。

## 如何补共同传播行的遗漏平方

固定 \(T=P_a^s\)，\(W_j=\langle v,T^jv\rangle,\ d_j=W_j-W_{j+1}\)，沿用 \(N_k(J)=2\operatorname{Re}\langle J,T^{k+1}(I-T)v\rangle-\langle J,T^k(I-T)J\rangle\)。置 \(f_k=T^{\lceil k/2\rceil}(Tv-J)\)。精确配平方及 \(0\le T\le I\) 给
\[
 d_{k+2}\ \ge\ N_k(J)+(1-u_s) B_{\mathcal W}(f_k).                    \tag{4}
\]
偶 \(k\) 的原余项为 \(\langle f_k,(I-T)f_k\rangle\)；奇 \(k\) 只将平方里的半步额外传播补为整步。故新行可在整数时间切片直接实现。只能将列方差加在该**残差态**上。独立的两次列条件重抽测同一中央边界函数半差平方时，若函数由随机路径估计，仍需两次独立内路径作叉积。\(s=1\) 是有限盒新验收的一格步；它与固定物理 \(sa\) 的细化目标分别计量。

纯电轴 \(\beta_s=0\) 上，一步键心剪切的边界态正比于 \(M=\sum(P_{xz}-P_{yz})\)，且 \(P_a M=(I_2(\beta)/I_1(\beta))^4 M\)。在四分之一的铺法中每个基本面恰含一条选边，条件于墙各选边的中央值独立 Haar，因此 \(B_{\mathcal W}(T^n M)=\|T^n M\|^2\) 对所有 \(n\) 成立。反方向，选两张共用一条选边的面，其六边外周完全在墙上。这个可缩矩形的原 Wilson 半迹在同一算子中有 \(B_{\mathcal W}=0\)，各向同性也成立。因此一色的相对保留不能自动给稠密原词共同的质量下端。程序还核对一个软相关的中心先验：若不再冻结使列独立的墙，逐列通道再好，也可能由多数票恢复共同慢模。

## 独立原场验收

前一固定异号词在新的 \(4^3\times224,\ \beta=2.299188\) 档上已有独立单目标验收。本端从原 32 链重算其完整报告，工作区间 \(N_1-W_3/16\in[-5.15899,-2.54339]10^{-5}\)。原验收已支付的 \(S_8<.43<(.9)^8\) 意味着所有非真空本征比小于 .9，故其遗漏的真实平方至少为 \(2.54339\,10^{-5}+(3/80)W_3\)。这一步没有增加统计端点。另用同一32链独立计费的回溯矩形，同时界住缩放的线性项 \(L\) 与正成本 \(C\)。所有 \(N_1(tJ)=tL-t^2C\) 的正号仅可能出现在 \(-.2883<t<.3947\)；全缩放族未归一上端为 \(1.501\,10^{-6}\)。这一回溯事件与预定主区间分别解释。[前一独立验收与误差口径](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d1532e99fd0aa64cfb4c01a522b587aa4e78d348/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/propagated-inner-arms/README.md)

从前一档训练得到的两词方向指向同号系数，另取 \(J=(M+R)/64\)。本轮在新样本生成前把这一条 \(k=1,\eta=1/16\) 齐次行、128 条新链及独立种子对外冻结。单次整链 Student 总双尾 .035，加同盒原八层纯度 .015；两批资料分别解释。代码输出任一符号，分母 \(W_3\) 保留在同帧齐次组合中。[独立冻结设计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/164edf66b0979f07f1527aaa36ff5c945944177c/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/column-wall-confirm/design.json)

128 条独立外链各 96 帧，同号方向的冻结行均值为 \(4.06493292\,10^{-6}\)，整链标准误为 \(1.61870159\,10^{-6}\)。按设计加计热修正与数值误差，名义 95% 工作区间向外取整为 \([0.5453483,7.584518]\,10^{-6}\)。冷热两组均值为 \(3.92751,4.20235\)，单位均为 \(10^{-6}\)。工作区间使用外链平衡、链间独立及整链均值的近似 Student 模型。预置方向使同分母目标在此格的一阶通过；\(W_3\) 单列的均值与标准误几乎相等，因此保留齐次差进行判断。归档含原读数、条件分层读数和全部十二个带符号的分量。[独立样本结果](../math_tools/handoffs/2026-12-03/column-wall-confirm/decision.json)

~~~sh
python3 -B -m scalar.shear_column_wall
python3 -B -m scalar.shear_column_confirm report
~~~
