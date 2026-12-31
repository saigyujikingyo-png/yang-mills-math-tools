# 单短横周的平方磁源

2026-12-30。沿用 Strip、Shape、#306 Second、Support 的假设和记号。另用 Rect 的 R10、R12，分别为带相同片源的多步矩形估计和多层网点平均局部规。记四维纯基本表示 \(SU(2)\) Wilson 原律三横周的最短、次短为 \(n_0,n_1\)，纵长为 \(N\)。固定横距、预定两表。SP1 及同一预定表的密度、容量推论有以下一组充分条件
\[
 \boxed{\qquad \liminf\frac{\log n_0}{\log\beta}>\frac1{34},
       \qquad n_1\ge c_1\beta^{9/34},\qquad N\to\infty,\quad c_1>0 .\qquad}
                                                                \tag{C1}
\]
本页把检测伴随角的热时间改为短周期平方。投影所用的角尺度 \(S\) 可以大于高频截断长度 \(r\)。矩阵的反对称部分依旧按绝对值估计。

## 1　随机共轭与正磁源

在 E23 中记 \(C(U)=\operatorname{skew}\sum_p\rho_0(p)(d A_1)_p\)。若用独立且分布在共轭下不变的随机旋转 \(G\in SO(3)\) 替换 \(C\) 为 \(G C G^{\mathsf T}\)，则
\[
 E_G[G C G^{\mathsf T}]=\gamma C,\qquad \gamma=E_G\operatorname{tr}G/3 .
\]
确实 \(G[v]_\times G^{\mathsf T}=[Gv]_\times\)，\(E_G G\) 是标量阵。在此替换中，恢复逐场无偏值要乘 \(1/\gamma\)，\(\gamma=0\) 时已丢失该读数。把其余标架同时同转再回根也无衰减。更一般地，若 \(E_\eta\widetilde C(U,\eta)=C(U)\)，条件 Jensen 给 \(\|C(U)\|_p\le \|\widetilde C(U,\eta)\|_{L^p_\eta}\)（左端取同一矩阵范数，\(p\ge1\)）。Mirror 的 M1 说明单靠这类随机化不能改进逐场系数上端。本段没有排除先在原场中求条件期望的抵消。

取唯一短轴的周期 \(M\)，每个顶点的正向整圈记为 \(H_x\)。写
\[
 L_x(U)=\operatorname{Ad}H_x(U)-I,\qquad
 A_x(U)=\|L_x(U)\|_F^2=8\sin^2\phi_x(U).
\]
给各点独立 \(3\times3\) 标准实高斯阵 \(\Xi_x\)。在原场外做一次平均，
\[
 E_\Xi\exp\left(\frac{\sqrt{2a_0}}{M^2}\sum_x
            \operatorname{tr}(\Xi_x^{\mathsf T}L_x(U))\right)
   =\exp\left(\frac{a_0}{M^4}\sum_x A_x(U)\right).              \tag{C2}
\]
**先平均再作转移。** 右端对任一非目标转移方向给各片相同的正、有界、点规不变磁乘子。R10 可以原样调用。对固定高斯样本没有用这条断言。也可从右端平方源直接出发。

## 2　只在一圈处计入颜色迹

在 \(N\ge\beta\)、\(M\ll r\ll n_1,\beta^{1/3}\) 时，按 HT5 取 \(L=\lceil\beta^2\rceil\) 和原盒 \(Q\)，\(m=|Q|\)，\(v=v(r)=Mr^3\)。设 S4、S11 的条件成立，且 \(M^4=o(\beta)\)。固定无源高频截面的均值场 \(U_*\)，\(f_*=\|F(U_*)\|_2\)。有
\[
 \ell(\Delta_*)-\ell(\Delta_{1,Q})
 \ \ge\ \frac{c}{M^4}\sum_{x\in Q} A_x(U_*)
     -Cm\left(\frac1v+\frac1{LM^2}\right)-C M^4 f_*^2.        \tag{C3}
\]
确实，HT8 的懒游走对数迹到 \(r^2\) 步，余项 \(Cm/v\)。各项损失 \(3-\operatorname{tr}\operatorname{Ad}U_{\rm walk}\) 非负。选 \(M^2\le j\le2M^2\)、距开壁至少 \(2M^2+2\) 的起点及覆盖格唯一指定终点 \(M\hat M\)（位移）。HT8 的二项式论证给端点概率至少 \(cM^{-4}\)，且 \(\sum_j j^{-1}\asymp1\)。只把概率换成这个下端，其后对终点条件路径求均值。

固定增量序列，按坐标序相邻交换、删停步和同轴反向对，化为目标正圈。最多 \(C M^4\) 次交换，每步改变伴随矩阵至多 \(C|F_{*,p}|\)。每次交换的面偏移相对起点固定。因
\( \|I-\operatorname{Ad}U_{\rm walk}\|_F^2=2(3-\operatorname{tr}\operatorname{Ad}U_{\rm walk})\)，
有
\[
 A_x(U_*)\le 4(3-\operatorname{tr}\operatorname{Ad}U_{\rm walk})
         + C M^4\sum_{\rm swaps}|F_{*,p}|^2 .
\]
每个固定交换在内点上平移单射，可反复使用同一原面。求和后末项至多 \(C M^8 f_*^2\)。乘 \(M^{-4}\) 后正是 C3 的最后一项。跳过的壁层至多 \(Cm M^2/L\) 个点，按 \(A_x\le8\) 补回。这样只需确定的最大交换数。

## 3　平方源压强与整列尾

记 \(H=1+\log\beta\)，\(e\) 为 R10 好盒阈值系数。要求 \(\beta e^2\) 有正幂下界。由 R12，中心和好盒覆盖的误差
\[
 k=C e(\log(2+r)+\sqrt{r/M}),\qquad d_0=Ck .
\]
取边截面半径 \(d\)。在 S4、S11 外，要求 \(v B^2 H^4/\beta=o(1)\)、\(v d^2BJ/\beta=o(1)\)、\(r\sqrt{B/\beta}\,H=o(1)\)、\(\beta v/L=o(1)\)。则对某个固定小常数 \(a_0>0\)，
\[
 \log E\exp\left(\frac{a_0}{M^4}\sum_x A_x(U)\right)
              \le C V\left(\frac{H}{v}+\frac{d^2}{M^2}\right),\qquad
 V=|\Lambda| .                                                 \tag{C4}
\]
沿 HT9 在带源全圆先按 R10 选好盒，所有宽向只用非目标轴，带源坏盒体积占比以至少半质量小于 \(\exp(-c\beta e^2)\)。删跨盒面后全目标圈仍在单盒内，坏盒、名单与平坦分母同 HT9、S11 后。对每个好盒固定低坐标，沿全部高频截面
\[
 A_x(U)\le 2 A_x(U_*)+C M^2d^2
\]
由逐边望远镜和平方三角得出。第一项由 C3 中的正损失支付，取 \(2a_0<c\)。第二项每顶点付 \(Cd^2/M^2\)。C3 余下的曲率平方由 S11 的 \(-\beta f_*^2/8\) 支付。壁项 \(1/(LM^2)\)、跨盒 \(\beta/L\)、低坐标、图数和其余积分费用皆在 \(CH/v\) 内。即得 C4。没有在该截面改用带源均值场。

取 \(M\ll S\)，假设
\[
             MS^2H/r^3=o(1),\qquad Sd=o(1),\qquad
                        S e\sqrt{r/M}=o(1).                   \tag{C5}
\]
由 C4 和指数 Markov，任一固定 \(b>0\) 下
\[
 \Pr\{\#\{x:\sin\phi_x\ge M/S\}\ge bV\}
                          \le\exp[-c_b V/(M^2S^2)] .
\]
确实 C4 右端是 \(o(V/(M^2 S^2))\)。取 HT11 的 \(D=r\)。其余三轴长均超过 \(4D\)。每个块的任意列与基列之间至多沿三轴各移 \(D\) 步。R10 的宽度可达 \(D\)，长边是目标整圈 \(M\)，故以无源原律除 \(C\exp(-c\beta e^2)\) 的例外，块内角正弦的总振幅至多 \(Ce\sqrt{DM}=o(M/S)\)。只对单块的多项式项求并。基列过 \(2M/S\) 时整块过 \(M/S\)，沿 DA53 原圆复制 \(K\) 次得到至少 \(4^{-3}\) 的过阈顶点。\(V/K\ge c M D^3\)，故
\[
 \Pr\{\sin\phi_x>2 M/S\}
 \ \le\ C\exp(-c\beta e^2)+\exp[-c r^3/(MS^2)] .               \tag{C6}
\]
于是 \(\|\operatorname{Ad}H_x-I\|_p\le C_p M/S\) 对任意固定阶成立。C5 的对数余量足以吸收任意预给的多项式，以下还留有严格幂次。

## 4　唯一重轴的散度与时间平均

只需在 \(\nu=\log n_0/\log\beta\in(1/34,3/64]\) 时使用本节，因为 \(3/64>1/22\)，更大的子列用 Shape。以下取实际 \(M=n=n_0\)，\(R=\lfloor\beta^{3/25}\rfloor\)，故 \(M\ll R\ll n_1,N\)。第二短轴不在移格支撑内。沿 A3 取
\[
 Q=1+R/M,\qquad T=R^{-2}Q^{1/2},\qquad
 \varepsilon=\beta^{-1/2},\qquad
 \mu=M^{-2}+\varepsilon(R^2+M^{3/2}+QM).
\]
这里 \(Q\) 恢复用作提升重数。E7 的单片平方系数和为 \(O(Q R^{-5})\)，E24 最终为 \(O(Q/(S R^4))\)。E12 在唯一短轴用 C6。以下两点另算，因为 \(R/M^3\) 可以增长。

**散度。** E9 的恒等式不变，改用
\[
         |D_0^\alpha|\le C M^{-1}\log(2R),\qquad
         |D_1^\alpha|\le C M^{-2}.                           \tag{C7}
\]
半径 \(t\asymp1+|z|_\infty\) 的二幂壳只有 \(t\gtrsim M\) 可非零。树路读到该原边要求最后两旁观坐标是相应周期的倍数，因为 \(u_j\) 只在时间 \(x\) 与借道 \(y\) 方向非零。若短轴为 \(y\)，两旁观坐标皆零，候选标签数至多 \(Ct^2\)，每路读数至多 \(C(1+t/M)\)。若短轴为旁观方向，则候选标签数至多 \(Ct^2(1+t/M)\)，而 \(x,y\) 边各只读至多一次。含逆读后仍有整周后缀的情况。乘 \(Ct^{-3-j}\) 后一壳至多 \(C t^{-j}/M\)，给 C7。E14 的时间直线和上端改按一维移格，最近项外至多 \(C\sum_{k\ge1}(kM)^{-2}\)，故 E18 仍成立。

**树路平均。** 在同一壳上记时间坐标为 \(x\)。定义
\[
 B(t,x)=1+(1+t/M)(1+|x|)^{-2}.
\]
则
\[
 |\lambda_{0,g}|+\|\Lambda_{0,g}\|\le C B(t,x),\qquad
 \|\Lambda_{0,g}-\lambda_{0,g}I\|_p\le C_p B(t,x)R/S.          \tag{C8}
\]
单边项和时间前段已由 E14 及上段控制。树路余下仅 \(y\) 段有插色。若短轴为 \(y\)，任一余数在此段出现至多 \(C(1+t/M)\) 次，沿全部 \(y\) 求和后 \((1+|x|+|y|)^{-3}\) 给 \(C(1+|x|)^{-2}\)。若短轴为旁观方向，\(y\) 段上的移格求和至多 \(C\sum_{k\in\mathbb Z}(1+|x|+|k|M)^{-2}\le C'\)。邻近端点的时间可差一，常数吸收。再用 E12 即得矩阵误差。

E21 的头两组导数在每个标签上分别有 \(|du_1|t\)、\(|u_1|\) 的系数，均至多 \(Ct^{-4}\)。固定时间且在此壳内至多 \(Ct^3\) 项，而 \(\sum_{|x|\le Ct}B(t,x)\le C't\)。所以这两处原先的 \(Q(\mu+R/S)\log(2R)\) 可换为
\[
                       C(\mu+R/S)\log(2R).                     \tag{C9}
\]
这里取确定标量部分时先用 E19，其余部分用 E5 和 C8。E15 的非线性余项依旧用 \(O_p(\varepsilon Q t)\)。E21 第三组导数照 T14 卷积。E19、E25 采用 \(\lfloor M/128\rfloor\) 内的无重复半径，其余估计原样。

## 5　幂次与回接

令 \(w=(\nu-1/34)/8,\ \zeta=w/20\)。按 \(\beta\) 指数取
\[
 \begin{aligned}
 [R]&=a=3/25,\quad [S]=z=1/2-4\nu+3w,\qquad
 [r]=[D]=h=(\nu+2z)/3+w=1/3-7\nu/3+3w,\\
 [e]&=-1/2+\zeta,\quad
 [k]=[e]+(h-\nu)/2,\qquad [d]=-1/2+(h-\nu)/2+6\zeta .
 \end{aligned}                                                  \tag{C10}
\]
则 \(\nu<a<h<9/34<1/3,\ h<z\)。由 T2 有 \(B\le CH,\ J=Hr/M\)。S4、S11、C3–5 的关键幂次如下
\[
 \begin{array}{c|c}
 \text{量}&\text{上端指数}\\ \hline
 r d&-4\nu+9w/2+6\zeta\\
 v/\beta&-6\nu+9w\\
 v d^2BJ/\beta&-2+5h-\nu+12\zeta\\
 M^4/\beta&4\nu-1\\
 MS^2/r^3&-3w\\
 Sd&1/6-17\nu/3+9w/2+6\zeta .
 \end{array}
\]
均略对数。\(S e\sqrt{r/M}\) 比 \(Sd\) 少 \(5\zeta\) 次幂，\(S d=o(1)\) 在此区间最短端靠 \(w>0\) 保证。\(JH/\beta\)、\(r^2 B/\beta\)、\(r\sqrt{B/\beta}\,H\)、\(\beta v/L\) 也都按严格负幂趋零。于是 C6 适用。

在投影侧，
\[
 [T^2/(R\varepsilon)]=1/2-4a-\nu,\quad
 [1/(S M^4\varepsilon)]=-3w,\quad
 [QR/S]=2a-\nu-z,\quad [R/M^5]=a-5\nu .
\]
这些及 \(\varepsilon R^2/T\)、\(RT\)、\(\varepsilon Q R^2\) 的指数均至多 \(-w\)。C7、C9 使 E9、E14 和 E21 不再要求 \(R/M^3=o(1)\)。用 E17、E23 的固定面求和、E24 的单重轴估计、E25 的原支撑投影，E3 的上端仍是 \(C_p\varepsilon\beta^{-w}\log(2\beta)\)。按 Support §3–4 拼合得 C1，\(N/\beta\) 有界的子列用原来的固定段三角。

**限制与复算。** 在 \(M\asymp\beta^{1/34}\) 处，E17 的绝对值要求 \(S\gg\beta^{1/2}M^{-4}\)，而 C5 要求 \(r^3\gg M S^2\) 和 \(r\ll\beta M/S^2\)。合并会要求 \(S^8\ll\beta^3 M^2\)，恰失去余量。此处没有给端点结论或必要条件。由本目录运行 `python3 -IB magnetic.py` 复算端点的幂次、散度计数和树路时间和，脚本不验证 Wilson 积分。
