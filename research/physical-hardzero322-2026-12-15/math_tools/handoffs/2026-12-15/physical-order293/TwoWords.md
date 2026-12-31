# 两条确定次序的原路，最坏外场与完整联合密度

本页用 [S1](Single.md) 的同一份普通四维基本表示 \(SU(2)\) Wilson 原场。每纵步的 \(X_1,X_2,X_3\) 共用首尾，\(A=X_1X_2^{-1}, B=X_3X_2^{-1}\)，两种实际路径分别是
\(Y_+=ABX_2,\ Y_-=BAX_2\)。保留 \(X_2\) 与全部横路。对每个不同步，给出除 \(X_1,X_3\) 所在的两根纵键外的所有原场，所放开的键之间没有共面，且各只经一次。可用任意预定的不共面几何。读取期间的共同连接路不得重读这些私键。条件后 \(A,B\) 独立，分别有三球倾斜密度
\[
 A=aU,\quad B=bV,\qquad dP(U)\propto e^{t\operatorname{Re}U}dU,\quad
 dP(V)\propto e^{s\operatorname{Re}V}dV,\qquad 0\le t,s\le H=6\beta .
\]
\(a,b\) 是确定的单位四元数。TW1 的算子范数上端也可向更小的外部取条件平均。后文的奇异值次项与取等例只按保留全部非私键的细条件核陈述。极值的取等处是**外部全为单位元的连续条件核**，不主张该边界有正的原场概率。两条次序表可在看过这份共同外部后选，不能先看见两根私键。

沿整条管各用一张号序 \(\sigma,\tau\)，在 \(d\) 个纵步相异，实际输出是开矩阵 \(G_\sigma,G_\tau\)。允许只选**一枚**公平币决定整组用哪一张。与每步独立抛币的 S2 有不同答案。

## 1　最坏外场下的精确收缩

用 \(D_i\) 表最高权 \(i\ge0\) 的不可约酉表示，维数 \(N_i=i+1\)，\(c_i=i(i+2)\)。\(r_i(t)=I_{i+1}(t)/I_1(t)\)，取连续端值。由 [C3](Shared.md)，\(E D_i(U)=r_i(t)I\)。置
\[
 a_i(t,s)=\frac1{N_i}E\chi_i(VUV^{-1}U^{-1}),\qquad a_i=a_i(H,H),
 \quad a_0=1.
\]
则 \(0\le a_i(t,s)\le a_i\)。不依赖实际几何的界是
\[
\begin{split}
 \left\|E[D_i(G_\sigma)\otimes\overline{D_j(G_\tau)}\mid\mathrm{外}]\right\|
 &\le\left(\min\{r_{|i-j|}(H),\sqrt{a_i a_j}\}\right)^d,\\
 \left\|E[D_i(G_\sigma G_\tau^{-1})\mid\mathrm{外}]\right\|_{\rm HS}
 &\le\sqrt{N_i}\,a_i^d .
\end{split}                                                       \tag{TW1}
\]
第二行对每个 \(i\) 可同时取等，第一行 \(i=j\) 时也可。特别
\[
 \left|E[\operatorname{Re}(G_\sigma G_\tau^{-1})\mid\mathrm{外}]\right|
 \le a_1^d,\qquad
 a_1=1-12\left(\frac{I_2(H)}{H I_1(H)}\right)^2 .                 \tag{TW2}
\]
若只抛一次币平均两条路，其平均矩阵的平方范数在再取外部条件平均后至多 \((1+a_1^d)/2\)。这个上端随 \(d\) 趋无穷留 \(1/2\)。若读两路的相对半迹则无此地板。

### 两次开方的证明

先看一步不同号。对张量槽取 \(D_i\otimes\overline{D_j}\)。令
\[
 F=E_U[D_i(U)\otimes\overline{D_j(U)}]
   =\sum_{l=|i-j|,\,|i-j|+2,\dots,i+j}r_l(t)\Pi_l .
\]
后式来自两槽的 \(SU(2)\) 角动量分解和中心律。\(r_l(t)\) 逐 \(l\) 非增，逐正参数非减，因每一相邻 Bessel 比都是对应球坐标的倾斜均值，见 C3–4。于是 \(0\preceq F\preceq r_{|i-j|}(H) I\)。去掉共同右因子，给 \(B\) 后的一步期望为
\[
       [D_i(a)\otimes\overline{D_j(Ba)}]\,
       F [D_i(B)\otimes I].
\]
在 \(F^{1/2}\) 处对 \(B\) 和内积同时 Cauchy，范数平方由两个正矩阵的范数积上控。把两侧固定酉因子去掉，利用 \(F\) 与同步旋转对易及 \(V\overset d=V^{-1}\)，两项均酉等价于
\[
 T_{ij}=E_{V,U} D_i(VUV^{-1})\otimes\overline{D_j(U)}.              \tag{TW3}
\]
具体说，在第一个槽共轭 \(B^{-1}\) 的一项可先用同步旋转把共轭送至第二槽的 \(B\)，再去掉 \(b\)。另一项先去掉同步 \(a\) 和第二槽 \(b\)，再由 \(V^{-1}\) 与 \(V\) 同律。这个步骤不要求 \(a,b\) 对易。

把 TW3 视为从 \(N_i\times N_j\) 矩阵到自身的映射。对 \(U\) 固定实部 \(\cos\theta\)，虚轴 \(\omega\) 按均匀球面。用实正交归一球谐展开
\[
 D_i(\cos\theta+\sin\theta\,\omega)
             =\sum_{l=0}^i\sum_m D_{i,lm}(\theta)Y_{lm}(\omega).
\]
有限性由第 \(i\) 对称幂的次数。\(V\) 转轴后的 \(l\) 次乘子是 \(r_{2l}(s)\)，所以
\[
 T_{ij}(Z)=E_\theta\sum_{l,m} r_{2l}(s)
                     D_{i,lm}(\theta)Z D_{j,lm}(\theta)^* .
\]
左右两组列的平方和（各自先乘共轭转置）均为标量阵 \(a_i(t,s)I,a_j(t,s)I\)。理由是角阶内求和与同步共轭对易，迹除维数给交换子角色。换作各自先乘共轭转置再乘原矩阵也相同。于是对测试矩阵 \(W\) 在
\(\operatorname{Tr} W^*D_{i,lm}ZD_{j,lm}^*\)
中配 \(D_{i,lm}^* W\) 与 \(ZD_{j,lm}^*\)，Cauchy 给
\(\|T_{ij}\|_{\rm HS\to HS}\le\sqrt{a_i(t,s)a_j(t,s)}\)。
此表示还给出
\[
 a_i(t,s)=\sum_{l=0}^i p_l(t)\, r_{2l}(s),\quad
 p_l(t)=N_i^{-1} E_\theta\sum_m\|D_{i,lm}(\theta)\|_{\rm HS}^2,\quad
 \sum_l p_l(t)=1 .                                                \tag{TW4}
\]
故它非负，关于 \(s\) 单调。交换子取逆保角色，\(a_i(t,s)=a_i(s,t)\)，故对 \(t\) 亦单调。忽略第二次 Cauchy 会漏掉两种次序共有的单态。

按条件独立将所有步相乘。共用步和接路只贡献酉因子，反向号序交换两槽即可。第二行用向量化的单位矩阵作输入。全单位外部下，各不同步条件核在此方向恰乘 \(a_i\)，共用步也固定此向量。TW2 用 S1 的叉积和各虚坐标二阶矩 \(\alpha(H)\) 即得。

## 2　统一处理大自旋尾

以下 \(B_0=1+H,\ H=6\beta\)。存在绝对 \(c,C>0\) 使 \(i\ge1\) 时
\[
 \boxed{\qquad
 a_i\le\min\left\{\exp\left[-c\min\{c_i/B_0^2,1\}\right],
                          C B_0/N_i\right\} .
 \qquad}                                                         \tag{TW5}
\]
固定 \(i\) 另有
\[
 a_i=1-4c_i\alpha(H)^2+O_i(B_0^{-4}),\qquad
 \alpha(H)=I_2(H)/(H I_1(H))\sim 1/H .                            \tag{TW6}
\]

取两只独立的中心球角 \(\theta,\psi\in[0,\pi]\)，夹轴余弦 \(u\) 在 \([-1,1]\) 均匀且独立。用 S1，
\[
   l=\sin^2\theta\,\sin^2\psi(1-u^2),\qquad
       \cos\gamma=1-2l
\]
给交换子角 \(\gamma\)。球角密度正比于 \(e^{-H(1-\cos\theta)}\sin^2\theta\)。归一积分与 \(B_0^{-3/2}\) 同阶，直接在 \([0,\pi]\) 以 \(1-\cos\theta\asymp\theta^2\) 夹住积分。因而两角在 \([1/(5\sqrt{B_0}),2/(5\sqrt{B_0})]\) 且 \(|u|\le1/2\) 的概率一致正，此时 \(c/B_0\le\gamma\le C/B_0\) 且 \(\gamma\le\pi/2\)。在 \(0\le\gamma\le\pi/2\)，
\[
 1-\chi_i(\gamma)/N_i\ge c\min(c_i\gamma^2,1).
\]
确实 \(N_i\gamma\le\pi\) 时按权 \(i,i-2,\dots,-i\) 平均 \(1-\cos(k\gamma)\ge2k^2\gamma^2/\pi^2\)，权平方均值 \(c_i/3\)。其余用 \(1/(N_i\sin\gamma)\le1/2\)。这给 TW5 首项。

尾部用 \(\sin\gamma=2\sqrt{l(1-l)}\) 及 \(1-l\ge\max(u^2,\cos^2\theta)\)。因此
\[
 E\,(\sin\gamma)^{-1}
 \le \tfrac12 E(\sin\psi)^{-1}\cdot
 E[(\sin\theta)^{-1}|\cos\theta|^{-1/2}]\cdot
 E[|u|^{-1/2}(1-u^2)^{-1/2}]
 \le C B_0.
\]
两个球角积分各至多 \(C\sqrt{B_0}\)。可按 \(\theta=\pi/4\) 分开，远部用指数小和 \(|\cos\theta|^{-1/2}\) 可积性。角色公式即给 TW5 第二项。固定 \(i\)，将归一角色作为 \(1-2l\) 的多项式，在 \(l=0\) 展开得到
\(1-(2c_i/3)l+O_i(l^2)\)。\(E l=6\alpha(H)^2,\ E l^2=O(B_0^{-4})\)，给出 TW6。

## 3　没有额外对数的最坏外场时间

设 \(f_{\sigma\tau}\) 是相对和乐 \(G_\sigma G_\tau^{-1}\) 的 Haar 密度，\(g_{\sigma\tau}\) 为两路输出的联合 Haar 密度，都给前述共同外部。设
\(t_H=4d/H^2=d/(9\beta^2)\)（\(\beta>0\)）。在单位三球记
\[
             k_t(x)=1+\sum_{i\ge1} N_i e^{-t c_i}\chi_i(x).
\]
则

* \(d\ge4\) 时 \(\|f_{\sigma\tau}-1\|_\infty\le\sum_{i\ge1}N_i^2 a_i^d\)，全单位外部对每一组预定号序均在 \(1\in SU(2)\) 取等。对含 \(d=0\) 的碰撞不能使用密度。
* \(d\ge C B_0^2\) 时
\[
     \|f_{\sigma\tau}-1\|_\infty+
        \|g_{\sigma\tau}-1\|_\infty\le C e^{-c d/B_0^2}.            \tag{TW7}
\]
* 若 \(\beta\to\infty,\ t_H\to t\in(0,\infty)\)，则
\[
 \boxed{\quad
 \sup_{\rm 外}\|g_{\sigma\tau}-1\|_\infty
 =\sup_{\rm 外}\|f_{\sigma\tau}-1\|_\infty+o(1)
 = k_t(1)-1+o(1).
 \quad}                                                            \tag{TW8}
\]
  在全单位外部更有 \(g_{\sigma\tau}(x,y)\to k_t(xy^{-1})\) 一致成立。没有把这一特殊边界的极限当作原场的典型极限。若 \(d/H^2\to0\)，TW2 取等时相对半迹趋于一，故最坏外部甚至不能在弱意义下趋 Haar。对 \(d/H^2\to\infty\)，可进一步以最低非平凡表示的贡献 \(4a_1^d\) 作为 TW7 相对密度的尖锐首项，见下文。

**证明。** TW1 与酉测试矩阵的 HS 范数给相对密度展开，每一项至多 \(N_i^2 a_i^d\)。全单位外部时相对 Fourier 块等于 \(a_i^d I\)，故在单位元同时取等。对两路联合展开，粗界为
\[
             \sum_{i+j>0} N_i^2 N_j^2(a_i a_j)^{d/2}.             \tag{TW9}
\]
当 \(d>6\) 可绝对求和。取单列 \(\sum_{i\ge1}N_i^2a_i^{d/2}\)，在 \(N_i\le B_0\) 用第一段高斯尾，在 \(B_0<N_i\le M B_0\) 用 \(O((MB_0)^3 e^{-cd})\)，更后用 \(CB_0/N_i\) 及 \(M>2C+2\) 求和，得 \(O((MB_0)^3 2^{-d/2})\)。取 \(d\ge C B_0^2\) 即证 TW7，并给出 \(d\ge c_0B_0^2,\ B_0\to\infty\) 时的统一可截尾性，常数可依固定 \(c_0>0\)。这些估计用标准紧群 Fourier 正交和完备性，因绝对收敛直接产生连续密度。

为了不在联合上界里多付一个维数，记 \(T_i^{(d)}\) 为 \(i,i\) 联合 Fourier 块。每一不同步先给 \(B\) 后，奇异值前两项和至多 \(1+r_2(H)\)，因为 \(i\otimes\bar i\) 的零权表示只出现一次。这里零权表示指总自旋零的不可约分量。对 \(B\) 平均仍成立，直接用最大两套酉标架的配对和上确界。故每步的二次外幂范数至多 \(b^2\)，其中
\[
              b=(1+r_2(H))/2=1-2\alpha(H).
\]
末式由 \(E(\operatorname{Re}U)^2=1-3\alpha(H)\) 代入二阶归一角色得。于是
\[
 s_2(T_i^{(d)})\le b^d,\qquad
 \|T_i^{(d)}\|_1\le a_i^d+(N_i^2-1)b^d.                         \tag{TW10}
\]
第一项用 \(s_2^2\le s_1s_2\)，\(\|\cdot\|_1\) 指核范数。\(i\ne j\) 时 TW1 给 \(r_1(H)^d\)，其中 \(r_1(H)=1-(3+o(1))/(2H)\)。可用球角密度换变量 \(\theta\sqrt H\) 后由支配收敛核定该系数。故固定角阶下只有 TW10 的首项可留，TW6 给 \(a_i^d\to e^{-tc_i}\)。在全单位外部，单位矩阵的归一向量是各步共同左右奇异向量，投影对应的角色恰为 \(\chi_i(xy^{-1})/N_i\)。结合 TW9 截尾和相对密度的下端即得 TW8。

最后，\(\beta\to\infty,\ d/H^2\to\infty\) 时，两种最坏一致距离各为
\[
                             4a_1^d(1+o(1)).                     \tag{TW11}
\]
对任意固定有限个其余块用 TW1 中 \(r_1\)、TW10 及 TW6，\(c_i>c_1\) 对所有 \(i\ge2\) 成立。整批尾项在 TW9 先选固定 \(i_0\) 足够大使 TW5 的首段指数超过 \(20d/H^2\)，其余两段的指数为 \(cd\)。比较 \(a_1^d=\exp[-(12+o(1))d/H^2]\) 即可。不能在 \(d/H^2\) 无上端时用 \(e^{-12d/H^2}\) 直接作等价量。

**几何。** 例如一张全正、一张全负，整条纵段首尾各完成一次相对测量。结果只需每步两根可放开的原纵键，保留所有中间片和第三根纵键。沿 \(\beta=O(\log(1/a_{\rm lat}))\) 的裸轨迹，任意固定正物理距离便能容纳 \(d\gg\beta^2\) 次改序。附带一个值已知的共同接头不影响结论。两条路若在一个很长的中间区间完全同序，且其余读数也只给有界个不同步，不能按中间长度再多算指数。共用步在给原场后只是共同的酉矩阵。

**物理边界。** 交换群带电字符在同一原场上有 \(G_\sigma=G_\tau\)，故相对半迹恒一，即使三份 Maxwell 独立也一样。新估计使用的分裂是两路相对和乐，横向共轭非交换和纯 Wilson 共面结构都实际进入证明。没有给任一指定相中性标量的反射平方衰减。
