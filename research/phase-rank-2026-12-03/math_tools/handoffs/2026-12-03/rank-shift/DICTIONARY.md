# 将序号检验写成原对径片的平方逼近

## 一个非负的变分目标

沿用 [RANK](RANK.md) 的 \(p_i,\gamma,M,Q\)。固定正整数 h，令 \(r=2h\)。取
\[
 D_r(t)=\sum_i\min(1,(p_i/t)^r),\qquad
 \mathfrak C_r(M,Q)=\int_0^\infty
     \min\{D_r(t),D_r(t/Q)/M\}\,dt .
\]
因 \(D_r\ge N\)，这给 (5) 的上端。总面积 \(\int D_r=r/(r-1)\)，所以独立于场维数。对任何 \(t>0\) 有
\[
 D_r(t)=\inf_{D\ {\rm finite\ rank}}
       \{\operatorname{rank}D+t^{-r}\|\gamma^h-D\|_{\rm HS}^2\}.         \tag{6}
\]
确实，对任一列空间，最佳逼近为正交投影。秩不超过 k 时投影得到的平方能量至多为前 k 个 \(p_i^{2h}\) 之和，在本征空间取等。逐项取小即得 (6)。

**反向逼近。** 已知某 \(E_0>0,\ M_0\le P^{b+o(1)}\) 的 (1) 为小量。对每个 \(0<E<(1-1/r)E_0\)，可保持同一增长幂，使 \(\mathfrak C_r(M,e^{PE})\to0\)。先放大 \(M_0\) 至发散，选 \(E' \in(rE/(r-1),E_0)\)，置 \(Q'=e^{PE'}\)。对任意 \(L\ge1\)，有
\[
 \mathfrak C_r(M,Q)\le L L_{M,E'}
       +\frac{1+Q^r/(M Q'^{r-1})}{(r-1)L^{r-1}} .                      \tag{7}
\]
第一项将两数分别截在 \(p_i\ge t/L,\ p_i\ge t/(LQ')\)，取小并换元。其余每个 i 的两项分别从 \(Lp_i,LQ'p_i\) 开始对 \(t^{-r}\) 积分。由 (5) 先令 P 增大再令固定 L 增大即可。故只要以某个正阈值为目标，**取 h=1 就够判断是否存在这样的判据**。增大固定 h 适合减少能量损失。此处的等价限于序号判据，尚未从物理谱隙反推该判据。

## 一张普通圆上的实核

令 x 是原 N 圆的一张空间片，\(\rho\) 为片边缘。按[第 265 阶段的记号](../face-library/LIBRARY.md)，
\[
 J(x,y)=K_{N/2}(x,y)^2/Z_P,\quad
 f_x(y)=\sqrt{J(x,y)/\rho(x)},\quad
 A(x,x')=\langle f_x,f_{x'}\rangle .
\]
坐标密度以概率 Haar 为参考，K 的下标在此按格步计。由 Gauss 投影、核对称性与复合，\(A(x,x')=K_N(x,x')/[Z_P\sqrt{\rho(x)\rho(x')}]\)。于是 \(L^2(\rho)\) 上的核 A 与 Haar 上的 \(\gamma\) 酉等价。\(A^h\) 用 \(h-1\) 个独立中间片以 \(\rho\) 卷积。

选一批任意固定有限维试核 \(D_i(x,y)=\sum_{j=1}^{k_i} u_{ij}(x)v_{ij}(y)\)，允许随格和 P 变，加入零试核。令
\[
 R_i\ge E_{x,y\sim\rho\otimes\rho}|A^h(x,y)-D_i(x,y)|^2,\qquad
 U(t)=\min_i(k_i+R_i/t^r).
\]
不同试核可以用不同的特征空间。将 \(\mathfrak C\) 中两个 D 换成 U 即得可验证上端。用正的 t 划分成有限区间，在每段分别只选一条直线 \(u+v/t^r\)，第一或第二支均可，后一支用 \(u=k_i/M,\ v=Q^r R_i/M\)。区间 \([l,r']\) 花费
\[
    u(r'-l)+v(l^{1-r}-(r')^{1-r})/(r-1).
\]
最后无穷尾用零试核。零点附近必须另付真实尾，不能把正的固定误差积分到零。对任何 \(\delta>0\)，第一支的零端积分至多
\[
             \frac{r}{r-1}\sum_i \min(\delta,p_i)
            \ \le\ \frac r{r-1}(k\delta+\tau_k),
 \qquad \tau_k=\sum_{i>k}p_i .                                      \tag{8}
\]
按单个 \(p_i\) 直接积分即得。若 \(h=1\)，还可取 \(\tau_k\le E\|f_x-\widehat f_x\|^2\)，只需所有 \(\widehat f_x\) 在同一至多 k 维空间内。[参考片与有符号投影](../face-library/LIBRARY.md)给出原格上端。每个有限格可用有限逼近做到任意精度，实际成本可能很大。

核误差 R 有两种原场读法。对一个固定标签分组，\(D=E[A^h\mid\alpha(x),\alpha(y)]\) 的秩至多组数，误差等于同一标签对下两次独立重抽所得核差平方的一半。令 \(h=1\)，用 \(A=1-\sum_j\int\sqrt{a_jb_j}\,(1-r_j)\)，这里 \(a_j,b_j\) 为两钉扎的已读前缀密度，\(r_j\) 为下一弦的条件亲和度。该式是逐弦望远和。也可在两份独立内臂上各自用无偏整体读数，取残差交乘。训练 D 后须固定再读，两个独立外片不得改成同一热圆的对片。计算 R 时保留整和的交叉项。

只用同一 k 维的**片波函数**近似时，设 \(\Pi\) 为投影，\(D=\langle\Pi f_x,\Pi f_y\rangle\)，则 \(R=\operatorname{Tr}[(1-\Pi)\gamma(1-\Pi)]^2\)（此处 \(\gamma=\int f_x\otimes f_x\,d\rho\) 用 Haar 坐标）。故 \(R\le(E\|(1-\Pi)f_x\|^2)^2\)。若尾部由大量近正交方向组成，直接测交乘可以远优于这一上界。

## 检验费用及反例

* 多个相邻热圆的总迹可被大量轻微劈裂的热态支配。上端 (6) 可以在 t 轴不同区间换用不同秩，绝对秩无多项式上限。费用里保留 \(k_i\) 及相应区间宽度。
* 用全 \(p_i\) 的两端积分直接核对程序。取 \(p_i=1/D\) 共 D 态，则 \(\epsilon_{M,E}=\lfloor D/M\rfloor/D\)，而 \(\mathfrak C_2\) 与 D 无关。当 \(Q\ge\sqrt M\) 时后者为 \(2/\sqrt M\)，不是 1。把第一个入端当成“典型入端”可误判任意大的简并群。
* 在固定的 12³×6、\(\beta=2.299188\) 旧档，[原两张表](../corner-team/seed5-sources.md)同源，24 个根的旧上端仍是每弦目标的 20.911742 倍。它们没有提供整个 A 的两份独立差平方、任意等级 h 的多片配对或 (8) 的统一截断。本轮不借用该上端代替这些量。

(6) 用的是最小平方逼近。另一条可复核的联系是对角权 \(p_i^r/(p_i^r+t^r)\) 之和夹在 \(D_r(t)/2\) 与 \(D_r(t)\) 之间，有限矩阵下等于 L-ensemble \(L=(\gamma/t)^r\) 的预期点数。因为 \(\det(I+zL)\) 是所有主子式的生成函数，在 1 处取对数导数即得。参见 [Dereziński 等的随机投影工作](https://www.jmlr.org/papers/volume26/24-1906/24-1906.pdf#page=16)。无需用带噪声的亲和度矩阵抽行列式样本。

### 固定次数损失确实可能出现

令 \(p_1=1-1/P\)，其余总权 \(1/P\) 平分给 \(D=\lceil e^{PE_0}\rceil\) 个方向。充分大 P 有 \(\epsilon_{2,E_0}\le1/P\)。但当 \((1-1/r)E_0<E<E_0\)，对 \(1/4\le t\le1/2\)，有 \(D_r(t)\ge1\)，且
\[
  D_r(t/Q)/M\ \ge\ \frac{Q^r}{M P^r D^{r-1} t^r}\longrightarrow\infty
\]
对所有固定多项式上界的 M 成立。因而 \(\mathfrak C_r\ge1/4\)。这只限制固定 r 的平方逼近，直接的 (1) 仍能通过。

### 固定格距的原作用正对照

取 a=1，\(\beta=1/1024,\ N=P\)，四个周期相等且为偶数。按[热管上界](../../../../scalar/thermal_tube_cost.md)，因 \(128e(e^\beta-1)<352/1023<1/2\)，有
\(-\log\operatorname{Tr}\gamma^2\le\zeta=N^4 2^{-4N}/2\)。
故 \(p_1\ge\operatorname{Tr}\gamma^2\ge1-\zeta\)，尾权 \(\tau_1\le\zeta\)，最佳秩一平方残差至多 \(\zeta^2\)。取 \(Q=2^N,\ M=N^2,\ h=1\)。在 \(N\ge8\) 有 \(Q\zeta<1-\zeta\)，直接给 \(\epsilon\le\zeta\)。若只用试核费用，在 \([0,Q\zeta]\) 用 (8)，在 \([Q\zeta,\sqrt M]\) 用第二支 \([1+(Q\zeta/t)^2]/M\)，以后用零核 \(t^{-2}\)，得
\[
  \mathfrak C_2\le 2/\sqrt M+2(Q\zeta+\zeta)+Q\zeta/M .
\]
随附表格取更细的划分。试核只用存在的最优秩一残差上界，无须事前知道第一本征函数的坐标。此处格距未变，不能用于原细化族。
