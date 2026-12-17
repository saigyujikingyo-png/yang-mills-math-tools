# 原 Wilson 圆上的离散充分条件

本页采用同一原提取的相容第二层实表、原相及回传前提。具体沿用
[第 85 轮 PRESSURE](../../2026-12-12/physical-thermal85/PRESSURE.md)、
[第 88 轮 CUBIC](../../2026-12-13/physical-scale88/CUBIC.md)
和 [第 93 轮 BOXES](../../2026-12-13/physical-cold93/BOXES.md) 的纸面输入。
本页新条件只查离散尺度，无须在各尺度间积分热曲率。尚未证明四维原作用满足此条件。

## 1　十五种普通圆

固定 \(q=16,u_0>0,\ u_n=q^n u_0\)。令
\[
 f_n(\mathbf z)=\log Z(u_n\mathbf z),\quad
 F_n=f_n(\mathbf1),\quad b_n=u_n^4P(\infty,u_n,u_n,u_n).
\]
\(Z\) 减掉共同的全无限四体积压强。\(K(t;\mathbf L)\) 另除普通首指数，计全重数及所有扇区。
对三元组 \(i+j+k=3\)，\(\mathbf l_{ijk}\) 是 \(i,j,k\) 根长度分别为 \(1,q,q^2\) 的空间倍率。
写 \(z_{ijk}(r)=f_n(r,\mathbf l_{ijk})\)，下标 \(n\) 暂省。定义
\[
 C_{ijk}(n)=\frac{z_{ijk}(q^2)-(q+1)z_{ijk}(q)+q z_{ijk}(1)}{q-1},
 \qquad D_n=\max_{i+j+k=3} C_{ijk}(n),\qquad
 H_N=\sum_{n=0}^{N-1}D_n .                                         \tag{19}
\]
时间凸性给各 \(C\ge0\)，所有一次项及常数项消去。按四轴置换去重只需十五种普通盒。
也可在相同裸参数下先算有限格原配分的这些差，逐个固定 \(N\) 取原极限。

令 \(a_*=1474/3375\)。有条件定理
\[
 \boxed{\quad
     \liminf_{N\to\infty}\frac{H_N}{\log N}<
          \frac1{19a_*}=\frac{3375}{28006}
     \quad\Longrightarrow\quad
     \begin{array}{c}
        \text{有第 88 轮 (49) 的严格有限初值，}\\
        \inf_\xi\Delta_\xi>0 .
     \end{array}\quad}                                            \tag{20}
\]
第 5 节同时给对数时间的原盒严格次立方幂。
公式 (20) 的分母是**离散尺度个数的对数**。
特别，\(D_n=o(1/n)\) 已足够。相邻尺度间没有放入额外形状的待验条件。

## 2　先排除线性外推的末端

在离散点用 [BOXES (X2)](../../2026-12-13/physical-cold93/BOXES.md)，
因其中的四个正权之和 \(a_*<1\)，有
\[
             b_n\le F_n/120 + D_n/10 .
\]
另由 [第 91 轮 KINETIC (53)](../../2026-12-13/physical-pressure91/KINETIC.md)
在 \(x=\log(u/u_0)\) 上写 \(b(x)=u^4P(\infty,u,u,u)\)，则
\(b(x+s)\le(3e^{2s}-3+e^{-2s})b(x)\) 对 \(s\ge0\) 成立。
这一步仅用 (P3) 逐轴比较。普通立方对数配分满足 \(F'(x)\le4 b(x)\)，因为各轴
的导数为首指数减非负热能。因此
\[
 F_{n+1}\le F_n+6q^2 b_n\le14F_n+154D_n,\qquad
 F_N\le14^N(F_0+11H_N).                                           \tag{21}
\]
\(14<16\) 是以下只沿离散尺度外推所需的余量。这里没有把 \(D_n\) 的点值代替一个区间的积分。

## 3　线性外推只向后读有限段

在一根轴记 \(T_r\) 为取值算子，定义
\[
 P_z=\frac{(q-z)T_1+(z-1)T_q}{q-1},\qquad
 S_z=\frac{(q-z/q)T_q+(z/q-1)T_{q^2}}{q-1}.
\]
对 \(0\le z\le q\)，两者系数一范数均至多 \(17/15\)，并有
\[
 P_z-S_z=(1-z/q)\frac{T_{q^2}-(q+1)T_q+q T_1}{q-1}.
\]
写 \(E_n(\mathbf z)=(\bigotimes_i P_{z_i})f_n,\ \Pi_n=E_n(\mathbf0)\)，则
\(L_n(\mathbf z)=E_n(\mathbf z)-E_{n+1}(\mathbf z/q)\)
是把四个 \(P\) 逐个换成 \(S\) 的差。右端每项均有一根轴上的 \(C\)。
在 \(\mathbf0\) 处直接展开，得到
\[
 \Pi_{n+1}-\Pi_n
 =\frac{256 C_{201}+480 C_{111}+737 C_{021}+C_{003}
 -4096 C_{300}-3328 C_{210}-3632 C_{120}-3855 C_{030}
 -16 C_{102}-47 C_{012}}{3375}
 \le a_*D_n .                                                     \tag{22}
\]
用 \(z_i=0\) 只是在两个正长度之间算外推系数。没有在零长度取热迹。

还可按上述逐轴替换给
\[
 |L_n(\mathbf z)-L_n(\mathbf0)|
       \le 16D_n\|\mathbf z\|_\infty \quad(0\le z_i\le q).
\]
实际上四项中每项的 Lipschitz 常数至多
\((17/15)^3/q+3(2/15)(17/15)^2\) 乘 \(D_n\)。
终端的 \(f_N\) 在四根轴只取 \(1,q\) 时介于 \(0,q^4 F_N\) 之间，因压强逐轴单调。
故 \(E_N\) 的 Lipschitz 常数至多 \(4(2/15)(17/15)^3q^4 F_N\)。
从 \(n\) 到 \(N\) 望远镜求和，得到
\[
 \sup_{\mathbf z\in[0,q]^4}|E_n(\mathbf z)-\Pi_n|
 \le B_n:=16q\sum_{j=n}^{N-1} q^{n-j}D_j+C_q q^{n-N}F_N.           \tag{23}
\]
对 \(n\le N/32\)，第二项由 (21) 为 \(O_q((14^{32}/16^{31})^{N/32}(F_0+11H_N))\)。
第一项在这些 \(n\) 上的和为 \(O_q(H_N)\)。

取达到 (20) 严格余量的无界列 \(N\)，固定 \(0<\sigma<1/19\) 使
\(a_*H_N\le\sigma\log N\)。由 (23) 在 \(N/64\le n\le N/32\) 中可取一处
\[
 \begin{split}
 B_n+D_n&=O((1+\log N)/N),\\
 F_n&\le \Pi_0+\sigma\log N+B_n,\\
 |z_{300}(q)-z_{300}(1)|&\le 2 B_n .
 \end{split}                                                      \tag{24}
\]
后两项用 (22) 以及 \(P_1=T_1,\ P_q=T_q\)。常数可依表及 \(u_0\)。

## 4　用一份真空重数恢复首指数

空间为 \(u_n^3\)，记 \(w_i=qu_n E_i\)，\(K=\sum_i e^{-w_i}\)，
\(M=K^{-1}\sum_i w_i e^{-w_i}\)，\(z=z_{300}\)。
则 \(K\le e^{F_n}\)，\(z'(q)=b_n-M/q\)。由凸性，
\[
 \begin{split}
 0\le\Phi
    &=z(q^2)-z(q)-(q^2-q)z'(q)\le(q-1)C_{300}(n),\\
 b_n&\le \frac{M}{q}+\frac{z(q)-z(1)}{q-1}
                                   +\frac{C_{300}(n)}q .
 \end{split}
\]
在热概率 \(e^{-w_i}/K\) 下，
\(e^\Phi=\mathbb E e^{(q-1)(M-w_i)}\)。
先减去期望为一的线性 Taylor 多项式，再只留一份真空，得
\[
        e^\Phi-1\ge (q-1)^2 M^2/(2K).
\]
代入 (24)，有
\[
   K\le O(N^\sigma),\qquad b_n\le N^{-(1-\sigma)/2+o(1)} .        \tag{25}
\]
选 \(3\sigma<d<(1-\sigma)/6\)，令 \(m=N^d\)。同一表的
[伸盒 (20)](../../2026-12-13/physical-seed89/THREE.md)
给出
\[
 \log K(u_n;(m u_n)^3)
       \le F_n+(m^3-1)b_n \le \sigma\log N+O(1).
\]
于是 \(m\ge65536 K(u_n;(m u_n)^3)^3\) 在列上最终成立。
只选其中**一只**充分大的有限盒，即得 [CUBIC (53)–(54)](../../2026-12-13/physical-scale88/CUBIC.md)
的严格初值，继而得 (20)。上述 \(K\) 与最后长空间的 \(K\) 各用自己的普通首指数。

## 5　严格次立方幂如何回到原盒

给出一个只用 (49) 的传递，避免从相内正隙反向推测热秩。
记初值为 \(T_0,k\)，令 \(h=k+1,\ g=16h/T_0\)。
按 [CUBIC 第 2 节](../../2026-12-13/physical-scale88/CUBIC.md)，
在逼近该第二层表的原盒列上，充分靠后的第一层表都享有同一严格初值。
逐表应用 (49) 后，对所有 \(T_j=2^jT_0,\ L\in[T_j,8T_j]\)，有
\[
           K(T_j;L^3)\le h,\qquad E_{k+1}(L^3)\ge g .
\]
故 \(L\ge T_0\) 时后一式全程有效。不要求各原盒的首 \(k\) 根相同。

取 \(M_*=2h\)，选 \(a>0\) 使 \(e^{-ga}M_*^{27}\le M_*-k\)。
固定足够大的二幂倍 \(T_*=2^{j_*}T_0\)，令 \(L_*=4T_*\ge4a\)。
归纳于 \(L\in[2^i L_*,2^{i+1}L_*]\)，时长 \(s_i=T_*+ia\) 有 \(K(s_i;L^3)\le M_*\)。
起点直接成立。因 \(s_i\le 2^i L_*/2\)，
[第 85 轮 RECTANGLES (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md)
使三轴各加倍的对数迹最多乘 \(27\)，再加 \(a\) 时长后用第 \(k+1\) 根下端即得下一步。
所以某个有限 \(C_*>0\) 对这些表统一给
\[
                       K(C_*\log L;L^3)\le M_*\qquad(L\gg1).
\]
给任意 \(C_0>0\)，取 \(L=R^{\min(1/2,C_0/(2C_*))}\)，再用 (X2)
在 \(t=C_0\log R+o(\log R)\) 将三轴从 \(L\) 伸到 \(R\)，得到
\[
 \boxed{\quad
 \log K(t;R^3)\le O(R^{3-\delta}),\qquad
        \delta=3\min\{1/2,C_0/(2C_*)\}>0 .
 \quad}                                                          \tag{26}
\]
先在各张第一层表上走完有限次伸盒，再在固定的原盒上沿相应细化取极限。
有余量时同一上端放大常数可用于该列任意深的所选原格。
这里不要求 \(R\) 与格距有共同速率，也未从一张第二层表推及没有逼近它的另一列。
