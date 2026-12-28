# 真静荷的库仑差与长矩形

用 [FOREST](FOREST.md) 的原律与度量。令 \(\tau\) 为任一固定不可约酉表示，
\(C_\tau I=-\sum_a d\tau(E_a)^2\)，内积为归一实迹，基本 \(SU(2)\) 的 \(C_\tau=3\)。
\(g\) 为三维无限整数格正 Laplace 逆，\(g_3=g(0)\)。
空间三周期的最小值为 \(L\)，\(y-x=z\)，\(R=|z|_1\)。
设
\[
        R\longrightarrow\infty,\qquad R^3=o(\beta),\qquad R=o(L).
\]
两静荷首根能量 \(V_\beta=-\log(\lambda_c/\lambda)\) 用
[第 102 轮定义](../physical-relative102/STATIC.md)，两端表示取 \(\tau,\bar\tau\)。则
\[
 \boxed{\qquad
  \beta V_\beta(x,y)=C_\tau[g_3-g(z)]+o(1/R).\qquad}                \tag{8}
\]
若空间端路为坐标折路，\(R^3=o(\ell)\)，时间圆 \(n\ge\ell\) 或先取时间真空，
还有
\[
     -\frac{\beta}{\ell}\log W_\ell=C_\tau[g_3-g(z)]+o(1/R).       \tag{9}
\]
因 \(g(z)=(4\pi |z|_2)^{-1}+O(R^{-3})\)，沿坐标轴、同一只空间盒有
\[
     \beta R[V_\beta(2R)-V_\beta(R)]\ \longrightarrow\
                      C_\tau/(8\pi).                               \tag{10}
\]
(9) 的同一比值给相同结论。这里的精度足以消掉首项自能。没有固定物理间距下的结论。

## 1　只用到的自由核事实

在 \(\mathbb Z^d\)，\(d=3,4\)，以 \(G_d\) 为单位电导的正 Laplace 逆。
记 \(\langle u\rangle=1+|u|_2\)，任意 \(j\) 阶坐标差分满足
\[
 |\nabla^j G_d(u)|\le C_j\langle u\rangle^{2-d-j}.
\]
非零远点的首项为 \(((d-2)|S^{d-1}|)^{-1}|u|_2^{2-d}\)，误差 \(O(\langle u\rangle^{-d})\)。
可在 Fourier 空间对 \(1/(4\sum_i\sin^2(p_i/2))\) 切掉零点附近的
\(\chi(p)/|p|^2\)。剩余符号在半径 \(s\) 的二进环上，任意 \(k\) 阶导数
至多 \(C_k s^{-k}\)。带 \(j\) 阶差分的 Fourier 贡献由
\(C_{j,N}s^{d+j}(1+s|u|)^{-N}\) 支配。对主项同理把幂降二。
首项常数也可用 \(\int_0^\infty e^{-t|p|^2}\,dt\) 的欧氏热核积分，
平滑去掉高频只改远点的任意快衰减项。

三维立方 \(D=[-M,M]^3\) 的边集只取两端在盒内的边。写 \(H_N\) 为此图的 Laplace，
\(x=0,\ R\le M/4\)。取均值零解
\[
 h_N=H_N^\dagger(\delta_x-\delta_y),\qquad
 q_N=h_N(x)-h_N(y).
\]
有
\[
 |h_N(u)|\le C/(1+\min(|u-x|,|u-y|)),\qquad
 q_N=2(g_3-g(z))+O(M^{-1}).                                      \tag{11}
\]
逐轴作外侧半格的偶反射，得到周期 \(2(2M+1)\) 的环面上八份源对。
对任意盒中点，除了原源，其余像点至少相距 \(cM\)。
零均值周期核与自由核在最短代表上相差 \(O(M^{-1})\)。
为核对此式，连续时间的自由热核满足
\(p_t(u)\le C_A(1+t)^{-3/2}(1+|u|/\sqrt{1+t})^{-A}\)。
在 \(t\ge1\) 对 \(e^{-4t\sum\sin^2(p_i/2)}\) 分部积分 \(A\) 次，
其导数的一范数至多 \(C_A t^{(A-3)/2}\)，在 \(t\le1\) 各阶导数有界。
于是 \(t\le M^2\) 的其余周期像和减去的常项积分为 \(O(M^{-1})\)。
之后自由核用 \(t^{-3/2}\)，周期核去常项后用
\(CM^{-3}e^{-ct/M^2}\)，均得相同上端。这证明 (11)。

## 2　下端要在全圆上保留指数矩

固定大 \(K\ge8\)，\(M=\lceil KR\rceil\)，盒最终嵌入。
取 \(g_i(u)=\chi(u/M)g(u-i)\)，\(i=x,y\)，\(\chi=1\) 于半盒，光滑支撑于开盒，零外延。
记
\[
 \mathsf G=\begin{pmatrix}g_3&g(z)\\g(z)&g_3\end{pmatrix},\quad
 h=\sum_{i=x,y}c_i g_i,\quad c_i\in\mathfrak g,\quad |c|^2=\sum_i |c_i|^2 .
\]
由 §1 与分部求和，
\(\sum|dh|^2=\langle c,\mathsf G c\rangle+O(M^{-1}|c|^2)\)，
\(\sum|h|^2\le CM |c|^2\)。
\(\mathsf G\) 的最小特征值有统一正下端。

在缝的前片 \(X\) 上，用坐标折路给每点从根到该点的伴随标架 \(O_u\)
（把根处李向量送到 \(u\)），取 \(f_u=O_u h_u\)。
记 \(b_e=|O_u-\operatorname{Ad}_{X_e}O_v|\)，矩阵范数可固定为 HS。
\(b_e\) 是一条单步与坐标折路交换的费用，至多两条宽一、长 \(\le M\) 矩形弦距的常数倍。

给两片，只沿时间键作左乘，令 \(I_f=\epsilon^{-1}\partial_f S\)，
\(S=\sum_e(1-\Phi(P_e))\)。则 \(E_*I_f=0,\ E_* I_f^2=E_* \partial_f^2 S\)。
把一边的两端速度送至同一端，记为 \(a,b\)。按
[有序二导](../physical-stiff102/WORK.md) 有
\[
 \partial_f^2 S_e
 \le |a-b|^2+C|a|\,|a-b|\,|P_e-I|.
\]
这里对任意 \(c_x,c_y\) 同时估计，允许它们不共线。
令 \(w_u=|g_x(u)|+|g_y(u)|\)，
\[
 Z_j=\sum_{e=uv}(w_u^2+w_v^2)
           \{b_e^2+E_*|P_e-I|^2\}.
\]
若只把 \(|a-b|\) 粗略换成 \(|dh|+C|c|w_v b_e\)，会损失一次平方根。
以下保留线性项的反对称颜色块，再用两核的楔积降低误差。

把 \(c\) 的 \(2\dim G\) 个实坐标上的 Fisher 表写为
\[
 \mathcal I\ \preceq\ \mathsf G\otimes I+\mathcal L+
                      C(M^{-1}+Z_j)I,\qquad
 \|\mathcal L\|^2\le C Z_j .                                     \tag{12}
\]
其中 \(\mathcal L\) 的每个颜色块都是反对称矩阵，点指标对角块为零。
确实写速度为 \(a=h_u,\ b=(I+D)h_v\)，\(I+D=O_u^{-1}\operatorname{Ad}_{X_e}O_v\)。
此处所有李向量及 \(P_e\) 均按同一个根路作共轭。
\(|a-b|^2\) 的线性项为 \(-2\langle h_u-h_v,D h_v\rangle\)。
\(D+D^*=-D^*D\) 的部分由 \(C |c|^2 w_v^2 b_e^2+C|c|^2w_u^2 b_e^2\) 支付。
其余项为反对称颜色块，大小按 \(\|dh\|_2(\sum w_v^2 b_e^2)^{1/2}\) 计。
另一个有序项恰为 \(-\operatorname{ReTr}_0([a,b]P_e)\)。
\(D\) 部分由 \(Z_j\) 支付，其余 \([h_u,h_v]=[h_u-h_v,h_v]\)
也是反对称的双线性型，大小按同样方法估计。
平方主项 \(-\operatorname{ReTr}_0((a-b)^2P_e)\le |a-b|^2\)。
以上各项先作条件均值，得到 (12)。

**交叉颜色块的处理。** 设 \(D_{i,a}\) 为带荷张量积第 \(i\) 因子的李代数作用，
两个点的颜色基已经分别用 \(O_x,O_y\) 转动。设 \(w=M_j u\)，
\(M_j=E_*[\tau(q_x)\otimes\bar\tau(q_y)]\)，\(|u|=1\)。
分部积分给得分与带荷读数的协方差为
\(\epsilon(\mathsf G\otimes I)(D_{i,a}w)_{i,a}\)。
用得分组合的平方非负，即
\(E\|X\|^2\ge 2\operatorname{Re}E\langle X,Y\rangle-E\|Y\|^2\)，
取 \(X\) 为中心化带荷读数，\(Y=\epsilon\sum_{i,a} I_{i,a}D_{i,a}w\)。
\(I_{i,a}\) 表令 \(c_i=E_a\)、另一点系数为零时的 \(I_f\)。
因此
\[
 1-|w|^2\ge\epsilon^2
  \left\{\sum_{i,k,a,b}(\mathsf G_{ik}\delta_{ab}-\mathcal L_{ia,kb})
       \operatorname{Re}\langle D_{i,a}w,D_{k,b}w\rangle
              -C(M^{-1}+Z_j)|w|^2\right\}.                          \tag{13}
\]
交叉块 \(g(z)I-\mathcal L_{xy}\) 的算子范数至多
\(g(z)+C Z_j/g(z)\)，因其扰动反对称。
只有这一处用 \(1/g(z)\le C R\)。对角两项和交叉项按整张颜色表作 Cauchy，
每点的导数平方和为 \(C_\tau |w|^2\)。所以逐场
\[
 \log\|M_j\|\le -a/\beta+
     C\beta^{-1}(M^{-1}+\beta^{-1}+R Z_j),\qquad
               a=C_\tau[g_3-g(z)].                                \tag{14}
\]
当误差足够大时直接用收缩，否则用 \(\log(1+t)\ge t-Ct^2\) 于有界小正数。

(14) 中粗付 \(R Z_j\) 尚需改善。线性项实际还含两核的楔积。写
\[
 d_e=|g_x(u)g_y(v)-g_y(u)g_x(v)|,\qquad
 Y_j=\sum_e d_e (b_e+E_*|P_e-I|).
\]
由上述逐边推导 \(\|\mathcal L_{xy}\|\le C Y_j\)。
而
\[
 \sum_e d_e\le C\log(2K).                                         \tag{15}
\]
在距某一端点 \(\le c R\) 的壳 \(r\) 上，用
\(C(r^{-2}R^{-1}+r^{-1}R^{-2})\) 逐边计，二进求和有界。
两点之外、距两点同阶 \(r\gtrsim R\) 时用 \(Cr^{-3}\)，只剩 \(O(\log(2K))\) 个壳。
因此 (14) 中的 \(R Z_j\) 可换成 \(Z_j+C R Y_j^2\)。

对任意连续 \(k\le n\) 层，(4) 给
\(E\exp(c_K\beta R^{-1}\sum_{j<k} b_{e,j}^2)\le C_K^k\)。
这里把宽一的轴作为时间，固定空间边随原时间平移，正好在一条缝上得到顶点互不重叠的森林。
原时间电面用联合矩与条件 Jensen。再对边取确定权重的 Jensen，
用 \(\sum w_u^2\le CM\)、(15) 和带权 Cauchy，得
\[
 E\exp\left(c_K\frac{\beta}{R^2}\sum_{j<k}(Z_j+R Y_j^2)\right)
                         \le C_K^k .                              \tag{16}
\]
由小于一的幂次 Jensen，把 (14) 的改进版用于各层相乘，就有
\[
 E\prod_{j<k}\|M_j\|\le
    \exp[-ka/\beta+(C/K+o_K(1))\,k/(\beta R)].                     \tag{17}
\]
确实 \(C_K R^2/\beta=o_K(1/R)\)。\(C/K\) 的常数只来自自由核截断。
同一估计也给逐配置上端中**正误差指数减一**的期望
\(\le \exp[(C/K+o_K(1)) k/(\beta R)]-1\)。
这在 §4 用到。按 [真迹公式](../physical-relative102/STATIC.md) 先在固定有限格取
\(n=k\to\infty\)，再沿所述序列、最后放大 \(K\)，得 (8) 的下端。

## 3　上端用无流边界的精确梯度流

取 §1 的 \(h_N\)，\(M=\lceil KR\rceil\)。
将每条正流量边顺严格下降方向定向，流量 \(m_e=|dh_N(e)|\)。
从 \(x\) 沿出流比例走至 \(y\)。梯度严格下降排除回圈，按拓扑次序归纳，
每边经过概率恰为 \(m_e\)，且逐路
\[
 \sum_{e\in\gamma}m_e=q_N,\qquad
 \sum_e m_e^2=q_N,\qquad E_\gamma|\gamma|^2\le C M^2.               \tag{18}
\]
最后一个界不要求逐路长 \(O(M)\)。按距较近端点的距离加一分二进壳 \(r\)，
相邻两点在同一加宽壳中。每条路在该壳的全部下降量至多 \(C/r\)，
因 (11) 和沿路势值单调。故壳中步数平方至多
\(C r^{-1}\sum_{e\in\gamma\cap\mathrm{壳}}m_e^{-1}\)。
取期望后计壳中边数 \(O(r^3)\)，再按 \(L^2\) 三角求和得 (18)。

记 \(F(X)=E_\gamma\tau(X_\gamma)\)，\(f=\tau(X_{\rm 坐标折路})\)。
在真圆 \(n\ge\ell\gg R^3\) 或真空，
\[
 E|F-f|^2\le C_K R^2/\beta,\qquad 1-E|F|^2\le C_K R^2/\beta .      \tag{19}
\]
将任意路对半递分，每段换成同端点坐标路。合并两个子段时只交换有界次直段。
长度 \(s\) 的父段，每次费用在 \(L^2\) 不超过 \(C\epsilon\sqrt{s}\)，
因所有段均在盒内，矩形的二矩上端由 [第 102 轮 §3、§4](../physical-lawtest102/README.md)
沿子列得到。这里只用 \(\max(a,b)\le 2M\)、其它周期远大于 \(M\)，
允许转轴。逐层相加至多 \(C\epsilon|\gamma|\)。
用 (18)、Jensen 和平均的方差不超过对 \(f\) 的均方差即得 (19)。

写 \(Z\) 为用时间键搬回的相邻片。
按 [第 102 轮的电核多项式不等式 (P)](../physical-lawtest102/README.md)
及其一阶法向导数为零的多项式延拓，
\[
 E|F(X)-F(Z)|^2\le
             \epsilon^2 C_\tau q_N+C_K\epsilon^4 R.                \tag{20}
\]
一阶逐边按经过概率作三角。两条独立路若有 \(s\) 条共有边，
其余导数只在这些边上有贡献，二阶以上由
\(C\epsilon^4 s^2 e^{C\epsilon^2s}\) 控制。每路简单，
\(s\le |D|=O_K(R^3)=o_K(\beta)\)，并且
\(E s^2\le E_\gamma |\gamma|\sum_{e\in\gamma}m_e=q_N E_\gamma|\gamma|\)。
这避免用最长路线来支付平方余量。

于是 (19)–(20)、(11) 给
\[
 \frac{E|F(X)-F(Z)|^2}{2E|F(X)|^2}
       \le \beta^{-1}\{a+(C/K+o_K(1))/R\}.                         \tag{21}
\]
[真空 Rayleigh 式](../physical-relative102/STATIC.md) 即给 (8) 上端。

## 4　长矩形的相对误差

记 \(W_j(G)\) 为 [第 102 轮 LINES](../physical-relative102/LINES.md)
中以协变量 \(G\) 为两端的真圆二次式。由正谱它非负且对数凸。
令
\[
 D_k(G)=E|G|^2-e^{ak/\beta} W_k(G),\quad
 k=\min(\ell,\lfloor\beta R\rfloor),\quad t=k/(\beta R)\le1.
\]
(21) 和 \(W_k(F)\ge W_0(F)(W_1(F)/W_0(F))^k\) 给
\(D_k(F)\le(C/K+o_K(1))t\)。
任意 \(\|G\|_\infty\le3\)，(17) 后的指数误差及
\(E|G_0||G_k|\le E|G|^2\) 给
\(D_k(G)\ge-(C/K+o_K(1))t\)。
另一方面 \(D_k(G)\le E|G|^2\)。
令 \(h=f-F\)，用二次式的恒等式
\[
 D_k(f)=2D_k(F)+2D_k(h)-D_k(2F-f).
\]
(19) 给 \(E|h|^2/t\le C_K R^3/k=o_K(1)\)，故
\(e^{ak/\beta}W_k(f)\ge1-(C/K+o_K(1))t\)。
最后用 \(W_\ell(f)\ge W_k(f)^{\ell/k}\)，反向直接用 (17)。
这证明 (9)，全程可以有 \(\ell=n\)，无须把绝对误差除以一个指数小的环期望。

