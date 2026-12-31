# 从整圈平均和对径窗口反演热权

沿 [SP1–6](Price.md)。在任一 \(\tau_r\to0\) 的提取上再取 SP5 的共同子列，维数 \(s\le r\)。固定一个实测试 \(f\)，记 \(D=D_f=\operatorname{diag}(d_1,\ldots,d_s)\)。时间生成元 \(A\) 实对称，异点元非负，\(\operatorname{Tr}e^A=1\)。以下 \(Y\) 是 \(\bar f\) 的极限。固定码本曲线取 \(f(x)=x\)。

## 1　原子、密度与对易判据

令 \(\mathcal D=\{d_i:1\le i\le s\}\)，\(I_x=\{i:d_i=x\}\)。有
\[
 \boxed{\quad\Pr(Y=x)=p_x=\operatorname{Tr}\exp(A[I_x,I_x])
       \quad(x\in\mathcal D).\quad}                              \tag{SP7}
\]
所有这些数严格正。其余分布对一维 Lebesgue 测度绝对连续，密度有界。以 \(A_{ij}>0,\ i\ne j\) 作无向边，每个连通分量 \(C\) 给区间 \([\min_C d_i,\max_C d_i]\)。分布的支撑正是这些闭区间之并，每个非退化区间内部的密度几乎处处严格正。特别地，原子数与不同对角分数的个数完全相同。

证明。把 \(A+zD\) 拆成对角和异点两部分，按异点插入次数 \(m\) 展开 SP6 的迹指数。零次项 \(\sum_i e^{A_{ii}+zd_i}\)。其余项对闭路 \(i_0,\ldots,i_m=i_0\) 求和，相邻状态不同。给定路径的时长 \(t_j\ge0,\ \sum_{j=0}^m t_j=1\)，权为
\[
 \left(\prod_{j=1}^m A_{i_{j-1}i_j}\right)
     \exp\!\left(\sum_{j=0}^m A_{i_ji_j}t_j\right)
                     dt_0\cdots dt_{m-1},\qquad
 Y=\sum_{j=0}^m d_{i_j}t_j .
\]
这是总质量一的非负展开。在指定时位插入对角矩阵并分段展开，给同一闭路的 SP6 有限维状态律。全程只访问同一分数的路径求和给 SP7，允许在同分状态间跳动。

凡访问不同分数的路径，选两段不同分数的时长，先用总和消去其中一个，再用另一个作 \(Y\) 坐标。若 \(\delta\) 是不同分数间的最小距离，Jacobian 至多 \(1/\delta\)。余下单纯形体积 \(1/(m-1)!\)。因 \(A_{ii}\le0\)，异点元最大值 \(b\) 给出总密度上端 \(sb e^{sb}/\delta\)，这里按至多 \(s^m\) 条闭路计。分数全同时没有这部分。每个非退化分量取一条经过两个极端状态的正权闭路，单纯形内部映满开区间，得密度正性。

令 \(\gamma_i\) 为有限覆盖的正极限热权，\(\pi_i=(e^A)_{ii}\)。原子还有下端
\[
 \sum_{x\in\mathcal D}p_x
    \ \ge \sum_i e^{A_{ii}}
    \ \ge s\Big(\prod_{i=1}^s\gamma_i\Big)^{1/s}.                  \tag{SP8}
\]
第一步保留不跳路径，第二步用算术几何均值和 \(\operatorname{Tr}A=\sum\log\gamma_i\)。若所有分数互异，则 \(\prod_x p_x=\prod_i\gamma_i\)。当 \(A\) 对角元相同且分数互异，SP8 两步都等号。没有对未知极小热权给出统一原子质量下端。

设 \(C_f(\alpha)\) 为 SP6 在两点 \(0,\alpha\) 的极限居中协方差。对任意固定 \(0<\alpha<\beta\le1/2\)，
\[
 \Pr(Y\in\mathcal D)=1
 \quad\Longleftrightarrow\quad [A,D]=0
 \quad\Longleftrightarrow\quad C_f(\alpha)=C_f(\beta).            \tag{SP9}
\]
前两项等价，因为对易恰指每条边两端同分。最后一项在 \(A\) 的谱基上看，任一不同本征值 \(a_i>a_j\) 对差额的贡献为
\[
 e^{a_i}|D'_{ij}|^2
 \big[e^{-\alpha x}+e^{-(1-\alpha)x}
         -e^{-\beta x}-e^{-(1-\beta)x}\big],\qquad x=a_i-a_j>0 .
\]
方括号严格正。对易时平均量仍可有多个原子和非零方差。宏观协方差严格下降时平均量必有连续部分。

若沿列的 \(V\) 有弱极限，其分布无原子、含奇异连续部分、支撑具有无限多分离区间、原子数超过 \(r\)，或与 SP9 的两时位读数冲突，则相应有限覆盖被排除。精确说，前三种情形对每个固定 \(r\) 都有 \(\liminf \tau_r>0\)，常数可依 \(r\)。这不表示 \(\omega_1\to0\) 或 \(Z_h\to\infty\)。

## 2　固定码本曲线本身含有什么

只取 [IQ43–44](../physical-regulator291/Fixed.md) 固定 \(3/32\) 时距的最优归一收益，\(\varphi(y)=y\)。在空号单位下其极限为
\[
 G(C)=E B(Y,C),\qquad
 B(x,C)=
 \begin{cases}
 x,&0\le x\le C,\\
 C(1+\log(x/C)),&0<C<x,
 \end{cases}
 \qquad B(x,0)=0.
\]
若取未筛选最优均值，按 IQ44 的分支归一换算。这里 \(Y\in[0,1]\) 由 \(f(x)=x\) 给出，\(V_L\) 可换为 \(V\) 因 \(B\) 对 \(x\) 为 1-Lipschitz。普通对径判别 SP1 也可直接读 \(E B(V,C)\)。在每个 \(C>0\)，
\[
 G'(C)=E\log_+(Y/C),\qquad
 -C G''_+(C)=\Pr(Y>C),\qquad
 -C G''_-(C)=\Pr(Y\ge C).                                        \tag{SP10}
\]
这里 \(\log_+0=0\)，\(G''_\pm\) 表示 \(G'\) 的右、左导数，\(C\ge1\) 时曲线常值。由远离零处导数的共同界逐样本求导。补足总质量恢复零点原子。此处先取整条极限曲线再求导，不微分有限格的 \(o(1)\)。

## 3　原子数达到 \(r\) 时，只用一条曲线反演全部热权

设待检验假设为 \(\tau_r\to0\)，且 SP10 恰好给出 \(r\) 个不同原子。于是必有 \(s=r\)，全部 \(d_i\) 互异，按从小到大编号。若只知道原子个数而没有覆盖假设，下述拟合只是检验此假设的必要条件。

对 SP10 恢复的全分布取特征函数 \(\chi(t)=E e^{itY}\)。SP6 给 \(\chi(t)=\operatorname{Tr}e^{A+itD}\)。令 \(\eta_j(u)\) 是 \(D+uA\) 在 \(d_j\) 发出的本征根。由特征多项式在 \(u=0\) 的单根和解析隐函数定理，在零附近这些根均解析。设
\[
 h_j(u)=\exp\big((\eta_j(u)-d_j)/u\big)
        =\sum_{n\ge0} b_{jn}u^n .
\]
在零处连续延拓，\(b_{j0}=e^{A_{jj}}=p_{d_j}>0\)。对充分大正 \(t\) 有精确式
\(\chi(t)=\sum_j e^{itd_j}h_j(1/(it))\)。递推到 \(n=r-1\) 即够用，
\[
 b_{jn}=\lim_{U\to\infty}\frac1U\int_U^{2U}
 e^{-itd_j}(it)^n
 \left[\chi(t)-\sum_{\ell=1}^r e^{itd_\ell}
                   \sum_{k<n} b_{\ell k}(it)^{-k}\right]dt .       \tag{SP11}
\]
括号乘 \((it)^n\) 后余项一致 \(O(1/U)\)，不同频率的平均趋零。各 \(h_j\) 的对数取零处实值分支，故
\[
 \boxed{\quad \operatorname{Tr}A^k=
       \sum_{j=1}^r [u^k]\big(d_j+u\log h_j(u)\big)^k ,
                     \qquad 1\le k\le r .\quad}                   \tag{SP12}
\]
确实 \(\sum_j\eta_j(u)^k=\operatorname{Tr}(D+uA)^k\)，最高次系数等于右侧所求。用幂和的牛顿递推恢复 \(A\) 的全部本征值及重数。逐个取指数即得 \(\gamma_p\)，按降序
\[
 Tw_p\to\log(\gamma_1/\gamma_p),\qquad
 cT-L\to\log\gamma_1 .
\]
末式用 \(h_T=X(1+o(1)),\ \omega_1=e^{cT}/h_T\)。任意共同子列都给相同的有序热权，所以只要 \(G\) 沿列有此极限和 \(\tau_r\to0\)，热权结论沿整列成立。SP11 要先得到极限分布，再取高频极限。没有给有限精度求高频系数的稳定性保证。

两根时可省去积分。若不同原子质量为 \(p,q\)，则
\[
 \gamma_{1,2}=\frac{1\pm\sqrt{1-4pq}}2,\qquad
 A_{11}=\log p,\quad A_{22}=\log q,\quad
 A_{12}^2=\operatorname{arcosh}^2\frac1{2\sqrt{pq}}
                         -\tfrac14\log^2(p/q).
                                                                    \tag{SP13}
\]
第一式来自行列式与迹，末式来自 \(\operatorname{Tr}e^A=1\)。异点元取非负根。因此两原子的位置和质量已经预言全部连续部分，可用 SP6 的整条特征函数再检。

## 4　少量定阶读数可恢复更多

对 \(0<h<1/4\)，\(Y_h(t)\) 为从 \(tT\) 起长度 \(hT\) 内所有网点 \(f(A_j)\) 的平均，按圆周取整。令
\[
 m_k=\lim_{h\downarrow0}\lim_N E_P Y_h(0)^k,\quad
 B_{ab}=\lim_{h\downarrow0}\lim_N E_P Y_h(0)^a Y_h(1/2)^b .
\]
内限沿 SP5 提取，外限也可只取二幂长度。在每个固定 \(h\) 对矩展开，和 SP3 相同地去掉重合邻域，用 SP6 后再送 \(h\) 归零，同簇内部的热因子趋单位阵。等价地直接在每簇用若干预置的互异起点，再送簇宽归零。由此
\[
 m_k=\sum_i\pi_i d_i^k,\qquad
 B_{ab}=\sum_{i,j} d_i^a d_j^b J_{ij},\qquad
 J_{ij}=(e^{A/2})_{ij}^2 .                                       \tag{SP14}
\]
零次幂解释为 1。单个起点的 \(k\) 次矩一般是 \(\sum_i\pi_i\int f^k\,d\rho_i\)，不能代替 \(m_k\)。

若 \((m_{a+b})_{0\le a,b\le r}\) 正定，有限 \(r\) 根覆盖即被排除。只用一个测试、最高 \(2r\) 次的预置插入。若以 \(r\) 为覆盖上端，且 \((m_{a+b})_{0\le a,b<r}\) 可逆，则 \(r\) 个分数互异。用 \(m_0,\ldots,m_{2r-1}\) 解
\[
 \sum_{b=0}^{r-1} m_{a+b}c_b=-m_{a+r},\qquad 0\le a<r .
\]
首一多项式 \(x^r+\sum_{b<r}c_b x^b\) 的根就是 \(d_i\)，由正权及 Vandermonde 可逆性即得。设 \(W_{ai}=d_i^a,\ 0\le a<r\)，再用
\[
 J=W^{-1}B W^{-*},\qquad
 K_{ij}=\sqrt{J_{ij}},\qquad A=2\log K .                          \tag{SP15}
\]
第一步用 \(0\le a,b<r\) 子表，第二步逐项非负开根，第三步取实对称正定矩阵的谱对数。逐项根唯一来自 \(e^{A/2}\) 的逐元非负性。若各条件不符，特别是 \(K\) 非正定、\(2\log K\) 有负异点元或预测的其它读数冲突，假设被排除。若另取一个 \(g\)，在同簇以 \(a\) 个 \(f\) 与一个 \(g\) 可同理恢复 \(\pi_i(D_g)_{ii}\)，故可继续检验所有固定测试和时位。

这组判据只用同一条圆，不改周长也不把样本依赖的位置当作固定位置。若直接掌握两张完整对径原片的整张密度，则逐点开根本来就得到归一真半圆核，见 [#117 A8](../physical-action117/README.md)。SP11–15 只用分数收益或有限阶矩，因而须明写分数可区分状态及热覆盖的前件。
