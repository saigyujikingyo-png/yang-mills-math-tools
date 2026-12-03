# 三圆与轴移的逐弦上界

同一裸端点、同一空间的普通周期四维 SU(2)，$N$ 是实际空间边和长时间，$t<N$ 为偶数。正核 $K_n=T^n$ 已投影规范，端片律写为

$$
 P(x,y)=K_{N/2}(x,y)^2/Z_N,\quad
 Q(x,y)=K_{t/2}(x,y)^2/Z_t,\quad
 P_z(x,y)=K_{N/2}(x,U_z y)^2/Z_N.
$$

此处 $P,Q$ 为概率律，物理边长和粗格数记为 $P_{\rm box},Q_{\rm box}$。$z$ 是固定物理移位。$H(A,B)=\int\sqrt{AB}$，目标 $D=1-H(P,Q)^2,\ \delta=1-H(P,P_z)$。两片始终相对，内部弧先积分。

## 一　外层律与选端

对任意正参考律 $R$，由密度相除得

$$
 L(R,A)+L(R,B)=-2\log H(A,B)+2L(R,M),
 \quad M=\sqrt{AB}/H(A,B),\quad L(R,A)=\int R\log(R/A).                 \tag{1}
$$

对 $P,Q$ 的最优参考 $M$ 恰是普通 $(N+t)/2$ 圆上相隔 $N/2,t/2$ 的两片，通常不在对面。对 $P,P_z$ 则是移位缝长圆。若只用普通长圆 $P$ 作外层，记 $B_D=L(P,Q)$，$B_z=L(P,P_z)$，则

$$
 D\le1-e^{-B_D},\qquad \delta\le B_z/4 .                              \tag{2}
$$

第一式用 (1)，第二式用 $(p-q)\log(p/q)\ge4(\sqrt p-\sqrt q)^2$ 及 $L(P,P_z)=L(P_z,P)$。交换次序等于反向位移再反射该轴。也可同时用 $\delta\le1-e^{-B_z/2}$。两式不需要未知配分比。计算 $B_D$ 仍须在同一前缀做短圆条件积分。$B_z$ 只需普通长圆，将第二端的已读地址同步平移，保留第一端和全部未读量。

## 二　把整片分成空间块

两端各取一棵空间生成树，先取树边，再按预定物理块划分其余弦。正核对两端独立局域规范不变。树规范变换保 Haar，树边在每个律下都是与弦独立的 Haar 变量，根部剩余共轭照常积分。也可直接条件于同一树边取值，此时每根弦仍是原单链接的正交坐标变换。对移位，第二端的整棵树连同地址一起移，不能在变换后强迫两棵不同的树取同一组未变换的坐标。

每片有 $3N^3-(N^3-1)=2N^3+1$ 根弦。按块内任意确定次序读。相对熵条件链式法则给

$$
 L(R,A)=\sum_j\mathbb E_{u\sim R_{<j}} L(r_j(\cdot|u),a_j(\cdot|u)).    \tag{3}
$$

每块费用就是对应各项之和。先读第一片时，$P,P_z$ 第一片边际相同，故 $B_z$ 只付第二片的弦。$B_D$ 一般要付两片。

## 三　单弦的正平方公式

$p,q$ 是 (3) 同一前缀的单弦密度，Haar 归一为一。在 $S^3\subset\mathbb R^4$ 上记

$$
 f(h)=\int e^{h\cdot x}p(x)dx,\quad g(h)=\int e^{h\cdot x}q(x)dx,\quad
 Z(r)=2I_1(r)/r,\quad r=|h|,\quad m_p(h)=\nabla\log f(h).
$$

$Z(0)=1$。先从 $p$ 取 $x$，再从密度 $e^{r\theta\cdot x}/Z(r)$ 取单位向量 $\theta$。$\theta$ 的边际为 $f(r\theta)/Z(r)$。有

$$
 \boxed{L(p,q)=\int_0^\infty k(r)
 \mathbb E_{x,\theta}\big\|m_p(r\theta)-m_q(r\theta)\big\|^2\,dr},
 \qquad k(r)=r^3 Z(r)^2\int_r^\infty\frac{ds}{s^3 Z(s)^2}
      =rI_1(r)K_1(r)<\tfrac12 .                                        \tag{4}
$$

这里 $K_1$ 是修正 Bessel 函数。半径 $r$ 与格距、传播时间无关。$m_p,m_q$ 是**同一前缀、同一新增场** $r\theta$ 下的链接条件均值，所有未读边与内路径按各自的真实作用积分。

证明只用四维球面。$|x|=1$ 给 $\Delta f=f,\Delta g=g$。链式求导得
$(\Delta-1)(f\log(f/g))=f|\nabla\log f-\nabla\log g|^2$。以 $\theta$ 的 Haar 平均除以 $Z$，左侧径向化成
$(r^3Z^2 e')'/(r^3Z^2)$，其中 $e(r)=\int f(r\theta)\log(f(r\theta)/g(r\theta))d\theta/Z(r)$。$e(0)=e'(0)=0$。球面热浴在 $r\to\infty$ 为近似恒等核。固定有限格的正连续密度有严格正的最小值和有限最大值，故 $e(\infty)=L(p,q)$。积分两次，利用非负性换序得到 (4)。Bessel Wronskian 给第二个表达。也可令 $u=r^{3/2}Z$，则 $u''=(1+3/(4r^2))u$，$e^r(u'-u)$ 严格递增且从零起，$u(s)>u(r)e^{s-r}$，故 $k(r)<1/2$。

同样对 $(f+g)/2-\sqrt{fg}$ 求导，得到
$1-H(p,q)=\tfrac14\int k(r)\int \sqrt{fg}\,|m_p-m_q|^2d\theta\,dr/Z(r)$。式 (4) 免付此式中的混合密度平方根。参见[来源](SOURCES.md)。
