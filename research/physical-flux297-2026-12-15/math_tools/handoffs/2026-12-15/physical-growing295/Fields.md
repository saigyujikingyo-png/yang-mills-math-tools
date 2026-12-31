# 同一原配对上的两个半径

沿 [G1–2 与保留公理](Growing.md)，同一层用 \(F,Q\) 及 \(\theta\)。以下 \(C\) 可依形状、\(C_0,p\) 和 \(\rho\) 的上界，不依小常数 \(0<c\le1\)。证明只对 G1 的两项小量条件下展开。用 [原墙上长条 WA1](../physical-wallcap289/Wall.md)，长度 \(q\in[12s,20s]\)，过去深度 \(r\in[8s,9s]\)，二幂 \(128\le s\le 2R\)。

## 1　内外深度与角尾

令 \(D_*=n\sqrt{\rho/\ell}\)。由 G1 的 \(n\) 上界，
\[
 \frac{n^2}{L}\le C\sqrt{\ell H/\beta}=o(1),\qquad
 D_*^2\le C\sqrt{\beta H/\ell}=o(R^2),\qquad
 n^2 D_*^2/L\le C H.                                               \tag{G3}
\]
若 \(D_*\ge2^{18}\)，取 \(D\) 为不超过 \(D_*\) 的最大二幂，\(d\) 为不超过 \(\min(D,\sqrt L/n)\) 的最大二幂。故最终 \(2^{18}\le d\le D\)，
\[
 n^2d^2\le L,\quad (D/d)^2\le C H,\quad
 D/n\le\sqrt{\rho/\ell}=o(1),\qquad
 \rho m_Q/D^2\le4c .                                                \tag{G4}
\]
小 \(D_*\) 的情形由第 4 节直接结束。第一种试场用 \(D\)，第二种用 \(d\)。

实标量 \(\theta\) 沿 \(Q\) 内边的平方梯度和至多 \(CE\)，因 \(S^3\) 的测地距至多 \(\pi/2\) 倍弦距。对任意 \(u\ge1\) 有
\[
 \sum_{i\in Q}\theta_i^2{\bf1}_{\theta_i>C_1\sqrt{cu/\ell}}
       \le C n^2(c/\ell)e^{-6u}.                                  \tag{G5}
\]
具体将 \(Q\) 每轴镜像成周期 \(O(n)\) 的二维环，计数范下能量及平方和至多变固定倍。取频率绝对值各不超过 \(\lceil e^{3u}\rceil\) 的部分。常数模由均方角限制。其余低频以梯度作 Cauchy，用 \(\sum_{0<|j|\le M}|j|^{-2}\le C\log(2M)\)，逐点至多 \(C\sqrt{cu/\ell}\)。高频平方和由最小特征值下端 \(C^{-1}e^{6u}/n^2\) 支付。若已取完频则高频为零。门槛取两倍低频界即得 G5。

令 \(P_a\) 为虚四元数上半径 \(a\) 的闭球投影。取
\[
 \alpha=C_1\sqrt{c\log(2\ell)/\ell}=C_1\sqrt c/H,\qquad
 \gamma=C_1\sqrt c,\qquad
 A^{(1)}=P_\alpha(\Im g),\qquad A^{(2)}=P_\gamma(\Im g)-P_\alpha(\Im g).
 \tag{G6}
\]
选 \(c\) 使 \(\gamma\) 小于所有固定小角阈，并令 \(k\) 充分晚使 \(\alpha<\gamma\)。两映射 \(P_\alpha,P_\gamma-P_\alpha\) 共轭等变，均为收缩。后者沿每根射线把径向坐标 \(t\) 换成 \(\min((t-\alpha)_+,\gamma-\alpha)\)，由两向量的余弦公式可验。故在下端各自的协变能量至多 \(CE\)，逐点模分别至多 \(\alpha,\gamma-\alpha\)。以 \(m_j=\sum_Q |A^{(j)}|^2\) 及 \(T=\{i\in Q:\theta_i>\alpha\}\)，G5 分别取 \(u=\log(2\ell),\ell\) 给
\[
 \begin{split}
 &m_1\le m_Q,\quad m_2\le C n^2(c/\ell)(2\ell)^{-6},\qquad
 \rho m_2/d^2\le Cc,\qquad |T|D^2\le C L,\\
 &\mu:=\rho\sum_{i\in Q}4\theta_i^2{\bf1}_{\theta_i>\gamma}
           \le C \rho n^2(c/\ell)e^{-6\ell}=o(1).                 \tag{G7}
 \end{split}
\]
其中 \(|T|\le \alpha^{-2}\sum_T\theta_i^2\)，且 \(\rho n^2\le C\sqrt{\beta\ell H}\)。门槛只用 G1 两项，未加最大角限制。

## 2　两端真实面及矩形

沿 [IA1–6](../physical-wallcap289/Arcs.md) 对两端独立补齐，按 IA2 先在普通圆付单端例外，目标端若有中心校正则按 IA2 整层翻号。下列事件可在普通圆同时对所有几何候选付 \(O_p(k^{-p})\)，转回两端时预先加倍尾幂。普通圆下不用固定接缝、控制或 \(g\)。面价记 \(\rho |1-P_f|^2\)，合两端与双臂只改常数。

* 以 \(\mathcal S(a)\) 记 [IA3](../physical-wallcap289/Arcs.md) 的盒内总面价，深度参数改为 \(a\le D\)。有
\[
 \mathcal S(a)\le C_p(1+n^2a^2/L)\le C_p(1+(a/d)^2).             \tag{G8}
\]
  IA3 的 \(100a+20,20a+20\) 够用，固定倍数的辅助检查也可加到普通圆上。由 [WC6](../physical-wallcap289/Cap.md)，真面数至多 \(C n^2a^2\)，对层、中心、边长及二幂等 \(k^{O(1)}\) 选择并界即可。以下固定倍深度如 \(C'd\) 理解为截至用到的 \(D\) 检查域或在普通圆扩大固定倍数。
* 对每侧、各端、任一法向矩形 \(B=[0,j]\times[t_0,t_1]\)，边长 \(O(D)\)，位于实际外档所需范围，每个 \(i\in Q\) 在其法向列读同一矩形环 \(P_{B,i}\)。有
\[
       \rho\sum_{i\in Q}|1-P_{B,i}|^2\le C_p D^2 .              \tag{G9}
\]
  [GP6](../physical-fourpath286/Gaussian.md) 选一个法向轴作测轴，另一轴的直段作平移路径。各 \(i\) 的测轴步与横边对互异，列单位且互相正交。常权指数矩的计数费 \(O(n^2)=o(L)\)，余程正物理长，故得 G9。整批矩形参数仍只有 \(k^{O(1)}\) 个。G9 不计有向对数，也不用把同列不同矩形当作独立。

## 3　约定

沿 IA4 原弧积 \(C^\tau_u\)、过去墙键 \(Y_r\)、墙积 \(W_r^\tau\)、相对弧积 \(B_u=C^1_u(C^0_u)^{-1}\)、目标角 \(G_r=\operatorname{Ad}_{H_{-,r}}g\)。测试对象记为 \((A,a,\delta)=(A^{(1)},D,\alpha)\) 或 \((A^{(2)},d,\gamma)\)，其中 \(a\) 为该次最大深度，\(\delta\) 为角上端。每次均用真实 \(G_r\) 和同一对补齐，令 \(A_r=\operatorname{Ad}_{H_{-,r}}A\)，按 IA7–8 在 \(Q\) 上算 \(X_r,K_r,M_r\)。用一个非负 \(C^\infty\) 截断 \(\chi\le1\) 在切向半径 \(2n\) 的方盒为一，自 \(3n\) 外为零，一阶差 \(\le C/n\)，离散 Laplace \(\le C/n^2\)，例如两个一维光滑窗之积。导数换元按 [IS1–2](../physical-wallcap289/Score.md)，墙缝速度改为 \(\chi A\)，\(\zeta_a(r)=\zeta(r/a)\) 为光滑非增截断，在 \(1/3\) 内为一、自 \(1/2\) 起为零。IS1 的所有上端只用一阶界，通量分部另用三阶界。

## 4　高档和小盒

对任一切向平移 \(v\) 长 \(\le20s\)，标量有
\[
 \sum_{i\in F+v}\theta_i^2
   \le C \big[m_Q+n^2(1+\log_+(s/n))^2 E\big].                 \tag{G10}
\]
确实对 \(F,F+v\) 分别逐次倍增至半边 \(O(n+s)\)，再用同一只更大的盒比较。每两相邻均值之差至多 \(C\sqrt E\)，由边长 \(b\) 盒内的计数 Poincaré 平方上端 \(C b^2 E\) 与面积比有界即得。最后一次在 \(F+v\) 把均值换回平方和也用同式。格步为 \(o(k)\) 可局部提升。对 \(20s\le n\) 直接用 \(m_Q\)。

因此 G1 两项条件下，所有 \(s>n/64\) 的 \(\mathcal A_R[F]/L\) 部分至多 \(C\rho(m_Q/n^2+E)\)，由 \(|\delta^q G_r|\le\theta_i+\theta_h\) 及二幂求和。若 \(D_*<2^{18}\)，剩余档全在 \(Q\) 内，至多 \(C\rho m_Q\le C\,2^{36} c\)。预先选 \(c\) 小时 G1 的大费用事件为空。

否则最终 \(D\le n/4\)，取 \(s\le n/64\)，触及 \(F\) 的整条段都在 \(\chi=1\) 区内。把 \(G_r\) 的直段差换为两个 \(A_r^{(j)}\) 的直段差，平方后只损失固定倍和总和 \(C\mu\)。确实两角 \(\le\gamma\) 时 \(\Im G_r=A_r^{(1)}+A_r^{(2)}\)，实部正支逆映射统一 Lipschitz。若至少一角过界，整条差的模至多两倍较大角。对各 \(j\) 的 \(s>a/32\) 部分直接由 G4、G7 的 \(\rho m_j/a^2\le Cc\) 支付。故只需分别测试两个 \(s\le a/32\) 的场。
