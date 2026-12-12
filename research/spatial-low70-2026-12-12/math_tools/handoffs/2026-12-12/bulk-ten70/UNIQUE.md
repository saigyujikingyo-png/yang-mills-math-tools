# 固定图及全中心的单射性

令 \(y,y'\) 都满足 [JACOBIAN (974)](JACOBIAN.md)，\(b_i,b_i'\in\mathfrak h,\ l_i\max(|b_i|,|b_i'|)<d_a\)。半径只按图心和群选一次，\(B\) 可依 \(A,K,C_*\) 选足够大的固定数。则同一图上给出同一群连接的两组参数，恰相差一个属于 \(H_a=\bigcap_i Z_G(a_i)\) 的常值规变及对应的同时共轭。这里用**完整**共同中心化子，允许它不连通。证明不要求所给顶点规变接近常值。

## 1　实线性算子表达规变

在 \(V=\operatorname{End}_{\mathbb C}(\mathbb C^q)\) 上取实 Hilbert–Schmidt 内积。\(k_x\) 为两份规变之商，按 \(S_i M=a_i M a_i^{-1}\) 扭转。记 \(d k=(k_x-k_w)_e,\ w=x+\hat i\)。若表示对应同一场，按方向可写为
\[
 k_x e^{y_e}e^{b_i}=e^{y'_e}e^{b'_i}k_w,\qquad
 k_x=e^{A_e} e^{D_i} k_w,\quad
     A_e M=y'_e M-M y_e,\quad D_i M=b'_i M-M b_i .                    \tag{982}
\]
\(A_e,D_i\) 是实反对称算子，第二式精确，因为左右乘相互交换。\(D_i\) 与 \(S_j\) 对易。\(A_e\) 在 \(\operatorname{End}_{\mathbb R} V\) 上按 \(S_j\) 作共轭扭转，无常值分量且散度为零，因从 \(y',y\) 到 \(A\) 的线性映射与扭转相容。

写 \(k=c+q\)，其中 \(c\) 为环境空间中共同固定常值的正交投影。它未必是群元。置
\[
      X_e=A_e c,\qquad Z_e=D_i c,\qquad D_0=\|d k\|_2,\qquad
       \sigma=\max_e(\|A_e\|+\|D_i\|)=O_{A,K}(m^{-1/2}).
\]
\(X\) 无常值且散度为零，\(Z\) 常值，因而 \(X,Z,d k\) 两两正交。无常值性可由等变映射 \(A\mapsto A c\) 保持所有频率看出。去常值 Sobolev 及 (974) 给
\[
       \|(A_e q_w)_e\|_2+\|(D_iq_w)_e\|_2
                     \le C_{a,K}D_0 .
\]
第一项用 \(\|A\|_4\|q\|_4\)，第二项用 \(m^{-1}\|q\|_2\)。由 (982) 展开
\[
 \begin{split}
      d k&= X+Z+(A_e q_w)_e+(D_i q_w)_e+\mathcal E,\\
      \|\mathcal E\|_2&\le C\sigma
                          (\|X\|_2+\|Z\|_2+C_{a,K}D_0).
 \end{split}                                                       \tag{983}
\]
逐边使用
\(\left|(e^A e^D-I-A-D)v\right|
   \le C(\|A\|+\|D\|)(|A v|+|D v|)\)，
由两个指数的一阶积分余项及乘积交叉项得到。先将 (983) 投到 \(X,Z\) 所在的正交和上，或直接用
\(\|X+Z\|_2^2=\|X\|_2^2+\|Z\|_2^2\)，吸收 \(C\sigma\) 项即得
\[
           \|X\|_2+\|Z\|_2\le C_{a,K} D_0,\qquad
           \|\mathcal E\|_2\le C_{a,K}\sigma D_0 .                   \tag{984}
\]
这里没有将 \(A_e c\) 粗估为 \(|y_e|+|y'_e|\)，故即使两份坐标非常接近也保持相对误差。

## 2　与顶点差配对

与 \(d k\) 配对时 \(q_w\) 可换成 \((q_w+q_x)/2\)，因为两者之差与 \(d k\) 成比例而 \(A_e\) 反对称。由 (975) 及 \(\|\Lambda_V q\|_2=D_0\)，
\[
 \begin{split}
   \left|\langle d k,(A_e q_w)_e\rangle\right|
           &\le C_{a,K}(\delta_m+B^{-1/2})D_0^2,\\
   \left|\langle d k,(D_i q_w)_e\rangle\right|
           &\le C_a^\circ d_a D_0^2 .
 \end{split}                                                       \tag{985}
\]
第二式按联合动量证明。在 \(p_i\ne0\) 的分量上 \(|1-e^{ip_i}|\ge c_a^\circ/l_i\)，\(p_i=0\) 的分量对该项为零。又 \(\|D_i\|\le C d_a/l_i\)。所以每个 \(i\) 的和至多 \(C_a^\circ d_a\|(I-T_i)q\|_2^2\)。常数 \(c_a^\circ,C_a^\circ\) 取自**环境矩阵**的共同本征相位，依图心但独立于 \(A\)。

预先取 \(C_a^\circ d_a\le1/8\)，再按固定的 \(A,K,C_*\) 取 \(B\) 够大，最终 \(m\) 够大，使 (985) 第一项和 (984) 的余项系数均小于 \(1/8\)。由 (983) 得 \(D_0=0\)。于是 \(k_x=c\in G\)，扭转使 \(c\in H_a\)。由 (984) 还有 \(A_e c=D_i c=0\)，这正是两份 \(y,b\) 的共同共轭。反向只用 (982)。因此商掉 \(H_a\) 后，在整个 (974) 上单射。

## 3　全中心合并也不需缩短角半径

考虑 [CENTRE (C4)](../pressure-ghost68/CENTRE.md) 中的所有中心缝 \(a_i\in Z(G)\)，根固定 \(h_o=I\)，常边 \(b_i\in\mathfrak s=[\mathfrak g,\mathfrak g]\)，以 \(l_i|b_i|<d_*\) 和 (974) 作域。因 \(\operatorname{Ad}a_i=I\)，\(y\) 是普通的零均值横向表。两组参数可有不同的中心缝 \(a_i,a'_i\)。要证明合并映射本身单射。

忠实酉表示按整个中心的特征正交分解为 \(V_\lambda\)，每块保持所有群元和李代数作用。规变满足
\(k(x+l_i\hat i)=a'_i k(x)a_i^{-1}\)。
在一块上取 \(\theta_i=\arg\lambda(a'_i a_i^{-1})\in[-\pi,\pi]\)，以
\[
            \widetilde k_x=e^{-\mathrm i\sum_i x_i\theta_i/l_i}\,
                                    k_x|_{V_\lambda}
\]
改成普通周期矩阵。由 (982)，其方程恰在该块的 \(D_i\) 上加
\(\mathrm i(\theta_i/l_i)\operatorname{Id}\)，\(A_e\) 不动。仍为实反对称。式 (983)、(984) 使用 \(O(1/m)\) 的常值系数，故全部继续成立。式 (985) 第二行中，原 \(b,b'\) 仍只付 \(C^\circ d_*\)，新增的标量项满足
\[
 \begin{split}
 \left|\operatorname{Re}
           \langle (I-T_i)q,\mathrm i(\theta_i/l_i)T_i q\rangle\right|
     &\le \frac{|\theta_i|}{l_i}
                       \sum_{p:p_i\ne0}|\sin p_i|\,|\widehat q(p)|^2\\
     &\le \frac{|\theta_i|}{2\pi}\|(I-T_i)q\|_2^2
       \le \tfrac12\|(I-T_i)q\|_2^2 .
 \end{split}                                                       \tag{986}
\]
此处 Fourier 取酉归一化。对 \(p_i=2\pi n/l_i\ne0\) 用
\(|\sin p_i|/|1-e^{ip_i}|^2=\tfrac12|\cot(p_i/2)|\le l_i/(2\pi)\)。
每轴各付自身差平方的二分之一，合计仍为二分之一。故原来的三份 \(1/8\) 加上这一项仍严格小于一，得 \(\widetilde k\) 在每块都为常值。根处为单位元，由 (984) 得
\[
          b_i'|_{V_\lambda}-b_i|_{V_\lambda}
                          +\mathrm i(\theta_i/l_i)I_{V_\lambda}=0 .
\]
半单部分在每块上均为交换子之和，迹为零，故 \(\theta_i=0\)。对全部块使用忠实性，得到 \(a_i'=a_i\)。于是 \(k_x=I,\ b_i'=b_i,\ y'_e=y_e\)。这同时覆盖正维和不连通中心，角半径 \(d_*\) 可独立于长宽比 \(A\)。证明中选主幅角只为比较两组给定参数，不用在中心上造连续对数。
