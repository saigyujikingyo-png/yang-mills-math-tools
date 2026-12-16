# 对称截取后用一份弱标记

本页接[真实三片比较 (9)–(12)](../dual-innovation60/SHIFT.md)和[三片漂移 (16)–(19)](DRIFT.md)。所有操作在原有限 Wilson 格上。远壁取 \(v\)，相邻负臂预测差取 \(w\)，\(\bar\sum\) 的区间始终为 (19) 前规定的物理长度一。令 \(A=s+1\)，选 \(A+b<R/32\)。记号 \(o_R(1)\) 均先固定 \(R\) 并在 \(S(R/4)\le S_R<\infty\) 的细格上沿 \(a\to0\) 取极限。

## 1　一步条件信息

对 \(d=x,y\) 分别取 \(V=\tau_a U,U\)，取 \(P=P_t=\theta_t\tau_{t+c}U\)，这里 \(1\le c\le A\) 是负臂支架到近片的空距。\(c=\sigma\) 给 \(P_t=\theta_tU\)，下文综合时固定 \(c=1\)。\(z_0,z_1\) 各是一个完整的双片，\(\omega=\omega_d\) 是两对的联合律。用 [SHIFT](../dual-innovation60/SHIFT.md) 的记号
\[
\begin{gathered}
 f_1=E[V\mid z_1],\quad p_0=E[P\mid z_0],\quad
 F_0=E[V\mid z_0],\quad P_1=E[P\mid z_1],\\
 u=f_1-F_0,\qquad w=P_1-p_0,\qquad
 Q^+_1=E[VV^{\mathsf T}\mid z_1],\quad Q^-_0=E[PP^{\mathsf T}\mid z_0].
\end{gathered}
\]
这些等式由原作用按整片切开得到，故 \(P,z_0,z_1,V\) 依次构成 Markov 链。两对片有一个共同坐标，条件核允许有该确定性分量。易混淆的是
\[
          \widehat Q^+_0=E[VV^{\mathsf T}\mid z_0]
                          =E[Q^+_1\mid z_0],
   \qquad Q^+_0=Q^+(z_0).
\]
后一项只是把与 \(z_1\) 相同的短臂核比在 \(z_0\) 上取值；两者误差用 (12)。

令
\[
       \lambda=\omega\wedge\omega^\top,\qquad
       \rho=d\lambda/d\omega,\qquad
       Y=\sqrt r\, V+G,\qquad G\sim N(0,I_M)
\]
其中 \(G\) 独立，\(r>0\) 先固定。截取只作用于检验函数，\(Y\) 以及整场的分布保持原样。设
\(I_d=I(Y;z_1\mid z_0)\)，\(W_d=E_\omega\rho\, u\cdot w\)。则
\[
 r W_d^2\le 2 I_d
       \left\{ E_\omega\|w\|^2+
                  r E_\omega w^{\mathsf T}Q^+_1 w
                    + C_{R,r} a^{3/2}\right\}.                       \tag{20}
\]

证明。令 \(\mathbb P\) 为 \((z_0,z_1,Y)\) 的真实律，\(\mathbb L\) 为给定 \(z_0\) 后让 \(Y,z_1\) 条件独立的乘积律，故 \(D(\mathbb P\Vert\mathbb L)=I_d\)。检验函数 \(L=\rho\, w\cdot Y\) 的均值差精确等于 \(\sqrt r\,W_d\)。对密度 \(p,q\) 和平方可积的 \(L\)，
\[
 D(p\Vert q)=\int_0^1 (1-h)
                  \int\frac{(p-q)^2}{(1-h)q+hp}\,dh
 \ \ge\ \frac{(E_pL-E_qL)^2}
                    {2\{(2/3)E_qL^2+(1/3)E_pL^2\}} .
\]
第一式对 \(x\log x\) 用 Taylor 积分余项，第二式可直接在带权积空间作一次 Cauchy。二阶矩为零时只用相乘形式。

噪声的贡献在两律下都是 \(E_\omega \rho^2\|w\|^2\)。信号部分除以 \(r\) 后，真实律的费用至多 \(E_\omega w^{\mathsf T} Q^+_1 w\)。另一律的费用以 \(\rho^2\le\rho\) 给
\[
 \begin{split}
 E_\omega\rho^2 w^{\mathsf T}\widehat Q^+_0 w
  &\le \int w^{\mathsf T}\widehat Q^+_0 w\,d\lambda\\
  &=\int (p_1-p_0)^{\mathsf T} Q^+_0(p_1-p_0)\,d\lambda+O_R(a^{3/2})\\
  &=\int (p_1-p_0)^{\mathsf T} Q^+_1(p_1-p_0)\,d\lambda+O_R(a^{3/2})\\
  &\le E_\omega w^{\mathsf T} Q^+_1 w+O_R(a^{3/2}).
 \end{split}
\]
中间换端用 \(\lambda^\top=\lambda\)。各次换比由 (12) 和 \(\lambda\le\omega\) 得到。具体地 \(w,p_1-p_0\) 的 \(L^2\) 大小为 \(O_R(\sqrt a)\)，二者之差及 \(\widehat Q^+_0-Q^+_0\) 各分量为 \(O_R(a)\)。更换矩阵时可用一个 \(w\) 的逐点上界，另一个用 \(L^2\)。表中有 \(M\) 个分量，\(R\) 固定时这些因子都可放入 \(C_{R,r}\)。这样得到 (20)，累积误差在每条物理长度有限的弧上趋零。

## 2　两项费用的望远镜

对任意把 \(V,P\) 分到两臂的双片 \(z\)，记
\[
   H_z(V,P)=E\operatorname{tr}\{\operatorname{Cov}(V\mid z)
                                    E[PP^{\mathsf T}\mid z]\}.
\]
考虑一步中相同的 \(V,P\)。则精确有
\[
\begin{split}
 E_\omega u^{\mathsf T}Q^-_0u &= H_{z_0}(V,P)-H_{z_1}(V,P),\\
 E_\omega w^{\mathsf T}Q^+_1w &= H_{z_1}(P,V)-H_{z_0}(P,V),\\
 E_\omega\|w\|^2 &= E\|p_0\|^2-E\|P_1\|^2 .
\end{split}                                                        \tag{21}
\]
例如给定 \(z_0\) 分解 \(V\) 的条件协方差，得到 \(E[\operatorname{Cov}(V\mid z_1)+uu^{\mathsf T}\mid z_0]\)。乘 \(Q^-_0\) 后对第一部分改以 \(z_1\) 条件化，因 \(E[Q^-_0\mid z_1]=E[PP^{\mathsf T}\mid z_1]\)，即为第一式。第二式交换方向，第三式是反向正交投影。

设每步 \(|P_{t+a,i}-P_{t,i}|\le L_0 a\)，且所有被用到的 \(H\) 均至多 \(B\)，包括在需要时把 \(P\) 换为
\((P_{t+a}-P_t)/(L_0 a)\) 的两种次序。这里 \(L_0>0\) 固定，此假设可由时间平均与 [CROSS](../dual-innovation60/CROSS.md) 实现。\(H_z(V,P)\) 及 \(H_z(P,V)\) 分别是关于 \(P\) 的非负二次型。前者的双线性化来自 \(E[\operatorname{Cov}(V\mid z)]\) 在条件积分前对 \(P\) 的作用，后者来自中心化的条件协方差。故当 \(t\) 换到 \(t+a\) 且双片固定时，这两种费用各至多改变 \(2L_0 a B\)。同理 \(E\|E[P\mid z]\|^2\) 至多改变 \(2L_0a M\)。

固定 \(v\) 沿 \(t\) 增大作 \(x\) 步，\(V=\tau_aU\) 恒定，新的 \(z_0\) 正是前一步 \(z_1\)。从 (21) 得
\[
\begin{split}
  \sum_\sigma E_{\omega_x}u^{\mathsf T}Q^-_0u,\quad
  \sum_\sigma E_{\omega_x}w^{\mathsf T}Q^+_1w
          &\ \le (1+2L_0)B,\\
  \sum_\sigma E_{\omega_x}\|w\|^2
          &\ \le (1+2L_0)M.
\end{split}                                                        \tag{22}
\]
首行指两和各自的上界。固定 \(t\) 沿 \(v\) 减小作 \(y\) 步，\(P_t,U\) 都保持原位。相应三和对 \(v\) 求和后分别至多为 \(B,B,M\)。这里同时改变近端和远端会使一次望远镜的符号反转。先固定一端是 (22) 成立的关键。

## 3　两个方向各收一次热端

沿 (22) 中的任何一条链，\(Y\) 都可以取成同一个随机向量。由 \(Y\perp z_0\mid z_1\) 有
\[
             I_d=I(Y;z_1)-I(Y;z_0).
\]
故每条链的 \(\sum I_d\) 至多为终点互信息。近端链的终点双片为
\((X_{-s},X_v)\)，远端链的终点为 \((X_t,X_{\min\mathcal V-a})\)。两者与相应的 \(V\) 时带在两端都留有至少长 \(s\) 的空弧。用包含两张终点片的背面闭带和包含 \(V\) 的正面闭带，按[式 (18)](DRIFT.md)及数据处理，
\[
           \sum_\sigma I_x\le 2S(s),\qquad
           \sum_{v\in\mathcal V} I_y\le 2S(s).                       \tag{23}
\]
这一步不按标记维数 \(M\) 重复收费。

实际取短空弧长恰好 \(s\)，例如把含 \(V\) 的小带向近端延伸到 \(t+s\)。长空弧仍至少为 \(2s\)。于是按[式 (18b)](DRIFT.md) 还得到
\[
           \sum_\sigma I_x\le 3S(2s),\qquad
           \sum_{v\in\mathcal V} I_y\le 3S(2s).                     \tag{23b}
\]

在 (20) 以 \(r=1\) 沿两条链分别作 Cauchy，由 (22)–(23) 得
\[
\begin{split}
 \bar\sum |W_x|&\le2\sqrt{(1+2L_0)\,S(s)(M+B)}+o_R(1),\\
 \bar\sum |W_y|&\le (48/R)\sqrt{S(s)(M+B)}+o_R(1).
\end{split}                                                        \tag{24}
\]
第二行先固定 \(\sigma\) 求和再用 \((1/a)/|\mathcal V|\le24/R\)。若 \(S(s)\) 在所取固定盒上只知有限而未给一致上界，可将 \(o_R(1)\) 放在根号内的 \(M+B\) 之后。以下反证在每个固定盒上都有该上界。一般 \(r\) 时同样把 \(M+B\) 改为 \(M/r+B\)，误差可保留在根号内。用 (23b) 取代 (23)，则 (24) 的两行都可把 \(S(s)\) 换成 \(3S(2s)/2\)。这时只需对每个固定盒上的 \(S(2s)\) 给一致上界。

最后，式 (20) 还能完全省去 \(G\)。取 \(Y=V\) 时，两个检验二阶矩都只有信号部分，故只需 \(B\) 就能替代 (24) 中的 \(M+B\)。在有限盒内给定任一双片时，严格正的桥密度使各条件 \(V\) 律相互绝对连续。也可先保留 \(G\)，得到固定 \(r\) 的 \(M/r+B\) 形式，先细化再令 \(r\) 增大。该加强在 \(B\ge M\) 时不改变幂次。
