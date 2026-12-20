# 一只短圆，长边可选，固定盒的指数为 \((H-1)/14\)

保留 [ONE](../physical-turnaudit103/ONE.md)、[LOCAL](../physical-turnaudit103/LOCAL.md) 和 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 的同一实表、全部 Gauss 根和支撑相前提。特别保留 [TRIANGLE (T10)](../physical-flataudit103/TRIANGLE.md) 的原格保正和整数平移。以下是条件定理，未证明实际 Wilson 读数满足所列条件。

尺度为 \(u_n=2^nu_0,\ u_0>0\)。每一项只读时间为 \(u_n\)、空间为 \(u_n(4,8,2H_n)\) 的短圆。令 \(\rho_n(H_n)\) 为沿长边半移的缝比，也就是两片联合律和半移一片后的亲和度。固定 \(n_0\)，置
\[
   c_n(H)=\frac{14}{H-1}\,b_n(H),\qquad
   b_n(H)=-\log\rho_n(H),\qquad
   V_N=\sum_{n_0\le n<N}c_n(H_n).
\]
若有非减列 \(U_n\) 使 \(16\le U_n\le H_n\le2U_n\)，则
\[
  \boxed{\qquad
      \sum_{N\ge n_0}\frac{e^{-V_N}}{1+V_N}=\infty
      \quad\Longrightarrow\quad
      \text{严格初值成立，故 }\inf_\xi\Delta_\xi>0 .
  \qquad}                                                     \tag{1}
\]
由 BRIDGE 同时得到原盒次立方热上端。累计费中若出现无穷，之后的级数项为零。所有选择都在同一张表上。每个有限前缀先固定有限形状、周期和半移，再按原两层限序取值。

* 固定 \(H\ge16\) 时，\(\prod_{n_0\le i<N}\rho_i(H)\ge c N^{-(H-1)/14}\) 最终成立即足够，\(c>0\)。原来的长边 32 对应 \(15/14\)，改为 64 时给 \(31/14\)，改为 128 时给 \(63/14\)。这三条的观测空间不同。没有把新指数移植给原来的 32。
* 固定 \(U=16\) 时，各尺度可在长边 \(32\) 至 \(64\) 之间独立选读，取最小的 \(c_n\)。也可在每个 \([U_n,2U_n]\) 取下确界，用可和的正误差选择近似极小点。非减的 \(H_n\) 可取 \(U_n=H_n\)。一般条件等价于 \(H_n\ge16,\ H_n\ge\frac12\max_{n_0\le i\le n}H_i\)，取 \(U_n=\max(16,\frac12\max_{n_0\le i\le n}H_i)\)。
* 单独给出 \(\liminf_N(V_N-\log N+\log\log N)<+\infty\) 也足够。否则若级数收敛，非增项满足 \(N e^{-V_N}/(1+V_N)\to0\)，和该子列矛盾。
* 对固定 \(H\)，[ONE 的公平位实验](../physical-turnaudit103/ONE.md) 可逐字改用新盒。以 \(2\bar p_N\) 代换累积乘积仍足够，因为 \(2\bar p_N\le\prod_i\rho_i(H)\)。对变化的 \(H_n\)，可直接累计各尺度各自公平位的两倍误判率所给的上界费用。后一种实验没有把各尺度的不同幂合成同一枚公平位。

## 1　换轴和两个普通方向

令 \(\mathcal F_n(\mathbf x)=\log Z(u_n\mathbf x)\)，只扣同一无限体积项。定义
\[
 \begin{array}{ll}
 G_n(x)=\mathcal F_n(2,4,8,x),& p_n=G_n(1),\\
 R_n(x)=\mathcal F_n(1,4,8,2x),&
 f_{n,H}(t)=\mathcal F_n(t,4,8,2H),\\
 d_n(H)=G_n(H),& s_n(H)=R_n(H).
 \end{array}
\]
普通盒逐轴凸，\(G_n(16)=p_{n+1}\)，\(R_n(1)=p_n\)。还有
\[
       f_{n,H}(1)=s_n(H),\qquad
       f_{n,H}(2)=G_n(2H),\qquad
       f_{n,H}(16)=d_{n+1}(H).
\]
带半移只作 [SEAM (1)](../../2026-12-13/physical-shear86/SEAM.md) 的有向换轴
\((1;2H\mid4,8)\mapsto(H;2\mid4,8)\)，在新方向去缝得
\[
          s_n(H)-d_n(H)\le b_n(H).
\]
未从单行删去各自首值。有限实数 \(H\) 允许先在共同格上按目标长度逼近并对准半移。

置
\[
 q_n(H)=\frac{H p_n-d_n(H)}{H-1},\qquad
 C_n(H)=\frac{14}{H-1}[s_n(H)-d_n(H)]\le c_n(H).
\]
\(q_n(H)\) 是 \(G_n\) 两点割线的零截距。因首值归一对数迹非负非增，\(q_n(H)\ge0\)。由凸性，随 \(H\) 非增。

## 2　余量恒等式

以下 \(\Delta q_n(H)\) 指先固定同一 \(H\) 再作 \(n+1\) 减 \(n\)。定义
\[
\begin{split}
 \alpha_n(H)&=p_n+\frac{15}{H-1}(d_n(H)-p_n)-p_{n+1}
               =15[q_n(16)-q_n(H)],\\
 \beta_n(H)&=G_n(2H)-d_n(H)-\frac{H}{H-1}(d_n(H)-p_n),\\
 \gamma_n(H)&=\frac{14s_n(H)+d_{n+1}(H)}{15}-G_n(2H).
\end{split}
\]
三项由 \(G_n\) 在 \(1,16,H\) 及 \(1,H,2H\) 的凸性和 \(f_{n,H}\) 在 \(1,2,16\) 的凸性非负。直接消元给
\[
 \boxed{\quad
 D_n^*(H):=C_n(H)-\Delta q_n(H)
    =\frac{H\alpha_n(H)+15\beta_n(H)+15\gamma_n(H)}{H-1}\ge0 .
 \quad}                                                          \tag{2}
\]
特别地 \(D_n^*(16)=\beta_n(16)+\gamma_n(16)\)。星号量与 ONE 的 \(D_n=\log(X_n/Y_n)\) 分开。

**把余量送回 32 的原盒。** 对 \(R_n\) 用从 1 出发的割线斜率非减，得到
\[
 C_n(16)\le C_n(U)+\tfrac{14}{15}\alpha_n(U)\qquad(U\ge16).
\]
同时 \(\Delta q_n(16)-\Delta q_n(U)=(\alpha_{n+1}(U)-\alpha_n(U))/15\)，所以
\[
   0\le D_n^*(16)
       \le D_n^*(U)+\alpha_n(U)-\alpha_{n+1}(U)/15
       \le 2D_n^*(U).                                             \tag{3}
\]
这里 \(\alpha_{n+1}(U)\) 的形状仍为 \(U\)。

**允许每步在一倍区间内选读。** 若 \(U\le H\le2U\)，凸性给
\[
 \frac{G_n(H)-p_n}{H-1}-\frac{G_n(U)-p_n}{U-1}
   \le \frac{H-U}{U(H-1)}\beta_n(U).
\]
左端非负，\(R_n\) 的同类差也非负。因此
\[
 \begin{split}
  c_n(H)-\Delta q_n(U)
     &\ge D_n^*(U)-\frac{14(H-U)}{U(H-1)}\beta_n(U)
       \ \ge\ \tfrac8{15}D_n^*(U).
 \end{split}                                                       \tag{4}
\]
最后一项所占 \(\beta_n(U)\) 系数的比例至多
\(\tfrac{14}{15}\tfrac{U-1}{2U-1}<7/15\)。记
\[
 Q_n=q_n(U_n),\qquad E_n=Q_n+c_n(H_n)-Q_{n+1}.
\]
因 \(U_n\) 非减，\(Q_{n+1}\le q_{n+1}(U_n)\)。故
\[
       E_n\ge\tfrac8{15} D_n^*(U_n)\ge \tfrac4{15}D_n^*(16),
       \qquad 0\le q_n(16)-Q_n\le E_n/8 .                          \tag{5}
\]
所有常数独立于形状和前缀。

## 3　小余量与整数恢复

这里 \(X_n,Y_n,y_n,D_n=\log(X_n/Y_n)\) 及 \(A_n\) 全用原盒 \(u_n(4,8,32)\) 的 [ONE](../physical-turnaudit103/ONE.md) 和 [SERIES](../physical-turnaudit103/SERIES.md) 记号。对足够小的 \(E_n\) 有
\[
 \boxed{\quad
 |Q_{n+1}-Q_n|+|y_n-Q_n|\le C E_n,\qquad
 D_n\le C E_n(1+X_n E_n).
 \quad}                                                          \tag{6}
\]

先由 [ONE (26)](../physical-turnaudit103/ONE.md) 的原始曲率估计
\(1-\rho_n(16)\le(15C_*/7)\gamma_n(16)\)，用 (5) 得 \(b_n(16)\le C E_n\)。**只在原盒使用这条动量定理。** 对 \(Q\) 的下向变化由费用非负直接有 \(Q_{n+1}-Q_n\ge-E_n\)。由
\[
 -E_n\le Q_{n+1}-Q_n
       \le\Delta q_n(16)+[q_n(16)-Q_n]
       \le \tfrac{14}{15}b_n(16)+E_n/8
\]
也得上向控制，且 \(-9E_n/8\le\Delta q_n(16)\le C E_n\)。于是
\[
 C_n(16)=\Delta q_n(16)+D_n^*(16)=O(E_n),\qquad
 y_n=q_n(16)+2[s_n(16)-d_n(16)]-\beta_n(16)=Q_n+O(E_n).
\]
最后直接调用 [ONE (27)](../physical-turnaudit103/ONE.md) 第一行的无斜率标量不等式
\(D_n\le C\gamma_n(16)(1+X_n\gamma_n(16))\)，得 (6)。不需要在变形后的超长空间套用未知的局部引理。

为完整说明求和，假设无严格初值，取 \(T_n=\sum_{n_0\le i<n} E_i\)，则 \(Q_n=Q_{n_0}+V_n-T_n\ge0\)。对任意有限前缀按 \(k=\lfloor V_n\rfloor,\ j=\lfloor T_n\rfloor\) 分段，每对至多一段 \([a,d]\)。令
\(L=Q_{n_0}+k+1-j,\ M=e^L\)。在段内 \(L\ge0,\ L-2\le Q_n\le L\)。末点另计，余点 \(a\le n<d\) 满足 \(\sum E_n\le1\)。删除 \(E_n>\delta/M\) 的点，至多 \((M/\delta)\sum_{a\le i<d} E_i\) 个。

每条未删串上由 (6) 有 \(X_n\asymp M,\ X_n-Y_n=O(\delta)\)，相邻 \(X_n\) 的绝对差也为 \(O(\delta)\)。按 [SMALL (16)](../physical-turnaudit103/SMALL.md)，\(X_n\) 到整数的距离为 \(O(\delta)\)。取固定 \(\delta\) 充分小，每串用同一正整数 \(m\asymp M\)，且 \(|y_n-\log m|+A_n\le C\delta/m\)，因为 \(A_n\le(8/3)D_n\)。由 [LOCAL (29)](../physical-turnaudit103/LOCAL.md)，每串长度至多 \(C(1+L)\)。故
\[
    d-a+1\le C(1+L)\Big(1+e^L\sum_{a\le i<d}E_i\Big).
\]
本段对 (1) 的贡献至多
\(C_{Q_{n_0}}\left(e^{-k}+e^{-j}\sum_{a\le i<d}E_i\right)\)。
固定 \(k\) 时 \(j\le Q_{n_0}+k+1\)。固定 \(j\) 时计入的步在该 \(T\) 区间内总和至多一。故对前缀的一致上界和 (1) 矛盾。

## 4　还可在精确读数上扣回曲率

若还读原盒的 \(\rho_n(16)\)，由 (5) 及原动量上端，
\[
  E_n\ge\frac{28}{225C_*}(1-\rho_n(16)).
\]
选择任一固定 \(0\le t<28/(225C_*)\)，则用
\[
      v_n=\max\{0,c_n(H_n)-t(1-\rho_n(16))\}
\]
代替 (1) 中的 \(c_n(H_n)\) 也足够。新的余量在
\([(1-225C_* t/28)E_n,E_n]\) 内，(6) 及求和保持。固定 \(H=16\) 时 ONE §5 的更大系数优先。此处截断确保累计费用非减，不能无条件把负的逐项费用直接代入分段。
