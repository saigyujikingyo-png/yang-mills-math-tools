# 固定物理宽度上的原标量扩散判据

[CURVATURE](CURVATURE.md) 的 (G73) 允许检验全盒的低谱密度。这里给完全局部的另一路。只看原 Wilson 权下的带权**标量**条件扩散。前例 [第 86 轮 PATCH](../physical-block86/PATCH.md) 用固定物理块的条件期望投影，本页用每根原边的微分、时间中点和共面混合 Hessian。局部带内仍是原裸参数。下述条件尚未得到验证。

## 1　四维小盒

固定物理宽度 \(L>0\)，取整数 \(M\sim L/a\)。在每根轴取 \([0,M]\)，以边中点 \(x_e\) 为坐标。权为
\[
     \chi(e)=\psi(x_e/M),\qquad
 \psi(x)=r(x)(1-r(x)),\qquad
 r(x)=\min_i\{x_i,1-x_i\}\quad (x\in[0,1]^4),
\]
盒外取零。最大权 \(1/4\)。它在棱角的最小正值仍是常数乘 \(M^{-1}\)，避免四个独立消失因子相乘。更新所有正权边，固定其余边，取**真条件律**。外框实际只需各邻面上被冻结的边。单边扩散 \(A_e=D_e^*D_e\)，\(D_e=\beta^{-1/2}\nabla_e\)。检验
\[
 \boxed{\displaystyle
 \sum_e\chi(e)\|D_e f\|_{2,b}^2
                  \ge\frac{\kappa}{M^2}\operatorname{Var}_b f ,
                \qquad \kappa>12 .}                               \tag{G77}
\]
要求同一个 \(\kappa\) 在所用原格和几乎所有外框 \(b\) 上成立。只需检验对所有盒内顶点规变不变的函数。固定 \(L\)，沿无界原盒列且每盒任意细处满足此条件即可得到
\[
                \inf_\xi\Delta_\xi\ge
                          \frac{\sqrt{8(\kappa-12)}}{24L}.        \tag{G78}
\]
本页只使用冻结外框，不改变原格拓扑定义，未在桥内部投掉长程拓扑模式。

## 2　原微分的平方恒等式

将 \(\chi\) 沿原格全部整格平移，记权为 \(\chi_j(e)\)，
\(A_j=\sum_e\chi_j(e)A_e\)。由对称性
\[
      b_M=\sum_j\chi_j(e),\qquad c_M=\sum_j\chi_j(e)^2
\]
均与边无关。原环面各边只需大于 \(2M+4\)。置
\(d_{ef}=\sum_j(\chi_j(e)-\chi_j(f))^2\)。对光滑全场函数 \(F\) 展开平方，
\[
   \sum_j\|A_j F\|^2
     =c_M\|AF\|^2
       -\tfrac12\sum_{e,f}d_{ef}\Re\langle A_e F,A_f F\rangle .
\]
在 \(e\ne f\) 时有严格的混合项公式
\[
 \Re\langle A_e F,A_f F\rangle
    =\beta^{-2}\|\nabla_f\nabla_e F\|^2
     +\Re\langle D_e F,(\mathrm{Hess}\,S)_{ef} D_f F\rangle .      \tag{G79}
\]
在第一根边分部，\(A_f\) 与 \(e\) 的导数交换只多出漂移的导数，再在第二根边分部即得。相同边的项因 \(d_{ee}=0\) 消失。记 \(n_{ef}\) 为两根不同边共面的张数，\(n_{ee}=0\)。由 (G75) 所用的单面 Cauchy，Hessian 块范数至多 \(n_{ef}\)，因而
\[
 \sum_j\|A_j F\|^2
   \le c_M\|AF\|^2+
            \tfrac12\max_e\sum_f n_{ef}d_{ef}\,\|DF\|^2 .          \tag{G80}
\]
特别相距很远的混合导数全都有利，未作绝对值并合，也未假设两个带投影对易。

设 \(F\) 规范不变。每个条件问题中，冻结外框后的 \(F\) 均在允许的子空间，条件扩散 \(A_j\) 保持它。由 (G77) 及条件谱演算，
\[
        \sum_j\|A_j F\|^2\ge \kappa b_M M^{-2}\|D F\|^2 .
\]
合入 (G80) 即给 \(A\) 在规范不变子空间、常数以外的谱下端
\[
              \frac{\kappa b_M/M^2-\frac12
                         \max_e\sum_f n_{ef}d_{ef}}{c_M}.          \tag{G81}
\]

## 3　四维费用及时间带费用

四维盒内按均匀 Lebesgue 测度，\(u=1-2r\) 的密度是 \(4u^3\)，\(\psi=(1-u^2)/4\)，\(|\nabla\psi|=u\) 几乎处处。所以
\[
  \int\psi=1/12,\quad \int\psi^2=1/96,\qquad
              \int|\nabla\psi|^2=2/3 .
\]
于是 \(b_M/M^4\to1/12,\ c_M/M^4\to1/96\)。对共面两边取同一小面上的中点差 \(v\)，有
\(d_{ef}/M^2\to\int(\partial_v\psi)^2=|v|^2/6\)。确实各分区上是普通差商和 Riemann 和，跨越有限多张分界面的 \(O(M^3)\) 项可用 Lipschitz 常数估计。每根边六张面，每张另有一条对边中点差平方 1 和两条邻边差平方 \(1/2\)。故 \(\frac12\max_e\sum_f n_{ef}d_{ef}/M^2\to1\)。代回 (G81) 得全谱下端 \(M^{-2}[8(\kappa-12)+o(1)]\)，取 [CURVATURE (G74)](CURVATURE.md) 即得 (G78)。

**只有时间方向冻结的版本。** 在 \(0\le u\le1\) 取 \(\psi(u)=u(1-u)\)，其余为零。对两张片固定其空间边，保留内部所有空间边和全部桥内时间键。按时间中点 \(u=t_e/M\) 取权。为了让 \(c_M\) 对空间、时间边完全相等，给所有时间边的权再乘
\[
  \left(
  \frac{\sum_{j=0}^{M}\psi(j/M)^2}
       {\sum_{j=0}^{M-1}\psi((j+1/2)/M)^2}\right)^{1/2}.
\]
该因子为 \(1+O(M^{-2})\)，用梯形和中点公式即得。\(b_M\) 改取两类边的较小者。此时 \(b_M/M\to1/6,\ c_M/M\to1/30\)，而 \(M d_{ef}\to |v_t|^2/3\)。空间边有两条同向对边相隔整步、四条邻边相隔半步，时间边有十二条邻边相隔半步，故 \(\frac12 M\max_e\sum_f n_{ef}d_{ef}\to1/2\)。同样的 (G77) 若在这份端片条件问题成立，只需 \(\kappa>3\)，就给
\[
                \inf_\xi\Delta_\xi\ge
                          \frac{\sqrt{5(\kappa-3)}}{24L}.         \tag{G82}
\]
时间宽度固定，另三边仍是原空间体积。单纯空间平均的桥隙下端不能直接代替逐边界的 (G77)。

## 4　在实际平衡律上看低桥方向

还有一种保留真实外框概率的必要条件。定义 \(P_j\) 为条件 \(A_j\) 在 \((0,\kappa/M^2)\) 的谱投影，按冻结外框作直积分。设 \(F\) 落在原 \(A\) 的 \((0,\lambda^2a^2]\) 规范不变子空间。则
\[
 \frac{\sum_j\langle F,A_j P_j F\rangle}
      {\sum_j\langle F,A_j F\rangle}
 \ \ge\
 \begin{cases}
      1-(12+\lambda^2 L^2/8)/\kappa-o(1),&\text{四维盒},\\
      1-(3+\lambda^2 L^2/5)/\kappa-o(1),&\text{时间桥}.
 \end{cases}                                                     \tag{G83}
\]
对非零 \(F\)，分母正。因为上部谱给
\(\sum_j\|A_j F\|^2\ge\kappa M^{-2}\sum_j\langle F,A_j(I-P_j)F\rangle\)，再用 (G80) 即可。(G73) 说明若有指定低谱，不仅须有若干异常外框，上面能量份额还须在至少 \(c_\lambda R^4\) 维的同一子空间内**对每个方向**成立。该份额含输入的条件梯度，不能改成异常外框的裸概率。这是无需将全部边界最差值当作物理典型值的一项替代检验。

