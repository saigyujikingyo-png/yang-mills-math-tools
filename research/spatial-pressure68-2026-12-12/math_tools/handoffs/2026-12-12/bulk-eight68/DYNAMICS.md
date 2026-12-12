# 原平行热浴的完整端点费用

按 [SPECTRUM](SPECTRUM.md) 只更新一个正轴的所有原边 \(B_i\)。令 \(k\) 固定，\(H_z\) 如 [POSTERIOR](POSTERIOR.md)。考虑两个原观测
\[
          f_1=\pi(H_o),\qquad
          f_2=\pi(H_o(X_k)_{S_0}H_z^{-1})
\]
其中 \(S_0:o\to z\) 是上片的任一固定有限路。取 \(j_1=\delta_o\)，\(j_2=\delta_o-\delta_z\)，并记
\[
       K_j=k\mathcal C_\pi\langle j,\mathscr G_3 j\rangle .
\]
仍为紧连通半单 \(G\)、固定不可约表示 \(\pi\)。给定两片 \(\mathcal H_k\)，若为 \(f_2\) 或 \(\pi\) 的中心作用平凡，称为第一种情况。有
\[
 \boxed{\ \ \beta E\operatorname{Var}(f\mid\mathcal H_k)
       \ \longrightarrow\ K_j,\qquad
     \beta\langle f,(I-e^{-t_\beta B_i})f\rangle
       \ \longrightarrow\ K_j,\quad t_\beta\to\infty .\ \ }         \tag{907}
\]
第一种情况允许 \(t_\beta=\infty\)。另一种情况是中心作用非平凡的 \(f_1\)，此时 \(E\operatorname{Var}(f_1\mid\mathcal H_k)=1\) 精确成立，但第二个极限仍在
\[
   t_\beta\le T_*=\exp(\beta^{6/5})
   \quad\text{或在 [BARRIER](BARRIER.md) 的条件下}\quad
                   t_\beta\le T_*=\exp(c\sqrt\beta\,L^2)            \tag{908}
\]
成立。\(L\) 是每个横向周期的原格长度，后一范围沿十月固定物理周期先细化。常数在选定群与中心分离阈值后固定。

## 1　共同的下端

式 (864) 在 \(i\) 轴的掩码下，流为 \(k\) 层不相交的 \(j\)。于是 (867) 的右端乘 \(k\)，得到任意 \(t_\beta\to\infty\) 的下极限至少 \(K_j\)。有限格上 \(B_i\) 的零空间恰为全体横片 \(\mathcal X\) 的函数。事实上 \(D_e f=0\) 对所有该轴边成立时，由原密度处处正，可改用产品 Haar 的坐标代数逐一消去这些边。于是无条件有
\[
   \langle f,(I-e^{-tB_i})f\rangle\le
       E\operatorname{Var}(f\mid\mathcal X)
                       \le E\operatorname{Var}(f\mid\mathcal H_k).
                                                                     \tag{909}
\]
这只用一次真实平行热浴，没有迭代两片边缘化的核。

## 2　两片已经足够

第一种情况的 \(f_1\) 由 (891) 和 (909) 即得。为处理任意 \(\pi\) 的 \(f_2\)，取两份给定 \(\mathcal H_k\) 后独立的真实样本，用撇号区分。二次条件方差为它们的均方差的一半。以 \(g_o=I,\ g_z=(X_0)_{S_0}\) 作 (884) 的框，取小邻域内的
\(v_o=\xi_o/\sqrt\beta,\ v_z=\xi_z/\sqrt\beta\) 及相应的 \(v'_o,v'_z\)。对于 \(z=o\) 且 \(S_0\) 非空时，第二个坐标改取 \(\operatorname{Ad}_{g_z}\xi_o/\sqrt\beta\)，因 \(g_z\to I\) 和二次矩一致可积，同样给所需联合极限。

令 \(D_w=H'_w H_w^{-1}\) 对 \(w=o,z\)。按 (885)，除概率 \(o(1/\beta)\) 外，有
\[
         g_w D_w g_w^{-1}
                  =c_w\,\exp(v'_w)\exp(-v_w),\qquad c_w\in Z.
\]
可预选任意足够小的固定邻域。由 (840) 对固定宽带，
\[
       H_o(X_k)_{S_0}H_z^{-1}g_z^{-1}=I+O_{L^p}(\beta^{-1/2})
\]
这里群差按忠实表示计算，带撇号的同样成立。因此 \(D_o\) 与 \(g_z D_z g_z^{-1}\) 之差为 \(O_{L^p}(\beta^{-1/2})\)，选足够大的固定 \(p\) 使不同的 \(c_o,c_z\) 只在概率 \(o(1/\beta)\) 的事件上出现。共同中心在 \(f'_2\) 中精确消去。故
\[
  \sqrt\beta(f'_2-f_2)\pi(g_z)^{-1}=
     d\pi(\xi'_o-\xi_o-\xi'_z+\xi_z)+o_{L^2}(1).
\]
二次 Taylor 余项由 (885) 第三行控制，乘真实带矩阵代替单位的误差由同一四次矩及带的四阶矩控制。管外事件用有界的真实矩阵与 \(\sqrt\beta\) 倍截断对数即可。给定 \(\mathcal H_k\) 后独立的两份向量，条件 \(W_2^2\) 到独立双份 Gaussian 的平均费用至多是 (884) 的两倍。因此上述右端均方极限为 \(2K_{j_2}\)。这证明了余下的第一种情况。

## 3　共同中心未被报告时

令 \(Y=\pi(P_{o,*})\)，以 [POSTERIOR (891)](POSTERIOR.md) 的最近真实 lift 作辅助向量。沿真实平行热浴，\(P_o\) 不变。若在首末两个时刻 \(H_o\) 都很靠近 \(P_o\) 的某个代表，且两时刻的 \(H_o\) 也相近，则这两个代表必为同一元。前两项的失败概率由 (885) 给 \(o(1/\beta)\)。后一项只需对固定 \(k\) 个实际垂直链接各取足够小的固定阈值，由 (856) 或 (912) 并合。因此
\[
       \sup_{t\le T_*}\langle Y,(I-e^{-tB_i})Y\rangle=o(1/\beta).
\]
左端用平衡耦合写成均方改变的一半。正收缩
\((I-e^{-tB_i})^{1/2}\)
的三角不等式与 (891) 直接给
\(\limsup_\beta\sup_{t\le T_*}\beta\langle f_1,(I-e^{-tB_i})f_1\rangle
 \le K_{j_1}\)。这一步保留系数一。若直接对两个时刻分别作误差三角再平方，会多一倍。

## 4　正谱的分离

取第一种情况的 \(\chi_\beta=0\)，其余情况取 \(\chi_\beta=T_*^{-1/2}\)。对任意有界连续 \(\psi\)，
\[
 \boxed{\quad
   \lim_\beta\beta\langle f,\mathbf1_{(\chi_\beta,\infty)}(B_i)
                                      \psi(B_i) f\rangle
     = k\mathcal C_\pi\int\frac{|\widehat j(q)|^2}{\lambda_3(q)}
                        \psi(\lambda_3(q)/6)\,\frac{d^3q}{(2\pi)^3}.
       \quad}                                                       \tag{910}
\]
对离零固定距离的连续截断直接用 (864)，刻画总质量的下端。第一种情况的总质量上端由 (907) 在 \(t=\infty\) 得到，其余情况在 \(t=T_*\) 用
\(1-e^{-t\lambda}\ge1-e^{-\sqrt{T_*}}\) 对全部 \(\lambda>\chi_\beta\) 成立即得。极限密度在零附近可积，质量一致便给所有有界连续测试。

中心作用非平凡的 \(f_1\) 按全部横片给定时仍有均值零，故完全没有零空间投影。在 [BARRIER](BARRIER.md) 和 [SWEEP](SWEEP.md) 的共同条件下，记 \(S_*=\sqrt\beta\,L^2\)，存在固定 \(0<c<C<\infty\)，使
\[
    \boxed{\quad
      \langle f_1,\mathbf1_{[\exp(-C S_*),\exp(-c S_*)]}(B_i)
                                       f_1\rangle\longrightarrow1 .
       \quad}                                                       \tag{911}
\]
上截止来自 (910)，下截止由 (925) 给出。该结论针对有界原开路的谱质量，不声称条件热浴在所有异常外部下有统一谱隙。若更新全部四轴，(874)–(875) 给同一个 \(f_1\) 的主频为正的常数倍 \(1/\beta\)，与 (911) 相距甚远。
