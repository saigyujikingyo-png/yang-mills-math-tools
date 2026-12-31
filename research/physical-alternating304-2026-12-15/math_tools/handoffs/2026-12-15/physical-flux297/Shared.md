# 将整排柱的旧墙同时计入

补 [奇偶式 FP1–9](Parity.md)。给同一原史、同一未筛选 \(\mu\)、同样截墙几何。\(b=L^2,\ w=1/M,\ 0<r<\delta<w/8\) 为预定参数。\(E\) 为原峰筛选事件，\(P=\mu(\cdot\mid E),\ \zeta=\mu(E)^{-1}\le3\)。本页的 \(W\) 是 [SR12](../physical-relay290/Grid.md) 的任意报告，须经由一个至多 \(e^{3b}\) 个取值的场函数生成。筛选事件及报告核在所需的有限平移群下均不变。仅有平均互信息 \(J\le3b\) 不足以援引本页关于截断的证明。\(J=I_P(W:\mathcal X)\) 为报告与整场的信息。

## 1　同时给内区后贴壁

把同一 \(x\) 柱两侧的完整墙记作 \(X_0\)。在 \(y\) 向取相邻的 \(k\) 根子柱，\(1\le k\le M\)，包含其全部 \(m_k=k+{\bf1}_{k<M}\) 堵 \(y\) 向壁。各壁上先去已给的边，再写 \(Y_t=(D_t,C_t)\)，\(D_t\) 离两堵 \(x\) 墙至少 \(\delta\)，其余是 \(C_t\)。\(B_t\) 是两侧距 \(r\) 的两张完整私截墙。记 \(\widetilde e_2(r;h)\) 为以 \(X_0,D_t\) 作条件，\(C_t,B_t\) 作交换，截至 \(h\) 的均值。贴壁宽不必小于新邻距。

各子柱的每堵 \(z\) 向墙的内区 \(U_{u,i}\) 距 \(x,y\) 壁均至少 \(\delta\)，合记 \(U\)。令 \(D=(D_t)_t,\ C=(C_t)_t\)。给 \(X_0,D,C\) 后各子柱独立，且一根子柱的条件律只用自己的四壁。故
\[
 \sum_{u=1}^k\mathcal T_u
    =i_{\rm TC}((U_{u,i})_{u,i}\mid X_0,D,C)
    \lessdot i_{\rm TC}((U_{u,i})_{u,i}\mid X_0,D)+i(U:C\mid X_0,D).
                                                              \tag{FS1}
\]
当 \(k<M\) 时余弧可另外积分，不需要将其内部变量都给出。\(\lessdot\) 与 FP2 相同。右侧第一项的均值是 \(O_{M,\delta}(T+L)\)。先沿 \(x\) 用 [FX12](Collar.md) 分离 \(X_0\) 和 \(D,U\) 全体，再沿 \(y\) 分离每堵 \(D_t\) 与每根子柱的内区，最后沿 \(z\) 对每根子柱的内区分开各墙。每步是**无条件**总相关的分组及上界。最后减去 \(X_0,D\) 内部总相关及非负互信息才得到所求条件界。

对 \(t\) 依次给 \(C_t\)。令 \(Q_t\) 是除本堵外的所有 \(D\) 和已给的 \(C\)。由于 \(U,Q_t\) 的所有支架都在两挡墙外，给 \(X_0,D_t,B_t\) 后 \(C_t\) 与 \(Q_t,U\) 独立。于是精确有
\[
 i(U:C_t\mid X_0,D_t,Q_t)
  =i(C_t:B_t\mid X_0,D_t)
   -i(C_t:Q_t\mid X_0,D_t)
   -i(C_t:B_t\mid X_0,D_t,Q_t,U).                              \tag{FS2}
\]
后两项各只须补一次真负部。对 \(h>0\)，
\[
 \sum_u \mathcal T_u^{[h]}
 \le \Big(\sum_u\mathcal T_u\Big)^{[kh]}+\sum_u(\mathcal T_u)_- .
\]
总负部均值至多 \(k\)。代入 FS1–2，以原分母做一次 SR14 给
\[
  E_\mu\mathcal T_1^{[h]}\le
    \min_{1\le k\le M}\frac{m_k}{k}\widetilde e_2(r;kh)
         +O_{M,\delta,r}(T+L).                                  \tag{FS3}
\]
特别 \(k=1\) 使 FP1、FP6 中的 \(s_2(r;h)\) 都可改为 \(\widetilde e_2(r;h)\)，无需 \(1/r\) 为偶整数。对 FP6 的两份 \(U_0,B^0\) 先仅保留这两组内区，再按同一分组运算。整网若只是对 \(\sum_u\mathcal T_u\) 作一次截断 \(a\)，取 \(k=M\) 后 FS1–2 直接给 \(M\widetilde e_2(r;a)\)。没有为各柱预留 \(a\) 后又用同一限额退回共享墙。

## 2　先抵掉一组报告

令 \(\ell\ge2\) 为每向用的错位份数，错位间隔 \(1/(\ell M)\)，有限整步相容，以下取偶数。通常 \(\ell=4\)。相应地本节 \(N=\ell M\)，定义
\[
 \rho=1-1/\ell,\quad a=3(\ell-1)b,\qquad
 D_j=M^{j-1}\big(\mathcal R_j(a)
               +{\bf1}_{j=3}\widetilde e_2(r;a)\big),\quad D_1=0.
\]
这里 \(\mathcal R_j(a)=E_\mu R^{[a]}\) 用 FP8 的整批实得比，取本节的 \(N\) 和实际墙距，允许 \(0<r<\delta<w/8\)。若 \(N\) 改变，按新间隔使用 FX12，固定几何的常数随之改变。原筛选与生成核只在选定平移群下使用。则
\[
 \boxed{\begin{aligned}
 I_P(W:G_{\rm all})&\le(1-\rho^d)J+B+O(T+L),\\
 I_P(W:Z_\Box)&\le(1-\rho^d/M^d)J+B/M^d+O(T+L),\\
 B&=\frac{\zeta}{\ell}\sum_{j=2}^d\rho^{d-j}D_j,\qquad
 \mathcal R_j(a)\le N e_j(a)+O(1).
 \end{aligned}}                                                 \tag{FS4}
\]
常数依赖 \(M,\ell,\delta,r\)，\(d\le3\)。这里的 \(B\) 为整网价格，和 [SR13](../physical-relay290/Grid.md) 的有限母报告分开记。

证明取 SR13 的 \(\Delta\)，对 \(\ell\) 个新网 \(Y_i\) 先将 \(i_P(W:Y\mid H)\) 中的首份 \(i_P(W:Y_1\mid H)\) 与正项抵掉，留下一个负条件信息密度，另有 \(\ell-1\) 份。每一份用母报告的 \(-\log P(\text{母报告}\mid H)\) 和一项真负部。因而 \(E_P(\Delta-a)_+\le C_\ell\)。沿 SR13 同一联合、边缘换律，只在完成截断后从 \(P\) 转至 \(\mu\)，上界系数 \(\zeta\)。将 \(\ell\) 组总相关归到各柱各墙，逐柱用 FP8。第三向的 \(\mathcal T\) 按整排 \(y\) 柱作一次 FS1–2，第二向直接用 FX12。这给
\(E_P\Delta\le\zeta D_j+O(T+L)\)，第一向全由 FX12 支付。对第 \(j\) 向保留
\[
 I_P(W:Y\mid H)\le J-I_P(W:H).
\]
令 \(I_j=I_P(W:G_{\le j})\)。于是
\(\ell I_j\le(\ell-1)I_{j-1}+J+\zeta D_j+O(T+L)\)。
以 \(I_0=0\) 迭代，再按 SR12 的末段扣去一根柱得 FS4。

在原 \(\ell=4\) 下，上截是 \(9b\)；对 \(d=3\)，整网与缺柱的 \(J\) 余量分别为 \(27/64\) 与 \(27/(64M^3)\)。代入 SR15 的同一固定试验和次序，右端可用
\[
 \frac{\theta v_1}{L}
    \ \le\ \frac{B}{\rho^d L^2}+o(1) .                         \tag{FS5}
\]
此式沿原 SR15 程序取任意固定的倍增数、先过层限再增倍数，\(B\) 中 \(\zeta\) 可统一用 \(2+o(1)\) 上界。几何、\(a\) 和未筛选律不随倍数变化。若更换 \(\ell\)，须先确认同一分色和筛选的平移不变输入，不能仅修改分母数字。上述证明并未证明贴壁试验的小量。
