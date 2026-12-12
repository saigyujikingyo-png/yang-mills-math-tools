# 原热浴的加权正谱测度

沿用 [LOCAL](LOCAL.md) 中的原场。令 \(S_0\) 是任一固定格路，端点 \(x,y\) 可相同，允许回退。以 \(j\) 为其整数有向边表，\(f=\pi(U_{S_0})\)，\(\pi\) 为固定不可约表示。使用真实平衡与矩阵归一内积，故 \(\|f\|_2=1\)。取任意一组原边 \(J\)，在每个固定邻域中的成员随细化最终固定。把 \(P_J\) 记作一链上的坐标掩码。以
\[
  R_e=E[\,\cdot\mid\text{除 }e\text{ 外所有原边}],\quad
  D_e=I-R_e,\quad B_J=\sum_{e\in J}D_e,\quad
       j_J=P_J j,\quad L_J=\tfrac16 P_J d^*d P_J .
\]
这是每根保留原边独立速率一、未保留原边不动的真实单边热浴。\(L_J\) 用无限格的极限掩码。以 \(E_B(d\lambda)\) 记相应原格 \(B_J\) 的谱投影测度。对每一个固定有界连续函数 \(\psi\)，
\[
 \boxed{\quad
    \int\psi(\lambda)\,\nu_{\beta,J}(d\lambda)
      \longrightarrow
           \frac{\mathcal C_\pi}{6}
                    \langle j_J,\psi(L_J)j_J\rangle,\qquad
    \nu_{\beta,J}(d\lambda)=
               \beta\lambda\langle f,E_B(d\lambda)f\rangle .
       \quad}                                                      \tag{864}
\]
该测度在每个有限格只计严格正谱，不作物理时间或能量的重新抽取。零点可在极限形成原子。下面直接由真实单边投影证明。

## 1　一次更新的切向矩

固定一个包含当前计算所需边和其全部共面邻边的小盒，树规框固定在 \(x\)，令 \(V\) 表该框下的原配置。设 \(L_e=\Pi(\rho(V_e)-I)\)。下式在真实原样本的相同框架下，所有固定次 \(L^p\) 成立，
\[
  \big(D_e f\big)(V)=
      \frac{j_e}{6}\,d\pi\big((d^*d L)_e\big)+O_{L^p}(\beta^{-1}).
                                                                     \tag{865}
\]
为证，给原输入后再按一根 \(e\) 的条件律抽一次。**框架在这次重抽时保持原值。** 原坐标中的更新样本仍有原平衡律。新 \(V_e\) 的弦长在原框下也为 \(O_{L^p}(\beta^{-1/2})\)，因为它可以先与任一同面三边的乘积比较，差由更新后真实面给出，另外三条边仍有 (840)。这一步允许 \(e\) 原本是树边。对给定输入，变化后的条件律正是 \(V\) 的同一单边条件律，由固定规范变换的等变性。原作用的左乘导数为
\((d^*d L)_e+O_{L^p}(\beta^{-1})\)，重抽后的值也满足同一展开。其重抽条件均值精确为零，由 Haar 分部积分。由于 \(d^*d\) 的对角为六，得到
\(L_e-R_e L_e=(d^*d L)_e/6+O_{L^p}(\beta^{-1})\)，此式的 \(L_e\) 在重抽时按固定框计算。再用 \(f(V)=I+d\pi(\sum j_e L_e)+O_{L^p}(\beta^{-1})\) 即得 (865)。

设 \(\sigma\) 为固定有限二链，定义
\[
       f_\sigma(U)=
          \beta^{-1/2}d\pi\big(F(\sigma)\big)\, f(U).
\]
各 \(F_p\) 按固定小路搬到 \(x\)。两端规范变换作用与 \(f\) 相同。该函数在恒等场的一阶系数为 \(d^*\sigma\)，故 (865) 也适用 \(f_\sigma\)，以此表替代 \(j\)。特别令 \(\sigma_1=d j_J/6\)，则
\[
  B_J f=f_{\sigma_1}+O_{L^2}(\beta^{-1}),\qquad
  B_J f_\sigma=f_{d P_J d^*\sigma/6}+O_{L^2}(\beta^{-1}).          \tag{866}
\]
二式使用 \(\sqrt\beta(dL)_p=F_p+O_{L^p}(\beta^{-1/2})\) 和 (840)。误差都支撑在固定邻域内，且取范数前已恢复原框。虽然 \(B_J\) 的全空间范数可随体积增长，对任一固定支撑函数只需在其读取集内求和，每个 \(D_e\) 为收缩，施加一次以后支撑至多扩一圈。因此任意固定次迭代 (866) 仍有 \(O_{L^2}(\beta^{-1})\) 误差。

## 2　所有固定幂次

由 (841) 的投影乘子，对任意有限一链 \(b,c\) 有
\[
   E F^a(db) F^k(dc)\ \longrightarrow\
                          \delta_{ak}\langle b,d^*d c\rangle .
\]
因 \(d^*d\mathscr G_4 d^*d=d^*d\)。把 (865) 逐边平方，\(\sum_e\) 只需有限个位置，得
\(\beta\langle f,B_J f\rangle\to\mathcal C_\pi\|j_J\|^2/6\)。
对 \(r\ge1\)，由 (866)
\[
   \beta\langle B_J f,B_J^r f\rangle
                \ \longrightarrow\
            \frac{\mathcal C_\pi}{6}
                           \langle j_J,L_J^r j_J\rangle .
\]
这给 (864) 全部整数矩。总质量和一阶矩有界给紧性，更高一阶矩给各阶一致可积。因 \(\|L_J\|\le16/6\)，按高矩上端，任一子列极限支撑于 \([0,16/6]\)，故由多项式稠密确定极限。这里没有在整个原格假设 \(B_J\) 有有界的共同谱半径。

## 3　平行方向与三维端点

令 \(J\) 为所有轴 \(i\) 的正边，简记 \(B_i\)。不同 \(i\) 层不混合。在每个层的掩码上有 \(L_J=\Delta_3/6\)，\(\Delta_3\) 为横向三维正 Laplace 算子。取 \(f=\pi(h_o)\)，或 \(f=\pi(h_o Y_{S_0} h_z^{-1})\)，后一种的 \(S_0\) 表从 \(o\) 到 \(z\) 的固定横向路。两者的 \(j_J\) 分别为 \(\delta_o,\delta_o-\delta_z\)。对任一固定 \(t>0\)，(864) 给
\[
 \boxed{\quad
 \lim_\beta\beta\langle f,(I-e^{-tB_i})f\rangle
       =\mathcal C_\pi\int_{[-\pi,\pi]^3}
         \frac{1-e^{-t\lambda_3(q)/6}}{\lambda_3(q)}
                 |\widehat j_J(q)|^2\,\frac{d^3q}{(2\pi)^3},
       \qquad \lambda_3(q)=4\sum_{j\ne i}\sin^2(q_j/2) .
       \quad}                                                      \tag{867}
\]
用的连续函数为 \((1-e^{-t\lambda})/\lambda\)，在零取 \(t\)。令 \(t\to\infty\) 后，得到的两个常数依次是
\(\mathcal C_\pi\mathscr G_3(0)\) 与 \(2\mathcal C_\pi(\mathscr G_3(0)-\mathscr G_3(z-o))\)。由正谱单调，这给任意 \(t_\beta\to\infty\) 的相同下极限下端。[POSTERIOR](POSTERIOR.md) 和 [CENTER](CENTER.md) 将给匹配上端。

## 4　全部原边

若 \(J\) 为全部原边，简记 \(B\) 表每根边速率一的全格生成元。\(L_J=d^*d/6\) 在一链空间的零投影为 \(d\mathscr G_4 d^*\)，因为非零频率处为纵向梯度投影，单点零频率的计数测度权在全空间 Fourier 积分中为零。于是 (864) 的极限测度在零位有质量
\[
      \frac{\mathcal C_\pi}{6}
                \langle d^*j,\mathscr G_4 d^*j\rangle
              =\frac{\mathcal C_\pi}{3}
                             (\mathscr G_4(0)-\mathscr G_4(x-y)).
                                                                     \tag{868}
\]
这是闭路时为零的**加权谱**原子。对开路，[WARD](WARD.md) 还将确定该部分实际出现的时间和原未加权谱。
