# 半单部分与环面耦合时的真空和电通量修正

本页加强 [VACUUM](VACUUM.md) 和 [SECTOR](SECTOR.md)。保持 \(H\) 的真实 Wilson 价格，\(T=Z(H)^\circ,\ S=\prod K_a,\ \mathfrak h=\mathfrak t\oplus^\perp\mathfrak k\)。对实际匹配的价格取
\[
 \begin{split}
 p_H(\pi\exp q)&=\tfrac12|q|^2-P_H(q)+O(|q|^6),\\
 \widehat p(\exp q)&=\tfrac12|q|^2-P_{\rm prod}(q)+O(|q|^6),\\
       \Delta P&=P_H-P_{\rm prod},\qquad
       M_T=\mathbb E\,\nabla_{\mathfrak t}^2 P_H(Z).
 \end{split}                                                       \tag{1425}
\]
两份 \(P\) 都是四次齐次多项式，\(P_{\rm prod}\) 是简单因子各自四次项之和，因为比较环面用主角二次价格。**\(Z\) 是整个 \(\mathfrak h\) 的单位高斯**。记 \(u_i\) 如 (1384)，\(e_i=1-u_i\)。有
\[
 \boxed{\qquad
  \log\frac{\lambda_H}{\lambda_T\prod_a\lambda_a}
    = h^2 V\,\mathbb E\Delta P(Z)
                \sum_i (e_i^2+u_i^2-1)+O_*(h^2\kappa).
 \qquad}                                                           \tag{1426}
\]
并且，对任一固定 \(C_0<\infty\)，一致于 \(h|\xi|\le C_0\) 及 (1406) 的全部特征，
\[
 \boxed{\begin{split}
 \delta_{\ell,\chi}
  ={}&t_\ell+\frac{h^4}2\sum_{e=(x,i)} e_i
                                  \langle\xi_e,M_T\xi_e\rangle
                    -h^6\sum_e P_H(\xi_e,0)\\
    &\qquad +O_{*,C_0}(h^4\kappa|\xi|^2)+O(h^\infty).
 \end{split}}                                                      \tag{1427}
\]
这里 \(\kappa=(h^2/V)^{1/3}\)。特别是 \(\ell=0\) 的特征间差异仍只在超幂项中。纯环面可用 [CHARGE (1385)–(1386)](CHARGE.md) 更小的余项。当 \(T\) 为空时第二式只剩超幂结论。所有式子都按实际内积求导，容许格不正交。

## 1　单步真空矩的精度

用 \(\widehat\psi\) 表 \(\widehat B_1\) 的真空，\(\lambda_{\rm prod}=\lambda_T\prod_a\lambda_a\)。以下的 \(\mathbb E_{\rm prod}\) 取联合律
\[
       \lambda_{\rm prod}^{-1}
          \widehat\psi(\widehat X)\widehat B_1(\widehat X,\widehat Y)
                                      \widehat\psi(\widehat Y)
                                \,d\widehat X\,d\widehat Y .
\]
此处各个群因子独立，但同一群中的两个时间片按转移耦合。定义
\[
      Q_e=h^{-1}\log(\widehat Y_e\widehat X_e^{-1}),\qquad
      F_f=h^{-1}\log P_f(\widehat X).
\]
短对数以外可按零延拓，所有固定次数多项式矩只受超幂误差。对这类矩，删去 (1407) 及小磁面域以外的部分也只给超幂误差。确实各短对数除 \(h\) 至多 \(C/h\)，域外核的范数尾见 (1380) 与 (1409) 的证明。

令 \(P\) 为固定二次或四次齐次、\(\operatorname{Ad}(\widehat H)\) 不变的实多项式。若 \(e\) 沿方向 \(i\)，\(f\) 在 \(ij\) 面内，\(k\) 是另一方向，则
\[
 \begin{split}
   \mathbb E_{\rm prod}P(Q_e)&=\mathbb E P(\sqrt{e_i}\,Z)+O_*(\kappa),\\
   \mathbb E_{\rm prod}P(F_f)&=\mathbb E P(\sqrt{u_k}\,Z)+O_*(\kappa).
 \end{split}                                                       \tag{1428}
\]
误差对同一有限维多项式空间由系数范数线性控制。环面单独由 (1387) 及主角二次真空与振子首态的超幂相对精度得出。后者直接用 (1381)–(1383) 的主角二次范数比较及 \(c/L\) 首隙于零特征，另以 (1380) 去掉原域外剩余。即在 (1378) 的零特征图内，按半密度取的真空与 \(\psi\) 的二范数差为 \(O(h^\infty)\)。

下面核对简单因子的有限阶输入，避免把测试 Gaussian 矩直接当作真空矩。固定一个简单因子，匹配度量后可直接使用该度量的正交坐标和 \(h\)。若改回它原来的实迹内积和步长 \(h/\sqrt{c_a}\)，则只差固定相似倍数，缩放后的正交坐标相同。用 [SERIES (1)–(6)](../spatial-shape72/SERIES.md) 的 \(u\asymp\sqrt\kappa,\ \tau\asymp h\)，取慢基态乘快真空的零阶列 \({\cal I}v_0\)。由 [REDUCE 第 3 节](../spatial-shape72/REDUCE.md) 的 \(N=1\)，存在范数误差 \(O_*(u^4)\) 的真空近似本征方程，近似列与 \({\cal I}v_0\) 差 \(O_*(u^2)\)，因为两次有限酉消元均从 \(u^2\) 开始。这里取平凡中心特征，实际首值与其余谱相距至少 \(c u^2\) 倍快首值。按谱投影取相位，原归一首态与 \({\cal I}v_0\) 的二范数差至多 \(O_*(u^2)\)。插入多项式先在总磁电距至多 \(2r\) 的域截断，其上绝对值至多 \(O_*(1)\)。正核支配使这份向量误差在矩中仍为 \(O_*(u^2)\)。再恢复被截的尾，只需用刚才的超幂核尾。

在 \({\cal I}v_0\) 的一步式中插入 \(P\)。插入对同时规变不变，可与 (6) 的根规范和公共左规变一起处理。对称性、有限阶余项与 (6) 的证明相同，细节如下。在固定小球短对数上，电边、磁面群字的对数都从 \(u^3\) 起，除 \(\tau\) 后有光滑延拓，每个固定次导数由 \(L\) 和输入变量的固定多项式控制。因而对 (6) 的测试积分乘上此多项式后，保留至 \(u^1\) 的余项为 \(O_*(u^2)\)。所需尾只多一个固定多项式，远处可先用 \(C h^{-4}\) 乘任意阶尾界。按 [SERIES (7)](../spatial-shape72/SERIES.md)，同时将 \(u\)、慢位移、两个快端点和根规变的缩放变量都反号，真实两端群元不变，\(\tau\) 反号，故此偶插入保持不变。慢基态不依赖快变量，参考 Gaussian 联合律在该反射下不变，于是一次项精确为零。

常项电量为快差、根规变的站梯度与慢常值位移之和，三份分别补出 (1387) 中横向、纵向和常值的方差。磁量为快端点旋度。完整计算见 [ORDER (1190)](../small-shape75/ORDER.md)，其中该轮的慢小参数记号对应这里的 \(\kappa\)。电、磁方差在每色分别为 \(e_i,u_k\)。单因子插入因此满足 (1428)。对群的直积，将多项式分解为各因子的分次齐次乘积，并在每个简单因子独立作伴随平均。任一简单因子的一次不变量为零。总次数至多四且为偶，若有三次的简单因子，剩余的一次只能来自环面，其均值因中心反号精确为零。于是只需刚证的偶插入，取直积即得两式。两个端点的磁量边缘相同。

## 2　真空去共同标量后的相对系数

在 (1408) 的零磁通保留域内，单边电归一的 Laplace 比较可多取一阶
\[
    \log\frac{z_H}{|C|\widehat z}=h^2\mathbb E\Delta P(Z)+O(h^4).
\]
单位支上的 Haar 在两边只差常数，二次 Haar 系数相同，价格差从四次开始。因此在同一域内
\[
 \begin{split}
  A_1/\widehat B_1
    &=1+h^2 {\cal P}+O_*(h^4),\\
 {\cal P}&=\sum_e\Delta P(Q_e)
      +\tfrac12\sum_f\big(\Delta P(F_f)+\Delta P(F'_f)\big)
                        -E\,\mathbb E\Delta P(Z),
 \end{split}                                                       \tag{1429}
\]
其中 \(F'\) 取下一片。余量由 \(r/h=R_*\) 的多项式界直接给出，域外在两侧矩中按第 1 节处理。

在上层全中心平凡、Gauss 不变子空间，\(\widehat B_1\) 的首值是 \(\lambda_{\rm prod}\)，谱隙至少 \(c\Lambda_H\kappa\)，同 [SECTOR 第 4 节](SECTOR.md)。由 (1409) 和 [CHARGE 第 2 节](CHARGE.md) 的初等扰动估计，
\[
   \|f_*-\widehat\psi\|=O_*(h^2/\kappa),\qquad
   \frac{\lambda_*}{\lambda_{\rm prod}}
      =1+h^2\mathbb E_{\rm prod}{\cal P}+O_*(h^4/\kappa).
                                                                    \tag{1430}
\]
这里 \(\lambda_*\) 与真 \(\lambda_H\) 差 \(\Lambda_H O(h^\infty)\)。结合 (1428)，\(\mathbb E_{\rm prod}{\cal P}\) 等于
\(V\mathbb E\Delta P(Z)\sum_i(e_i^2+u_i^2-1)+O_*(\kappa)\)。因 \(h^2/\kappa^2=O_*(h^{2/3})\)，取对数和二阶扰动费用均在 (1426) 的余项内。

## 3　相位首支的扰动及混合 Hessian

在覆盖空间 \(A_1\) 上固定任一半单中心特征 \(\chi\)，允许比较的 \((0,\chi)\) 本身不下降。用 (1414) 去掉环面相位，在共同近区图上把相应核记为 \(A_{\ell,\chi}\)。由 (1409)、(1383) 和简单因子的首隙，\(A_{0,\chi}\) 有单重首值，谱隙至少 \(c\Lambda_H\kappa\)。把 (1418) 的环面相位置一，余下测试在上层这个扇区中，归一后 Rayleigh 商距 \(\lambda_*\) 至多 \(\Lambda_H O(h^\infty)\)。因 \(\lambda_*\) 是全表上端，这也给出 \(A_{0,\chi}\) 首态与该测试在相位对齐后的二范数差 \(O(h^\infty)\)。

考察 \(D=A_{\ell,\chi}-a_\ell A_{0,\chi}\)。由 (1416) 的核控制，
\(\|D\|\le\Lambda_H O_*(h^3|\xi|)\)。用 \(a_\ell A_{0,\chi}\) 作基准，二阶扰动费用至多 \(\Lambda_H O_{*,C_0}(h^6|\xi|^2/\kappa)\)。一阶项可对刚才的中心井测试计算。短步不换井标，因而两端相位精确相消，虚反对称核的贡献为零。再以 (1411) 恢复被截的 \(f_*\) 端点，只付超幂小量。逐核实部的范数上端为 \(\Lambda_H O_*(h^4|\xi|^2)\)，故用 (1430) 将两端改成 \(\widehat\psi\)，只付 \(\Lambda_H O_*(h^6|\xi|^2/\kappa)\)。通过 (1417) 和原截断尾，首支可以在 \(A_1\) 上计算。

以 (1429) 展开这份实部。直积电步在 \(v=P_K q_T\) 上为方差 \(h^2\) 的 Gaussian，与其他变量独立，撤掉截断的误差为超幂小。故乘
\(\cos\langle\xi,v\rangle-a_\ell\)
后，所有不依赖 \(v\) 的项都消失，只留下 \(P_H(Q_e)\)。逐核 \(O_*(h^4)\) 的余项还乘
\(\mathbb E|\cos\langle\xi,v\rangle-a_\ell|\le h^2|\xi|^2\)。
于是
\[
 \begin{split}
 \frac{\lambda_{\ell,\chi;0}-a_\ell\lambda_H}{\lambda_{\rm prod}}
    ={}&h^2\mathbb E_{\rm prod}
      \Big[(\cos\langle\xi,v\rangle-a_\ell)\sum_e P_H(Q_e)\Big]\\
       &+O_{*,C_0}(h^6|\xi|^2/\kappa)+O(h^\infty).
 \end{split}                                                       \tag{1431}
\]
精确地说，在上述相位矩中先用 (1378)–(1381) 的近区图。将环面两端改成无截断振子首态，核改成该图的无截断 Gaussian 步，只付多项式乘超幂尾。因为任何插入可先截于 \(O_*(1)\)，真空在此图内与振子首态二范数相差超幂，放回尾再按 (1387) 的高斯矩界。这样才使用 \(v\) 的独立性。没有对下层耦合的真电步直接假设独立。

对 \(v\) 作 (1391) 后的 Gaussian 多项式移位。保留实部等于只取偶次导数，逐边得
\[
 a_\ell\left\{-\tfrac12h^2\,\mathbb E_{\rm prod}
       \nabla_{\mathfrak t}^2 P_H(Q_e)[\xi_e,\xi_e]
                    +h^4 P_H(\xi_e,0)\right\} .
\]
中央方向被共轭逐点固定，所以 Hessian 收缩是二次伴随不变量。由 (1428)，其均值为
\(e_i\langle\xi_e,M_T\xi_e\rangle+O_*(\kappa|\xi_e|^2)\)。代回 (1431)，除以 \(a_\ell\lambda_H\) 并取对数，分母比较和平方余项各至多 \(O_{*,C_0}(h^6|\xi|^2)\)。因 \(h^6/\kappa=O_*(h^4\kappa)\)，得到 (1427)。

例如 \(U(2)\) 基本归一实迹，实中心坐标 \(t\) 与半单向量 \(x\in\mathbb R^3\) 均已按单位 Hessian 归一。真实价格为 \(1-\cos t\cos |x|\)，故 \(P_H=(t^4+6t^2|x|^2+|x|^4)/24\)。于是
\(M_T=\mathbb E(t^2+|x|^2)/2=2\)。
若只在中心圆上求这个 Hessian 均值，会误得 \(1/2\)。比较群取主角圆与基本归一的 \(SU(2)\)，则
\(\mathbb E\Delta P=(3+6\cdot3)/24=7/8\)。这两份常数分别进入 (1427)、(1426)。
