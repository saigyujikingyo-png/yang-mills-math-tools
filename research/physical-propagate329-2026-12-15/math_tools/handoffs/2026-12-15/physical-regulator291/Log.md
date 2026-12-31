# 库仑规的对数费用

本节细化 [Coulomb C19](Coulomb.md)。沿用同一原场、\(U_B,\mathcal E\)、无散度高斯及顶点 Haar 生成的**全盒参考律 \(Q\)**。记 \(L=\log(2\beta)\)、\(\ell=\log(2R)\)。在
\[
        4(b+3)\le R,\quad 32R\le N_{\min},\quad R^4 L\le\beta
\]
且 \(R\) 为充分大的二幂时，
\[
 \boxed{\quad
 I(U_B;\mathcal E)+D(\mathcal L(U_B)\Vert Q)
 \le C b^4\left(R^{-4}+\frac{L+\log^2(2R/b)}{\beta}\right).\quad}   \tag{D1}
\]
特别取 \(R\asymp\min(D,N_{\min},(\beta/L)^{1/4})\) 时，只需 \(b=o(R)\) 就趋零。这里 \(D\) 是记录到盒的距离，选择二幂时仍留 C1 的几何系数。因为 \((b/R)^4\log^2(2R/b)\to0\)，不能在这个推论里把 \(\log(2R/b)\) 粗换成 \(\log(2\beta)\)。

## 1　截断尺度和盒内投影

把 C2 的截断阈值 \(L\) 改为 \(K\sqrt L\)，\(K\) 取固定充分大的数，使
\(\Pr\{\mathcal M\ge K\sqrt L\}\le C\beta^{-40}\)，开集的阈值相应为三倍。C2 的梯度上端保留。以下令
\[
        \alpha=\sqrt{L/\beta},\qquad \mu=\ell\alpha,\qquad
        \rho=R\alpha.
\]
固定常数 \(K\) 吸收进 \(C\)。于是 \(R^2\alpha\le1\)。C3、C5–7 的证明逐字使用新的 \(\alpha,\mu\)，且 \(|C_x-T_x^0|\le C\rho\)，这是因为 \(\|r\|_\infty\le C b\alpha\)。C5 的 \(|A'_e|\) 和 \(|F'_f|\) 逐点上端分别变为 \(C\ell\sqrt L\) 与 \(C\sqrt L\)。C10 是全概率空间的估计，原样保留。

对 \(p=2,4,12\)，盒内算子 \(d_BN\) 的 \(\ell^p\) 范数有与 \(b\) 无关的上端。给出证明以核对边界和常数。\(p=2\) 是正交投影。固定输入和输出轴时，核 \(T(g,e)\) 对输入点再差分一次满足
\[
          |\nabla_e T(g,e)|\le C(1+|x_g-x_e|)^{-5},
\]
由 C4 的镜像和热核证明用到三阶即可。输入同轴边的起点表是边长 \(2b\) 或 \(2b+1\) 的四维直角顶点表。对任意阈值 \(t>0\) 证明弱一阶界。若整张表的 \(|f|\) 平均大于 \(t\)，用两张表体积可比即可。否则逐轴近半分割，遇 \(|f|\) 平均首度超过 \(t\) 的子盒停止。每个停止盒的平均至多 \(3^4 t\)，各轴长度比有数值上端。停止盒总体积至多 \(\|f\|_1/t\)。把这些盒内的 \(f\) 换为各自平均，余下各差 \(b_Q\) 盒内和为零。替换后的函数平方和至多 \(C t\|f\|_1\)，用二阶界处理。删去每只停止盒固定倍数的邻域，损失体积至多 \(C\|f\|_1/t\)。在补集上，将 \(T(g,e)\) 减去盒中心某格点的核，再按差分上端沿盒内路求和，得 \(\sum_{g\notin C Q}|Tb_Q(g)|\le C\|b_Q\|_1\)。这是因为直径 \(s\) 的盒支付 \(Cs\sum_{r\ge c s}r^{-2}\)。由此
\(\#\{|Tf|>t\}\le C\|f\|_1/t\)。

对 \(1<q<2\) 在 \(|f|>t\) 用上述弱界，在 \(|f|\le t\) 用二阶界，两项各取阈值 \(t/2\)。乘 \(q t^{q-1}\) 后积分，分别在 \(0<t<|f(e)|\) 和 \(t\ge|f(e)|\) 上得到 \(C_q\sum_e|f(e)|^q\)。四个轴向合并，利用投影自伴再对偶到 \(p>2\)。这给所需的固定 \(p\) 范数上端。

因此在开集内用 \(d_Br=d_BN(a+E(a,r))\)，余项的逐边上端
\[
 |E_e(a,r)|\le C b\alpha (|a_e|+|(d_Br)_e|)
\]
由 C3 的局部方程展开得到。吸收小量后
\(\|d_Br\|_{\ell^p(B)}\le C_p\|a\|_{\ell^p(B)}\)。开集内 \(|a_e|\le C\alpha\)，并且 \(\|\mathbf1_\Omega a_e\|_{L^p}\le C_p/\sqrt\beta\) 由 G6 首式。对 \(b\le s\le4R\)，把半径 \(s\) 盒内边求和记为 \(\sum_{e\subset B_s}\)。反射延拓使每条原盒边的重复数至多 \(C(s/b)^4\)，且 \(|z_e|\le |a_e|+C|(d_Br)_{\pi e}|\)，其中 \(a_e\) 取相同初始框架在整盒的值。于是
\[
 \begin{split}
   \sum_{e\subset B_s}|\sqrt\beta z_e|^p&\le C_p s^4 L^{p/2}
                                         &&(\Omega\text{ 上}),\\
   E\mathbf1_\Omega\sum_{e\subset B_s}|\sqrt\beta z_e|^p
                                     &\le C_p s^4 .
 \end{split}                                                       \tag{D2}
\]
同样适用于 \(A'_e\)。这里内盒的涨落不因反射造成新的独立副本。

## 2　散度只需两个方向的细化

以下两式分别用来估计 C16 的主场散度和 C9 的双线性项散度。
\[
 \begin{split}
        |\operatorname{div}Z_C(u_p,E)|&\le C R\rho,\\
  \beta^{-1/2}Z_{T^0}(\widetilde u_f,E_j) A'_e
                                    &=\lambda_e E_j+O(\rho).
 \end{split}                                                       \tag{D3}
\]
所有实系数以 \(\lambda\) 表示，逐式可以不同。另有未经细化的 C8，误差 \(O(\ell\rho+b\mu)=O(\ell\rho)\)，主系数 \(O(\ell)\)。

先在 \(B\) 内证明 \(\zeta_x=\lambda_x E+O(\rho)\) 对 C8 的两种方向都适用。由 C6，\(\sup|\zeta_x|\le C\) 保持，主项 \(N_0w\) 用行二范，误差 \(O(\rho)\)。对其余项用
\[
 |E_1(e)|\le C |z_e| (|w_e|+|\zeta_x|+|\zeta_y|),\quad
 \|N_0(x,\cdot)\|_{\ell^{12/11}}\le C b^{2/3},\quad
              \|z\|_{\ell^{12}(B)}\le C b^{1/3}\alpha .
\]
中式由 C4 求和，末式为 D2，故误差 \(O(b\alpha)\)。

对主场在原边 \(g=(x,y)\) 的散度，只用在该边的单位输入 \(\operatorname{Ad}_{C_x^{-1}}E_j\)。若 \(x\) 在盒外，记 \(\eta_z=\dot H_zH_z^{-1}\)。在任一路中微分到 \(g\) 时，相应前缀可换为 \(H_x\)，两者差 \(O(\sqrt R\alpha)\)。用 \(C_x=e^{r_{\pi x}}H_x\)，于是每个 \(z\) 的 \(\eta_z\) 主项均为一个实数乘 \(\operatorname{Ad}_{e^{-r_{\pi x}}} E_j\)，总余项 \(O(\ell\sqrt R\alpha)=O(\rho)\)。这包括对 \(H\) 归一化的微分，理由与 C8 相同。在
\(\zeta_x=\zeta_{\pi x}+\operatorname{Ad}_{e^{r_{\pi x}}}(\eta_x-\eta_{\pi x})\)
中共轭恰消去。主项与 \(E_j\) 平行，散度照 C8 计算，得 D3 首式。

对 D3 第二式，取方向 \(Z_{T^0}(\widetilde u_f,E_j)\)。各 \(\eta_z=\lambda_z E_j+O(\ell\sqrt R\alpha)\)，\(|\lambda_z|\le C\ell\)，由初始框架前缀估计。注意对相邻 \(x,y\) 还有
\[
 |\eta_x-\eta_y|+|\eta_{\pi x}-\eta_{\pi y}|\le C
\]
由 C3 的相邻 Maurer 微分界及 \(\|\widetilde u_f\|_{\ell^2}\le C\)。在相邻 \(\zeta_x-\zeta_y\) 中，先将 \(e^{r_{\pi y}}\) 换为 \(e^{r_{\pi x}}\)，付 \(C\mu\ell\le C\rho\)。再将共同共轭换为恒等，此时只乘上式的有界差，支付 \(C\rho\)，不乘 \(\ell\)。故 \(\zeta_x-\zeta_y=\lambda E_j+O(\rho)\)。代入 C8 的 \(V\) 微分公式，\(\|\operatorname{Ad}_{V_e}-I\|\le C\mu\) 乘 \(O(\ell)\) 也可吸收，证得 D3。

## 3　切换带误差

C12 的 \(|D_f|\le C\rho,\ |\nabla D_f|\le C\sqrt R\) 保持。其最后的方向导数在散度求和中还有
\[
                  |Z_{T^0}(\widetilde u_f,E_j)(D_f)_j|\le C .
\]
确实 \(D_f\) 是若干个 \(\operatorname{Ad}_{P(T^0)^{-1}}^t E\) 的线性组合，\(P=C\) 或时间路。各相对共轭与恒等之差为 \(O(\rho)\)。对该方向，\(P\) 的左 Maurer 微分为 \(\lambda E_j+O(\ell\rho)\)，\(|\lambda|\le C\ell\)，用未经细化的 C8 或常数直段前缀估计。\(T^0\) 也一样。主项对 \(E_j\) 的分量为零，因为 \(\langle E_j,[E_j,E]\rangle=0\)，余项 \(O(\ell\rho)\le C\)。所以 C12 之后的 \(|\operatorname{div}Y|\le C\)。代回 C13，\(|Y|\le C\rho/R=C\alpha\)，换 \(F^0\) 为 \(s_f\) 费用仍为 \(O(\alpha)\)。得到
\[
                   \|h F'(\psi_p)\|_2\le C(R^{-2}+\alpha).         \tag{D4}
\]

## 4　双线性项的平方和

用 C9 证明第 5.3 节的 \(c_f,D_f=A'_{e(f)}\times E\)。权绝对值至多 \(C k(p-f)\)，其中 \(k(t)=(1+|t|)^{-3}\)。格胞距离按起点取，同一位置只有常数份方向。由 D2 的十二阶确定界和 \(\|k\mathbf1_{|t|\le C R}\|_{\ell^{6/5}}\le C R^{1/3}\)，在 \(\Omega\) 上
\[
           \sum_f |c_f|\,|D_f|^2\le C R L.
\]
故只在未乘 \(2/\sqrt\beta\) 的和内将 \(F'_f\) 换为 \(s_f\)，先按权作 Cauchy，再用 C10 和 \(\|\mathbf1_\Omega(F'_f-F_f^0)\|_2\le C\rho\)。最后一项只用原面二阶矩。所得总二范至多
\[
       C R\sqrt L\,(R^{-2}+R/\sqrt\beta+\rho)\le C\sqrt L,
\]
因为 \(R^2\alpha\le1\)。

换后用 C11。相应 \(Y=Y^{(p)}\) 的 \(\beta^{-1/2}|\nabla Y|\le C\sqrt{\log(2R)}\) 由 C7 和 S10 保持。散度用 D3 和逐色零主项，
\(\beta^{-1/2}|\operatorname{div}Y|\le C R\rho\le C\)。对场本身需保留源的总平方和。由 \(k*k(t)\le C(1+|t|)^{-2}\)，
\(k*(1+|\cdot|)^{-2}(t)\le C(1+|t|)^{-1}\)，后者也按两端半径和其余二幂壳验证，得
\[
 \begin{split}
  |Y^{(p)}|^2
  &\le C\sum_g\left(\sum_f k(p-f)k(g-f)|D_f|\right)^2\\
  &\le C\sum_g(1+|p-g|)^{-2}\sum_f k(p-f)k(g-f)|D_f|^2\\
  &\le C\sum_f (1+|p-f|)^{-4}|D_f|^2 .
 \end{split}
\]
对 \(|x_f|_\infty\le2b+2\)，在 \(p\subset B\) 上求和至多给 \(C\log(2b)\) 倍。对其余半径 \(s\) 的二幂壳，在 \(p\) 上求和给 \(Cb^4/s^4\)。用 D2 的平均二阶矩按壳相加，得
\[
               \sum_{p\subset B} E\mathbf1_\Omega |Y^{(p)}|^2
                                  \le C b^4\log(2R).
\]
C11 和 C2 据此给整个双线性误差乘 \(2/\sqrt\beta\) 后的总平方均值至多 \(C b^4 L/\beta\)。伴随展开的确定余项 \(C R\mu^2\sqrt L\le C\alpha\) 也足够小。

## 5　线性余项和结算

令 \(e_f=F'_f-(dA')_f\)。由乘积余项及 D2，
\[
            E\mathbf1_\Omega\sum_{f\subset B_s}|e_f|^2
                                     \le C s^4/\beta\quad(s\ge b).
\]
系数 \(\psi_p\) 的 \(\ell^2\) 范数至多 \(CR^{-2}\)，所以 \(h e(\psi_p)\) 的二范至多 \(C/\sqrt\beta\)。对 \(h e(du_p)\)，先取 \(f\subset B_{2b}\) 的近项。那里切函数在所需邻点上恒一，\(du_p(f)=(d Gd^*\mathbf1_p)(f)\)。全格 \(dGd^*\) 为正交投影，按 Fourier 在每个非零频率分解即可。故对所有 \(p\subset B\) 的近项总平方均值至多 \(C b^4/\beta\)。其余各半径 \(s\) 的二幂壳上，\(du_p\) 的二范至多 \(Cs^{-2}\)，所以每壳每源支付 \(C/\sqrt\beta\)。只有 \(O(1+\log(R/b))\) 壳。源处 \(A'_e-\sqrt\beta z_e\) 为 \(O(\sqrt\beta\mu^3)=O(\alpha)\)。这样 C9 改为对 \(p\) 的总平方均值
\[
                C b^4(R^{-4}+(L+\log^2(2R/b))/\beta).
\]

在 C14 的记号中还需逐边估计。对固定 \(e=(x,y)\)，
\[
        \sum_{p\subset B}(|a_e|^2+|v_y|^2)\le C\log(2b)
\]
由 C14 的 \(v\) 点态界、\(a=u_p-d_Bv\) 和 \(u_p\) 三次衰减直接得到。C15 的修正场于是满足
\[
       \sum_{p\subset B}E\mathbf1_\Omega |Y^{(p)}|^2
                   \le C\log(2b)\, E\mathbf1_\Omega\sum_{e\subset B}|z_e|^2
                   \le C b^4 L/\beta.
\]
其梯度仍用 C14 总 \(W_p\) 上端。主场散度由 D3 只付 \(C R\rho/\sqrt\beta\le C/\sqrt\beta\)。C2 的稀有带 \(\beta^{-40}\) 足以支付 C16、坏支和二值熵。故 C16 右端换为 D1 右端，C17–19 的推导保持，得 D1。

这个细化依赖原面条件律和普通圆平均。物理限序、三项对照及有序读数的范围与 [Coulomb](Coulomb.md) 和 [README](Open.md) 相同。
