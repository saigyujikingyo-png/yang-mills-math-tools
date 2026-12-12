# 断开的稳定子及允许简并的水平常模

本页保留 [SHARP](SHARP.md) 的群、空间、时长和正则性假设。再假定取到 \(D_*\) 的固定规轨道只有有限个。以下给出不要求共同中心化子连通、不要求水平常模二次非退化的有限维前因子。若极小规轨道有非阿贝尔共同中心化子李代数，本页仍不适用。

## 1　固定规轨道旁的有限覆盖

每一条取到 \(D_*\) 的固定规轨道取一份代表三元组 \(A\)，令
\[
 H_A=Z_G(A),\quad K=H_A^\circ,\quad C_A=H_A/K,\quad
 \mathfrak a=\operatorname{Lie}K,\quad \mathscr G=G^V,\quad
 \mathscr B=\mathscr G/K .
\]
这里 \(K\) 为环面，可为平凡群，在站点上取常值嵌入。\(C_A\) 为有限群，保留其作用核。仍在水平正交坐标中，用
\[
 \Gamma(x)_{v,i}=\exp(x_i/\sqrt V)\,A_i^{1_{\{v_i=L_i-1\}}},\qquad
 Y(u,x)=u\cdot\Gamma(x),\qquad
 x\in\mathfrak a^3,\quad u\in\mathscr B.
\]
取 \(w\in G\) 使 \(w A w^{-1}=\zeta A\)，则 \(w\) 正规化 \(H_A\) 和 \(K\)。用 \(w,c\) 在所有站点的常值规变，\(c\in C_A\) 的任意提升仍写为 \(c\)。有
\[
 \begin{split}
  (u,x)&\longmapsto (u c,O_c^{-1}x),\qquad O_c=\operatorname{Ad}_c|_{\mathfrak a}^{\oplus3},\\
  \zeta Y(u,x)&=Y(u w,R x),\qquad R=\operatorname{Ad}_{w^{-1}}|_{\mathfrak a}^{\oplus3}.
 \end{split}                                                       \tag{U37}
\]
第一行保持 \(Y\) 不变，且作用自由，因为 \(u c=u\) 蕴含 \(c\) 的类为单位。第二行直接按末缝相乘验证，未要求 \(A\) 能放进极大环面。

在 \(x=0\) 处，\(\Gamma(0)\) 的站点稳定子恰为常值 \(H_A\)，因为除末缝外内部边全为单位且连通全部站点。由 [SHARP §1](SHARP.md) 的秩计算，\((u,x)\mapsto Y(u,x)\) 在整条零截面附近为局部微分同胚到平坦表流形。先除以自由的 \(C_A\) 再取该映射，它在零截面上单射，因此在某个 \(|x|<2\epsilon\) 的邻域仍单射。否则有两列反例趋向零截面，由紧性在商上趋向同一点，与局部单射矛盾。这就给出该管的真实覆盖次数 \(|C_A|\)。法向量取实际表的法向量，在覆盖上作拉回。不同的极小规轨道按有限性选不相交的管。

覆盖上的体积与 [FACTOR (U31)](FACTOR.md) 同形，但 \(V_g(x)\) 定义为规方向拉回度量在**整份 \(\mathscr B\)** 的体积。在 \(x=0\) 它是实际规轨道体积的 \(|C_A|\) 倍。对每个 \(c\)，
\(V_g(O_c^{-1}R x)=V_g(x)\)，因为右乘 \(w c\) 保持商 Haar 概率，且 (U37) 的底点变换为等距。

在覆盖上选用乘积度量 \(d_{\mathscr B}^2+|dx|^2\)。对非平凡 \(c\) 的位移有一致正下界，因为有限群在紧规坐标上自由等距。故各步足够小时，固定初片提升后可以逐步唯一地取近提升。更明确地，可先在小管闭包上用有限个覆盖图取统一的逆微分界和近提升半径。按 [FACTOR §1](FACTOR.md) 取 \(|x_j|<\epsilon\)、法向和各步增量的 \(hP_h\) 截断，所丢仍是相对 \(O(h^\infty)\)，这些条件在各份初片提升间等价。初片采用整份覆盖体积，须除以 \(|C_A|\)。其余内部点的近提升唯一，每点使用覆盖的局部体积，不再除以 \(|C_A|\)。给定 \(X_0,g\)，末片则在所有可能的提升中求和
\[
    u_n=g u_0 w c,\qquad x_n=R_c x_0,\qquad
           R_c=O_c^{-1}R,\qquad c\in C_A .                          \tag{U38}
\]
每项仍要求与倒数第二片满足近步截断，至多一项可行。对每个这样的端点，真实法坐标由 \(\mathcal O_*\) 送达，法空间基态正号保持。故 [FACTOR (U32)–(U34)](FACTOR.md) 的估计逐项成立。

取 \(g\) 的 Haar 平均后，每个 \(c\) 都给一个独立积分的末规坐标 \(u_n\)，其概率质量为一。按 [FACTOR (U35)](FACTOR.md)，用拉回体积 \(V_g\) 同样逐行配平。留下每个规轨道按 \(|C_A|^{-1}\sum_{c\in C_A}\) 平均的水平积分，扭转为 \(R_c\)，相对误差 \(O_*(h)\)。特别是 \(C_A\) 在 \(\mathfrak a\) 上的作用不忠实时，相同的水平扭转仍按实际次数计入平均，不能把总的作用核再除一次。

## 2　把水平常模留到最后

记 \(E_c=\ker(I-R_c)\)，\(r_c=\dim E_c\)，\(D_A(x)=D(\Gamma(x))\)。对 \(\mu\in E_c\) 且 \(|\mu|<\epsilon\)，规轨道 \([\Gamma(\mu)]\) 为固定点，故 \(D_A(\mu)\ge D_*\)。在本页的孤立极小假设下，仅 \(\mu=0\) 取等。特别地，任意所选小球以外的固定点与 \(D_*\) 有正间隔，这里用全部极小规轨道均已列出及紧性。在整条路的空间中，固定小管之外的指数隔离则用 [SHARP §3](SHARP.md) 的严格静态区条件和 (U21)。

因 \(D_A\) 在 \(R_c\) 下不变，\(\nabla D_A(\mu)\in E_c\)，而 \(D_A''(\mu)\) 与 \(R_c\) 对易。对其联合本征对 \(\lambda,e^{\mathrm i\gamma}\)，定义
\[
 \mathcal L_{A,c,\tau}(\mu)=
 \prod_{\gamma\ne0}\left[2(C_\tau(\lambda)-\cos\gamma)\right]^{-1/2}
 \prod_{\gamma=0}\left[\frac{2(C_\tau(\lambda)-1)}{\tau^2\lambda}\right]^{-1/2},
\]
第二积在 \(\lambda=0\) 取连续值一，\(C_\tau\) 用 [FACTOR](FACTOR.md) 的定义。固定足够小的 \(\epsilon'>0\)，取 \(\epsilon'<\epsilon/2\)。则
\[
 \boxed{\displaystyle
 e^{nD_*}\widehat Y_n=
 (1+O_*(h))\sum_A\frac1{|C_A|}\sum_{c\in C_A}
 \frac{\int_{\mu\in E_c,\ |\mu|<\epsilon'}
        e^{-n(D_A(\mu)-D_*)}\,\mathcal L_{A,c,\tau}(\mu)\,d\mu}
      {(2\pi n h^2)^{r_c/2}} .}                                    \tag{U39}
\]
零维积分按点值计，空积为一。

证明时在各水平积分中令
\(\mu=\operatorname{proj}_{E_c}(n^{-1}\sum_{j<n}x_j)\)，\(u_j=x_j-\mu\)，本节 \(u_j\) 仅表水平涨落。常模的正交坐标为 \(\sqrt n\,\mu\)。沿 \(\mu\) 展开势，一次和为零。由 (U27) 和 \(\tau_+<T_{\rm st}\)，去掉常模后，在零点的势二次型加差分型至少为纯差分型的固定正比例。故可把所有管取得足够小，使此下界对管内全部 Hessian 及稍向下减去 \(\eta I\) 后仍成立，\(\eta>0\) 固定。因此对固定 \(\mu\)，尾部可用去常模后的 Gaussian 控制。

在非零扭转相位上直接使用 (U36)。零相位去掉常模的精确行列式为
\[
       \frac{2[T_n(1+h^2\lambda/2)-1]}{h^2\lambda}
        = n^2\left(\frac{2(C_\tau(\lambda)-1)}{\tau^2\lambda}
                                 +O(h^2)\right).
\]
展开一致到 \(\lambda=0\)，因 \(n\operatorname{arcosh}(1+h^2\lambda/2)=
\tau\sqrt\lambda(1+O(h^2|\lambda|))\) 在正侧成立，负侧用反余弦。左右两侧均可连续取值。于是每个常模留下
\(\sqrt n\,(2\pi h^2)^{-1/2}/n=(2\pi n h^2)^{-1/2}\)。所有余下因子一致正且有界。

去常模后的纯差分 Gaussian 在零相位上是独立步差条件于总和为零，再按平均为零重建坐标。因此和非零相位一样，单片方差 \(O(h)\)，步差方差 \(O(h^2)\)。在 \(|\mu|<\epsilon'\) 时按 [FACTOR §4](FACTOR.md) 取 \(\max|u_j|\le\sqrt h P_h\) 及步差截断，保留反号对称域，求和三次项的积分为零，余项相对 \(O_*(h)\)。在 \(\epsilon'\le|\mu|\le\epsilon\) 时用前述正间隔和去常模 Gaussian 上界，贡献至多 \(C h^{-r_c/2}e^{-cn}\)。内侧积分连同归一至少为正常数，在 \(|\mu|\le n^{-1/2}\) 上用 \(D_A(\mu)-D_*\le C|\mu|^2\) 即可。这证明 (U39)，没有把简并的固定方向预先当作正二次型。

