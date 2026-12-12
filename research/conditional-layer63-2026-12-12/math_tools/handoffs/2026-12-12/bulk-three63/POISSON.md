# 固定墙乘积切片与原缝条件方差的比较

本页是对原 Wilson 有限格的局部引理，不使用传递隙或热迹估计。固定任意一组边 \(E_*\)，它们位于一张完整空间片或两张相隔的完整空间片上，并且方向切向于片。\(f\) 是只读 \(E_*\) 的有界光滑内部规范不变函数。所有积分均用原格真实条件律。先给定任意多个四维盒的外墙原边，盒间的顶点 \(\ell^\infty\) 距离至少二。每个盒内部点集 \(D_i\) 为边长 \(s_i\le s\) 的整盒，至少一端在内的边 \(I_i\) 都是活动边。假定每盒至多遇到一张片。无面会同时含两个盒的活动边。

设 \(\ell=\log(2+\beta)\)，\(1\le s\le\sqrt\beta\,\ell^{-6}\)。候选盒都给定使壳边距一小于 \(\alpha=C_0\ell^2/\sqrt\beta\) 的固定外框架。取
\[
                a=C_1\ell^3/\sqrt\beta,\qquad \Lambda=\beta a^2 .
\]
此 \(a\) 是角上端，格距另记 \(\varepsilon\)。取 \(C_1\) 充分大。使用 [DIRICHLET (258)–(264)](../bulk-loop61/DIRICHLET.md) 的切片
\(A_i\in\mathcal H_i,\ \max_{e\in I_i}|A_e|<a\)，内部框架为 \(W_v\)，
\(U_e=W_x^{-1}\exp(A_e)W_z\)。沿用其 \(d,d_0,T=d_0^*d_0,P(A),N(A)\) 的局部记号。归一前的切片密度为 \(e^{-\Phi_i(A_i)}\,dA_i\)，另乘独立内部顶点 Haar，其中 \(\Phi_i\) 已含换元行列式。无共同墙框架的要求。未选的盒在本页可视为全部固定。

## 1　光滑保留标记

原填写不在该开切片时全部保留。若在其中，以概率
\[
 \Theta_i(A_i)=e^{-V_i(A_i)},\quad
 V_i(A_i)=\sum_{e\in I_i} b(|A_e|^2/a^2),\qquad
 b(t)=(t-1/4)_+^6\exp[(1-t)^{-1}],\quad 0\le t<1                  \tag{425}
\]
允许删除该盒内部。各盒使用独立的辅助随机数，只报告标记，不报告随机数的数值。给定外墙、标记和未删除的内部，删除盒上的条件律 \(\nu\) 是切片密度 \(\exp(-\Psi_i)\)、\(\Psi_i=\Phi_i+V_i\) 的归一乘积，内部框架仍为独立 Haar。这个乘积性来自没有面共用两盒的活动边、以及给定外墙后逐盒作标记。全局不要求不同盒的好事件边缘独立。以下 \(i\) 只遍历删除盒。令 \(\Psi=\sum_i\Psi_i\)，取乘积横截面中的 Euclidean 梯度和 Hessian。\(b\) 递增凸且为 \(C^5\)，故 \(\Psi_i''\succeq \tfrac12\beta\,d^*d\) 由 (264)。

令 \(E_\nu\) 包括内部框架，\(g\) 为任意乘积开切片上光滑紧支撑函数。记 \(L=-\Delta+\nabla\Psi\cdot\nabla\)，这里 \(\Delta\) 是欧氏二阶偏导之和。两次积分分部给
\[
 \|Lg\|_{L^2(\nu)}^2
  =E_\nu\!\left[\|\nabla^2g\|_{\rm HS}^2+
                       \sum_i\Psi_i''[\nabla_i g,\nabla_i g]\right]
  \ \ge E_\nu\!\left[\|\nabla^2g\|_{\rm HS}^2+
                    \frac{\beta}{2}\sum_i\|d\nabla_i g\|_2^2\right].
                                                                    \tag{426}
\]
确实 \(\partial_j Lg=L\partial_jg+\sum_k\Psi_{jk}\partial_k g\)。对任一 \(X\in\mathcal H_i\) 还满足
\[
             \sum_{e\in I_i\cap E_*}|X_e|^2
                                  \le C s_i\|dX\|_2^2 .            \tag{427}
\]
只取空间边沿时间作一维望远镜。每条这样的直列在两端的切墙值为零，逐列平方和由 (258) 的横差项支付，保留的每列至多一项。穿过空间墙的边也有同样的时间横差。

## 2　边界项的加权控制

对一个盒记 \(D=|I_i|\le C s_i^4\)，暂省下标，写
\[
 q=\sum_e b'(|A_e|^2/a^2),\qquad
 W_\Psi=\tfrac14|\nabla\Psi|^2-\tfrac12\Delta\Psi .
\]
这里先只在该盒计算 \(W_\Psi\)。存在统一常数 \(C_2,C_3\)，使
\[
 \begin{split}
 W_\Psi+C_2 D a^{-2}\big(1+\Lambda^2+\log^4(2+D)\big)
   &\ge c a^{-2}
                \left[D+q\log^2(2+q)+q^2/D\right],\\
 \|\operatorname{Hess}_{U} V(A(U))\|_{2\to2}
   &\le C_3 a^{-2}\big[D+q\log^2(2+q)\big] .                      \tag{428}
 \end{split}
\]
第二行是原边的双不变度量 Hessian，所有活动边均可变动。

证明第一行。\(b''(t)\le C(1+b'(t)\log^2(2+b'(t)))\)，在 \(t\) 靠近一时由对数导数直接计算，在其余紧区间由连续性。对 \(\Psi\) 中的 \(V\)，先在未限制的边空间逐根求导再压到 \(\mathcal H\)。于是
\[
 \Delta V\le C a^{-2}(D+q\log^2(2+q)),\qquad
  |\nabla V|\ge c q/(a\sqrt D).
\]
后式以 \(A\in\mathcal H\) 自身作方向，因为 \(A\cdot\nabla V=\sum_e 2t_e b'(t_e)\ge q/2\)。又有
\(|\nabla\Phi|\le C\beta a\sqrt D\)，\(\Delta\Phi\le C\beta D\)。前者用每个活动面各边均距一 \(O(a)\)，以及 (262) 和换元项在零点微分为零。后者直接由 (264) 及面差分的有界算子范数。对任意固定小 \(\theta>0\)，有
\[
 q\log^2(2+q)\le\theta q^2/D+C_\theta D(1+\log^4(2+D)).
\]
可用 \(q=Dv\) 后 \(\log(2+q)\le\log(2+D)+\log(2+v)\) 逐项吸收。合并证明第一行。

证明第二行时需核准规范微分。沿任意原边曲线 \(U\)，左速度 \(u_e=\dot U_e U_e^{-1}\)，框架速度 \(\xi_x=\dot W_x W_x^{-1}\) 在外部为零。设 \(J(A_e)\) 为指数的左速度微分，有
\[
    \dot A+P(A)\xi=J(A)^{-1}\operatorname{Ad}_{W_x}u,\qquad
     \|\dot A\|_2+\|T^{1/2}\xi\|_2+\|\xi\|_\infty\le C\|u\|_2 .
                                                                    \tag{429}
\]
第一式由 \(e^{A_e}=W_xU_e W_z^{-1}\) 及 (261) 的 \(P(A)\) 定义。左乘 \(T^{-1/2}d_0^*\) 后用 \(N(A)^{-1}\) 的一致上端控制 \(\|T^{1/2}\xi\|_2\)。(259) 的点值界控制 \(\|\xi\|_\infty\)。又 \(\|P(A)T^{-1/2}\|\le C\)，故 \(\dot A\) 同样可控。若曲线是测地线，\(u\) 恒定。再微分，左端保留 \(\ddot A+P(A)\dot\xi\)，余项由每根边的固定系数光滑性及
\[
 C(\|\dot A\|_2\|u\|_\infty+
               \|\xi\|_\infty\|u\|_2+\|\dot A\|_2\|\xi\|_\infty)
                   \le C'\|u\|_2^2
\]
控制。解同一线性方程得 \(\|\ddot A\|_2\le C\|u\|_2^2\)。因 \(|\nabla V|\le C q/a\)、\(\|\nabla^2V\|\le\Delta V\)，即得 (428) 第二行。

对任一光滑紧支撑数组 \(G\)，固定其他盒，直接平方展开
\[
 \int|\nabla_i G|^2 e^{-\Psi_i}
 =\int|\nabla_i(e^{-\Psi_i/2}G)|^2+
                           \int W_{\Psi_i}|G|^2 e^{-\Psi_i}.        \tag{430}
\]
从而 (428) 的原边 Hessian 乘 \(|G|^2\) 的平均至多
\[
 C E_\nu|\nabla_iG|^2+
                  C\beta D_i\ell^6 E_\nu|G|^2 .
\]
这里起用 \(D_i=|I_i|\) 表**边数**，以免与取样维数混同。由 \(\Lambda\asymp\ell^6,\ \log(2+D_i)\le C\ell\)，故 (428) 第一行额外项确有这个上端。式 (430) 逐盒使用，不将所有盒的常数先相加。

## 3　将散度移到原缝

记 \(\mathcal N\) 为在给定数据后仍活动且不属于 \(E_*\) 的全部原边生成的代数。给定这些数据的任何平方可积函数记作 \(k\)。则
\[
 \boxed{\qquad
    \operatorname{Var}_{\nu} f
                  \le C s^5\ell^6\, E_\nu|f-k|^2 .
 \qquad}                                                           \tag{431}
\]
右边可取 \(k=E_\nu[f\mid\mathcal N]\)。结论允许任意多个删除盒，常数不依其个数。若全部删除盒不碰片，左边为零。下面先以前两节的紧支撑 \(g\) 作对偶测试。

设 \(G=\nabla g\)，\(G_*\) 为其在活动的 \(E_*\) 上的限制。定义只沿原缝变动的原边向量场
\[
        Z_e=\operatorname{Ad}_{W_x^{-1}} J(A_e)G_e
         \quad(e=(x,z)\in E_*\cap \textstyle\bigcup I_i),\qquad
        Z_e=0\quad\text{于其余边}.
\]
对切片变量沿 \(G\) 微分，固定全部框架，原边速度正是上述表达式在全边上未截去的版本。\(f\) 只读原缝，所以
\[
 E_\nu[f Lg]=E_\nu\langle\nabla_A f,G\rangle
            =E_\nu D_Z f
            =E_\nu[(f-k)\operatorname{div}_\nu^* Z].              \tag{432}
\]
这里 \(\operatorname{div}_\nu^*\) 指一阶梯度在原缝上的加权伴随。原群坐标的密度相对于活动边 Haar 是
\(\exp(-\Psi_{\rm raw})\) 乘归一常数，其中
\(\Psi_{\rm raw}=\beta\mathscr S_\omega+\sum_i V_i(A_i(U))\)。
换元项已经由回到 Haar 的操作消去。因 \(Z\) 在切片内紧支撑，原群积分分部没有边界项。\(k\) 不读活动缝变量，条件积分该散度为零，无须对 \(k\) 求导。第一式中的 \(f\) 在切片取值与内部顶点框架无关，这是这里使用规范不变性的地方。

在各活动缝边上选择正交颜色基，以 \(X_j\) 表各个单位左速度的导数。嵌入群的度量双不变，\(X_j\) 对 Haar 反自伴，加权伴随为 \(X_j^*=-X_j+X_j\Psi_{\rm raw}\)。由 (429) 及每边 \(J\) 的光滑性，
\[
     |Z|^2\le C|G_*|^2,\qquad
       \sum_{p,j}|X_p Z_j|^2
                \le C(\|\nabla^2g\|_{\rm HS}^2+|G_*|^2).           \tag{433}
\]
微分落在 \(G\) 上时，右乘 \(DA\) 的算子范数至多常数，直接取 Hilbert–Schmidt 范数。落在某根边的 \(J\) 或起点 \(W_x\) 时，由 (429) 这根边或顶点的微分到固定维输出的算子范数至多常数，故其 Hilbert–Schmidt 范数也有相同类型的上端。此时乘的是这根边自己的 \(G_e\)，然后才按边平方求和。不同盒的坐标微分分块。

将 \(\sum_jX_j^*Z_j\) 的平方展开并交换一次微分，精确得到
\[
 E_\nu|\operatorname{div}_\nu^*Z|^2
  = \sum_{p,j}E_\nu\left[
       (X_j Z_p)(X_p Z_j) - Z_p[X_p,X_j]Z_j+
                                  Z_p Z_j X_p X_j\Psi_{\rm raw}\right].
\]
第二项只在同一根边的固定多个颜色间出现，其绝对值和由 (433) 上端控制。最后一项是固定当前 \(Z\) 的测地线二阶变分。原面作用每行只读固定邻域，故 Hessian 算子范数至多 \(C\beta\)。各盒标记的 Hessian 用 (428)–(430) 作用到该盒的 \(G_*\)。相加时
\(\sum_i \|\nabla_i(G_*|_{I_i})\|_{\rm HS}^2\le\|\nabla^2g\|_{\rm HS}^2\)，得到
\[
 \begin{split}
 \|\operatorname{div}_\nu^* Z\|_{L^2(\nu)}^2
   &\le C E_\nu\!\left[
      \|\nabla^2g\|_{\rm HS}^2+
              \beta\ell^6\sum_i D_i\sum_{e\in I_i\cap E_*}|G_e|^2\right]\\
   &\le C s^5\ell^6\|Lg\|_{L^2(\nu)}^2 .                            \tag{434}
 \end{split}
\]
最后用 (427)、(426) 和 \(D_i\le C s_i^4\)。重要的是先把全部盒组成一个散度，保留一次共同的 \(\|Lg\|^2\)。

## 4　对偶测试在均值零子空间中稠密

为使 (432) 与 (434) 给出 (431)，还需验证 \(L C_c^\infty\) 在切片均值零的 \(L^2\) 中稠密。仅在此节固定全部盒允许常数依赖总维数。写 \(\mathcal O\) 为乘积开凸域，\(\rho=e^{-\Psi}\)，\(r(A)=\operatorname{dist}(A,\mathcal O^c)\)。下文先不计归一常数。各盒 (428) 相加，利用 \(r(A)\ge a-\max_e|A_e|\) 和 \(b'(t)\) 在 \(t\uparrow1\) 时快于任意逆幂增长，有
\[
             W=\tfrac14|\nabla\Psi|^2-\tfrac12\Delta\Psi
                   \ge 4/r(A)^2-C_{\mathcal O}.                    \tag{435}
\]
事实上若 \(\max_e|A_e|\) 不接近 \(a\)，右侧上端有限。若接近，则最接近边界的一根边在其所在盒给出所需下端。

设 \(h\in L^2(\rho)\) 与所有 \(Lg\) 正交。变为 \(v=\sqrt\rho\,h\) 后，分布意义有 \((-\Delta+W)v=0\)。这是将测试取成 \(\rho^{-1/2}\varphi\) 的直接计算，有限光滑阶测试可在紧内区按二阶逼近。\(v\in H^1_{\rm loc}\)，因为 \(\Delta v=Wv\in L^2_{\rm loc}\)，在任意紧内区光滑卷积，乘以再大一圈的紧截断平方及卷积后的 \(v\) 分部积分，Cauchy 吸收半份梯度后得到局部一致的一阶界。由弱极限即得断言。因而可用紧支撑 Lipschitz 截断 \(\chi\) 得
\[
           \int |\nabla(\chi v)|^2+W|\chi v|^2
                                  =\int|\nabla\chi|^2 |v|^2 .
\]
取 \(\chi=\min(1,r/\eta)\theta(r/\epsilon)\)，其中 \(\theta=0\) 于一以下，在二以上为一，导数有界，\(0<2\epsilon<\eta\)。\(r\) 为一 Lipschitz，故右侧至多
\(2\int r^{-2}|\chi v|^2+
 C\eta^{-2}\int_{\epsilon<r<2\epsilon}|v|^2\)。
由 (435) 先令 \(\epsilon\downarrow0\)，再令 \(\eta\downarrow0\)，得到 \(\int r^{-2}|v|^2<\infty\)。原方程还给
\(\operatorname{div}(\rho\nabla h)=0\) 于内区。以 \(\theta(r/\epsilon)^2 h\) 测试并吸收，得
\[
     \int\theta(r/\epsilon)^2|\nabla h|^2\rho
                       \le C\int_{\epsilon<r<2\epsilon}r^{-2}|v|^2
                        \longrightarrow0 .
\]
所以 \(h\) 在连通切片中为常数。反过来常数确与全部 \(Lg\) 正交，稠密性得证。

最后由 (432)–(434) 对 \(Lg\) 取单位球的上确界。因 \(f\) 与内部框架无关，得到的正是 \(\|f-E_\nu f\|_2\)。平方即 (431)。整个证明没有要求原条件律的全部分支满足凸性。保留标记仅用于选择精确归一的一支并使散度没有切片硬边界项。
