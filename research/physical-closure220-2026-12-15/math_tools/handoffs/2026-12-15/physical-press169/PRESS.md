# 同一正窗必须在原乘子为一的空间边上传递后验变化

2026-12-17，EX59–72。接 [EX45–58](WALL.md) 与 [EX31–44](../physical-einstein168/FACE.md)。本页有两个用途。EX65–67 在同一批方向上加强正窗的条件可见性。EX70–72 回到 \(p_*\) 和原来的 \(X\) 倍两片投影损失，给出只含普通两片后验就能检验的必要条件。本页只用单对内外号。合用三条分离时间带后，[EX96–109](TRIPLE.md) 直接排除正失配。

## 1　哪些一形式可以用

固定 [共同输入](../physical-stride168/INPUT.md) 的 \(Q=\mathbf1_{[0,X]}(E_0)\Pi_{\mathscr G}\)，\(f_z=Q{\mathsf A}z\)，\(\Pi_{\mathscr G}\) 平均全格平移和点规。下文用任一线性表 \(v_z\)，它位于 \(E_1\le X\) 的平移不变、水平精确梯度空间，满足
\[
 \|v_z\|+\sqrt{Z_*}\|{\cal D}^*_\rho v_z\|\le C|z|,
 \qquad Bz={\mathsf A}^* \sqrt{Z_*}{\cal D}^*_\rho v_z.           \tag{EX59}
\]
特别用以下两张表，记 \(Y=1-e^{-E_0}\)。

* 原正窗 \(v_z=u_z=\sqrt{Z_*}{\cal D}\mathbf1_{[a,b]}(E_0) f_z\)，其中 \(0<a<b<\infty\) 固定。\(B={\cal U}^*{\cal U}\)，\({\cal U}z=u_z\)。
* 只用原 \(Q\) 的表 \(v_z=\sqrt{Z_*}{\cal D}\,r(E_0)f_z\)，其中 \(r(x)=(1-e^{-x})/x,\ r(0)=1\)。这时 \(B={\mathsf A}^*QYQ{\mathsf A}\)。

两者都由原谱定理给 EX59。对一般 EX59 表，水平精确梯度来自点规不变势函数，因为顶点规群连通；平移平均势函数也不改变其梯度。于是 \({\cal D}^*_\rho v_z\) 在 \(Q\) 的像内。第二张表没有把任一滤后标量当成 (56) 的 \(f_z\)。因 \(H_1\) 上端为 \(L^{-2}\)，[EX56、58](WALL.md) 中 \(b/Z_*\) 改用 \(L^{-2}\) 即可，原结论不变。以下 \(z\) 可取全系数空间的任意单位向量。只有试探端 \(y\) 限在 EX45 的 \({\cal J}\)。

令 \(\zeta=\chi\) 或 \(\chi^\circ,\ w=\zeta v_z\)，记 \(w_s,w_t\) 为空间与时间边分量。这里下标 \(s,t\) 指方向。两种乘子都有
\[
 \|D_{\rm lat}w\|^2=o(1)\|v_z\|^2,\qquad
 (D_{{\rm lat},i}w_j)(x)=\operatorname{Ad}_{U_i(x)} w_j(x+i)-w_j(x).
                                                                    \tag{EX60}
\]
原 \(\chi\) 由 [EX33](../physical-einstein168/FACE.md) 及 [SV16–17](../physical-survival164/README.md) 中的展开。具体地，令 \(\delta\) 为协变格散度，\(\delta v_z=0\)，故 \(\|\delta w\|\le C R_\chi^{-1}\|v_z\|\)。由 SV7 和 EX58 中的导数计费，\(\mathfrak h(w)=o(1)\|v_z\|^2\)。活跃边的固定邻域上各面弦一致趋零，故 \(B_{\rm act}=\operatorname{Hess}S\) 的配对与格 curl 平方之差至多 \(o(1)\|v_z\|^2\)。格 curl 平方加格散度平方与格差平方之差只含相邻搬运交换子，仍为同阶。对 \(\chi^\circ\) 用 EX57 的支撑及 \(R^{-1}\) 的格差，配置导数照 EX58 另付。特别 \(\mathfrak h(w)\) 在此未乘 \(\beta\)。

## 2　只取空间边的速度

沿 EX47、52 的切口记 \(\omega=(k,\tau,(y_C)_C,\theta)\)，给场后桥噪声不变。\(D Z_\omega(\xi)\) 表示沿原速度 \(\xi\) 的普通路径积导数，即在每张跨面上取 \((1-\theta)dx_p[\xi]+\theta dy_p[\xi]\)。定义
\[
 V_z=\sqrt L D Z_\omega(w_s),\qquad
 \widehat V_z=E[V_z\mid \omega,Z],\qquad H_y=\sqrt{XL/\beta}\,\nabla_Z\Phi_y(\pi).
\]
取全部辅助变量和原律的联合积分，有
\[
   E|V_z|^2\le 2\|w_s\|^2+o(1)|z|^2,\qquad
   L E|D Z_\omega(w_t)|^2=o(1)|z|^2 .                              \tag{EX61}
\]

核对第一式。一张时间面恰有一根内侧和一根外侧空间边，路径微分作用于这一根时等距。因此该面空间速度平方至多两根平方以 \(1-\theta,\theta\) 加权。每个切口在每个空间位置、每个空间方向恰有两张时间面，分别在两臂。\(w\) 的平移不变性和切口独立于原场给系数二。空间面只有高度不恒定时可能跨界。固定空间位置，对均匀小数部分 \(\tau\) 这种概率为 \(O(1/\Lambda)\)。每个 \(k\) 每臂至多一张该位置的空间面跨界，由有限入射和原律平移不变得其总费用 \(O(1/\Lambda)\|w_s\|^2\)。

再看时间速度。时间面上若两个空间端点的高度相等，则两根时间键按 EX52 的较小半径规则同属内侧。它们在同一段路径中按相反方向行走。沿向外时间键从内片到外片置 \(T_x\)，内片的空间边为 \(A_x\)，则长段可写成 \(T_x^{-1} A_x T_{x+i}\) 或其逆。其时间速度长度恰为
\[
 |t_x-\operatorname{Ad}_{A_x} t_{x+i}|,
                  \qquad t_x=\dot T_x T_x^{-1}.
\]
向正时间走时这直接是内片上的空间协变差。向负时间走时 \(T_x\) 是正时间键的逆，代 \(t_x=-\operatorname{Ad}_{T_x}(w_t)_{\rm 正键}\)，正键速度间的搬运变为 \(T_x^{-1} A_x T_{x+i}\)，与外片的空间边只差一张面，于活跃根附近弦长 \(o(1)\)。循环方向反转不影响长度。用 EX60 即得小量。若端点高度不同，只用两键平方的常数倍，仍按 \(O(1/\Lambda)\) 支付。不能把时间键无条件丢弃。

于是 [EX49、53、56](WALL.md) 和 EX59 给
\[
 \boxed{\quad
 E\langle\widehat V_z,H_y\rangle
       =\sum_{j\in{\cal J}} y_j (Bz)_j\int_0^1 h_j(t)\,dt
         +o(1)|z|\,|y| .
 \quad}                                                          \tag{EX62}
\]
确有 \(\sqrt{Z_*}\langle v_z,{\cal D}F_y\rangle
=\langle \sqrt{Z_*}{\cal D}^*_\rho v_z,F_y\rangle\)。用 EX49 替换右侧，误差 \(O(X^{-1/2})|z||y|\)。左侧换成 \(\zeta v_z\) 的代价是 EX56，之后时间速度由 EX61 和 EX53 支付。剩下的梯度只读 \(\omega,Z\)，故可取条件均值。所有误差对给定的 \(B\) 上端一致，这里导数包络常数 \(B\) 和矩阵 \(B\) 由所在式子区分。

**可逐号检查的有符号测度。** 例如取 \(\pi_j\in(1/2,1]\)，定义
\[
 \mu_{z,j}(D)=\sqrt{XL/(\beta p_j)}\,E[
      \mathbf1_{\{\pi_j\in D\}}\langle\widehat V_z,\nabla_Z\pi_j\rangle].
\]
则
\[
 \sum_{j\in{\cal J}}\|\mu_{z,j}-(Bz)_j\,dt\|_{{\rm TV}((1/2,1])}^2
                         =o(1)|z|^2 .                            \tag{EX63}
\]
TV 用有界函数模不超过一的上确界，无半因子。先逐号选符号，再取单位 \(y\) 的上确界，允许两次选择是由于 EX62 对整批有界导数一致。将左侧每份差测度乘 \(\sqrt t\) 后也能在整个 \([0,1]\) 使用。即使某个窄区间的普通概率很小，仍要检查有符号的通量，不能仅找一处非零梯度。

## 3　预测损失的倒数与共同指标

取 Borel \(I\subset(1/2,1)\)，令
\[
 {\cal T}_I=\{\exists j\in{\cal J}:\pi_j\in I\},\qquad
 {\cal R}_I(z)=E|V_z-\mathbf1_{{\cal T}_I}\widehat V_z|^2 .
\]
对任意固定 \(\varepsilon>0\)，设
\[
 T_{I,\varepsilon}(z)=\sum_{j\in{\cal J}}|(Bz)_j|^2
                   \int_I{dt\over D_j(t)+\varepsilon}.
\]
由 EX53、61–62 和条件正交，
\[
 \boxed{\quad
 \ell T_{I,\varepsilon}(z)+{\cal R}_I(z)
               \le 2\|w_s\|^2+o_\varepsilon(1)|z|^2 .
 \quad}                                                          \tag{EX64}
\]
证明可先令 \(|z|=1\)。用 \(y_j=(Bz)_j,\ h_j(t)={\bf1}_I(t)/(D_j(t)+\varepsilon)\)。EX62 的主项为 \(T=T_{I,\varepsilon}(z)\)，EX53 给 \(E|H_y|^2\le(L/n)T\)。对任意 \(c\) 有
\(E|\mathbf1_{\cal T}\widehat V_z|^2\ge 2c E\langle\widehat V_z,H_y\rangle-c^2 E|H_y|^2\)。
取 \(c=n/L\)，无需除以可能为零的 \(T\)。其余平方正是 \({\cal R}_I\)。

同一式有三种改读。各自用一份平方预算，不能把不同测试的下端直接加起来。

* \(I\subset(0,1)\) 时把 \(T\) 积分分子换为 \(t\,dt\)，测试 \(h_j={\bf1}_I t/(D_j+\varepsilon)\)。
* 只试一个给定号 \(j\) 时 \(I\subset(0,1)\) 的分子直接取 \(dt\)，\({\cal T}_I=\{\pi_j\in I\}\)。
* 线性版不截事件，取 \({\cal T}=\Omega\)，把 \(T\) 换成
  \(\langle (Bz)_{\cal J},(\Delta|_{\cal J}+\varepsilon I_{\rm mat})^{-1}(Bz)_{\cal J}\rangle\)。
  试探向量取右端逆作用于 \((Bz)_{\cal J}\)，\(I_{\rm mat}\) 为单位矩阵。这一版可见若在某段正长度区间，压缩的 \(\Delta\) 仅有 \(o(X)\) 个根超过任意固定正数，就无法维持正失配支。

若 \(p_*\ge\delta>0\)，取固定正窗使 [ST3–4](../physical-stride168/WINDOW.md) 的 \(B={\cal U}^*{\cal U}\) 在同批 \(cX\) 维上有 \(B\ge m_* I_{\rm mat}\)，并保留 (56)、(60) 的活跃量和已有的共同试验。按 EX45 取 \(K_0\) 足够大，再与坐标空间 \({\cal J}\) 相交，至少保留 \(cX/2\) 维。对这些单位 \(z\)，\(|(Bz)_{\cal J}|\ge m_z=\|u_z\|^2\ge m_*\)。由 \(\int_0^1D_j\le K_0\) 及 Cauchy，取 \(\zeta=\chi^\circ\) 得
\[
 \boxed{\quad
 2 E_\rho\sum_{e\perp0}\mathbf1_{\chi_e=1}|u_{z,e}|^2
 \ \ge\ 2\|(\chi^\circ u_z)_s\|^2
 \ \ge\ {\ell |I|^2\over K_0+\varepsilon |I|}\,m_z^2
        +{\cal R}_I(z)-o_\varepsilon(1) .
 \quad}                                                          \tag{EX65}
\]
\(e\perp0\) 表空间边。甚至有
\(E\mathbf1_{{\cal T}_I}|\widehat V_z|^2\ge\ell T_{I,\varepsilon}(z)-o_\varepsilon(1)\)。
若 \(I\) 离零、一有正距，则 \(\Pr({\cal T}_I)\le C_I/X\)，由
\(\sum_j E[\pi_j(1-\pi_j)]\le\sum_j d_j\) 直接求并。因而在同一张表的正比例维数上，投影到界面数据的空间速度在这个稀少事件里有统一正下端。本式把 [EX38](../physical-einstein168/FACE.md) 的未截空间质量推进到**原乘子等于一**的空间边，并有 EX57 的附加支撑。界面对每个试验可重新抽取，系数空间不因试验重选。原 \(u_z\) 始终通过原硬谱投影取得。


### 3.1　稀少事件可要求只读原场

令 \({\cal W}_k\) 读两条半径 \(k\) 附近的完整原带，半宽 \(C_*R+4\)，包含 EX52 对任意高度的全部跨面边和半径 \(k-2\) 的两片。写
\[
 V^0_z=\sqrt L DZ_\omega\big((\Pi_{{\cal W}_k} w)_s\big),\qquad
 r_I=\Pr_N({\cal T}_I\mid\omega,U_{{\cal W}_k}).
\]
\(V^0_z\) 中条件均值按原正边右架取。由于噪声独立，它正是给 \(\omega,U_{{\cal W}_k},N\) 后的速度条件均值，且不含 \(N\)。因而
\[
 \ell T_{I,\varepsilon}(z)-o_\varepsilon(1)|z|^2
      \le E\mathbf1_{{\cal T}_I}|\widehat V_z|^2
      \le E r_I |V^0_z|^2,\qquad
 E r_I\le C_I/X\quad(\overline I\subset(1/2,1)).                 \tag{EX66}
\]
后一处只用 Jensen。EX65 的共同单位球上，先固定正长 \(I\) 及 \(\varepsilon>0\)，再选充分小的固定 \(\tau_0>0\)，可在右侧只留 \(r_I\ge\tau_0\)，仍有统一正下端。因为删去的平方至多 \(C\tau_0\)。

更具体地，对空间边 \(e\)，令 \({\cal W}(e)\) 以 \(\pm b(t_e)\) 为两带中心，半宽 \(3C_*R+16\)，置 \(\widetilde w_e=\Pi_{{\cal W}(e)}w_e\)。它覆盖每次用到此根时的 \({\cal W}_k\)。取
\[
 b_e(U)=n E_\omega\Big[r_I\sum_{p\text{ 为跨界时间面}:\ e\in p}
                  \eta_{p,e}\Big],\qquad
 \eta_{p,e}=1-\theta\ \text{或}\ \theta
           \quad\text{按空间边在内或外}.
\]
每根空间边仅有两张时间面。一份高度下，两面各在至多一个 \(k\) 跨界，在所用环带内该根分别在内和在外。因此
\[
 0\le b_e\le1,\qquad E_\rho b_e\le C_I/X,\qquad
 \ell T_{I,\varepsilon}(z)
    \le {L\over n}\sum_{e\perp0} E_\rho b_e|\widetilde w_e|^2
                            +o_\varepsilon(1)|z|^2 .             \tag{EX66a}
\]
第二项用固定几何、固定 \(\theta\) 的预测风险上端。最后一项先按塔式把 EX66 中的 \(V^0_z\) 放大至 \(\sqrt L DZ_\omega(\widetilde w_s)\) 的带权平方，逐面用 EX61 的凸组合。空间面误差由每根条件平方不增、有界入射和平移不变的原二阶矩给出。于是只读两条原薄带的事件 \(b_e\ge\tau_0\) 就可收取统一正平方质量，按根相加。取阈值时用 \(\sum E|\widetilde w_e|^2\le\|w_s\|^2\)，固定 \(\ell\) 即可。即便把 \(\widetilde w_e\) 移回 \(w_e\) 仍有同一下端，因为事件可由 \({\cal W}(e)\) 读出。此时稀少事件和 EX57 的原场好根条件同时成立。

若 \(v_z=\sqrt{Z_*}{\cal D}F^{\rm sp}_z\) 如 EX59 的两张表，还可在 \({\cal W}(e)\) 加宽到覆盖 \(\zeta_e\) 的全部依赖根。此时
\[
     \widetilde w_e=\zeta_e\sqrt{Z_*}\,{\cal D}_e\Pi_{{\cal W}(e)}F^{\rm sp}_z .
\]
这是因为所有含 \(e\) 的面都在带内，给带后的外场条件密度与 \(U_e\) 无关。这里只交换带内深处的一根导数，不交换谱投影与条件期望。

令 \(I^\eta\) 是 \(I\) 的固定小 \(\eta\) 邻域。则 \(r_I\ge\tau_0\) 必在下列两项的并内。
* 某个 \(j\in{\cal J}\) 满足 \(P_{k-2,j}\in I^\eta\)。
* 给 \(\omega,U_{{\cal W}_k}\) 后，\(\max_j|\pi_j-P_{k-2,j}|>\eta\) 的桥概率至少 \(\tau_0\)。这一项连同几何、\(\theta,k\) 的平均概率为 \(O(R/(LX\tau_0\eta^2))\)。

为核对第二项，EX48 的条件塔式在内读数取 \(P_{k-2}\)、外读数取 \(P_{k+C_*R+2}\) 时同样适用。故 \(E|\pi-P_{k-2}|^2\) 至多两片各自预测平方范数之差。对 \(k\) 平均，该差只余 \(O(R)\) 个首尾项，每项差至多 \(\sum d_j=O(1/X)\)，再用 Markov。第一项的概率是 \(O(1/X)\)。这里没有用第二项的小概率丢弃其梯度平方。

### 3.2　与原两片的可见性、时间 Hessian 矩合并

记 \(m=\|v_z\|^2,\ g_i=\langle (v_z)_i,\chi (v_z)_i\rangle\)（\(i=t,s\)），\(q_z=\|(1-\Pi_{\mathcal S}) f_z\|^2\)。沿用 [EX5–6a](../physical-einstein168/SLICE.md) 的
\[
 \Xi_z=\max\{4\|(v_z)_t\|^2/(27\beta),\ \mu_L{\cal M}_0(\chi v_z)/2\},
 \qquad J_L=7/192-1/(12L^2).
\]
这里 \({\cal M}_0\) 按中点时间距离平方、有序双和、\(\beta^{-1}\) 计，导数含 \(d\chi\)。则
\[
 \begin{split}
 J_L\langle z,Bz\rangle^2
 &\le X q_z\left[\tfrac54m-\tfrac54 g_t-\tfrac14g_s-\Xi_z+o(1)|z|^2\right]\\
 &\le X q_z\left[\tfrac54m-\tfrac54 g_t-\Xi_z
       -\tfrac18(\ell T_{I,\varepsilon}(z)+{\cal R}_I(z))
                         +o_\varepsilon(1)|z|^2\right] .         \tag{EX67}
 \end{split}
\]
第二行 \(o_\varepsilon(1)\) 可增加非负余量。这里用 \(\zeta=\chi^\circ\) 或原 \(\chi\) 均有 \(g_s\ge\|w_s\|^2\)。正窗时第一行就是 [EX42](../physical-einstein168/FACE.md) 的一支。一般 EX59 表须核对如下三处。

1. 原抛物权 \(h\) 在两片为零，且各方向平移均值同为 \(J_L\)。精确性和原投影 \(Q\) 给
   \[
      \langle (1-\Pi_{\mathcal S})f_z,{\cal D}^*_\rho(hv_z)\rangle
         =J_L\langle z,Bz\rangle/\sqrt{Z_*}.
   \]
   特别没有把 \(q_z\) 移给 \(r(E_0)f_z\)。
2. 写 \(d=J_L/L^2,\ V_\varphi=\overline{\varphi^2}\)。[EX1](../physical-einstein168/SLICE.md) 首项平移平均后除 \(d\) 为
   \[
   (V_\varphi/d)\|{\cal D}^*_\rho v_z\|^2-
      \tfrac14\langle (v_z)_t,(H_1 v_z)_t\rangle
            \le C(X^{-1}+L^{-2})|z|^2.
   \]
   第一项由精确性和 EX59，第二项用 \(H_1\le L^{-2}\) 的谱上端。若只把正窗的 \(b\) 改写成 \(X\)，第一项的误差不会消失。
3. EX3 只需未截距离矩 \(O(m)\)，这一步 \(b=X\) 足够。随后中点改权、乘子导数的 [ST8](../physical-stride168/WINDOW.md)、EX6a 和 EX33–41 均只用 \(L^{-2}\) 或固定低谱上端。因此势差与外微分给同一方括号。用 Cauchy 即得第一行。误差可统一取正，并使第一行方括号上控非负的散度平方除 \(d\)。

## 4　不先选窗的反向条件

用 EX59 第二张表。上横线指逐列 \(z=e_j\) 按原 \(p_j\) 加权，设
\[
 Q_X=X\bar q=O(1),\qquad P=\sum_j p_j B_{jj},\qquad
 \kappa(s)=\frac{s^2}{-\log(1-s)},\quad \kappa(0)=\kappa(1)=0.
\]
由 [ST1、2](../physical-stride168/WINDOW.md) 和正交损失，
\[
 0\le p_*-P\le C/X,\qquad
 0\preceq B\preceq {\rm Id},\qquad
 \bar m\le\kappa(P)=\kappa(p_*)+o(1).                            \tag{EX68}
\]
确实将 \({\mathsf A}_{e_j}\) 的联合谱质量按 \(p_j\) 混合，丢掉的谱质量放在 \(x=0\)，得到一份概率。\(P\) 是 \(s=1-e^{-x}\) 的均值，\(\bar m\) 是 \(\kappa(s)\) 的均值。\(\kappa(s)=\int_0^1s(1-s)^t dt\)，被积函数在 \(0\le t\le1\) 逐一凹，故可用 Jensen。由 EX67 第一行逐列开根再按 \(p_j\) 作 Cauchy，
\[
 \boxed{\quad Q_X\left[\tfrac54\kappa(p_*)-\tfrac54\bar g_t-
                         \tfrac14\bar g_s-\bar\Xi\right]
                \ge \tfrac7{192}p_*^2-o(1).\quad}                \tag{EX69}
\]
上式先排除 \(p_*\to1\) 的子列。去掉非负扣项后，沿 \(p_*\) 有正下端的子列可以除 \(\kappa(p_*)\)，沿 \(p_*\to0\) 的子列右侧目标也趋零。故全支有
\[
 \boxed{\quad Q_X\ \ge\ \tfrac7{240}[-\log(1-p_*)]-o(1).\quad}  \tag{EX70}
\]
这是 [EX44](../physical-einstein168/FACE.md) 的非线性版。单看 EX70 仍须有 \(Q_X=o(1)\) 才触发极慢支。

对每个号都取单列版触发事件 \({\cal T}_{I,j}=\{\pi_j\in I\}\)，允许任意 Borel \(I\subset[0,1]\)。写
\[
 \bar D(t)=\sum_j p_j D_j(t),\qquad
 R_I=\sum_j p_j E| V_{e_j}-\mathbf1_{{\cal T}_{I,j}}\widehat V_{e_j}|^2 .
\]
这两个量都收**全部**号。对固定 \(\varepsilon>0\)，有
\[
 \begin{split}
 2\,\overline{\|w_s\|^2}- R_I
          &\ \ge\ \ell p_*^2\int_I{dt\over\bar D(t)+\varepsilon}
                             -o_\varepsilon(1),\\
 Q_X\left[\tfrac54\kappa(p_*)-\tfrac54\bar g_t-\bar\Xi
          -\tfrac18 R_I
          -\tfrac\ell8 p_*^2\int_I{dt\over \bar D(t)+\varepsilon}\right]
          &\ \ge\ \tfrac7{192}p_*^2-o_\varepsilon(1).            \tag{EX71}
 \end{split}
\]
用同一 \(h_j={\bf1}_I/(\bar D+\varepsilon)\)，按 \(y=z=e_j\) 各自试 EX62，令 \(T=\int_I(\bar D+\varepsilon)^{-1}\)。逐号平方配方取 \(c=(n/L)P\)。在好号上按 \(p_j\) 求和后，线性项的读数为 \((P-O(1/K_0))T+o_{\varepsilon,K_0}(1)\)，二次费用至多 \((L/n)T\)。这是因为 \(B_{jj}\in[0,1]\)，且坏号总质量 \(O(1/K_0)\)。左边投影平方非负，可补全坏号，故残差仍按全表记。先沿原支，再令 \(K_0\to\infty\) 即得首式。第二式用 \(g_s\ge\|w_s\|^2\) 代回 EX69。这里既没有将乘积平均拆成两个平均，也没有把坏号集中付在所选阈值上。

**只有原片的检验。** 两式中的 \(\bar D\) 只需真空间片。第一式还给
\[
 \boxed{\qquad
   \ell p_*^2\int_I{dt\over\bar D(t)+\varepsilon}
      \ \le\ 2\kappa(p_*)+o_\varepsilon(1),\qquad
   X E_\rho|P_i-P_o|^2
      \ \ge\ {\ell\over2}[-\log(1-p_*)]-o(1).
 \qquad}                                                         \tag{EX72}
\]
后一式取 \(I=[0,1]\)，用 \(\int_0^1\bar D=XE|P_i-P_o|^2\) 及倒数的 Jensen，最后令 \(\varepsilon\downarrow0\)。与 EX70 同样按子列处理 \(p_*=0\) 附近。第一式更强。只要有固定正长的片距区间和阈值集 \(I\)，在所考察子列上
\(\lim_{\varepsilon\downarrow0}\liminf\int_I(\bar D+\varepsilon)^{-1}=\infty\)，该子列必有 \(p_*\to0\)。每一有限格的先去正则化不在结论内。后面的 [TEST.md](TEST.md) 列出这种次序之差以及窄源版本。

以上均为单对号的必要项。[三带证明](TRIPLE.md) 不需要从普通 S1 推出 \(\bar D\) 所需的端点退化，也没有把 \(X\) 倍原片投影损失的既有上端改成小量。
