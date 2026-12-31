# 原峰的分段速度检验与双横零的单整数窄窗

2026-12-30。P1 条件稿。独核 [Speed361 V1–36](Audit.md)，未发现推翻 V36 的量词错误。新结果包括[实角上的门槛](Density.md)和[横整数矩及熵](Tails.md)。

* 在原峰 \(x=1\) 的固定负带上，给定 \(0<u<A^2/2\) 及任意小的固定 \(\varepsilon>0\)，可将小速度段的偏置系数严格降到 \(\pi/(2A\log T)\) 以下。费用只加在 \(|k|>uT^2\)，至多 \(\varepsilon T\)。一份确切整数 \(k\)、两个精确横零、一只宽 \(e^{-T^\beta}\) 的能窗已可读出正下端，见 (SA15)。
* 同一原峰截面取固定左倾热时 \(x\) 时，实际未筛热迹的角正性把门槛提高到 \(u<A^2\)。可要求整窗位于 \(\mu\le-B_nL-c_mT\)，同一批根的整数计重至少 \(X^{1+B_n}e^{c_mT}\)。这份偏置下端只在 \(p_x\) 下给出。另有一个检验只查 \(Q\) 的倍数上的大速度尾，即可控制所有余类。
* 若同带没有相应的大速度尾，较小门槛下可同时控制 \(Q\le cT\) 的每个余类，见 (SA16)。分母范围的对数由大公因子间距估计消去。
* 对不插纵角的普通谱，所有固定阶横向动量矩都有 \(\sqrt T\) 的尺度，独立复核了 [I6–8](../physical-rootmarks308/Thermal.md) 的三维整数 Rényi 熵上端 \(1/2<\alpha<1\)。另给任意固定逆幂精度的高斯尾和近端点信息界。双横零的分箱例外概率可直接用端点 \(1/2\)。
* [有限例 SA20](Modes.md) 把节点层匹配分布压到 \(|k|\le C T^2\log T\)，同时有整数重数、CH1 型尾、实角非负和原临界的 \(\pi^4/8\) 锐常数。它只测试节点和概率条件。

## 1　同史输入和两种工作带

在四维各向同性纯基本表示 \(SU(2)\) Wilson 同一原史上，正边概率 Haar、反边取逆、每面权 \(\exp[-\beta_{\rm W}(1-\operatorname{ReTr}U_p/2)]\) 一次。保留实际时间键、完整 Gauss 迹、平移与通量、正整数重数、同格换轴、实际四体积共同减法和指定支撑相。用 [#277 A277.1–9](../physical-peakrelay277/README.md) 的普通 S1 全尾、A277.2 正紧盒估计和 A277.5 标记上升，反设 A277.4 的固定正紧空间中三维真零动量归首近零根计重无界。沿 [#302 Heat (13)](../physical-peakturn302/Heat.md) 先定充分大整数 \(m\)，取任意充分晚的下穿峰。另用 [#307 Short](../physical-axialband307/Short.md) 及 [#308 CH1](../physical-rootmarks308/Chirp.md) 的同史几何、普通正谱、实支、真斜切和消混叠输入。没有重新验证这些前提。

以本立方边为单位，两条旁观边为一。\(X=h_n+O(1), L=\log X, T\sim mL, Z(T,1)\asymp_m X\)。沿短边 \(x\) 作时间，空间恒为 \((T,1,1)\)，
\[
 Z(T,x)=\sum_i e^{x\mu_i},\qquad p_x(i)=e^{x\mu_i}/Z(T,x),\qquad
 P_i=2\pi k_i/T,\quad \ell_i\in\mathbb Z^2 .
\]
\(B_n\) 用 Short 的定义。下文两种情形可分别使用。

**原峰。** 取 [S6](../physical-axialband307/Project.md) 及 [S8–9](../physical-axialband307/Seams.md) 的固定 \(0<d_0<D_0\) 和非负筛选 \(F_T\)，必要时先扩大 \(D_0\) 或缩小 \(d_0\)。取
\[
 x=1,\quad b=1,\quad
 \mathcal B=\{-2D_0T\le\mu\le-d_0T/2,\ \ell=0\},\qquad
 d\nu=\mathbf1_{\ell=0}F_T(\mu/T)dp_1/m_0,\quad m_0\ge c_m/T.
                                                                    \tag{SA13}
\]
\(m_0\) 是归一化分母，\(\nu\) 的节点上端用 S9。不假定筛选以后角函数仍非负。

**固定左倾。** 先固定充分小的 \(\eta>0\)，任取 \(\delta\in[\eta,2\eta]\)，令
\[
 x=1-\delta,\quad b=2,\quad
 \mathcal B=\{-DT\le\mu\le-B_nL-gT,\ \ell=0\},\qquad
 d\nu=\mathbf1_{\ell=0}dp_x/m_0,\quad m_0=p_x(\ell=0)\ge c_m/T.
                                                                    \tag{SA14}
\]
这里 \(g=g(m,\eta)>0\)，\(D\) 充分大。由 [A7](../physical-peakturn302/Multiply.md) 及 [S28](../physical-axialband307/Windows.md)，
\[
 \log Z(T,x)\ge L+\delta B_nL+\gamma_m\delta^2T-O_m(1).
\]
取 \(g\le\gamma_m\eta/2\)，用 \(Z(T,1)\) 反向估浅端，半时法估深端，得 \(p_x\{\mu\notin[-DT,-B_nL-gT]\}\le e^{-\kappa_0T}\)。\(m_0\) 的下端用 [R5](../physical-axialband307/Transverse.md)。使 S8 的核心包含此带，S9 与带外误差给 (SA14) 的全部节点上端。**这里始终对完整的双横零热律作平方分解。** 对每个实 \(s\)，\(m_0\Phi(s)\) 是完整三角度实迹的归一值在两条横角上的 Haar 平均，故非负。该正性由原核及全迹实角延拓给出，未把硬带单独看成非负角函数。

两种情形下 \(A\in(1,2]\) 均取当前 S8 已知的一份分母系数，\(d=1/A\)。若要共用同一份 \(A\)，先让上述（固定）两带都落在同一核心和支撑的适当位置，再选 \(A\) 及节点指数。\(P\) 的截断 \(P_T=\min(|P|,T)\) 在两种情形均相同。

## 2　一条无分支的必要不等式

固定 \(0<u<bA^2/2\) 和 \(\varepsilon>0\)。取 \(u<v<bA^2/2\)。写
\[
   W(y)=\min\{1,(y-u)_+/(v-u)\},\qquad
   G_T(k)=\frac{a_0}{\log T}P_T+\varepsilon T W(|k|/T^2).
\]
存在 \(0<a_0<\pi d/2\) 和 \(0<\beta<1\)，使每个充分晚层都能选到一个**确切**整数 \(k_*\) 和工作带内一只宽 \(e^{-T^\beta}\) 的闭窗 \(I\)，满足
\[
 \begin{gathered}
  T^{1+\beta}\le |k_*|\le e^{\varepsilon T},\qquad
  \mathcal C=\{k=k_*,\ \ell=0,\ \mu\in I\},\\
  \boxed{\quad \log p_x(\mathcal C)+G_T(k_*)\ge T^\beta.\quad}
 \end{gathered}\tag{SA15}
\]
可同时要求 \(p_x(\mathcal C)\ge e^{-\varepsilon T}\)。在 (SA13) 下同一格有 \(\#\mathcal C\ge X e^{cT}\)。在 (SA14) 下同一格有 \(\#\mathcal C\ge X^{1+B_n}e^{cT}\)，\(p_1(\mathcal C)\ge e^{-CT}\)。\(a_0,\beta,c,C\) 可以依赖所列固定参数，特别不要求对 \(\varepsilon\downarrow0\) 一致。

该式也给 \(\log E_{p_x}[\mathbf1_{\mathcal B} e^{G_T(k)}]\ge T^\beta\)。换成 \(e^{\varepsilon T W}\cosh(a_0P_T/\log T)\) 只损 \(\log2\)。其意义是不能同时在小速度段满足相应的偏置上端、又在高速度段满足预定的指数衰减。\(W\) 在大速度上非零，不能删掉它并宣称已排除 V36 第一支。

**证明。** 先令 \(\lambda>0\) 充分小，取 \(10\lambda<\varepsilon\) 且 \(10\lambda<d_0/2\) 或 \(10\lambda<\min(\kappa_0,xg)\)，视工作带而定。对 \(\nu\) 作 [SA1](Density.md) 的尾检验，取 \(H=T\)。

若 \(\nu(|k|\ge vT^2)>e^{-\lambda T}\)，则 \(p_x(\mathcal B,|k|\ge vT^2)\ge c_m e^{-\lambda T}/T\)。原峰直接撤筛，左倾时另付 \(e^{-\kappa_0 T}\)。将硬带分成 \(N\le C T e^{T^\beta}\) 格，端点处可用较短格再在带内补齐。按 [SA12](Tails.md) 取 \(u'=4\lambda T\) 的例外量，得到同一格
\[
          |k_*|\le T^2 e^{2\lambda T},\qquad
          \log p_x(\mathcal C)\ge-4\lambda T-T^\beta-O(\log T).
\]
此时 \(W=1\)，故任取 \(0<\beta<1\) 均有余量。这里 \(u'\) 也可优化到 \(2\lambda T+O(\log T)\)。

反之 (SA1) 成立。由 (SA2) 的第一行，可固定 \(0<\Delta<d/2\) 使 \(|\Phi(s)|\le e^{-cT}\) 在 \([d-\Delta,d]\) 上成立。令
\[
 a_0=\pi(d-\Delta/2)/2,\qquad \gamma=a_0/\log T,\qquad
 \rho=1-\pi(d-\Delta)/(2a_0)>0 .
\]
取 \(M=E_\nu\cosh(\gamma P_T)\)。若 \(\log M<\gamma T/4\)，删去 \(|P|\ge T\) 只付至多 \(2e^{-3\gamma T/4}\) 的质量。截断后在 \([d-\Delta,d-\Delta+\gamma/4]\) 等距取 \(N'=\lfloor c_0\gamma T\rfloor\) 点，按 [V4](Strip.md) 的圆盘插值，节点误差放大至多 \(C^{N'}\)，原点处 Blaschke 乘积模至多 \(\exp[-c N'e^{-\pi(d-\Delta)/(2\gamma)}]\)。因此两种 \(M\) 大小下都有
\[
                  \log M\ge c T^\rho/\log T .
\]
从这一**正**偏置读数中扣去 \(|k|\ge vT^2\) 费用至多 \(e^{\gamma T-\lambda T}\)，左倾时另扣工作带外至多 \(C T e^{\gamma T-\kappa_0T}\)。这次删尾与前面圆盘插值中删去 \(|P|\ge T\) 是两次不同操作。乘回 \(m_0\) 并去掉 \(F_T\le1\) 后，在实际带内 \(|k|<vT^2\) 仍有同阶对数下端。取 \(0<\beta<\rho\)，按至多 \(O(T^3 e^{T^\beta})\) 个整数和能箱分割。某格满足
\[
             \log p_x(\mathcal C)+\gamma P_T(k_*)\ge2T^\beta .
\]
由 \(p_x\le1\) 得所需整数下端，由 \(\gamma T=o(T)\) 得 \(p_x(\mathcal C)\ge e^{-\varepsilon T}\)。

最后计重按 \(Z(T,x)e^{-x\sup I}p_x(\mathcal C)\) 给下端。在两段都只需 \(\log p_x(\mathcal C)\ge-5\lambda T\)，故原峰剩下 \((d_0/2-5\lambda)T\) 余量。左倾时 \(\delta B_n L+x B_nL=B_n L\)，剩下 \((xg+\gamma_m\delta^2-5\lambda)T\) 余量。撤回原权用 \(Z(T,x)e^{(1-x)\mu}/Z(T,1)\) 在该带上的下端。这个损失可能有 \(T\) 阶。

## 3　逐余类与只查零余类

若预定 \(0<v<3bA^2/20\) 且 (SA1) 对 \(H=T\) 成立，则同一工作带中有 \(a_0<\pi d/2,\ \beta,c>0\)，使全部 \(1\le Q\le cT,\ r\bmod Q\) 均可读出
\[
 \boxed{\quad
  k_*\equiv r\pmod Q,\quad T^{1+\beta}\le |k_*|<vT^2,\qquad
  \log p_x(\mathcal C)+\frac{a_0P_T(k_*)}{\log T}\ge T^\beta .\quad}  \tag{SA16}
\]
格宽、计重及撤权同 §2。整数和窄窗可以依赖余类。确实 (SA2) 的第三行在固定段上同时控制全部 \(Tj/Q+s\)。有限 Fourier 反演后各余类质量为 \(1/Q+O(e^{-\sigma T})\)，段内条件特征函数上端至多 \(2Qe^{-cT}\)。条件尾多付 \(2Q\)，其余同 §2，乘回余类质量只损 \(O(\log T)\) 的对数。若只要求固定的 \(Q\)，速度上端可按 (SA2) 第二行用 \(\mathcal D=\{q:q\mid Q\}\)。

另在 (SA14) 下，固定 \(Q\ge1\) 与 \(0<v<A^2/Q\)，**只查 \(k\equiv0\pmod Q\)**。若
\[
     \nu\{k\equiv0\pmod Q,\ |k|\ge vT^2\}\le e^{-\lambda T},       \tag{SA17}
\]
则零余类有 (SA16)。对每个 \(r\bmod Q\)，整条余类上的工作带偏置矩都有同一类幂次对数下端。对 \(r\ne0\) 要读单个 \(k\) 时，在 (SA16) 把整数上端换为 \(e^{\varepsilon T}\)，并把 \(P_T\) 换成 \(P_{2T}\)。同级计重仍成立。

写 \(F_r(s)=E_\nu[\mathbf1_{k\equiv r}e^{isP}]\)。由完整双横零迹的非负性，
\[
       |F_r(s)|\le Q^{-1}\sum_{j=0}^{Q-1}\Phi(s+Tj/Q)=F_0(s).
\]
对 \(F_0/F_0(0)\) 用 \(p\) 为 \(Q\) 倍数的 \(s=T/p\) 节点，近 \(d\) 密度下端为 \(T/[Q(s+R)^2]\)，误差 \(O(1)\)，间距仍至少 \(1/(A^2T)\)。平方分解连同 SA2 的证明可用于 \(v<A^2/Q\)。由 (SA17) 得 \(F_0\) 在固定实段指数小，从而每个 \(F_r\) 都指数小。

对每一非零余类，依 §2 得到
\[
 E_{p_x}[\mathbf1_{\mathcal B,k\equiv r}\cosh(a_0 P_T/\log T)]
        \ge \exp(cT^\rho/\log T).
\]
若 \(|P|<2T\) 部分承担至少一半，按多项式多个 \(k\) 分箱即可。否则 \(|P|\ge2T\) 部分的真实热质量至少 \(e^{-w}\)，其中 \(w=a_0T/\log T-c'T^\rho/\log T\)，取小一些的 \(c'>0\)。用 SA12 取 \(u'=2w+C\) 及充分大的固定 \(C\)，得一格
\[
      |k_*|\le C' T^2 e^w,\qquad
      \log p_x(\mathcal C)\ge -2w-T^\beta-O(\log T).
\]
\(P_{2T}(k_*)=2T\) 正好支付两倍的概率对数。实际上可将 \(2T\) 的补偿只用于 \(|k|>T^3\)，此前所有格仍用 \(P_T\)，因为 \(|k|\le T^3\) 的格数仍为多项式。仅 (SA17) 并不直接限制非零余类的大速度尾。

## 4　原临界系数与趋零的附加费用

还有一个无分支版本，适用于 (SA13) 和 (SA14)。固定任意 \(p>1\)，及 §2 的 \(u<v<bA^2/2\)。置
\[
       L_T=T\log\log T/\log T,\qquad
       \gamma_*=\pi d/(2\log T).
\]
则存在常数 \(C\)，使每个充分晚层在同一工作带内都有一只宽 \(e^{-(\log T)^p}\) 的闭窗、一个整数和两个精确横零，满足
\[
 \begin{gathered}
 T(\log T)^p\le |k_*|\le e^{C L_T},\qquad
 \log p_x(\mathcal C)\ge-C L_T,\\
 \boxed{\quad \log p_x(\mathcal C)+\gamma_* P_T(k_*)+
             C L_T W(|k_*|/T^2)\ge (\log T)^p .\quad}
 \end{gathered}\tag{SA18}
\]
计重及撤权仍如 §2。特别地，若 \(p_x(\mathcal B, |k|\ge vT^2)\le e^{-C L_T}\) 且 \(C\) 充分大，末式可以去掉整个 \(W\) 项并取 \(|k_*|<vT^2\)。

取 (SA1) 的 \(\lambda=1\)，\(H=K L_T\)，其中 \(K\) 是待定的大常数。若尾检验失败，§2 的第一段将 \(\lambda T\) 换成 \(H\)，并将分箱对数换成 \((\log T)^p+O(\log T)\)，给 \(\log p_x(\mathcal C)\ge-5H\)，\(W=1\)。否则 (SA2) 在 \([d-cH/T,d]\) 有 \(e^{-cH}\) 上端，其中 \(c\) 独立于 \(K\)。该实段宽度与 \(\gamma_*\) 之比趋无穷，且 \(H/(\gamma_* T)\to\infty\)。在左端放入 §2 的 \(\asymp\gamma_*T\) 个节点，圆盘法给偏置对数下端
\[
      c'\gamma_*T\exp[-\pi(d-cH/T)/(2\gamma_*)]
                     =c''(\log T)^{cK/d-1}.
\]
先固定 \(K\) 使 \(cK/d-1>p\)，扣尾时 \(e^{\gamma_*T-H}=o(1)\)，再分箱。这证明 (SA18)。若额外有末句的热尾上端，除以 \(m_0\) 后还可吸收 (SA14) 的带外误差，直接进入第二段。

## 5　限序及边界

每层先列有限物理前缀、形状、位置、角分母、整步、端点余量和精度，在同一提取的各原外盒中相容加细，再扩外盒，最后升物理层。全部实角、中心和复盘只用于所得标量表。回原格只需每层保留足量的有限根簇，给窄窗预留余量（先分半宽格），用足够大的有限平移模数和 #120 L7 读出精确整数。没有把格距速度与 \(T\) 联动。\(m\) 最后才可对角增大。

在 (SA18) 第一种情形，附加费用仍可大于 \(\gamma_*T\)。在 (SA14) 下 \(p_1\) 的未条件化偏置也不能从 \(p_x\) 无代价获得。没有给原场的动量锥、正隙、普通 S1 或单尺度 32，也未排除三维真零的归首近零累积。

紧致 \(U(1)\) 的平坦角和通量需保留，非零振子在放长单轴时出现低能不等于同比紧盒堆积。Banks–Zaks 和热边界 \(\mathcal N=4\) 若同比热迹有界，缺少下穿所需的高秩前件。固定热临界厚度的 Ising 解禁闭路径也不在四轴同比正紧盒内。

本目录执行 `python3 -IB signal.py`，仅 Python 标准库，离线且不写入。脚本核对有限算术、复数多项式和概率费用，不能替代解析估计、物理输入及先后限。

独立脚本在本目录复算共 **54,611** 项。SA4 的小分母部分以整数筛逐个核对，SA3 另以两种独立排列数节点、用有理数计间距。其余覆盖平方分解示例及截尾移零、余类支配、圆盘距离、V10 边线、正弦差分、分箱、撤权、SA18 指数恒等式、SA20 卷积的离散版本和分层舍入。复指数及三角函数按浮点容差检验。脚本没有模拟真实 Wilson 场或证明极限分布。
