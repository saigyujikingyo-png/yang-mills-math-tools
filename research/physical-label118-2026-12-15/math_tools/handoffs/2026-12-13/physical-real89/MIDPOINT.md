# 真 Wilson 时间电面给出的正半步

本页去掉第 86 轮 [CUT (23)](../physical-confinement86/CUT.md) 与 [DUAL](../physical-confinement86/DUAL.md) 的偶格限制。先不需要跨盒调参。群 \(G\) 紧连通，记号同 [LIFT (18)–(22)](../physical-confinement86/LIFT.md)。\(A=\ker(\widetilde G\to G),\ C=Z(\widetilde G),\ \Gamma=Z(G),\ k=|A|\)。取 \(d=d_N,\ \beta\ge b\log d\)，四个物理长度在任意指定正紧集内。时间方向任选。对固定空间磁标 \(m\in C^3\)，构造一个与时间长度无关的、**正半定且核逐点非负**的转移 \(P_m=B_mB_m^*\)。取 \(H=C^3\)，它作用在
\[
          L^2(dU)\otimes\ell^2(H)
\]
上，\(U\) 仍是原 \(G\) 空间片。令 \(D_e f(U,\alpha)=f(U,\alpha-e)\)，\(e\in H\)。有 \(P_mD_e=D_eP_m,\ \|P_m\|\le\|T_0\|=\lambda\)，且对**任意整数**时间步数 \(n\) 落在所取物理区间内成立
\[
 \boxed{\quad
  \left|\operatorname{Tr}(D_eP_m^n)-\mathcal Z_N(m,e)\right|
             \le Z_{G,N}(0)\exp[-c\,d^{\varepsilon_*}\log d].
         \quad}                                                    \tag{M1}
\]
\(\varepsilon_*>0\) 取充分小的固定值。此处 \(\mathcal Z_N\) 仍是原格 [LIFT (21)](../physical-confinement86/LIFT.md) 的 \(k^3\) 倍分类积分。构造没有声称原先按整步板直接定义的相位核本身半正定。所有比较都可同乘体积减法。

## 1　中点积分精确给原时间价

在原矩阵实向量空间使用 \(|Q|=\|Q\|_{\rm Frob}/\sqrt{\mathrm{repDim}}\)，实维数 \(D\)，\(dY\) 为该内积的 Lebesgue 测度。由[原面价](../../2026-12-12/physical-rg83/INPUT.md) \(s(g)=|g-I|^2/2\)，有
\[
   L_\beta(u,Y)=(2\beta/\pi)^{D/4}e^{-\beta|Y-u|^2},
 \qquad
   \int L_\beta(u,Y)L_\beta(v,Y)dY=e^{-\beta|v-u|^2/2}.             \tag{M2}
\]
给前片 \(U\)、后片 \(V\)。在前片与中片间取顶点 Haar \(a_x\) 及平坦三末缝 \(r\in\Gamma^3\)，后片与中片间独立取 \(b_x,l\)，两份缝都均匀。两半步均朝向中片。对有向空间边 \(i:x\to x'\)，置
\[
           u_i=a_x^{-1}U_i a_{x'} r_i^{-1},\qquad
           v_i=b_x^{-1}V_i b_{x'} l_i^{-1}.
\]
\(r_i,l_i\) 表示相应一上链在该边的值。记 \(g_x=a_x b_x^{-1},\ h=r-l\)。则 \(v_i u_i^{-1}\) 经 \(a_x\) 共轭恰为
\(g_x V_i g_{x'}^{-1}U_i^{-1}h_i\)。各 \(g_x,h\) 仍服从所需独立 Haar 及均匀律。若不作任何通量筛选，沿每条空间边用 (M2)，前后各付一次空间磁权平方根，积分两组规边及缝，即精确给 \(T_{\pi m}\Pi_{\Gamma,0}\)。

为了**读通量**，为每个 \(Y_i\) 取 \(G\) 上一个最近点 \(M_i\)。只须固定可测规则。也可在 \(G\) 的一个管邻域使用唯一投影，其余取 \(I\)，下文只在邻域内估距离。反边取 \(M_i^{-1}\)。中片不加任何 Wilson 磁价。两半步分别在 \(U,M\) 和 \(V,M\) 这两组真正的 \(G\) 片上执行 [CUT §1–2](../physical-confinement86/CUT.md) 的单片与一步板判定，阈值和厚度在下一节指定。三片磁面扭曲均为 \(\pi m_*\)，两个朝中片的板电扭曲为 \(r,l\)。同一 \(M\) 使用同一片规则。

用 \(W_{\pi m}(U)\) 表示空间磁权。令
\[
 B_m(U,\alpha;Y,\alpha')=
  W_{\pi m}(U)^{1/2}
    \mathbb E_{a,r}\!
       \left[\prod_i L_\beta(u_i,Y_i)\,
          {\bf1}_{\rm 通过}\,{\bf1}_{\alpha'=\alpha+\theta}\right],
                                                                    \tag{M3}
\]
其中 \(\theta\) 是 [CUT (25)](../physical-confinement86/CUT.md) 的有向增量。另一半步取转置。该核是实非负 Hilbert–Schmidt 核，因为丢掉指示后用 Jensen，再逐边用 (M2) 的 \(u=v\)。故 \(P_m=B_mB_m^*\) 有上述两种正性及标签平移对称性。按标签作 Fourier 分解，每块核的模由丢掉判定后的 \(T_{\pi m}\Pi_{\Gamma,0}\) 支配。用 [TWIST (183)](../../2026-12-12/variance64/TWIST.md) 得范数上端。沿一整步，两半板增量相减。这包括时间规边反向的截面提升约定，按 CUT §3 只增加端值为零的上边缘。

## 2　同时控制原格和加倍时间格的坏分量

记 \(M_0=\lfloor d^\varepsilon\rfloor\) 为原 [SPARSE (16)–(17)](../physical-confinement86/SPARSE.md) 的尺度。选择半板读数所用 \(M_*=\lfloor d^{\varepsilon_*}\rfloor,\ 0<\varepsilon_*<\varepsilon\)，面阈值仍用同一个 \(r_*\) 小提升阈值。时间在此节作为格坐标加倍，不改变原格的积分。

固定全部半步电缝，暂丢掉分类判定。原时间面按 \(h\) 计价。条件于原片、全部规边和缝，各个
\[
                      Y_i-(u_i+v_i)/2
\]
相互独立，密度正比于 \(e^{-2\beta |y|^2}\)。取充分小的固定 \(r_1>0\)。把下列两类异常记在原格上，每个高斯异常记在对应原时间面处。

* 原格扭曲面距一至少 \(r_1\)。
* 上述高斯偏差至少 \(r_1\)。

给任何 \(q\) 个不同的指定异常，其联合质量除以**普通**配分不超过 \(d^{-\gamma_1 q}\)，\(\gamma_1>0\) 一致。对高斯异常先条件积分，单点上端 \(C e^{-c\beta r_1^2}\)。再对原面用 [SPARSE (16)](../physical-confinement86/SPARSE.md)。全程不除以某个稀有扭曲的质量。

没有邻近异常时，\(|u_i-v_i|<r_1\)，两半板时间面距一均为 \(O(r_1)\)，因 \(|M_i-u_i|,|M_i-v_i|\le3r_1\)。中片空间面与 \(u\) 的空间面只差四个小量，而 \(u\) 的磁修正面由 \(U\) 的修正面共轭而来，因 \(r\) 平坦。故取 \(r_1\) 足够小，每一原格或加倍时间格的坏面，都有有界距离内的一个异常作见证。一个异常能见证的面数至多一个固定 \(C_0\)。

以原格距离 \(\le10^9 M_*^3\) 连接异常。要求每一分量的异常数小于 \(M_* /(2C_0+2)\)。如 [SPARSE (17)](../physical-confinement86/SPARSE.md)，未通过的总质量相对普通配分至多 \(e^{-cM_*\log d}\)。确实，取 \(q=\lceil M_* /(2C_0+2)\rceil\) 个连通异常的往返树编码，数目至多 \(C d^4(C M_*^{12})^{2q}\)，取 \(\varepsilon_*<\gamma_1/64\) 即可。通过时，原格及加倍时间格上用 \(M_*\) 的两份 SPARSE 事件同时成立。再要求原格用 \(M_0\) 的事件成立，额外代价更小。此联合事件与磁类和电类的判定无关。

## 3　两种读数相同

取原格的时间规边提升等于两半步提升的有序积，原空间片沿用相同提升。任一原时间面，两个细面提升积经适当共轭后相乘即为原面提升积，中片边抵消。中心扭曲同样相加。离异常有界距离以上，两半步的局部修正使两个积各为 \(O(r_1)\) 的小提升。其乘积仍在唯一小提升邻域，故两份细修正之和就是原面局部修正。原空间面直接相同。

在两个格上按 \(M_*\) 做 [LIFT §2](../physical-confinement86/LIFT.md) 的补洞。把加倍时间格的闭二上链沿原时间面两半相加，空间面取原时刻的限制。这是细分链映射的对偶，保持闭性与六个周期。所得上链与原格补洞之差闭，支在异常 \(O(M_*)\) 邻域内。每个按共三胞相邻的支集部分只涉及上述一个小分量，直径 \(O(M_*^4)=o(d)\)。由 [SPARSE §3](../physical-confinement86/SPARSE.md) 六周期差为零。再把原格的 \(M_*\) 补洞换回 \(M_0\)，差仅支在原坏面的 \(7 M_0\) 邻域，同一理由周期不变。

将 \(\operatorname{Tr}D_eP_m^n\) 展开。在联合好事件上，[CUT (26)](../physical-confinement86/CUT.md) 应用于这条加倍时间轨迹，所有增量之和正是原格的电标，片判定给原格的磁标。标签迹贡献 \(|C|^3\) 乘两标正确的指示。替换为原格的分类指示仅付上节尾。用 (M2) 积回中点，时间规边乘积仍为 Haar，所有整步电缝之和在 \(\Gamma^3\) 均匀。按 LIFT §2，同一总缝的原分类积分完全相同。故正确标签的系数为
\[
                        |C|^3/|\Gamma|^3=k^3 .
\]
这正是 (M1)。有限常数并入指数。

## 4　所有格步的均匀推论

在标签函数 \(\alpha\mapsto\overline{\chi(\alpha)}\) 的块上 \(D_e\) 作用为 \(\chi(e)\)。令 \(P_{m,\chi}\) 为该块转移。由 (M1)，
\[
  \left|\operatorname{Tr} P_{m,\chi}^n
   -|C|^{-3}\sum_e\overline{\chi(e)}\,\mathcal Z_N(m,e)\right|
    \ \le Z_{G,N}(0)e^{-c d^{\varepsilon_*}\log d}.              \tag{M4}
\]
每一块是正半定，且 \(0\le\operatorname{Tr} P_{m,\chi}^n
 \le\operatorname{Tr}(T_{\pi m}\Pi_{\Gamma,0})^n\le Z_{G,N}(0)\)，由逐点支配沿环积分。给定横截面时，(M3) 的规则、尺度和标量均与 \(n\) 无关。除以 \(\lambda^n\)，正时间上端由普通 [Q1](../../2026-12-12/physical-axis84/RECTANGLE.md) 控制。故 [DUAL §1–2](../physical-confinement86/DUAL.md) 的时间导数和逐轴等度连续结论现适用于**全部原格近似**。无需把一根轴改成偶数后假定六周期读数稳定。用于 (M3) 的半步可以按各轴分别选择，(M1) 右边近似的始终是同一个原格六周期表。
