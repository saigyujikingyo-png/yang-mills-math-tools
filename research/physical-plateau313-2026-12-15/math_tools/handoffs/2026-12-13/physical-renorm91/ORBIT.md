# 空间三元组的计数和单片估计

沿 [SLICE](SLICE.md) 的图和记号。目标是把 \(\log{\cal M}(\epsilon)\) 同时用于两端信息的上界和原格真空归一热迹的下界，误差均为 \(O(1)\)。单根整圈的逐面误差在此精度不够，须使用一张空间片的平均。

## 1　线性轨道管和第四个分量

固定某一图，记 \(Y_s=(Y_1,Y_2,Y_3)\in\mathfrak k^3\)，轨道距用 \(K\) 及欧氏范数。对 \(|z|\le 2\delta\) 的三元组令
\[
 \begin{split}
 p_z(r)&=\Pr_{u\in K}(|\operatorname{Ad}u\,z-z|\le r),\\
 v_z(r)&=\operatorname{vol}\{w\in\mathfrak k:|w|\le\delta,\,
                                  |[w,z]|\le r\}.
 \end{split}
\]
对 \(0<r\le1\) 一致有
\[
 p_z(r)\asymp v_z(r),\qquad
 \operatorname{vol}\{z': d_K(z',z)\le r\}
                         \asymp r^{3k}/p_z(r).                    \tag{O1}
\]
此处轨道管在整个 \(\mathfrak k^3\) 中量体积。第一式的下端取单位小图，\(|e^{\operatorname{ad}w}z-z|\asymp|[w,z]|\)。上端用有限个固定小图覆盖 \(K\)，每图中若有合格 \(u\)，则该图内所有合格者左乘 \(u^{-1}\) 都落在单位小图内并以 \(2r\) 合格。线性条件下 \(\delta,r\) 变固定倍数仅需同步缩放 \(w\)，故只付常数。第二式先按 \(u\) 平均中心为 \(\operatorname{Ad}u\,z\) 的欧氏球。任一半径 \(r\) 管内点被 \(2r\) 球覆盖的比例至少 \(p_z(r)\)，被 \(r\) 球覆盖的比例至多 \(p_z(2r)\)。由第一式及线性缩放得 (O1)，也包括 \(k=0\)。

记
\[
                  l=1+\lfloor C(Y)/\epsilon\rfloor .
\]
在 \(l\) 固定时，所有可能的 \(Y_s\) 模 \(K\) 可用半径 \(4\epsilon\) 的网覆盖，网点数至多
\[
                         C l^C\,{\cal M}(\epsilon).               \tag{O2}
\]
事实上取 \(4\epsilon\) 分离的极大网。各中心 \(z\) 的 \(\epsilon\) 管互不相交。对管内每个三元组 \(z'\)，取 \(|z'-\operatorname{Ad}u\,z|\le2\epsilon\) 的 \(u\in K\)。允许第四元为 \(\operatorname{Ad}u\,w\)，其中 \(|w|\le\delta,\ |[w,z]|\le\epsilon\)。对 \(u\) 可取可数稠密集中的首个合格者。这个旋转使第四元与 \(z'\) 也以 \(C\epsilon\) 精度对易，且不改体积。由 (O1)，相应四元组集体积至少为 \(c\epsilon^{3k}\)，且 \(|Y|\le4\delta,\ C(Y)\le C l\epsilon\)。以 (L8) 放大积分域及高斯宽度，前述总域体积至多
\(C l^{C}\epsilon^{3k}{\cal M}(\epsilon)\)。网点可选为可行三元组，所以空间交换子也至多 \(l\epsilon\)。

反向估计为
\[
  \operatorname{vol}\{|Y|\le\delta,\ d_K(Y_s,z)\le r,\,
                              C(Y)\le r\}\le C r^{3k}.             \tag{O3}
\]
若非空，移中心至一个合格点并将半径增倍。对每个合格三元组，将其第四元共轭到 \(z\) 附近对应的坐标，第四元可用体积至多 \(v_z(Cr)\)。再乘管体积即得。

## 2　空间稳定子可能更大

令 \(g_s=(g_1,g_2,g_3)\)，\(H=C_G(g_s)\) 表示同时稳定子，\(s=g_4\) 规范化 \(H\)。\(K=C_H(s)\)。把空间变量读成
\[
                  \Phi(z)=[(\exp z_i\,g_i)_{i\le3}]\in G^3/G.
\]
对任意 \(r\le1\)，任何 \(G^3/G\) 中的半径 \(r\) 球，在 \(|z|\le\delta,\ z\in\mathfrak k^3\) 的原像可用至多固定 \(C\) 个半径 \(Cr\) 的 \(K\) 轨道球覆盖。先移中心至一个原像点，应用 [SLICE §1](SLICE.md) 对空间三元组的法向投影，将问题化为 \(H\) 在 \(V_0=(\operatorname{Lie}H)^3\) 上的线性作用。空间 \(\mathfrak k^3\) 是 \(\operatorname{Ad}s\) 的不动空间。下面给一般证明。

设紧 Lie 群 \(H\) 正交作用在 \(V_0\)，正交映射 \(S\) 与 \(H\) 的一个自同构 \(\sigma\) 满足 \(\sigma\) 的幂预紧且
\(S(u x)=\sigma(u)S(x)\)。令 \(K=H^\sigma\)。则在 \(V_0^S\) 内，一个 \(H\) 轨道球只需有界多个同阶半径的 \(K\) 轨道球。对维数归纳。可将中心取在 \(V_0^S\) 内，中心为零或半径与中心大小可比时直接由欧氏球覆盖。其余情形按齐次性取单位中心、充分小半径。对每个固定单位 \(x\in V_0^S\)，取 \(H\) 轨道法空间 \(W_x\)。切空间在 \(S\) 下的不动部分恰为 \(K\) 的轨道切空间。确实，对不动切向量的任一微分原像按 \(\sigma\) 的幂闭包作 Haar 平均，得到不动原像。

于是 \(W_x^S\) 正是 \(V_0^S\) 中对 \(K\) 的法空间。邻近 \(x\) 的不动点可由 \(K\) 移至 \(x+W_x^S\)。由同一法向投影，切片内 \(H\) 轨道距与 \(H_x\) 在 \(W_x\) 的轨道距等价。\(H_x\) 被 \(\sigma\) 保持，其不动群为 \(K_x\)。法空间有一条平凡方向 \(\mathbb R x\)，在轨道球中这一分量变化至多 \(Cr\)。其余 \(W_x\cap x^\perp\) 维数严格下降，可归纳。由单位不动球面紧性，只需有限个这样的邻域。一个小球与每个邻域相交时可在该交集中重新取中心并加倍半径。所得有界个 \(K_x\) 轨道球也给 \(K\) 球。归纳终止于维数零。所有实际用到的幂闭包均在初始紧群 \(G\) 的共轭像内。

所以 (O3) 在 \(d_K\) 条件改为 \(d_{\rm orb}(\Phi(Y_s),z')\le r\) 时仍成立，\(z'\) 甚至无需来自本图。这里不能直接把 \(H\) 和 \(K\) 等同。

## 3　用一张片估计三元组

对固定时间 \(t_0\)，用本图定义一个仅依赖该空间片的估计量 \(F\in G^3/G\)。在所有表示
\[
 U^{\rm sp}=\omega\cdot(\exp W\, B^{\rm sp}(z)),\qquad
   |z|\le\delta,\quad z\in\mathfrak k^3,\quad \|W\|_2\le\epsilon n^b
\]
中，选择使
\[
           n|\bar W|,\qquad
 \bar W=n^{-3}\sum_{\mathbf x}\operatorname{proj}_{\operatorname{Lie}H}
                                                  W(\mathbf x)
\]
最小的一个，输出 \(\Phi(z)\)。无解时任取固定值。可作 Borel 选择。比如对紧参数域用逐次细分的有限闭覆盖，每次取第一个与极小解集相交的闭片并继续。各闭片上可行性的投影为紧集，极小值的子水平集同样为紧集，故选择可测。对 (L2) 中的场，真实的 \(Y_s,Z^{\rm sp}\) 总可行，且
\[
 d_{\rm orb}(F,\Phi(Y_s))\le C n|\overline{Z^{\rm sp}}|+o(\epsilon).
                                                                    \tag{O4}
\]

证明与 (L2) 的唯一性相关，但此处不对 \(W\) 施加横向条件。由空间整圈及法向投影，两组可行表示的相对规变在根处距一个 \(w\in H\) 至多 \(\epsilon n^{O(1)}\)，而 \(U_s'=\operatorname{Ad}w\,Y_s\) 与 \(z\) 的差也在此界内。沿树递推后可将相对规变写成 \(\exp\phi_{\mathbf x} w\)，\(\|\phi\|\le\epsilon n^{O(1)}\)，再在 \(H\) 内微调 \(w\)，令 \(\phi\) 在 \(\operatorname{Lie}H\) 的平均为零。以此规变从真实表示转到所选表示，逐边 BCH 得
\[
 W_i=\operatorname{Ad}w\,Z^{\rm sp}_i
    +\log(\exp(U'_{s,i}/n)\exp(-z_i/n))
    +\phi_{\mathbf x}-\operatorname{Ad}(B_i(U_s';\mathbf x))
                       \phi_{\mathbf x+e_i}+O(\epsilon^2 n^C).
\]
保持中间对数的原值，其模至少 \(c|U'_{s,i}-z_i|/n\)。两项 \(\phi\) 投影平均均为零，因为每个空间扭转在 \(\operatorname{Lie}H\) 恒等，\(\exp(U'_{s,i}/n)\in H\)。投影平均后由所选极小性即得 (O4)。

给定 (L2) 范围的 \(Y\)，在 (L10) 的中心高斯下
\[
       \Pr(n|\overline{Z^{\rm sp}}|\ge r\epsilon)\le C e^{-c r^2}
                                                        \quad(r\ge0). \tag{O5}
\]
具体地，按联合底频率 \(p_*=(2\pi l+\theta)/n\) 分解 \(\mathcal D\)。各 \(\operatorname{ad}Y_i\) 保持这些块，不需要相互交换。块内 \(d_Y\) 在 \(\mathcal D\) 上的最小奇异值至少 \(c|p_*|\)，见 (L6) 之前的论证。若 \(|p_*|\le y^{-C_0}\)，(L4) 及字长一阶矩给 \(M_Y=I+O(y^C(|p_*|+\delta/n))\)，取大 \(C_0\) 后下端为常数。其余块用原下端。故在每个保留块
\[
                  \|K_Y^{-1}(p_*)\|\le C(|p_*|^{-2}+y^C).
\]
空间投影平均只保留空间底扭角为零且空间频率为零者。时间频率沿各底色为 \((2\pi j+\theta_4)/n\)，零模已剔除。于是除以 \(\epsilon^2\) 后的方差至多
\[
       C\frac{n^2}{n^4}
        \left[n^2\sum_{j\ {\rm 保留}}|2\pi j+\theta_4|^{-2}+n y^C\right]\le C .
\]
此处 \(j\) 取中心化的代表。固定有限维正态尾即证 (O5)。

## 4　下界只损失一个常数

在 \(0,R/2\) 两片用同图的 (O4)。取整壳
\[
 l=1+\left\lfloor
     \epsilon^{-1}\max(C(Y),\,n|\overline{Z^{\rm sp}_0}|,\,
                                n|\overline{Z^{\rm sp}_{R/2}}|)
                     \right\rfloor .
\]
把真实联合律按图和壳分成子概率。可提升到图坐标后分壳，再推回全部原边与核随机数，因为图内坐标的 \(K\) 歧义不改壳号。每一项上两估计量距离至多 \(C l\epsilon\)。任意一个半径 \(C l\epsilon\) 球内的第一边缘质量至多
\[
                   C l^C e^{-c l^2}/{\cal M}(\epsilon).             \tag{O6}
\]
事实上 \(\Phi(Y_s)\) 须在常数倍的球内，且 \(C(Y)\le l\epsilon\)。由 (L10) 可以从指数或 (O5) 提取 \(e^{-c l^2}\)，再用第 2 节加强的 (O3) 即得。壳的最大可能半径是 \(\epsilon n^{O(1)}\)。

应用 [SMALL (V4)–(V5)](SMALL.md) 于两段真实 Wilson 路径，和该文第 3 节相同选择 \(A\) 使方括号在细化极限后为 \(1-o(1)\)。读取整张粗片仍只用同一时间厚度，附加两侧独立种子。对每个子概率分别用 (V5) 的 Cauchy 证明，算子范数至多是 (O6) 的平方根。即使分壳依赖整条路径，子密度逐点平方根之和也支配全密度的平方根，正核上可用三角不等式。所有图及壳求和至多 \(C/\sqrt{{\cal M}(\epsilon)}\)。未覆盖的场用 Hilbert–Schmidt 范数，(L1) 的坏概率小于任意 \(h^{-B}\)，可吸收。故
\[
 \liminf_{N\to\infty}
       [S^{\rm bare}_{N,p,h}(R;R^3)-\log{\cal M}(h^{-1/2})]\ge -C
                                                        \quad(h\gg1). \tag{O7}
\]
这里用了 (L8) 的倍数稳定性。没有固定 \(h\) 后再令中间格数 \(n\) 趋于无穷。

