# 一份共同的相分解同时近似全部热态选择和能级行

[任意正收缩](COHERENCE.md) 允许事后依读数选 \(P\)。这一页把选择次序再加强。可先给出一组**不依赖所选投影、能级基或局域词**的正矩阵，把原热矩阵精确拆开。先细化再扩盒，每个固定词的全部选择误差同时趋零。正矩阵之间不要求对易或正交。

## 1　相标记的正矩阵

对任一 [T102](COHERENCE.md) 的表及一个共同聚点，记 \(\beta=h\gamma\)。有逐格有限族
\[
           \xi_l\in X,\qquad A_l\succeq0,\qquad
               \sum_l A_l=\rho,\qquad
               \sum_l(\operatorname{Tr}A_l)\delta_{\xi_l}
                          \Longrightarrow\beta
\]
使每个固定分离点词或有限线性组合 \(V\) 都满足
\[
 \boxed{\quad
          \left\|M_V-\sum_l S_{\xi_l}(V) A_l\right\|_1
                         \longrightarrow0 .
             \quad}                                               \tag{T118}
\]
有限族的长度可随格变化。因而对所有 \(\|P\|\le1\) 同时有
\[
        \omega_P(V)=\sum_l S_{\xi_l}(V)\operatorname{Tr}(P A_l)+o(1).
\]
\(P\) 为正收缩时系数非负，总和为 \(\operatorname{Tr}P\rho\)。若 \(\beta\) 恰支在 \(k\) 个相，可始终只用这 \(k\) 个标记。零测度时任选一相即可。

**证明的第一步。** 记 \(\mathcal V=\{v=S_\xi(V)\}\)，这里 \(V\) 允许有限和。由 [SLOW §3](SLOW.md)，其实值部分在实 \(L^1(\beta)\) 稠密。具体地，实部可由 \(V\) 与其共轭的和实现，有限乘积可用长间隔的词在二范数中逼近。对 \(v\) 实值，[T111](COHERENCE.md) 和它对 \(-V\) 的版本给
\[
                  \limsup\|M_V\|_1\le\int |v|\,d\beta .           \tag{T119}
\]
对复 \(v\) 可用两倍的右端。若 \(v\) 逼近非负函数 \(a\)，则将 \(M_V\) 换成实部的正部分至多付
\(\int |v-a|d\beta+o(1)\) 的迹范数误差，此处取 \(v\) 实值。上极限记号在固定共同聚点上取，成立是因为每种拟失败的投影都允许继续共同提取。

先固定有限个词 \(V_j\)。取 \(X\) 的有限 Borel 分割 \(C_l\)，其上各 \(v_j\) 的振幅至多 \(\delta\)，每格取 \(\xi_l\) 作代表。以实词值 \(u_l\) 逼近 \(\mathbf1_{C_l}\)，使全部 \(L^1(\beta)\) 误差之和小于 \(\delta\)。取 \(S_l=(\Re M_{U_l})_+\)，\(S=\sum S_l\)。由 (T119) 及线性，
\[
 \limsup\!\left(\|S-\rho\|_1+\sum_l|\operatorname{Tr}S_l-\beta(C_l)|
        +\max_j\left\|M_{V_j}-\sum_l v_j(\xi_l)S_l\right\|_1\right)
                     \le C\delta ,
\]
其中 \(C\) 可依赖有限词列表与 \(\beta(X)\)，与格距无关。可另要求分割直径小于 \(\delta\)，或直接在有限支撑上作单点分割，忽略其余零测部分。

**精确恢复总热矩阵。** 由 \(0\le S_l\le S\)，在 \(S\) 的支撑上写 \(S_l=\sqrt S\,D_l\sqrt S\)。这可先在 \(\sqrt S\) 的像上定义有界二次型，再延拓。给核空间任意一份 \(D_l=I\)，其他为零，得 \(D_l\ge0,\sum D_l=I\)。令
\(A_l=\sqrt\rho\,D_l\sqrt\rho\)，则
\[
       \sum_l\|A_l-S_l\|_1
           \le(\sqrt{\operatorname{Tr}S}+\sqrt{\operatorname{Tr}\rho})
                                   \sqrt{\|S-\rho\|_1}.
\]
展开两项差，插入 \(D_l^{1/2}\)，逐项用二范数 Cauchy 再对 \(l\) 求和即可。其间
\(\|\sqrt S-\sqrt\rho\|_2^2\le\|S-\rho\|_1\)
可令 \(D=\sqrt S-\sqrt\rho\)，以 \(\operatorname{sgn}D\) 配对 \(S-\rho\)，所得为
\(\operatorname{Tr}|D|(\sqrt S+\sqrt\rho)\ge\operatorname{Tr}D^2\)，最后一步在 \(D\) 的特征基上用 \(\sqrt S+\sqrt\rho\ge\pm D\)。

先对有理或嵌套点位的可数词及有理复线性组合对角选择，按两重极限取逐级精度，同时用有限分割直径保证相标记测度收敛。对其余实分离点，用 (T109) 和普通反射二范数连续性逼近左侧，对右侧则对每一对固定词使用相标记测度的弱收敛及逐相连续性。相权受普通表常数倍上控，所以相侧的 \(L^1\) 误差也趋零。这证明 (T118)。

## 2　同一个分解给每个热行的局域谱

在表的任一正交实根特征基上用 [T71](SLOW.md) 的 \(q_i,M^V_{ij}\)。对 \(q_i>0\) 置
\[
                    \pi_i=\sum_l
                       \frac{\langle i,A_l i\rangle}{q_i}
                                                     \delta_{\xi_l}.
\]
这些为概率，\(\sum_i q_i\pi_i\Rightarrow\beta\)，同一批 \(\pi_i\) 适用于所有局域词。对有界连续 \(F:\mathbb R\to\mathbb C\) 紧支于正能区，有
\[
 \boxed{\quad
  \sum_i q_i \left|
      \sum_j |M^V_{ij}|^2 F(E_j-E_i)
       -\int_X \sigma_{\xi,V}(F)\,d\pi_i(\xi)
                      \right|\longrightarrow0 .
                      \quad}                                     \tag{T120}
\]
这一式对重根内的正交基选择一致。左侧不是先把全部能级行相加再取绝对值。允许把各行误差分别按最坏方向相加。极化亦给不同局域词的矩阵元版本。

先用 \(F(E)=e^{-2sE}\)，\(s\) 固定非负整数。取词 \(U=(\overline{JV})\tau^{2s}V\)。其总时间带可居中扩到所需宽度，空白扩带时对角元的格幂抵消。按 (T29) 的迹次序，
\[
              (M_U)_{ii}=q_i\sum_j |M^V_{ij}|^2 e^{-2s(E_j-E_i)} .
\]
这里 \(b\) 及镜对的物理宽均可取偶数，\(U\) 的总带宽可取四的倍数。如需平移 \(U\) 以居中，在同一谱根的对角元上也完全相消。对 \(M_U\) 用 (T118)，对角绝对值和不超过迹范数，即证这一步。有限多项式同理。将 \(F\) 写作 \(z=e^{-2E}\) 的函数，在 \(z=0\) 及 \(z\ge1\) 置零。在 \([0,1]\) 一致逼近，\(1<z\le1+\delta\) 用多项式连续性，\(z>1+\delta\) 用 (T30) 的高矩尾估计。只需总热质量的尾估计，因为各行的谱权非负。相侧同理，\(\sigma_{\xi,V}(1)=S_\xi((\overline{JV})V)\) 为连续有界函数。

原格某个给定能级若 \(q_i\) 有正下界，就能从 (T120) 读出该行的混合局域谱。对选择能量区间的后验测度，直接将相同的 \(\pi_i\) 按其热权合成。单相时还得到**所有行在热平均一范数中向同一局域谱集中**。这项结论允许全谱存在大量拓扑简并。式中仍然是同一表的真实跃迁矩阵元，不能以根个数代替。

## 3　不用指定相标记的凸函数检验

给有限个实测试的行向量 \(x_i\)，分量如 (T120) 第一项，相应相向量记 \(x(\xi)\)。对任一全局 Lipschitz 凸函数 \(\varphi\)，
\[
             \limsup\sum_i q_i\varphi(x_i)
                         \le\int_X\varphi(x(\xi))\,d\beta(\xi).
                                                                    \tag{T121}
\]
由 (T120) 的一范数误差、逐行概率 Jensen 与弱收敛即得。特别某个闭凸约束若在所有 \(\beta\) 支撑相上成立，则行到该凸集的距离在热平均中趋零。这一结论不涉及单个 \(q_i\) 趋零的稀有行，也未证明原相在该分解中的正矩阵支撑互相正交。
