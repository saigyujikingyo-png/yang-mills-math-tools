# 从原时间差的指数矩到三维计数

沿用 [KERNEL](KERNEL.md) 的记号。起点和目标属于同一普通热圆。这里以一个可直接验证的二次费用代替前稿的标记预测上端。新的几何允许只用已能传到极限的反射平方衡量试词精度。

## 1. 任何带信息量约束的预测

取 \(V_i=(F_i(X_0)-F_i(X_k))/2\)，令 \(k_*=\min(k,N-k)\)，\(d_*=\max_i D_{F_i}\)。对任意实数 \(|s_i|\le1\)，有
\[
 \log E\exp\sum_i s_i V_i\le K\sum_i s_i^2,\qquad
              K={2 k_* d_*\over 9}+{1\over45}.                 \tag{8}
\]
取 \(u_i=s_i/4\) 用 [KERNEL (2)](KERNEL.md)。每个位置将两个 \(2\operatorname{artanh}\) 换回线性式，绝对误差至多
\(4|u_i|^3/[3(1-u_i^2)]\le s_i^2/45\)。其余成本用 \((1-|u_i|)^{-2}\le16/9\) 即得。先将全部 \(s_i\) 同时缩小再比较二阶系数，得到更好的方差式
\[
 \operatorname{Var}(\textstyle\sum_i s_i V_i)
              \le {k_*\over4}\sum_i D_{F_i}s_i^2
              \quad (s_i\ \text{任意实数}).                     \tag{9}
\]
这里二阶系数用 (2) 中未放宽的分母。特别地，一步差的常数没有用 \(N\) 或支架间距离。

令 \(Y\) 为从原路径 \(\Omega\) 通过任何通道产生的观测。定义 \(b=\max(1,2K)\)。则
\[
   \sum_i E|E[V_i\mid Y]|^2\le 2b I(\Omega;Y).                   \tag{10}
\]
证明时固定 \(Y=y\) 取 \(s_i=E[V_i\mid Y=y]/b\)，用后验相对原场的熵变分不等式及 (8)，得到
\((1/b-K/b^2)\sum_i|E[V_i\mid Y=y]|^2\le D(\mathcal L(\Omega\mid y)\Vert\mathcal L(\Omega))\)。
系数至少 \(1/(2b)\)。积分即得。若词支架冲突图有 \(\chi\) 个颜色，先对每色使用 (10)，则总费用为 \(2\chi b\)。例如每个位置保留一个固定形状的全部平移，不能无条件按 \(\chi=1\) 计。

对[上份弱标记](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/642680d13d0bc729c83a87b7f053ac72b79fdbed/research/entropy-posteriors-2026-12-12/math_tools/handoffs/2026-12-12/entropy-posteriors/SIGNS.md)，取 \(Y=B\)，有 \(I(\Omega;B)\le Mr/[2(1-r)]\)，于是
\[
                      Q(r)\le {\chi b\, r\over 1-r}.              \tag{11}
\]
实际原作用付的是完整的后验平方，包括所有非线性组合。即使读取所有位置和自身标记，(11) 仍有效。反向核查见 [LOOPS](LOOPS.md)。在固定格距、固定 \(\beta>0\)、固定支架及固定步数下，一致于完整空间体积，已排除前稿中标记可恢复三轴乘积的例子。

## 2. 将初始两端改成对跖

以下仅将[独立熵补篇的 (1)–(13)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)的矩形向前移。仍取 \(4\mid N,\ R=Na,\ A=ma,\ n=N/4-m,\ 1\le m<N/4\)。先固定 \(A\) 和一组 \(M\asymp R^3\) 个实有界平移源 \(U_i\)，单个源绝对值至多 1，中心化，位于时间正侧固定物理带内，离两端有正距离。写
\[
 0\le u\le m,\quad N/2\le v\le N/2+n,\quad
 E_{uv}=(X_{-u},X_v),\quad \Pi_{uv}=E[\,\cdot\,\mid E_{uv}],
 \quad D_{uv}=\|\Pi_{uv}U_i\|^2 .
\]
两端从对跖开始，源弧最大 \(3N/4\)。对任一同一源弧内的 \(L^2\) 试词 \(H_i\)，
\[
 \|\Pi_{uv}(U_i-H_i)\|^2\le
 \|\Pi_{0,N/2}(U_i-H_i)\|^2
 = E[\Theta(U_i-H_i)\,(U_i-H_i)].                               \tag{12}
\]
第一步用原测度的条件独立与收缩，第二步是原对跖反射恒等式。允许 \(H_i\) 读初始两端或该半弧内任意布局。即使它在接触点的普通平方很大，仍由 (12) 计。原源 \(U_i\) 的有界性继续用于熵补篇的归一化。

**末端分母。** 假定同一实源在原格匹配后满足
\(Q_0\ge q_*>0,\ Q_4> e^{-4g} Q_0\)，其中
\(Q_s=E[(\Theta U_i)\tau_s U_i]\)；
\(\Theta\) 是关于 0 的时间反射。取大而固定的物理 \(A\ge4\)，在对齐的格上计算。末端 \(u=m,v=N/2+n\) 时，\(U_i'=\tau_{-A}\Theta U_i\) 支持在补弧内，紧靠 \(-A\) 的外侧。给定末端两片，两源条件独立，且 \(\|U_i'\|\le1\)。所以
\[
 \sqrt{D_{m,N/2+n}}\ \ge\ E[U_i U_i']= Q_A\ge q_* e^{-gA},
 \qquad D_{uv}\ge q:=q_*^2 e^{-2gA}.                             \tag{13}
\]
最后一个谱比用原圆的反射对数凸性。末端不是对跖。这里使用 \(Q_A\) 后再平方，若错取 \(Q_{2A}\) 后再平方，会多损失一倍指数。

为核对原归一费用，令 \(d=u+v\)，仍取
\(L_d=E_{\mu_d}\log(K_d/K_{N-d})\)，\(2k_d=L_d-L_{d+1}\)。
\(K_d\) 是 \(T^d\) 的核，\(\mu_d=K_dK_{N-d}/\operatorname{Tr}T^N\)，此处转移已经除以最大特征值。由 \(L_{N-d}=-L_d\)，
\[
 \sum_{d=N/2}^{3N/4-1}k_d=L_{N/4}/2\le\log Z(t),\qquad 0<t\le R/4 .
\]
和先前完全相同。两方向梯形平均时仍在较长的 \(v\) 方向先求和，所以背景两次各付 \(\log Z(t)/n\)，没有出现 \(1/m\) 乘背景。原熵补篇 (11) 在 (13) 的 \(q\) 下原样成立。

## 3. 只要求反射范数逼近

固定一套 \(H_i=\sum_j c_j V_{ij}\)，每个 \(V_{ij}\) 是 §1 允许的单片时间差，两个时间都在原正半圆内。每个 \(j\) 有自己的高度、时移、支架及颜色，记
\[
  B_H=\left(\sum_j |c_j|\sqrt{\chi_j b_j}\right)^2,\qquad
  e_H^2=M^{-1}\sum_i E[\Theta(U_i-H_i)(U_i-H_i)].
\]
也可在同一 \(j\) 按更紧的矩阵费用替代，只要先独立验证 (10)。试词及系数须在观测前固定。先使用原归一波
\(f_i=\Pi_{uv}U_i/\sqrt{D_{uv}}\)，\(Y_i=f_i+\tau Z_i\)，\(Z_i\) 为独立标准高斯，令
\(\nu=M^{-1}\sum_i E\,\mathrm{Var}(f_i\mid Y_{<i})\)。
由 \(I(\Omega;Y)\le M/(2\tau^2)\)、(10)、(12) 和三角不等式，
\[
           \boxed{ \sqrt{D_{uv}(1-\nu)}\le e_H+\sqrt{B_H}/\tau . } \tag{14}
\]
确切地，\(Y\) 只依赖两端和新噪声，可先将预测对象投到两端。误差项由 (12) 控制，主项把前缀扩大到全部 \(Y\) 后逐组用 (10)。不同 \(j\) 可能有很强的交叉；不能把 \(B_H\) 改成平方和。右端的 \(e_H^2\) 是包含全部旧新交叉的物理反射配对。

设对每个需要的原有界低能证人以及每个固定精度 \(\varepsilon>0\)，存在这种表，使沿同一原提取
\[
       \limsup_R\limsup_a e_H\le\varepsilon,\qquad
       \limsup_a B_H\le R^{\rho+o(1)},\quad 0\le\rho<3 .           \tag{15}
\]
表允许随精度、格距、体积和源变化，幂上端须共同。热熵预算只给下极限时可沿共同实现子列写 (15)。在固定 \(A\) 后，取精度小于 \(\sqrt q\) 的任意小比例，再令 \(\tau^2=R^{\rho+\kappa}\)（\(\kappa>0\) 任意小）。由 (14) 可使所有端点的 \(\nu\) 任意接近一。沿用熵补篇的有限秩试态，取其角度平方 \(R^{-\gamma}\)，若
\[
                Cg+\rho+\kappa<\gamma<3-\delta
\]
则熵系数除以 \(\log R\) 趋于 \(\gamma-\rho-\kappa\)。取足够小的截断比例和足够大的固定 \(A\)，(13) 给出的费用系数任意接近 \(Cg\)。先细化再扩盒，得到
\(\log Z(t_R)\ge c R^{3-\gamma}\log R\)。故在
\[
 t_R\sim C\log R,\qquad
 \liminf_R\liminf_a {\log(1+S_2(t_R))\over\log R}\le\delta<3-\rho
\]
时，相支撑、稠密性与原代理前提成立即有
\[
                          \Delta_\xi\ge (3-\delta-\rho)/C .       \tag{16}
\]
没有对 \(H_i\) 假定单独的连续算子极限。只要 \(e_H\) 可付，允许在短时间表中用不同的空间多项式。若 (15) 只对一部分低窗证人成立，(16) 也只排除那些被覆盖的窗。实际指定群上的 (15) 与相应短圆热熵上端尚未证实。上一节的固定格点结论不作物理尺度替代。
