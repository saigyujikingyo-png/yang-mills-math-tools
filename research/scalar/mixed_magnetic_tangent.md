# 保持每张空间片磁作用的扰动仍能读出最低可见激发

整带分部积分允许在每张空间片上自选空间链接的扰动方向。这一自由度足以使该片的磁作用变分逐构型等于零，同时仍在真正有限 \(SU(2)\) Wilson 格上保留两轴平移差所选的最低能量。下文假设这两个平移差的乘积 \(A_-\) 在规范不变 Hilbert 空间上非零。将这种方向传入原连续轨迹还需要估计其散度和沿时间的变化。[整带分部积分与两臂作用力](mixed_band_current.md) · [Wilson 作用的原代码](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)

## 单片上只去掉磁作用的梯度方向

在一张空间片上写 \(M=\sum_{p\ {\rm spatial}}P_p,\ m=\nabla M,\ R=|m|^2\)。梯度及内积都使用积单位三球 \(SU(2)^{3V_s}\) 的自然度量。固定 \(\varepsilon>0\)，定义对称算子
\[
 P_\varepsilon=\frac{RI-m\otimes m}{\varepsilon+R}.
 \tag{1}
\]
其范数不超过一，\(P_\varepsilon m=0\)。在 \(m\ne0\) 处，它在磁等值面的切空间上乘 \(R/(\varepsilon+R)\)，在 \(m=0\) 处定义为零。在中心 \(C\) 选光滑实标量 \(q(C,z)\)，取 \(v=P_{\varepsilon,C}\nabla_C q\)。在其他片 \(j\)，先将原中心梯度沿时间链接平移，再用该片的 \(P_{\varepsilon,j}\) 和实系数 \(w_j\)。因此 \(U_jM_j=0\) 对每个构型成立。在原有限格正桥上
\[
 F_U=-\operatorname{div}U-\beta_t\,U\sum_{p\ {\rm electric}}P_p .
 \tag{2}
\]
磁耦合仍在路径的概率权中。这一步消去了 \(F_U\) 中显式的一阶磁作用。算子 (1) 及相应的时间平行移动都服从局部规范协变性。

## 为何消去这一个方向仍保留签名信号

设 \(\tau\) 是所选的一个非恒等轴向平移。存在一张被全部空间平移固定且 \(dM\ne0\) 的片。例如令三方向的链接在每个点各等于 \(e^{\theta i},e^{\phi j},1\)。第一、二方向的基本面半迹为 \(1-2\sin^2\theta\sin^2\phi\)，另外两种面为一。故在 \(\theta=\pi/4,\phi=\pi/3\) 时，\(\partial_\theta M=-3V_s/2\)。附近存在一张以 \(M\) 为一坐标的次浸没坐标图，且每张局部等值面连通。对该点足够小的开邻域，每个 \(C\) 和 \(\tau C\) 同在此图。

若一个实解析 \(h(C)\) 在所有点满足 \(P_\varepsilon\nabla h=0\)，则在上述图中每条等值面上 \(h\) 恒定，于是 \(h(C)=h(\tau C)\) 在开集内成立。在连通空间片上解析延拓给全域平移不变。这里无需假设整张磁等值面只有一个连通分支。

回到中心有符号后验 \(g_b=C_b/S_b\)，其中 \(C_b=T^bA_-,\ S_b=T^bA_+>0\)。圆长 \(2b\)，先固定空间图和 \(\beta>0\)，\(b\ge1\)。有限 Wilson 核及这些后验对片变量实解析，因有限个指数作用的复邻域有一致界，积分可逐变量延拓。若 \(\mathbb E\langle\nabla g_b,P_\varepsilon\nabla g_b\rangle=0\)，正性和连续性使几乎每个 \(z\) 都满足前述解析引理。沿 \(\tau\) 的整个有限轨道求和，\(\sum_j C_b(\tau^j C,z)=0\)，因为 \(A_-\) 中含有 \(I-\tau\)。但 \(\sum_j S_b(\tau^j C,z)>0\)，而 \(g_b\) 在轨道上恒定。因此 \(C_b=0\)，与 \(T\) 在规范不变空间单射且 \(A_-\ne0\) 矛盾。取 \(q=g_b\) 即得正信号。由于群积上的光滑函数可用 Peter–Weyl 有限和在 \(C^1\) 中逼近，再独立平均两端规范群，某个有限的规范不变标量也能给出严格正的 \(A_q=\mathbb E\langle\nabla g_b,P_\varepsilon\nabla q\rangle\)。[有限格单射与平移扇区](mixed_gaussian_midpoint.md)

## 一项固定的磁等值面扰动可看见固定体积谱边

归一 \(T\Omega=\Omega,\ \|\Omega\|=1\)。令 \(\rho\) 为 \(A_-\) 可见的最大本征值，\(H=\Pi_\rho A_-\)。固定 \(k\ge1\) 和 \(w\) 的有限带，在 \(2b\) 步圆上令 \(b\to\infty\)。用一次正时间核在两端平滑谱余项，一致核收敛也适用于一阶中心导数。正真空有正最小值，由此
\[
 \rho^{-b}g_b(C,z)\ \longrightarrow\
 h_*(C,z)=H(C,z)/[\Omega(C)\Omega(z)]\quad\text{于 }C^1.
\]
\(\Omega,H\) 通过正时间核的解析延拓均为实解析。\(H\) 在各轴的全平移平均为零，而 \(\Omega\) 平移不变。将上一节的正则构型用于 \(h_*\)，即得
\[
 \int \Omega(C)^2\Omega(z)^2
       \langle\nabla h_*,P_\varepsilon\nabla h_*\rangle\,dC\,dz>0 .
\]
故存在**一个固定的**有限规范不变 \(q\)，使 \(A_{q,b}/\rho^b\to a_q\ne0\)。固定带在有限空间上的边际趋于基态平稳时间路径与独立的 \(\Omega(z)^2dz\)。这一点由带外两条越来越长的正臂核一致趋于真空投影得到。\(q\) 光滑且 \(\varepsilon>0\)，固定带上的 \(F_U\) 有界，故 \(\mathbb E_{2b}F_U^2\to D_q<\infty\)。对 \(\rho^{-b}g_b\) 作同一分部积分并用 Cauchy–Schwarz，非零 \(a_q\) 还给 \(D_q>0\)。于是
\[
 {\cal B}_b=\frac{A_{q,b}^2}{\mathbb E_{2b} F_U^2},\qquad
 \lim_{b\to\infty}-\frac{1}{2a}\log\frac{{\cal B}_{b+1}}{{\cal B}_b}
       =-\frac{\log\rho}{a}.
 \tag{3}
\]
这是相对于有限空间真空的、两轴平移差所见的最低激发能。在一个给定的有限格上增加 \(q\) 的字典就可搜寻这样的方向。证明没有给出一种在所有体积上达到相同重叠的固定字典。

## 需要实际控制的代价

令 \(c=\varepsilon+R,\ H_M=\nabla^2 M\)。式 (1) 的散度为
\[
 \operatorname{div}P_\varepsilon=
    (2\varepsilon/c^2-1/c) H_M m-(\Delta M)m/c+
                  2\langle m,H_M m\rangle m/c^2 .
 \tag{4}
\]
当三个空间方向均至少两格时，每张磁基本面含四条不同链接，所以 \(\Delta M=-12M\)。对任一冻结的单位切向量，所有面变分的绝对值求和给 \(\|H_M\|_{\rm op}\le16\)。该常数独立于空间体积。中心有
\[
 \operatorname{div}(P_\varepsilon\nabla q)
  =\langle\operatorname{div}P_\varepsilon,\nabla q\rangle+
    [R\Delta q-\nabla^2 q(m,m)]/c .
\]
其他片上的未投影平行移动向量，固定中心和时间链接后，是各空间链接上的 Killing 场，所以与对称 \(P_\varepsilon\) 相缩并的协变导数为零，只留下 (4) 的内积。

固定中心 \(C\)，还可以量化有多少参考片提供方向独立的信息。令 \(a_z=\nabla_C h_*(C,z)\)，\(\Gamma_C=\int a_z\otimes a_z\,\Omega(z)^2\,dz\)，\(S=\operatorname{tr}\Gamma_C>0\)。由最大本征值的变分原理和 \(\operatorname{tr}\Gamma_C^2\ge\lambda_{\max}^2\)，有
\[
 \operatorname{tr}(P_\varepsilon\Gamma_C)
 \ \ge\ \frac{R}{\varepsilon+R}(S-\lambda_{\max})
 \ \ge\ \frac{R}{\varepsilon+R}\frac{S^2-\operatorname{tr}\Gamma_C^2}{2S}.
\]
末项的分子是独立参考片 \(z,z'\) 对应的 \(\mathbb E[|a_z|^2|a_{z'}|^2-\langle a_z,a_{z'}\rangle^2]\)。在更多体积上控制这个量，相当于检验最低可见模的梯度能否在多个独立方向保持足够的权重。一个预定的方环方向在真实 \(6^4\) 上切掉磁梯度，只使作用力分母降低约 \(0.16\%\)，约 15 个配对标准误。分子与分母合成的收益在本批分辨率内仍待确定。[同场比较及完整散度的数值核验](mixed_magnetic_current.md)

有两项可能随细化或体积增长。其一是 \(12M\,\langle m,\nabla q\rangle/c\)。其二是两个不同时间片上的投影方向之差。冻结其他变量后，对单片 \(m\) 本身分部积分给
\[
 \mathbb E[12M-\beta_s R-\beta_t\langle m,J_{\rm el}\rangle
            \mid\text{其余链接}]=0 ,
\]
其中“其余”固定该片的外部，\(J_{\rm el}\) 为未乘系数的电面作用梯度。因此将一阶磁力从 (2) 消去，并不提供对带内方差的自动上界。一个具体的物理尺度问题是，若 \(q\) 的空间支撑和分辨率按固定物理尺度选取，式 (4) 及时间搬运误差是否仍容许 \(A_q^2/(u\,\mathbb E F_U^2)\) 在所需的一串物理圆上有正均值。[迭代与原相空间的极限次序](mixed_center_iteration.md) · [正 Wilson 转移](https://bib-pubdb1.desy.de/record/396349)
