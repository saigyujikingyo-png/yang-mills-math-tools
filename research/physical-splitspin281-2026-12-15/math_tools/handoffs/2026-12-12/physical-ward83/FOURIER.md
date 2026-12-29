# 一整个低频子空间与条件小球上界

[NOISE](NOISE.md) 的逐频估计可以在固定同一组外部链接后，同时用在所有低频线性组合上。固定实的 21 个无单位方向基 \(v_\alpha\)。在格上写
\[
 X_{o,\alpha}=a^4 O(v_\alpha,o,U),\qquad
 E_\delta=\{\text{每一标签的 Fourier 支撑在 }|ap|\le\delta\}.
\]
用格点计数范数和酉离散 Fourier 变换。存在固定 \(\delta>0\)，任意 \(\epsilon>0\) 下，充分细的全部原周期上有
\[
 c_\epsilon a^\epsilon I
 \preceq\operatorname{Cov}(P_{E_\delta}X\mid\mathscr B)|_{E_\delta}
 \preceq C_\epsilon a^{-\epsilon} I .                                   \tag{F1}
\]
这是维数与 \((P/a)^4\) 同阶的实子空间。若使用 [NOISE](NOISE.md) 的物理系数 \(P^{-2}Z(v_\alpha,p)\)，恰好将酉 Fourier 系数乘 \(a^{-2}\)，故 (F1) 两端同乘 \(a^{-4}\)。给定外部后的场无需平稳，(F1) 也控制不同频率间的交叉项。

更一般地，令 \(Q\) 为任意秩 \(D\) 的实正交投影，值域包含于 \(E_\delta\)。可依赖外部配置来选择 \(Q\)。对任意给定外部后的目标向量 \(b\)，有
\[
 \mathbb P\{\|QX-b\|_2^2\le c_\epsilon D a^\epsilon\mid\mathscr B\}
             \ \le\ 2\exp(-c_\epsilon D a^\epsilon).                    \tag{F2}
\]
可在两处用同一较小常数。即使逐个 Fourier 区间的截断依赖外场，只要子空间秩至少按某个正幂增长，平均平方残差就不能低于任意正幂的格距尺度。固定秩时使用 (N2) 需要其关于固定测试的条件。

## 条件矩阵估计

令 \(v_o\) 属于 \(E_\delta\)，表示对全部 \(X_{o,\alpha}\) 的一组实线性系数，\(w_o=L_{N,p_{\rm vol}}v_o\)。这一变换在每个锚点相同，故不扩大频带。每个独立立方 \(i\) 有中心 \(o_i\)，记 \(w_i^*=w_{o_i}\)。在 [NOISE](NOISE.md) 的布置中，可以把每个格点分给一个固定距离以内的中心。每个中心管辖至多 \(C_L\) 个锚点，包括周期余带，且 \(I_i\) 也在固定半径内。令
\[
 e_i=\max_{\operatorname{dist}(o,o_i)\le C_L}\|w_o-w_i^*\|_2 .
\]
通过逐格路径望远镜及有限重叠，
\[
 \sum_i e_i^2\le C_L'\sum_{o,j}\|w_{o+e_j}-w_o\|_2^2
       \le C_L'\delta^2\sum_o\|w_o\|_2^2.                               \tag{F3}
\]
最后一步是 \( |e^{iap_j}-1|\le a|p_j|\) 和 Parseval。这里 \(e_j\) 在下标平移处表示坐标单位向量。先由管辖区域的三角不等式得到
\(\sum_o\|w_o\|_2^2\le C_L''\sum_i(\|w_i^*\|_2^2+e_i^2)\)。
再把 \(e_i>\eta'\|w_i^*\|_2\) 的中心舍去，其平方权至多 \((\eta')^{-2}\sum e_i^2\)，\(\eta'\) 取为 (N3) 在欧氏范数下的容差。选足够小的固定 \(\delta\)，余下的平方权至少为 \(c_L\sum_o\|w_o\|_2^2\)。逐立方应用 (N3)，由独立性相加，再用 (L2)，得 (F1) 下界。上界甚至不要求低频，因为每一独立立方只含固定多个锚点，每个中心化分量大小至多 \(C_\zeta a^{-\zeta}\)，\(\zeta>0\) 可任取。

## 维数进入指数的证明

下文均条件于外部。取独立副本 \(X'\)。按锚点所碰的释放块分组，写
\[
       X-X'=\sum_i U_i .
\]
\(U_i\) 彼此独立、分布对称、在锚点空间的支撑互不相交。由固定支架和 (L2)，\(\|U_i\|^2\le H=C_\zeta a^{-\zeta}\)，任意 \(\zeta>0\) 均可。令
\[
 z_i=QU_i,\quad S=\sum_i\|z_i\|^2,\qquad
 \mu=\mathbb E S=2\operatorname{Tr}\operatorname{Cov}(QX)\ge c_\zeta D a^\zeta.
\]
各个 \(\|z_i\|^2\in[0,H]\) 仍独立。用 \(e^{-x}\le1-(1-e^{-1})x\) 在 \([0,1]\) 的上界，对 \(e^{-S/H}\) 作 Markov 估计即有
\(\mathbb P(S<\mu/2)\le e^{-c\mu/H}\)。

固定一组 \(U_i\)，另取独立公平符号 \(\varepsilon_i\)。矩阵
\(G_{ij}=\langle z_i,z_j\rangle\)
满足 \(\|G\|_{\rm op}\le H\)，因为投影收缩且原列支撑互不相交。因此 \(\operatorname{Tr}G^2\le HS\)。下面直接给出所用的二次型估计
\[
 \mathbb P_\varepsilon\left(\Big\|\sum_i\varepsilon_i z_i\Big\|^2\le S/2\right)
                   \le e^{-c S/H}.                                     \tag{F4}
\]
取独立随机二分 \(J,J^c\)，每个指标以概率 \(1/2\) 进入 \(J\)，记 \(A=G_{J,J^c}\)。非对角二次型 \(\varepsilon^{\mathsf T}G\varepsilon-S\) 等于 \(4\mathbb E_J\varepsilon_J^{\mathsf T}A\varepsilon_{J^c}\)。对其乘 \(-t\) 的指数用 Jensen，固定二分，再先平均 \(J\) 的符号，以 \(\cosh u\le e^{u^2/2}\) 得上界
\[
 \mathbb E_\varepsilon e^{8t^2\|A\varepsilon_{J^c}\|^2}
 \le \mathbb E_g e^{8t^2\|A^{\mathsf T}g\|^2}
 =\det(I-16t^2 AA^{\mathsf T})^{-1/2}.
\]
中间一步用标准实高斯 \(g\) 把左端指数表示为 \(e^{4t g^{\mathsf T}A\varepsilon_{J^c}}\) 的高斯期望，再对剩余符号用同一 \(\cosh\) 界。取 \(t=1/(64H)\)，右端对数至多 \(16t^2\|A\|_{\rm HS}^2\le16t^2 HS\)。乘 \(e^{-tS/2}\) 得 (F4)。

由对称独立，另乘这些符号不改变联合律。合并两步可得
\[
 \mathbb P\{\|Q(X-X')\|^2\le\mu/4\}\le 2e^{-c\mu/H}.
\]
若两份 \(QX\) 都在以 \(b\) 为中心、平方半径 \(\mu/16\) 的球内，则上式事件发生。故其单份概率至多 \(\sqrt2\,e^{-c\mu/(2H)}\)。取 \(2\zeta\le\epsilon\) 即得 (F2)。
