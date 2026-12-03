# 由已读磁面设阈值，分开对片的协方差和低密度尾

普通 Wilson 热圆的目标为 \(C=\sum_i E H^2(p,q)\)，\(H^2=1-\int\sqrt{pq}\,du\)。给定同一个空间前缀 \(\eta\)，\(p,q\) 分别是用两张远片约束得到的下一条链接的归一 Haar 密度。热纯度满足 \(p_m\ge(1-C)_+^2\)。以下把 \(C\) 上控所需的量写成一个可闭式计算的源协方差和一个可用正积分计算的低密度尾。在两个真实四维外根各取四个六面源作有限混合对照，核矩阵闭式逐项与直接三球积分相符。结果没有估算全体 3457 条弦边的 \(C\)。[普通四维亲和度与前缀外层律](mixed_paired_spatial_affinity.md) · [公开 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L51)

## 截断的系数及更小的四次尾

每个前缀选定 \(L(u)>0\)，对两个远片使用同一个阈值。记 \(r_L(s)=(\sqrt L-\sqrt s)_+\)，下文 \(\int d\Gamma\) 表示对各步的外层概率与 \(du\) 的直和积分。定义
\[
 A=\int\frac{(p-q)^2}{L}\,d\Gamma,\quad
 B=\int(r_L(p)-r_L(q))^2d\Gamma,\quad
 T_2=\int[r_L(p)^2+r_L(q)^2]d\Gamma .
\]
因 \(\sqrt s=\sqrt{\max(s,L)}-r_L(s)\)，第一个函数的 Lipschitz 常数为 \(1/(2\sqrt L)\)，Minkowski 给
\[
       \sqrt{2C}\le\tfrac12\sqrt A+\sqrt B,\qquad B\le T_2.           \tag{1}
\]
\(r_L(s)^2=L+s-2\sqrt{Ls}\) 在 \(s<L\) 凸，导数在 \(s=L\) 从左、右都为 0，故在全域凸。因此每个真实条件密度可以换为逐点无偏的有限正库再取该平方尾的期望，得到 \(T_2\) 的上端。若两条尾相等，\(B\) 会精确消掉，\(T_2\) 仍可能很大。

还有一个始终不弱于 (1) 的估计。令 \(g(s)=[s-r_L(s)^2]/(2\sqrt L)\)。在 \(0<s\le L\) 有 \(g'(s)=1/(2\sqrt s)\)，在 \(s\ge L\) 有 \(g'(s)=1/(2\sqrt L)\ge1/(2\sqrt s)\)。故
\[
 |\sqrt p-\sqrt q|
 \le\frac{|p-q|+|r_L(p)^2-r_L(q)^2|}{2\sqrt L}.
\]
当 \(p,q\le L\) 时取等。进而
\[
 \boxed{\quad\sqrt{2C}\le \tfrac12(\sqrt A+\sqrt{B_2})
                       \le \tfrac12(\sqrt A+\sqrt{T_4}),\quad}
 \qquad
 B_2=\int\frac{(r_L(p)^2-r_L(q)^2)^2}{L}\,d\Gamma,\quad
 T_4=\int\frac{r_L(p)^4+r_L(q)^4}{L}\,d\Gamma .                     \tag{2}
\]
这里 \(B_2\le4B,\ B_2\le T_4\le T_2\)。\(r_L^4/L\) 是非负凸函数 \(r_L^2\) 的递增凸复合，故有限正库继续给 \(T_4\) 上端。与 (1) 使用两侧正尾的形式相比，(2) 中的尾项至多为原来的一半。当 \(p=L>q\) 时，线性项遗漏的幅度恰等于 \(r_L(q)^2/(2\sqrt L)\)，这也检验了新系数。

## \(A\) 的精确协方差迹

把群元 \(u\) 写成单位 \(S^3\) 四元数。对其余四维场条件化时，单链接的完整密度是 \(R_h(u)=\exp(h\cdot u)/z(|h|)\)，\(z(s)=2I_1(s)/s,\ z(0)=1\)，其中 \(h\) 是含 \(\beta\) 的六面源。取 \(L=\lambda R_b,\ \lambda>0\)，已读前缀决定 \(b,\lambda\)。若 \(\Lambda_x\) 是只给 \(x,\eta\) 且目标边自由时的真源分布，则 \(p=\int R_h\,d\Lambda_x(h)\)。参考密度和源采用同一组局域规范框架。所有已读项组成的 \(b\) 与 \(h\) 同变，因此公式中的范数和内积均规不变。[单边条件核的来源](mixed_paired_spatial_pin_entropy.md) · [球面指数分布的归一](https://www.jmlr.org/beta/papers/v6/banerjee05a.html)

定义 \(L^2(du)\) 中的向量 \(\phi(h)=R_h/\sqrt L\)，\(f_x=E[\phi(h)\mid x,\eta]\)。其全部内积为
\[
 K_{b,\lambda}(h,h')=\int {R_h R_{h'}\over\lambda R_b}\,du
    ={z(|b|)\over\lambda}\,
       {z(|h+h'-b|)\over z(|h|)z(|h'|)} .                           \tag{3}
\]
这来自将三份指数合并后一次 Haar 积分。对任意有符号 \(\sigma=\Lambda_x-\Lambda_{x'}\)，单个外锚项即 \(\|f_x-f_{x'}\|^2=\iint K_{b,\lambda}\,d\sigma\,d\sigma\)。也可以将 \(K\) 换为 \(K-1/\lambda\)，它是已减去 \(R_b/\sqrt L\) 后的内积，仍为半正定。两套给定外部后独立的库让两份源均值差作交叉内积，可无偏估此平方。直接平方同一有限库的均值差会多计抽样方差。[独立条件克隆的量词及误差](mixed_paired_spatial_clone_bound.md) · [分布乘积核的一手文献](https://jmlr.csail.mit.edu/papers/volume5/jebara04a/jebara04a.pdf)

对普通前缀外律，给定 \(\eta\) 时 \(x\sim\alpha_\eta=J(dX\mid\eta)\)，\(x'\sim\rho=J_X\) 彼此独立。因此
\[
 A_\eta=\operatorname{Tr}\operatorname{Cov}_{\alpha_\eta}(f_X)
       +\operatorname{Tr}\operatorname{Cov}_\rho(f_X)
       +\|E_{\alpha_\eta}f_X-E_\rho f_X\|^2.                        \tag{4}
\]
若给两枚外部同条件独立的**内库**源差同乘一枚独立公平符号，得到两个条件于 \(\eta\) 均值为零的随机向量，则 (4) 恰是这两个向量的交叉协方差迹。也可沿任一完备正交基逐项用 Parseval。有限格的有界正密度使该迹存在。若保留亲和链式公式本来的几何前缀权，给定 \(\eta\) 后，两个远片均独立服从 \(\alpha_\eta^{1/2}(dx)=\sqrt{p_x(\eta)}\rho(dx)/z_\eta\)，这里的上标记平方根重权，\(z_\eta=\int\sqrt{p_x(\eta)}\,\rho(dx)\)。那时的贡献为 \(2z_\eta^2\operatorname{Tr}\operatorname{Cov}_{\alpha_\eta^{1/2}}(f_X)\,d\eta\)。一般的普通前缀读法要保留 (4) 的均值差。附表另外用两个有限混合及人工选择的远片权重验证了 (4)。[弱耦合远片协方差的可解对照](mixed_paired_spatial_boundary_covariance.md)

## 完整正尾的一维积分

若目标边周围已有 \(j\) 个磁面，其另三边都属于前缀，令 \(b\) 等于这些有向三边路径乘 \(\beta\) 的和。任意真源均有 \(h=b+d,\ |d|\le r=(6-j)\beta\)。对这些源一致成立
\[
  \frac{R_h(u)}{R_b(u)}
    =e^{d\cdot u}\frac{z(|b|)}{z(|b+d|)}
    \ge e^{-r}\frac{z(|b|)}{z(|b|+r)}=:\lambda_0.
\]
相对于全半径球 \(|d|\le r\)，界由 \(d\) 沿 \(b\)、\(u\) 反向取到，\(b=0\) 时任一轴均可。在 \(\lambda\le\lambda_0\) 时两侧低尾精确为零。它是最坏源的保证，实测例子的 \(\lambda_0\) 很小。

对大些的 \(\lambda\)，在正库上仍可用闭式 (3) 计算 \(A\)，并由一维正积分控制 (2) 的 \(T_4\)。对单源设 \(v=h-b,\ c=\log[\lambda z(|h|)/z(|b|)]\)，沿 \(v\) 把 \(b\) 分成标量 \(b_\parallel\) 和垂直分量。记 \(\mathrm{sinhc}(s)=\sinh(s)/s\)。对 \(j=2,4\) 有
\[
\begin{split}
 J_j(h)&=\int \lambda R_b(u)
             [1-\sqrt{R_h(u)/(\lambda R_b(u))}]_+^j\,du\\
 &=\frac{2\lambda}{\pi z(|b|)}
   \int_{-1}^{\min(1,c/|v|)}
   \sqrt{1-y^2}\,e^{b_\parallel y}
   \mathrm{sinhc}(|b_\perp|\sqrt{1-y^2})\,
   [1-e^{(|v|y-c)/2}]^jdy .                                       \tag{5}
\end{split}
\]
上限不大于 \(-1\) 时取零。若 \(v=0\)，值是 \(\lambda(1-\lambda^{-1/2})_+^j\)。因为 \(y=\hat v\cdot u\) 在 Haar 下的密度为 \((2/\pi)\sqrt{1-y^2}\)，其余方向条件均匀于 \(S^2\)，积分正是 (5)。对真实两侧的源取 \(E[J_4(h)]\) 再相加，由凸性即上控 \(T_4\)。这可以只从源向量和磁参考算出。也可先混合每库多行再取正尾，得到较紧的正上端，此时一般需要三球积分。

对任意 \(a>0\) 还可直接用 Bessel 函数上控 (5)。由 \(t^a(1-\sqrt t)_+^4\le K_a=(a/(a+2))^{2a}(2/(a+2))^4\) 得
\[
 J_4(h)\le \lambda^{1+a}K_a
     \frac{z(|h|)^a z(|(1+a)b-a h|)}{z(|b|)^{1+a}}.                \tag{6}
\]
式 (6) 即在 \(R_b\) 下积分 \((R_h/R_b)^{-a}\)。单源正尾上界没有扣除两边共同的尾，即使真实 \(p=q\) 也可能留有代价。

## 两个真实四维源表上的有限混合

取原普通 \(12^3\times6,\ \beta=2.299188\) 的外根 0、1，固定 \(Y\) 的第 0 份。两个远片分别从第 0 流取第 \(0,256,512,768\) 条记录，各自等权形成四源密度。只把它们视作两个给定的有限混合。按原树及弦边序号重建哪些磁面在前缀内完成，从原双精度锚片读三边路径。根 0 的弦序号为 3131，已知 1 面，\(|b|=2.299188\)。根 1 的序号为 2934，已知 2 面，\(|b|=3.228513\)。相应的最坏源无尾阈值 \(\lambda_0\) 为 \(1.25\times10^{-9},6.94\times10^{-8}\)。没有另起热浴。[原源表的冻结设计](mixed_paired_spatial_affinity_data/design.md) · [原四维采样器](mixed_paired_spatial_force_probe.cpp)

| 外根及参考 | \(\lambda\) | 直接 \(H^2\) | 精确 \(A\) | 差尾 \(B\) | (1) 用 \(T_2\) 的上端 | (2) 用 \(T_4\) 的上端 |
|---|---:|---:|---:|---:|---:|---:|
| 0，Haar | 1 | 0.0857844 | 2.6039443 | 0.038930 | 1.72036 | 0.82603 |
| 0，已知磁面 | 1 | 0.0857844 | 1.2076107 | 0.056510 | 0.80707 | 0.35232 |
| 0，已知磁面 | 4 | 0.0857844 | 0.3019027 | 0.142478 | 2.33302 | 0.54527 |
| 1，Haar | 1 | 0.0597183 | 1.9018061 | 0.026349 | 1.51030 | 0.67985 |
| 1，已知磁面 | 1 | 0.0597183 | 0.7450736 | 0.042145 | 0.53191 | 0.21019 |
| 1，已知磁面 | 4 | 0.0597183 | 0.1862684 | 0.108060 | 1.98175 | 0.39381 |

上端保留原计算尺度，\(H^2\) 本身至多为 1。以已知磁参考、\(\lambda=1\) 为例，对单源先取 (5) 再平均所得两侧 \(J_4\) 和分别为 \(0.7186054,0.4947969\)，给 \(H^2\) 上端 \(0.47367,0.30678\)。先形成混合再求正尾得到表中更紧的 \(0.35232,0.21019\)。取 \(\lambda=4\) 是专为检验删尾方向补上的压力测试，若只留 \(A/8\)，结果为 \(0.037738,0.023284\)，均小于各自直接积分的 \(H^2\)。

对所有两种参考和 \(\lambda=1/4,1,4\) 的组合，\(8\times8\) Gram 矩阵 (3) 的最大逐项相对偏差为 \(1.18\times10^{-14}\)。Hopf 坐标网格分别为 \(20\times40^2,36\times72^2,64\times128^2\)。后两网间，\(H^2,B,T_4\) 的最大变化分别为 \(8.0\times10^{-15},1.32\times10^{-5},2.01\times10^{-8}\)。单源四次尾 (5) 与最细三维网的最大差为 \(7.8\times10^{-10}\)。程序还以 \(\|\nabla\log(R_h/R_b)\|\le|h-b|\) 在球帽上延伸点值的不等式，逐例找到 \(B>0\) 的开集。数据表属于这批固定混合的求积核验，不能充当真实全条件密度的区间或连续格距结论。[全部组合、数据哈希与网格变化](mixed_paired_spatial_clipped_covariance.json)

## 在紧群上删尾能低估任意倍

固定 \(L=1,\ v\in S^3\)。令 \(\varepsilon=1/H\)，
\[
 p_H=(1-\varepsilon)R_{Hv}+\varepsilon R_v,\qquad
 q_H=(1-\varepsilon)R_{Hv}+\varepsilon R_{-v}.
\]
两者是严格正的、每侧仅两个源的 \(SU(2)\) 密度，源半径容许为 \(6\beta=H\)。共同尖峰在 \(p_H-q_H\) 中完全消去，因此
\[
 A=\frac{2\varepsilon^2[z(2)-1]}{z(1)^2},\qquad
 \frac{H^2(p_H,q_H)}{\varepsilon}\longrightarrow 1-\frac1{z(1)}>0 .
\]
除 \(u=v\) 外 \(R_{Hv}(u)/\varepsilon\to0\)，由 \(z(H)\asymp e^H H^{-3/2}\) 得到。对两个不同密度加同一非负数会缩小平方根之差，故除以 \(\varepsilon\) 后的被积式被 \((\sqrt{R_v}-\sqrt{R_{-v}})^2/2\) 支配。其积分为 \(1-1/z(1)\)。在 \(H=16,64,256,1024\) 上，\(H^2/(A/8)\) 的直接一维积分分别为 \(10.15,55.38,247.73,1015.90\)。这个例子说明容许源的紧群结构与正性不能单独排除低密度尾。其源混合没有被断言为完整四维普通圆的真实条件律。

从项目根目录执行 `python3 -B -m scalar.mixed_paired_spatial_clipped_covariance` 可重算两个原根、协方差分解和两个低密度反例。[复算程序](mixed_paired_spatial_clipped_covariance.py)
