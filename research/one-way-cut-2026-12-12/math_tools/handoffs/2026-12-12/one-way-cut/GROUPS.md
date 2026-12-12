# 任意矩阵群的正球面报告

用 [ELECTRIC](ELECTRIC.md) 的实坐标嵌入 \(G\subset S^{d-1}\) 及原 Gauss 投影。取 \(d\ge2\)，必要时补零。电面为 \(e^{\beta x\cdot y}\)，单位球及群都用概率测度。以下只取固定给定的表示，不把球面测度与群 Haar 等同。全阶正性见 [Kent 1977](https://doi.org/10.1112/plms/s3-35.2.359)，本页写出主控建议的概率推导与本侧的有限表处理。

## 1　从球上电核到所有正根

令 \(\nu=d/2-1\)，\(a_d(\beta)=\int_{S^{d-1}}e^{\beta x\cdot y}\,dy\)。球核
\(K(x,y)=e^{\beta x\cdot y}/a_d(\beta)\) 在 \(\ell\) 次球谐空间的乘子为
\[
               r_\ell=I_{\nu+\ell}(\beta)/I_\nu(\beta).
\]
可将齐次调和多项式 \(Y_\ell\) 与 \(e^{t\cdot y}\) 在球上相乘积分。先用
\(\int e^{t\cdot y}dy=\Gamma(d/2)\sum_{j\ge0}(|t|^2/4)^j/[j!\Gamma(j+d/2)]\)，再施 \(Y_\ell(\partial_t)\)。含指标收缩的项被无迹性消去，余下
\(\Gamma(d/2)Y_\ell(t)2^{-\ell}\sum_{k\ge0}(|t|^2/4)^k/[k!\Gamma(k+\ell+d/2)]\)。令 \(t=\beta x\) 即得。

取 \(q\ge0\)，
\[
 f_q(x)=I_{\sqrt{\nu^2+q}}(\beta e^x),\qquad
 f_q''=(\nu^2+q+\beta^2e^{2x}) f_q .
\]
一维 Brown 运动生成元用 \(\partial_x^2\)。从 x 出发至首次触及 \(b>x\) 的时刻 \(\tau_b\)，按
\(\exp[-\int_0^{\tau_b}(\nu^2+\beta^2e^{2X_u})du]\) 加权再归一，\(\tau_b\) 的 Laplace 变换为
\[
        \frac{f_q(x) f_0(b)}{f_q(b) f_0(x)} .                     \tag{78}
\]
可先停在 \(-B,b\)，对指数乘 \(f_q\) 用 Itô。触及 \(-B\) 的概率随 B 增大趋零，在该端函数有界。故得到 (78)，也包括 \(\nu=0\)。用 \(x=0\)，先固定 b，把区间均分为偶数份，只取隔一份的 (78) 相乘。取对数后为光滑对数导数的交错积分，极限为原对数的一半。每个有限积都是概率 Laplace 变换，极限在零连续且为一，故平方根仍为概率 Laplace 变换。取固定分数比例的子区间也可得有理正幂，再取连续极限。

由 [固定阶大参数渐近](https://dlmf.nist.gov/10.40#i)，令 \(b\to\infty\) 即得
\(I_{\sqrt{\nu^2+q}}(\beta)/I_\nu(\beta)\) 的任意正幂均为概率 Laplace 变换。在
\(q=\ell(\ell+d-2)\) 上取值，用球面 Laplace 算子的热核作同一概率混合。每个正幂都给逐点非负核。级数按下节的一致估计收敛，热混合与连续核逐点一致。也可先只在热时间大于固定正数的区间积分，依球热核的严格正性及紧性，得到全根的正下端。时间在零没有原子，因乘子随 \(\ell\) 趋零。

## 2　正有限表

设 \(E_\ell(x,z)\) 为实正交归一球谐的加法核，
\(|E_\ell|\le h_\ell=\dim\mathcal H_\ell=O_d((1+\ell)^{d-2})\)。
定义
\[
 F_J=\sum_{\ell\le J}\sqrt{r_\ell}\,E_\ell,\quad
 \delta=2\sum_{\ell>J}h_\ell\sqrt{r_\ell},\quad
 F_J^+=\frac{F_J+\delta}{1+\delta}.
\]
全根非负，故 \(F_J^+>0\) 对 \(\beta>0\) 成立。零耦合直接取常数。\(F_J^+\) 的两个副本对同一个 z 积分给
\[
 K_J^+=(K_J+2\delta+\delta^2)/(1+\delta)^2,\qquad
 K_J=\sum_{\ell\le J} r_\ell E_\ell .
\]
保留常数乘子，其他乘子只降低，故在原矩阵群上仍有 \(0\preceq K_J^+\preceq K\)。理由是球上每阶加法核限制到子集仍为正核。这既不假设群 Haar 与球测度相同，也不需要限制后的不同球次数继续正交。倒过来把球正根直接限制成群的卷积平方根通常不成立。这里的中间变量 z 始终在球上积分。

由 \(K\ge e^{-2\beta}\) 及 \(\|K-K_J\|_\infty\le\delta^2/4\)，可用逐点相对误差
\[
            |K_J^+/K-1|\le \epsilon
            :=e^{2\beta}(2\delta+3\delta^2).                       \tag{79}
\]
用正级数逐项比较，
\(r_\ell\le(\beta/2)^\ell/\ell!\)。令遗漏阶从 \(J+1\ge 2e\beta\) 开始，则
\(\sqrt{r_\ell}\le2^{-\ell}\)。故要让 \(M\epsilon\) 小于任一固定 \(\varepsilon\in(0,1)\)，取
\(J=O_d(1+\beta+\log(M/\varepsilon))\) 足够。常数依赖表示。

在球上对次数 \(2J\) 以内多项式取正求积。其存在性可直接将这些坐标的球平均写成像集凸包内的一点，再用 Carathéodory 降点，见 [Bayer 与 Teichmann](https://arxiv.org/abs/math/0502473)。常数坐标固定，节点数至多
\(\binom{d+2J}{d}-\binom{d+2J-2}{d}=O_d((1+J)^{d-1})\)。此表精确积出 \(K_J^+\)。给定真实原场和每顶点一只独立 H，所有边按节点权乘两个正根再归一，每根边乘改权 \(K_J^+/K\)。如 (30) 得原 Gauss 投影上的正表分解。一般群须保留全部 M 个球标记，不能把任意树节点用群作用送到同一个固定球点。

原 \(2N\) 仅换两处标记，\(4N\) 换四处。用同一表，未归一联合的四迹按逐点比较落在
\([(1-\epsilon)^{4M}u_*,u_*]\)，前提 \(\epsilon<1\)，上端来自 (38) 的正算子单调性。联合总质量在 \([(1-\epsilon)^{2M},1]\)，归一后保留相对误差。这里不出现 N 倍。该粗界未利用 [CHARGE](CHARGE.md) 两端五钉带来的特殊收益。

## 3　适用边界

若需要一个完全精确、易抽的可数标记，任意上述群均可直接用 (29)，无需求积。若需要有界字母，(79) 给出存在性和构造规模的上端。若需要真单片的重生，仍用 [DECODE](DECODE.md) 及其小场假设。三件事分别成立。没有由有限表误差推断原作用的低温压力或指定真空谱隙。
