# 同一正转移下的净损失、四个接法与独立标签估计

2026-12-03，资料线。目标是[普通短圆的扩盒判据](../axis-orbit/PROOF.md)所需 \(r-\alpha q\le c\)。本稿给一条只用普通双圆、一次随机平移和四个正接法的充分条件。它不要求单独拟合平移下端，也不需要先确定切片边缘配分。能直接从旧 72 份源档重读的是单弦首阶诊断，四接法的条件抽样尚无对应档案。

## 1. 四接法的正净量

沿用原记号，\(\psi=T^{m/2}/\sqrt{Z(m)}\) 是实对称正核，\(J=\psi^2\) 是普通两片联合密度。热权 \(w_i=\lambda_i^m/Z(m)\)，\(w_0=1-r\)，\(p_m=\sum_i w_i^2\)。\(G\) 为三轴同一偶数步长生成的平移群，\(\Pi\) 是其平均，\(q=\sum_{i\notin\mathrm{ran}\Pi}w_i\)，在共同本征基内计数。取 \(0\le\alpha\le1/2,\ \kappa=1-\alpha\)。

取两个独立普通圆，端片为 \(z=(x,x',y,y')\)。另取 \(g=(g_1,g_2)\) 在 \(G^2\) 上均匀。定义
\[
 A=\psi(x,y)\psi(x',y'),\qquad B=\psi(x,y')\psi(x',y),\qquad
 F=A-B,\quad s=(A^2+B^2)/2.
\]
下标 \(g\) 表示同时把 \(y,y'\) 换成 \(g_1y,g_2y'\)。原外律密度是 \(A^2\)。设
\[
 \boxed{W_\alpha(z,g)=
 \frac{\kappa(F^2+F_g^2)+2\alpha FF_g}{4(s+s_g)}}.                  \tag{1}
\]
矩阵 \(M=\left(\begin{smallmatrix}\kappa&\alpha\\\alpha&\kappa\end{smallmatrix}\right)\) 满足 \(0\le M\le I\)，且 \(F^2\le A^2+B^2\)，故 \(0\le W_\alpha\le1/2\)。四个振幅可同乘任意公共正常数。无需遍历所有平移对。

交换 \(y,y'\) 并交换 \(g_1,g_2\) 保持 (1)，故可把外律 \(A^2\) 换为 \(s\)。再作 \((z,g)\mapsto(gz,g^{-1})\)，可换为 \((s+s_g)/2\)。令 \(P=\Pi_y\Pi_{y'}\)，有
\[
 N_\alpha=E W_\alpha
 =\tfrac14[\kappa\|F\|_2^2+\alpha\|PF\|_2^2]
 =\tfrac12\left[\kappa(1-p_m)+\alpha\left((1-q)^2-
                       \sum_{i\in\mathrm{ran}\Pi}w_i^2\right)\right].  \tag{2}
\]
第一范数用 \(\int AB=\operatorname{Tr}\psi^4\)。第二范数同算，把每根 \(\psi\) 换成 \(\psi\Pi\)，其平方范数是 \(1-q\)。于是 \(\operatorname{Var}W_\alpha\le N_\alpha/2\)，常数与格距、面积和最小接法权无关。

令 \(u=r-q,\ d=r-\alpha q=u+\kappa q\)。设 \(s_0\) 为平移平凡块除真空外的热权平方和，\(s_1\) 为其余块的平方和。则
\[
 0\le d-N_\alpha=\tfrac12(r^2+s_0+\kappa s_1-\alpha q^2)
 \le u^2+uq+\tfrac{\kappa}{2}(1+1/b)q^2.
\]
这里 \(s_0\le u^2,\ s_1\le q^2/b\)。完整立方对称、偶步平移给 \(b=6\)，因为被检出的动量至少有一个坐标既非 0 也非 \(L/2\)，按独立反号与坐标置换，其完整轨道至少六重。仅以商群角点计数会丢掉这一点。当 \(\alpha\le5/12\)，上式至多 \(d^2\)。又因 \(p_m\le w_0\)，\(N_\alpha\ge\kappa r/2\)。从而
\[
 \boxed{\ N_\alpha\le c(1-c)<\kappa/4,\quad 0<c<1/2
    \ \Longrightarrow\ d\le c.\ }                                \tag{3}
\]
后一个严格不等式先保证 \(d<1/2\)，再用 \(d(1-d)\le N_\alpha\)。无六重条件时仍有 \(d-N_\alpha\le d^2/\kappa\)，门槛需重新计算。

| 原扩盒输入 | \(\alpha\) | \(c\) | 充分上端 \(c(1-c)\) |
|---|---:|---:|---:|
| \(L=12\) | 0.329 | 0.03158 | 0.0305827036 |
| 四整除的 \(L\ge10^6\) | 0.17 | 0.032217 | 0.031179064911 |

## 2. 不计算振幅的独立四标签估计

令 \(\pi=(A^2,B^2,A_g^2,B_g^2)/[2(s+s_g)]\)。给定外端点和 \(g\)，每项由两对普通半臂的正条件积分实现。标签按接法计重，即使两个接法因稳定子相同也保留两个标签。令 \(\delta=(\sqrt{\pi_1}-\sqrt{\pi_2},\sqrt{\pi_3}-\sqrt{\pi_4})\)，则 \(W_\alpha=\delta^\top M\delta/2\)。

以下要求能从这个**固定条件律独立抽标签**。先抽 \(I\sim\pi\)，再独立抽直到同一标签首次重现，记额外抽数 \(L\in\{1,2,\ldots\}\)。设
\[
 c_j=4^{-j}\binom{2j}{j},\quad a_L=\sum_{j=0}^{L-1}c_j=2Lc_L,\qquad V=a_L e_I.
\]
因 \(L\mid I=i\) 为参数 \(\pi_i\) 的几何律，
\[
 E V_i=\pi_i\sum_{j\ge0}c_j(1-\pi_i)^j=\sqrt{\pi_i},\qquad
 E V_i^2\le \frac4{\pi_{\rm circ}}\pi_i E[L\mid I=i]
 =\frac4{\pi_{\rm circ}} .
\]
这里 \(\pi_{\rm circ}\) 是圆周率，所用 Wallis 界 \(c_L\le1/\sqrt{\pi_{\rm circ} L}\) 也可从 \(\cos t\le e^{-t^2/2}\) 的积分得到。平均总抽数为 \(1+\sum_i\pi_i/\pi_i=5\)。这项均值对最小接法权一致。单次等待可很长，费用的二阶矩未必对格距一致，擅自截断会改变期望。

取 \(D=(V_1-V_2,V_3-V_4)\)，有 \(ED=\delta\)，因每次只有一个非零分量，\(\Sigma=\operatorname{Cov}D\preceq (8/\pi_{\rm circ})I\)。用 \(B_0\ge2\) 份独立 \(D_i\) 估计
\[
 \widehat W=\frac{\sum_{i<j}D_i^\top M D_j}{2\binom{B_0}{2}}.
\]
条件均值为 \(W_\alpha\)。按 \(D_i=\delta+\xi_i\) 展开，一次和退化二次项正交，给出
\[
 \operatorname{Var}(\widehat W\mid z,g)
 =\frac{\delta^\top M\Sigma M\delta}{B_0}
 +\frac{\operatorname{tr}(M\Sigma M\Sigma)}{4\binom{B_0}{2}}
 \le \frac{16 W_\alpha}{\pi_{\rm circ} B_0}
 +\frac{16[1+(1-2\alpha)^2]}{\pi_{\rm circ}^2\binom{B_0}{2}}.      \tag{4}
\]
总方差还要加上外层的 \(\operatorname{Var} W_\alpha\)。这给出与净量同阶的项和明确的 \(B_0^{-2}\) 噪声项。若按待检门槛 \(N_*\) 选 \(B_0\) 为 \(N_*^{-1/2}\) 的常数倍，额外项为 \(O(N_*)\)。它没有给出固定抽数时随真值无条件消失的方差。估计量允许有符号，不能把负值截零后继续称为无偏。平均 5 次的单位是独立条件标签，不能换算成 5 扫局部热浴。平稳相关标签的首次回返通常不服从几何律。

**与两标签平稳链的接口。** 写 \(D_{ij}=(\sqrt{\pi_i}-\sqrt{\pi_j})^2\)。展开交叉项恰有
\[
 2W_\alpha=\kappa(D_{12}+D_{34})+\alpha(D_{14}+D_{23})
                   -\alpha(D_{13}+D_{24}).
\]
每个括号都是四标签的一组完美匹配。若已有条件平稳起点，按初始标签选它所在的二元对，自动给出 \(\pi_i+\pi_j\) 的外权。前两组需二标签 Hellinger 的上端，最后一组需下端。最后一组可用固定端点及配对决定的实数 \(a\)，由 AM–GM 得 \(D_{ij}\ge\pi_i(1-e^a)+\pi_j(1-e^{-a})\)，取 \(a=0\) 保底。若二标签方法需 \(K^{1/2}\) 为自伴平方根，原可逆步须正半定，或改用 \(K^2\)、\((I+K)/2\)。公平二态确定性交换给相邻两符号乘积 \(-1\)，说明可逆性本身不足。

平稳起点可从原双圆和均匀 \(g\) 构造。独立抛两枚公平币，分别决定是否执行 (2) 证明中的交换与平移反演，这两个对合彼此对易。保留执行标签，即使端点相同也计重。按变换后端点和 \(g\) 条件化，四个原像的权恰为 \(\pi\)。在这个再标后的外律上，三个括号的期望依次为
\[
 1-p_m,\qquad 1-\sum_{i\in\mathrm{ran}\Pi}w_i^2,\qquad
 1-(1-q)^2 .
\]
对最后一组，取原[固定平移试词](../axis-orbit/PROOF.md)在两副本上的比值之积为试权，经独立积分给 \(1-(1-D_H)^2\) 的期望下端。这个平稳起点只能启动相关链，不能据此反复生成式 (4) 所需的独立条件样本。

## 3. 同一正转移的整片和单弦版本

写 \(p_x(y)=J(x,y)/\rho(x),\ f_x=\sqrt{p_x}\)。对两个独立的 \(X,X'\sim\rho\)，令 \(F=f_X-f_{X'}\)，\(s=(p_X+p_{X'})/2\)，本段 \(\Pi\) 只平移整张 \(Y\)。因 \(E_\rho f_X\) 平移不变且 \(E_\rho\|\Pi f_X\|^2=1-q\)，
\[
 C_*-\alpha q=\tfrac12 E\int[\kappa\,\Pi(F^2)+\alpha(\Pi F)^2],\qquad
 C_*=1-\|E_\rho f_X\|^2,\qquad r\le C_*\le C .
\]
第一侧由 \(E_\rho f_X=\psi\sqrt\rho\) 和算子范数得出，第二侧由[真实前缀几何权的伸缩和](../../../../scalar/mixed_paired_spatial_affinity.md)得出。将方括号除以 \(2\Pi s\)，以原 \(Y\sim p_X\) 采样，交换 \(X,X'\) 及轨道平均即得均值 \(C_*-\alpha q\) 的 \([0,1]\) 读数。此法需整片条件比，(1) 则消去了单片边缘的未知归一。

对固定前缀的单弦 \(p,q\)，令 \(U\sim s=(p+q)/2\)，\(\pi_+=p(U)/(2s(U))\)，\(\pi_-=1-\pi_+\)。则 \(h=H^2(p,q)=E(\sqrt{\pi_+}-\sqrt{\pi_-})^2\)。有真后验时该读数介于 0 和 1，方差至多 \(h\)。仅有独立条件标签时，上节的两标签版每向量平均需 3 次标签，交乘时不带 \(1/2\)。

单弦的独立标签有一个明确的条件实现。若可按指定远片和前缀独立抽目标边仍动态的完整环境，六面源为 \(H\)，\(k_H(u)=e^{H\cdot u}/Z(|H|)\)，\(Z(a)=2I_1(a)/a\)。公平抽远片，再抽对应环境，以 \(k_H(U)/B_K\) 接受其标签，\(K=6\beta,\ B_K=e^K/Z(K)\)。因 \(d\log Z/da\le1\)，这是合法包络。条件成功率 \(s(U)/B_K\)，对 \(U\sim s\) 的平均提议数正好为 \(B_K\)。在 \(\beta=2.299188,2.510363\) 分别约为 66.06、75.18。实际耗时还乘以独立条件环境的生成代价。八库历史扫不能自动充当这些独立提议。

## 4. 随机局域化给正积分和二阶矩

另从混合 \(s\) 抽 \(U\in S^3\)。把生成分支标为 \(J=\pm1\)，令 \(Y_t=tU+B_t\)，\(B\) 为独立四维标准布朗运动，\(\mathcal F_t\) 为观测滤过。记 \(M_t=E[J\mid\mathcal F_t]\)，\(R_t=\sqrt{1-M_t^2}\)，\(m_\pm=E[U\mid\mathcal F_t,J=\pm1]\)。给定 \(Y_t=y\) 后两后验只在原密度上乘 \(e^{y\cdot u}\)，因为 \(|U|=1\)。若源混合律是 \(\nu_\pm\)，则
\[
 L_\pm(y)=\int \frac{Z(|H+y|)}{Z(|H|)}d\nu_\pm(H),\qquad
 m_\pm(y)=\nabla\log L_\pm(y),\qquad
 M_t=\frac{L_+(Y_t)-L_-(Y_t)}{L_+(Y_t)+L_-(Y_t)} .
\]
以创新布朗运动 \(dW_t=dY_t-E[U\mid\mathcal F_t]dt\) 表示，Bayes 微分给 \(dM_t=(1-M_t^2)(m_+-m_-)\cdot dW_t/2\)。因 \((\sqrt{1-x^2})''=-(1-x^2)^{-3/2}\)，Itô 公式给
\[
 A_t=\frac18\int_0^t R_s\|m_+-m_-\|^2\,ds,\qquad R_t+A_t
 \text{ 是鞅},\qquad E A_\infty=h,\qquad E A_\infty^2\le2h .       \tag{5}
\]
有限时段的鞅系数有界，且 \(Y_t/t\to U\)，故 \(R_\infty=2\sqrt{p(U)q(U)}/(p(U)+q(U))\)。最后一项由 \(E[A_\infty-A_t\mid\mathcal F_t]=R_t-E[R_\infty\mid\mathcal F_t]\le1\)，再对 \(2(A_\infty-A_t)dA_t\) 取期望得出。上述常数与格距无关。

将两混合密度按原指数式正延拓到 \(\mathbb R^4\)，记 \(\ell=\tfrac12\log(p/q)\)，则 \(\|\nabla\ell\|\le K=6\beta\)。给定 \(\mathcal F_t\)，\(R_t\) 是 \(E[(1+M_\infty)e^{-a}+(1-M_\infty)e^a\mid\mathcal F_t]/2\) 关于可观测 \(a\) 的下确界。取 \(a=\ell(Y_t/t)\) 得
\[
 0\le h-E A_t\le E[R_\infty(\cosh(\ell(U)-\ell(Y_t/t))-1)]
 \le (1-K^2/t)^{-2}-1,\qquad t>K^2 .
\]
末步用 \(\cosh x\le e^{x^2/2}\) 和四维高斯平方矩。这个截断代价随 \(K\) 增大，不能据 (5) 即宣称均匀计算成本。式 (5) 要求真后验，在每个时刻把经验库代入后再取平方会重引抽样噪声。

## 5. 同一正转移上的固定样本障碍

片变量 \((\sigma,u)\in\{\pm1\}\times S^3\)，符号用计数测度，球面用概率 Haar，设 \(k_\sigma(u)=e^{\sigma a u_1}/Z(a)\)，\(a>0\)。令
\[
 K_\theta((\sigma,u),(\tau,v))
 =\sqrt{k_\sigma(u)k_\tau(v)}(1+\theta\sigma\tau),\qquad 0\le\theta<1 .
\]
这是两项非负秩一算子的和，核逐点严格正。用该同一正转移形成 \(J\propto K_\theta^2\) 的逐点平方，给定早标签 \(\sigma\)，把晚标签 \(\tau\) 积去，下一枚 \(S^3\) 读数的密度为
\[
 p_\sigma=s(1+\sigma d\,\tanh(a v_1)),\quad
 s=(k_++k_-)/2,\quad d=2\theta/(1+\theta^2).
\]
这里 \(h(d)=E_s[1-\sqrt{1-d^2\tanh^2(a v_1)}]
 =I_a d^2/2+O(d^4)\)，\(I_a=E_s\tanh^2(a v_1)>0\)。两远片的独立环境标签经定向后即独立符号 \(Z_i=\sigma_i\tau_i\)，均值为 \(d\)。给定标签再抽链接不增加关于 \(d\) 的信息。

只允许观察 \(n\ge2\) 枚这些独立标签及与参数无关的附加随机量。若估计量 \(T_n\) 的期望在零点附近满足 \(h(d)\le E_d T_n=O(h(d))\)，则
\[
 \operatorname{Var}_0 T_n\ \ge\
 \frac{I_a^2}{4\binom n2}.                                          \tag{6}
\]
确实，\(E_dT_n=E_0[T_n\prod_i(1+dZ_i)]\)，常数项和线性项为零，二次项至少 \(I_a/2\)。零点处 \(\sum_{i<j}Z_iZ_j\) 的二阶矩为 \(\binom n2\)，用 Cauchy 即得。即使允许随机停时，只要在零点及备择几乎必然有限且每个有限记录互相绝对连续，零均值零方差会迫使输出在每个备择也几乎处处为零。这说明只凭这类采样，不能要求固定预算下处处 \(\operatorname{Var}\le C h\) 且零点无偏。式 (6) 是正转移与源黑箱的反例，未排除使用 Wilson 作用特有的可计算抵消。

## 6. 原第 265 阶段数据的复读

[原条件热浴](../../../../scalar/mixed_paired_spatial_coupled_probe.md)在 \(12^3\times6,\ \beta=2.299188\) 上有 24 个随机弦根、每根两张近片前缀、每个前缀两种远片、四个独立更新库加四个耦合更新库，每库 1024 扫。按[原冻结权](../../../../scalar/mixed_paired_spatial_resumed_design.md)旧 1、新 2，重读 72 个压缩文件。每个源的首阶矩精确为 \(I_2(|H|)H/[I_1(|H|)|H|]\)，取库平均后作两远片之差 \(D_i\)。由 Cauchy，
\[
 h\ge \tfrac18\|E_p U-E_q U\|^2.
\]
该下界也等于 (5) 在 \(t=0\) 的积分密度。下表对每个前缀以 \(w_iw_j\) 加权，对互异两库交乘，再平均两前缀。标准误单位是 24 根。最后一列把全部 48 个前缀中各对的已加权贡献逐一平方求和，开根再除 48。在各库条件独立且各差均值为零时，其平方估计条件方差；当前数据仅作噪声诊断。

| 配权 | 首阶下界的有符号估值 | 整根标准误 | 零均值模型噪声尺度诊断 |
|---|---:|---:|---:|
| 旧 1、新 2 | \(9.95665\,10^{-6}\) | \(1.10972\,10^{-5}\) | \(1.33862\,10^{-5}\) |
| 八库等权 | \(1.63601\,10^{-5}\) | \(1.25109\,10^{-5}\) | \(1.35502\,10^{-5}\) |
| 旧四库 | \(3.77725\,10^{-5}\) | \(3.83691\,10^{-5}\) | \(3.81665\,10^{-5}\) |
| 新四库 | \(-6.01812\,10^{-6}\) | \(2.46485\,10^{-5}\) | \(2.50158\,10^{-5}\) |

第一行的直接加权均值平方除 8 为 \(8.71765\,10^{-5}\)。交乘扣掉了大部分自身方差，但首阶噪声诊断仍为旧单弦预算 \(7.86510\,10^{-6}\) 的 1.70 倍。[原八库的全量追加分析](../../../../scalar/mixed_paired_spatial_resumed_checkpoint.md)单侧工作上端 \(1.64473\,10^{-4}\)，不能用本表的首阶下界替代。后续的[32 条普通新链](../axis-orbit/README.md)给平移试词得分，未给这些固定端点的四种接法条件标签。现有档案也没有细格同构的独立四标签实验。以下复算从工作树根目录运行。

~~~python
import sys
sys.path.insert(0, "scalar")
import numpy as np
from scipy.special import ive
import mixed_paired_spatial_coupled_probe as archive

rows = []
for root in range(24):
    rank, new, old, obs = archive.read(root)
    field = np.concatenate([old, new], axis=2)
    norm = np.linalg.norm(field, axis=-1, keepdims=True)
    assert np.all(norm > 0)
    mean = (field*(ive(2,norm)/ive(1,norm)/norm)).mean(axis=3)
    rows.append(mean[[0,1],[0,1]] - mean[[0,1],[1,0]])
d = np.array(rows)
i, j = np.triu_indices(8, k=1)
for a, b in ((1,2),(1,1),(1,0),(0,1)):
    w = np.array([a]*4+[b]*4)
    v = w[i]*w[j]
    pair = (d[:,:,i]*d[:,:,j]).sum(-1)*v/(8*v.sum())
    root = pair.sum(2).mean(1)
    print(a, b, root.mean(), root.std(ddof=1)/np.sqrt(24),
          np.linalg.norm(pair)/48,
          np.mean(np.sum(np.average(d,axis=2,weights=w)**2,-1)/8))
~~~

## 原文对照和适用边界

* [Montanari，式 (1.12) 与 §1.3](https://arxiv.org/html/2305.10690v2#S1.SS3)给高斯观测后验及随机局域化。这里在单位三球上再取二元标签的 Hellinger 补偿过程，式 (5) 的二阶矩和截断界由上文直接证明。
* [van Opheusden、Acerbi 与 Ma，第 8 页](https://www.cns.nyu.edu/malab/static/files/publications/2020%20Van%20Opheusden%20Acerbi%20Ma.pdf#page=8)用独立抽到所需标签的几何等待处理对数似然。本稿改用平方根的级数，先按自身权抽首标签得到平均成本 5，不能把相关链的平均回返定理当作几何等待。
* [Gretton 等，定理 12 与附录 B](https://www.jmlr.org/papers/volume13/gretton12a/gretton12a.pdf#page=15)分析两样本核均值差平方的零假设退化。本稿在 (4) 直接计算有限样本方差，(6) 给同一正转移的下端。两项均以独立的观测单元为前提。
* [Giles，§3 第 7 页](https://people.maths.ox.ac.uk/~gilesm/files/SLOAN80-056.pdf#page=7)用两个半库的反向配对消去光滑外函数的一阶噪声，层差方差可按内层样本数的平方倒数衰减。平方根在概率靠近零时的曲率没有统一上界，且层差衰减本身不控制首层方差与真实损失之比。
* [Lüscher 与 Weisz，式 (3.6) 及 §4](https://arxiv.org/pdf/hep-lat/0108014#page=5)固定边界作子格条件平均并分层组合。它支持把四种接法各写成真实正的分层积分，未提供四接法联合标签的独立抽样或生产耦合上一致的混合时间。
