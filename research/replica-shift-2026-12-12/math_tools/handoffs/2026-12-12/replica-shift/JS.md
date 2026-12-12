# 同一缝的联合律与带标签的真实平方

主控第 59 轮给出闭圆的 Jensen–Shannon 比较。本页独立核对，并给同源矩阵、低秩例外和条件预测的用法。[BLOCK](BLOCK.md) 处理可逐块相加的比较，[FLOW](FLOW.md) 处理真正可适应的线性倾斜。

## 1　原闭圆

取等长的 \(N\ge2\) 个步，实际正半核 \(V(z,x)\ge0\)，完整归一用 \(\operatorname{Tr}T^N,\ T=V^*V\)。可以把磁权、顶点平均放进 \(V\)，也可在核比较后按 [TILT](TILT.md) 做两端 Gauss 投影。\(Z_j\) 是真实桥中点或同一份高斯缝。任意实可测 \(r_j(X,Z)\)，
\[
 a=e^r/\sqrt{\cosh(2r)},\qquad b=e^{-r}/\sqrt{\cosh(2r)},\qquad
 A=a V,\quad B=b V .
\]
乘法均逐点。保留磁权和原圆后
\[
 E\prod_j a_j(X_j,Z_j)b_j(X_{j+1},Z_j)\le1 .                   \tag{22}
\]

令 \(A^*B\) 的前 \(l\) 个左右奇异向量等系数配成 \(u,v\)。在单位向量 \((u,v)/\sqrt2\) 上，横排算子 \([A\ B]\) 的 Gram 二次型为
\(\|Au-Bv\|^2/2+2\operatorname{Re}\langle Au,Bv\rangle\ge2s_l(A^*B)\)。
极小极大给 \(2s_l(A^*B)\le\lambda_l(AA^*+BB^*)\)。同侧和核在 \((z,z')\) 的每个被积项，由 \(\|(a,b)\|^2=2\) 及 Cauchy，夹在零和 \(2V(z,x)V(z',x)\) 之间。故闭链逐点比较和 Schatten Hölder 给
\[
 2\|A^*B\|_N\le\|AA^*+BB^*\|_N\le2\|VV^*\|_N .
\]
仅在第二个不等号用正核与整数次迹。可先作有限秩近似核或直接用 Hilbert–Schmidt 核积分。若外面另留端点投影 \(P\)，在极小极大中用 \(AP,BP\)，内侧和核为 \(APA^*+BPB^*\)。顶点平均的核是正概率核，仍逐点用同一个 Cauchy，即比较到 \(2VPV^*\)。不同步的核无需交换。非等长分步若用非整数 Schatten 指数，不能直接沿用逐点的第二步。

## 2　精确常数与矩阵

\(\Omega\) 含本比较使用的真实全圆及缝，\(Y\) 为标签，\(\mathcal I=I(Y;\Omega)\)。原场发标签时新增的独立条件噪声不增加信息。令 \(p_{j,y},q_{j,y}\) 为给 \(Y=y\) 后 \((X_j,Z_j),(X_{j+1},Z_j)\) 的联合律。对每个固定 \(y\) 应用 (22)，再用熵变分和条件律，得
\[
 \sum_j E_y\,{\rm JS}(p_{j,y},q_{j,y})\le\mathcal I,\qquad
 {\rm JS}(p,q)=\tfrac12 D(p\Vert m)+\tfrac12D(q\Vert m),
 \quad m=(p+q)/2.                                                \tag{23}
\]
因为取 \(r=\frac14\log(dp/dq)\) 即 \(a^2=dp/dm,b^2=dq/dm\)。可先将比值截断再取极限。各自的零密度项按 \(0\log 0=0\) 解释。条件律要保留相同 \(Z\) 和对应端点，预先各自边缘化会丢信息。若标签使用某种未放入 \(\Omega\) 的新增噪声，须重新核信息预算。

取实列向量 \(\varphi_j(X)\)，各步及分量可不同。定义
\[
 H=\sum_j[\varphi_j(X_j)-\varphi_j(X_{j+1})],\quad d_y=E[H|Y=y],
 \quad G_y=2\sum_j E_{m_{j,y}}\operatorname{Cov}_{m_{j,y}}(\varphi_j(X)\mid Z).
\]
其中 \(m_{j,y}\) 是等概率左右混合律，\(E_{m_{j,y}}\) 对真实 \(Z\) 积分。用 \(\log\cosh(2r)\le2r^2\)，取
\(r=\lambda^\top(\varphi_j(X)-E_{m_{j,y}}[\varphi_j(X)|Z])\)。对每个 \(y\) 先优化 \(\lambda^\top d_y-\lambda^\top G_y\lambda\)，精确得到
\[
       d_y\perp\ker G_y,\qquad E_y d_y^\top G_y^\dagger d_y\le4\mathcal I .
                                                                    \tag{24}
\]
平方可积即可，可先在有限表上截幅。任何共用中心 \(h_j(Z,y)\) 的两份残差平方和可以上代 \(G_y\)。中心的最优性来自同一混合律的条件正交。左右各用不同中心会改变分子。

## 3　同源及允许的例外

沿 [POSTERIOR (8)](POSTERIOR.md)，这次用完整后验 \(m=E[U|Y]\)，\(q=E|m|^2/M\)，\(U\) 为 \(M\) 个有界实源，\(|U_i|\le1\)。若不同源已用不同的标签前缀，完整 \(q\) 上控其平均。高斯标签 (13) 的 \(D(1-\nu)\le q\)。要求 \(H\) 与 \(U\) 在同一正半圆，标签只通过所述真端片读取。记 \(e^2=E\|\Pi_{\rm initial}(U-H)\|^2/M\)。反射给 \(E|E[U-H|Y]|^2\le Me^2\)。

固定确定性正交投影 \(P\)，若除概率 \(\epsilon\) 外 \(\|PG_yP\|\le\Lambda\)，则
\[
 \boxed{\ \sqrt q\le e+2\sqrt{\Lambda\mathcal I/M}
    +\sqrt{\epsilon+{\rm tr}[(I-P)E UU^\top]/M}.\ }                \tag{25}
\]
在好事件上 \(|Pd_y|^2\le\Lambda\,d_y^\top G_y^\dagger d_y\)。把 \(m\) 拆为好事件上的投影、其补和坏事件，用 \(E mm^\top\preceq E UU^\top\) 与 \(|m|^2\le M\) 即得。原 Gram 算子一致有界时允许确定性坏秩 \(o(M)\)。若例外空间随 \(y\) 改变，只能直接给 \(E|(I-P_y)m|^2/M\) 付费。例子是 \(U=m\) 在正负符号立方均匀，坏投影到 \(m\) 本身。秩一且 \(E mm^\top=I\)，被丢掉的份额仍为一。

另一种实用分解，在 \(m_{j,y}\) 下从 \((Z,Y)\) 起按固定次序揭示补丁，直到读到 \(\varphi_j(X)\)。新增条件均值记作向量 \(D_{jl}\)。有
\[
 G_y=2\sum_{jl} E_{m_{j,y}}[D_{jl}D_{jl}^\top],\quad
 q\le e\sqrt q+2\sqrt{(\mathcal I/M)\mathcal L},\quad
 \mathcal L={2\over M}\sum_{jl}E\left(\sum_i|D_{jl,i}|\right)^2 .     \tag{26}
\]
真实矩阵成本可用 \(E m^\top G_y m/M\) 直接替换 \(\mathcal L\)。同一层的各空间项没有独立性假设。若实际增量至多涉及 \(d\) 个分量，(26) 的费用至多 \(d\,E{\rm tr}G_y/M\)。原支架不交本身不保证条件增量稀疏。
