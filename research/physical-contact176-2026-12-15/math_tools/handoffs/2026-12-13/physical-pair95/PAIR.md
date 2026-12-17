# 两张真片怎么给三片次序的上端

本文所有核均相对同一空间片参考测度，乘法除说明外指算子复合。
用 \(\odot\) 表示逐点乘法，\(\mathcal S_p\) 表示 Schatten 范数。
在有限格原圆上设 \(K_t\) 对称，按整步复合，条目严格正，算子半正定。
正时核在紧空间上连续，或直接取有限状态。这里用到 Schatten Hölder、
普通谱定理及 Cauchy 不等式。实数次幂只用于算子运算。

取 \(Z=\operatorname{Tr}K_R\)。对于 \(0<t<R\) 的真实格长记
\[
 a=t/R,\quad U_a=Z^{-a}K_t,\quad
 p_a=U_a\odot U_{1-a}=\mathcal L(X_0,X_t).
\]
下标是圆长比例。谱演算给
\[
 U_a=U_1^a,\qquad \|U_a\|_{\mathcal S_{1/a}}=1 .
\]
取 \(s=\ell/R,\ u=(\ell+\delta)/R,\ d=1-s-u>0\)，\(\delta>0\)。
原圆读取 \(0,\ell,R-\ell-\delta\) 的密度是
\[
 F(z,x,y)=U_s(z,x)U_u(z,y)U_d(x,y).
\]
\(F^\top\) 只交换 \(x,y\)。记
\(T_f=T(F,F^\top)\)，其中
\(T(P,Q)=\frac12\int (P-Q)^2/(P+Q)\)，零分母处为零。
这个定义也用于有限非负测度，不要求质量为一。

## 1　可代入的两片上端

仅输入两个两片律 \(p_s,p_u\)。给每个 \(a=s,u\) 任取一对
非负条目的实核 \(L_a,C_a\)。试核可直接用有限阶梯核，也允许 Hilbert–Schmidt 核。
不要求二者对称或半正定。要检查的是
\[
 \|L_a\|_{\mathcal S_{1/a}}\le1,\qquad
 \|C_a\|_{\mathcal S_{1/(1-a)}}\le1,\qquad
 e_a=1-\int\sqrt{p_a\,(L_a\odot C_a)} .                         \tag{P1}
\]
由 Hölder，\(L_a\odot C_a\) 总质量至多一，故 \(0\le e_a\le1\)。
若 \(L_s,L_u\) 在每个锚点 \(z\) 下两行成比例，即
\(L_s(z,x)L_u(z,y)=L_s(z,y)L_u(z,x)\) 几乎处处，则
\[
 \boxed{\quad \sqrt{T_f}\le4(\sqrt{e_s}+\sqrt{e_u}) .\quad}        \tag{P2}
\]
允许各行的比例不同。特别可用同一核 \(L\)，按两个不同的范数分别归一，
两个回程试核 \(C_s,C_u\) 仍各自任选。

**证明。** 写 \(A=U_a,\ B=U_{1-a}\)，在 \(p_a\) 下令
\(X=\sqrt{L_a/A},\ Y=\sqrt{C_a/B}\)。用真核、试核的四种配对，
\[
 E X^2,\ E Y^2,\ E X^2Y^2\le1,\qquad E XY=1-e_a .
\]
从 \(2XY\le X+XY^2\le X+(1+X^2)Y^2/2\)，得到
\[
                     1-E X\le2 e_a .                              \tag{P3}
\]
这里的平方根比只在证明中出现。

在 \(F\) 下置 \(X_s=\sqrt{L_s/U_s}(z,x), X_u=\sqrt{L_u/U_u}(z,y)\)。
两个边缘恰好是 (P1) 的两片律。对 \(E V^2,E W^2\le1\) 的非负变量，
\[
 1-E VW\le \big(\sqrt{1-E V}+\sqrt{1-E W}\big)^2                  \tag{P4}
\]
由展开 \((V-1)(W-1)\) 和 Cauchy 即得。记
\[
 b=2(\sqrt{e_s}+\sqrt{e_u})^2,\qquad
 G(z,x,y)=L_s(z,x)L_u(z,y)U_d(x,y).
\]
三核的 Schatten 指数倒数和是 \(s+u+d=1\)，所以
\[
 \int G\le1,\qquad
 \int\sqrt{FG}=E_F X_s X_u\ge1-b,\qquad
 \int G\ge(1-b)_+^2,\qquad
 \|\sqrt F-\sqrt G\|_2^2\le2b .                                   \tag{P5}
\]
全程没有将两行误差看作独立。

\(\sqrt T\) 满足三角不等式。实数 \(x\ge0\) 映到
\(t\mapsto x e^{-t x}\) 的 \(L^2(0,\infty)\) 距离平方正好是
\((x-y)^2/[2(x+y)]\)，再对底空间积分即可。逐点又有
\(T(P,Q)\le\|\sqrt P-\sqrt Q\|_2^2\)。故
\[
 \left|\sqrt{T_f}-\sqrt{T(G,G^\top)}\right|
                 \le2\sqrt{2b}=4(\sqrt{e_s}+\sqrt{e_u}).           \tag{P6}
\]
成比例时 \(G=G^\top\)，得到 (P2)。中间核 \(U_d\) 无需计算。

## 2　不要求两试核成比例

令 \(L=L_s,\ M=L_u\)。对 \(x,y\) 置
\[
 \begin{split}
 J&=(L^*M+M^*L)/2,\\
 Q(x,y)&=\int \frac{2L(z,x)M(z,y)L(z,y)M(z,x)}
                       {L(z,x)M(z,y)+L(z,y)M(z,x)}\,dz .
 \end{split}                                                       \tag{P7}
\]
\(J\) 是实对称核。\(Q\) 半正定，因为其积分又可写成
\[
 Q(x,y)=\iint_0^\infty
       2L(z,x)e^{-v L(z,x)/M(z,x)}
        L(z,y)e^{-v L(z,y)/M(z,y)}\,dv\,dz .
\]
在 \(M=0\) 处把对应因子置零。这个 Gram 核的迹是 \(\int L\odot M<\infty\)。
\(J,Q\) 都是迹类。令 \(r=1/(s+u)>1,\ r'=1/d\)，
\(A_+\) 指实对称算子的正谱部分。对任意 \(\tau\ge1\)，有
\[
 \begin{split}
 B_\tau&=\|(\tau J-Q)_+\|_{\mathcal S_r}-(\tau-1)(1-b)_+^2\ge0,\\
 \boxed{\qquad \sqrt{T_f}
        \le \sqrt{B_\tau}+4(\sqrt{e_s}+\sqrt{e_u}) .\qquad}          \tag{P8}
 \end{split}
\]
特别取 \(\tau=1\) 直接算一次特征值。该项至多一，因为
\(Q\succeq0\) 且 \(\|J\|_{\mathcal S_r}\le1\)。成比例时 \(Q=J\)。

确实，按 \(G\) 的乘积分解，
\[
       \int G=\operatorname{Tr}(U_d J),\qquad
 T(G,G^\top)=\operatorname{Tr}\big(U_d(J-Q)\big).
\]
先把 \(J-Q\) 写成 \(\tau J-Q-(\tau-1)J\)。第一项用 \(U_d\succeq0\)
及 \(\|U_d\|_{\mathcal S_{r'}}=1\)，第二项用 (P5) 的**质量下界**。
得到 \(0\le T(G,G^\top)\le B_\tau\)，再用 (P6) 即证。

**完备性。** 将 (P8) 右端对试核和 \(\tau\ge1\) 取下确界，恰是
\(\sqrt{T_f}\)。该等式没有把 \(\tau\) 设成与 \(R\) 无关的统一有限数。
证明中选 \(L_a=U_a,\ C_a=U_{1-a}\)，则 \(b=0,\ J=U_{s+u}\)。
由谱定理与 Hölder，
\[
 \|(\tau J-Q)_+\|_{\mathcal S_r}
    = \max_{D\succeq0,\ \|D\|_{\mathcal S_{r'}}\le1}
                         \operatorname{Tr}D(\tau J-Q) .
\]
当正部非零，取正部的 \(r-1\) 次幂再归一即达最大值。
在同一集合，\(\operatorname{Tr}(DJ)\) 的最大值为一，唯一最大点是
\(D=J^{r-1}=U_d\)。在 \(J\) 的本征基上先对 \(D^{r'}\) 的各个对角元
用严格凸性，再对两条数列用 Hölder，等号同时要求该基对角化 \(D\)，
并有各对角元等于对应特征值的 \(r-1\) 次幂。

令 \(D_\tau\) 为上面带 \(Q\) 的最大点。与 \(U_d\) 比较得
\(0\le \tau[1-\operatorname{Tr}(D_\tau J)]\le\operatorname{Tr}(U_d Q)\)。
因此 \(\operatorname{Tr}(D_\tau Q)\to\operatorname{Tr}(U_d Q)\)。
在无限维可对任一子列按矩阵元取收敛子列，极限为正收缩。
每个有限维压缩的 \(\mathcal S_{r'}\) 范数至多一，故极限仍在该集合。
最后一点也可从每个有限维投影上的特征值变分原理得到，正谱超过
任一固定阈值的维数有限，前 \(n\) 个正特征值的 \(r'\) 次幂和至多一。
与迹类 \(J,Q\) 的配对按有限秩逼近连续，所以极限只能是 \(U_d\)。
于是
\[
 1-\operatorname{Tr}(U_d Q)\le B_\tau
              \le1-\operatorname{Tr}(D_\tau Q)\ \longrightarrow\ T_f .
\]
取真的试核只用于证明下确界，不是代入 (P8) 的数据要求。

## 3　多给一个距离可以免去 \(\tau\) 优化

如果还知道 \(p_d=p_{s+u}\)，就在三条边各用 (P1)，并令
\[
 G_3(z,x,y)=L_s(z,x)L_u(z,y)L_d(x,y).
\]
此时 \(G_3\) 完全由试核给定。对 \(a=s,u,d\)，\(X_a\) 为相应边上的
\(\sqrt{L_a/U_a}\)。任一子集的 \(X_a\) 乘积在 \(F\) 下的二矩至多一，
因为平方后只是在三个核中作部分替换，Schatten Hölder 仍适用。
把 (P4) 用两次，按 (P5)–(P6) 得到
\[
 \boxed{\quad
    \left|\sqrt{T_f}-\sqrt{T(G_3,G_3^\top)}\right|
               \le4(\sqrt{e_s}+\sqrt{e_u}+\sqrt{e_d}).\quad}        \tag{P9}
\]
这里每次只需两片律，额外距离为 \(2\ell+\delta\)。同一证明可改到
近片试验，三对距离为 \(\ell,\ell+\delta,\delta\)，再接
[近远比较](../physical-order95/SQUARE.md)。上端和下端都只用试表及三项拟合误差。
任一试表可以很差。真核可达到零误差，故两面证书在取极限时完备。

## 4　一张两片律已决定转移

固定真格与一个 \(a\)。在所有非负条目、\(\|L\|_{\mathcal S_{1/a}}\le1\)
的核中，\(U_a\) 是
\[
                           \max_L\int p_a\log L                   \tag{P10}
\]
的唯一解。因为
\[
 \int p_a\log(L/U_a)\le \log\int L\odot U_{1-a}\le0 .
\]
等号要求 \(L/U_a=1\) 在 \(p_a\) 下几乎处处成立。真核严格正，故确定参考测度下
的核。谱幂随后给出全部 \(U_{a'}\)。有限状态时这是凹目标在凸集上的最大化。
没有从目标函数的数值误差推导统一的幂次稳定性。用于有限精度上证时，
(P1)–(P9) 可直接试入任意核，避免必须先解精确反演。

## 5　有限表怎样保证费用方向

把真实空间片分成有限个正参考质量 \(m_i\) 的胞。按标准正交函数
\({\bf1}_{i}/\sqrt{m_i}\) 书写阶梯试核 \(L,C\) 的矩阵，则
胞 \(i\times j\) 内核值分别为 \(L_{ij}/\sqrt{m_i m_j}\) 与
\(C_{ij}/\sqrt{m_i m_j}\)。矩阵的 Schatten 范数就是所需的核范数。
以 \(p_{ij}\) 表示该胞的真实概率，若有 \(\operatorname{osc}_{i\times j}\log p_a\le h_{ij}\)，
则
\[
        e_a\le\widehat e_a=
        1-\sum_{ij}e^{-h_{ij}/2}\sqrt{p_{ij} L_{ij} C_{ij}} .         \tag{P11}
\]
因为点态密度不低于胞内平均值的 \(e^{-h_{ij}}\) 倍。
若原概率有玻尔兹曼密度，固定全部未读变量后作用量在胞内的统一振幅
就给 \(h_{ij}\)，先逐点比较指数，再积分未读变量。对有限 Wilson 格，
可只对接触所读边的面项使用模连续性。这里没有对格距一致的振幅上端。
有同时有效的胞概率下界时可替换 \(p_{ij}\)，仍保持上证方向。
仅将公式中的 \(h_{ij}\) 删除通常给 \(e_a\) 的**下界**，由 Jensen 即知。

(P7) 在这组基下用普通矩阵乘法和
\[
 Q_{jk}=\sum_i\frac{2L_{ij}M_{ik}L_{ik}M_{ij}}
                         {L_{ij}M_{ik}+L_{ik}M_{ij}} .
\]
(P9) 中直接使用质量表 \(L_s(i,j)L_u(i,k)L_d(j,k)\)。
固定原格，逐次细分直径趋零的胞，(P8)、(P9) 允许的阶梯试核足以逼近真值。
确实取真核的胞平均，即对算子两侧作同一正交压缩，所需范数不会增大。
连续性与严格正性给逐核一致逼近，各项 (P11) 趋零。对固定 \(\tau\)，
(P7) 的两个算子在迹范数下收敛。对 \(J\) 用两个 Hilbert–Schmidt 因子的乘积，
对 \(Q\) 用其 Gram 表示，核比一致离零即有关于 \(v\) 的可积指数包络。
用第 2 节的对偶最大值式可知正部的范数也收敛。先固定所需的 \(\tau\)，再细分即可。

这些胞分的是实际完整空间片。带有随机化及邻时输入的粗带不直接满足三核分解。
本页没有把真实粗带的两列边缘当成同一转移的 \(p_a\)，也没有给状态数、
采样数或优化复杂度的多项式估计。
