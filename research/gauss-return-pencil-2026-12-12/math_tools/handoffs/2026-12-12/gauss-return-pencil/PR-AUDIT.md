# 长块返回和未归一原矩的惯性

核对对象为 [第 50 轮 PR.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/05f7570367b88c1f223c6f92cf195797f9e9fa14/research/least-response-2026-12-10/math_tools/handoffs/2026-12-10/least-response/PR.md) 与 [LC1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4dc48c48f0556432196d27803807d191a3f3b745/research/convergence-airy-gccr-20261206/etd44-nongaussian-long-block-20261209/long_block_compression/LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md)。在其明示的正性、紧性和高荷块上界下，三个步骤都通过。

## 1. 根式和整个有序谱

写 $T=G/\|G\|$，$G=VV^*$，低荷投影 $P$、$Q=1-P$，低块 $A=PTP$，$B=QTP$，$0\le D=QTQ\le\delta Q$。深度 $m$ 的返回空间为 $R=\overline{\sum_{i=0}^{m-1}\operatorname{ran}D^iB}$，$\Pi=P+\Pi_R$，$\mu_j$ 是 $\Pi T\Pi$ 的降序谱。$T^{\rm Ch}_k$ 为第一类 Chebyshev 多项式。$k=2m+1$、$\lambda>\delta$ 时试余式为
\[
r(t)=\sqrt{\lambda/t}\,T^{\rm Ch}_k(\sqrt{t/\delta})/T^{\rm Ch}_k(\sqrt{\lambda/\delta}).
\]
奇性将表面上的极点消去，$r(0)=(-1)^m k\sqrt{\lambda/\delta}/T^{\rm Ch}_k(\sqrt{\lambda/\delta})$，$r(\lambda)=1$。所用界为 $t\,r(t)^2\le\lambda/T^{\rm Ch}_k(\sqrt{\lambda/\delta})^2$。直接约束 $|r(0)|$ 会丢掉正块提供的 $t$ 权。

对前 $j+1$ 条谱线的和空间取 $P$ 像，其中 $\lambda=\lambda_j>\delta$。$P$ 在其上单射，否则纯 $Q$ 向量的 Rayleigh 商至多 $\delta$。对固定 $p$ 完成平方，得 $F=A+B^*(\lambda-D)^{-1}B\ge\lambda I$ 于该像的二次型。由块正性写 $Bp=\sqrt D\,z,\ \|z\|^2\le(p,Ap)$。在 $R$ 中选 $(1-r(D))(\lambda-D)^{-1}Bp$，这是次数至多 $m-1$ 的向量多项式。遗漏能量至多
\[
\frac{\|z\|^2+(Bp,(\lambda-D)^{-1}Bp)}
 {T^{\rm Ch}_k(\sqrt{\lambda/\delta})^2}
\le\frac{(p,Fp)}{T^{\rm Ch}_k(\sqrt{\lambda/\delta})^2}.
\]
在试图空间极小极大给 $\lambda[1-T^{\rm Ch}_k(\sqrt{\lambda/\delta})^{-2}]\le\mu_j\le\lambda$。令 $\lambda=\delta\cosh^2 u$，最大化 $\cosh^{2N}u/\cosh^2(ku)$ 时，对数导数的符号由 $N-k\tanh(ku)/\tanh u$ 决定。后一个双曲函数之商递减，由 $\sinh(2ku)\ge k\sinh(2u)$ 即得。只需比较两端。除以 $\mu_0^N$ 后，向上的误差至多 $1-\mu_0^N$，向下仍由未归一幂差控制。由此得
\[
|\lambda_j^N-(\mu_j/\mu_0)^N|
\le N\max\{\delta^N,T^{\rm Ch}_k(1/\sqrt\delta)^{-2}\}.
\]

动能截断中的另一根式为 $L_n(x)=n(n+2)/(\sqrt{x^2+(n+1)^2}+\sqrt{x^2+1})$。置 $h_\nu=xI_\nu'/I_\nu$，Riccati 方程与初值给 $h_\nu<\sqrt{x^2+\nu^2}$。若 $b=h_{n+1}-h_1<L_n$，则 $xb'=n(n+2)-(h_{n+1}+h_1)b>0$，与从相等起点进入严格递减的 $L_n$ 下方矛盾。积分得 $c_n(s\beta)/c_n(\beta)\ge s^{L_n(s\beta)}$。逐边的倾斜动能比在荷表象作二次型比较。另一端使用归一卷积核的逐点上界及非负性控制最大本征值。$s=9/8$ 和全部原边的阈 $3b_{\rm links}/2+7$ 给 $\|QTQ\|\le(8/9)^7<1/2$。这个投影一般包含许多非真空方向。[原作用截断推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/05f7570367b88c1f223c6f92cf195797f9e9fa14/research/least-response-2026-12-10/math_tools/handoffs/2026-12-10/least-response/KINETIC.md)

## 2. 返回的顺序和端点

$PG^iP$ 专指原矩。抽象核对中用归一 $T$，$C(z)=P(I-zT)^{-1}P$ 限在 $P$ 上，$U(z)=zA+z^2B^*(1-zD)^{-1}B$。Schur 消元给 $C=(I-U)^{-1}$。两个逆的精确差是 $C(U-\widetilde U)\widetilde C$。两个逆分居两侧。对原入口与出口，$H_0$ 是 $P$ 的嵌入，$H_j=D^{j-1}B$ 嵌入 $Q$，整算子为
\[
 T^N=QD^NQ+\sum_{i+j+k=N}H_i(PT^jP)H_k^* .
\]
原矩到 $2m+1$ 可从两端各走 $m$ 再用中央一步核验；首返到 $2m-1$ 相同。高块上 $x^j$ 的移位 Chebyshev 展开系数非负。将 $j$ 求和得 $1/(1-x)$ 的展开，尾项给 $E_l=4r^l/[\sqrt{1-\delta}(1-r)]$，$r=(1-\sqrt{1-\delta})/(1+\sqrt{1-\delta})$。两端序列各付 $bE_m$，内部每个不同返回的放置数至多 $(N-2m-1)_+$，$b\ge\|B\|$。这复出原式 (1) 的三个加项。无需交换矩阵。

独立七维有理例在 $m=1,2$ 的首个不同原矩分别为 4 和 6。将两个逆都移到返回差左侧，在 $z=-1/3,1/2$ 的四个非对角分量均严格错误。证书保留每个分量的精确分数，并在另加一条严格依赖列后复核惯性。见 [audit.py](audit.py)。

## 3. 惯性门槛

取未除真空的 $Z=(P,GP,\ldots,G^6P)$，$H=Z^*Z,\ C=Z^*GZ$。因 $\ker H=\ker Z\subseteq\ker C$，只在 $H$ 的支撑读广义谱。若某个 $H$ 正范数方向有 $C\ge aH$，且 $C-\theta aH$ 的严格正惯性至多一，$\theta=1-289/10^9$，则同一压缩的次谱与顶谱之比至多 $\theta$。在 $H$ 零向量上取得等号不能提供 $a$。压缩顶谱和物理顶谱的归一各自保持一致。

$\delta=1/2,\ m=6,\ N=10^6$ 时 $T^{\rm Ch}_{13}(\sqrt2)=33461\sqrt2$。全序号百万步误差为 $10^6/2239277042<0.000446573$ 的上界。用 $e^{0.289}\ge1+0.289+0.289^2/2+0.289^3/6$，得到原次谱百万步比 $<0.749632$。这一步的输入是实际惯性。下文小格用原矩的一行在完整荷窗上支付这个输入。[周期小格](CUBE.md)
