# 第 50 轮 · Chat PR #1 的真实返回与全谱验收

## 版本和边界

12 月 10 日核对 [PR #1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1) 两页共 125 条会话记录、七条行评审的元数据。PR 仍开，头为 [0bed1c55](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/0bed1c553d39fa5b66d764e31580aa66e088c587)。12 月 9 日[末条交接](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)指向独立研究分支的[证明 4dc48c48](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4dc48c48f0556432196d27803807d191a3f3b745/research/convergence-airy-gccr-20261206/ETD44-NONGAUSSIAN-VACUUM-LONG-BLOCK.md)及[导航 539aeb5c](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/539aeb5cf4480bf82a47393fb4cbb0ee3328f478)。只读这些记录，未合并 PR。本轮重点逐式核读[返回稿 LC1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4dc48c48f0556432196d27803807d191a3f3b745/research/convergence-airy-gccr-20261206/etd44-nongaussian-long-block-20261209/long_block_compression/LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md)，其目录沿用 ETD43 编号。以下推导独立给出。旧文的轮廓积分、闭包与端点误差界成立。保留返回空间的两端后可进一步收紧。

- [ETD43 的单边与集体条件方差](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7558673744)把有限组的系数和整组共同慢模分开。两时间表的读者只占原物理空间的极小部分。
- [另一份 ETD44](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7558992986)研究单空间点三环的交换谷。增长空间体积时，其路径概率仍有体积成本。
- 最新 ETD44-NVLB 的 WA1 用偶周期坐标站点反射。CG1 的高斯重叠障碍限定在给定 Haar 坐标和连通 cactus。此处未独立重证 WA1、CG1 或 ETD36 的原作用截断。以下结论只用明示的算子条件。矩与求积的背景可对照 [Zimmerling、Druskin、Simoncini](https://arxiv.org/abs/2407.21505v3)。

## 同一返回空间

记 $0\le T\le I$，$P,Q=I-P$ 为互补正交投影。这里 $P$ 是保留荷投影，与两时间表使用的一格转移分开。令
\[
 A=PTP,\quad B=QTP,\quad D=QTQ\le\delta Q,\qquad 0<\delta<1.
\]
取 $m\ge1$，$R$ 为 $\{D^j B:0\le j<m\}$ 各像之和的闭包投影，$\Pi=P+R$，$S=\Pi T\Pi$ 在原空间补零。返回块 $D_m=RDR$。真实低端矩 $C_j=PT^jP$ 与 $\widetilde C_j=PS^jP$ 相等到 $2m+1$，因为 $\Pi$ 的像正是 $T^jP$ 到 $m$ 阶的闭线性包，内积从两端平分。相同理由，$B^*D^jB=B^*D_m^jB$ 到 $2m-1$。无须各列线性无关。

## 完整算子范数

置 $b\ge\|B\|$，可取 $b=\min(\sqrt\delta,1/2)$，因为 $BB^*\le D-D^2$。定义
\[
 r=\frac{1-\sqrt{1-\delta}}{1+\sqrt{1-\delta}},\qquad
 E_j=\frac{4r^j}{\sqrt{1-\delta}(1-r)},\qquad H=1+\frac{b}{1-\delta}.
\]
则每个 $N\ge1$ 有
\[
 \boxed{\ \|T^N-S^N\|\le \delta^N+2Hb E_m+
  H^2 (N-2m-1)_+ b^2 E_{2m}.\ } \tag{1}
\]
并且低端矩误差至多 $(N-2m-1)_+ b^2 E_{2m}$。

证明在 $0\le x\le\delta$ 将 $x^j$ 展为 $T_k(2x/\delta-1)$ 的和，$T_k$ 在这里表示第一类 Chebyshev 多项式。系数为 $(\delta/4)^j\binom{2j}{j-k}$，$k>0$ 时再乘二。全为非负，逐 $k$ 对 $j$ 求和由 $1/(1-x)$ 的 Poisson 展开得到 $k>0$ 时 $2r^k/\sqrt{1-\delta}$。故截掉 $k\ge l$ 后，全部 $j$ 上一致范数误差之和至多 $E_l/2$。对 $D,D_m$ 各收一次。于是
\[
 \sum_{j\ge0}\|(D^j-D_m^j)B\|\le b E_m,\quad
 \sum_{j\ge0}\|B^*(D^j-D_m^j)B\|\le b^2 E_{2m}.
\]
在 $P$ 上取形式幂级数 $C(z)=\sum C_jz^j$，$U(z)=zA+\sum z^{j+2}B^*D^jB$，$C=(I-U)^{-1}$。精确差为 $C(U-\widetilde U)\widetilde C$。第一个不同的返回长度至少 $2m+2$，两侧矩范数至多一，固定返回长度的放置数至多 $(N-2m-1)_+$，即得低端界。保留乘法次序。

将 $H_0$ 取为 $P$ 空间的自然嵌入，$H_i=D^{i-1}B$ 嵌入 $Q$ 空间，$i\ge1$。按第一次与最后一次到达 $P$ 分块，
\[
 T^N=QD^NQ+\sum_{i+j+k=N} H_i C_j H_k^*.
\]
$S$ 同式，$\sum\|H_i\|,\sum\|\widetilde H_i\|\le H$。两个高端直留项均在 $[0,\delta^N I]$。三因子逐项作差即得 (1)。比较对象含有入口和出口的返回分量，若仍输出 $PS^NP$，固定误差一般不会消失。秩一投影到 $(4,3)/5$ 即给反例。

## 只问谱时的更窄界

有限空间 Wilson 取紧的正转移并以最大本征值归一。列出 $T,S$ 的降序本征值 $\lambda_j,\mu_j$，从零开始，不足补零。令 $k=2m+1$。当 $\lambda=\lambda_j>\delta$ 时
\[
 \boxed{\lambda\big[1-T_k(\sqrt{\lambda/\delta})^{-2}\big]\le\mu_j\le\lambda.} \tag{2}
\]
上端由变分原理。下端考虑前 $j+1$ 个本征态张成空间投影到 $P$ 后的像，因 $\lambda>\delta$ 维数不减。对该像内的 $p$，对 $q$ 最大化 $\langle p+q,(T-\lambda)(p+q)\rangle$ 可得
$F=A+B^*(\lambda-D)^{-1}B\ge\lambda I$ 的二次型限制。限制 $q\in R$ 时得 $F_m$。二者的差是把 $(\lambda-D)^{-1}Bp$ 投到返回空间的最小平方误差，内积带 $\lambda-D$ 权。

正块分解给 $Bp=\sqrt D\,z$，$\|z\|^2\le\langle p,Ap\rangle$。也可在 $\operatorname{ran}\sqrt D$ 上用 $|\langle q,Bp\rangle|^2\le\langle q,Dq\rangle\langle p,Ap\rangle$ 直接作 Riesz 表示。取
\[
 r_m(t)=\sqrt{\lambda/t}\,T_k(\sqrt{t/\delta})/T_k(\sqrt{\lambda/\delta}).
\]
因 $k$ 奇，在零点连续延拓为 $m$ 次多项式，且 $r_m(\lambda)=1$。以 $(1-r_m(t))/(\lambda-t)$ 作用在 $Bp$ 上给合法的 $m$ 项近似。图误差至多
\[
 \langle z,D r_m(D)^2(\lambda-D)^{-1}z\rangle
 \le T_k(\sqrt{\lambda/\delta})^{-2}
       \langle z,\lambda(\lambda-D)^{-1}z\rangle
 \le T_k(\sqrt{\lambda/\delta})^{-2}\langle p,Fp\rangle .
\]
故在受限最优图上 $\langle p+q,(S-\lambda)(p+q)\rangle\ge-\lambda T_k(\sqrt{\lambda/\delta})^{-2}\|p\|^2$。用 $\|p\|\le\|p+q\|$ 及极小极大原理得 (2)。

对全部序号和任意 $N\ge1$，
\[
 \boxed{\left|\lambda_j^N-(\mu_j/\mu_0)^N\right|
 \le N\max\{\delta^N,T_k(1/\sqrt\delta)^{-2}\}.} \tag{3}
\]
先看未归一误差。小本征值直接用 $\delta^N$，其余由 (2) 及幂差公式。写 $\lambda=\delta\cosh^2 x$，上界中 $\lambda^N/\cosh^2(kx)$ 的对数导数与 $N-k\tanh(kx)/\tanh x$ 同号。比值递减，因为 $\sinh(2kx)\ge k\sinh(2x)$。故最大在区间两端。归一时 $\mu_0>0$，向下偏差只减，向上至多 $1-\mu_0^N$，亦在同一预算内。这里比较有序本征值，不断言两个矩阵幂的差半正定。

## 可直接送入真空扇区的短矩目标

示例取 $\delta=1/2,N=10^6,m=6$。式 (1) 小于 $.0049$，式 (3) 小于 $.000447$。这些是解析参数，未测得 Wilson 的第二本征值。$V^*V$ 与 $G=VV^*$ 的正谱对应沿用 LC1，回到物理态时须保留极分解。按上游 ETD36 的假设以 $3b_{\rm links}/2+1$ 作所选链接的动能截断，即可使用这个 $\delta$。若只截边界，体内仍是无限维。

若全部空间链接均截断，取真实未归一 $G$，从 $M_l=PG^lP$ 组 $H_{ij}=M_{i+j}$、$C_{ij}=M_{i+j+1}$，$0\le i,j\le6$。最高只用第 13 阶。使用 $G$ 代替 $T$ 不改返回空间。只要找到 $a>0$、一个 $H$ 正范数的向量使 $C-aH$ 非负于该向量，并证 $C-(1-289/10^9)aH$ 最多一个正方向，就有
\[
 (\mu_1/\mu_0)^N\le(1-289/10^9)^N,\qquad
 \lambda_1^N<3/4 .
\]
此处分母用同一个压缩最大值。核空间由真 Gram 的零向量给出，与分子相容。既可用精确惯性，也可用一个余维一子空间的严格外包络。估算矩阵的浮点秩不能代替上述证书。只在一个扇区作检验时，必须保留该扇区真空归一关系和其余扇区的独立上界。

[有理复算](returns.py)包含两端不交换的矩阵、第五矩差的不定反例、奇次多项式和截断预算。若保留块本身含越来越慢的对角态，高端 $D$ 甚至可为零。故压缩精度与低能方向是否收缩是两件分别待验的事。原四维格族还缺所列惯性判据的真实矩积分、误差、随细化和扩盒的共同余量及指定相衔接。
