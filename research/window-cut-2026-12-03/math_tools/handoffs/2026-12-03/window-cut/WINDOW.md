# 相邻双窗和真实分母

本卡是第 23 轮工具侧的独立推导。沿用 [ARC](../moving-cut/ARC.md) 与 [JOINT](../moving-cut/JOINT.md) 的普通四维 SU(2) Wilson 热圆和 Haar 概率。时间周长 $2N$，空间各周期至少四，$O$ 固定在从 0 到 N 的开正弧内，允许复值。两端每次各外走一步，$N-2m\ge2$。给定时刻 $-j,N+j$ 的整片以及其间不含 O 的完整短弧，所得信息为 $\mathcal A_j$。写 $M_j=E[\,\cdot\,|\mathcal A_j]$。这些信息递减，单独的两片信息一般不嵌套。

令 $F_j=M_jO$，由局部性只读两片。$H_j=\|F_j\|_2^2$，$\delta_j=F_{j-1}-F_j$，$d_j=H_{j-1}-H_j$。因 $M_{j-1}-M_j$ 两两正交，$d_j=\|\delta_j\|^2$。只在 j=0 直接用反射配对。其它 j 须在**原两端边缘**下独立抽两份长臂，短臂仍定端点权。

## 一　完整矩阵

取 $I_1=\{r+1,\ldots,r+l\}$，$I_2=I_1+l$，$r\ge0,r+2l\le m$，令
\[
 Z_i=F_0-l^{-1}\sum_{h\in I_i}F_h,\quad
 \lambda_{ji}=l^{-1}\#\{h\in I_i:h\ge j\},\qquad
 D=Z^*Z=\sum_{j=1}^m d_j\lambda_j^*\lambda_j .
 \tag{1}
\]
$\lambda_j$ 是两项行向量。边界 $\lambda_{m+1}=0$。两列一阶差恰为 $-1_{I_i}/l$，故差的 Gram 是 $I/l$。**目标 D 的两列有共同前缀**，$D_{12}=\sum d_j\lambda_{j1}\ge D_{11}$。任意确定复方向 x 的分母为 $x^*Dx$。

始终保留初始两片和所有法向键，只释放补弧内部 $N+1,\ldots,2N-1$ 的预定空间列。其余全部原链接信息记 W，$R=I-E[\,\cdot\,|W]$。特别 $RF_0=0$。以下 $Y_j=RF_j,\ v_j=\|Y_j\|^2$。任意个试词组成 S，只要 $E[S|W]=0$，就有
\[
 P_S=(S^*Z)^*(S^*S)^\dagger(S^*Z)
 \preceq Z^*RZ,\qquad RZ_i=-l^{-1}\sum_{j\in I_i}Y_j.
\]
这里 P 是投影 Gram。奇异代价先去零空间，闭包取递增极限。各步单独中心化可用的充分条件是相应外部包含 W。只对更少信息中心化时不保证成立。

[JOINT (13)](../moving-cut/JOINT.md) 直接给 $P_S\preceq(\mathcal B/l)I$。用两窗不交实际得到
\[
 \operatorname{tr}P_S\le l^{-1}\sum_{j\in I_1\cup I_2}v_j\le\mathcal B/l. \tag{2}
\]
末项采用原文的不共面列、源及几何假设。因此 $P_S\succeq qD$ 必须有 $q\operatorname{tr}D\le\mathcal B/l$。物理直线 $k=O(a^{-1})$、$l\asymp a^{-1}$ 时是 $o(a^{5/8})$ 的绝对上端。

## 二　相对判别

对任一已证 $P_S\preceq B$，全方向达到 q 必须 $B-qD\succeq0$。欲反过来排除每个方向，在 $\operatorname{ran}D$ 检查 $B\prec qD$ 的压缩。因为 $\ker D\subseteq\ker P_S$，零方向不作比。两条判断不可互换。
\[
 \det D=\sum_{j<h}d_jd_h|\lambda_{j1}\lambda_{h2}-\lambda_{j2}\lambda_{h1}|^2.
\]
例如 $j\le r+\lceil l/2\rceil$ 和 $h\in I_2$ 的前 $\lceil l/2\rceil$ 步，各有损失总量 $u,v$，则 $\det D\ge uv/16$。在 $uv>0$ 时 $\lambda_{\min}(D)\ge uv/(16\operatorname{tr}D)$。可直接用真 D 而免去粗界。

定义窗内量
\[
 T_i=\sum_{j=\min I_i+1}^{\max I_i}d_j
     = H_{\min I_i}-H_{\max I_i}.                              \tag{3}
\]
不包含窗首的一步。本卡 [LAG](LAG.md) 给不计列数的上界 $B=c_l\operatorname{diag}(T_1,T_2)$，$c_l\to0$。由此只要 $(T_1+T_2)/\operatorname{tr}D$ 有界就排除共同正份额。若需排除每个方向，可要求 $\max T_i/\lambda_{\min}^+(D)$ 有界。更一般直接解相对矩阵。两种条件都允许 D 整体趋零。

## 三　窗末反例与硬截止

抽象对照，$X,V$ 独立公平符号，Y 是 X 的对称噪声副本，$E[X|Y]=qY,\ 0<q<1$。取 $O=V+X$。旧信息 W 读 V,X。$\mathcal A_0$ 全读，至 $2l-1$ 读 X,Y，从 $2l$ 起只读 Y。此时 $F_0=V+X$，$F_1,\ldots,F_{2l-1}=X$，$F_{2l}=qY$。取 $r=0$。非同层 $Y_j$ 的协方差全零，但
\[
 Z_1=V,\quad Z_2=V+(X-qY)/l,\quad
 \frac{\|R(Z_2-Z_1)\|^2}{\|Z_2-Z_1\|^2}=q^2,\quad
 \det D=(1-q^2)/l^2.
\]
所以只有绝对上端时，不能把差方向的相对量报为零。此例只检验逆鞅与条件协方差推理，未构造 Wilson 场。

单个硬截止 h 可用 [LAG (5)](LAG.md) 向左或向右作一次比较，取两侧可用者较小。若相距 L 的任一侧真实损失趋零且 $\psi_L$ 离 1 有界，则 $v_h\to0$。$h-L=0$ 时 $RF_0=0$ 可直接比较。此话不要求每个硬终点都连续。
