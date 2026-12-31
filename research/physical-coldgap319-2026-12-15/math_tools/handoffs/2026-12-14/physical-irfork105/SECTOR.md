# 每个有足够权重的正转移分支都保留全群的短时热态数

本篇在原 Wilson 律上，从同一张方盒的一张片上的标记直接估计短圆带标记热迹。结合[全图横向读数](TRANSVERSE.md)，可以在[第 89 轮的正转移分支](../../2026-12-13/physical-real89/COMPONENTS.md)内单独恢复第 91 轮的首项系数。它能排除 [FORK (1)](FORK.md) 那种在所有尺度都独立存在的低热态数分支。它没有禁止只在红外渐近趋于共形的有效谱。

## 1　有限格的单片标记不等式

任取实际原 Wilson 方盒，时间格数 \(L\) 为四的倍数，转移 \(T\) 只除以全体最高根，\(K_t=\operatorname{Tr}T^t,\ S_t=\log K_t\)。标记 \(P=P(x)\in[0,1]\) 只读时刻 0 的完整空间片。令 \(1\le g<L/2,\ 0<a<L/4\) 为整步。在 \(L\) 圆上截下长 \(g\) 的空弧 \([0,g]\)，保留另一条长弧。只在长弧靠近两个端点的内侧各读宽 \(a\) 的路径，第二份按时间镜像拉回第一份坐标。可以加各自的独立种子。读数记为 \(X,Y\)，用同一个有界实正定核 \(f(X,Y)\)。先取有限实 Gram 和，允许一致极限。\(E_g\) 表示这种读法，\(E_*\) 则改用长度 \(L/2\) 的空弧，全部读数仍在对应另一条弧内。则有
\[
 \boxed{\quad
      \frac{\operatorname{Tr}(P T^{2g})}{K_L}\ E_* f^2
                      \ \ge\ (E_g[P f])^2 .
      \quad}                                                        \tag{35}
\]
与[原 COLLISION (C1)](../../2026-12-13/physical-renorm91/COLLISION.md) 相比，这里没有 \(a/L\) 乘上核上确界的误差项，且标记不必是平移对称的。

证明。令 \(x,y\) 是空弧两端，用 \(B_{y,x}\) 表示给定这两个端点的长弧真桥。直接按积 Haar 写
\[
   K_L E_g[P f]
     =\int P(x)T^g(x,y)T^{L-g}(y,x)\,B_{y,x}[f]\,dx\,dy .
\]
Cauchy–Schwarz、\(P^2\le P\) 及桥 Jensen 给平方的上端
\[
 \operatorname{Tr}(P T^{2g})\cdot
       \int T^{L-g}(y,x)^2\, B_{y,x}[f^2]\,dx\,dy .
\]
将 \(f^2=\sum_j h_j(X)h_j(Y)\)，仍为正定核。以 \(A_j\) 为宽 \(a\) 的弧核插入 \(h_j\)，镜像对应伴随。第二项恰为
\[
 \sum_j\operatorname{Tr}
      \big[A_j T^{L-g-2a}A_j^* T^{L-g}\big]
 \le\sum_j\operatorname{Tr}
      \big[A_j T^{L/2-2a}A_j^* T^{L/2}\big]
       =K_L E_* f^2 .
\]
使用 \(0\le T\le I\) 的谱幂顺序两次。有限格的实镜像对所有电面、时间键及种子整体作反射。由一致极限再得 (35)。这里需要的两个核是**相同的读法且为镜像**，不能把任意有符号的两侧测试直接放进去。

## 2　固定小物理盒及一枚近乎不变的标记

固定原历史和一个原物理方盒 \(R^4\)，真实裸值 \(B_{N,p}+h\)，\(h\to+\infty\)。取
\[
      \ell=\log h,\qquad M=\lceil\ell^2\rceil,\qquad L=R d_N,
      \qquad g=\lfloor L/M\rfloor .
\]
本节允许同时发散，只须 \(N\ge j(h)\) 如 [SUFFIX](../../2026-12-13/physical-renorm91/SUFFIX.md)。对同一原片上的 \(P=P_{h,N}\in[0,1]\) 设
\[
  p= E_L P(U_0)>0,\qquad
       -\log p=o(M^3),\qquad
  \lim_{h\to\infty} M^{-3}
       \log E_L|P(U_0)-P(U_{L/2})|=-\infty .                      \tag{36}
\]
若差为零，用 \(\log0=-\infty\)。差和概率都在原方盒的普通热律下测。则
\[
 \boxed{\quad
  \liminf_{h\to\infty}
       M^{-3}\log\frac{\operatorname{Tr}(P T^{2g})}{K_L}
                     \ \ge\ \frac{D\pi^2}{360},\qquad
                           D=\dim_{\mathbb R}G .
       \quad}                                                       \tag{37}
\]
没有规定 \(P\) 是哪一个分支，单一格上可任意选择满足 (36) 的函数。条件中的两处都是充分要求。具体到固定频带时，只需要后一个误差低于该频带决定的固定指数率。

### 证明

固定 \(0<\alpha<\Lambda\)，取 \( \alpha M\le |k|\le\Lambda M\) 的非零空间频格，每对正负取一个。每份有两个横向磁极化、实虚两份和 \(D\) 个颜色。总实维
\[
 B=2D\#\{k\in\mathbb Z^3:\alpha M\le |k|\le\Lambda M\}\asymp M^3.
\]
记各实坐标的理想相关系数 \(\rho_j=e^{-2\pi|k|/M}\le \rho_*<1\)。对每侧标准实高斯、相同坐标相关为 \(\rho_j\) 的联合律记 \(\gamma_\rho\)，两侧独立记 \(\gamma_0\)。置
\[
    L_\rho(x,y)=\frac{d\gamma_\rho}{d\gamma_0},
          \qquad {\cal J}=\prod_{j=1}^B(1-\rho_j^2)^{-1}.
\]
按 [COLLISION §3](../../2026-12-13/physical-renorm91/COLLISION.md)，
\(E_{\gamma_0}L_\rho^2={\cal J}\)，归一化的 \(L_\rho^2\,d\gamma_0/{\cal J}\) 具有一致有界且可逆的高斯协方差。取 \(b_0\) 只依赖 \(\rho_*\) 且充分大，使此倾斜律在 \(|x|,|y|\le b_0\sqrt B/2\) 有至少 \(1/2\) 质量。取连续径向函数 \(\psi\) 在 \(b_0\sqrt B\) 内为一，\(2b_0\sqrt B\) 外为零，中间在零一之间。用实正定检验
\[
    f(x,y)=\psi(x)\psi(y)\int_{O(D)} L_\rho(x,Oy)\,dO .             \tag{38}
\]
同一个 \(O\) 作用于全部颜色块。交叉指数为正权内积的指数，按次数展开给 Gram 和，组平均为正交投影，在截断支集上一致收敛。它对两端独立颜色旋转不变，\(\|f\|_\infty\le e^{C_{\alpha,\Lambda} B}\)。

[全图横向读数 (45)](TRANSVERSE.md) 给定任意固定的空间边缘损失参数 \(0<\delta<1/10\) 后，以 \(d=L/n\) 写中间层步长，用 \(G=d\lceil n/M\rceil\) 作为空弧长。在长弧两端内侧各一张中间片上给出一对实际 \(B\) 维报告，满足
\[
 \begin{aligned}
    E_* f^2 &\le {\cal J}\,e^{o(B)},\\
    E_G[P(U_{L/2}) f]&\ge
               p\,{\cal J}\,e^{-C_{\alpha,\Lambda}\delta B-o(B)} .
 \end{aligned}                                                     \tag{39}
\]
第二式使用的是距离两份读数都远的原标记。该页的 \(o(B)\) 容许依赖固定 \(\delta,\alpha,\Lambda\)。由 (36) 和 \(f\) 的上端，可把第二式的 \(P(U_{L/2})\) 改为 \(P(U_0)\)，最多再损失固定倍数。按空弧长 \(G\) 代回 (35)，再用 \(G\ge g\) 给出的 \(\operatorname{Tr}(P T^{2g})\ge\operatorname{Tr}(P T^{2G})\)，得到
\[
     \log\frac{\operatorname{Tr}(P T^{2g})}{K_L}
             \ge \log {\cal J}+2\log p
                     -2 C_{\alpha,\Lambda}\delta B-o(B).
\]
除以 \(M^3\)，先让 \(h\) 趋无限，再令 \(\delta\downarrow0\)，最后扩大频带。由
\[
   2D\int_{\mathbb R^3}-\log(1-e^{-4\pi|z|})\,d^3z
          =2D\frac{8\pi}{(4\pi)^3}\sum_{j\ge1}j^{-4}
          =\frac{D\pi^2}{360}
\]
得 (37)。若仅保留标记最初的 \(p\) 下端，不能在上式擅自丢弃 \(2\log p\)。

## 3　回到正时间积分核的每个分支

现在每个 \(h\) 先固定，再使 \(N\to\infty\)。取同一空间 \(R^3\) 和该 \(h\) 的普通正核表示，如[第 89 轮 COMPONENTS §§2–3](../../2026-12-13/physical-real89/COMPONENTS.md)，必须由这条原格列的特征坐标提取得到。它含对应的原片坐标概率及 (U3) 的核。记 \(C_h\) 为其任意非空正分支或分支的并，允许随 \(h\) 选择。取
\[
 K_{C,h}(r)=\operatorname{Tr}\big(1_{C_h} e^{-rR{\cal H}_h}\big),
             \qquad K_h(r)=\operatorname{Tr}e^{-rR{\cal H}_h};
\]
\(\mathcal H_h\) 只减全体首能。这里的 \(r\) 是相对原方盒的时长。若
\[
               -\log[K_{C,h}(1)/K_h(1)]=o(M^3),                   \tag{40}
\]
则
\[
 \boxed{\qquad
       \log K_{C,h}(2/M) \sim \frac{D\pi^2}{360} M^3 .
       \qquad}                                                     \tag{41}
\]
特别，此式适用于首能以 \(R^{-1}\) 为单位是 \(o(M^3)\) 的任意正分支，因为 \(S_h(1)=O(\ell+\log\ell)\)。分支内部另减本分支的首能时，修正 \(o(M^2)\)，不变首系数。

**标记回传。** 对每个固定 \(h\)，(U3) 的核在不同分支之间恒零。将 \(1_{C_h}\) 用有限特征坐标的连续 \([0,1]\) 函数在普通 \(r=1,2/M\) 两个热边缘下同时逼近。可先用概率测度的正则性在紧坐标空间上选连续函数，再作柱函数逼近。把这个函数按相同坐标读回原片。该页统一核尾和弱收敛给其在两只圆的平均和在 \(r=1\) 圆两张对径片上之差绝对值的平均均收敛。零算子位置在所有热边缘下都没有质量。因此可按每个固定 \(h\) 先选足够精细的柱函数，再取足够深的原格，使后一个误差至多 \(e^{-M^5}\)，两个标记迹也各达到任意给定的相对误差。这里 \(2g/L\to2/M\)，\(M\) 在本次取限固定，且两个真实迹都严格正。对任意 \(h\to\infty\) 的序列作这样的对角选取，(36)、(37) 即给下端。上端由 \(K_{C,h}\le K_h\) 和 [UNIFORM (T9)](../../2026-12-13/physical-renorm91/UNIFORM.md)，物理比率 \(W=(M/2)^3\)，共同零模项 \(O(\ell+\log\ell)=o(M^3)\)。

**适用界。** 普通谱的尺度律把这些截面的能量整体换算到越来越小的物理空间 \(u^3\)，\(u\) 与 \(Re^{-h/c_G}\) 只差固定锚点因子。没有断言不同正核实现的分支划分必然相同。已证 (41) 只适用于上述真实片坐标提取得到的分支。从一张纯谱表中任选若干编号并不一定能作此标记。

### 否证例与缺口

在 [FORK (1)](FORK.md) 的独立光子实现中，光子在方盒上占的权为 \(H^{-D/2}(\log H)^{-\mathbf1_{D=3}}\) 的常数倍，\(H=\log(1/u)\)。其内部首能距全体首能在小方盒上有界，按该文 (3) 或 R91 的三空间短边公式即得。其 \(2/M\) 时长热迹对数则只有 \((\pi^2/360+o(1))M^3\)，见 [BLOCKS (4)](../physical-ir100/BLOCKS.md) 的高频积与有限谐通量和。这直接违反 (41)。因此在原 Wilson 正核分支中，不能有这份完整的、从所有小盒一路保持一色系数的分支。该排除不要求在收缩到一点的区域看到标签，和 [GERM (32)](GERM.md) 的物理条件不同。

这也界定了剩余问题。如果同一分支在 \(u\downarrow0\) 的短时仍带全 \(D\) 色密度，随后在 \(u\to\infty\) 的固定形状只剩较少的无质量自由度，(41) 并不产生矛盾。本文没有取得第 102 轮或第 104 轮的无界冷端上端。

