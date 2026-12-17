# 十月方体上的对片互信息与同一裸作用的双倍热圆

## 1　上端与量词

取十月独立构造的同一个 \(\mathrm{fundedRun}(h_G,h_\kappa)\)。这里 \(G\) 是原忠实酉矩阵群，\(h_G\) 为原 \(G.\mathrm{Simple}\)，\(\kappa>0\) 是预定的核惩罚系数。用该 run 的 family.path、原嵌入和概率 Haar。[INPUT](INPUT.md) 逐项列明此对象同时满足 \(\mathrm{Selected}\) 和 \(\mathrm{Poetry}\)，故也可对任何满足这两项的固定历史使用下述证明。\(SU(2)\) 的群几何见 [FILL](FILL.md) 的直接证明，其余群由同页的分支群处理接 [LIFT (1)](../physical-cone83/LIFT.md)。后文的常数容许依赖该群、嵌入、固定核和时钟。没有对物理大盒的混合、跨期的调参或粗格的谱作假设。

原四方体物理整边 \(R=\mathrm{period}(p)\)，格距 \(a_N=1/d_N\)，各轴格点数 \(n_N=R d_N\)。固定 \(N,p\) 后，**只用本方体的裸耦合** \(\beta_N=A.\beta(N,p,N)\)。记同一空间、同一 \(\beta_N\) 的周期 Wilson 配分对数为 \(F(t)\)，时间格点数 \(t d_N\) 取正整数。结论是对每个 \(\epsilon>0\) 有

\[
 0\le A_R:=S_2(R)=2F(R)-F(2R)\le C_\epsilon R^{3+\epsilon}
 \qquad\text{对所有 }p,N .                                      \tag{P1}
\]

特别是每个固定物理盒有一致上端，且 \(\sup_N A_R=o(R^4)\)。这给出 [PRESSURE](../relative-pressure61/PRESSURE.md) 末段所需的长时条件。本文不估较短周期 \(t<R\) 的 \(J_R(t)\)，也没有证明无限体积的隙。

更具体地，在同一方体上以十月原概率核生成链 \(X_N,\ldots,X_0\)，记 \(I(U:V)=D(P_{UV}\Vert P_U P_V)\)，取自然对数。令 \(b_j=\bar\beta+c_G\log d_j,\ x_j=b_j+\log(2R)\)。给定任意固定 \(K\ge1\)，若 \(b_m\ge b_*(K)\)、\(\log(2R)\le b_m^K,\ m\le N\)，可在物理时间 0 和 \(R/2\) 附近各取一个第 \(m\) 层带 \(C_m,D_m\)，满足
\[
 \begin{split}
 S_2(R)&\le 2I(X_m|_{C_m}:X_m|_{D_m})+C e^{-c x_m^2},\\
 \# C_m,\# D_m &\le C n_m^3 x_m^{66},\\
 I(X_m|_{C_m}:X_m|_{D_m})&\le C\,\min(\# C_m,\#D_m)\log(2+b_m).
 \end{split}                                                     \tag{P2}
\]
竖线表示取边坐标，带宽按该层格距计。带可按 \(R,m\) 预先放大到对所有 \(N\ge m\) 共用。\(X_m\) 的具体分布仍允许依赖 \(N,p\)。

## 2　相对的两片保留 Gauss

写 \(M\) 为半片空间磁作用的指数，\(K_e\) 为时间一层的乘积卷积，单边核为 \(e^{-\beta_N s(g h^{-1})}\)，其中 \(s\) 是原面价。\(P\) 为对所有空间站点规变的概率 Haar 平均。有限格上
\[
 T=P M K_e M P,\qquad e^{F(t)}=\operatorname{Tr} T^{t d_N}.
\]
逐层积分时间边即给出 \(P\)，它与另外两因子对易。核处处正且连续。单边为矩阵欧氏高斯的限制，故算子正，亦可把指数中的矩阵点积按张量幂展开。紧空间上连续正核由有限对角积分给迹类。Gauss 外的零本征值不贡献。取 \(\lambda=\|T\|\)，则
\[
 S(t):=\log\operatorname{Tr}(T/\lambda)^{td_N}
 \quad\text{满足}\quad 0\le S(R)\le S_2(R)\le2S(R).
\]
电卷积可带或不带单边归一，且 \(t\) 的任何共同线性费用均在 \(S_2\) 中消掉。周期无关的额外加法常数不会自动消掉，所以这里严格用原概率 Haar 及其原迹。

令 \(X,Y\) 为原方体上时间 0 和 \(R/2\) 两片的全部空间边，\(U=T^{n_N/2}/\sqrt{\operatorname{Tr}T^{n_N}}\)。切开两弧得联合密度 \(p(x,y)=U(x,y)^2\)。若边缘为 \(p_X,p_Y\)，则
\[
 \|U\|\ \ge\ \langle\sqrt{p_X},U\sqrt{p_Y}\rangle
 = E_p\sqrt{p_X p_Y/p}\ \ge\ e^{-I(X:Y)/2}.
\]
于是
\[
 S_2(R)=-\log\operatorname{Tr}U^4\le 2 I(X:Y).                     \tag{P3}
\]
这一步只需在单个 \(R^4\) 方体上做场估计。\(2R\) 长方体直接由同一转移的四次迹给出。同一计算还给 \(S(R)=-2\log\|U\|\le I(X:Y)\)。若只凭正算子和正核，不能把 (P3) 中的 2 直接改成 1。例如 \(U=\left(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\right)/\sqrt{34}\) 时，\(S_2=\log(1156/706)\)，而 \(I=(16/17)\log(32/17)+(1/17)\log(2/17)<S_2\)。

## 3　逐层换带

在 \(j\to j-1\) 写 \(X'=X_j,\ V=X_{j-1},\ x=x_j,\ H=\lceil x^{66}\rceil\)。在互离的两条时间带上读 \(A,B\)，读入牵涉的细胞及邻胞，随后各向时间两端增加 \(2H\) 个粗胞层，取所有这些起点的粗边，得 \(C,D\)。要求扩大后仍相隔 \(10H\) 个粗层以上。以下用字母兼指边集和坐标。关键是 [SWAP](SWAP.md) 证明的两项
\[
 I(A:B,D\mid C)+I(B:C\mid D)\le e^{-c x^2}.                       \tag{P4}
\]
两个条件信息都按真实粗场边缘平均。数据处理和链式法则给
\[
 \begin{split}
 I(A:B)&\le I(A,C:B,D)\\
       &= I(C:D)+ I(B:C\mid D)+ I(A:B,D\mid C).
 \end{split}
\]
这里没有逐层大于一的乘子，也不需要同时钉满两个带的外部。这个论证同样适用于相隔固定正物理距离的任意两个时间区间，起始时可读区间上的全部边。

由 \(3\le L_j=d_{j+1}/d_j\le\log b_j\) 得 \(x_{j+1}/x_j\to 1\) 一致于 \(p\)。从 \(N\) 层对片开始，所有增加的物理厚度至多
\[
 \sum_{j>m} C x_j^{66}/d_{j-1}\le C' x_m^{66}/d_m .
\]
在 \(x_m\le b_m+b_m^K\) 下该量趋零，故可满足每次的距离要求。\(x_{j+1}-x_j\ge c_G\log3>0\)，所以误差可求和。这给 (P2) 的首两行。

当 \(m<N\) 时，给定输入与标签后任意 \(\# C_m\) 个输出的条件密度不超过 \((C b_{m+1}^{\dim G/2})^{\# C_m}\)，见 [INPUT](INPUT.md)。给定其余输出后仍是同一上界的混合。对概率 Haar，\(I(C_m:D_m)\) 等于条件相对熵的平均减去边缘相对熵，故得末行。\(m=N\) 可用 Wilson 单边条件密度的同类界。在单边条件极小作用点半径 \(b_N^{-1/2}\) 的球内由一致 Hessian 上界只付常数，球的概率 Haar 下端为 \(c b_N^{-\dim G/2}\)。再逐边条件化即可。

最后，选 \(K>1\)，按 \(R\) 取满足两条件的最小 \(m\)。由 \(b_{m}-b_{m-1}=O(\log\log b_{m-1})\) 得 \(b_m=O_K(1+\log(2R)^{1/K})\)，故 \(d_m=R^{o(1)}\)。若 \(N<m\)，直接对原薄片用同一单边界，有 \(I(X:Y)\le C n_N^3\log(2+b_N)\)。总得 (P1)。

## 4　大盒损失的显式版本

在 (P2) 的充分条件中，还可把 \(\log(2R)\le b_m^K\) 换成
\[
                   \log x_m\le \tfrac12 M_m^{1/2},
     \qquad M_m=\exp((\log\log b_m)^2),
\]
并取一个与 \(R\) 无关的充分大 \(b_*\)。具体地，后续 \(j\ge m\) 仍有 \(\log x_j\le M_j^{1/2}\)，由 \(\log x_j\le\log2+\max(\log b_j,\log\log(2R))\) 即知。复查尺度依赖，取此较弱界时 \(n_j\le e^{Cx_j}\) 仍成立，\(\log x_j=o(b_j)\) 保证所有固定幂的 \(x_j\) 在该层都远小于 \(d_{j-1}\)。[CELLS (P18)](CELLS.md) 用到的连通子集计数只需 \(\log x_j=o(M_j)\)。其余截断与相对误差都用 \(x_j\) 自身的幂吸收体积，并未将这些幂放进好区的微分常数。

例如 \(Y=4+\log\log(2R)\)，\(B_R=\exp(\exp(\sqrt{2\log(4Y)}))\)。取 \(b_m\ge\max(B_R,b_*)\) 的首层。则 \(b_m=O(1+B_R)\)，\(M_m^{1/2}\ge4Y\)，上述充分条件在大 \(R\) 下成立。由 (P2) 得
\[
          \sup_N S_2(R)\le C R^3 e^{C B_R},\qquad
                 B_R=(\log R)^{o(1)} .
\]
第二式由 \(\log B_R=\exp(\sqrt{2\log(4Y)})=o(Y)\) 得到。仍保留随 \(R\) 增长的面积前因子。
