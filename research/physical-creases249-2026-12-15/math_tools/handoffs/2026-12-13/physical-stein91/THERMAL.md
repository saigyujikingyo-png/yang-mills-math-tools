# 用靠近对径的普通锚片支付细层信息

本页针对十月固定历史的原格。第 1 节只用正转移。第 2、3 节接第 84 轮的纸面估计，所用假设和文献见 [SOURCES](SOURCES.md)。这里的量始终是真正的 Wilson 普通迹，含完整 Gauss 和全部重数。后续的 [两份原场](COUPLING.md) 给右边的一个上端。

## 1　信息中的平均能量余量

固定有限格，时间格距 \(a\)，普通整圆长 \(s=2u\) 为偶数步。在同一空间和同一裸作用令
\[
 K_v=(T/\|T\|)^{v/a},\quad Z_v=\operatorname{Tr}K_v,\quad S_v=\log Z_v,
 \quad E_s=-S'_s,\quad H_s=S_s+sE_s .
\]
这里 \(E_s\) 是物理热平均能量，单根能量另记 \(\varepsilon_i\ge0\)。给两个原始空间整片 \(X_l,Y\)，格时距 \(l\)。当 \(a\le d\le u-a\) 也是整步时，有
\[
 \boxed{\displaystyle I(X_{u-d}:Y)\ \ge\
 S_s+\frac{d}{2a}\,[S_s-S_{s+2a}]
 \ \ge\ S_s+d E_s-a d\sup_{[s,s+2a]}S'' .}                  \tag{1}
\]
上端中不需要测量 \(s+2a\) 这只圆。这个长度用来证明余量，并只在**固定物理盒**内送 \(a\to0\)。例如
\[
 0\le S''_v\le\sum_i\varepsilon_i^2 e^{-s\varepsilon_i}
            \le(4/(es))^2 Z_{s/2}\qquad(v\ge s).
\]
对原盒由 [第 84 轮 (V5)](../../2026-12-12/physical-axis84/AREA.md) 该上端在固定 \(R,s\) 上与细化无关。没有对 \(R\) 作一致的 \(O(a)\) 声明。

证明。各核相对概率 Haar。置 \(\pi(x)=K_s(x,x)/Z_s\)，
\[
 p_v(x,y)=K_v(x,y)K_{s-v}(x,y)/Z_s,\qquad
 h_v=E_{p_v}\log\frac{K_v(x,y)}{\sqrt{\pi(x)\pi(y)}} .
\]
对整步 \(0<v<s\) 有 \(h_v\ge S_s\)，因 \(h_v-S_s\) 是 \(p_v\) 对质量至多一的 \(\sqrt{\pi(x)\pi(y)} K_{s-v}(x,y)\) 的相对熵。且
\(I(X_v:Y)=h_v+h_{s-v}-S_s\)。沿 [DROP (A37)](../../2026-12-12/physical-audit84/DROP.md) 的开弧比较，
\[
 h_v-h_{v+a}=I(X_0:X_v\mid X_{v+a})+h_{s-a}-S_s .
\]
条件信息按反射平移等于 \(I(X_0:X_v\mid X_{-a})\)，钉住 \(X_{-a}\) 后余弧是开链，故随 \(v\) 不增。这给出 \(h\) 的离散凸性。再取相反方向的单步界
\[
 h_{u-a}-h_{u+a}
    = S_s-S_{s+2a}
      +D\left(p_{u-a}\ \big\Vert\ K_{u+a}(x,y)^2/Z_{s+2a}\right) .
\]
分母里的平方为逐点平方。凸性给
\(h_{u-d}-h_u\ge d(h_{u-a}-h_{u+a})/(2a)\)。
用 \(h_u,h_{u+d}\ge S_s\) 即证 (1)。最后一步只在谱函数 \(S\) 上用 Taylor 公式。

## 2　保留弧延拓的相对熵原值

空间为原长 \(R^3\)，不作空间改接。固定同一 \(N,p\)，用其 \(\beta(N,p,N)\) 只将时间改为 \(s\in4\mathbb N,\ 4\le s\le R\)。取 \(Y\) 在 0，左锚 \(X=X_{s/2-1}\)。这里的 1 是一单位**物理时间**。采用 [第 84 轮 (B5)–(B10)](../../2026-12-12/physical-axis84/RECURSION.md) 和 [固定层版 (V1)](../../2026-12-12/physical-axis84/AREA.md)，其中 \(x_j=b_j=\bar\beta+c_G\log d_j\)，
\(\lambda_j=1/d_{\lfloor j/2\rfloor}\)。
第 \(j\) 层 \(B_j\) 取 (B6) 在 0 的带，顶层 \(B_N=Y\)。在临界层 \(k<N\)，令 \(C\) 是包含 \(B_k\) 的第 \(k\) 层矩形带。取所有 \(k\) 格时刻 \(-h_0,\ldots,h_0+1\) 及其间全部空间边、时间边，其中
\[
 h_0=\Big\lceil d_k\sum_{j=k+1}^N\lceil b_j^{300}\rceil/d_{j-1}\Big\rceil .
\]
于是 \(h=2h_0+2\le C_0(1+b_k)^{301}\) 个空间层，全部读取和各自随机输入锥都与 \(X\) 分离，只须 \(k\) 大于一个固定下端。用更大的、与 \(N\) 无关的这个阶的带也可以。没有在短圆上假设未知的粗作用或粗层 Markov 性。

[弧延拓 (B1)](../../2026-12-12/physical-axis84/BRIDGE.md) 给每层所用延拓律 \(\nu_j\) 的原值
\[
 D(\nu_j\Vert P_R)\le S_R-S_s+(R-s)E_s\le R E_s .               \tag{2}
\]
写 \(P_R\) 时指同参数时间为 \(R\) 的原方体。注意这里只在 \(s\le R\) 使用此式。省掉 \(S_s\) 后的另一粗界 \((R/s)H_s\) 在这里没有必要。对 \(R/(2\lambda_j)\) 条弧一起用 (V1)，再按弧数除回去，故 (B8) 右边可取
\[
         D_j=2 b_j^A\lambda_j E_s+
                   C_1 R^3\lambda_j e^{-c_1 b_j^2}.
\]
\(A,C_1,c_1>0\) 沿用原纸面估计，可增大 \(A\) 吸收固定系数。(B9) 给
\[
 I(X:Y)\le I(X:C)+\alpha_k E_s + C_2 R^3 e^{-c_2 b_k^2},
 \qquad \alpha_k=2\sum_{j>k}3^{j-k-1} b_j^A\lambda_j\longrightarrow0.       \tag{3}
\]
这里只用 (B10) 的链式法则，锚可换成 \(X\) 因其距 0 至少一单位，始终在每层允许的外部。增大 \(C\) 只增大右边。尾项由 \(b_{j+1}-b_j\ge c_G\log3\) 求和。
对首项，\(b_j=O(j^2)\)，且 \(L_i=d_{i+1}/d_i\to\infty\)，故 \(\lambda_j\) 比任一固定指数快。以上并未估计 \(I(X:Y\mid C)\) 本身。由于 \(C\) 含两臂，不能假定给定 \(Y\) 后它同 \(X\) 独立。

由 (1) 取 \(d=1\)，取 \(k\) 大到 \(\alpha_k\le1\)，直接得到
\[
 \boxed{\displaystyle S_s \le I(X:C)+C_2R^3 e^{-c_2 b_k^2}
                                      +o_{R,s}(1).}               \tag{4}
\]
右端第一项只是一只普通短圆上，原整片与一条噪声带的真实互信息。若改成任意固定的正物理距离 \(d\)，取最近的合法整步并使 \(\alpha_k<d/2\) 即可。借用的 (V1) 常数只关乎一项和 \(E_s\) 一起吸收的费用及超指数尾。公式 (4) 不要求短圆锚点的时间半长再减去固定比例。例如果保持 \(s/2\) 不动，(1) 的平均能量余量会消失。

## 3　原物理极限上的判据

给定 \(s=s_R\in4\mathbb N,\ s_R\to\infty,\ s_R\le R/2\)，或先令 \(s\) 固定取两层极限，再让 \(s\) 趋于无穷。取 \(k=k(s)\) 是高于固定下端且
\[
 b_k\ge\sqrt{s}\log(2+s)
\]
的首层。由 \(b_{i+1}-b_i\le c_G\log\log b_i\)，有 \(b_{k+1}=O(\sqrt{s}\log(2+s))\)，\(d_k=\exp(o(s))\)。带图正边数
\(M=(4h-1)(R d_k)^3=R^3\exp(o(s))\)。
固定盒的细化均取 \(N>k\)。设在相同细格得到确定的 \(I(X:C)\le A_{R,N}\)，可对各格使用不同的算法。
[原相回传 (7)–(9)](../../2026-12-12/physical-cone83/CONE.md) 在这里给出
\[
 \Delta_\xi\ \ge\
 \limsup_{R\to\infty}
 \frac1{s_R}\log
 \frac1{\,\liminf_N A_{R,N}/R^3\,}                               \tag{5}
\]
对每个指定支撑相成立。先定 \(s\) 的版本，分母用
\(\liminf_R\liminf_N A_{R,N}(s)/R^3\)，外层沿 \(s\) 求对数速率。零数对应 \(+\infty\)。原因是 \(J_R(s)\le S_s\)，(4) 的最后一项先消失，第二项在面积归一后小于任意固定指数。若任一相在 \((0,g)\) 有非零谱，每个足够大的盒再每个足够细的格都有 \(J_R(s)\ge c_g R^3 e^{-g s}\)。两种限序都保留了同一提取。

特别 \(s_R\sim C\log R\) 时，只需 \(A_{R,N}/M\) 沿上述限序有 \(R^{-\delta+o(1)}\) 上端，任意 \(\delta>0\) 就给共同下端 \(\delta/C\)。这里允许整个普通热迹有 \(\exp(R^{3-\delta+o(1)})\) 的量级。常数随 \(s_R\) 的依赖已在 \(M\) 和带宽中计入。尚无原动力学的这项下降估计。

