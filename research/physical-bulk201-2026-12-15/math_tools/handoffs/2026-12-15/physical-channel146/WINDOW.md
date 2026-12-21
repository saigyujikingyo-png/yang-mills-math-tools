# 逐名次取最差的窄窗，及期望版恰好多花的量

2026-12-16。承接 [AR31–35](../physical-array144/README.md)、[V21–24](../physical-visible144/README.md)、[SP28](../physical-split145/README.md)。跨层硬窗及期望版的失效警示由分析侧经 Neon 代转。这里独立复核，并给出期望亏损的阶和首项、可取到首项的连续正半群、以及对任意固定成功质量的一次性积分界。共享独立稿的六条标量检查已在本机通过，范围见[总入口](README.md)末节。以下关于逐名次量的证明自含，不依赖转报的枚举数。

## 1　谱的名次，无需跨层共同特征向量

取 AR22–23 的普通 S1 高秩支、同一裸历史和指定先后限。令 \(X\to\infty,\ L=\log X,\ M=\lceil2X\rceil,\ p=\lceil X\rceil\)。为避免与 \(p\) 混淆，记离散组号 \(G\) 的质量为 \(a_b\)，按质量非增排列，添零到 \(M\)。第 \(b\) 个质量正时 \(a_b\ge1/(2X)\)，如沿用只给号数的版本可改用 \(P\{-\log a_G>L+x\}\le3e^{-x}\)，不改结论。记 \(D_i\) 为全部指定层和法向上的往返算子，\(1=\lambda_{i,1}\ge\lambda_{i,2}\ge\cdots\ge0\) 为其谱，降序保重数。用 V11 的不变空间，不同 \(i\) 的底空间无须同构。令
\[
 t_{i,b}=X(1-\lambda_{i,b}),\quad t_b=\max_i t_{i,b},\quad
 r(t)=\#\{b\le M:t_b\le t\},\quad
 \Xi=\max_{1\le b\le M} b(1-t_b/X)^p .
                                                               \tag{NW1}
\]
由于每个窗均是名次的前缀，\(r(t)=\min(M,\min_i\#\{\lambda_{i,b}\ge1-t/X\})\)。且 \(1\le\Xi\le\Theta_*\)，这里 \(\Theta_*=\min_i\sum_{b\le M}\lambda_{i,b}^p\)。选择最差的 \(i\) 可随名次变化。

AR32 对每个 \(i\) 有概率单纯形函数向量 \(v\)，\(w_b=\|v_b\|^2,\ \pi_b=E v_b\)，并有
\[
 \sum_b\langle v_b,X(I-D_i)v_b\rangle\le C_0,\qquad
 \sum_b|w_b-a_b|\le\Delta_0,\quad
 \Delta_0=O(X^{-1/2}+k/X+H X^{-\zeta})=o(1/L).
\]
误差一致而函数可以不同。\(H\) 为固定多对数，\(k\asymp X^\alpha,\ 0<\zeta<\min(\alpha,1-\alpha),\ 0<\alpha<1\)。以 \(F e_b=v_b\)，\(A=FF^*\)。有
\[
   0\preceq F^*F\preceq{\rm diag}(\pi_b),\qquad
   \sum_b|\pi_b-a_b|\le 2\Delta_0 .
\]
第一式用单纯形逐点 Jensen，第二式用 \(w_b\le\pi_b,\ \sum\pi_b=1\)。由极小极大，\(A\) 前 \(M\) 个特征值 \(\mu_b\) 满足 \(\mu_b\le\pi_b^\downarrow\)，且缺量和为 \(1-\sum w_b\le\Delta_0\)。于是
\[
             \sum_{b=1}^M |a_b-\mu_b|\le3\Delta_0=\Delta .
\]
下文只用 \(L\Delta=o(1)\)。

令 \(B=X(I-D_i)\wedge tI\) 表示谱截断。按 \(A\) 的嵌套前缀投影分部求和，每个秩 \(j\) 投影与 \(B\) 的迹至少为最小 \(j\) 个谱值之和。故同时对一切 \(i,t>0\)，
\[
 \boxed{\quad
    \sum_b a_b\min(t_{i,b},t)\le C_0+t\Delta,\qquad
    \Pr\{t_G>t\}\le C_0/t+\Delta .
 \quad}                                                         \tag{NW2}
\]
第二式取在 \(t\) 处使前缀最短的**一个** \(i\)，其尾部恰是并尾。不许直接把第一式中的 \(t_{i,b}\) 换成 \(t_b\)。

## 2　硬窗、名次和成功质量

对 \(0<t<X\) 及任意 \(u>0\)，有
\[
 \Pr\{-\log a_G>\log r(t)+u\}\le C_0/t+\Delta+e^{-u}.              \tag{NW3}
\]
前 \(r(t)\) 项中不足 \(e^{-u}/r(t)\) 的质量和至多 \(e^{-u}\)，余项用 NW2。由 \(\Xi\ge r(t)(1-t/X)^p\)，置
\(y(t)=-p\log(1-t/X)\)，有
\[
 \Pr\{-\log a_G>\log\Xi+y(t)+u\}\le C_0/t+\Delta+e^{-u}.           \tag{NW4}
\]
这两条在给定的全部层及方向上**同时**有效。没有乘层数。尤其 \((-\log a_G-\log\Xi)_+=O_{\Pr}(1)\)。

据此 [AR34](../physical-array144/README.md) 和 [SP28](../physical-split145/README.md) 保持原来的余项，\(\Theta_*\) 均可换成 \(\Xi\)。AR34 的选址项仍为 \(8s\log(N/s)\)。若整批联合分数至多 \(a_X N\) 的概率沿某列至少为固定 \(\rho>0\)，则在未换谱数的 AR20 或 SP28 上，取余项失败率小于 \(\rho/4\)。用 \(t>4C_0/\rho\)，在 \(C_0=0\) 时任取固定 \(t>0\)，再取 \(e^{-u}<\rho/4\)。由 NW3 事件有交，得到
\[
        r(t)\ge c_\rho X e^{-a_X},\qquad
        \Xi\ge c_{\rho,t} X e^{-a_X}.                             \tag{NW5}
\]
若用后文的 [无常数版](SIGNED.md)，还可将第一式的成功质量写成 \((\rho-C_0/t-o(1))_+\) 乘 \(X e^{-a_X-o(1)}\)，见该文。特别 \(a_X=O(1)\) 给**每一张表**有正比例的根落在 \(1-t/X\) 以上。\(t\) 固定不随 \(X\) 增长。

## 3　期望版恰好多花多少

由 NW4 可对照分析侧的警示。以自然对数计，在以上抽象假设下一致有
\[
          E(-\log a_G-\log\Xi)_+
                   \le C_0\log L+O_{C_0}(1)+o(1).                \tag{NW6}
\]
证明只需积分到 \(L+\log 2\)，若只用号数，此后的尾积分至多常数。取 \(z\ge16\)，\(u=2\log z\)，\(t=X[1-e^{-(z-u)/p}]\)，则
\[
 \frac1t\le\frac{p}{X(z-2\log z)}+\frac1X.
\]
用 \(1/(1-e^{-x})\le1+1/x\)。把 NW4 的右端积分，\(\int_{16}^\infty \log z\,dz/z^2<\infty\)，且 \(L\Delta=o(1)\)，即得 NW6。也可把 \(L\) 换成 \(1+(\log(2X/\Xi))_+\)。特别对期望而言，原先 \(\Theta_*\) 的常数损失无需修改。改用 \(\Xi\) 后要单独承担这项。

### 3.1　连续正可逆表达到 NW6 的首项

任意固定 \(C_0>0\)。取 \(X=2^{2J},\ J\to\infty\)，\(c_X=C_0-X^{-2}\)。固定充分大整数 \(j_*\ge1\) 使 \(C_0/(j_*\log2)<1/2\)。设有一枚大号，另在每级 \(j_*\le j\le J\) 有 \(2^j\) 枚等重小号，每枚质量
\[
   a^{(j)}=\frac1X\left\lfloor\frac{X c_X}{2^j j(j+1)\log2}\right\rfloor.
\]
余量全给大号。这些权可由 \(X\) 个均匀细号分组得到，一切小号最终非空。\(v_b=\mathbf1_{\{G=b\}}\) 给定同一份单片，故 \(w_b=\pi_b=a_b,\ \Delta=0\)。

令 \(\Pi\) 为均值投影，\(P_i\) 保留大号与前 \(j_*,\ldots,i\) 级的全部单号，把其余合成一格，\(i=j_*-1,\ldots,J-1\)。取
\[
     D_i^t=\Pi+e^{-t/X^3}(P_i-\Pi)
                 +e^{-t/X^3-t(i+1)\log2/X}(I-P_i)
                                   \qquad(t\ge0).               \tag{NW7}
\]
这是 \(I,P_i,\Pi\) 的凸组合，\(t>0\) 所有点对都有正权，且在共同的 \(L^2(a)\) 自伴，具有严格正的实时间半群。令两片条件核为 \(D_i^{1/2}\)，往返即 \(D_i\)。按每号的指示测试，非恒部分的缩小损失至多 \(X^{-2}\)，合并尾额外损失至多
\[
            (i+1)\log2\sum_{j>i}2^j a^{(j)}\le c_X .
\]
这里已乘 \(X\)，正好是 AR32。表的总维数至多 \(2^{J+1}\)，而 \({\rm rank}\,P_i=2+2^{i+1}-2^{j_*}\le 2^{i+1}\)。因此对 \(2^{i+1}<b\le 2^{i+2}\) 取第 \(i\) 张表，\(b(\min\lambda_{i,b})^X\le2\)。前 \(2^{j_*}\) 项直接以名次上界，故 \(1\le\Xi\le2^{j_*}\)。若需要更多指定表，可重复这些表，仍不改变数字。

反过来，
\[
 \begin{split}
 E(-\log a_G-\log\Xi)_+
   &\ge\sum_{j=j_*}^J 2^j a^{(j)}\, j\log2-\log\Xi\\
   &\ge c_X\sum_{j=j_*}^J\frac1{j+1}
           -\frac{\log2}{X}\sum_{j=j_*}^J j2^j-j_*\log2
      = C_0\log L-O_{C_0}(1).                                    \tag{NW8}
 \end{split}
\]
故在 AR32 及这些正半群公理下，NW6 的 \(\log\log X\) 主项不能去掉。所有 \(D_i\) 甚至互相交换。相反，若直接有 \(\sum_b a_b t_b\le C_0\)，可取每名自己的 \(t_b\)，得到 \(O_{C_0}(1)\)。例如 \(t_b\le X/2\) 时 \(y(t_b)\le 2pt_b/X\)，用 \(a_b b\le1\) 的反向损失须另付。准确地，\(\sum_b a_b(-\log(a_b b))\) 可能发散，故这里改用尾积分，按 NW4 的证明取 \(u=2\log z\)。当 \(z\ge16\) 且 \(z\le L+\log2\)，所需 \(t\ge z/4\)，直接积分 \(\Pr(t_G>z/4)\) 给 \(4C_0\)，不需对 \(-\log(a_b b)\) 假设。此为额外前提。

NW7 给定的是不同实验的两片表及往返，未说明它们能同时实现于 Wilson 换轴、同一物理历史的普通圆。它推翻的是只由 AR32 与逐表正性得到的常数期望版，不推翻 NW2–5。
