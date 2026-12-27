# 稀疏转移上的逐时刻标记还能恢复什么

2026-12-17，TD181–190。沿 [TD146–155](ROUTES.md) 的全部前提。下文 \(P_{\rm obs}\) 指真实双份路径，或单份确定性试验线。\(P_{\rm ref}\) 是相应独立辅助扩散路径的联合律。两边都在各自路径上读出同样定义的路线 \(\mathbf a\)。所有期望只指这两种原始路径律。证明中的有限染色用于平均不等式，实际动力学未增加随机步。

## 1　实作用的窗可只放宽任意固定比例

固定两个观察位置 \(i<j\)，给每条路线任取实值 Borel 读数 \(F_{\mathbf a}(X_i),G_{\mathbf a}(X_j)\)，至多 \(k\) 个任意实中心 \(d_{\mathbf a,l}\) 和一个共同半宽 \(r_{\mathbf a}>0\)。给 \(t\ge1\)，记
\[
 \mathcal B(t)=\big\{
       \min_{1\le l\le k}|G_{\mathbf a}(X_j)-F_{\mathbf a}(X_i)-d_{\mathbf a,l}|
                                  > t r_{\mathbf a}\big\}.
 \tag{TD181}
\]
任意固定 \(\delta,\epsilon>0\) 有一致的有限常数
\[
 \boxed{\quad P_{\rm obs}(\mathcal B(1+\delta))
    \le\epsilon+C_{\epsilon,\delta,k,q}\,P_{\rm ref}(\mathcal B(1)).
       \quad}\tag{TD182}
\]
即使 \(F,G\) 的绝对值与 \(r\) 之比没有上端，这个结论也成立。

**证明。** 各条路线按宽 \(\delta r/2\) 把实轴分成半开小格。每格取独立公平位。事件要求 \(F\) 所在格为一，而所有与
\([G-d_l-r,G-d_l+r]\) 中至少一个相遇的小格都为零。这对给定的位表是 TD147 或 TD155 的单一矩形。给 \(G\) 后要求零位的总数至多
\(D=k(2+\lceil4/\delta\rceil)\)。在 \(\mathcal B(1+\delta)\) 上 \(F\) 所在格不在这批格中，故位平均命中概率至少 \(2^{-1-D}\)。在 \(\mathcal B(1)\) 的补集上则绝不命中。对矩形上端积分并把原误差取作 \(\epsilon 2^{-1-D}\) 得证。每个端点只读固定有限个位，亦可先把值域截于紧区间再放开。

沿 [TD162](RESONANCE.md) 的条件，取第一侧 \(F=Y(U_0),G=Y(U_m)\)，第二侧同样做。两份实际保和，故对每个 \(\delta>0\)
\[
 \begin{split}
 &P_{\rm obs}\{|Y(U_m)-Y(U_0)-a_{jk}|>(1+\delta)b\}
                                      \longrightarrow0,\\
 &\sum_{|a_{jk}+a_{lr}|>2(1+\delta)b}\pi_{jl;kr}
                                      \longrightarrow0 .
 \end{split}\tag{TD183}
\]
第一行中 \(j,k\) 为该侧实际首末号。两行都比仅根据首末平衡边缘配对更细。若改为单份试验线，从 \(0\) 到 \(1\) 的作用增量也服从第一行。若有固定个中心，实际转移仍须落在相应放宽后的窗并中。TD157 的用途与此不同，它还可检验根本没有选择出任何窄中心时，增量和是否避开零附近且只占有限个非零量级。

## 2　有限次读数的高维线性组合

对每条路线和每个时刻任取向量值 Borel 读数 \(f_{\mathbf a,i}(X_i)\)，只需同一条路线各时刻共用一个有限维实内积空间，维数可以随层增长。记
\[
               Z=\sum_{i=0}^{q} f_{\mathbf a,i}(X_i).
               \tag{TD184}
\]
可以先将读数除以路线依赖的任意正尺度。任意固定 \(\epsilon>0\) 有
\[
 \boxed{\qquad P_{\rm obs}\{|Z|\ge1\}
       \le\epsilon+C_{\epsilon,q}\,E_{\rm ref}\min(1,|Z|^2).
       \qquad}\tag{TD185}
\]
常数与维数、各项大小均无关。它允许单次读数由两份合算，允许首末读数各自很大而差很小，也允许检验有限次观测的高阶时间差。

在每条路线的向量空间中取标准实高斯 \(g\)，令 \(S_i=\langle g,f_{\mathbf a,i}\rangle\) 模 \(2\pi\)。统一分成宽不超过 \(1/(50(q+1))\) 的弧，记 \(\tilde S_i\) 为所在弧的代表。则
\[
   E_g(1-\cos\langle g,Z\rangle)=1-e^{-|Z|^2/2},\quad
   \left|\cos\langle g,Z\rangle-\cos\sum_i\tilde S_i\right|\le1/50 .
   \tag{TD186}
\]
取 \(1-\cos\sum_i\tilde S_i\ge1/5\) 的弧组合。若 \(|Z|\ge1\)，未取整量均值至少 \(1-e^{-1/2}>3/8\)，最大二。未命中时该量至多 \(11/50\)，故命中概率至少 \(1/16\)。命中时未取整量至少 \(9/50\)，所以命中概率又至多 \(6\min(1,|Z|^2)\)。固定各条路线的 \(g\) 后，所用事件是固定有限个柱集的并，套 TD147 或 TD155 并平均即得 TD185。分弧须先于实际路径观察，不用对原场高斯化。

特别，沿参考律 \(Z\) 依概率趋零，沿观察律也趋零。若 \(|Z|\) 在参考律下紧，则在观察律下也紧，先对 \(Z/R\) 用 TD185，再把 \(R\) 送大。它不给原二阶矩的一致可积性。

## 3　一个可以直接排除的转移形状

假设单份在首末真转移上有某些事前读数 \(D_{jk}\in\mathbb R\)，尺度 \(b>0\) 可依层，满足
\[
        (Y(U_m)-Y(U_0)-D_{jk})/b\longrightarrow0
                        \quad\text{依参考概率} .
                        \tag{TD187}
\]
本节 \(D_{jk}\) 是实数，与 TD156 的概率测度另记。可按时间反演取 \(D_{kj}=-D_{jk},D_{jj}=0\)，因为正反误差的半和仍趋零。则对实际双份路径
\[
             (D_{jk}+D_{lr})/b\longrightarrow0
                              \quad\text{依概率} .
                              \tag{TD188}
\]
用 TD185 对每一侧并用精确保和。任意固定的 \(s>0\)，TD131 进一步给
\[
 \begin{split}
 \Pr_{\rm obs}\{j\ne k\}
 &\le 2\epsilon+o(1)+
 C_\epsilon\underbrace{\sum_{j\ne k,l,r}
 w_{jk} w_{lr}{\bf1}_{|D_{jk}+D_{lr}|\le s b}}_{\mathcal C(s)} .
 \end{split}\tag{TD189}
\]
因此若真实独立扩散的条件转移值满足
\[
                      \lim_{s\downarrow0}\limsup \mathcal C(s)=0,
                      \qquad\text{则}\qquad
                                    \mathcal L_m\to0 .
                      \tag{TD190}
\]
\(C_\epsilon\) 在 TD131 中对全部四号关系共同，故可先令 \(s\downarrow0\)，再令 \(\epsilon\downarrow0\)。例如改号边的 \(D_{jk}/b\) 以 \(w_{jk}\) 计的任一长 \(2s\) 区间最大质量在上述限序下趋零，就已足够。在 TD189 的有限上端中须计入同号伙伴 \(l=r\)。若只判别 TD190 的双重极限，可作加强。记 \(\nu=\sum_{j\ne k}w_{jk}\delta_{D_{jk}/b}\) 及 \(Q(s)=\sup_x\nu([x,x+s])\)，用下标 2 表示仅保留双改号，则
\[
 Q(s)^2\le {\cal C}_2(s)\le {\cal C}(s)\le Q(2s).
\]
第一步由平稳可逆性给 \(\nu\) 关于零对称，同时取区间和其反向区间。末步先固定伙伴，再对第一份求和。因而极限检验等价于改号增量无集中原子，也等价于单查双改号项。这一排除条件与 TD165 的固定下降条件不能在同一条合乎前提的历史上同时出现。
