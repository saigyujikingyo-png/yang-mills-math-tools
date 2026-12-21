# 单份报告替换与原圆的散度配对

2026-12-17。取 [CT1–2](../physical-contact176/INPUT.md) 的四维基本表示 \(SU(2)\) Wilson 普通 S1 无界支，原历史、原尾、实际正核及指定相保持不变。取 \(c=O(1)\)，不要求 CT3。令 \(X\to\infty,\ \ell=\log X,\ v_0=XL^2\ell,\ M=X+O(1)\)，原号 \(A\) 的概率为 \(p_j\)。平稳辅助扩散 \(U_v\) 与物理传递时间分开。对 [CT30](../physical-contact176/PAIR.md) 的同一原报告 \(C\)，令
\[
 w_{jk}(v)=\Pr(A(U_0)=j,A(U_v)=k),\quad
 \mu_j={\cal L}(C\mid A=j),\quad d(j,k)=\|\sqrt{\mu_j}-\sqrt{\mu_k}\|_2 .
\]
取共同控制测度 \(\nu=\sum_jp_j\mu_j\)。用时间带与 \(k_0\) 张横壁的交，半宽 \(w\)，要求
\[
 D_*=\log\frac{\lfloor L/64\rfloor}{\max(1,w)}>0,\qquad
                   k_0\ell/D_*\to0 .                         \tag{PU1}
\]
可读该支撑上所有原边。所有阈值先固定，按原历史的参考外盒、相容细化、外盒及层限施用。以下陈述不要求上一轮的均值向量 \(E[\phi(C)\mid A=j]\) 能表示 \(d\)。

## 一　保留比较余量

固定 \(0<\eta<1/2,\ 0<\epsilon<1/8\)。用 [CT34–45](../physical-contact176/ISOLATE.md) 和 [CT56–57](../physical-contact176/VARIABLE.md)，取 \(n=8,m=1024\)，16 个读数区，每区 \(r=\lceil D\ell\rceil\) 份，\(D>10^6/\epsilon^2\) 固定。短组按 CT35 在选好 \(D,\eta\) 后取固定正宽。删去 \(H\le C_{\eta,D}X^\eta\) 个号，余集 \(J\)。用 CT42 的概率表 \(\zeta_j\)。对 \(j,k\in J\)，设
\[
 f_{jk}=\frac{d\zeta_k-d\zeta_j}{d\zeta_k+d\zeta_j},\qquad
 t_{jk}=(\zeta_k-\zeta_j)f_{jk}.
\]
共同零处分数取零。只比较 \(d(j,k)\ge\epsilon\) 的远对。充分晚时
\[
 |f_{jk}|\le1,\quad
 {\rm Var}_{\zeta_j}f_{jk}\le t_{jk},\quad
 t_{jk}\ge h^2(\zeta_j,\zeta_k)\ge\epsilon^2/4 .              \tag{PU2}
\]
在第 \(s\) 区用 \(r\) 次样本均值 \(\bar f_{s,jk}\)，取
\[
 b_{sj}=\max_{k:\ d(j,k)\ge\epsilon,\ k\in J}
          (\bar f_{s,jk}-\zeta_j f_{jk}-t_{jk}/3)_+,\qquad
 b_j=\text{这 16 个数中第 13 小的值},\quad b=\epsilon^2/64 .\tag{PU3}
\]
空集取零。给本区两端报同一 \(j\) 的主项记录律 \(\omega_j\)，有
\[
 \sup_{j\in J}\omega_j(b_{sj}>0)
 \le\sup_j\omega_j(N_j>0)+CM\exp[-13r\epsilon^2/49152]=o(1). \tag{PU4}
\]
确实，沿 CT43 用 \(\theta=1/64\) 得 \(1/192-17/4096=13/12288\)。CT41 的 \(N_j\) 事件每行只付一次。每个远对的输入之间可以很相关。计算只使用 CT43 的原短步估计。

若 \(b_{sj}<b\)，则 \(j\) 在本区严格胜过每个远对手，因为 \(b<t_{jk}/6\)。分类器在本区取首个对全部远对手不输中点比较的号，如无则任取固定号。故
\[
 \begin{gathered}
 b_{sj}<b\ \Longrightarrow\ d(j,\text{本区输出})<\epsilon,\\
 b_j,b_k<b\ \Longrightarrow\ d(j,k)<\epsilon,\qquad
 |\Delta b_j|\le 2/r\ \text{若只换一份原报告}.                \tag{PU5}
 \end{gathered}
\]
第二条用两组各 13 个区必有交集，第三条用最大值及顺序统计量对上确界范数的收缩。距离判别只在预先确定的表内做。

## 二　稀有事件须先按原核支付

沿 [TF1–7](../physical-transfer178/TRIM.md) 取上述分类器、半径 \(2\epsilon\) 与门槛 \((2+H)^{-1/8}\)，得到拥挤中心集 \(E\)，大小至多 \(C(2+H)^{5/4}\)。距 \(E\) 超过 \(4\epsilon\) 的号不拥挤。令 \({\cal G}\) 为有 13 个区输出落在某个不拥挤锚号的 \(2\epsilon\) 球且该锚号为其中一个输出的事件。沿 [CT46](../physical-contact176/MAJORITY.md) 的真实票 \(t_j^{\rm gate}\) 置 \(s_0=1-\sum_{j\in J}t_j^{\rm gate}\)。有
\[
 \{ \exists j\in J:\ b_j<b,\ d(j,E)>6\epsilon\}\subset{\cal G},
           \qquad E_\rho[s_0^2{\bf1}_{\cal G}]\le C/X .       \tag{PU6}
\]
第一步由 PU5。第二步与 [TF12](../physical-transfer178/CLUSTERS.md) 相同。若不同大组报异号，\(X_c\) 倍质量有界。若大组都报同一保留号，在 CT57 的例外外 \(s_0=0\)。其余情形所有大组均不报保留号。取锚段和另外八段，TF5 上端为 \(C(1+H)/(2+H)\)，只需对固定数量的段取并。\(X_c\asymp X\)。所有上界对实际的报告空间大小一致。

取事先固定的表 \(W_j\)，\(j\) 遍历全部原号，满足
\[
 \|W_j\|\le1,\qquad\|W_j-W_k\|\le D_1 d(j,k),\qquad
                 W_j=0\quad(d(j,E)\le6\epsilon).             \tag{PU7}
\]
先取非负标量。另可取有限维非负向量，每行仅一项可正，不同正坐标的两行距离至少 \(\epsilon\)。对每坐标 \(a\) 取
\[
             \widehat W_a=\max_{j\in J}(W_{ja}-b_j/b)_+ .    \tag{PU8}
\]
有至多一个坐标正，整体范数不超过一。支撑包含于 \({\cal G}\)。若 \(b_j=0\)，第 \(j\) 行给逐坐标下界，任何正贡献都来自距 \(j\) 小于 \(\epsilon\) 的行，故
\[
 b_j=0\Longrightarrow\|\widehat W-W_j\|\le D_1\epsilon,\qquad
 \|\Delta\widehat W\|\le 2\sqrt2/(rb)
                      \quad\text{只换一份时}.                \tag{PU9}
\]
后一条用两份取值的坐标并集。一般高维表不能仅凭逐坐标结论使用此式。

## 三　逐份作条件中心化

令
\[
 F^0=\sum_{j\in J}t_j^{\rm gate}W_j,\qquad
 F=F^0+s_0\widehat W,\qquad V=W_A .
\]
由 CT47、PU6 与 CT48–51，
\[
 E\|F-V\|^2\le C(1+H)/X,\qquad
 v_0 E\|{\cal D}_0F\|^2\le C_\eta D_1^2\epsilon^2+o(1).       \tag{PU10}
\]
微分时固定 \(\widehat W\)。具体地，对 CT48 中每个有贡献的 \(j\)，去掉源 \(h\) 和至少一处不报 \(j\) 的组 \(a\) 所在的区，仍有至少 14 区可在两侧选出同报 \(j\) 的大组。对这些区逐个用 PU4 代 CT45 进入 CT50。先只付 \(X_c\Pr(B_h\ne B_a)\le C\) 和主项替换总误差，再按各个主项的内弧付 PU4。因此除去 \(o(1)\) 质量有 \(b_j=0\)，可用 PU9。这个次序使 \(C_\eta\) 不依赖 \(\epsilon,D\)。

对每一份 \(i\) 选 [EW27–28](../physical-correlation175/WINDOWS.md) 的确定权 \(a_i\)。它在本份所读的原边起点为一，避开所有其他份以及所有票的微分和读取支撑。外半径改为 \(\lfloor c_m L/r\rfloor\)，\(c_m\) 取固定充分小的正数。可行性来自 CT34 的等距短步与不变的外空隙。PU1 给 \(D_*-\log r+O_m(1)\sim D_*\)，故
\[
 \bar a_i^2\le1,\qquad D(a_i)\le C k_0/D_* .
\]
令 \({\cal F}_i\) 是 \(a_i\ne0\) 区域外全部原边生成的 \(\sigma\) 代数，\(F_i=E[F\mid{\cal F}_i]\)。给此区域外部作两份条件独立补全，每份边缘仍是原律，\(s_0\) 不变，至多一份报告改变。PU6 与 PU9 给
\[
 \|F-F_i\|_2^2=\tfrac12 E\|F(U)-F(U^{(i)})\|^2
                         \le {C\over Xr^2 b^2}.              \tag{PU11}
\]
只在两份中的至少一份出现 \({\cal G}\) 时支付。给外部重抽的边含缓冲区，不能只给其他报告后把当前样本抽成独立边缘。

取 \(B=1-e^{-vH_0}\)，\(Y=\langle V,BV\rangle\)，平移平均 \(\Pi\)，
\(u={\cal D}H_0^{-1}B\Pi V\)。逆在常数上为零。逐份分部得
\[
 \boxed{\quad
 \langle{\cal D}^*u,F\rangle=\langle u,{\cal D}_0F\rangle+
                \sum_{i=1}^{16r}\langle{\cal D}^*(a_i u),F-F_i\rangle .
 \quad}                                                      \tag{PU12}
\]
证明先对 \(\widehat W\) 按全部所读原边的联合边缘作光滑有界逼近。任一报告上的导数只遇到自己的一张权，其和恰收全部报告导数。权上票的导数为零，故再分部得到各项与 \(F\) 的配对。每项与 \(F_i\) 的配对为零，由外部可测函数的光滑稠密性和支撑分离。固定格有界逼近后按 [CT27](../physical-contact176/PAIR.md) 取极限。若报告含私有独立种子，先固定种子再平均。此时 PU11 仍可用同种子两份条件补全，最后才积掉种子。

从 \(Y\) 到 \(\langle{\cal D}^*u,V\rangle\) 只失 \(C/X\)。其余用 PU10–12、CT27 和三角不等式，得
\[
 Y\le C/X+\sqrt{Y}\left\{\sqrt{C(1+H)/X}+
 \sqrt{v E\|{\cal D}_0F\|^2}+
 {C\over b\sqrt X}\sqrt{1+C(v/L^2)k_0/D_*}\right\} .
\]
这里 \(16r\) 个配对每个都有 \(1/r\) 的因子，无需假定不同散度的正交性。于是
\[
 \boxed{
 \begin{aligned}
 \sup_{0\le v\le C_0v_0}\sum_{j,k}w_{jk}(v)\|W_j-W_k\|^2
 &\le C_{\eta,C_0}D_1^2\epsilon^2+o(1)\\
 &\quad+C_{C_0}\left({1+H\over X}
                +{1\over b^2}\left({1\over X}+{k_0\ell\over D_*}\right)\right).
 \end{aligned}}                                             \tag{PU13}
\]
\(o(1)\) 可依赖固定精度，不依赖某一列的选择。PU13 的结论也适用于任何在同一份输入上满足 PU6 支撑、PU9 两个估计的有界向量解码器，常数随两个估计的常数改变。
