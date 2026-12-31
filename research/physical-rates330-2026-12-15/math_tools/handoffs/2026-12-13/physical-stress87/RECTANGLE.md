# 用旋转壳将四点条件降到一张有理矩形

这条路线只用原欧氏旋转壳、二点壳谱、分离点反射正性和两处共线附近的有序时间解析性。它不经过 [FOURTH](FOURTH.md) 的同点四阶矩。代价是读出不同空间位置及不同极化。**每阶仅一个非负矩形组合，系数与阶数无关。** 所有标签均可用固定空间旋转的同一剪切表示。

## 1　直接可读的量

令 \(R=2^k\)，\(x_\pm=\pm R e_0\)，记 \(J^\pm_{ij}=J_{ij}(x_\pm)\)，\(D=J_{11}-J_{22}\)，\(C_*=C(1)\)。取下列双槽及其沿 \(e_1\) 同移 \(r\) 后的副本
\[
 \begin{split}
 V_R&=2[\,J_{12}^-D^+-D^-J_{12}^+
                 +J_{23}^-J_{13}^+-J_{13}^-J_{23}^+\,],\\
 G_R(r)&=-S\big(V_R(0)V_R(r e_1)\big)\ge0 .
 \end{split}                                                       \tag{128}
\]
右边最多用 16 个四点读数。各 \(2J_{ij}\) 是转过 \(45^\circ\) 的剪切。直接使用 \(J_{ij}\) 分量时系数都是整数。负号来自 \(e_1\) 反射把 \(V_R\) 变号。两个端点沿 \(e_1\) 同时但异地，可从严格有序的分离点连续过限。因此 \(G_R(r)\) 是 OS 正热核读数，随 \(r>0\) 非增。逐相均有 \(S(V_R)=0\)，由该反射即可。这里 \(S\) 可为原混合表或任一支撑相。

对任一满足 \(n=n(k)\ge k,\ n^2 k=o(R)\) 的整数列，取 \(r=R/n\)，定义
\[
 \mathcal Q_k=
     \frac{R^8 C(r/2)G_R(r)}
          {n^6 C_*\big[C(2R)^2+2^{-kn} C_*^2\big]} .
                                                                  \tag{129}
\]
这里按全部六个应力槽统一归一，可消整体倍数。对角与非对角的相对校准在 [SQUARE (141)–(142)](SQUARE.md) 中分别消去。则
\[
 \boxed{\begin{array}{ll}
    m_D>0 &\Longrightarrow\quad \mathcal Q_k\longrightarrow0,\\
    \log[C_*/C(2R)]=O(n)
       &\Longrightarrow\quad \liminf_k\mathcal Q_k>0 .
 \end{array}}                                                      \tag{130}
\]
第二行可单独沿任一无界子列理解。特别取 \(n=k\)，只要二点有某个逆幂下界，便不能沿任何无界阶列有 \(\mathcal Q_k\to0\)。若已知在无隙假设下二点会有逆幂下界，则混合表中这个趋零的子列充分证明共同正隙。单相读数只给该相结论。举例而言，[EUCLIDEAN (114)](EUCLIDEAN.md) 的任意有限倍比界，或者 [MASS](MASS.md) 的任意有限方差上极限，都足以给出这一前提。取 \(n=\lceil \sqrt R/k\rceil\) 并对有限小阶增至 \(k\)，则在该趋零子列上第二行还排除 \(-\log C(2R)=O(\sqrt R/k)\) 的情形。这里没有以任何一条增长前提覆盖所有无隙尾。

与 [POINTS (124)](POINTS.md) 相比，此判据不需任何阶数增长的线性插值矩阵，只有一张长宽比 \(2n\) 的矩形及三个二点读数。若希望所有插入都在一条时间轴且同一极化，仍可用 (124)。尚未在实际 Wilson 表上证明 (129) 的所需上界。

## 2　角通量恰为剪切二点的 15 倍

把应力的空间 \(3\times3\) 子矩阵记为 \(J_{\mathrm s}\)。对空间生成元 \(L=e_j e_i^\top-e_i e_j^\top\)，令
\[
    \mathcal D_L P=PL-LP,\qquad
    V_L=(\mathcal D_L J_{\mathrm s}^-):J_{\mathrm s}^+ .
\]
这里冒号是全矩阵的 Frobenius 缩并。标签作用为 \(J\mapsto O^\top J O\)，由 [十月原 Tensorial、shellSpin 和 StressLaws](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L54-L96) 以及 [原矩阵指数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Space/Orthogonal.lean#L140-L154) 得到上述导数。\(L=L_{12}\) 正给 (128)。\(\mathcal D_L\) 对 Frobenius 积反对称。

在以 \(x_-\) 为中心、半径 \(R\) 的球上施一次旋转壳，内槽取 \(\mathcal D_L J_{\mathrm s}^-\)，外槽取 \(J_{\mathrm s}^+\)。用分离点的光滑性从壳截断取薄层极限。右侧为
\[
   S((\mathcal D_L^2 J_{\mathrm s}^-):J_{\mathrm s}^+)
       =-S((\mathcal D_L J_{\mathrm s}^-):(\mathcal D_L J_{\mathrm s}^+))
       =-5C(2R).
\]
例如 \(L_{12}\) 的正平方给 \(8 J_{12}^-J_{12}^++2D^-D^+
+2 J_{13}^-J_{13}^++2 J_{23}^-J_{23}^+\)。各非对角二点为 \(C(2R)/4\)，即得 5。

将三个生成元的角通量相加。因对生成元空间求了正交基的完整收缩，球面法向 \((u,s\omega)\) 中的空间单位向量 \(\omega\) 可统一旋到 \(e_1\)。此时只有 \(L_{12},L_{13}\) 非零，二者给相同的值。令
\[
  F_R(u,s)=S\!\left((uJ_{02}+sJ_{12})(x_-+R(ue_0+se_1))V_R\right),
       \qquad u=\cos\theta,\quad s=\sin\theta .
\]
三球面积元给 \(4\pi s^2d\theta\)。另一幂 \(s\) 来自 \(L_{12}(u e_0+s e_1)=s e_2\)。于是
\[
    \boxed{\displaystyle
      -15 C(2R)=8\pi R^4\int_0^\pi
            \sin^3\theta\, F_R(\cos\theta,\sin\theta)\,d\theta .} \tag{131}
\]
无接触项和无穷远项。这里仅用空间旋转，避免了应力期望和伸缩迹的扣除。

## 3　离轴全部由一张矩形上控

记 \(d\beta=c\delta_0+\tfrac43d\nu_2+\tfrac19d\nu_0\)，用 [LIFT (5)](LIFT.md) 的记号。设
\[
       B(t)=\frac1{4\pi^2}\int d\beta(a)
                          \int_{\sqrt a}^\infty E^5e^{-tE}\,dE .
\]
这里 \(a\) 是质量平方。沿 \(e_1\) 作为 OS 时间，各跨距 \(t\) 的 \(J_{02}\)、\(J_{12}\) 反射平方均至多为 \(B(t)\)。前者正好是 \(C(t)/4\)，由 (5) 逐项即可验证上界，亦可用下一段的分量估计。后者在该时间轴上为混合分量，含一个反射负号。

具体地，取 \(a>0,\ |\mathbf p|^2=E^2-a\)，将指标临时重命名为以时间为 0。壳投影的对角量 \(q_{00}=|\mathbf p|^2/a,\ q_{ii}=1+p_i^2/a\) 均至多 \(E^2/a\)，且 \(q_{0i}^2,\ q_{ij}^2\le E^4/a^2\)（异指标）。任一异指标自谱系数分别为 \(q_{\mu\mu}q_{\nu\nu}+q_{\mu\nu}^2/3\) 乘 \(d\sigma\) 和 \(q_{\mu\nu}^2/9\) 乘 \(d\rho\)。于是总上界 \(E^4d\beta\)，光锥同样成立。角积分后用 \(\sqrt{E^2-a}\le E\) 即得 \(B\) 界。另一方面，从 (5) 的共同纵向项有
\[
    C(t/2)\ge\frac{4/15}{4\pi^2}
       \int d\beta(a)\int_{\sqrt a}^\infty
                       (E^2-a)^{5/2}e^{-tE/2}\,dE
          \ge \frac8{15}3^{5/2}B(t).
\]
最后一步只取 \(E\ge2\sqrt a\)，再将能量减半。\(t^6 B(t)\) 非增，直接将积分变量换成 \(tE\) 即见。这里没有假设 \(t^6 C(t)\) 非增。

在 \(x_1=R s/2\) 反射，左侧的双槽给 \(G_R(Rs)\)，右侧的单点给刚才的反射平方。由 Cauchy–Schwarz、\(G_R\) 的单调性及 \(t^6B(t)\) 的单调性，对于 \(\delta=1/n,\ s\ge\delta\)，
\[
      |F_R(u,s)|\le (\delta/s)^3\,M_R,\qquad
      M_R=\sqrt{C(r/2)G_R(r)},\qquad r=\delta R .                 \tag{132}
\]
常数取一已足，因 \(2(\tfrac8{15}3^{5/2})^{-1/2}<1\)。\(s\le-\delta\) 时以 \(|s|\) 替代，因 \(e_1\) 反射只改变 \(F_R\) 的符号。故 (131) 在两小帽外的积分绝对值至多 \(\pi\delta^3 M_R\)。

## 4　两顶小帽的解析传播

有固定 \(a_0,A>0\) 使下列两个函数在 \(|z|\le1/8\) 上全纯且有共同界
\[
    f_\pm(z)=F_R(\pm\sqrt{1-z^2},z),\qquad |f_\pm(z)|\le A R^{a_0},
                     \qquad R\ge 2 .                              \tag{133}
\]
平方根取在零点为 1 的分支。用原来的 \(e_0\) 时间轴，正号时中间插入位于两端之间，负号时位于两端的左边。对实 \(|z|\le1/8\)，相邻时间差至少 \(R/2\)。作上述复变后，各相邻时间差的实部仍至少 \(R/2\)，相邻空间位移虚部的模至多 \(R/8\)。由于原有序边界的每个相邻变量均有 \(E\ge|\mathbf p|\) 的谱锥，指数乘子在该锥上至少有 \(e^{-3RE/8}\) 的衰减。对非零动量作光滑锥截断，在顶点附近可把宽度 \(O(1/R)\) 的加厚锥取作截断支撑，令截断在原锥邻域为一。这样全部固定阶 Schwartz 半范数至多按 \(R\) 的某个固定幂增长。由原三点温和性、正时间的轮廓识别，得 (133)。有关谱锥截断和有序边界的细节见 [POINTS §2](POINTS.md) 和 [EUCLIDEAN §3](EUCLIDEAN.md)。同理 \(G_R(r)\lesssim R^{a_1}\) 只需将时间轴转到 \((e_0+e_1)/\sqrt2\)。四个角的相邻时间差为 \(r/\sqrt2,(2R-r)/\sqrt2,r/\sqrt2\)，充分大时均大于一。

固定 \(b=1/16\)。用 \(f_\pm\) 在零点的 \(L\) 阶 Taylor 多项式 \(P_L\) 逼近，在 \([-b,b]\) 上的余项不超过 \(A R^{a_0}2^{-L}\)，记这个数为 \(\eta_L\)。在 \(\delta\le |s|\le b\)，(132) 给 \(|P_L(s)|\le M_R+\eta_L\)。取 \(\delta<b/2\)。将 \(P_L\) 分为偶部 \(U(s^2)\) 和奇部 \(sW(s^2)\)。在 \([\delta^2,b^2]\) 上，
\[
    |U|\le M_R+\eta_L,\qquad |W|\le(M_R+\eta_L)/\delta .
\]
映到 \([-1,1]\) 再延至 \(s^2=0\)，Chebyshev 界给出的放大因子至多
\[
  \left(\frac{b+\delta}{b-\delta}\right)^{L/2}
                      \le e^{2L\delta/b}.
\]
该界对复系数也成立。直接以 \(x=(w+w^{-1})/2\) 将次数 \(d\) 的多项式乘 \(w^{-d}\)，在 \(|w|\ge1\) 用最大模原理即得。奇部乘回 \(|s|\le\delta\)，得到
\[
      \sup_{|s|\le\delta}|f_\pm(s)|
                  \le 3e^{2L\delta/b}(M_R+\eta_L).              \tag{134}
\]
小帽的 \(\sin^3\theta\,d\theta\) 总量至多 \(\delta^4\)，只需在两端用 \(d\theta=ds/\sqrt{1-s^2}\) 和 \(\delta<1/2\)。由 (131)–(134)，所有足够大的 \(R\) 及任意 \(L\ge1\) 都有
\[
 \boxed{\displaystyle
  \frac{15}{8\pi}R^{-4} C(2R)
      \le\pi\delta^3M_R+
           3\delta^4 e^{32L\delta}\big(M_R+A R^{a_0}2^{-L}\big) .} \tag{135}
\]
只在核对中使用三点的解析延拓。最终观测全部在实欧氏点。

## 5　两端与常数

若 \(\log[C_*/C(2R)]=O(n)\)，可取充分大的固定 \(A_0\) 并置 \(L=\lceil A_0 n\rceil\)，使 \(R^{a_0+4}2^{-L}=o(C(2R))\)。由于 \(L\delta=O(1)\)，(135) 第二项中乘 \(M_R\) 的系数是 \(o(\delta^3)\)。也有 \(2^{-kn} C_*^2=o(C(2R)^2)\)。于是得到更明确的下界
\[
     \boxed{\displaystyle
       \liminf_k\mathcal Q_k\ge \frac1{C_*}
                                \left(\frac{15}{8\pi^2}\right)^2 .}  \tag{136}
\]
这里的 \(1/C_*\) 按具有原 Ward 归一的真实连续应力计算。若已消掉原格行的公共校准且不知道该常数，仍有下极限严格正。

若 \(m_D>0\)，则 \(C(r/2)=e^{-m_D r/2+o(r)}\)。用 \(G_R(r)\) 的多项式上界和正缓冲分母，\(kn=o(r)\) 即给 \(\mathcal Q_k\to0\)。这证明 (130)。

一个可直接使用的逐项误差标准为各二点的绝对误差至多 \(2^{-3kn}C_*\)，四点至多 \(2^{-3kn}C_*^2\)。在 (129) 对有误差的合并分子取绝对值，分母保持正缓冲项。由二点的有界性、四点的多项式上界和分母至少为 \(2^{-kn}C_*^3\)，相对于真分母的分子误差为 \(o(1)\)，分母的相对误差也为 \(o(1)\)。所以两行结论保持。并未给出保证这一精度的原格采样法。

## 6　任意无隙尾的必要条件

(130) 第二行和 (136) 的证明只用了 \(n\ge k,\ n\to\infty\) 及 \(\log[C_*/C(2R)]=O(n)\)。\(n^2 k=o(R)\) 仅在有隙端估计正缓冲分母时需要。因此，若 \(m_D=0\)，可直接从二点选取
\[
        n=k+\left\lceil\log_2\!\left(C_*/C(2R)\right)\right\rceil .
\]
此时 \(n=o(R),\ r=R/n\to\infty\)。对任意这样的无隙尾，(136) 必成立，亦即
\[
     \liminf_k \frac{R^8 C(r/2) G_R(r)}
                          {n^6 C(2R)^2}
                            \ \ge\ \left(\frac{15}{8\pi^2}\right)^2 .
                                                                    \tag{143}
\]
这里不需要倍比或方差界。按 [SQUARE (142)](SQUARE.md) 又可仅取两个正四点。该自适应选择在有隙时可能有 \(n\) 与 \(R\) 同阶，故只作必要条件。

例如若 \(C(t)\sim A t^{-p}\)，\(A>0,\ p\ge6\)，在 (136) 取 \(n=k\)，可得
\[
    \liminf_k R^{8+p} k^{p-6}G_R(R/k)
          \ge A\,2^{-3p}\left(\frac{15}{8\pi^2}\right)^2 .
\]
当 \(p>8\) 时，即便减去所有 Wick 两两配对的贡献，该下界仍然成立。任意两个不同角至少相隔 \(r\)，无迹应力各分量的二点至多为常数乘 \(C(r/2)\)。这是第 3 节的同一壳投影估计，转轴后任意固定分量的每个 \(q_{\mu\nu}\) 的模都至多 \(E^2/a\)，真空由无迹消去。故 Wick 部分为 \(O(C(r/2)^2)=O(R^{-2p}k^{2p})\)，乘上述幂后趋零。这里的四点截断在所用表内定义，混合表不另作逐相截断。

