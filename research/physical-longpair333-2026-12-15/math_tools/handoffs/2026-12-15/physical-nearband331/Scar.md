# 第 496 号　用首簇的两个上界消去第二簇端点误差中的对数

2026-12-31，固定表条件稿。称同目录的 [Pressure](../physical-propagate329/Pressure.md)、[Mass](../physical-propagate329/Mass.md)、[Real](../physical-propagate329/Real.md)、[Review](../physical-propagate329/Review.md) 为原稿。本页还用 [Mass488](Mass.md) 的 (4)–(7)、(15)–(18)。在首簇有多个副本时，下面不预设一次项是正测度。

## 1　结论与量词

沿原稿的四维各向同性基本表示 \(SU(2)\) Wilson 普通 S1 全尾、真实时间键、完整 Gauss 迹、通量、指定支撑相、正核、相容平移、整数重数及按实际四体积乘同一密度的减法。先把每批有限几何、有理分母、整步及所需偶步在同一原史上共同提取，加细和扩外盒得到表。固定这张表和两根单位旁观边，才改变表上的长度。以下使用含原平台的完整迹 \(F^\psi(t,S)=e^{-btS} Z^\psi(t,S)\)。常数与起效长度均可依赖该表。

只论普通表 \(B>0\) 分支。沿用 \(d_i^\psi(S)=bS-\nu_i^\psi(S)\)，\(J\) 为长端零斜率重数，\(g(S)=d_{J+1}(S)\to M>0\)。记
\[
 a_t=-\sum_{i\le J}d_i(t),\qquad b_t=\tfrac12\sum_{i\le J}d_i(t)^2,\qquad
 A_t=e^{Mt}a_t,\qquad D_t=e^{Mt}b_t .
\]
\(b_t\) 与体积系数 \(b\) 分开。本文新增前件是两个普通表上界
\[
             |A_t|\le C t^{-1/2},\qquad 0\le D_t\le C t^{-1}
                          \qquad(t\gg1).                         \tag{H}
\]
若 \(J=1\)，只须 \(B(t)\le C t^{-1/2}e^{-Mt}\)。按 [Finite487](../physical-rates330/Finite.md) 的 \(\mu=\lim -t^{-1}\log B(t)\)，若 \(2\mu>M\)，第二项已指数小，也只须一次项的上界。若 \(2\mu=M\)，(H) 允许一次项与二次项并存、一次项有号。

对双横空间缝 \(\psi\) 和 \(j'\in\mathbb Z^2\)，记
\[
 I_{q,r}^\psi(S)=\{i>J:\chi_i^\psi((1,j')/q)=e^{2\pi i r/q}\},\qquad
 g_{q,r}^\psi(S)=\min_{i\in I_{q,r}^\psi(S)}d_i^\psi(S).
\]
\(q=1\) 取首簇外全表。斜表只用原有有理数据。普通表可用实长，实际条件是 \(k_i+j'\cdot\ell_i\equiv r\bmod q\)。每个生成元分别读数，未把多个生成元的条件作交。

**端点。** 在 (H) 下有
\[
 \boxed{\quad |g(S)-M|\le C/S^2,\qquad
 M-C/S^2\le g^\psi_{q,r}(S)
       \le M+C\big(q\log(2q)/S\big)^2,\quad
           1\le q\le S/(C_0\log S). \quad}                         \tag{1}
\]
特别是每个固定编号 \(J+k\) 在所有这些空间缝上都有 \(O_k(S^{-2})\) 误差。对任意固定 \(a>0\)，每张空间表在 \(M\pm a/S^2\) 内至多 \(C_a\) 份。普通端点的证明只用无缝表。

**计数。** 在 (H) 下再分出两种可检验的情形，记 \(p=1,2\) 如下。

* \(p=1\) 时取 \(2\mu>M\)。也可直接假设 \(D_t=O(e^{-ct})\)。
* \(p=2\) 时取 \(D_t\ge c/t\)。

在这两种情形下，(1) 右端改为 \(M+C(q/S)^2\)。更精确地，有固定 \(C_1,c_1>0\)，使
\[
 \boxed{\quad
 \#\{i\in I_{q,r}^\psi(S): |d_i^\psi(S)-M|\le\delta\}
          \asymp \frac{(S\sqrt\delta)^p}{q},
 \qquad C_1(q/S)^2\le\delta\le \frac{c_1}{\log^2 S} .
 \quad}                                                            \tag{2}
\]
因此普通表在 (2) 的 \(q=1\) 窗口中至少有 \(cS\sqrt\delta\) 个不同的真纵整数。这里的 \(p=2\) 统计的是按重数计的副本数。不能把右端的平方直接当成不同的纵整数个数。由原稿 Mass (34)，换成真归首能量时只要在窗宽上留固定倍率即可。

[平坦最低点补充](Flat.md) 在 \(2\mu>M\) 时把 (H) 换成 \(0<A_{t/2}\le C A_t\)，仍得 (2) 的双侧窗口计数，阶改为 \(S A_{1/\delta}/q\)，并给出最低根的上端 \(M+C(q/S)^2\)。这时最低根的下端仍可能损失对数。

(H) 未从全部固定表前件推出。第 6 节的平坦最低点说明第一项确实限制了可用的两轴热表。本文没有判定一般情形是否必须付对数。

## 2　把次数随空间增长的多项式交给同一对分布

用 [Mass488 §5](Mass.md) 的分布 \(\mathcal A,\mathcal B\)，支撑在质量小邻域内的 \(d\ge M\) 部分，\(\mathcal B\) 为正测度。取该页 (18) 允许的固定光滑截断 \(0\le\chi\le1\)，在 \(M\) 附近为一。记
\[
 z=z(d)=e^{M-d},\qquad
 \mathsf A(W)=\mathcal A(\chi(d) W(z(d))),\qquad
 \mathsf B(W)=\mathcal B(\chi(d) W(z(d))).
\]
对在 \(z\le1\) 的有关紧段附近光滑的 \(W\)，可在 \(1\) 右侧任取光滑延拓，保持它在含 \(1\) 的某个邻域的原值。由支撑，结果不变。于是对正整数 \(l\gg1\)，
\[
 \mathsf A(z^l)=A_l+O_N(l^{-N}),\qquad
 \mathsf B(z^l)=D_l+O_N(l^{-N}).                                  \tag{3}
\]

**移动检验。** 给定固定 \(N\) 及 \(C_2>1\)。设 \(m\) 为正整数，实多项式 \(P\) 次数 \(d_P\le C_2 m^2\)，在 \([-1,1]\) 上模至多一。令 \(W=z^m P(z)\)。存在充分大的固定 \(C_3,C_4\)，当
\[
           S/q\ge C_3(m+d_P),\qquad m\ge C_4\log S
\]
时，有
\[
 q\sum_{i\in I^\psi_{q,r}(S)} W(z(d_i^\psi(S)))
       = S\mathsf A(W)+S^2\mathsf B(W)+O(S^{-N}).                   \tag{4}
\]
这里第二个门槛只须压掉固定幂，可随 \(N\) 改变。证明中长空间的加大仅在已经固定的同一表上进行。

**证明。** 置 \(L=\lfloor\theta S/q\rfloor\)，\(\theta>0\) 为 Mass488 (4) 允许的固定小数。该式在 \(u=M\)、\(L\le t\le2L\) 时给
\[
 q\sum_{I^\psi_{q,r}(S)} z_i^t=S A_t+S^2D_t+O(e^{-cL}).
\]
对普通表的任何 \(S\le Y\le 2S^a\)，相同 \(t\) 上还有
\[
                  \sum_{i>J} z(d_i(Y))^t=Y A_t+Y^2D_t+O(e^{-cL}). \tag{5}
\]
这里 \(a>1\) 是下面选定的固定数。确实换轴后余项至多
\(Y^{C} e^{-Mt/2}+Y^C e^{Mt-c'Y}\)，由原稿 Mass (34)–(35) 和首簇 Taylor 余项直接给出。先缩小 \(\theta\)，再在 \(a\) 固定后增大 \(C_4\)。同理从 \(v=C_v\log(2S^a)\) 的短时迹可得两种表的 \(\sum_{i>J}z_i^v\le S^{C(a)}\)，并可使 \(m\ge2v\)。原空间的投影比较使用同层双缝。非零插入约分后分母 \(h\ge2\)，按原稿 Pressure §4.3 换基后两侧为 \(ht,S/h\)，均至少 \(2t\)。零余类也要扣去前 \(J\) 份。

为允许 \(d_P\) 大于 \(m\)，令
\[
 R(z)=\sum_{j=0}^{\lfloor\epsilon L\rfloor}{L+j-1\choose j}(1-z)^j,
                    \qquad E(z)=z^L R(z).
\]
在 \([0,1]\) 上 \(0\le E\le1\)。在 \(|1-z|\le\epsilon/8\) 上 \(E=1+O(e^{-c_\epsilon L})\)，这里对 \(z>1\) 只需 \(z\le 1+O(\log^2 S/S^2)\)。具体地，负二项式尾取绝对值后首个遗漏项至多 \([e(L+j)|1-z|/j]^j\)，其后项比至多 \(1/3\)，而上述 \(z>1\) 时 \(z^L\) 有界。由 Chebyshev 余弦展开和三项递推，\(P\) 的幂基系数绝对和至多 \(C3^{d_P}\)，\(R\) 的相应量至多 \(\exp(C\epsilon\log(1/\epsilon)L)\)。固定充分小的 \(\epsilon\)，再取 \(C_3\) 充分大，使 \(R z^mP\) 次数至多 \(L\)，系数绝对和至多 \(e^{cL/2}\)。

用这个多项式组合 (5) 和原空间各投影式，所得 \(E W\) 的和都等于同一 \(Y\alpha+Y^2\beta\)，误差 \(O(e^{-cL/2})\)，在投影式取 \(Y=S\) 并保留前因子 \(q\)。可以把 \(EW\) 换回 \(W\)。确实 \(z\le 1-\epsilon/8\) 时由 \(m\ge2v\) 及 \(v\) 次和，代价至多 \(S^{C(a)}e^{-c_\epsilon m}\)。其余在 \(z\le1\) 上用 \(|P|\le1\)。在 \(z>1\) 上，原稿 Real (A)–(B) 给
\(\log z\le C\log^2 S/S^2\)，从而 \(|P(z)|\le C(d_P+1)e^{C d_P\log S/S}\le S^{C}\)，由 \(T_j(\cosh x)=\cosh(jx)\) 即得。近端的 \(z^m\) 和也只有固定幂损失，故总误差可做到 \(O(S^{-N-2})\)。

最后在普通空间 \(Y=S^a,2S^a\) 识别系数。Mass488 (15)–(16) 给固定紧支上 \(O(Y^{-1}\|f\|_{C^l})\) 的误差，某个固定 \(l\) 即可。在 \(\chi W\) 上再乘 \(\phi(S^4(d-M))\)，取 \(\phi\) 光滑、在 \([-1,\infty)\) 等于一、在 \((-\infty,-2]\) 为零。这不改变两项分布的读数。新函数的 \(C^l\) 范数至多 \(S^{C(l)}\)。例如在 \(z\le e^{2/S^4}\) 上先用余弦展开得 \(P\) 的多项式上界，再在 \([0,e^{2/S^4}]\) 上逐次用 Markov 多项式导数界，\(d_P\le S\) 已充分。取 \(a>3+N+C(l)\)，两只大空间上 \(\phi\) 不删任何 \(i>J\)，去掉 \(\chi\) 的代价由同一短时迹界至多 \(S^{C(a)}e^{-c m}\)。此后固定 \(C_4\) 支付所有这类误差。解两点的线性方程，得
\[
 S^a|\alpha-\mathsf A(W)|+S^{2a}|\beta-\mathsf B(W)|=O(S^{-N-1}).
\]
代回 \(S\) 即得 (4)。这个论证没有把固定光滑函数的余项当成对任意移动函数一致。

## 3　用正核拆分控制有号项

对整数 \(n\ge2\)，令 \(r_n=1-1/n\)，定义
\[
 \begin{split}
 F_k(z)&=k^{-2}\left(k+2\sum_{j=1}^{k-1}(k-j)T_j(z)\right),\\
 w_{n,k}&=\frac{(1-r_n)^3}{1+r_n}k^2 r_n^{k-1},\\
 H_n(z)&=\frac1{1+2n(n-1)(1-z)}
        =\sum_{k\ge1} w_{n,k} F_k(z),\\
 K_n(z)&=\sum_{n\le k\le2n}w_{n,k} F_k(z).
 \end{split}                                                       \tag{6}
\]
这里 \(F_k\) 仅为本节的归一 Fejér 核，与热迹 \(F\) 分开。令 \(z=\cos\omega\)，有 \(F_k(z)=[\sin(k\omega/2)/(k\sin(\omega/2))]^2\)。在 \([-1,1]\) 上 \(0\le F_k\le1\)，在 \(z\ge1\) 上 \(F_k\ge1\) 且非减。对固定 \(j\ge0\)，\(\sum_{k>j}(k-j)r^{k-1}=r^j/(1-r)^2\)，故 (6) 由 Poisson 核级数直接得到，权和为一。还有
\[
 \begin{aligned}
 K_n(z)&\asymp(1+n^2(1-z))^{-1} &&(0\le z\le1),\\
 K_n(z)&\ge c(1+n^2(z-1)) &&(z\ge1).
 \end{aligned}                                                     \tag{7}
\]
上端用 \(H_n\)。下端因 \(w_{n,k}\asymp1/n\) 于 \(n\le k\le2n\)。当 \(0\le n\omega\le1\) 时直接估正弦，\(1\le n\omega\le 20\) 时用 \(\sin^2(x n\omega/2)\) 在 \(1\le x\le2\) 上的积分有一致正下端及一致 Riemann 和逼近。\(n\omega\ge20\) 时用 \(|\sum_{k=n}^{2n}e^{ik\omega}|\le 1/\sin(\omega/2)\)。在 \(z>1\) 写 \(z=\cosh v\)，由 \(\sinh(jv/2)\ge j\sinh(v/2)\) 得 \(T_j(z)\ge1+j^2(z-1)\)。

**关键估计。** 对 \(h=2,6\) 及 \(W_h(z)=z^n K_n(z)^h\)，在 (H) 下有
\[
             |\mathsf A(W_h)|\le C/n,\qquad
           0\le\mathsf B(W_h)\le C/n^2 .                            \tag{8}
\]
证明中用全级数然后舍项时，只有二次项能直接用正测度。

首先 \(H_n^h=(1-\tau)^h\sum_{j\ge0}{h+j-1\choose j}\tau^j z^j\)，其中 \(\tau=2n(n-1)/(1+2n(n-1))\)。由 (3)、(H)，
\[
 |\mathsf A(z^n H_n^h)|\le C/n,\qquad
 0\le\mathsf B(z^n H_n^h)\le C/n^2.                                \tag{9}
\]
具体地，对 \(\gamma=1/2,1\)，和式上端为
\(C n^{-2h}\sum_{j\ge0}(1+j)^{h-1}e^{-c j/n^2}(n+j)^{-\gamma}
\le C n^{-2\gamma}\)，因 \(h>\gamma\)。二次项还可将 \(H_n\) 换成 \(H_{2n}\)。由 \(K_n\le H_n\) 在 \(0\le z\le1\) 上成立，即得 (8) 的二次项。

对一次项，把全级数写成 \(h\) 重正权和。对 \(\mathbf k=(k_1,\ldots,k_h)\)，记
\[
 W_{\mathbf k}=z^n\prod_{i=1}^h F_{k_i}(z),\quad
 w_{\mathbf k}=\prod_{i=1}^h w_{n,k_i},\quad L_{\mathbf k}=n+\sum_i k_i.
\]
当每个 \(k_i\le n^2\)，在普通空间 \(Y=C_5 L_{\mathbf k}\) 上对 \(W_{\mathbf k}\) 用 (4)。\(C_5\) 固定足够大，\(m=n\) 足以超过 \(C_4\log Y\)。由谱权非负可得
\[
 \mathsf A(W_{\mathbf k})\ge
     -C_5 L_{\mathbf k}\mathsf B(W_{\mathbf k})-O(n^{-4}).          \tag{10}
\]
由 (6)，\(w_{n,k}\le C w_{2n,k}\) 及 \(k w_{n,k}\le C n w_{2n,k}\)，故
\[
 \sum_{\mathbf k}w_{\mathbf k}L_{\mathbf k}\mathsf B(W_{\mathbf k})
                \le C n\mathsf B(z^n H_{2n}^h)\le C/n.              \tag{11}
\]
这对任一部分和也成立。

这里两种级数都可交给分布。固定截断支撑上的分布阶有限，在 \(z\le1+c_0/n^2\) 的正实段，\(F_k\) 的模由 \(C e^{C\sqrt{c_0} k/n}\) 控制，任意固定阶导数只多付一个 \(k\) 的固定幂，由多项式导数界即得。取 \(c_0\) 小，使该指数被 \(r_n^{k-1}\) 吸收。可在 \(1\) 右侧宽 \(c_0/n^2\) 内作一次平滑截断，所有固定阶导只多付 \(n\) 的固定幂。于是含某个 \(k_i>n^2\) 的余和交给任一分布仍为 \(O_N(n^{-N})\)。幂级数同理，因该段仍在收敛圆内。

在 (10) 中只求 \(n\le k_i\le2n\) 的部分，(11) 给 \(\mathsf A(W_h)\ge-C/n\)。再对其补集求和，同样得到补集的一次项至少 \(-C/n\)。由 (9) 全和有上端 \(C/n\)，所以 \(\mathsf A(W_h)\le C'/n\)。这证明 (8)，包括一次项有号的情形。

在 \(C_6\log S\le n\le c_6 S/q\) 内取 \(C_6\) 充分大、\(c_6\) 充分小。由 (4)、(8)，记
\[
 U^\psi_{q,r}(h;n)=\sum_{I^\psi_{q,r}(S)} W_h(z_i),\qquad
 U(h;n)=\sum_{i>J}W_h(z(d_i(S))).
\]
有
\[
 \begin{split}
 q U^\psi_{q,r}(h;n)&=U(h;n)+O(S^{-4}),\\
 0\le U(h;n)&\le C\{S/n+(S/n)^2\}.
 \end{split}                                                       \tag{12}
\]
下文可继续缩小 \(c_6\)、增大 \(C_6\)。后续多项式次数都是 \(O(n)\)。

## 4　双侧端点与所有有限余类

**共同下端。** 在 \(q=1\) 取 \(n=\lfloor c_6 S\rfloor\)，则 (12) 在普通和所有斜表上均为 \(O(1)\)。若有 \(d_i^\psi(S)<M\)，取这单份用 (7)，得 \(n^2(z_i-1)\le C\)，故 \(d_i^\psi(S)\ge M-C/S^2\)。固定 \(a>0\)，在 \(d_i^\psi(S)\le M+a/S^2\) 时 \(W_2(z_i)\ge c_a>0\)。此处用到每份系数确为一。于是该窗内至多 \(C_a\) 份。

**普通上端。** 比较普通空间 \(S,2S\)，置 \(u=\min(g(S),g(2S))\)，\(n=\lfloor c_7 S\rfloor\) 且 \(c_7\) 小。在两处都用 \(z_u=e^{u-d}\) 和检验 \(z_u^n K_n(z_u)^6\)。两处的和可比，允许 \(O(e^{-cn})\) 误差。理由是 Mass488 (6)–(7) 的仿射比较。原稿 Real (A) 已给 \(|u-M|=O(\log^2 S/S^2)\)。

取 \(L'=\lfloor\theta S\rfloor\) 和第 2 节的 \(E\)，对区间 \([S/2,4S]\) 用原来的变量 \(z\)，组合多项式为
\(R(z)e^{n(u-M)}z^nK_n(e^{u-M}z)^6\)。其系数绝对和至多 \(\exp(C\epsilon\log(1/\epsilon)L'+C n)\)，可满足第 2 节的系数限制。\(z_u>1\) 时超出量仍为 \(O(\log^2 S/S^2)\)，故所有空间均可同证撤去 \(E\)。所得非负读数为 \(Y\alpha+Y^2\beta+O(e^{-cn})\)，在 \([S/2,4S]\) 除以 \(Y/S\) 后只差指数小量便为仿射函数。其在两个外端点有下界 \(-O(e^{-cn})\)，故内点 \(S,2S\) 的值可比。取得 \(u\) 的一处至少贡献 \(K_n(1)^6\ge c\)，于是另一处也至少贡献 \(c'>0\)。

记另一处空间为 \(Y\)，\(\Delta=|g(S)-g(2S)|\)，\(A=(u-M)_+\)。那里每份满足 \(z_u\le e^{-\Delta}\le1\)，由 (7) 有
\[
 K_n(z_u)\le C(1+n^2\Delta)^{-1},\qquad
 K_n(z_u)\le C(1+n^2 A) K_n(z).
\]
第一式用了 \(\Delta=o(1)\)。第二式在 \(z\ge1\) 直接成立，\(z<1\) 时用 \(1-z\le1-z_u+A\)。又 \(z_u^n\le 2z^n\)，故 (12) 给
\[
       c'\le C(1+n^2\Delta)^{-4}(1+n^2 A)^2 .
\]
置 \(h(S)=S^2(g(S)-M)_+\)。于是
\[
      S^2 |g(S)-g(2S)|\le C\sqrt{1+h(S)},\qquad
      h(2S)\ge 4h(S)-C'\sqrt{1+h(S)} .                            \tag{13}
\]
若某个充分大的 \(S\) 有 \(h(S)\) 超过固定门槛，后续每次翻倍 \(h\) 至少翻倍，与原稿 Real (A) 的 \(h(2^j S)\le C(\log S+j)^2\) 矛盾。普通上端得证。

**增长的模数。** 取 \(n=\lfloor c_8 S/q\rfloor\)，令
\[
 \Delta=D(\log(2q)/n)^2,\qquad
 P(z)=K_n(z)^2
   \left(\frac{T_n(2e^\Delta z-1)}{T_n(2e^\Delta-1)}\right)^2 .
\]
固定 \(D\) 充分大，再增大 \(C_0\)，使 \(\Delta\le1\) 且 \(n\ge C_6\log S\)。\(P\) 在 \([0,1]\) 上模至多一，在 \([-1,1]\) 可能有指数增长。因此只用同一空间的投影比较
\[
 q\sum_{I^\psi_{q,r}(S)}z_i^n P(z_i)
             =\sum_{i>J}z(d_i(S))^nP(z(d_i(S)))+O(S^{-4}).         \tag{14}
\]
它由第 2 节在 \(S\) 取 \(q\) 的式子与普通表所有余类平均相减得到。组合 \(E\) 时只用到 \(\deg P=O(n)\)、系数绝对和 \(\le e^{Cn}\)、在 \([0,1]\) 上有界、在 \(1<z\le e^{C/S^2}\) 上有界。最后一项由
\((\log T_n)'(x)\le n^2\) 于 \(x\ge1\) 成立，因为 \(\tanh(nv)\le nv\le n\sinh v\)。先取 \(c_8\) 足够小，\(C_0\) 足够大，这些估计均与 \(D\) 无关。

普通最小份的 \(z\ge e^{-C/S^2}\)。取 \(D\) 使 \(\Delta\ge2C/S^2\)，由同一导数界和 (7)，该份在 (14) 右边至少贡献固定正数。若某投影全在 \(d\ge M+\Delta\)，则左侧由 (12) 至多
\[
 C e^{-c n\sqrt\Delta}\{S/n+(S/n)^2\}\le C' e^{-c\sqrt D\log(2q)}q^2 .
\]
取 \(D\) 大即矛盾，证明 (1)。每个固定 \(k\) 可取 \(q=\max(1,k)\)，同一生成元的不同余类给出不同副本。

## 5　两种情形下全部余类在平方尺度上的计数

下面在 (H) 上加第 1 节中 \(p=1\) 或 \(p=2\) 的相应前件。我们证明，\(h=2,6\) 时，在 (12) 的区间内
\[
                    U(h;n)\asymp(S/n)^p .                         \tag{15}
\]

当 \(p=1\)，(3) 及 \(D_t=O(e^{-ct})\) 给 \(\mathsf B(z^l)=O_N(l^{-N})\)，但仅由这个余项还不能断言 \(\mathcal B\) 在 \(M\) 附近消失。这里要用长热时的真实计数。由 [Finite487 §5](../physical-rates330/Finite.md)，若 \(2\mu>M\)，取 \(M<E_0<2\mu\)，数量 \(\#\{i>J:d_i(S)\le E_0\}=o(S^2)\)。同样，若直接假设 \(D_t=O(e^{-ct})\)，则 \(B(t)\le\sqrt{2 b_t}\) 给 \(2\mu>M\)。现在用 Mass488 (15) 对非负固定检验除以 \(S^2\) 取限，得 \(\mathcal B=0\) 在 \(M\) 的小邻域成立。可在第 2 节就把 \(\chi\) 支撑缩到这里，(3) 不变，缩去部分由分布有限阶及指数余量支付。改除以 \(S\) 得此处 \(\mathcal A\) 为正测度。

对每个固定的充分小 \(\delta>0\)，在 Mass488 (2) 的 \(q=1\) 取宽度 \(\delta/2\)，用在该窗为一、值在 \([0,1]\)、支于 \(M\pm\delta\) 的光滑函数在 Mass488 (15) 的分布展开中除 \(S\) 取限，得
\[
               (\chi\mathcal A)([M,M+\delta])\ge c\sqrt\delta .
\]
反向上端由 (3) 在 \(l=\lfloor1/\delta\rfloor\) 及 (H) 给出。故在 \(0\le d-M\le n^{-2}\) 上用 \(W_h\ge c\)，结合 (8) 得 \(\mathsf A(W_h)\asymp1/n\)，\(\mathsf B(W_h)=0\)。代回 (4) 即 (15)。

当 \(p=2\)，(3) 和 \(D_t\asymp1/t\) 给 \(\mathsf B(z^l)\asymp1/l\)。在 \(d-M\ge R/n^2\) 上，\(z^{n^2}\le e^{-R/2}z^{\lfloor n^2/2\rfloor}\)。取固定充分大的 \(R\)，得到
\[
          (\chi\mathcal B)([M,M+R/n^2])\ge c/n^2.
\]
由 (7) 此窗内 \(W_h\ge c_R>0\)，故 \(\mathsf B(W_h)\asymp n^{-2}\)。用 (8) 控制一次项后，(4) 给 \(U(h;n)\ge c(S/n)^2-C S/n-O(S^{-4})\)。取 \(c_6\) 充分小即得 (15)。

**从检验到窗口。** 令 \(R'>1\) 为固定大数，\(n=\lceil R'/\sqrt\delta\rceil\)。先固定 \(R'\)，再调整 (2) 的 \(C_1,c_1\)，使 \(C_6\log S\le n\le c_6 S/q\) 且 \(\delta\ge 2C/S^2\)，\(C\) 是共同下端的常数。在 \(d_i^\psi(S)>M+\delta\) 上有 \(K_n(z_i)\le C/(R')^2\)。由 (12)、(15)，窗外部分在 \(q U^\psi_{q,r}(6;n)\) 中所占至多 \(C(R')^{-8}(S/n)^p\)。所以 \(R'\) 足够大时，窗内至少保留 \(c(S/n)^p\)。由 (1) 的共同下端，所有项的 \(z_i^n K_n(z_i)^6\) 均有固定上界，因 \(\log^+ z_i\le C/S^2\) 且 \(n\le S\)。这给计数下端。反向在窗内 \((1-z_i)_+\le\delta\)，故 \(K_n(z_i)\ge c_{R'}>0\)，\(z_i^n\ge c_{R'}\)，用 (12)、(15) 的 \(h=2\) 给计数上端。这就证明 (2)。取 \(\delta=C_1(q/S)^2\) 即消去 (1) 中的 \(\log(2q)\)，必要时增大 \(C_0\)。

最后普通表取 \(j'=0\)，\(q=\lfloor S\sqrt{\delta/C_1}\rfloor\ge1\)。每个余类实际有根，故至少有 \(c S\sqrt\delta\) 个不同的真纵整数。即使如此，依旧不能指定哪一个真整数靠近阈值。

## 6　三类对照及缺口

1. **精确支与层间限序。** 原稿 Real 的 \(F(t,S)=2+3e^{-tS}\) 有 \(J=2\)、\(B=0\)，下一份偏差线性。原稿 Review 的 \(1+e^{-tS/R_j^2}+3e^{-tS}\) 在每张固定表长端的零斜率份数为一，第二份在 \(S=R_j\) 却趋零。这两张均未进入本文严格正支，检验的是计重与先后顺序。
2. **两轴正谱与真实余类。** [Mass488 Models §§1–3](Models.md) 的第一张表，\(c=2\) 时满足 \(p=1\)，固定 \(M\pm a/S^2\) 只容 \(O_a(1)\) 份。\(c=4\) 时最低点在 \(\pm p_*\ne0\) 且非退化，局部二次下端和轴外正余量给 \(A_t=O(t^{-1/2})\)。在 \(S=2\pi(j+1/2)/p_*\) 有 \(g(S)-M\asymp S^{-2}\)，因而平方次数在这类两轴表上已达极限，任何固定真纵整数仍到不了 \(M\)。\(c=3\) 时 \(A_t\asymp t^{-1/4}\)，不满足 (H)，但最低根本身仍以指数精度接近 \(M\)。故 (H) 是充分条件，平坦例没有证明对数必需。
3. **四维联合缝及二次项。** [Finite487 Model](../physical-rates330/Model.md) 的 \(J=2\) 例取 \(m=M/2\)。其两份首簇的偏差是 \(-R_{M,0}(t)-R_{m,\eta}(t)\)，\(\eta=0,1/2\)。在 \(R_{m,0}+R_{m,1/2}\) 中奇绕数抵消，偶绕数从 \(|j|=2\) 开始，故它和 \(R_{M,0}\) 都是 \(O(t^{-1/2}e^{-Mt})\)。由该页 (16)，\(D_t\sim m/(2\pi t)\)，满足 \(p=2\)。取 \(M/2<m\le M\) 时同法给 \(p=1\)。这些例子保留联合空间及时间缝、全部周期格换基和整数重数，未实现指定 Wilson 同史。

固定表上仍缺普遍地推出 (H) 或绕开它的论证。特别 [FinAudit492 Uniform](../physical-rates330/Uniform.md) 的跨层指数比较、[Finite487 Shift](../physical-rates330/Shift.md) 的固定平移极限，都没有给出 (H) 的两个精确幂上界。本文未把 \(S\to\infty\) 的常数或起效长度移至逐层的原峰 \(S\asymp T\)，未排除全零近零堆积，未证明四维指定相正隙。

在本目录运行 `python3 -IB scarcheck.py`。共 16,053 项有限检查通过，余类 Fourier 反演最大实测绝对误差约为 \(5.14\times10^{-14}\)。非零最低点对照中去掉指数小的真空修正后，\(S^2(g(S)-M)\) 在末两次取样约为 2.676036、2.676126。四次最低点另核 \(S=32^2,64^2,128^2,256^2\) 时去掉指数小修正的单粒子窗，按 \(q=1,2,5,11\) 的全部真纵余类计数。联合缝对照只以有限积分核对横零模的前两个绕数。复算只核有限代数、权重、换基余类和对照量，不验证无限级数交换、分布极限、原史前件或连续估计。
