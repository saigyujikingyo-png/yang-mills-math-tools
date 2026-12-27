# 从静止剪切传到任一固定场词的光锥邻域

本页直接对四动量测度作估计。原时间和空间 Ward 在同一几何中各用一次。对复时间的估计只用正能谱，实球面平均在继续后产生一个严格正的核。无需把低能投影与 boost 交换。

## 一　结论

固定原理论中的任一光滑紧支撑词 \(A\) 或有限线性组合。令 \(\nu_A\) 是 \(A\Omega\) 的四动量正谱，\(s=p^2\)，\(F_N(R)\) 见 [BOOST](BOOST.md)。任给 \(0<a<b<\infty,\ N\ge10,\ 0<\epsilon<1\)，有逐相一致及原混合表的
\[
 \boxed{\quad
   \nu_A\{a\le E\le b,\ 0\le p^2\le R^{-2}\}
                       \le C_{A,a,b,N,\epsilon}F_N(R)^{1-\epsilon},
        \qquad R\ge1 .
 \quad}                                                         \tag{C1}
\]
当 \(F_N(R)\) 沿某列 \(R\to\infty\) 趋零时，本相的**全部非零光锥谱投影**为零。若是混合量有此前提，固定词的混合谱在非零光锥上为零，因而几乎所有相的相应全投影为零。后一结论用每个有限等级的有限基、紧支撑测试的可数稠密集和有理能带，再用逐相循环性。未给例外相硬套此结论。对正质量有
\[
 \begin{split}
 &\int_{(0,1]}s^{-3-\alpha}d\sigma(s)<\infty,\quad\alpha>0\\
 &\qquad\Longrightarrow\quad
 \int_{\{a\le E\le b,\ 0<p^2\le1\}} (p^2)^{-u}d\nu_A<\infty
                 \quad(0\le u<\alpha),
 \end{split}                                                     \tag{C2}
\]
并且非零光锥无权。取 \(N>6+2\alpha\) 及足够小的 \(\epsilon\) 后分二倍带求和即可。这里检验的是固定有限能量处接近光锥的谱，和 [ALLWORDS (81)](../physical-stress87/ALLWORDS.md) 在零能附近的估计互补。

## 二　平均和小能量权

先取 \(A=A^\dagger\)。一般情形最后取两个对称部分。对每个空间旋转 \(O\in SO(3)\)，先把场词整体旋转，再按 [TRANSVERSE (T1)](TRANSVERSE.md) 作共同时间导数与横平面的平移平均。取固定实光滑紧支撑概率密度 \(f,g\)，令 \(|\widehat f(E)|\ge1/2\) 在 \([a,b]\) 成立，可用足够小的支撑。然后作 [BOOST §四](BOOST.md) 的实 boost \(\Lambda_R\)。称所得词为 \(P_{R,O}\)，写 \(v_O=P_{R,O}\Omega\)。以下 \(dO\) 为总质量一的 Haar 测度。先固定 \(k\ge2\)，再取 \(K\ge N\) 足够大，使
\[
  \|P_{R,O}^j\Omega\|\le C_j R^{-j}\quad(1\le j\le2k).
 \tag{C3}
\]
其支撑在 \(\max(|t|,|\mathbf x|)\le L_0R\) 内，\(L_0\) 为固定有限数。对 \(\partial_1g\) 也取同样矩界，(T2) 的证明只用有限绝对积分及固定紧支撑。定义
\[
 Z_R(u)=R^2\int \big\|e^{-uR\mathsf H/2}v_O\big\|^2dO,\qquad u\ge0.
\]
于是 \(Z_R(0)\le C\)。记
\[
 A_0=(R^2+1)/2,\qquad B_0=(R^2-1)/2,\qquad
 r=|\mathbf p|,\qquad Q=A_0E+B_0r w_3 ,
\]
其中 \(w\) 为均匀单位三向量，代表 \(O\mathbf p/r\)。\(r=0\) 可任取 \(w\)。实 boost 后的能量乘 \(R\) 正是 \(Q\)。故
\[
 Z_R(u)= R^2\int d\nu_A(p)\,E^{2K}|\widehat f(E)|^2\,
               \mathbb E_w\!\left[|\widehat g(R r w_\perp)|^2 e^{-uQ}\right].
 \tag{C4}
\]
在 (C1) 的窗内，\(r\ge a/2\) 对充分大 \(R\) 成立。限制到 \(w\) 在 \(-e_3\) 的角半径 \(\delta/R\) 内，\(\delta>0\) 固定且足够小。此时 \(E-r=s/(E+r)\le1/(aR^2)\)，故 \(Q\le C_{a,b,\delta}\)，横向因子至少 \(1/4\)，球面质量至少 \(c_\delta R^{-2}\)。由此
\[
      \nu_A\{a\le E\le b,\ s\le R^{-2}\}\le C_u Z_R(u)
 \tag{C5}
\]
对每个固定 \(u\) 成立。

## 三　虚时间正核

令
\[
 \begin{split}
 \Phi(z,\ell)&=R^2\int\langle U(Rz e_0+R\ell e_1)v_O,v_O\rangle\,dO,\\
 \mathcal D(z,\ell)&=(i\partial_z-b_1\partial_\ell)\Phi(z,\ell).
 \end{split}
\]
第一式先在实 \(z\) 上按内积第二槽线性书写，向下半平面继续时用乘子 \(e^{-izQ+iR\ell r w_1}\)。两式在下半平面全纯并在实边界连续。固定 \(R\) 时包括导数均有界，来自固定光滑向量的能量矩。还有逐 \(R\) 一致的
\[
              |\Phi(z,\ell)|+|\partial_\ell\Phi(z,\ell)|\le C
                      \quad(\Im z\le0).
 \tag{C6}
\]
第一项用 (C3)，第二项把 \(R\) 倍空间导数移到横向 \(g\)。时间导数没有在 (C6) 中作同样断言。

任给 \(t>0\)，取 \(\ell>0\) 充分大，稍后指定。设 \(|y|\le L_g\) 覆盖 \(g\) 支撑内任意两点之差。取 \(\ell>4L_g+1,\ b_1=4\ell/t\)。把 \(|\widehat g|^2\) 展开为两个非负 \(g\) 的积分，\(y\) 为两点的差。在 \(z=-it\) 后，平均的单壳单 \(y\) 项为
\[
 e^{-A_0tE}\,\mathscr S(rD),\qquad
 \mathscr S(x)=\sinh(x)/x,\quad \mathscr S(0)=1,\quad
 D=\sqrt{B_0^2 t^2-R^2|\ell e_1+y|^2}.
 \tag{C7}
\]
这是对线性指数在二球面取平均，实系数公式按整幂级数延拓到复系数。对每个固定 \(t,\ell\)，充分大 \(R\) 时 \(B_0 t/2\le D\le B_0t\) 且 \(B_0t-D\le C_{t,\ell}\)。

\(\mathcal D(-it,\ell)\) 在此为 \(-(\partial_t+b_1\partial_\ell)\Phi(-it,\ell)\)。把 \(b_1\) 当作在所取点的常数。直接有
\[
    D'=(\partial_t+b_1\partial_\ell)D
       =\frac{B_0^2t-b_1 R^2(\ell+y_1)}D\le B_0 .
\]
最后用 \(B_0(B_0t-D)\le R^2|\ell e_1+y|^2/t\) 和 \(4\ell(\ell-L_g)\ge(\ell+L_g)^2\)。写 \(\mathscr L(x)=\mathscr S'(x)/\mathscr S(x)=\coth x-1/x\)，\(\mathscr L(0)=0\)。它在非负轴上介于零和一之间，且 \(1-\mathscr L(x)\ge c/(1+x)\)，由连续性和无穷远极限即可。故导数后多出的因子满足
\[
       A_0 E-rD'\mathscr L(rD)
       \ \ge\ E+B_0(E-r)+\frac{c B_0 r}{1+B_0rt}\ \ge0 .
 \tag{C8}
\]
当 \(E\ge R^{-2}\) 时右端至少为 \(c_t>0\)，按 \(r<E/2\) 和 \(r\ge E/2\) 分开即可。

又因 \((\log\mathscr S)'\le1\)，取 \(u'=t+C_{t,\ell}\) 充分大，有
\[
 e^{-A_0 t E}\mathscr S(rD)\ge
 e^{-C_{t,\ell}r}e^{-A_0tE}\mathscr S(rB_0 t)
       \ge e^{-A_0u'E}\mathscr S(rB_0u').
\]
这里 \(A_0 E-B_0 r\ge r\)。最右边正是无横向因子的球面均值，控制 (C4) 中 \(u'\) 的均值。\(E<R^{-2}\) 的部分由 \(E^{2K}\) 和 \(\nu_A\) 的总质量控制。于是
\[
             Z_R(u')\le C_{t,\ell}\mathcal D(-it,\ell)
                                      + C R^{2-4K}.
 \tag{C9}
\]
空间导数在 (C8) 中保证所有方向同号。只用时间导数，在小 \(t/\ell\) 处会有错误符号。

## 四　实时间区间上的两个荷

给定 \(T\ge1\)，取 \(\ell\ge100(T+L_0+L_g+1)\)。在 \(|x|\le T\) 的实边界，把 \(\Phi(x,\ell)\) 写成远词
\(D_O=\alpha_{R\ell e_1}P_{R,O}\) 和近词
\(P_{O,x}=\alpha_{-Rx e_0}P_{R,O}\)
的配对乘 \(R^2\) 后的平均。两个导数各带一个 \(R\)。时间导数和空间导数分别由一个固定时间荷和一个固定空间荷的交换子实施。

具体取 [BOOST §三](BOOST.md) 的时间测试 \(R^{-1}\phi(t/R)\)，支撑 \(|t|\le R\)，空间平台在半径 \(4(T+L_0+1)R\)，到 \(5(T+L_0+1)R\) 外为零。沿第一轴以快度 \(\pm\log2\) 把时间荷各 boost 一次，作差除以 \(3/2\)，即为空间荷。其原因是两次所实施的生成元为 \((5/4)\mathsf H\pm(3/4)P_1\)，允许空间号反向。任一 boost 或逆 boost 对 \(\max(|t|,|\mathbf x|)\) 至多放大二倍，近词逆变换后仍受平台覆盖，全部荷与远词类空。它们对整个实区间固定不变，并且
\[
                \|Q_j\Omega\|\le C_T R^2\sqrt{S_N(1/R)}
                          = C_T R^{-1}\sqrt{F_N(R)} .
 \tag{C10}
\]
这里用原场的 [Ward 实施](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L53-L100)，空间组合与 [ALLWORDS §二](../physical-stress87/ALLWORDS.md) 相同。

给复权 \(q(x)\) 支撑于 \([-T,T]\)，令 \(A_q=\int q(x)P_{O,x}\,dx\)，于是 \(A_q^\dagger=A_{\bar q}\)。展开交换子，远词与两者及荷交换，得到
\[
 \left|\int q(x)\mathcal D(x,\ell)\,dx\right|
     \le C_{T,t} R^2\sqrt{F_N(R)}
        \sum_{q'=q,\bar q}\int\|D_O A_{q'}\Omega\|\,dO .
 \tag{C11}
\]
复权的伴随在这里不能舍掉。由类空交换与 (C3)，
\[
 \|D_O^k P_{O,x}\Omega\|^2
       \le \|D_O^{2k}\Omega\|\,\|P_{O,x}^2\Omega\|
       \le C R^{-2k-2}.
\]
先积分 \(x\)，再对 \(\|D_O^j A_{q'}\Omega\|\) 的相邻整数阶用对数凸，最后在 \(O\) 上用 Hölder。若
\[
    R\left(\int\|A_{q'}\Omega\|^2dO\right)^{1/2}\le Y
                  \qquad(q'=q,\bar q),
\]
则 (C11) 右侧至多
\[
             C_{T,t} F_N(R)^{1/2}
                      \|q\|_1^{1/k}Y^{\,1-1/k}.                 \tag{C12}
\]
所有幂数固定。允许有界分段连续权，可用 Riemann 和通过向量与配对极限。

## 五　带有理因子的 Cauchy 公式

给定 \(u\ge0,\ \delta>0\)。记 \(X=F_N(R)\)。由 [BOOST §六](BOOST.md)，\(X\gtrsim R^{6-N}>0\)，只需处理 \(X\le1\)。取 \(h=u/2,\ t=2h+1\)。先把 \(T\) 选得足够大，使 \(T\ge4(t+h),\ 66(t+h)/T<\delta\)，再固定上一节的 \(\ell\) 和 (C9) 中的 \(u'\)。置
\[
 m=\lceil32\log(e/X)\rceil,\qquad
 q_\infty(z)=\frac{(1+i(z+it)/T)^{-m}}{z+it},\qquad
 q(x)=\mathbf1_{[-T,T]}(x)q_\infty(x).
\]
除欲求点 \(-it\) 的留数一之外，其余极点只有上半平面的 \(i(T-t)\)。对 \(\mathcal D\) 在下半平面用 Cauchy 公式，
\[
  \mathcal D(-it,\ell)
       =-\frac1{2\pi i}\int_{\mathbb R}q_\infty(x)
                                \mathcal D(x,\ell)\,dx .
 \tag{C13}
\]
在所固定的每个 \(R\) 上，有理因子全下半平面衰减，\(\mathcal D\) 有界，实边界可从下方取极限。

实线 \(|x|\ge T\) 时，\(|1+i(x+it)/T|\ge5/4\)，故
\[
 |q_\infty(T)|+|q_\infty(-T)|+
 \int_{|x|\ge T}(|q_\infty|+|q_\infty'|)\,dx
                \le C_T(1+m)(5/4)^{2-m}\le C_T X^4 .
\]
积分时保留两个分母幂控制无穷端。由 (C6)，(C13) 截到 \([-T,T]\) 的误差至多 \(C_{T,t}X^4\)。其中时间导数一项先在两段尾部对 \(x\) 分部积分，避免把增长的 \(R\mathsf H\) 范数放进常数。

在 \(|\Im z|\le h\) 内无极点。三条直线 \(\Im z=0,\pm h\) 上的绝对积分均满足
\[
 \int_{\mathbb R}|q_\infty(x+i y)|\,dx
      \le C_{T,t}(1-(t+h)/T)^{-m}
      \le C_{T,t} X^{-\delta}\qquad(y=0,\pm h).
\]
最后用 \(-\log(1-a)\le2a\) 在 \(0\le a\le1/2\) 上的界。因而对 \(Q\ge0\)，按指数的符号分别向上或向下移线，
\[
     \left|\int q(x)e^{\pm iQx}dx\right|
                 \le C_{T,t}\big(X^{-\delta}e^{-hQ}+X^4\big).
 \tag{C14}
\]
这里先对整条实线移线，再扣除实尾部。两种符号同时成立，故 (C14) 可用于 (C12) 的 \(q,\bar q\) 两个向量。谱定理给
\[
                  Y\le C_{T,t}
                 \big(X^{-\delta} Z_R(u)^{1/2}+X^4 Z_R(0)^{1/2}\big).
\]
由 (C9)、(C12)、(C13) 及 \(R^{2-4K}\lesssim X^2\)，
\[
 \boxed{\quad Z_R(u')\le C X^{1/2-\delta} Z_R(u)^{(1-1/k)/2}
                                             + C X^2 .\quad}     \tag{C15}
\]
每走一步可扩大实区间 \(T\) 和横向分离 \(\ell\)。这些都是固定的几何数，对所有充分大的 \(R\) 同时适用。起始平均 \(P_{R,O}\)、横向 \(g\)、实验室时间导数和实 boost 均未改变。

## 六　有限次迭代

从 \(u_0=0,\ Z_R(0)\le C\) 出发，每次按 (C15) 选 \(u_{j+1}\)。若 \(b_0=0,\ b_{j+1}=1/2-\delta+(1-1/k)b_j/2\)，则
\[
 Z_R(u_j)\le C_j X^{b_j},\qquad
 b_j\uparrow (1-2\delta)k/(k+1).
\]
先按所求 \(\epsilon\) 选择固定大 \(k\) 和小 \(\delta\)，再取有限次使 \(b_j>1-\epsilon\)，最后固定所有几何数后才让 \(R\) 增大。由 (C5) 取得 (C1)。在有限剩余半径区间用 \(\nu_A\) 总质量和 \(F_N\) 的共同正下界。单相结论对 \(\mu\) 积分后用凹性，得混合结论。固定紧窗的谱测度可测性来自 [Completed.at_boundary](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L50-L75) 的平移矩阵系数，用 Schwartz 测试、再用单调类延拓。

(C1) 的常数依赖固定词，不能先取随 \(R\) 任意制备的单位向量再把它当成投影范数界。即使非零光锥投影为零，正质量连续谱仍可能趋向原点。实际自旋二 \(F_N\) 是否趋零也未从本页推出。
