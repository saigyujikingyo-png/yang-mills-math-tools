# 放开不同数目的轴与原方体互信息

取 [ANGLE](../physical-cooling85/ANGLE.md) 中同一张具有全无限零归一的实形状表。写
\[
 P_j(T)=p(T^{\times j},\infty^{\times(4-j)}),\quad P_0=0,\qquad
 a=T^4P_1,\quad c=T^4P_2,\quad b=T^4P_3,\quad A=T^4P_4 .
\]
点表示 \(d/d\log T\)。以下常数不以同一族内所取的表为参数。

## 1　同步改变周期

对 \(j=1,2,3\) 令 \(d_j=2\)，对 \(j=4\) 令 \(d_j=1\)。取 \(0<r<T\) 及 \(\rho=(r/T)^{d_j}\)，有
\[
 P_j(T)\le \rho^j P_j(r)+(1-\rho^j)P_{j-1}(r),\qquad
 \dot P_j(T)\le -j d_j[P_j(T)-P_{j-1}(T)] .                     \tag{L1}
\]
事实上单轴伸长的插值权为 \(\rho\)。有别的无限轴时由 [COOL (8)](../physical-cooling85/COOL.md)，全有限时由真空归一对数迹随时间非增。每一步把剩余无限端按单调性上控为 \(P_{j-1}(r)\)。逐轴做完即得第一式。各轴在正紧区间局部 Lipschitz，可用 [第 84 轮 (A44)](../physical-audit84/SCALES.md)，或用较短时的迹凸性取统一割线界。第二式在几乎处处成立，故可积分。

设
\[
                   L=\lim_{T\to\infty}T e_p(T)\in[0,\infty).
\]
用 (L1) 对 \(T^{jd_j}P_j(T)\) 积分，依次有
\[
 \limsup T^2P_2\le2L,\qquad
 \limsup T^2P_3\le3L,\qquad
 \limsup T^2P_4\le6L .                                           \tag{L2}
\]
每一步系数是 \(jd_j/(jd_j-2)\)。特别是单无限热压的 \(o(T^{-1})\) 衰减与立方表 \(o(T^{-2})\) 等价。后者蕴含全部固定比例矩形的同一次数改进。这里 \(P_1\) 的定义含三根无限周期。

## 2　只留两根有限轴的对数判据

以下条件足以推出整数平台和各支撑相的共同正隙，后一句需要 \(p\) 是同一提取的第二层聚点。
\[
                   \boxed{\quad \limsup_{T\to\infty}
                  (\log T)\,T^4 p(\infty,\infty,T,T)<1/8.\quad}   \tag{L3}
\]
由 (L1)，\(\dot b\le-2b+6c\)，故若 \(\limsup c\log T=C_0<1/8\)，则 \(\limsup b\log T\le3C_0\)。只用 [BARRIER (34)](../physical-cooling85/BARRIER.md) 到这里可得 \(C_0<1/12\) 的版本。下面利用另一个热时长。

取 [ENERGY (E1)–(E3)](ENERGY.md) 的 \(x=Y=Z=T,\ r=\alpha T,\ v=\sigma T\)，其中 \(0<\alpha<1<\sigma\) 固定。写 \(U=T M_{T,T,T}(T)\)，于是 \(T g(T)=b-c\)，且 \(T B\le\alpha^{-3} b(\alpha T)\to0\)。只在 \(\dot A\ge0\) 处估计，故由 \(\dot A=4(b-U)\) 有 \(U\le b=o(1)\)。此时
\[
       q_j(v)/q_j(T)\le\exp[S(T)-S(v)]\le e^{(\sigma-1)U}<2
\]
对全部有限能级成立。这里的 \(S,q_j\) 均用同一固定空间。故
\(\sum_j E_j|q_j(v)-q_j(T)|\le M_{T,T,T}(T)\)，
在 (E2) 的证明中由此节省一个平均能。准确地，
\[
 (1-\sigma^{-2})(b-c)
    \le\left[1+\frac{1+2(\sigma-1)T B}{1-\alpha}\right]U .
\]
先送 \(T\to\infty\)，再取 \(\alpha\) 小、\(\sigma\) 大。在上行点得到
\(\dot A\le 2(b+c)+o(b)\)，下行点自动满足上界。因此
\[
        \limsup_{T\to\infty}(\log T)\dot A(T)\le 8C_0<1.
\]
这给 \(A(T)\le (1-\varepsilon)\log\log T+C\)，从而 \(e^{A(T)} b(T)\to0\)。用 [BARRIER (35)–(36)](../physical-cooling85/BARRIER.md) 和 [INTEGER](../physical-cooling85/INTEGER.md) 即得结论。没有从一阶幂界推出 (L3)。

另一个无需点态速率的条件是 \(\int_1^\infty c(T)\,dT/T<\infty\)。积分 \(\dot b\le-2b+6c\) 给 \(b\) 可积，[BARRIER §2](../physical-cooling85/BARRIER.md) 已够用。

## 3　原 Wilson 盒的两片

在 [DROP (A36)–(A38)](../physical-audit84/DROP.md) 的符号下，原周期 \(R\) 上，整格 \(1\le s\le R/2\)，有
\[
  I_s\le S(2s)+2[S(R-s)-S(R)] .                                   \tag{L4}
\]
将 \(I_s=h_s-h_{R-s}+2h_{R-s}-S(R)\) 分组，前一差用逐点平方密度的相对熵，后一项用 \(h_{R-s}\le S(R-s)\)。由 [COOL (12)](../physical-cooling85/COOL.md)，对固定 \(R\) 先细化，\(S(R-s)-S(R)\le s H(R-s)/(R-s)=O(sR)\)。再用 [PRESSURE (P9)](../physical-thermal85/PRESSURE.md)，得
\[
   \limsup_N [R^{-3} I_s-e_{R,N}(2s)]\le C s/R^2 .                \tag{L5}
\]
第一个热时长为两倍间距。若在一个固定的第二层聚点 \(p\) 上取相应子列，固定 \(s\) 后可把右端误差消去，得互信息密度的上极限至多 \(e_p(2s)\)。若 \(L=0\)，对应子列的 \(I_s/R^3\) 即有 \(o(s^{-1})\) 的两层上端，由离散凸性还得 \((I_s-I_{s+1})/R^3=o(s^{-2})\)。这不是对任意别的聚点作同一断言。

原片另有一项更高阶的信息量。记
\[
 c_l^{\rm cond}=I(X_0:X_l\mid X_{-1}),\qquad
 B_l=I(X_0:X_l\mid X_{-1},X_{l+1}).
\]
钉住 \(X_{-1}\) 后其余弧为开链，故
\(B_l=c_l^{\rm cond}-c_{l+1}^{\rm cond}\ge0\)。
取 \(3\le s,\ 2s+1\le R\)。由 (A37)，
\[
  0\le c_s^{\rm cond}\le h_s-h_{s+1}
           \le h_{\lfloor s/2\rfloor}/(s-\lfloor s/2\rfloor).
\]
由 \(h_l\le S(l)\)、(11) 和望远镜得到
\[
  \limsup_N\frac{1}{s R^3}
               \sum_{l=s}^{2s-1} B_l\le C/s^3 .                  \tag{L6}
\]
这是双端条件互信息的区间平均。没有证成逐点三次幂或同一项在正谱窗中的逐点下端。原格全片的 Markov 性在这里不可删掉。
