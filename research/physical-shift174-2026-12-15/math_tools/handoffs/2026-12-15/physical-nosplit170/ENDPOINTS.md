# 只给两对墙的检验

接 [NS40–47](PROFILE.md)。以下无需测每个层的铰链差。每次只给两对真空间片，比较同一外侧事件上的两个标量。既可用作比对数阶更强的充分条件，也可用来检查达到对数阶要付出的代价。

## 1　真实概率公式

取 \(m=4r+1,\ f(b)={\bf1}_{|b|_1\ge2r+1}\)，仍用 NS3 的 \(q>1,r>2q,\theta=1-2q/r\)。记
\[
 Y_{hj}={\bf1}_{r+1\le \sum_{l\ne h}b_{lj}\le3r-1},\qquad
 z^\sigma_d=
 \begin{cases}
  1-P_{d,hj},&\sigma=1,\\
  P_{d,hj},&\sigma=0 .
 \end{cases}                                                      \tag{NS48}
\]
\(z^\sigma_d\) 为给第 \(d\) 层的完整空间片后，若报 \(b_{hj}=\sigma\) 的条件错误概率。这里 \(Y_{hj}=M_h(f,b_{-h,j})^2\)，直接由 NS5 的汉明半径算出。外带必须同时有同号和异号，\(X E Y_{hj}\le C_m Xd_j\le C_m\delta_j\)。其中异号只要求与 \(j\) 不同。

取 \(i\le v<w\le o,\ w-v\ge\eta n,\ 0<\eta\le1\)。在 \([\varepsilon_j,1/2]\) 取 \(s_0<s_1\)，\(\ell_S=\log(s_1/s_0)\)。定义
\[
 \begin{split}
 H_S(z)&=\frac1{\ell_S}\int_{s_0}^{s_1}\min(z/s,1)\,\frac{ds}s\\
 &=\frac1{\ell_S}
    \begin{cases}
      z/s_0-z/s_1,&0\le z\le s_0,\\
      \log(z/s_0)+1-z/s_1,&s_0<z<s_1,\\
      \ell_S,&s_1\le z\le1,
    \end{cases}\\
 R_{hj}^\sigma(v,w;S)
     &=X E\,Y_{hj}\big[H_S(z^\sigma_w)-H_S(z^\sigma_v)\big]\ge0 .
 \end{split}                                                      \tag{NS49}
\]
最后一行是带符号差的期望，不对每个样本取绝对值。给外层以及其他外侧数据，\(z^\sigma_v\) 的条件期望为 \(z^\sigma_w\)。\(H_S\) 是凹函数。对 \(\sigma=1\) 直接取 \(t=1-s\)，对 \(\sigma=0\) 先换 NS1 的互补铰链再取 \(t=s\)，均有
\[
 \sum_{d=v}^{w-1} A_{hd}(t)
  = X E\, Y_{hj}\big[\min(z^\sigma_w,s)-\min(z^\sigma_v,s)\big].
\]
于是 NS44 的积分在这段层上取共同斜率 \(1/[(w-v)\ell_S s]\)，其他层置零，便得
\[
 \boxed{\quad
 K_{hj}(f)\le \frac{l_j}{\eta^2\ell_S}
           \big(\delta_j^q+R_{hj}^\sigma(v,w;S)\big).
 \quad}                                                           \tag{NS50}
\]
两种 \(\sigma\) 各给一个上端。这个换序只对非负的整层期望和有界区间进行，没有对原路径假设后验单调。

## 2　直接的真号上界

先定 \(0<\gamma<1\)，取 \(d_*=X^{-\gamma}\)，固定 \(0<a<b\le\gamma\theta\)，用 \(S=[X^{-b},X^{-a}]\)。选 \(w-v\ge\eta n\) 的整数对，可以针对每个 \(j,h,\sigma\) 独立选。此时在 \(\delta_j\le d_*\) 的全部号上，\(\varepsilon_j\le s_0\)，且 \(s_1\le1/2\)（充分晚）。令
\[
 \mathcal R_X=\sum_j\sum_h
          \min_{\sigma,v,w:\ w-v\ge\eta n} R_{hj}^\sigma(v,w;S).
\]
对坏号也用相同的 NS49 公式。它们只增加非负的量。由 NS4、43、50，
\[
 \boxed{\quad
 p_*\le\mathcal M_X\le C\left[
   X^{-1+\gamma}
   +\frac{\mathcal R_X+X^{-\gamma(q-1)}}{\log X}\right],
        \qquad \mathcal R_X=O_{m}(1).
 \quad}                                                           \tag{NS51}
\]
常数还可依赖固定的 \(a,b,\eta,m,q\)。例如 \(q=2,r=5,m=21,\gamma=1/2\) 时可用 \(S=[X^{-1/10},X^{-1/20}]\)，只测 \(v=i,w=o\) 就能使用此式。若 \(\mathcal R_X=O(X^{-1/2})\) 就有 \(p_*=O(X^{-1/2})\)。若 \(\mathcal R_X=o(1)\) 即有 \(p_*=o(1/\log X)\)。这里没有引入不随格消失的固定后验精度，必须在每个有限格先按上述阈值读数。

## 3　两边都须在同一批原号上出现幂次误差放大

仍假设某子列上 \(p_*\ge c_0/\log X\)，用 NS47 的同一批号与多数票。先于选择墙对及阈值，给每个 \(j\) 固定一处满足 \(K_{hj}(f)\ge c'\delta_j/m\) 的 \(h\)。可再保留固定比例共用同一 \(h\)。固定 \(0<a<b<\theta,\eta>0\)，取 \(S=[X^{-b},X^{-a}]\)，此处 \(b\) 可大于 §2 示例的 \(1/10\)，因 \(\delta_j\le D\log X/X\)。对 \(\sigma=0,1\) 及每个长至少 \(\eta n\) 的墙对，同时有
\[
 R_{hj}^\sigma(v,w;S)\ge c_1\delta_j,\qquad \sigma=0,1 .           \tag{NS52}
\]
由 NS50 及 \(\ell_S/l_j\gtrsim1,\ \delta_j^q=o(\delta_j)\) 直接得到，常数依赖已经固定的参数。

存在 \(c_2,c_3,\xi>0\)，使每个上述墙对、每个 \(\sigma\) 都有
\[
 \boxed{\quad
 \Pr\!\left\{
 \begin{array}{l}
  Y_{hj}=1,\quad b_{hj}=\sigma,\\
  z^\sigma_v\le X^{-a-\xi},\qquad
     X^{-b+\xi}\le z^\sigma_w\le1-c_2,\\
  z^\sigma_v\le X^{-\xi}z^\sigma_w
 \end{array}\right\}\ \ge\ c_3\delta_j/X .
 \quad}                                                           \tag{NS53}
\]
这是两件互斥的真号事件。每件使用同一组原片和相同的外侧条件，各在自己的样本上计数。不同墙对也不要求在同一样本上同时发生。

证明先由 \(0\le H_S\le1,\ XE Y_{hj}\le C_m\delta_j\) 和 NS52 找到固定 \(b_0>0\)，使 \(Y_{hj}=1,\ H_S(z_w^\sigma)-H_S(z_v^\sigma)\ge b_0\) 的概率至少 \(c_1\delta_j/(2X)\)。由 NS49，
\[
 0\le H_S(z)-\frac1{\ell_S}
       \log\!\left(\frac{\max(s_0,\min(z,s_1))}{s_0}\right)
            \le 1/\ell_S.
\]
因此此事件上截在 \([s_0,s_1]\) 的两个值之比至少 \(X^\xi\)，可取 \(\xi=b_0(b-a)/2\)。这同时给两处幂次门槛与比值门槛。给 \(v\) 层及外部数据，\(b_{hj}\ne\sigma\) 的条件概率为 \(z_v^\sigma\)，只损失 \(o(\delta_j/X)\)。最后
\[
 \Pr(Y_{hj}=1,\ b_{hj}=\sigma,\ z_w^\sigma>1-c_2)
          \le c_2 E Y_{hj},
\]
取足够小固定 \(c_2\) 即得 NS53。因为 NS47 的这批号还可保留 \(\sum_j\delta_j\gtrsim1\)，先按 \(h\) 筛时可按该和取最大的一组。每个场至多 \(m/(r+1)\) 个 \(j\) 满足 \(Y_{hj}=1\)，故每一边按这些号取并仍至少有 \(c/X\) 的概率。

这给出直接的否证试验。若在任何给定的这一组固定几何和指数上，一切满足 NS47 规模的同号集合都无法同时提供 NS53 的两边事件，则该列不能维持对数阶。此处不把 [NS20 的普通圆](MODEL.md) 当成反向动力学，也没有证明真实单面作用上的 NS53 失败。
