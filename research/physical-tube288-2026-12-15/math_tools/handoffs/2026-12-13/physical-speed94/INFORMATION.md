# 同一热圆上任意间距的完整片互信息

记总长 \(R\)，片间距 \(0<b\le R/2\)。同一空间与裸参数，沿用 [CONTACT](CONTACT.md)。
记 \(H_R=S_R(R)+R e_R\) 为整个热谱的 Shannon 熵，
\(I_b=I(X_0;X_b)\) 为**整片**互信息。对任意可用有限格，
\[
 \boxed{\qquad I_b\ge S_R(R)+(R-2b)e_R
       ={2b\over R}S_R(R)+\left(1-{2b\over R}\right)H_R .\qquad}    \tag{67}
\]
这把 [第 91 轮一项下端](../physical-stein91/THERMAL.md) 中
\(d=R/2-b\) 乘平均能量的系数从 \(d\) 提高为 \(2d\)。
这里不取细化，也无需 \(b\) 的短圆与长圆配分差数据。
\(H_R\) 保留有限格的全部重数。

## 1　余量的正分解

令 \(\pi(x)=K_R(x,x)/Z_R(R)\)。
\(p(x,z)\) 为 (62) 的真实两片律，取
\(j(x,z)=\sqrt{\pi(x)\pi(z)}K_b(x,z)\)。
因转移算子范数为一，\(0<\int j\le1\)。
把 \(g_b\) 与 \(\widetilde g_b\) 按 [TANGENT](TANGENT.md) 定义，有
\[
 I_b-S_R(R)-(R-2b)e_R
   =\widetilde g_b+2D(p\Vert j)
   \ \ge\ {1\over2}E_\Pi\psi(l)-2\log\int j .                    \tag{68}
\]
\(D(p\Vert j)\) 取未归一的第二参数，即 \(D(p\Vert j/\int j)-\log\int j\)。
直接展开对数得等式。(63) 给第一项的下端，\(b=R/2\) 时该项取零。
无需知道基态波函数。所有报告或离散化的互信息可能变小，故不可直接把左侧换成粗报告。

## 2　为什么系数不能只靠正性提高

固定比率 \(0<x\le1/2,\ b/R\to x\)，可用 \(b=\lfloor x R\rfloor\)，取偶整数 \(R\)。
令 \(N=\lceil\exp(R-b+\sqrt R)\rceil\)，在 \(N\) 点均匀空间上取严格正的
Markov 半群
\[
        K_s=\Pi+e^{-s}(I-\Pi)
\]
其中 \(\Pi\) 是常数投影。这是随盒变化的有限态正转移对照。
\(\delta=(N-1)e^{-R}\to0,\ S_R(R)=\log(1+\delta),\
e_R=\delta/(1+\delta)\)。两片边缘均匀。
在 \(p\) 下两片相同的概率为
\[
    q={ [1+(N-1)e^{-b}][1+(N-1)e^{-(R-b)}]\over N(1+\delta)}
      =(1+o(1))\delta .
\]
因为 \(N e^{-(R-b)}\to\infty\)，两因子可同时取主项。
故
\[
 I_b=q\log(Nq)+(1-q)\log[(1-q)/(1-1/N)],
 \quad
 \lim_{R\to\infty}{I_b-S_R(R)\over R e_R}=1-2x .                    \tag{69}
\]
这也覆盖 \(x=1/2\)。因此任一比率处若要把 (67) 的系数再提高一个
固定正比例的 \(R\)，必须使用额外条件。本例没有给出共同的四维局部作用。

## 3　反向付费

若从前缀等方法拿到对 \(I_b\) 的可靠上端，
(67) 给 \(e_R\le[I_b-S_R(R)]/(R-2b)\)，只适用于 \(b<R/2\)。
较小的 \(e_R\) 给 \(D_+(t)\) 的**下端**。
若所需是 \(D_+\) 的上端，应用 [HALF](HALF.md)
或切线的右割线，须保留这一不等号方向。

## 4　相对熵加互信息与热谱相对熵的距离

设 \(u=R/2\)，\(h_v\) 沿用 [DROP (A36)](../../2026-12-12/physical-audit84/DROP.md)，
补 \(h_R=S_R(R)\)。由 (A37) 及给定一端后的开链数据处理，
\(h_v\) 在整数格上凸。最后一个差为 \(h_{R-a}-S_R(R)\)，
也不超过倒数第二个差。(62) 的同一 \(p,q\) 恰有
\[
 I_b+D(p\Vert q)=S_R(2b)+2[h_{R-b}-S_R(R)] .
\]
对 \(h\) 在 \(u,R\) 间取弦、对 \(u-a,u+a\) 取中心斜率，得
\[
 \begin{split}
 D_+(2b)-\epsilon_b &\le I_b-I_u+D(p\Vert q)\\
   &\le D_+(2b)+(1-2b/R)(H_R-I_u),\\
 \epsilon_b&={R-2b\over 2a}D_+(R-2a)\ \ge0 .                      \tag{70}
 \end{split}
\]
确实，上端用 \(h_{R-b}-S_R(R)\le(b/R)(I_u-S_R(R))\)，
下端用
\[
 h_u-h_{R-b}\le{u-b\over 2a}(h_{u-a}-h_{u+a})
               \le{u-b\over 2a}[S_R(R-2a)-S_R(R)] .
\]
原 \(u\) 处的完整片
[Holevo 上端](../../2026-12-12/entropy-forces/HEAT.md)
给 \(I_u\le H_R\)。在每固定物理盒的稍短热时上端下，
\(\sup_b\epsilon_b=O_R(a)\)。
(67)–(70) 在 \(b=u\) 的 \(t=R\) 情形使用 \(p=q\)，不需要零步的严格正核。
