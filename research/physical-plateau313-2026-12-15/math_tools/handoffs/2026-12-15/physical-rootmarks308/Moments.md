# 同一指数率控制全部固定阶横动量矩

沿[首页](LineMain.md)的实表。此页不要求长边 \(s\) 与峰时 \(T\) 有关系。令 \(x\) 属于任意预定正紧段，\(s\ge1\)，两条旁观边一。沿其中一条的平移角为 \(\psi\in\mathbb R/\mathbb Z\)，其真实整数标记为 \(l\)，记
\[
 Y_\psi(s)=\sum_i e^{x\mu_i(s)+2\pi i l_i(s)\psi}.
\]
**目标。** 有 \(B\) 与矩阶无关，每个固定正整数 \(d\) 有 \(C_d\)，使
\[
  \sum_i |l_i(s)|^{2d}e^{x\mu_i(s)}\le C_d e^{Bs}.
                                                               \tag{L369.3}
\]
特别对任意固定 \(D\)，\(\mu_i(s)\ge-Ds\) 的全部根均有
\[
          \sup_i s^{-1}\log(2+|\ell_i(s)|_\infty)=o(1)
          \quad(s\to\infty).
                                                               \tag{L369.4}
\]
上确界只取所述窗。这里和下文的 \(o(1)\) 对充分晚层一致。此页没有给纵整数 \(k\) 同一上端。

## 1　先允许粗指数率依赖矩阶

按 [#307 R1](../physical-axialband307/Transverse.md)，对每个固定 \(d\) 有
\[
         \|Y_\psi(s)-h_n\|_{C^d(\psi)}\le C_d e^{B_d s}.
                                                               \tag{L369.5}
\]
R1 的 \(y\) 可在任意固定正紧段。其零阶部分也可由 A277.2 从一时沿长边割线、二阶导积分和 [#120 L7](../physical-long120/README.md) 的非零热权上端得到。只在固定物理前缀消去一格亏量。正阶就是对原整数标记逐项求导。

对于有理 \(\psi\)，用 [#107 (17)–(19)](../../2026-12-14/physical-mark107/README.md) 把 \(s\) 作为时间。真实空间中有一根带旁观位移的周期，得到正整数谱 \(Y_\psi(s)=\sum_i e^{s\lambda_i^\psi}\)。取 \(\eta\in[1,2]\)，\(r_i=e^{\eta\lambda_i^\psi}\)，\(f(r)=r^2(1-r)^2\)。有
\[
       0<r_i\le C,\qquad
       \sum_i f(r_i)
           =Y_\psi(2\eta)-2Y_\psi(3\eta)+Y_\psi(4\eta)\le C.
                                                               \tag{L369.6}
\]
首项用 #107 (19)，第二项用短时的统一上端，消去 \(h_n\)。没有把此谱和普通截面逐根对应。

## 2　混合系数用同一个半径

固定 \(a\in\{0,1,2,3\}\)。在有理角上作
\[
  D_a(z,w;\psi)=\prod_i[1-f(r_i)(z+w r_i^a)]
      =\sum_{p,q\ge0} d_{pq}(\psi)z^p w^q.
\]
由 (L369.6) 对 \(j=p+q\ge1\) 有 \(\|d_{pq}\|_\infty\le C^j/j!\)，二项式因子已吸收到 \(C^j\) 中。另一方面，
\[
  -\log D_a=\sum_{j\ge1}\frac1j\sum_{q=0}^j{j\choose q}
                     z^{j-q}w^q\sum_i f(r_i)^j r_i^{aq}.
\]
右端混合幂和是
\[
   \sum_{b=0}^{2j}(-1)^b{2j\choose b}
      [Y_\psi((2j+aq+b)\eta)-h_n].
\]
每个 \(C^d\) 范数按 (L369.5) 至多 \(C_d^j\)，所用时长均在 \([1,14j]\)。故先在可依赖 \(d\) 的小双圆盘，右端有 \(C^d\) 一致收敛，取指数再用 Cauchy 得 \(\|d_{pq}\|_{C^d}\le (C'_d)^j\)。这也将系数定义到全实角，零阶的阶乘界由稠密性保留。未要求无理角另有切口谱。

对一维周期函数 \(g=d_{pq}\) 和 \(d\ge1\)，在 \(0,h,\ldots,(2d-1)h\) 的平移点作 Taylor 展开，用 Vandermonde 逆得
\[
   \|g^{(d)}\|_\infty\le C_d
     (h^{-d}\|g\|_\infty+h^d\|g^{(2d)}\|_\infty).
\]
取 \(h=(j!)^{-1/(2d)}\)，各阶分别应用，得
\[
             \|d_{pq}\|_{C^d}\le C_d^j/\sqrt{j!}.
\]
从而 \(D_a\) 在每个固定双圆盘都有一致 \(C^d\) 上端，所有固定阶同用一份域。由零阶阶乘界可取 **与 \(d\) 无关** 的 \(0<\rho<1\) 使 \(|D_a-1|\le1/2\) 于 \(|z|,|w|\le2\rho\)。于是
\[
 -\partial_w\log D_a(z,0;\psi)
    =\sum_{b\ge1} z^{b-1}\sum_i r_i^a f(r_i)^b .
\]
商的每阶角导数在 \(|z|\le\rho\) 上一致有界。Cauchy 得
\[
        \left\|\sum_i r_i^a f(r_i)^b\right\|_{C^d}
                           \le C_d\rho^{-b}\qquad(b\ge1).
                                                               \tag{L369.7}
\]
实角仍按前述有限热迹表达式定义各系数。

## 3　补回普通幂

在形式多项式中用
\[
               r^4=f(r)+2r^3-r^2
\]
把 \(r^N\) 递推写成 \(\sum_{a=0}^3\sum_{b\le N}c_{ab}r^a f(r)^b\)。每步乘一个 \(r\)，仅对原来的 \(a=3\) 项代换一次，故 \(\sum|c_{ab}|\le4^N\)。对 \(N\ge1\)，\(c_{00}=0\)，且 \(\sum_{a=1}^3c_{a0}=1\)，分别代 \(r=0,1\) 即知。因而
\[
 Y_\psi(N\eta)-h_n
    =\sum_{a=1}^3 c_{a0}[Y_\psi(a\eta)-h_n]
       +\sum_{a=0}^3\sum_{b\ge1}c_{ab}\sum_i r_i^a f(r_i)^b .
\]
先在有理角按谱求和，再用连续性。由 (L369.5) 的固定三时长及 (L369.7)，左侧 \(C^d\) 范数至多 \(C_d(4/\rho)^N\)。取 \(N=\lfloor s\rfloor,\ \eta=s/N\)，在零角取 \(2d\) 阶导数得到 (L369.3)，其中可取 \(B=\log(4/\rho)\)。

对 \(\mu_i\ge-Ds\)，单个 \(l_i\ne0\) 满足
\[
  2d\log|l_i|\le (B+xD)s+\log C_d .
\]
先让 \(s\to\infty\)，再增大固定 \(d\)。交换两条旁观轴即为 (L369.4)。这里从各阶不同的指数率过渡到公共指数率是必要的一步，单用 R1 的原结论不够。
