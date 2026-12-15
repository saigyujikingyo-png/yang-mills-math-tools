# 固定质量窗全部旁观动量的联合极限

沿用 [纵长比较 (L1)–(L5)](LIGHT.md)。本页 \(a\) 是相对于纵向的质量平方，包含旁观动量。令 \(\omega_h\) 是[#109 长轴 (D16)–(D17)](../../2026-12-14/physical-double109/THRESHOLD.md) 中按旁观整数 \(h\in\mathbb Z^2\) 分解的质量平方测度，因 (K42) 支撑在 \(a\ge|2\pi h/(Y,Z)|^2\)。这里**不除以** \(YZ\) 或 \((2\pi)^3\)，纵向动量按弧度计，\(p=2\pi m/S\)。包括 \(h=0\) 行。令
\[
  u_i=\frac{2\pi m_i}S,\quad v_i=\frac{S}{2x}(E_i-P_i),\quad
                   a_i=E_i^2-P_i^2=4u_iv_i+4x^2v_i^2/S^2 .
\]
对每个固定 \(x>0\)，在 \(S\to\infty\) 有
\[
 \boxed{\quad
 \frac1{S^2}\sum_{m_i>0}\delta_{(u_i,v_i,h_i)}
    \ \rightharpoonup\
 \sum_h 2u\,du\int\delta_{a/(4u)}(dv)\,d\omega_h(a)\ \delta_h ,
 \qquad u>0 .
 \quad}                                                            \tag{L6}
\]
收敛为乘任一 \(e^{-t(u+v)}\), \(t>0\) 后的有限测度弱收敛，在 \(u,v\ge0\) 上成立，极限无 \(u=0\) 部分。等价地在正纵向动量有界且离零，质量平方有界时，\((u_i,a_i,h_i)\) 的极限恰为 \(2u\,du\,d\omega_h(a)\)。质量端点上若有原子则取开、闭窗的相应单侧结论。

## 1　总质量的核算

记 \(\omega=\sum_h\omega_h\)，\(\varrho=\sqrt{p^2+a}\)。按 (D16) 及 [#108 (10)](../../2026-12-14/physical-cusp108/README.md) 有
\[
 d(t)=2\int d\omega(a)\int_{\mathbb R}(\varrho+1/t)e^{-t\varrho}\,dp
     =8\int d\omega(a)\int_0^\infty u e^{-t(u+a/(4u))}\,du .         \tag{L7}
\]
第二式先对 \(a>0\) 固定，将 \(p e^{-t\varrho}\) 的导数积分，故 \(1/t\) 一项可换为 \(p^2/\varrho\)。取
\(p=u-a/(4u),\ \varrho=u+a/(4u)\)，有 \(dp=\varrho\,du/u\)。
换元后 \(\varrho^2+p^2=2(u^2+(a/(4u))^2)\)，两项由 \(u\leftrightarrow a/(4u)\) 给相同积分。\(a=0\) 直接算，等式两边内含常数均为 \(8/t^2\)。故 (L6) 的候选极限与 (L1) 确定的总热和完全相同。

## 2　临时伸长到和助推量同阶的空间

取固定 \(b\ge2\)，把 \(x\) 增大至 \(X=S/b\)。\(u_i,h_i\) 不变，\(v_i\) 按 (K52) 只会下降。伸长后 \(P_i(X)=b u_i,\ v_i'=b(E_i(X)-P_i(X))/2\)。对任一 \(A,B>0\)，任一固定 \(h\) 或全体旁观整数，有
\[
 \begin{split}
 \lim_{S\to\infty} S^{-2}
  \sum e^{-A u_i-Bv_i'}
 =\frac{2}{b^2}\int d\omega_h(a)
 \int_0^\infty\left(\varrho+\frac2{Bb}\right)
           e^{-A p/b-Bb(\varrho-p)/2}\,dp .                        \tag{L8}
 \end{split}
\]
总和时将 \(\omega_h\) 改为 \(\omega\)。这是直接用 (D16) 的时间 \(Bb/2\)，保留 \(p>0\)。\(p=0\) 在极限中为零质量，不会留下纵零频率。因 \(A p/b+Bb(E-p)/2\ge\min(A/b,Bb/2)E\)，每个固定 \(b\) 的远尾用 (D16) 的普通热权一致支付。沿 \(p=bu\) 换元，
\(b(\varrho-p)/2=a/[2(\sqrt{u^2+a/b^2}+u)]\)。
令 \(b\to\infty\)，(L8) 趋于
\[
             2\int d\omega_h(a)\int_0^\infty
                        u e^{-A u-Ba/(4u)}\,du .                   \tag{L9}
\]
合法的支配函数为 \(C_{A,B}(1+u+\sqrt a)e^{-c_{A,B}(u+\sqrt a)}\)。在 \(u\ge\sqrt a\) 用第一项指数，在另一段用第二项。关于 \(\omega\) 可积由 (L7) 第一式在 \(|p|\le1\) 上得到。

## 3　回到同一个有限空间

在 (L8) 用 \(A=B=t\) 取总和。由于 (L1)、(L2)、(L7)，
\[
   \lim_{b\to\infty}\limsup_{S\to\infty}
       S^{-2}\sum_{m_i>0}e^{-tu_i}(e^{-tv_i'}-e^{-tv_i})=0 .        \tag{L10}
\]
各项同号，任取 \(h\) 也成立。对于任意固定 \(A,B>0\)，用 \(t=\min(A,B)\) 和
\[
  e^{-Au}(e^{-Bv'}-e^{-Bv})
    \le(B/t)e^{-tu}(e^{-tv'}-e^{-tv}),\qquad 0\le v'\le v ,
\]
即得原空间热和的极限为 (L9)。在乘 \(e^{-t(u+v)}\) 后，由半时间控制无穷尾，两个实参数的 Laplace 唯一性给弱极限。所有单行极限质量之和等于总极限质量，故旁观标记也紧。原 \(a_i\) 公式在紧段上误差一致消失。换成 \((u_i,a_i)\) 的紧支撑测试时需 \(u_i\) 离零，使 \(v_i\) 受控。以上证明先固定 \(x,Y,Z,G\)，再固定 \(b\)，先送 \(S\to\infty\) 后放开 \(b\)。没有对联合增长的长宽比擅用长轴公式。
