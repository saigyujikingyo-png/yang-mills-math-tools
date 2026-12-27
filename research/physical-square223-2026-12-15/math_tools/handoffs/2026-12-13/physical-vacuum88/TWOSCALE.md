# 两个长度上的光锥比较

本页的主要估计在单相中成立，常数对每个相相同。混合结论另列。沿用 [BOOST](BOOST.md) 的记号。

## 一　第二个长度

固定 \(d>2,\ N\ge10\)。存在与 \(m\) 无关的有限指数 \(p>0\)，对每个固定 \(m\ge10,\ R\ge2,\ 1\le L\le R\)，
\[
 \boxed{\quad H(dR)\ \le\
   C_m\sqrt{F_N(R)}
       \left(B_m(L)+R^{-1}L^p\sqrt{1+\log R}\right) .\quad}       \tag{D1}
\]
特别，固定单相若 \(c>0\)，有仅依赖于本次运行及 \(N\) 的 \(c_*>0\)，使
\[
                     \liminf_{R\to\infty} F_N(R)\ge c_* .
 \tag{D2}
\]
取固定 \(d,m\)，在 (D1) 先令 \(R\to\infty\) 沿下极限列，后令 \(L\to\infty\)，利用 \(B_m(L)\to c,\ H(dR)\to8c/\pi^2\) 后约去同一正数即得。下界无需预先知道此相在光锥上的权有多大。

证明 (D1)。在 [BOOST §四](BOOST.md) 中，去掉额外的物理时间平均，近远端使用同一探针的平移。作实 boost 之前，先对两端的实验室词各自作一次沿 \(\bar n\) 的平移概率平均，位移为 \(L^2 y\bar n\)，其中 \(y\) 的光滑密度 \(q\) 支撑在 \((-a/20,a/20)\)。实 boost 后仅平移 \(L^2 y\bar n/R\)，几何仍适用。平均是非负的，故 (B13) 原封成立。记新词为 \(P_{R,L}\)，固定的 \(K\) 足以使用 [TRANSVERSE (T3)](TRANSVERSE.md)。

由 (B3) 在 boost 前的谱积分，
\[
 \omega(P_{R,L}^2)=\int d\beta(s)\int d\lambda_s(p)
  (p\cdot n)^4 E^{2K}|\widehat f(E)\widehat f_0(p)|^2
  |\widehat g(Rp_\perp)|^2
  |\widehat q(L^2 p\cdot\bar n)|^2
            \le C_m R^{-2} B_m(L).
 \tag{D3}
\]
事实上 \(p\cdot\bar n=E+p_3\ge s/(2E)\)，且 \(1+L\sqrt s\le C(1+E)(1+L^2 p\cdot\bar n)\)。借 \(\widehat q\) 和 \(\widehat f\) 的任意固定阶迅速衰减提取 \((1+L\sqrt s)^{-m}\) 后，\((p\cdot n)^4/E\le16E^3\) 消去低端奇性，剩余的 \(p_3\) 积分一致有界，横向积分给 \(R^{-2}\)。提高 \(m\) 无须改变 \(K\)。

(T3) 的内部支撑尺度至多 \(1+L^2\)，并且 boost 不改变真空矩。因此
\[
 \|P_{R,L}^2\Omega\|
 \le \sqrt3\,\omega(P_{R,L}^2)
           + C L^p R^{-3}\sqrt{1+\log R}.
\]
远词 \(D_x=\alpha_x P_{R,L}\) 与近词类空，故
\(\|D_x P_{R,L}\Omega\|\le\|P_{R,L}^2\Omega\|\)。
将以上各式代入 (B7)、(B8)、(B13) 给 (D1)。

## 二　慢尾的限制

存在某个固定 \(0<\eta<1\) 使
\[
 H(dR)\le C\sqrt{F_N(R)}
                   \left(H(dR^\eta)+R^{-1/2}\right).
 \tag{D4}
\]
先取 \(L=R^{2\eta}\)，其中 \(2\eta<1,\ 2\eta p<1/2\)。在 \(s\le R^{-2\eta}\) 用 (B4)，其上用
\((1+L\sqrt s)^{-m}\le R^{-\eta(m-10)}(1+L\sqrt s)^{-10}\)，
再取足够大的固定 \(m\)。由 (D1) 得 (D4)。为保持严格的 \(R^{-1/2}\) 余项可在选 \(\eta\) 时留固定裕量。

若某单相 \(F_N(R)\to0\)，此前的简单结论 \(c=0\) 可提高为
\[
          \boxed{\qquad H(R)=o((\log R)^{-A})
                           \quad\text{对每个固定 } A>0 .\qquad}   \tag{D5}
\]
确实令 \(x=\log R,\ f(x)=H(de^x)\)。给定 \(A\)，取充分大的 \(x_0\) 使 \(C\sqrt{F_N(e^x)}\le\eta^{A+1}/2\) 于 \(x\ge x_0\)。以 \(x^{A+1}\) 乘 (D4)，右侧第一项至多为前尺度加权量的一半。迭代到 \([\eta x_0,x_0]\)，余项 \(x^{A+1}e^{-x/2}\) 有界，即得 (D5)。若给定 \(F_N(R)=O((\log R)^{-b}),\ b>0\)，同一论证还给
\[
      H(R)\ \le C_\gamma
       \exp\!\left[-\gamma(\log\log R)^2\right],
          \quad 0<\gamma< b/(4|\log\eta|).
 \tag{D6}
\]
此时乘 \(\exp(\gamma(\log x)^2)\)，第一项的比例至多为常数乘 \(x^{-b/2+2\gamma|\log\eta|}\)。若 \(H(dR)/H(dR^\eta)\) 有正下界且 \(H(dR^\eta)\gg R^{-1/2}\)，则 (D4) 直接给 \(\liminf F_N(R)>0\)，包括固定幂对数慢尾。

(D5) 也给 \(\int_{(0,1]}s^{-2}|\log s|^A(d\sigma+d\rho)<\infty\) 对任意固定 \(A>0\) 成立，用 (B4) 与分部积分。特别当 \(\int_{(0,1]}s^{-3}d\sigma<\infty\) 时，[WINDOWS (W4)](WINDOWS.md) 已保证这个结论的前提。这个临界逆矩推论并未假定迹具有额外正幂逆矩。

## 三　相的顺序

(D1) 逐相积分时，Cauchy–Schwarz 给出的因子是 \(\big(\int B_{m,\xi}(L)^2d\mu\big)^{1/2}\)。若只有混合 \(F_N\to0\)，不能把它改成混合 \(B_m(L)\) 再套 (D4)。以下三个结论不需要这个替换。

* 对未选相量总有
\[
        \liminf F_{N,\rm mix}(R)\ge c_*\,\mu\{\xi:c_\xi>0\}.
\]
用任一实现左端下极限的列，对 (D2) 用 Fatou。可测性由 \(c_\xi=(\pi^2/8)\lim H_\xi(t)\) 得到。
* 若 \(\sup_\xi F_{N,\xi}(R)\to0\)，(D5) 的逐相估计有共同常数，混合量也满足。条件仅对某单相成立时只保证该相结论。
* 若混合 \(\int_{(0,1]}s^{-3}d\sigma<\infty\)，Tonelli 给几乎处处同一有限性，故几乎处处有 (D5)。混合表的共同光锥排除范围见 [CONE](CONE.md)。

纵向极限 \(H(tu)/H(t)\to1\) 只控制每个**固定**的 \(u\)，未自动控制 \(H(dR)/H(dR^\eta)\)。因此 (D4) 没有排除所有慢变函数，更没有从原格直接推出其中任一附加衰减条件。
