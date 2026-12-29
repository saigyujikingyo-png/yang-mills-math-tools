# 双长轴极限的零频谱及正模变换

本轮在[第 112 轮 (O2)–(O10)](../physical-orderaudit112/README.md)的同一剩余表上工作。所有极限都在完成四维原格的实表提取后进行，两个旁观长度 \(Y,Z>0\) 固定。写 \(y=t/x,\ \tau=\alpha+i y\)。取 \(tx\to\infty\) 时按同面积方形作差，得到
\[
 F(y,\alpha)=H(y)+\sum_{m\ne0,i}
 e^{-yW_{mi}+2\pi i m\alpha},\quad W_{mi}\ge 2\pi|m|,\quad
 D=8\omega_0\{0\},\qquad H(y)/y^2\to D\quad (y\to\infty).
                                                               \tag{M1}
\]
无穷根不列入。实 \(F\) 在 \(\tau\) 上模不变且关于 \(\alpha\) 偶，\(F(1,0)=0\)。\(H\) 是全零纵标记的读数，未假定正性、离散性或没有零处原子。本文给出
\[
 \boxed{\quad H''(y)=2D+\int_{(0,\infty)} e^{-yE}\,d\lambda(E),
                 \qquad\lambda\ge0 .\quad}                       \tag{M2}
\]

## 1　先在剩余表上取差，再伸长

固定 \(r>1,\ x>0\)。用 [#108 实倍率 (67)](../../2026-12-14/physical-cusp108/REAL.md) 于时间 \(yx\) 和纵长 \(x\)。在纵长 \(z\) 的普通值中记去掉全部非零纵标记后的函数为 \(G_0(t;z)\)。非零纵标记可跨长度按联合整数和重数配对。因 K52，\(E_i(rx)/r\le E_i(x)\)。两份非零纵标记的差除以 \(yx\)，每一对恰给
\(-\int_{E_i(rx)/r}^{E_i(x)}e^{-yxv}dv\)。从 (67) 扣掉它们，非零纵标记在基时 \(rx\) 的常数只改变积分常数。余下弦仅用纵零根，有非负覆盖数 \(N_0\)。这一分配也可按[相对低端计数 (ZA3)](../physical-zeroaudit113/README.md) 核对，只计阈值处穿过的有限条弦，再扣除非零标记的相应弦。对纵零标记保留原有序比较，阈值远离零时取两端相交的有限窗，靠零的弦用总弦的 \(v\,dv\) 可积性。于是
\[
 \frac d{dy}\frac{G_0(yx;x)-G_0(yx/r;rx)}y
   =x^2[d(x)-r^{-2}d(rx)]+x^2\int_0^\infty v e^{-yxv}N_0(v)\,dv .
                                                               \tag{M3}
\]
此处 \(d(z)=A_G(z,Y,Z)-z^2 B_G(Y,Z)\)，故 \(x^2d(x)\to D\) 由 (L7) 的变量代换及支配收敛。没有分别将 \(G_0\) 的常数、一次项或近零正根当作正量。

左侧未微分的两份读数处在同一面积 \(y x^2\)，故其差除以 \(y\) 逐点趋于 \([H(y)-H(y/r^2)]/y\)。正热变换在此限下可按分布取导。具体地，若 \(g_k\) 逐点收敛，且 \(g'_k\) 为非负测度的 Laplace 变换，则 \(g'_k(b)\le 2[g_k(b)-g_k(b/2)]/b\)，给每个 \(b>0\) 的统一界。以 \(e^{-bE}\) 加权提取，尾在较小的 \(b\) 上控制，沿可数 \(b\downarrow0\) 共用。同样的界给一切更大时间的各阶局部导数。于是极限函数的导数仍为非负测度的热变换。先从 (M3) 减去常数导数部分所对应的线性函数，得到
\[
 \frac d{dy}\frac{H(y)-H(y/r^2)}y-D(1-r^{-4})
               \quad\text{是非负测度的热变换}.                    \tag{M4}
\]
函数 \(H\) 的光滑性并不需要另外假设。由 (O4) 它在 \(0<y<1\) 为实解析，在 \(y>1\) 用反演，\(y=1\) 附近可由任一固定 \(r>1\) 的 (M4) 连同 \(H(y/r^2)\) 得到。现在将未微分的差除以 \(1-r^{-2}\)，送 \(r\downarrow1\) 并再用一次上述闭性，得 \(H''-2D\) 为非负测度的热变换。若该测度在零处有正质量，积分两次会与 (M1) 的大时间极限矛盾，故得 (M2)。

## 2　左右温度独立

置 \(l=y-i\alpha,\ r=y+i\alpha,\ u_i=(W_i+2\pi m_i)/2,\ v_i=(W_i-2\pi m_i)/2\)。在两右半平面上有全纯函数
\[
 \begin{split}
 \mathcal F(l,r)&=H((l+r)/2)+\sum e^{-l u_i-rv_i},\\
 \mathcal W(l,r)&=\partial_l\partial_r\mathcal F(l,r)
    =D/2+\tfrac14\int e^{-(l+r)E/2}\,d\lambda(E)
                                  +\sum u_i v_i e^{-l u_i-rv_i}.
 \end{split}                                                      \tag{M5}
\]
\(H\) 用 (M2) 积分两次，余项用较短实时间的正热和。所有求和仍只含非零自旋，重数为正整数。保持 \(r=\bar l\) 的实开集唯一确定全纯延拓，由原模不变性得到
\[
 \mathcal F(l,r)=\mathcal F(1/l,1/r)=\mathcal F(l+i,r-i),
 \quad
 \mathcal W(l,r)=(lr)^{-2}\mathcal W(1/l,1/r)
                  =\mathcal W(l+i,r-i).                          \tag{M6}
\]
特别 \(\mathcal W\) 是非负二维测度的 Laplace 变换。处在 \(u_i v_i=0\) 的纯单边项从混合导数消失，仍保留在 \(\mathcal F\)。本页不据此断言 \(D\) 严格正。
