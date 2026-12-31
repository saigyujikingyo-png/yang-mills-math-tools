# 辅助横边上的全尺度尾和一阶矩

沿 [#308 Tail 的 M8–M11](../physical-rootmarks308/Tail.md) 及 [Chirp 的 CH3–4、CH6](../physical-rootmarks308/Chirp.md)。令 \(T\) 为源长，\(z=r,\ x=r/2\) 满足 [G7–10](../physical-rootmarks308/Marks.md)。辅助旁观边 \(Y\) 仍可取足够大的固定整数。记 \(a=xYzP_3(x,Y,z)\)，它随层变化，\(a\ge cY\)。本页得到
\[
 W_k=e^{-aT}\sum_{i:k_i=k}e^{x\mu_i(T,Y,z)},\qquad
 \sum_{|k|\ge K}W_k\le C\min(1,T^2/K)\quad(K\ge1).                 \tag{A6}
\]
与 M7 相比删去了独立于 \(K\) 的余项，不限 \(h_n\)。后果为
\[
 \sum_{k\ne0}|k|W_k\le CT^3,\qquad
 \sum_{k\ne0}\sqrt{W_k}\le CT^2,\qquad
 \sum_{k\ne0}|k|^\alpha W_k\le C_\alpha T^{2\alpha}
                                  \quad(0<\alpha<1).              \tag{A7}
\]
这里 \(W_k\) 只对非零整数求和。零整数可能携带整个平台。

## 从三条固定的小旁观边消掉二次以下的项

记 \(Z_y^\theta(T,u)=Z^\theta(u;T,y,z)\)。取 \(q=\lceil T/x\rceil,\ b=T/q,\ 0\le h\le c_0/T,\ s=b-h,\ U_0=b-2h,\ S=T-qh,\ V=2S,\ \phi=-U_0/V\)。令 \(D_y(U)=B_\phi(U,V;y,z)\)，在 \(U\in[U_0,b]\) 变化时保持 \(V,\phi\) 不动。M10 即
\[
 D_y(b)=Z_y^{h/T}(T,s),\qquad
 D_y(U_0)=Z^{-qh/U_0}(S;U_0,y,z).
\]
所有换基先在有理形状上作。对 \(y\in\{1/4,1/2,3/4,1,2,3\}\)，由 [A4 及其后面的斜时间导数界](Axis.md)
\[
      |D_y(U)-h_n|+|\partial_U D_y(U)|\le C e^{B_0 T}.            \tag{A8}
\]
这里 \(B_0\) 与 \(Y\) 无关。在固定上述六条边以后再取 G10 的 \(Y>3\)，使 \(a\ge B_0+1\)。由 M9、M11 及普通首指数在 \(x\) 附近的一致 Lipschitz 界，
\[
 |D_Y(U_0)-h_n|\le Ce^{aT},\quad
 0\le Z_Y(S,U_0)-D_Y(U_0)\le C(qh)^2e^{aT}.                       \tag{A9}
\]

沿 \(y\) 作时间用 CH3–4。每个 \(D_y(U)=\sum_j e^{y\lambda_j(U)}\) 用共同的无时间插入谱，实支满足 \(|\lambda'_j|\le C(M-\lambda_j),\ M=C_1T\)，常数独立于 \(\phi\) 分母。CH4 只需复模的幂和指数率，前置常数允许有平台，见 #308 Tail §2。从 (A8) 有
\[
 \sum_j\lambda_j(U)^2e^{\lambda_j(U)/2}
 \le16[D_{1/4}(U)-2D_{1/2}(U)+D_{3/4}(U)]\le C e^{B_0T}.          \tag{A10}
\]
取 \(c_r=\prod_{1\le j\le3,\ j\ne r}(Y-j)/(r-j)\)，
\[
          f(\lambda)=e^{Y\lambda}-\sum_{r=1}^3 c_r e^{r\lambda}.
\]
二次插值给 \(\sum c_r=1\) 和 \(f(0)=f'(0)=f''(0)=0\)。因此对每个固定 \(L\)，
\[
 (1+|\lambda|)(|f(\lambda)|+|f'(\lambda)|)
                \le C_{Y,L}\lambda^2 e^{\lambda/2}
                                  \qquad(\lambda\le L).           \tag{A11}
\]
在负无穷端直接用最小的指数 1。取固定 \(L_0\ge1\) 充分大使 \(f(\lambda)\ge e^{Y\lambda}/2\) 于 \(\lambda\ge L_0\)。按 (A8)–(A11)，
\[
 \sum_{\lambda_j(U_0)\ge L_0}e^{Y\lambda_j(U_0)}
 \le 2\left|\,[D_Y(U_0)-h_n]-\sum_r c_r[D_r(U_0)-h_n]\,\right|
                         +C_Y e^{B_0T}\le C_Y e^{aT}.              \tag{A12}
\]

沿实支积分 CH4 得
\[
 \lambda_j(U)\le e^{-C(U-U_0)}\lambda_j(U_0)
                      +(1-e^{-C(U-U_0)})M .
\]
若起点小于 \(L_0\)，全程小于 \(L_0+C'\)，故 (A10)–(A11) 控制这些支的 \(\sum_j |f'(\lambda_j)\lambda'_j|\le C_Y T e^{B_0T}\)。其余支仅有限条，起点非负，故全程 \(\lambda_j(U)\le\lambda_j(U_0)+C'\)。反向不等式给 \(\lambda_j(U)\ge-C'\)。由 (A12) 得这些支的绝对导数和至多 \(C_Y T e^{aT}\)。先积有限条支再取极限，由端点绝对可和及 (A8) 补回 \(\sum_r c_r D_r\)，得
\[
                |D_Y(b)-D_Y(U_0)|\le C_Y T h e^{aT}.              \tag{A13}
\]
一阶导数估计中保留了 \(h\) 因子。只用两次小边读数时，减去指数后的导数一般仍有 \(\lambda\) 一次项，(A10) 无法控制该绝对和。

## 补时和求和

M9 以两条轴的割线给
\[
 |Z_Y(T,s)-Z_Y(S,U_0)|\le C_Y(qh+Th)e^{aT}.
\]
由 (A9)、(A13)，\(qh=O(Th)=O(1)\)，得到 \(0\le Z_Y(T,s)-Z_Y^{h/T}(T,s)\le C_Y Th e^{aT}\)。保持角度补时到 \(x\)，非负亏量各项乘以至多 \(\exp[(x-s)A_n]=O(1)\)。实角取连续极限。对 \(K\ge C_0T^2\)，在 \(0\le h/T\le1/K\) 平均，\(|k|\ge K\) 的 \(1-\cos(2\pi k h/T)\) 的均值至少 \(1-1/(2\pi)\)。对较小 \(K\)，由 M8 前的 \(a_Y(b'x)\le a\) 对 \(b'=1,3/2,2\) 及 G15 正首指数版，三次普通读数各满足 \(|Z_Y(T,b'x)-h_n|\le Ce^{aT}\)。L7 给 \(\sum_{k\ne0}W_k\le C\)，证得 (A6)。

令 \(K=2^j\)，在 \(K\le |k|<2K\) 的二进块中，用 (A6) 和 (A1) 的 \(p=2\) 版得总质量至多 \(C\min(1,T^2/K,e^{B_2T}/K^2)\)。到 \(e^{(1+B_2)T}\) 只有 \(O(T)\) 块，每块一阶矩至多 \(C T^2\)，平方根和由 Cauchy 至多 \(C T\)。更大块上用最后一项求几何级数。分数阶矩在 \(T^2\) 处分段即可。这证明 (A7)。
