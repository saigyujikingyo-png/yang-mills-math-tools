# 先取矩阵平方再取 Hilbert–Schmidt 范数

沿用 [第 62 轮 FOURIER (8)–(16)](../variance62/FOURIER.md)、[VOLUME (28)–(30)](../variance62/VOLUME.md) 的一个固定扭转图。四条偶周期在 \([m,2m]\)，\(N\) 是四维点数，常值低模 \(m\max_i|b_i|\le d_a\) 足够小。\(E\) 是横向高模，\(W\) 是高模顶点空间。所有范数取未归一计数测度。令
\[
  \xi\sim\gamma=\mathcal N(0,I_E),\quad R=\iota_E D_b^{-1/2},
   \quad Z=R\xi,\quad K=RR^*,\quad H=H_b,\quad
     \Lambda=(G_0^*G_0)^{1/2}\ \text{在 }W\text{ 上}.
\]
本页 \(H\) 为顶点左逆，与三次作用的 Hessian 无关。写 \(U(y)=J_y^{-1}\mathcal A_{e^y e^b}|_W-G_b\)，\(U_j\) 为其 \(j\) 次齐次项，\(J_y\) 是边指数左乘速度的微分。定义
\[
       L(y)=\Lambda H U(y)\Lambda^{-1},\qquad
                  L_1(Z)=\Lambda H U_1(Z)\Lambda^{-1}.
\]
目标是对任意固定 \(p\ge2\) 得到
\[
 \boxed{\qquad
        \big\|\,\| L_1(Z)^2\|_{\rm HS}\,\big\|_{L^p(\gamma)}
                     \le C_{a,p}\sqrt N .
       \qquad}                                                       \tag{1}
\]
算子 \(L_1\) 一般非正规。以 \(\operatorname{Tr}\big((L_1^*L_1)^2\big)\) 直接代替平方后的二范数会改变收缩次序。

## 1　可和的核

以 \(d(x,y)\) 记最近周期距离，\(h_j(x-y)=(1+d(x,y))^{-j}\)，边用起点编号。各色和方向始终固定有限。所需核上端为
\[
 \|K(x,y)\|\le C_a h_2(x-y),\quad
 \|H(x,y)\|\le C_a h_3(x-y),\quad
 \|(\iota_W\Lambda^{-2}\iota_W^*)(x,y)\|\le C_a h_2(x-y).           \tag{2}
\]
前两项见原 (13)，最后一项相同，因为每个非零扭转频率上的符号是 \(\kappa^{-2}\)，在最小频壳开孔后逐壳乘子与二阶核同阶。各项均允许两个坐标作固定距离的平移。另有
\(\|\Lambda H\|\le C_a,\ \|\iota_W\Lambda^{-1}\|_{2\to4}\le C_a\)，且 \(\iota_W\Lambda^{-1}\) 的逐行二范数一致有界。

在这些四维格上
\[
       (h_3*h_3)(x)\le C h_2(x),\quad
          \sum_x h_5(x)\le C,\quad
          \sum_{x,y} h_3(x)h_3(y)h_3(x-y)\le C.                   \tag{3}
\]
第一式在 \(d(0,x)=r\ge1\) 时先对 \(d(0,y)\le r/2\) 或 \(d(x,y)\le r/2\) 两球求和，每项总和不超过 \(C r^{-3}r\)。球外在 \(d(0,y)\le2r\) 内付 \(Cr^{-6}r^4\)，外部按 \(d(0,y)^{-6}\) 求和。\(r=0\) 由平方可和。最后一式由前两式。无需把扭转相位从不相邻的核中逐项移除。

## 2　矩阵平方的 Wick 估计

将 \(U_1\) 的边公式先按两个端点延拓到全顶点空间。左端算子 \(\Lambda H\) 有统一上界，剩下
\[
   \|L_1(Z)^2\|_{\rm HS}
        \le C_a\|U_1(Z) H U_1(Z)\Lambda^{-1}\|_{\rm HS} .
\]
在全顶点公式中，\(H\) 已输出到 \(W\)。右侧平方先对最后一个顶点指标求和，给第三个核 \(\iota_W\Lambda^{-2}\iota_W^*\)。其余三处边基点记为 \(x,y,z\)。两份 \(U_1\) 各只读本边的 \(Z\)，最外边基点 \(x\) 在平方中出现两次。故平方的期望按逐标量分量可上控为
\[
 C_a\sum_{x,y,z} h_3(x-y)h_3(x-z)h_2(y-z)
    \big[h_2(y-z)+h_2(x-y)h_2(x-z)\big].                           \tag{4}
\]
方括号来自四个因子 \(Z_x,Z_x,Z_y,Z_z\) 的三个 Gaussian 配对。要先取它们乘积的期望，再对结果取绝对值。相邻索引来自每个局部 \(U_1\) 的两个端点，不改变 (2) 的常数。第一项固定 \(x\) 后用 (3) 得 \(\sum_w h_2(w)^3< C\)，第二项直接由两份 \(h_5\) 求和。故 (4) 至多 \(C_a N\)。

每个矩阵元为标准 Gaussian 的二次式。对称化再正交对角化后，中心部分为 \(\sum_j\lambda_j(\xi_j^2-1)\)。固定偶次幂展开时，每个保留的指标至少出现两次，由 \(\sum|\lambda_j|^q\le(\sum|\lambda_j|^2)^{q/2}\)（\(q\ge2\)），其 \(p\) 次矩开根至多 \(C_p\) 倍二次矩开根。常值项同样成立。对所有矩阵元的平方用 \(L^{p/2}\) 三角不等式，再用 (4)，证明 (1)。

## 3　非线性输入的同一上端

令 \(\tau=\beta^{-1/2}\)，\(m\tau\le c_0\)，\(Y\) 为任意边场，各位置的任意固定矩有共同上端，允许它与 \(Z\) 相关。设 \(y=\tau Z+\tau^2Y\)。以下所有小球上界只在事件 \(\mathcal D\subseteq\{\|y\|_4\le\delta_a\}\) 内使用，\(\delta_a\) 使 \(\|L(y)\|\le1/2\)。对每个固定 \(p\ge2\)，
\[
     \big\|1_{\mathcal D}\|L(y)^2\|_{\rm HS}\big\|_{L^p(\gamma)}
                                    \le C_{a,p}\sqrt N\,\tau^2 .    \tag{5}
\]
确实，\(U(y)-\tau U_1(Z)\) 的局部系数模至多 \(C_a(|y_e|^2+\tau^2|Y_e|)\)。先用 \(\|\Lambda H\|\le C_a\)，再用 \(\Lambda^{-1}\) 的行界，得到
\[
 \|L(y)-\tau L_1(Z)\|_{\rm HS}\le
                 C_a\big(\|y\|_4^2+\tau^2\|Y\|_2\big).
\]
右端的每个固定 \(L^p\) 范数至多 \(C_{a,p}\sqrt N\,\tau^2\)。此外
\(\|\tau L_1(Z)\|\le C_a\tau\|Z\|_4\)
的每个固定 \(L^p\) 范数至多 \(C_{a,p}\tau m\)，由 (2) 后的 Sobolev 界与逐点矩可知。把 \(L(y)^2-\tau^2 L_1(Z)^2\) 按两个因子依次相减，一侧用算子范数，另一侧用上述差的 Hilbert–Schmidt 范数，结合 (1) 即得 (5)。

特别地，在 \(\mathcal D\) 上无须分别估计五次以上各个迹。对 \(j\ge4\) 有
\[
             |\operatorname{Tr} L(y)^j|
                \le \|L(y)^2\|_{\rm HS}^2\,\|L(y)\|^{j-4}.         \tag{6}
\]
所以四次起整个对数级数的绝对期望至多 \(C_a N\tau^4\)。
