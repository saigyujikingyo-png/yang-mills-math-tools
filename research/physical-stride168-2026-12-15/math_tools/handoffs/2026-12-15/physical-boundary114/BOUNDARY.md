# 复时间边界与正频原子

## 1　同一张模变换表

取 [M1–M6](../physical-modular113/POSITIVE.md) 中已经取过双长轴极限的表，固定两条旁观边和原提取历史。先取该极限，以下仅在这一张表上改变实参数和复参数。记 \(c(t)=H(t/2)\)，\(D=8\omega_0\{0\}\)，\(u=(W+2\pi m)/2,\ v=(W-2\pi m)/2\)。\(m\ne0\) 的根按正整数重数逐项计入。写
\[
 \begin{split}
 f(l,r)&=\partial_l\partial_r\mathcal F(l,r)
       =c''(l+r)+\sum_{m\ne0,i} u v\,e^{-lu-rv},\\
 c''(w)&=\frac D2+\frac14\int_{(0,\infty)} e^{-wE/2}\,d\lambda(E),\qquad
 f(l,r)=(lr)^{-2}f(1/l,1/r).
 \end{split}                                                       \tag{B1}
\]
在两右半平面上成立。贴锥根 \(uv=0\) 从这个混合导数消失。用 \(\mu\) 表示 (B1) 在 \((u,v)\) 上的正测度，特别地 \(\mu(\{(0,0)\})=D/2\)。它的两个边际不必有限。

**结论。** 若 \(\mu\) 在第一坐标的某个严格正频率 \(p\) 有质量，即对某个 \(x,B>0\)
\[
       w_p=\int_{\{u=p\}}e^{-xu-Bv}\,d\mu(u,v)>0 ,
\]
则存在 \(C>0,T_0<\infty\)，使每个 \(T\ge T_0\) 均有
\[
   c''(T)\ge C T^{-3/4},\qquad c'(T)\gtrsim T^{1/4},
       \qquad H(T)\gtrsim T^{5/4}.                                \tag{B2}
\]
常数可以依赖这张表、\(p,x,B\)。若要用反面，沿一列 \(T\to\infty\) 有 \(T^{3/4}c''(T)\to0\) 就足以消掉所有严格锥内的根和 \(\lambda\) 的所有正原子。此时 \(D=0\)，[纯光状的整数障碍](../physical-rigid113/README.md)又消掉贴锥根，故 \(\mathcal F=0\)。最后一步也可以只用该稿 §2.3 的结论及 (M6)，当角向各行消失时，\(c(l+r)=c(1/l+1/r)\) 迫使 \(c\) 为常数，再用 \(\mathcal F(1,1)=0\)。没有假定零行是离散的。

## 2　实部保持为正的反演

固定非负光滑函数 \(\phi\) 支撑于 \((1,2)\)，积分一。实数 \(R\to\infty\)，取
\[
     I_R=\int_1^2\phi(t)e^{ipRt}f(x+iRt,B)\,dt .
\]
不作延拓到虚轴。由 \(e^{-xu-Bv}\mu\) 有限，逐频积分和支配收敛给 \(I_R\to w_p\)，这一步容许正频率本身落在连续谱的支撑里。

对同一个 \(I_R\) 用 (B1) 反演。设 \(\epsilon=x/R,\ z=u/R^2\)，则
\[
 \begin{split}
 I_R &=\frac1{B^2R^2}\int e^{-v/B} K_R(u/R^2)\,d\mu(u,v),\\
 K_R(z)&=\int_1^2 \frac{\phi(t)}{(\epsilon+it)^2}
           \exp\!\left(-\frac{xz}{\epsilon^2+t^2}\right)
           \exp\!\left(iR\left[pt+\frac{zt}{\epsilon^2+t^2}\right]\right)\,dt .
 \end{split}                                                       \tag{B3}
\]
这里 \(1/(x+iRt)\) 的虚部为负，所以相位中第二项取正号。

若 \(R\ge\max(1,4x)\)，有
\[
                |K_R(z)|\le C_{p,x,\phi} R^{-1/2} e^{-xz/10}
                 \qquad (z\ge0).                                  \tag{B4}
\]
确实，振幅的上确界与一阶导数积分之和至多 \(C(1+xz)e^{-xz/5}\)。写 \(\psi(t)=pt+zt/(\epsilon^2+t^2)\)，则
\[
 \psi'(t)=p+\frac{z(\epsilon^2-t^2)}{(\epsilon^2+t^2)^2},\qquad
 \psi''(t)=\frac{2zt(t^2-3\epsilon^2)}{(\epsilon^2+t^2)^3}.
\]
若 \(0\le z\le p/2\)，则导数单调且不小于 \(p/2\)，一次分部积分给 \(O_p(R^{-1})\) 的因子。其余区间二阶导数至少 \(c p\)，删去 \(|\psi'|\le R^{-1/2}\) 的长度 \(O_p(R^{-1/2})\)，两侧再用一次分部积分。这也给出了 (B4) 所需的统一常数。

## 3　由单个原子付全尺度热费用

由 (B3)–(B4) 及正性，
\[
 \frac{w_p}{2}\le |I_R|
     \lesssim_{p,x,B,\phi} R^{-5/2} f(x/(10R^2),1/B)
     \lesssim_{p,x,B,\phi} R^{3/2} f(10R^2/x,B).                    \tag{B5}
\]
右端的实反演在 (B1) 使用第二次。若 \(f(t,B)-c''(t+B)\) 对 \(t\to\infty\) 有统一正指数衰减，则 (B2) 立即成立。一般情形要处理 \(m<0\) 的根，它们可以任意靠近 \(u=0\)。对 \(t\ge1\)，由 \(u e^{-tu}\le 1/(et)\) 以及 \(m<0\) 时 \(v\ge W/2\) 得
\[
 \sum_{m<0,i} uv\,e^{-tu-Bv}
     \le \frac1{et}\sum_{m<0,i}v e^{-Bv}=O_B(t^{-1}).
\]
另一半有 \(u\ge 2\pi\)，用固定正时间的热和即可。于是
\[
 f(t,B)=c''(t+B)+O_B(t^{-1}),\qquad t\to\infty.                    \tag{B6}
\]
这里的常数不随 \(t\) 变化。[R4](../physical-rigid113/README.md) 保证所用各热和有限。以 \(t=10R^2/x\) 代入 (B5)，误差乘 \(R^{3/2}\) 仍趋零，且 \(R\) 可取所有充分大的实数。积分两次给 (B2)。

若 \(D=0\) 且有正原子，(B2) 特别给出
\[
  \int_{(0,1]} E^{-3/4}\,d\lambda(E)=\infty .                       \tag{B7}
\]
事实上把 \(T^{-1/4}c''(T)\) 在一到无穷积分，下端按对数发散，上端用 Tonelli 和 Gamma 积分，\(E>1\) 的尾由固定正时间支付。若 \(D>0\)，常数项本身已覆盖 (B2)，本页没有排除此支。
