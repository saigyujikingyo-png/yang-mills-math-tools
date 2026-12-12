# 普通 Wilson 短圆的每体积 Maxwell 首项

以 \(\Delta\) 表四维正格 Laplace，\(V=L_1L_2L_3\) 表空间格点数。记 \(F(t;L)\) 为未除首值的对数配分，\(S(t)=F(t;L)-t\log\lambda_0(L)\)，\(S_2(t)=2S(t)-S(2t)\)。所有时间均按格步。先在
\[
   \beta\to\infty,\qquad 1\ll t\ll\sqrt\beta,\qquad
   \frac{\min_i L_i}{t}\to\infty,\qquad
   \frac{\max_i L_i}{t\log(2+\beta)}\to\infty                       \tag{P1}
\]
下工作。原空间周期可奇可偶。我们证明
\[
 \boxed{\quad
  \frac{t^3 S(t)}{V}\longrightarrow\frac{\pi^2 d}{45},
       \qquad
  \frac{t^3 S_2(t)}{V}\longrightarrow\frac{\pi^2 d}{24} ,
            \qquad d=\dim G .\quad}                               \tag{P2}
\]
本页使用 [INTERCEPT (B1)](INTERCEPT.md) 的双边误差，不需要形状无关常数项的精确值。先固定辅助形状再放长物理盒的各边。定理把 \(t\) 当作真实时间的格步数，若裸参数只随逆格距对数增长，此范围落在趋零的物理长度上。

## 1　一个标量行列式

本节先取时间 \(t\) 为偶整数、三条偶空间周期 \(l_i\in[At,2At]\)，\(A\ge2\) 固定。\(V_0=\prod_i l_i\)。
设
\(\omega(p)=2\operatorname{arsinh}(\sqrt{\sum_{i=1}^3\sin^2(p_i/2)})\)。
沿时间根的乘积为 \(4\sinh^2(t\omega/2)\)，空间零频另去常值后为 \(t^2\)。由沿时间的对数积分，\(I_\infty=\int_{\mathbb T^3}\omega(p)\,dp/(2\pi)^3\)。故
\[
 \log\det'\Delta-t V_0 I_\infty
    =2\log t+t\Big(\sum_{p}\omega(p)-V_0 I_\infty\Big)
                   +2\sum_{p\ne0}\log(1-e^{-t\omega(p)}).
\]
这里动量 \(p_i=2\pi n_i/l_i\) 每个只计一次。中项为 \(O(1/A)\)。确实 \(\omega\) 在半径 \(s\) 的二进壳上到 \(j\) 阶导数界为 \(C_j s^{1-j}\)，故傅里叶系数至多
\(C\sum_s s^4(1+s|n|)^{-5}\le C(1+|n|)^{-4}\)。
网格求和只留 \(n_i=l_i k_i\) 的项。

令 \(a_i=l_i/t\)，\(p'_n=2\pi(n_i/a_i)_{i=1}^3\)。由 \(t\omega(p)\ge c|n|/A\)，先固定 \(A\)，最后一项是
\(-2\sum_{n\ne0}\phi(p'_n)+o_A(1)\)，其中
\(\phi(q)=-\log(1-e^{-|q|})\)。逼近对 \([A,2A]^3\) 内的形状一致。把原点半径 \(1/A\) 小球内的函数平滑为常值 \(\log A\)，过渡带取 \([1/A,2/A]\)。不会改变非零网格点的值，积分改变 \(O(A^{-3})\)。四阶导的 \(L^1\) 范数至多 \(C A\)，所以 Poisson 求和的非零频率总误差 \(O((\prod a_i)A A^{-4})=O(1)\)。原点值须减去。用正项级数逐项积分，
\[
    2\int_{\mathbb R^3}\phi(q)\frac{dq}{(2\pi)^3}
                  =\frac{2}{\pi^2}\sum_{n\ge1}n^{-4}
                  =\frac{\pi^2}{45}.
\]
因此
\[
 \tfrac12\log(tV_0)-\log\det'\Delta+tV_0 I_\infty
      =\frac{\pi^2 V_0}{45 t^3}
           +O(\log(2A))+o_A(1).                                   \tag{P3}
\]
各向量分量的颜色数 \(d\) 尚未乘入。标量 \(\log\det'\Delta\) 的系数为 \(-d\)，这里已经包含横向极化的数目。

## 2　延长三个空间周期

设 \(c_d=d\pi^2/45\)。取 \(A\) 为固定正整数，先取 \(t\) 偶，\(m\) 是不超过 \(t\) 的最大二幂。[INTERCEPT (B1)](INTERCEPT.md) 用长宽比 \(4A\)。当每条空间边为 \(At,2At\) 之一时，(P3) 给
\[
   F(t;l)=t V_0 (f_\beta+c_d/t^4)+H_\beta
                            +O_G(\log(2A))+o_A(1).
\]
先延长最长的空间轴，记为 \(X\ge2At\)，另外两轴固定在上述二选一。以 \(x\) 作该轴的长度变量，暂记配分为 \(F_x\)，写 \(l=At\)。正转移的对数凸与热迹单调给
\[
 F_{2l}+(X/l-2)(F_{2l}-F_l)
       \le F_X \le (X/l)F_l-(X/l-1) S_x(l).
\]
故新配分仍有同一截距 \(H_\beta\)，误差扩大至
\(O_G((X/l)\log(2A))+(X/l)o_A(1)\)。这一步对奇数 \(X\) 也成立，转移在一个整数步长即为正。

其余两轴逐一从 \(l,2l\) 延长。每次只用 \(F_Y/Y\le F_{2l}/(2l)\) 与同一凸割线下端，按体积归一后两系数的绝对值之和至多 3。此时把整个截距放回误差中，得到
\[
 \left|\frac{t^3}{V}(F(t;L)-tV f_\beta)-c_d\right|
 \le C_G\left(\frac{\log(2A)}{A^3}+
                  \frac{t\log(2+\beta)}{X A^2}\right)+o_A(1).
 \tag{P4}
\]
先按 (P1) 取极限，后令 \(A\to\infty\)。对 \(t,2t\) 分别作此估计，线性项消失，\(2c_d-c_d/8=\pi^2d/24\)。

## 3　同盒真实首值

对任一固定整数 \(K\ge2\)，同一空间盒上取 \(T=Kt\)。凸性和 \(S(T)\ge0\) 给
\[
    \frac{F(2T)-F(T)}{T}\le\log\lambda_0(L)\le\frac{F(T)}T .
\]
(P4) 分别用于 \(T,2T\)，因 (P1) 对固定倍数不变。于是
\(\limsup t^4|\log\lambda_0(L)/V-f_\beta|\le c_d/K^4\)。
再令 \(K\to\infty\)，得首值误差 \(o(t^{-4})\)。代回 (P4) 得真空归一式。最后 \(S(t)\) 与 \(S_2(t)\) 都按实时间单调，夹在相邻偶整数之间就推广到 (P1) 的全部时间。证明全程在普通周期原作用上进行，未将配分除以未经控制的零能因子。

固定倍数比较还给热圆 Gibbs 态的总平均激发能 \(E_t=-S'(t)\)：
\[
          t^4 E_t/V\longrightarrow 3c_d,\qquad
           t^3 (S(t)+t E_t)/V\longrightarrow 4c_d.
\]
这是凸函数在 \((1\pm\epsilon)t\) 的两根割线夹逼，先取 (P1)，后令 \(\epsilon\downarrow0\)。二阶导数不由同一割线论证逐点推出。

