# 纵向角全圆的绝对积分和单个整数反演

用[换轴页](ROTATION.md)的 \(T,M,R,N,U,D,b_*,w,L\) 及完整剩余 \(\mathcal Z\)。本页除 §3–§4 外只需上端。假定
\[
       M\to\infty,\qquad R=T/M\to\infty,\qquad R^6/T\to0 .
\]
最后一条即 \(T^5/M^6\to0\)。固定 \(B>0\)，令
\[
                 f(\alpha)=N^{-1}\mathcal Z_{\alpha,h}(1,B).
\]
以下证明可先截固定个有理中心，每个只取宽 \(O(1/T)\) 的角段，余下的 \(T\int |f|\) 任意小。

## 1　两条射线夹住同一实热参数

先给一个复分析细节。函数 \(g(z)=N^{-1}\mathcal Z_{\alpha,h}(1,b_*+z)\) 由 (N11) 在闭右半平面有多项式大界，此处允许依赖 \(T,M\)。若在上下两条射线的上端分别为 \(H_1P_C(\rho),H_2P_C(\rho)\)，辐角为 \(\phi_1,-\phi_2\)，两角均在 \((0,\pi/2)\)，则
\[
       |f(\alpha)|\lesssim_B H_1^\omega H_2^{1-\omega},
       \qquad\omega=\frac{\phi_2}{\phi_1+\phi_2}.
 \tag{N12}
\]
证明将 \(g\) 乘 \(z^k/(1+z)^{2k}\)，\(k\) 足够大使射线两端的增长消失。再乘一个常数和 \(\exp(i c\log z)\)，使两个边界的常数同为一。固定当次 \(T,M\) 后用圆环扇形的最大值原理，送内径到零和外径到无穷。在 \(z=B-b_*\in[B/2,B]\) 恢复因子即得。若第一条射线已是正实轴，直接取 \(\omega=1\)。上下互换同理。

在任一 \(\alpha\) 用一维抽屉原理取最简 \(a/d\) 满足
\[
       d\le\sqrt T,\qquad |d\alpha-a|\le 2/\sqrt T .
\]
可取满足条件的最小分母，平局时固定任一顺序，使选择可测。令 \(y=xT(\alpha-a/d)\)，则 \(1\le w=d\sqrt{1+y^2}\le C_I\sqrt T\)。沿 (N10) 的射线，第一边界常数可用
\[
 H_1=C_I\big[d^{-6}L^{-3}+g_w\big],\qquad
 g_w=M^{-2}(1+R w^2/T)^4 .
 \tag{N13}
\]
若 \(v>v_*\)，因 \(v\le C_I(1+\sqrt\rho)T^{-1/3}\)，必有 \(\rho\gtrsim T^{2/3}\)。此时直接用 (N11)，其 \(b_*^{-1}\le2T^{1/3}\) 和所缺 \(M^2\le T^2\) 由增大 \(P_C\) 的幂支付。

第二条射线用同一 \(\alpha\) 的另一侧有理数。若 \(y\ne0\)，可取最简 \(a'/d'\) 满足
\[
 y'=xT(\alpha-a'/d'),\qquad yy'<0,\qquad
          20\le |y'|\le40,\qquad d'\asymp_I T/w .
 \tag{N14}
\]
确实固定足够大的整数 \(J=J(I)\)，解
\(a'd-ad'=\operatorname{sgn}(y)J\)，在 \(d'\) 的模 \(d\) 等差列中取最接近
\[
                 \frac{JxT}{d(|y|+30)}
\]
的一项。取整前的目标 \(|y'|=30\)。因 \(d^2(|y|+30)^2\lesssim_I T\)，舍入使 \(y'\) 改变至多 \(C_I/J\)，且 \(d'>0\)。公因数至多 \(J\)，故约分后仍有 (N14)。这是按实直线选择提升，最后再按一圈读相位。

在第二条射线上，\(L'\) 有界，\(w'\asymp_I T/w\gtrsim_I\sqrt T\)，若 \(v'>v_*\) 则 \(u'\lesssim_I T^{-1/2}<v'\)，可用 (N7) 和 (N9)。由 (N10)、(N11) 可取
\[
 H_2=C_I\,b_w,\quad
 b_w=\min\{1,\epsilon(T/w^2)^4\},\qquad \epsilon=R^6/T^2.
 \tag{N15}
\]
这里 \(d'^{-6}\lesssim T^{-3}\)，且
\(M^{-2}(1+R T/w^2)^4\lesssim_I\epsilon(T/w^2)^4\)。
以一截顶时 (N11) 只付 \(P_C(\rho)\)，因为 \(\cos(\arg z)\) 在这一边有固定正下端。

取 \(\theta_0=12/25\)。由 (N14)，(N12) 对第一边的权重至少
\(\arctan(20)/(\pi/2+\arctan(20))>\theta_0\)。在 \(w\le C_I\sqrt T\) 内 \(g_w\lesssim_I b_w\)，故
\[
        |f(\alpha)|\lesssim_{I,B}
          d^{-6\theta_0}L^{-3\theta_0}
                         +g_w^{\theta_0} b_w^{1-\theta_0}.
 \tag{N16}
\]
这是在两个有理数分别给出的两条边上使用同一函数。只在单个有理中心的实轴上有逐点渐近，不能直接推出此式。

## 2　主弧外的积分

按 \(D_0,Y_0\) 截去所有 \(d\le D_0,\ |xT(\alpha-a/d)|\le Y_0\) 的有理角盒。在余区，(N16) 第一项乘 \(T\) 的积分至多常数倍
\[
 \sum_{d>D_0}d^{1-6\theta_0}
      +\sum_{d\ge1}d^{1-6\theta_0}
                 \int_{|y|>Y_0}(1+y^2)^{-3\theta_0/2}dy .
\]
两项均可任意小。这里使用全部最简分子至多 \(d\) 个。

第二项在全圆的积分已足够小。对 \(1\le A\le C_I\sqrt T\)，有
\[
       T\,|\{\alpha:w\le A\}|\lesssim_I A^2 .
\]
因为 \(d\le A\)，每个分子所给角段长度至多 \(2A/(xTd)\)。按二进档取
\[
 W_0=\sqrt T\,\epsilon^{1/8}=T^{1/4}R^{3/4},\qquad
 W_1=\sqrt{T/R}.
\]
有 \(1\le W_0\le W_1\le\sqrt T\) 于充分大的 \(T\)。在 \(w\le W_0\)，总费用为
\[
 O_I(W_0^2 M^{-2\theta_0})
       =O_I(T^{1/2-2\theta_0} R^{3/2+2\theta_0})
       =O_I(T^{-1/20})
\]
因 \(R\le T^{1/6}\)。在 \(W_0\le w\le W_1\)，各档的幂是 \(2-8(1-\theta_0)<0\)，首档上端相同。在 \(W_1\le w\lesssim_I\sqrt T\)，幂是 \(2+8(2\theta_0-1)>0\)，末档至多 \(C_I T\epsilon=C_I R^6/T=o(1)\)。故
\[
 \lim_{D_0,Y_0\to\infty}\limsup
 T\int_{\text{上述角盒外}}|f(\alpha)|\,d\alpha=0 .
 \tag{N17}
\]
最后的 \(R^6/T\) 来自短时间的那一段换轴，不能用固定分母的收敛略去。

## 3　固定有理中心的极限

现在加无严格初值。按 (N2) 提取，再令每个 \(l\mid h\) 的事件稳定。定义
\[
 \Omega^{(d)}=\sum_{\substack{l\mid h\ {\rm 最终}\\d\mid l}}
                       l^{-4}S_l\omega_{\rm prim}.
\]
对任一固定最简 \(a/d\)，任意固定 \(A,B>0\)，令
\(r=\sqrt{2AB},\ t=r/M,\ s=\sqrt{2B/A}\,R\)。现在 \(s\) 实，充分大时 \(s\ge1\)。在 (N8) 取 \(\zeta=s\)。对应 \(u=x/d,\ v=dt,\ W=\gamma_s x/d\)，并且 \(uv/s=xA/T\)，只相差固定倍率。由 (N9) 和 [B3](../physical-coneaudit110/JOINT.md) 得
\[
 \frac{\mathcal Z_{a/d,h}(A,B)}N
  =\mathbf1_{d\mid h}\frac{B}{2A d^2}
       M^{-4}F^{\,\wedge}_{h/d}(dr/M;x)+o(1).
 \tag{N18}
\]
确实 (N9) 费用除过 \(N\) 为 \(O_{A,B,d}(M^{-2})\)，\(W\to\infty\) 可在 B3 用 \(W\)，普通误差归一后为 \(O_{A,B,d}(M^{-1/2})\)。余下 \(\gamma_s^2/R^2\to B/(2A)\)。

在 [B7](../physical-coneaudit110/JOINT.md) 中使用热参数 \(dr\)，旁观动量极限 \(\kappa/d\)。把其纵向积分变量改成原来的 \(d\) 倍，质量平方也乘以 \(d^2\)。内积及 \(dp\) 共给 \(d^{-2}\)，和 (N18) 的 \(d^{-2}\) 一起形成
\[
       \mathbf1_{d\mid h\ {\rm 最终}}
          d^{-4}S_d\left(\sum_{j:\ dj\mid h\ {\rm 最终}}
                       j^{-4}S_j\omega_{\rm prim}\right)
                       =\Omega^{(d)}.
\]
因此用 B8 的单变量换元得到
\[
 \lim N^{-1}\mathcal Z_{a/d,h}(A,B)
   =2(2\pi)^2 x^2YZ
       \int_0^\infty u e^{-Au}
           \int e^{-B(|\kappa|^2+q)/(2u)}
                          d\Omega^{(d)}(q)\,du .
 \tag{N19}
\]
若 \(d\nmid h\) 最终成立，左右主项同时为零。

这里还可取 \(\alpha=a/d+y/(xT)\) 并将右侧的 \(A\) 换成 \(A-i y\)。为说明限序，先去掉 \(m\le0\)。负纵频与零纵频的高能部分由时间 \(\ge BT/M^2\) 的 B2 和截尾给
\(O_{B,I}(1+(M^2/T)^4)\)，除以 \(N\) 后趋零。三维零频的低端剩余按 (N11) 的证明也消失。其余是 \((U_i,D_i)\) 上的复测度，带相位 \(e(a m_i/d)\)。乘固定正热因子后，绝对值由零角在较短时间的正和控制，远尾一致小。用 \(e^{-U},e^{-D}\) 的多项式稠密性，所有正 \(A,B\) 的 (N19) 遂给加权弱收敛。新相位
\(\exp[iy(U-D/(2R^2))]\) 在紧集上一致趋近 \(\exp(iyU)\)，均匀于有界 \(y\)。这也可由紧集上的有限网格和尾界推到参数紧集。由此
\[
  f(a/d+y/(xT))\longrightarrow
   \Phi_d(y)=2(2\pi)^2x^2YZ
      \int_0^\infty u e^{-(1-i y)u}
        \int e^{-B(|\kappa|^2+q)/(2u)}\,d\Omega^{(d)}(q)\,du .
 \tag{N20}
\]
对每个固定 \(d,y\)，充分大时该有理数是 §1 中最小分母的选择。由 (N16) 得 \(|\Phi_d(y)|\lesssim d^{-6\theta_0}(1+y^2)^{-3\theta_0/2}\)。常数对所有固定的 \(d,y\) 相同，故逐个积分和对分母求和均绝对收敛。

## 4　只取一个正整数

取 \(m>0,\ p_T=2\pi m/(xT)\to p>0\)。原纵向 Fourier 反演是精确等式
\[
 T\int_{\mathbb T} f(\alpha)e(-m\alpha)\,d\alpha
    =\frac1{TM^2}
       \sum_{i:(m_i,h_i)=(m,h)}e^{-U_i-BD_i}.
 \tag{N21}
\]
因此完整零系数和反向系数都没有留在右侧。按 (N17) 先截固定个互不相交的角盒。每个盒上 \(T\,d\alpha=dy/x\)，相位为 \(e(-ma/d)e^{-i p_T y}\)。对 (N20) 用实线 Fourier 反演，得到 \(2\pi\) 乘其中 \(u=p\) 的密度。该密度在 \(p>0\) 连续且可积，变换的绝对收敛已证。若用高斯截断反演，先算高斯积分得到该密度的高斯逼近，再送截断到无穷亦可。

对固定分母求全部最简分子的和，用
\[
 c_d(m)=\sum_{\substack{a\bmod d\\ \gcd(a,d)=1}}e(-ma/d),
       \qquad\sum_{d\mid l}c_d(m)=l\mathbf1_{l\mid m}.
\]
后式是 \(l\) 等分网格按最简分母分类。必要时再取各 \(l\mid m\) 事件稳定的子列。由 J4，
\((S_l\omega_{\rm prim})([0,b])\le Cb/l^2\)，所以乘任一固定质量平方热因子后，即使用 \(|c_d(m)|\le d\) 和 \(\sum_{d\mid l}d\le l^2\) 也可绝对重排。由此
\[
  \sum_{d\ge1}c_d(m)\Omega^{(d)}
             \ \longrightarrow\
  \sum_{l\mid(m,h)\ {\rm 最终}} l^{-3}S_l\omega_{\rm prim}
              =:\Omega_{\rm joint}.
\]
右侧不依赖后来补选的单独整除事件。式 (N21) 的极限为
\[
  2(2\pi)^3 V p\,e^{-p}
       \int e^{-B(|\kappa|^2+q)/(2p)}\,d\Omega_{\rm joint}(q).
\]
这里 \(2\pi/x\) 把 \(x^2YZ\) 变成 \(2\pi V\)。

在指定整数内 \(U=p_T+D/(2R^2)\)，且
\[
             Q/M^2=2p_T D+D^2/R^2-|k_h/M|^2 .
\]
由所有正 \(B\) 的热极限及半时间尾界，先得 \(D\) 上加权弱收敛，再在有界 \(D\) 上去掉 \(e^{-U}\)。因 \(p>0\)，有界 \(Q/M^2\) 的窗只需有界 \(D\)。得到 [单个整数极限 (N2)](README.md)。本节从未要求正质量处没有原子。
