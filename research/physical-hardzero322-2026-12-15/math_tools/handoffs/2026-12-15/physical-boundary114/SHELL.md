# 每个小纵动量的最低能量

采用 [原始绕向公式 B16–B23](PRIMITIVE.md)。固定旁观边 \(Y,Z>0\)，在同一张剩余表上假定非零纵标记非空，取 [C25–C30](../physical-cusp114/README.md) 的 \(\gamma>0\)。按平移标记 \(m\ne0\) 记 \(E_m(x)\) 为最低能量，允许任意旁观整数，空行置 \(+\infty\)。有
\[
 \boxed{\quad
 \lim_{x\to\infty}\ \sup_{0<2\pi|m|/x\le\gamma/20}
   \left| E_m(x)-\sqrt{\gamma^2+(2\pi m/x)^2}\right|=0 .
 \quad}                                                           \tag{B24}
\]
包括每个非零的固定整数，也包括随 \(x\) 移动的整数。这里对纵向质量取最小值，未把新极限认作某个四维单粒子极点。非零纵标记非空由 [#107 的奇标记下端](../../2026-12-14/physical-mark107/README.md) 在无严格初值的反设下保证，坐标置换和 K7 可传到任意正形状。

## 1　固定面积的角积分

先取 \(m>0\)，负号由反射。令 \(n\) 为充分大的正整数，\(R=2n/\gamma\)，\(A/R^2\to25\)。在 \(m,A\) 固定时沿 \(x=A/t\) 积分。置
\[
 \mathcal I=\int_0^{\sqrt A} t^{2n}\frac At K_m(t;A/t)\,dt,\qquad
 J_n(z)=\int_{-\pi/2}^{\pi/2}
       (\cos\theta)^{2n}\exp(-iz\sin 2\theta)\,d\theta .
\]
\(J_n\) 仅在本页表示角积分。由 B17，
\[
 \begin{split}
 \mathcal I={}&
 \sum_{d\ge1}\frac{c_d(m)}{d^{2n+2}}
       \int_0^{\sqrt A}r^{2n+1}\Phi_A(r)
           J_n\!\left(\frac{\pi m r^2}{A d^2}\right)\,dr
    +O(A^{n+1}e^{-c\sqrt A}/n).
 \end{split}                                                       \tag{B25}
\]
确实 \(p_m=2\pi m t/A\)，在每一项置 \(dt=r\cos\theta,\ v=r\sin\theta\)，此处 \(dt\) 指整数 \(d\) 乘时间 \(t\)。面积元多出 \(r/d\)，Fourier 相位为 \(-\pi m r^2\sin(2\theta)/(Ad^2)\)。原来 \(t\) 的上端不切到半圆内部。先用 B22、B23 和 \(|c_d(m)|\le d,\ |J_n|\le\pi\) 付绝对积分再换序。左侧也可用 K7 及 \(M(v;1)\lesssim v^{-6}\) 核对在零点可积。本页的 \(c\) 可取 \(4\gamma/5\)。

## 2　主角段的符号

对 \(0\le b\le7/50\)，令 \(\beta=\beta(b)\) 为
\[
          \tanh\beta=b\cosh(2\beta),\qquad 0\le\beta\le1/6.
\]
解存在唯一。函数 \(\tanh\beta/\cosh(2\beta)\) 在该段严格递增，端值大于 \(7/50\)。有
\[
 J_n(nb)=\frac{\sqrt\pi+o(1)}
              {\sqrt{n(\operatorname{sech}^2\beta-2b\sinh2\beta)}}
       \exp(n[2\log\cosh\beta-b\sinh2\beta]).                       \tag{B26}
\]
误差对整个闭段一致。特别当 \(n\) 足够大时这些积分均为正。

证明用被积函数的整性与周期 \(\pi\)，将积分线下移 \(i\beta\)，两侧竖线抵消。除去 \(\theta=0\) 处的正值后，模的对数除以 \(n\) 恰为
\[
  \log(1-\sin^2\theta/\cosh^2\beta)+2b\sinh(2\beta)\sin^2\theta
     \ \le\ -(\operatorname{sech}^2\beta-2b\sinh2\beta)\sin^2\theta .
\]
括号内一致大于 \(4/5\)。靠近零点取对数，线性系数由定义为零，二次系数恰是上述负括号，三阶误差在固定邻域一致有界。换成 \(\sqrt n\,\theta\) 并用高斯支配，得到 (B26)。对任意实 \(b\) 只用 \(|J_n(nb)|\le\pi\)，并不主张其余区域也保号。

## 3　径向下端和真实正热和的上端在同一点相接

令 \(A=25R^2\)（以下只用此值）。取
\[
 k_n=\frac{2\pi mR}{\gamma A}\to k,\qquad
 0\le h\le 1/20,\quad
 y_*=\frac1{1+2h^2},\quad u_*=\frac{\sqrt{1+h^2}}{1+2h^2},
 \quad k=h/u_* .
\]
这里 \(0\le k<.051\)。定义
\[
 B(h)=\log u_*-u_*\sqrt{1+h^2}>-1.01 .
\]
从 B25 得
\[
 \liminf\frac1{2n}\log\frac{\mathcal I}{R^{2n+2}}\ \ge B(h).        \tag{B27}
\]
证明分三处。

* 主项 \(d=1\) 中令 \(r=Ry\)，在 \(1/2\le y\le3/2\) 上有 \(b=k_n y^2<7/50\)，且 \(r/\sqrt A\in[1/10,3/10]\)。由 B21、B26 被积函数为正，除去 \(R^{2n+2}\) 后对数除以 \(2n\) 一致趋于
\[
       \log y-y+\log\cosh\beta-\tfrac12 k y^2\sinh 2\beta ,
            \qquad \beta=\beta(k y^2).
\]
在 \(y=y_*\) 有 \(\beta=\operatorname{arsinh} h\)，因为 \(k y_*^2=y_*\tanh\beta\)，\(\cosh 2\beta=1/y_*\)。这一点的值恰为 \(B(h)\)。取其任意小的固定邻域给出下端，不需要假设它是唯一极大点。
* 余下径向范围用 B22–B23，\(r<1\) 的归一对数上极限为 \(-\infty\)。其余上端先取 \(\gamma-\epsilon\) 再送 \(\epsilon\downarrow0\)，至多为 \(\max_{0<y\le5,\ y\notin(1/2,3/2)}(\log y-y)=\log(3/2)-3/2<-1.09\)。所有 \(d\ge2\) 一起用 \(\sum_{d\ge2}d^{-2n-1}=O(2^{-2n})\)，同法得 \(-1-\log2\)。
* B25 的绝对余项在这一归一化下的上极限至多 \(\log5-4<-2\)。故两种可能变号的代价均小于正主项的指数，B27 成立。

转回真正的热和。写 \(u=t/R\)，则
\[
        \frac{\mathcal I}{R^{2n+2}}=
                  25\int_0^5 u^{2n-1}K_m(Ru;25R/u)\,du .          \tag{B28}
\]
对 \(0<u<1/2\)，由 K7 和短时上端
\(K_m(Ru;25R/u)\le M(u^2/25;1)\lesssim u^{-12}\)。
在 \(0<u<1/4\) 直接积分，上极限至多 \(-\log4\)。
在 \(1/4\le u\le5\)，\(x=25R/u\ge5R\) 及 \(p_m(x)=\gamma k_n u\)。由 C30，留一个单位时间支付 \(M(1;x)=O(1+x^2)\)，故归一化的对数上端由
\[
             L_k(u)=\log u-u\sqrt{1+k^2u^2}
\]
控制。这里 C30 对有界动量逐根一致，不能把平均计数下端代入。\(\partial_{\log u}L_k=1-u(1+2k^2u^2)/\sqrt{1+k^2u^2}\) 严格递减，唯一极大点是 \(u_*\)，且 \(L_k(u_*)=B(h)\)。因此 B27 必为等号极限。在与 \(u_*\) 相隔任意固定正距离的部分，上端都严格小于 \(B(h)\)。

## 4　送回给定的纵长

反设有 \(x_j\to\infty\) 和 \(0<2\pi m_j/x_j\le\gamma/20\) 违反 B24。由反射和 C30 只需考虑能量偏高，允许为空。再取列使 \(2\pi m_j/(\gamma x_j)\to h\)。按上节定义 \(u_*\)，取最近正整数 \(n_j\) 逼近 \(\gamma u_* x_j/50\)，则 \(R_j=2n_j/\gamma\sim u_*x_j/25\)，恰使 \(k_{n_j}\to h/u_*\)。该取整在原表提取之后，不涉及格距或原热圆的整数舍入。

若 \(E_{m_j}(x_j)\) 高于 \(\gamma\sqrt{1+h^2}\) 一个固定正量，则由 K7，在 \(u_*\) 一个充分小的固定邻域内，\(E_{m_j}(25R_j/u)\) 仍高于 \(\gamma\sqrt{1+k_{n_j}^2u^2}\) 一个固定正量。空行在全部正纵长为空。故 B28 的局部对数上端也严格降低，违反 B27。B24 得证。由同一比较，在任一长度固定的正紧段，所有非零 \(m\) 都有根，但不保证它们在该段仍满足 B24 所列极限公式。
