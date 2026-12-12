# 长盒中轴的次项　先固定原短边频率表

沿用 [MIDDLE](MIDDLE.md)。设
\[
       x=L/M,\quad s=\log x,\quad
       F_x(\theta)=M^2\Phi_M(\theta)/L.
\]
令 \(F_\infty\) 只将长轴求和按 Riemann 权换成积分，**不**把 \(M,l\) 当作无穷大。定义
\[
 \begin{split}
 c_{M,l}
    &=\lim_{\theta\downarrow0}\big(2\pi F_\infty(\theta)/\theta^2
                                             -\log(1/\theta)\big),\\
 D_{M,l}
    &=2\int_1^\pi\frac{d\theta}{\sqrt{2 F_\infty(\theta)}}+
      2\int_0^\infty\left(
        \frac{e^{-v}}{\sqrt{2 F_\infty(e^{-v})}}-\sqrt{\pi/v}
                                                  \right)\,dv .
 \end{split}                                                       \tag{R19}
\]
两数对 \(4\le l\le M\) 一致有界。中轴零能时长的展开为
\[
 \boxed{\displaystyle
  \sqrt{\frac{C_{\rm ad}}{Ml}}\,T_{*,M}
  =4\sqrt{\pi s}+D_{M,l}
        +2\sqrt{\frac{\pi}{s}}\,
              \left[\log s+\log(2/\pi)+c_{M,l}
                     -\frac{b_{M,l}\log s}{2s}\right]
        +O(s^{-3/2}) .}                                             \tag{R20}
\]
其中 \(b_{M,l}=c_{M,l}+\gamma_{\rm E}-\log(4\pi)-1/2\)，\(\gamma_{\rm E}\) 是欧拉常数。常数无长宽比损失。这里 \(s=\log(L/M)\to\infty\)，不能在近立方情形使用。双对数来自最窄的线性端区。

## 1　先对长轴积分

按 (R15) 的变量，在单位圆内令
\(A=4\sinh^2(M\omega/2)=r^2+O(r^4)\)，\(u=4\sin^2(\theta/2)\)。以
\(\log(1+u/r^2)\) 为比较项。余差对 \(u\) 的一次导数在零点有界，二次导数绝对值至多 \(C r^4/(r^2+u)^3\)，其二维积分至多 \(C(1+|\log u|)\)。内圆以外及所有非零短轴频率的两次导数由指数尾一致支付。故
\[
     2\pi F_\infty(\theta)/\theta^2
          =\log(1/\theta)+c_{M,l}
             +O\big(\theta^2(1+|\log\theta|)\big).                  \tag{R21}
\]
这里用到
\(\int_0^1 r\log(1+u/r^2)\,dr=((1+u)\log(1+u)-u\log u)/2\)。
(R15) 中以实积分取代离散和的误差对非零短轴频率还满足 \(O(\theta^2/x)\)，故总误差
\[
        |F_x(\theta)-F_\infty(\theta)|\le C\theta/x
                                      \qquad (0\le\theta\le\pi).
\]
由 (R21)，(R19) 收敛且常数一致。在 \(1/x\le\theta\le1\)，两份函数均至少 \(c\theta^2(1+\log(1/\theta))\)，故在半段时间积分中代换只需
\[
  C\int_0^s e^{v-s}(1+v)^{-3/2}\,dv=O(s^{-3/2}).
\]
在 \(1\le\theta\le\pi\) 花费 \(O(1/x)\)。再用 (R21) 积掉 (R19) 的 \(v>s\) 尾，得到
\[
    \int_{1/x}^\pi (2F_x)^{-1/2}\,d\theta
          =2\sqrt{\pi s}+\tfrac12 D_{M,l}
                 +c_{M,l}\sqrt{\pi/s}+O(s^{-3/2}).
\]

## 2　保留真正的长轴零模

对剩余区间置 \(y=x\theta\)，有
\[
          x^2 F_x(y/x)=y+\frac{s}{2\pi}y^2+O(y^2),
                                    \qquad 0\le y\le1.              \tag{R22}
\]
具体看 (R15) 的 \(u,v\) 变量。短轴频率非零的总项乘 \(x^2\) 后至多 \(C y^2\)。短轴及长轴都为零的一线，在 \(|v|\le1\) 用
\(\log(1+\theta^2/v^2)\) 代替，误差 \(O(\theta^2)\)，其余尾同阶。由
\(\int_{\mathbb R}\log(1+\theta^2/v^2)\,dv/(2\pi)=\theta\)
得到第一项。注意长轴原频率权是 \(1/x\)。

长轴非零频率 \(u_j=2\pi j/x\)，\(0<|u_j|\le1\) 时，在 \(|v|\le1\) 由同一比较把积分换成
\(\theta^2/(u_j^2+v^2)\) 的全实线积分，单频误差
\(O(\theta^2+\theta^4/|u_j|^3)\)。带 \(1/x\) 求和后为 \(O(\theta^2)\)，因为 \(x\theta\le1\)。主项
\[
      \frac1x\sum_{0<|u_j|\le1}\frac{\theta^2}{2|u_j|}
                   =\frac{\theta^2}{2\pi}\log x+O(\theta^2)
\]
给出第二项。其余的长轴高频仍有统一指数尾。

把 (R22) 代回，误差在 \(s\) 充分大时由
\(C\int_0^1 y^2/(y+s y^2)^{3/2}\,dy=O((1+\log s)/s^{3/2})\)
支付。因此半段剩余时间为
\[
  2\sqrt{\pi/s}\operatorname{arsinh}\sqrt{s/(2\pi)}
   +O((1+\log s)/s^{3/2})
   =\sqrt{\pi/s}\,[\log s+\log(2/\pi)]
                          +O((1+\log s)/s^{3/2}).
\]

## 3　对准离散余常数

上一步已足以辨认双对数。为确定再低一阶的对数项，以下把 (R22) 的余项分开。长轴连续变量记 \(u\)，时间积分后从零短轴频率的函数中减
\[
        1_{\{|u|\le1\}}\big(\sqrt{u^2+\theta^2}-|u|\big).
\]
这是恰好减去 \(\log(1+\theta^2/(u^2+v^2))\) 的全实线 \(dv/(2\pi)\) 积分。将余下函数连同短轴的其他频率都除以 \(\theta^2\)。其在长轴频率区间上的总变差至多 \(C\)，统一于 \(M,l,\theta\le1\)。确证如下。

取 \(r^2=u^2+v^2\le 1\) 时 \(A=r^2+O(r^4)\)，
\(\partial_u A=2u+O(r^3)\)。将两对数之差先除 \(\theta^2\) 再对 \(u\) 微分，代入
\[
       -\frac{4\sin^2(\theta/2)}{\theta^2}
          \frac{\partial_u A}{A(A+4\sin^2(\theta/2))}
              +\frac{2u}{r^2(r^2+\theta^2)} .
\]
绝对值至多 \(C/r\)，因两项的误差因子为 \(O(r^2+\theta^2)\)。这个上端在二维可积。圆外原函数导数有一致指数尾，被减项在条带内的导数绝对可积。条带边界的两次跳跃也有界。各 \(\theta>0\) 时无 \(u=0\) 跳跃，故总变差结论成立。这样离散长轴求和与连续积分在余下项上只差 \(O(\theta^2/x)\)。

被减项在连续积分中贡献
\[
     \frac{\sqrt{1+\theta^2}-1+\theta^2\operatorname{arsinh}(1/\theta)}
                     {2\pi}
       =\frac{\theta^2}{2\pi}(\log(1/\theta)+\log2+1/2)+O(\theta^4).
\]
离散和中，先取 \(x^2\) 倍再代 \(\theta=y/x\)，该项贡献
\[
    y+\frac{y^2}{2\pi}\big(\log x-\log(2\pi)+\gamma_{\rm E}\big)
                                            +O(y^2/x+y^4).
\]
这是对 \(1\le j\le\lfloor x/(2\pi)\rfloor\) 的调和数用首项和余常数，保留平方根的四次误差，按 \(j^{-3}\) 求和。由 (R21)，合并为
\[
      x^2F_x(y/x)=y+\frac{s+b_{M,l}}{2\pi}y^2+O(y^2/x+y^4).
                                                                    \tag{R23}
\]
最后一项在时间积分中只付 \(O(s^{-3/2})\)，因为
\(\int_0^1 y^4/(y+s y^2)^{3/2}\,dy\le Cs^{-3/2}\)，另一项还有 \(1/x\)。因此 §2 末式用 \(s+b_{M,l}\) 代替 \(s\)，误差改为 \(O(s^{-3/2})\)。按 \(s^{-1}\) 展开并合计两端即得 (R20)。


## 4　把 (R20) 的余项再算一项

下文省去 \(c_{M,l}, b_{M,l},D_{M,l}\) 的下标，\(D\) 在此段只是一常数。令
\[
    \mathfrak C_0=2\pi+
       \operatorname{FP}_{z=0}
                \frac{2^z\Gamma(z/2)^2\zeta(z)}{2-z},
\]
其中 FP 指 Laurent 展开常数项。用 [NIST 的 ζ 约定](https://dlmf.nist.gov/25.2) 和 [Γ 的约定](https://dlmf.nist.gov/5.7)。不需要依靠特殊函数解析延拓的数值算法，下文也给收敛实积分。统一地
\[
 \begin{split}
 \sqrt{\frac{C_{\rm ad}}{Ml}} T_{*,M}
       &= D+4\sqrt{\pi(s+c)}
       +4\sqrt{\frac{\pi}{s+b}}\operatorname{arsinh}
                            \sqrt{\frac{s+b}{2\pi}}
       -\sqrt\pi\,\mathfrak C_0\,s^{-3/2}
       +O(s^{-5/2}) .                                                \tag{R24}
 \end{split}
\]
特别在 (R20) 的全部显式项外，\(s^{-3/2}\) 常数项系数恰为
\[
     \sqrt\pi\left(-c^2/2-b\log(2/\pi)+2b+2\pi-\mathfrak C_0\right).
                                                                    \tag{R25}
\]

为证此式，设 \(F(y,u)=\sqrt{y^2+u^2}-|u|\)，对 \(y>0\) 考察
\[
   g(y)=\frac{2\pi}{y^2}\lim_{A\to\infty}
     \left(\sum_{|2\pi j|\le A}F(y,2\pi j)
                    -\int_{-A}^A F(y,u)\frac{du}{2\pi}\right).
\]
差的双尾由单调性至多 \(C F(y,A)\)，极限存在。沿 §3 的推导，将条带截断改成此极限，仅再付 \(O(1/x)\)。在 \(y=x\theta,\ 0<y\le x\) 上有
\[
     \frac{2\pi}{\theta^2}\big(F_x(\theta)-F_\infty(\theta)\big)
                      =g(y)+O(1/x).
\]
当 \(y\le1\) 时，由 (R21)、(R23) 取 \(x\to\infty\) 得
\[
       w(y):=g(y)-2\pi/y-\log y-(b-c)=O(y^2).
\]
利用
\[
 F(y,u)=\frac1{2\sqrt\pi}\int_0^\infty
            e^{-tu^2}(1-e^{-ty^2})\,\frac{dt}{t^{3/2}}
\]
和周期高斯的 Fourier 系数，得到
\[
       g(y)=y^{-2}\int_0^\infty
                (1-e^{-ty^2})\sum_{j\ge1} e^{-j^2/(4t)}
                                    \,\frac{dt}{t^2}.
\]
求和减积分时可先截 \(t\) 在一紧区间，再放开。被减的正高斯总截断差由单调性和原点值控制，在 \(t\) 积分内有可积上端，故这一交换合法。特别 \(0\le g(y)\le C/y^2\)。对 \(1<\operatorname{Re} z<2\)，先对 \(y\) 积分，再令 \(j^2/(4t)\) 作变量，得
\[
       \int_0^\infty g(y)y^{z-1}\,dy
                =\frac{2^z\Gamma(z/2)^2\zeta(z)}{2-z}.
\]
零端扣除 \(2\pi/y+\log y+(b-c)\) 后便得到
\[
        \mathfrak C_0=\int_0^1 w(y)\frac{dy}{y}
                    +\int_1^\infty g(y)\frac{dy}{y}.
\]
这里 \(2\pi/(z-1)\) 在零点的常数是 \(-2\pi\)。

下面只比较半段时间，统一抽去 \(\sqrt\pi\)。在 \(0<y\le e^{s/3}\) 上，由 (R21)，实际积分密度相对 \(dy/y\) 为
\[
    (s+c-\log y+g(y)+O(e^{-s}))^{-1/2}.
\]
该误差积分指数小，零点有 \(2\pi/y\) 提供可积性。在 \(1\le y\le e^{s/3}\) 与连续式相减，主差为
\(-g(y)/(2s^{3/2})\)，余量至多
\(Cs^{-5/2}g(y)(1+\log y)\)。更大的 \(y\) 用 §1 的求和误差，影响指数小。在 \(y\le1\) 时，改与 \((s+b+2\pi/y)^{-1/2}\) 相减，主差同样为 \(-w(y)/(2s^{3/2})\)，余量至多 \(Cs^{-5/2}|w(y)|(1+1/y)\)。两种误差都可按 \(dy/y\) 积分。最后 §1 的连续半段由 (R21) 可写为 \(2\sqrt{\pi(s+c)}+D/2\) 加指数小量。合计两端，得 (R24) 和 (R25)。

