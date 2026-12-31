# 全部分母、实正迹与普通热谱的有限维对照

本例检验 [R1–R3](Branches.md) 所用的解析信息能否自动填上虚部条件。它保留 M5–8、普通截面正热权、实参数迹的正性和整数剪切对数的二阶上端，并允许任意有理分步。它没有构造 M3 的原格块、沿真实对角截面的正热分解、\(p_1\) 的同史正热迹或 P2。结论只涉及这些解析条件自身。

取大整数 \(n\)，\(T=n\)，固定 \(M>2\)，\(h=\lceil e^{n/M}\rceil\)，\(H=2+h\)。记 \(m=n^2\)，\(\tau=1/10\)，\(L=8\)。在复参数 \(|b|\le1/2\) 上使用下列指数 \(s\)。每个指数的整数根为 \(e^s\)，任一分母的一步根为 \(e^{s/q}\)。

* 取 \(h\) 份零和各一份 \(1,1-L b^2\)。
* 对 \(\xi^m=b^2\) 取全部 \(m\) 份 \(s=1-n+n\xi\)。
* 对 \(\xi^m=i\tau b/\sqrt n\) 取全部 \(m\) 份 \(s=1-n+n\xi+2\pi i\)。对 \(\xi^m=-i\tau b/\sqrt n\) 取全部 \(m\) 份 \(s=1-n+n\xi-2\pi i\)。

零根方程在原点按重数取齐。也可将每组 \(\xi\) 换成相应首一多项式的伴随矩阵后作矩阵指数。定义 \(F(b,t)=\sum_s e^{ts}\)。在 \(b=0\) 正好是普通正热分解，\(a=1\)，非零整数标记均在 \(1-n\) 层。所有固定正时间下非零标记的热权总量有共同上界。整数谱关于 \(b\) 偶，实 \(b\) 时每个根模至多 \(e\)，且 \(\sum |r|^2\le h+C m\le C H^2\)。

令
\[
 A_j(t)=m e^{-nt}(nt)^{mj}/(mj)!,\qquad
 F(b,t)=h+e^t\left[1+e^{-Lt b^2}
 +\sum_{j\ge0}A_j(t)
     \left(b^{2j}+e^{2\pi i t}(i\tau b/\sqrt n)^j
                          +e^{-2\pi i t}(-i\tau b/\sqrt n)^j\right)\right].
                                                                    \tag{P1}
\]
单位根求和给第二式。对每个 \(j\ge1\)，Stirling 下界给 \(A_j(t)\le n/\sqrt{2\pi j}\)。在 \(t\le n/2\) 时又有 \(A_j(t)\le m e^{-c m j}\)，因为 \(nt\le mj/2\)。因此在整个 \(t\ge3\) 上，\(F-h\) 在共同复盘全纯且模至多 \(C e^{C t}\)。对 \(t\) 求至多两次导数仅增加 \(n,j\) 的固定多项式，可在 \(t\le n/2\) 区间吸收到指数尾，在 \(t>n/2\) 吸收到几何和及 \(e^{C t}\)。\(A_0=m e^{-nt}\) 单独处理。再在略小复盘对 \(b\) 用 Cauchy 即得 M7 前的混合正则性。

即使把 P1 中的相位 \(2\pi t\) 换成任意实角，实 \(b\) 时括号中第 \(j\) 项系数也至少为 \(- (\tau^2/n)^j\)，这是平方配方。于是对 \(t\ge3\) 有
\[
    F(b,t)\ge h+e^t\left[1-A_0(t)-
                    \sum_{j\ge1}A_j(t)(\tau^2/n)^j\right]\ge h+e^t/2.
\]
对 \(0<t<3\)，\(h\gg m\) 直接给正性。整数 \(N\ge3\) 时，\(F(b,N)\) 偶，且 \(|\log F(b,N)-\log F(0,N)|\le C N b^2\)。后式用 \(|1-e^{-LN b^2}|\le LN b^2\)，P1 中标记奇次项抵消，对 \(N\ge n/2\) 由 \(A_j\le C n\) 求几何和，对 \(N<n/2\) 用上面的指数尾。这里的标量正性没有给出斜向热振幅逐项为正的结论。

写 \(Z(N)=F(0,N)\)，\(g(b,w)=\log F(b,N-w)\)。在原点有
\[
 \begin{split}
 g_{bb}&=\frac{e^N}{Z(N)}[-2LN+2A_1(N)-4\tau^2 A_2(N)/n],\\
 u_N=-\partial_t\partial_b F(0,N)&=
                      4\pi\tau\, e^N A_1(N)/\sqrt n .
 \end{split}                                                      \tag{P2}
\]
其中 \(F_b(0,t)=-2\tau e^t A_1(t)\sin(2\pi t)/\sqrt n\)，所以 M8 与 M17 的候选极点直接可见。\(G(w,z)\) 的唯一可能有限极点是 \(e^{n-1}\)，阶数至多 \(m+1\)。每个固定能窗在晚层均没有这些极点。可是
\[
       Z(n)/e^n\longrightarrow 2,\qquad
       A_1(n)\sim n/\sqrt{2\pi},\qquad
       u_n/Z(n)\sim \sqrt{2\pi}\,\tau \sqrt n .
\]
若将 M15 纯代数消元定义为 \(V_N^{\rm alg}=2Nu_N/Z(N)+N^2 A_N-2N(\log Z)'(N)-g_{bb}\)，这里 \(Z(t)=h+2e^t+3m e^{(1-n)t}\)，\(A_N\) 用普通紧截面标记二阶矩，则 \(V_N^{\rm alg}\ge0\) 且 \(V_n^{\rm alg}\asymp n^{3/2}\)。确实 \(A_1(N)\le N\)，\(Z'(N)\le2e^N\)。这个代数量没有被解释为真正 \(p_1\) 的矩。

最后，对任意固定 \(\gamma>0\)，在 \(b\) 介于 \(e^{-\gamma n}/2\) 与 \(e^{-\gamma n}\) 的区间中考察正号的一组。令 \(\xi=\rho e^{i\theta}\)，则 \(\rho=1-\gamma/n+O_\gamma(\log n/n^2)\)。在 \(0\le\theta\le n^{-1/2}\) 上，\(\Re s\ge -C_\gamma\)，而 \(n\rho\sin\theta\) 单调，覆盖长度 \(\asymp\sqrt n\)，相邻取值间隔 \(\asymp1/n\)。其中至少 \(c n^{3/2}\) 份有 \(|\sin(n\rho\sin\theta)|\ge1/2\)。对应的整数根满足 \(|\Im r|\ge |r|/2\) 和 \(|r|\ge e^{-C_\gamma}\)。避开有限个非恒同碰撞点可取有理 \(b\)，相应根彼此不同。对任何 \(q\ge3\)，在 \(-b\) 时同一份 \(\xi\) 改由负号一组给出，故逆根差为
\[
       -2i\sin(2\pi/q)\exp(-(1-n+n\xi)/q)\ne0.
\]
所以 \(J_{p,q}(e^{-\gamma n})\gtrsim_{p,\gamma} n^{3/2}\)。可先任取 \(B,\alpha>0\)，再取 \(\gamma>B/(M\alpha)\)，破坏 \(|\Im r|\le H^B|b|^\alpha\)。这解释了为何增加分母、要求整数迹正并用普通轴正热谱，依旧需要额外的同史输入。
