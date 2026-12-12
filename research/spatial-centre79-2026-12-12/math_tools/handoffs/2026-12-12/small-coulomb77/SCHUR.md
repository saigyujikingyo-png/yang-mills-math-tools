# 正权检验与倾斜电步

取 [FRAME](FRAME.md) 的 \(SU(2)\) 平坦场、真实归一和常数约定。写
\[
  U_i(t)=2\Phi_i(2t),\quad 0\le t\le\pi/2,\qquad
  \Lambda=e^{-F_0},\qquad
  \kappa=(h^2/V)^{1/3},\quad E=\kappa E_0 .
\]
\(U_i(t)\) 是 [AXIS (1)](../spatial-flux76/AXIS.md) 在距中心为 \(t\) 的群元上的值，因三个色角为 \(0,\pm2t\)。
\(E_0\) 为同一李代数内积下的慢真空。用 (P2) 的下端和 \(\Omega\) 的 Lipschitz 界，
\[
 c\,t/L_i\le U_i(t)\le P(L)t,\qquad {\rm Lip}(U_i)\le P(L).
\]
仅使用 \(E=O(h^{2/3})\)。仍取
\[
       r_0=h^{7/15},\quad \delta=h^{99/100},\quad \sigma=h^{49/50}.
\]
定义权
\[
 \begin{split}
    a(t)&=0 \qquad(0\le t\le r_0),\\
    a(t)&=\frac{\sqrt V}{L_i}\int_{r_0}^t
           \sqrt{2\{U_i(u)-E-h^{47/50}/u\}}\,du\qquad (r_0<t\le\pi/2),\\
    \phi(X)&=a(s(X)),\qquad {\cal A}=\{X:s(X)>r_0\}.
 \end{split}                                                       \tag{S1}
\]
在活跃区内根号项与 \(U_i\) 可比，因为 \(P(L)(E/r_0+h^{47/50}/r_0^2)=o(1)\)。
\(a'(s)\le P(L)\sqrt{s}\)，在任一 \([s/2,2s]\cap [r_0,\pi/2]\) 上取内侧导数的 Lipschitz 常数至多 \(P(L)/\sqrt s\)。这也用了 \(h^{47/50}/r_0^2=o(1)\)。函数 \(\phi\) 全域 \(P(L)\)-Lipschitz。无需在两中心的等距面上可微。

记
\[
      K(X,X')=B_h(X,X')\cosh\big((\phi(X')-\phi(X))/h\big),
\]
其中 \(B_h\) 是 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 的未投影算子，\(\beta=h^{-2}\)。则
\[
         \boxed{\quad \|1_{\cal A} K1_{\cal A}\|
             \le \Lambda \exp(-E-c h^{47/50}).\quad}               \tag{S2}
\]
估计只在 \({\cal A}\) 需要接近首值。证明不用选取分片大小和求分片重叠误差。

## 1　删去有真实电磁价的大步

若 \(\max(R(X),R(X'),\operatorname{dist}(X,X'))>\delta\)，则这部分核的范数至多
\[
              \exp(P(L)-c\delta^2/h^2).
\]
确实，\(\cosh\) 由 \(\exp(P(L)\operatorname{dist}(X,X')/h)\) 上控。按测地距离与电弦距离的全局等价，留下一部分电价吸收这个指数，另留固定一部分电磁价支付大步或大面，再用 \(z_{\beta/4}/z_\beta\le C\) 对两端行和估计。因 \(F_0\le C V\) 且 \(\delta^2/h^2=h^{-1/50}\)，该尾项小于 \(\Lambda\) 乘任意固定正幂的 \(h\)。同一计算给全核范数 \(\|K\|\le e^{P(L)}\)。

下文将保留的双活跃核记为 \(K_0\)。在其支架上使用 (F1)–(F6)。固定 \(X=e^z A,\ X'=e^\eta X\)，令 \(s=s(X)\) 和
\(\zeta=a'(s)\nabla b(A)\)。有
\[
 \zeta\in\ker C_A,\qquad
 \tfrac12\|\zeta\|^2=U_i(s)-E-h^{47/50}/s .
                                                                    \tag{S3}
\]
两端的 \(s\) 差不超过 \(|b(X')-b(X)|\le P(L)\delta\)。用 (F6) 及 \(a'\) 的局部变化界得
\[
 \begin{split}
 |\phi(X')-\phi(X)|/h
 &\le |\zeta\cdot\eta|/h
        +P(L)\frac{\delta\|z\|+\delta^2}{h\sqrt s}\\
 &\le |\zeta\cdot\eta|/h+
      P(L)\left\{\delta\frac{\|z\|^2}{h^2}
                          +\frac{\delta}{s}+\frac{\delta^2}{h\sqrt s}\right\}.
 \end{split}                                                       \tag{S4}
\]
第一步即使 \(b\) 经过 \(\pi/2\) 也成立。只在两个 \(s\) 的数值之间使用 \(a\) 的 Taylor 估计。对 \(\cosh\) 用 \(\cosh(|x|+u)\le e^u\cosh(x)\) 对 \(u\ge0\)。这样保留切向步长的 Gaussian 母函数，不损失额外常数因子。

## 2　移动平坦背景的正权

在 \(R(X)\le\delta,\ X\in{\cal A}\) 处定义
\[
            W(X)=\exp\!\left(-\frac{\langle z,M_Az\rangle}{2h^2}\right),
\]
其余处取一。\(W>0\) 可测，\(M_A,D'_A\) 见 (F4) 前的定义。下面逐行估计 \(W(X)^{-1}K_0(X,X')W(X')\)。电步只用 \(X'=e^\eta X\) 的原 Haar 坐标，不对最近点换元。由 [TRANSFER (1006)](../small-flat71/TRANSFER.md)，含电归一的一行测度受
\[
 e^{P(L)(h^2+\delta^2+\delta^4/h^2)}
   (2\pi h^2)^{-9V/2}e^{-\|\eta\|^2/(2h^2)}\,d\eta
\]
控制。记末尾的概率为 \(d\gamma_h(\eta)\)。密度的常数在各电边分别相消。

令 \(w=z+\eta\)。由 (F5) 和 \(\langle z,(D_A-D'_A)z\rangle=\sigma\|z\|^2\)，有
\[
 \begin{split}
  &- \frac{R(X)^2+R(X')^2}{4h^2}+\log\frac{W(X')}{W(X)}\\
  &\quad\le
      -\frac{\langle z,D'_A z\rangle+\langle w,D'_Aw\rangle}{4h^2}
      -\frac{\langle w,M_Aw\rangle-\langle z,M_Az\rangle}{2h^2}
      -\frac{\sigma\|z\|^2}{4h^2}
      +P(L)\frac{\delta(\|z\|^2+\delta^2)}{h^2}.
 \end{split}                                                       \tag{S5}
\]
为 \(w\) 只用了 \(D_A\succeq D'_A\)。最后负项抵消 (S4)–(S5) 中所有含 \(\|z\|^2/h^2\) 的误差，因为 \(P(L)\delta=o(\sigma)\)。其他行误差至多
\[
 P(L)\left(h^2+\delta^2+\delta^4/h^2+\delta^3/h^2
                 +\delta/s+\delta^2/(h\sqrt s)\right)
                          \le P(L)h^{97/100}/s .                    \tag{S6}
\]
保留 (S5) 的两个二次型及 \(\cosh(\zeta\cdot\eta/h)\)，现在可以把积分支架扩到全部欧氏电步。

在 \(\ker C_A\) 上两个二次型均零，\(\cosh\) 积分为 \(e^{\|\zeta\|^2/2}\)。
在其法向，\(D'_A\) 的每个正本征值 \(u\) 对应 \(M_A\) 本征值
\(\sqrt{u+u^2/4}\)。由 [TRANSFER (1008)](../small-flat71/TRANSFER.md) 的一维首向量积分，含正权比的积分恰为
\[
 \int \exp\!\left(
      -\frac{\langle z,D'_A z\rangle+\langle w,D'_Aw\rangle}{4h^2}
      -\frac{\langle w,M_Aw\rangle-\langle z,M_Az\rangle}{2h^2}\right)
          \cosh(\zeta\cdot\eta/h)\,d\gamma_h(\eta)
   =\exp\!\left(\tfrac12\|\zeta\|^2-\tfrac12\operatorname{Tr}\omega(D'_A)\right).
                                                                    \tag{S7}
\]
常值沿规方向的步长也按归一 Gaussian 积分一次，没有使用 Gauss 投影删去体积。

## 3　频率损失和小裕量

由 (F2)，每个正频率均至少 \(cs/L\)，且 \(\sigma=o(s^2/L^2)\)。故 \(\omega'(v)=1/\sqrt{v(v+4)}\) 给
\[
 \tfrac12\operatorname{Tr}\omega(D'_A)
    \ge\tfrac12\operatorname{Tr}\omega(D_A)-P(L)\sigma/s
    = F_0+{\cal D}(A)-P(L)\sigma/s .
\]
等式用平坦场精确对角化 [SPECTRAL (1017)](../small-flat71/SPECTRAL.md)，包括带电的趋零正频率。在 [AXIS (2)](../spatial-flux76/AXIS.md) 中保留一条轴，平坦场的同轴圈共轭，故
\[
   {\cal D}(A)\ge U_i(s(A))
               \ge U_i(s)-P(L)\delta/s .
\]
最后用 (F2)。合并 (S3)、(S6)、(S7)，所求行积分的对数上端为
\[
            -F_0-E-\frac{h^{47/50}}s
                               +P(L)\frac{h^{97/100}}s .            \tag{S8}
\]
这里 \(\sigma=h^{98/100}\)。因 \(s\le\pi/2\)，最后余项由前一项吸收且留下 \(c h^{47/50}\)。\(K_0\) 非负对称，故以同一 \(W\) 用 Schur 检验，最后加回第 1 节的绝对尾即得 (S2)。

(S8) 的逐点误差只需在角积分中足够小。它允许 \(h^{97/100}/s\)，未要求更小的 \(h^2/s^2+h\sqrt{s}\)。在 \(s\ge r_0\) 支付的裕量除以 \(\sqrt{s}\) 后积分为
\(O(h^{47/50}r_0^{-1/2})=O(h^{53/75})\)。内侧去掉长度 \(r_0\) 的作用损失为 \(O(P(L) r_0^{3/2})=O(P(L)h^{7/10})\)，两者都小于 \(h^{2/3}\) 尺度。
