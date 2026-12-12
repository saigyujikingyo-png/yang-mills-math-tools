# 原电弦上的定向倾斜

本页只用 [STEP (1315)](STEP.md) 的原群 \(G\) 核。可先于任何规切片使用，因而没有底表变动与斜率相乘的误差。令 \(\phi\) 为实、全规不变权，定义定向核
\[
  K_\pm(X,Y)=B_{G,h}(X,Y)e^{\pm(\phi(Y)-\phi(X))/h},
       \qquad K_{\rm s}=(K_++K_-)/2 .
\]
允许将两端限于同一可测、全规不变集 \(\mathscr X\)。假设 \(\phi\) 全域 \(P(L)\)-Lipschitz，在每一对
\(X,Y\in\mathscr X,\ \operatorname{dist}(X,Y)\le\delta\)
上有环境切向量 \(g_X=\nabla\phi(X)\)，满足
\[
  \|g_X\|\le P(L),\quad
  \|g_X-g_Y\|\le M_2 d,\qquad
  |\phi(Y)-\phi(X)-\langle g_X,Y-X\rangle|
                         \le M_2 d^2,\qquad d=\operatorname{dist}(X,Y).
                                                                    \tag{1331}
\]
这里 \(g_X\in T_XG^E\) 作为真实表示的实矩阵向量相减。内积为该表示的归一实迹。只要求各短步附近光滑，\(\mathscr X\) 本身不必测地凸。令 \(b(X)=|g_X|^2/2\)，且 \(h M_2=o(1)\)。

给任意 \(f_1,f_2\) 支于 \(\mathscr X\)，置
\[
 f^{\sharp}(X)=\left(\int_{G^V}|f(s\cdot X)|^2\,ds\right)^{1/2},
 \qquad
 {\mathfrak Q}(f)=
  \big\langle e^{b/2}f^\sharp,\,
                     B_{G,h}^< e^{b/2}f^\sharp\big\rangle .
\]
这里 \(B^<\) 表 (1315) 后的真实近电步。对 \(K=K_+,K_-,K_{\rm s}\) 均有
\[
 \boxed{\quad
  |\langle f_1,K f_2\rangle|
      \le e^{C M_2\delta^2/h}
               \sqrt{\mathfrak Q(f_1)\mathfrak Q(f_2)}
       +e^{-c\delta^2/h^2}\|f_1\|\,\|f_2\| .
 \quad}                                                            \tag{1332}
\]
两端加 \(\Pi\) 也成立。这里 \(L=h^{-o(1)}\)，
\(\delta^2/h^2=h^{-1/50}\)。对于 \(M_2\le P(L)/\sqrt{h_0}\)，乘性误差的对数至多
\(P(L)h^{1957/2000}\)。同一结论也允许把核再乘以模至多一的任意因子，证明先取绝对值。

## 1　高斯配方

由同时施加的规不变性，先对 \(s\) 平均并用 Cauchy，可将每个测试函数换成 \(f^\sharp\) 作上端，其二范数保持。若先加 Gauss 投影，直接用 \(|\Pi f|\le f^\sharp\)。这一步让后续二次型始终在真实物理表上。在 \(\operatorname{dist}(X,Y)>\delta\) 上，用全域 Lipschitz 上端和测地距与电弦可比，留固定部分电价，另一部分完成平方吸收 \(P(L)d/h\)。按行列和估计，该尾算子范数至多
\(\exp(P(L)-c'\delta^2/h^2)\)，可吸收到 (1332)。

选真实表示的整个欧氏矩阵环境，任意点 \(Z\) 取单位二范数高斯
\[
 v_Z(u)=(2/(\pi h^2))^{D/4}e^{-|u-Z|^2/h^2},
       \qquad
 \langle v_Z,v_{Z'}\rangle=e^{-|Z-Z'|^2/(2h^2)} ,
\]
其中 \(D\) 为环境实维数。置
\(v_X^\pm=v_{X\pm h g_X/2}\)。
这些移心点不必属于群。对任意一对短步，精确有
\[
 \begin{split}
 \log\frac{ e^{(b(X)+b(Y))/2}\langle v_X^+,v_Y^-\rangle}
                  {e^{-|X-Y|^2/(2h^2)}}=
  \frac{\langle g_X+g_Y,Y-X\rangle}{2h}
                  +\frac{|g_X-g_Y|^2}{8} .
 \end{split}                                                       \tag{1333}
\]
后项非负，第一项与 \((\phi(Y)-\phi(X))/h\) 相差至多 \(C M_2 d^2/h\)。
同侧则给
\[
 \log\frac{\langle v_X^\pm,v_Y^\pm\rangle}
                  {e^{-|X-Y|^2/(2h^2)}}=
   \mp\frac{\langle g_Y-g_X,Y-X\rangle}{2h}
                  -\frac{|g_X-g_Y|^2}{8}
       \ \le\ C M_2 d^2/h .
                                                                    \tag{1334}
\]
异侧换号时 (1333) 只将第一项反号。因此每个方向都适用同一上端，毋须先将核对称化。

## 2　先放宽近步，再取内积

在异侧配方上将近步积分扩大到 \(\mathscr X^2\)，均是非负核。以 \(f^\sharp(X) e^{b(X)/2} z_{G,h}^{-E/2} e^{-S(X)/(2h^2)}\)
作每侧高斯特征的乘子，异侧积分成为两个环境向量的内积。Cauchy 将之控制为两个同侧积分的几何平均。同侧近步用 (1334)；远步只需 \(\|g_X\|\le P(L)\)，移心后的环境距离在 \(d\ge\delta\) 时仍至少为 \(c d\)。故远步行列和，包括两个 \(b/2\) 的端乘子，至多 \(\exp(P(L)-c'\delta^2/h^2)\)。原近步二次型也至多为 \(e^{P(L)}\|f\|^2\)。展开两份平方根，用 \(\sqrt{x+y}\le\sqrt x+\sqrt y\)，将远步项统一吸收到 (1332) 即得。这里 \(M_2\delta^2/h=o(\delta^2/h^2)\)，故异侧的整体因子也不影响负指数尾。

本配方依赖的是电价正好等于表示环境中的弦平方一半。没有将表示上的 Haar 密度改成环境 Lebesgue 密度。环境积分只用于表示内积，真实两端仍用原概率 Haar。
