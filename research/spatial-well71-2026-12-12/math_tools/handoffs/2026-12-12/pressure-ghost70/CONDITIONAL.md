# 固定或增长的低频输入下，真实体积的对数余项

在 [FP (F1)–(F6)](FP.md)、[INPUT (F7)–(F10)](INPUT.md) 的选择次序下，沿用 \(x,\eta,\xi=x+\eta,\ u=l+h_x\) 的记号。固定 \(K_\pm\)，\(0<K_-\le m\tau\le K_+<\infty\)。用
\[
       \mathcal U_x=\{\|h_x\|_8\le M\tau N^{1/8}\},\qquad
       \sigma_x=\tau\ell+\tau |x|,\qquad \ell=\log(2m).
\]
主方案为 \(w(\xi)=v(\xi)-v(x)\)，备选速度为 \(w(\xi)=P_H v(\xi)\)。取
\[
     B_J(\xi)=j_b(u(\xi))-\tau^2 J_{b,2}(R\xi),
             \qquad J_{b,2}(d)=\tfrac12 j_b''(0)[d,d].
\]
梯度和 Hessian 均对全部白化变量 \(\xi\) 取，且始终先微分实际函数，再限制到域内。\(c_J\) 是 [第 69 轮 DENSITY (G8)](../pressure-ghost69/DENSITY.md) 的普通无限格收缩。对任一固定 \(p\ge 2\)，
\[
 \boxed{\quad
 \left\|
  \sup_{\substack{|x|\le\epsilon_B/\tau\\\eta\in\mathcal U_x}}
   \frac1{\sigma_x}\left(
    \frac{|B_J(x+\eta)-N\tau^4c_J|}{1+|x|^2}
     +\frac{|\nabla_\xi B_J(x+\eta)|}{1+|x|}
     +\|\nabla_\xi^2B_J(x+\eta)\|\right)
                  \right\|_{L^p_{\gamma_H}}\le C_{a,K,M,B,p}.
 \quad}                                                            \tag{F12}
\]
空集上确界取零。允许将 \(j_b\) 换成含真实常值列的相对对数 \(j_b+r\)，仍扣除同一个简化列的二次式。这里的 \(c_J\) 不随 \(B\)、图、背景、固定长宽比或分组破并列而改变。

特别对 \(\tau|x|\to0\)，域内标量误差、全方向梯度和 Hessian 的固定阶矩开根分别为
\(o(1+|x|^2),o(1+|x|),o(1)\)。例如 \(|x|\le m^{11/20}\) 时，(F12) 括号内三项之和的统一上端为 \(O_{L^p}(m^{-9/20})\)。若只需要将误差吸收到小的低频二次势，可先固定 \(B\) 再缩小 \(\epsilon_B\)，因 (F12) 的常数在继续缩小 \(\epsilon_B\) 时不增加。这里控制的是给定 \(x\) 的高频 Gaussian 下的矩，不从这些矩直接推出指数可积性。

## 1　以零低频为基点

设 \(\mathcal E=\{\tau\|A(\eta)\|\le D_K\}\)，\(A=Dv\)。由 [INPUT §2](INPUT.md)，\(\gamma_H(\mathcal E^c)\le C e^{-c/\tau^2}\)。先限制到 \(\mathcal E\) 且 (F12) 的上确界非空的事件 \(\mathcal D\)。在 \(\mathcal D\) 上可以对所有 \(|x|\le\epsilon_B/\tau\) 考虑 \(u_x=u(x+\eta)\)，即使个别 \(x\) 不满足 \(\eta\in\mathcal U_x\)。确实
\[
          \|u_x-u_0\|_4
       \le C_a\tau |x|(1+\tau\|A(\eta)\|+C_a\tau |x|)
       \le C_{a,K}\rho,\qquad \rho=\tau|x|.                      \tag{F13}
\]
从一处满足 (F1) 的 \(u\) 出发，(F2) 之后的扰动界给出整个球内 \(\|L(u_x)\|\le1/4\) 且 \(\|u_x\|_\infty\) 落在固定逐边小球。这一步允许进一步缩小 \(\epsilon_B\)。另有 \(\|u_x\|_4\le C_{a,K,M}\)，无须把这最后一个常数选小。所有 \(u_x\) 的 \(\|D_\xi u\|\le C_{a,K}\)，由 \(\mathcal E\) 及 (F8)。

基点满足
\[
 \|1_{\mathcal D}(B_J(\eta)-N\tau^4c_J)\|_{L^p_{\gamma_H}}+
 \|1_{\mathcal D}\nabla_\xi B_J(\eta)\|_{L^p_{\gamma_H}}
                            \le C_{a,K,M,B,p}\tau\ell .            \tag{F14}
\]
给出把 [GHOST (G12)](../pressure-ghost69/GHOST.md) 用到这里需要的两项改变。

**第一项为低频条件。** 在完整标准 Gaussian \((z,\eta)\in E_L\oplus E_H\) 下，对任意次数不超过 \(d\) 的向量或矩阵多项式 \(F\)，任取值域范数，有
\[
   \|F(0,\eta)\|_{L^p_{\gamma_H}}\le C_{a,B,d,p}
                                    \|F(z,\eta)\|_{L^p_{\gamma}} .
\]
将低频变量上次数不超过 \(d\) 的实多项式取 Gaussian 正交归一基 \(f_j\)。用
\(\sum_j f_j(0)f_j(z)\) 积分便复现 \(F(0,\eta)\)，其共轭指数范数有界，因为 \(\dim E_L\le C_a(1+B)^4\)。先对完整变量求梯度再用此式也成立。由 \(P_L v(\eta)=P_L A(\eta)=0\) 及 \(v(0)=A(0)=0\)，在 \(x=0\) 处，(F7) 的值与一阶全导数恰好等于未投影速度的对应量。因此 [CHAOS (G7)](../pressure-ghost69/CHAOS.md) 的 \(D_3,D_4-E_\gamma D_4\) 及梯度均保留其原固定阶矩上端，允许常数依赖 \(B\)。中心常数仍是完整 \(E_\gamma D_4\)。[RATE (G13)](../pressure-ghost69/RATE.md) 给
\(\left|\tau^4 E_\gamma D_4-N\tau^4 c_J\right|\le C_{a,K}\tau\ell\)。
这里复现只用于有限次多项式，不把整个带截断的对数代入。

**第二项为域的放宽。** 写 \(Z=R\eta,\ Y=Rv(\eta),\ M_1=L_1(Z),\ L_0=L(u_0)\)。下文以 \(O_p(t)\) 表示在 \(\gamma_H\) 下的 \(L^p\) 范数至多 \(C_{a,K,M,B,p}t\)，对每个固定 \(p\ge2\) 成立，凡用到实际对数时均限于 \(\mathcal D\)。由多项式复现、[LINEAR (G2)](../pressure-ghost69/LINEAR.md) 和 [SQUARE (1)](../pressure-ghost68/SQUARE.md)，
\[
   \|M_1\|=O_p(\ell),\quad \|M_1^2\|_{\rm HS}=O_p(\sqrt N),\quad
             \|Z\|_\infty=O_p(\sqrt\ell),\quad \|Y\|_\infty=O_p(\ell).
\]
逐边的 \(Z,Y\) 有任意固定阶的一致矩。逐行局部界给
\[
 \begin{split}
  \|L_0-\tau M_1\|_{\rm HS}
    &\le C_a(\|u_0\|_4^2+\tau^2\|Y\|_2)=O_p(\sqrt N\,\tau^2),\\
  \|L_0-\tau M_1\|
    &\le C_a m(\|u_0\|_\infty^2+\tau^2\|Y\|_\infty)=O_p(\tau\ell).
 \end{split}
\]
对平方按原次序相减，故 \(\|L_0\|=O_p(\tau\ell)\)，\(\|L_0^2\|_{\rm HS}=O_p(\sqrt N\,\tau^2)\)。一阶全微分满足
\(\sup_{|d|=1}\|\partial_{\xi,d} L_0\|_{\rm HS}\le C_{a,K}\)，由 \(\|D_\xi u_0\|\le C_{a,K}\)。

具体地，前三个迹与逐边 Haar 的 Taylor 余项只要求逐边小。由 [GHOST §1](../pressure-ghost69/GHOST.md) 固定一处的绝对系数和，值和梯度分别至多
\(C_a\|u_0\|_5^5,\ C_{a,K}\|u_0\|_8^4\)，故为 \(O_p(N\tau^5),O_p(\sqrt N\tau^4)\)。代入 \(Z,Y\) 后仍带 \(\tau^5\) 或更高幂的有限次多项式，值与梯度的上端均为 \(O_p(N\tau^5)\)，由完整 Gaussian 的固定次估计和上述复现。四次及以上所有实际迹，减去 \(-\tau^4\operatorname{Tr}M_1^4/4\)，值与梯度为
\[
                  O_p(N\tau^5\ell),\qquad O_p(\sqrt N\tau^3\ell).
\]
确实四次迹的差按循环顺序抽出 \(\|L_0-\tau M_1\|_{\rm HS}\)，再抽出同类相邻平方的 Hilbert–Schmidt 范数和一次算子范数。更高次和至多 \(2\|L_0^2\|_{\rm HS}^2\|L_0\|\)，此处只须 \(\|L_0\|\le1/2\)。梯度按循环求导，取微分的 Hilbert–Schmidt 范数，剩下至少一个平方和一份算子，见 [GHOST §2](../pressure-ghost69/GHOST.md)。所有余项在 \(m\asymp_K1/\tau\) 时均为 \(O_p(\tau\ell)\)。保留的多项式为 \(\tau^2 J_{b,2}(Z)+\tau^3D_3+\tau^4D_4\)，由第一项改变中的矩界即得 (F14)。

## 2　沿低频移动，二次式的 Hessian 必须同时相减

令 \(\mathfrak B=j_b''(0)|_E\) 视作边算子。用 \(\sigma_x=\tau\ell+\rho\)。以下带 \(x\) 的 \(O_p(t_x)\) 均指在 \(\mathcal D\) 上先除以 \(t_x\)，再对整个低频球取上确界，所得随机量有各固定阶的一致矩。由 (F13)、第 1 节和 (F8)，
\[
 \begin{split}
    \|L(u_x)\|+\|u_x\|_\infty &= O_p(\sigma_x),\\
    \|D_\xi u_x-\tau R\| &= O_p(\sigma_x),\\
    \|u_x\|_2\le C_{a,K,M}m,\qquad
    \|u_x-\tau R\eta\|_2 &= O_p(1+m\rho).
 \end{split}                                                       \tag{F15}
\]
第一行用 \(4\to{\rm op}\) 的局部 Lipschitz 界。第二行实际为
\(\tau^2\|R D w(\eta+x)\|\le\tau^2\|S(\eta)\|+C_a\tau^2m|x|\)，所以是 \(O_p(\tau\sqrt\ell+\rho)\)。第三行由四次范数乘 \(O_a(m)\) 和 \(\tau^2\|Y\|_2=O_p(1)\)。这些随机上端对 \(x\) 的依赖均已显式取出。

由 [FP (F3)–(F4)](FP.md) 可得
\[
  \|j_b''(u_x)-\mathfrak B\|=O_p(\sigma_x),\qquad
  \|j_b'(u_x)-\mathfrak B\,\tau R\eta\|_2=O_p(m\sigma_x).
                                                                    \tag{F16}
\]
这里梯度取在 \(E\) 上。第二式用了 \(m\tau\ge K_-\)，以 \(m\sigma_x\) 吸收 (F15) 的常量项。由于 \(\mathfrak B\) 与扭转平移对易且逐块有界，
\[
    \|R^*\mathfrak B R\|_{\rm HS}^2\le C_a N\ell,\qquad
    \tau^3|R^*\mathfrak B R\eta|=O_p(\tau^3\sqrt{N\ell})
                                    =O_p(\tau\sqrt\ell).
\]
第二式用高频 Gaussian 的线性矩，不能仅用 \(R\) 两次最大奇异值。

链式法则给精确等式
\[
 \begin{split}
 \nabla_\xi^2 B_J(x+\eta)
    ={}&(D_\xi u_x)^* j_b''(u_x)D_\xi u_x
                                 -(\tau R)^*\mathfrak B(\tau R)\\
       &+\tau^2\big\langle P_H R^*j_b'(u_x),\, D^2w\big\rangle .
 \end{split}                                                       \tag{F17}
\]
前两项合在一起为 \(O_p(\sigma_x)\)，由 (F15)–(F16) 及 \(\|D_\xi u_x\|+\|\tau R\|\le C_{a,K}\)。主方案的最后一项在两根低频腿上精确为零。一般方向先用 \(\|D^2w\|\le 2\|D^2v\|\le C_a\)，再用 (F16) 减去线性主项，得
\[
    O_p(\tau^2 m^2\sigma_x)+O_p(\tau^3\sqrt{N\ell})
                                     =O_p(\sigma_x).
\]
因此整个 Hessian 是 \(O_p(\sigma_x)\)。若把 (F17) 第一行两项各自取范数，所余一般只有 \(C_{a,K}\)，两次积分会留下同阶的 \(|x|^2\) 而无法用于增长输入。若在第二行将 \(j_b'\) 直接按最坏方向的 \(\|u_x\|_2\) 处理，也会有同样损失。

沿 \(s x,\ 0\le s\le1\) 积分一次、两次，由 \(\sigma_{sx}\le\sigma_x\) 和 (F14)，得到 (F12) 的梯度和标量部分。真实常值列的修正由 [FP (F5)](FP.md) 及
\(\|D_\xi u_x\|\le C_{a,K}\)，\(\|D_\xi^2 u_x\|\le C_a\tau^2m\)
给出 \(O_{a,K,M}(m^{-1})\) 的零、一、二阶贡献。提出的 \(J_b|_{E_0}\) 在相对零点对数中消去。

## 3　去掉辅助事件

若 \(\mathcal E\) 失败，仍只在 \(\eta\in\mathcal U_x\) 上读数。由 (F1)–(F5) 沿 \(s u_x\) 积分，
\[
            |j_b(u_x)|\le C m^2,\quad
            \|j_b'(u_x)\|_2\le C m,\quad
            \|j_b''(u_x)\|\le C .
\]
加入真实列保持这些上端。由 (F8) 第一行，\(D_\xi u_x,D_\xi^2 u_x\) 的范数有 \(m,|\eta|\) 的固定次多项式上端，在球上取上确界仍然如此。扣除的二次式及其微分也相同，且 \(\sigma_x^{-1}\le C_K m\)。因此 (F12) 左端在此事件的贡献至多固定次幂的 \(m\) 乘 \(e^{-c_p/\tau^2}\)，用 Cauchy 和 \(\dim E_H=O_a(m^4)\) 即得。由此证明 (F12) 在所写整个域上成立。有限维球与闭条件给出的上确界可测，例如按紧集投影对各超水平集检查即可。
