# 同一对真场上按总作用分层

2026-12-17。沿 [RT1–7](../physical-return171/MATCH.md)、[RT8–18](../physical-return171/FLOW.md)、[RT19–31](../physical-return171/RETURN.md)。本篇处理所有储备数，特别包括原式 (29) 的固定两份。时间均为辅助时间。

## 1　单个核与一族标量问题

四维原各向同性基本 \(SU(2)\) Wilson，正边各用一次概率 Haar，令 \(V=L^4,\ 8\mid L,\ \beta\ge1\)。取 \(k=1,2\) 份被测场 \(U\) 与 \(N\ge1\) 份储备场 \(Z\)，\(n=k+N\) 为偶数。所有起点独立同律 \(\rho\)。每步用 RT1 的均匀重配，固定中央色，或各对独立均匀选色。原两份取 \(k=N=1\)，固定色时即
\[
 T=(K\otimes K)P_{\diamond,C}(K\otimes K).
\]
设 \(\mathcal D_m(v)=\langle v,(I-T_n^m)v\rangle\)。读数可取

* \(v=f(U)\)，\(f\) 为被测份上任意有界向量。
* \(k=1,\ v=Jf=f(U)-f(Z_1)\)，其中 \(f\) 只读空间边。这里 \(Z_1\) 表示储备中的第一份场。储备流仅动时间边，所以任意 \(N\ge1\) 的同一论证成立，见 [RT96](../physical-return171/WIDTH.md)。

内积对向量求和，\(\|f\|_\infty\) 用欧氏模。取
\[
 Y=\beta\sum_{\alpha\le k} S(U_\alpha),\quad
 B=NV/256,\quad c_j=j\sqrt B,\quad s_j=Y-c_j.
 \tag{BT1}
\]
这里 \(Y\) 未除体积。以下 \(A_0\) 是充分大的**绝对常数**，只取 \(|c_j|\le A_0 B\) 的有符号整数中心。对每个中心令
\[
 w_j=\exp[-B\,\psi(s_j/B)],\quad
 Z_j=E_{\rho^k} w_j,\quad d\mu_j=Z_j^{-1} w_j\,d\rho^k,\quad
 H_j=D^*_{\mu_j}D,\qquad D=\beta^{-1/2}d .
 \tag{BT2}
\]
下标 \(j\) 在此处表示作用层，与硬号编号无关。固定充分大的 \(\kappa\) 和充分小的 \(a_0>0\)，取光滑偶凸函数 \(\psi\)，在 \(|x|\le2a_0\) 为 \(\kappa x^2\)，在 \(|x|\ge4a_0\) 线性，\(0\le\psi''\le2\kappa,\ |\psi'|\le1/4\)。先取 RT27–31 所需有限阶及矩数，再取 \(\kappa\) 大于所需各指数常数的八倍，最后缩小 \(a_0\)。缩小不改变这些常数。由二次和线性下界
\[
 \sum_j w_j^\nu\le C_\nu\quad(\nu>0),\qquad
 \sum_j w_j\ge e^{-\kappa/4}\quad(0\le Y\le A_0 B-\sqrt B).
 \tag{BT3}
\]
第一式将中心按 \(|s_j|/\sqrt B\) 分段，每段至多两点。故 \(\sum Z_j\) 在两正常数间，用了 [SH34](../physical-shell169/SHELL.md) 的 \(E e^{Y/2}\le C^{6kV}\) 和充分大的 \(A_0\)。如要将 \(Z_j\) 归一，只改下式常数。

记 \(R_t(x)=tx/(1+tx)\)，
\[
 \mathcal B_t(f)=\sum_j Z_j\left\langle f,e^{-H_j}R_t(H_j)f\right\rangle_{\mu_j}.
\]
**分层比较。** 有与 \(m,N,L,\beta,f\) 无关的 \(c,C>0\)。对充分大的 \(L\)，整数 \(m\ge1\)，
\[
 \boxed{\quad
 \mathcal D_m(v)\ \ge\
 c\,\mathcal B_{m/(1+L^2/N)}(f)
      -C(1+m)e^{-c B}\|f\|_\infty^2 .
 \quad}                                                         \tag{BT4}
\]
若各对另外按 [MOVE](MOVE.md) 的规则在保和投影前选相对位移，再复位，则可把 \(1+L^2/N\) 换成一。这里的 \(\mu_j\) 只用于辅助标量比较。抽样根和实际迭代核均未按 \(w_j\) 改权。

这条比较不需总作用在 \(\sqrt V\) 尺度紧，也无需找到一个预占真质量的中心。保留 \(H_j\) 十分重要。把所有 \(H_j\) 换成 \(D^*_{\rho^k}D\) 会把跨越多个作用层的运动按原速算进去，该替换没有由本证明给出。

## 2　加权平滑只付一次

在 \(\mu_j\) 上令 \(t>0\)，取
\[
 W_j=\sqrt t\,D e^{-H_j}(1+tH_j)^{-1} f,\quad
 Q_j=\langle f,e^{-H_j}R_t(H_j)f\rangle_{\mu_j},\quad \delta_j=D^*_{\mu_j}.
\]
对每个预选有限阶 \(d\)，有
\[
 \begin{aligned}
 \sqrt t\langle f,\delta_j W_j\rangle_{\mu_j}&=Q_j,\\
 t\|\delta_j W_j\|_{\mu_j}^2+\sum_{b=0}^d\|D^bW_j\|_{\mu_j}^2&\le C_d Q_j,\qquad
 \sqrt t\|\delta_jW_j\|_\infty\le2\|f\|_\infty .
 \end{aligned}                                                     \tag{BT5}
\]
前式与散度的两式由谱演算及 Markov 性给出。下述核对处理加权势的非局部项。

写 \(Y_j=Y+B\psi(s_j/B)\)。同原乘积球，\(\nabla^h\) 以下均缩放 \(\beta^{-h/2}\)。\(\nabla^bY\) 在 \(b\ge2\) 时，固定一个槽到其余各槽的算子范数至多 \(C_b\)，整张张量的欧氏范数至多 \(C_b\sqrt V\)，因为各面只含四条边。且 \(\|\nabla Y\|^2\le C Y\) 逐场成立。现在
\[
 \nabla^2Y_j=(1+\psi')\nabla^2Y+B^{-1}\psi''\,\nabla Y\otimes\nabla Y.
 \tag{BT6}
\]
单独一块的 \((1+\psi')\nabla^hY\) 沿用原有槽界。其余各项是 \(r\ge2\) 个正阶张量的张量积乘 \(B^{1-r}\psi^{(r)}\)。在相应支撑上 \(Y\le(A_0+4a_0)B\)，故全张量范数至多 \(C_h B^{1-r/2}\le C_h\)。缩放力逐边仍至多 \(C\sqrt\beta\)。

因此 [OD7–9](../physical-order166/README.md) 对 \(\mu_j\) 的固定阶有界版成立。具体地，\(H_{1,j}\) 是加权一形式 Laplace，零阶项为 BT6 加 \(2/\beta\)。在 \(\nabla^bH_{1,j}v\) 中将缩放导数移过粗 Laplace，带势的项只含一个输入槽与 \(\nabla^hY_j,\ h\ge2\) 收缩，或同一球的曲率交换带力。前者用 BT6，后者用曲率 \(O(1/\beta)\) 与逐边力上端，各项范数至多 \(C_b\sum_{r\le b}\|\nabla^r v\|\)。与 \(\nabla^b v\) 配对控制 \(\|\nabla^{b+1}v\|^2\)。对 \(v,H_{1,j}v,\ldots\) 同时递推，谱定理给
\(\|\nabla^b e^{-H_{1,j}/2}v\|\le C_b\|v\|\)。右架和协变固定阶相互转换的系数也只在同一球。取 \(v=\sqrt t\,D e^{-H_j/2}(1+tH_j)^{-1} f\)，则 \(\|v\|^2\le Q_j\)。用 \(H_{1,j}D=DH_j\) 得 BT5。全程不需 \(\inf Z_j\) 的下端。

## 3　合并中心，保留各层真实的散度

取 \(\tau_j=\tau(s_j/B)\) 光滑，\(0\le\tau\le1\)，在 \([-a_0/2,a_0/2]\) 为一，支撑在 \((-a_0,a_0)\)。使用 RT17 的 \(C_0=A_0+1\)。在每层取
\[
 U_j=w_j\tau_j W_j,\qquad
 \delta U_j=w_j\tau_j\delta_j W_j-w_j D\tau_j\cdot W_j,\qquad
 \delta=D^*_{\rho^k}.                                           \tag{BT7}
\]
导数 \(Dw_j\) 已在第一项内精确抵消。给每个 \(j\) 分别用 RT16 的密度 \(\phi_j=\phi_{s_j}\) 与 \(\bar u_j=\int u\phi_j\,d\rho^N\)，从同一个全部副本上的函数 \(u\) 出发。RT23 中的系数均只动 \(U\) 与储备时间边，故
\[
 \sum_j\langle\bar v_j,\delta U_j\rangle
  =\sum_j\langle f,\delta U_j\rangle
  =t^{-1/2}[\mathcal B_t(f)+e_1],\qquad
 |e_1|\le C(1+\sqrt t)e^{-cB}\|f\|_\infty^2 .                   \tag{BT8}
\]
在 \(Jf\) 的读法，\(\bar v_j-f\) 是与 \(U\) 无关的常列。误差来自 \(1-\tau_j,D\tau_j\)，用 BT3、5 及
\(\sum_{|s_j|\ge a_0 B/2}w_j\le Ce^{-cB}\)，后者仍按距离求和。过渡处 \(|D\tau_j|\le C/\sqrt B\)。

记 \(H\) 为 RT1 的真实逐对亏损和。所需两个合并估计是
\[
 \begin{aligned}
 \left|\sum_j\langle\bar v_j-\bar u_j,\delta U_j\rangle\right|^2
    &\le C\|v-u\|^2\big[\mathcal B_t(f)/t+e^{-cB}\|f\|_\infty^2\big],\\
 \left|\sum_j\langle\bar u_j,\delta U_j\rangle\right|^2
    &\le C(1+L^2/N)\langle u,Hu\rangle\,\mathcal B_t(f).
 \end{aligned}                                                     \tag{BT9}
\]
第一行在同一对或同一批副本上逐场用
\[
       \left|\sum_j b_j\right|^2
       \le C\sum_j w_j^{-1/4}|b_j|^2.                              \tag{BT10}
\]
这只是 BT3。取 \(b_j=\phi_j\delta U_j\)，RT18 付 \(e^{C_*s_j^2/B}\)，在此支撑上 \(w_j^{1/4}e^{C_*s_j^2/B}\le1\)。用 BT7、5 即得。第二项含 \(D\tau_j\) 时还剩一份 \(w_j^{1/2}\) 在过渡区。

**第二行的证明细节。** 不能直接对 RT20 的右边开根求和。对每个无序对 \(a\)，在 RT27 中把所有项的伴随先按同一末投影合并，在 RT28 把同一对的整散度合并。配对及末投影均与 \(j\) 无关，故合并前每个系数的二范平方只需加权 \(w_j^{-1/4}\)，按 BT10 计算。这里权放在已经求导的系数上，无须末投影与任何 \(w_j\) 对易。

逐项检查 [RT27–31](../physical-return171/RETURN.md) 的加权版本。

1. 储备积分中 \(w_j^{-1/4}\) 是常数。被测积分中 RT30 的分部权换为 \(e^{C s_j^2/B}w_j^{-1/4}\)。导数增项至多 \((2C+\kappa/2)a_0\) 倍同一力平方，取 \(a_0\) 足够小即可吸收。粗点 Fourier 逆只对空间指标求和，该权对所有指标相同。RT30 首行及 \(\mathcal G\le CL^2\mathcal N\) 因此成立。RT30 次行中的指定导数先作用在整个 \(U_j\) 上，支撑重叠仅按被求导的坐标计数。
2. 对 \(N\ge2\)，RT31 四行的系数平方依次至多付 \(C,\ CL^2/N,\ C/N,\ C/N\) 倍
\[
      \sum_{b=0}^d E w_j^{-1/4} e^{C_*s_j^2/B}|D^b U_j|^2
                       \le C Z_j Q_j .                            \tag{BT11}
\]
右端用 BT5。为见乘子导数，\(\nabla s_j\) 及其固定阶导在支撑上至多 \(C_b\sqrt B\)。求导 \(w_j\) 后除去 \(w_j\)，每阶张量范数至多 \(C_b(1+|s_j|/\sqrt B)^b\)，由二次指数直接展开。固定次幂均可被余下的 \(w_j^{1/2}\) 吸收。
3. 当 \(N=1\) 时，RT27 仍逐末投影用上述加权，辅助导数打在 \(F\) 上用加权 RT30。对 RT28 的余差先将每个中心的三项合成 RT23，整散度恰为 \(\phi_j\delta U_j\)。用 BT10 及加权 OD7 控制到 BT11。也可直接用 BT7、5 与 \(\|\delta_j W_j\|^2\le C Q_j\)，后式由 \(x e^{-x}\le1\) 得到。这样没有将 \(L^2\) 再乘到 \(\mathcal B_t/t\) 上。

取和证明 BT9。先取光滑列再按二范极限，有限格上所用对偶式均连续。记 \(D_*=1+L^2/N,\ t=m/D_*\)，在 RT3 用极小 \(u\)。由 BT8、9
\[
 \mathcal B_t\le C\sqrt{\mathcal D_m(v)}
       \sqrt{\mathcal B_t+t e^{-cB}\|f\|_\infty^2}
          +C(1+\sqrt t)e^{-cB}\|f\|_\infty^2 .
\]
平方配方即得 BT4。这里没有逐层重抽新的储备场。所有中心共用 RT3 的同一个极小函数。
