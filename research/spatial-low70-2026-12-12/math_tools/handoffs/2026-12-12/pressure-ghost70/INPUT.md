# 给定低频的试变量和共同截断

沿用 [FP (F1)](FP.md)。令 \(R=\iota_E D_b^{-1/2}\)，将边值域按需要视作 \(E\) 的子空间。低、高投影分别记为 \(P_L,P_H\)。\(R\) 保持这两块，有
\[
 \|R\|_{2\to2}\le C_a m,\qquad
 \|R\|_{2\to4}+\|R\|_{2\to\infty}\le C_a
\]
由 [FOURIER (9)–(16)](../variance62/FOURIER.md)。设
\[
  \xi=x+\eta,\quad x\in E_L,\quad \eta\sim\gamma_H=N(0,I_{E_H}),
   \quad \chi=|x|,\quad \rho=\tau\chi,\quad \ell=\log(2m).
\]
概率范数只对 \(\eta\) 取，\(x\) 作为定值。速度 \(v\) 按 [ORDER](../spatial-third69/ORDER.md) 在**整个** \(E\) 上分配三次顶点，将共轭动量合组后取最大组，异组等长时按确定次序破并列。记 \(A=Dv\)，使用
\[
 \begin{split}
   w(\xi)&=v(\xi)-v(x)=v(\eta)+A(x)\eta,\qquad
   T_x(\eta)=\eta+\tau w(x+\eta),\\
   u(\xi)&=\tau R(\xi+\tau w(\xi))=l+h_x,\quad
       l=\tau Rx,\quad h_x=\tau RT_x(\eta).
 \end{split}                                                       \tag{F7}
\]
本次删去两个输入都在低频的部分，余项自动输出到高频。确实 \(P_L v(x+\eta)=P_L v(x)\)，因为输出 \(\kappa<B/m\) 时两输入均在该界内。特别 \(P_L v(\eta)=0,\ P_L A(\eta)=0\)，后式在全部列上成立。故
\[
 \begin{split}
    D w(\xi)&=A(\eta)+A(x)P_H,\\
    D^2 w[d,e]&=D^2v[d,e]-D^2v[P_Ld,P_Le].
 \end{split}
\]
若 \(P\) 是原三次式，则
\[
      P(x+\eta)-\langle\eta,w(x+\eta)\rangle
                   =P(x)+\langle \eta,P_H v(x)\rangle.
\]
纯低频项满足 \(\tau|P(x)|\le C_a\rho\chi^2\)，末项乘 \(\tau\) 后的 \(L^p_{\gamma_H}\) 与高频梯度至多 \(C_{a,p}\tau\chi^2\)，由下述速度范数界和线性 Gaussian 矩。特别 \(|x|\le m^{11/20}\) 时，上述三次余项乘 \(\tau\) 后，值的固定阶矩开根为 \(o(1+\chi^2)\)，高频梯度的为 \(o(1+\chi)\)。其中 \(\langle \eta,P_H v(x)\rangle\) 一般并不恒等于零。

也允许备选速度 \(w(\xi)=P_H v(\xi)\)，这时 \(D w=P_H A(\xi)\)，\(D^2w=P_H D^2v\)，上述三次余项只有 \(P(x)\)。以下所有界及 [条件对数余项](CONDITIONAL.md) 两种速度均适用。

## 1　速度导数经物理逆平方根后的矩

用 \(\|\cdot\|\) 表矩阵算子范数，\(\|\,\cdot\,\|_{p}\) 作用于随机量时专指概率 \(p\) 次矩开根。设 \(S(\eta)=RP_H A(\eta)\)。对任意固定 \(p\ge2\)，
\[
 \begin{split}
    \|A(d)\|&\le C_a|d|,\qquad |D^2 v[d,e]|\le C_a |d||e|,\\
    \big\|\,\|A(\eta)\|\,\big\|_{p}
       &\le C_{a,p}m,\qquad
    \big\|\,\|P_H A(\eta)P_H\|\,\big\|_p\le C_{a,p}m/\sqrt B,\\
    \big\|\,\|S(\eta)\|\,\big\|_p&\le C_{a,p} m\sqrt\ell .
 \end{split}                                                       \tag{F8}
\]
这里取 \(1\le B\le m\)，各常数无需依赖 \(B\)。若 \(B\) 最后固定，只在充分大 \(m\) 使用。第一行即 [OUTPUT (4)](../spatial-pressure68/OUTPUT.md) 和极化对称。由 (1)–(3) 的同一证明，
\[
 \begin{split}
   E v(\eta)&=0,\qquad E v(\eta)v(\eta)^*\preceq C_a I,\\
   E A(\eta)A(\eta)^*&\preceq C_a I,\qquad
   E A(\eta)^*A(\eta)\preceq C_a\operatorname{diag}(\kappa_q^{-2}).
 \end{split}
\]
均值由扭转平移等变性和无不动向量得到。行方差在去低频后只减小，因为二次式去均值后只剩两份交叉配对，线性式直接删列。\(R\eta, RP_H v(\eta)\) 每一边的所有固定阶矩一致有界。

\(S\) 的左方差上端为 \(C_a\operatorname{diag}(\kappa_p^{-2})\)。其右方差在动量 \(q\) 的块至多
\[
     \frac{C_a}{N\kappa_q^2}
           \sum_{r:\ p=q+r,\ p,r\ne0}
                     \frac1{\kappa_p^2\kappa_r^2}
            \le C'_a\ell\kappa_q^{-2}.                            \tag{F9}
\]
因为速度输出为 \(p\) 时长度最大，三次张量给该线性矩阵的 Gaussian 系数至多 \(C_a/(\sqrt N\,\kappa_p\kappa_q\kappa_r)\)。按颜色只需有限组卷积，位移网格上的两份倒四次和各至多 \(C_aN\ell\)。左右方差均与扭转平移对易。

具体取实矩阵 \(D\) 为上面三个随机线性矩阵之一，以
\(\mathcal M=\left(\begin{smallmatrix}0&D\\D^*&0\end{smallmatrix}\right)\)
对称化，\(\Sigma=E\mathcal M^2\)。对任意固定整数 \(j\ge 2\)，有
\[
 E\operatorname{Tr}\mathcal M^{2j}
       \le (2j-1)^j\operatorname{Tr}\Sigma^j .
\]
如 [OUTPUT §2](../spatial-pressure68/OUTPUT.md)，分部积分后在本征基按两个幂次作算术几何平均，先得 \((2j-1)E\operatorname{Tr}\Sigma\mathcal M^{2j-2}\)，再用两次 Hölder 即可。对前两矩阵取 \(j=4\)。全矩阵的 \(\operatorname{Tr}\Sigma^4\le C_a Nm^4\)，高高矩阵的上端为 \(C_aN(m/B)^4\)，后者由 \(\kappa\ge B/m\) 分壳。对 \(S\) 取 \(j=3\)，(F9) 给 \(C_a N m^2\ell^3\)。为覆盖更大 \(p\)，可直接取 \(j\ge\max(4,p/2)\)，三项上端依次为
\(C_{a,j}Nm^{2j-4}, C_{a,j}N(m/B)^{2j-4}, C_{a,j}\ell^jNm^{2j-4}\)。
开 \(2j\) 次根得 (F8)。若在最后一行仅对 \(R,A\) 各取最大算子范数再相乘，会把 \(m\sqrt\ell\) 换成 \(m^2\)，不能用于低频移动。

## 2　对整个低频球可共用一个高频截断

先固定 \(K_\pm\) 和图、形状，选 \(M\) 足够大，再固定 \(B\) 足够大使 [FP (F2)](FP.md) 及以下条件成立，最后取 \(\epsilon_B>0\) 足够小，允许依赖先前常数。记 \(r_B=\epsilon_B/\tau\)。可以取 \(D_K<\infty\) 及仅依赖 \(\eta\) 的 Lipschitz 函数 \(0\le\psi\le1\)，使
\[
 \begin{split}
  \gamma_H\{\psi\ne1\}+E_{\gamma_H}|\nabla\psi|^2
              &\le C e^{-c m},\\
  \operatorname{supp}\psi\ \subset\
       \left\{\tau\|A(\eta)\|< D_K,\quad
       \sup_{|x|\le r_B}\tau\|P_H A(x+\eta)P_H\|<\tfrac14,\quad
       \sup_{|x|\le r_B}\|h_x\|_8<\tfrac12 M\tau N^{1/8}\right\}.
 \end{split}                                                       \tag{F10}
\]
未归一 \(\|h_x\|_8\) 按边计。\(l=\tau Rx\) 满足 \(m\|l\|_\infty\le C_{a,B}\rho\)，因为每个低频归一基向量有 \(N^{-1/2}\) 的逐点因子，且 \(\|R\|\le C_a m\)。因而 (F10) 在整个球上给出 (F1)。

证明如下。前两随机量的 Lipschitz 常数均为 \(C_a\tau\)。第一量期望至多 \(C_a K_+\)，第二至多 \(C_a(K_+/\sqrt B+\epsilon_B)\)，由 (F8)。充分增大 \(D_K,B\) 后缩小 \(\epsilon_B\)，可以让两个期望小于对应阈值的 \(1/16\)。对第三量先估期望。将
\[
 h_x=\tau R\eta+\tau^2RP_Hv(\eta)+
             \tau^2RP_H A(x)\eta+\alpha\tau^2 RP_H v(x)
\]
逐项处理，主方案 \(\alpha=0\)，备选速度 \(\alpha=1\)。前两项的逐边八阶矩开根为 \(C_a\tau,C_a\tau^2\) 以内。第三项对 \(x\) 线性。对低频每一单位基向量 \(e\)，\(\|(RP_H A(e)\eta)_j\|_{L^8_{\gamma_H}}\le C_a\) 对任一边坐标 \(j\) 成立，由 \(R\) 的行范数、(F8) 第一行。于是该项在球上取上确界的逐边八阶矩开根至多 \(C_{a,B}\tau^2 r_B\)。最后 \(v(x)\) 只有 \(\kappa\le 2B/m\) 的输出，且 \(|v(x)|\le C_a |x|^2\)，故
\(\|RP_Hv(x)\|_\infty\le C_{a,B}|x|^2/m\)。因此
\[
 E\sup_{|x|\le r_B}\|h_x\|_8
   \le \tau N^{1/8}\big(C_a(1+\tau)+C_{a,B}
                         (\epsilon_B+\epsilon_B^2/K_-)\big).
\]
先选 \(M\) 控制第一项，最后缩小 \(\epsilon_B\) 控制其余项，可令右端小于 \(M\tau N^{1/8}/32\)。

在 \(\{\tau\|A(\eta)\|\le D_K\}\) 这个凸集上，第三个随机量的 Lipschitz 常数至多 \(C_{a,K}\tau\)，由 \(R:\ell^2\to\ell^8\) 及 \(\tau\|A(x)\|\le C_a\epsilon_B\)。将其作同常数延拓，由上述期望和 Markov 得延拓的中位数至多阈值的 \(1/4\)，因为凸集外概率指数小。对三个量用 [TRIAL §2](../spatial-pressure68/TRIAL.md) 的 Gaussian 集中，前两者超过半阈值的概率为 \(O(e^{-c/\tau^2})\)，第三为 \(O(e^{-c N^{1/4}})\)。取每量从阈值的 \(1/2\) 到 \(3/4\) 的线性过渡截断并相乘，得到 (F10)。梯度上端至多 \(C(\tau+N^{-1/8})\)，且几乎处处只在过渡带内非零。支撑有界，因在 \(x=0\) 时 \(|T_0(\eta)|\ge(1-\tfrac18)|\eta|\)，再用固定格上的 \(R\) 单射。各 \(T_x\) 在高高算子界小于 \(1/4\) 的开凸集内单射，逆导数至多 \(4/3\)。

## 3　条件速度行列式

在 \(\mathcal A_x=\{\tau\|P_H A(x+\eta)P_H\|<1/2\}\) 上，两种速度的高高导数相同。置
\(V_x=\log\det D_\eta T_x\)，下式中的梯度与 Hessian 允许全部 \(\xi\) 方向。对 \(|x|\le r_B\) 一致有
\[
 \|1_{\mathcal A_x}V_x\|_{L^p_{\gamma_H}}
   +m\|1_{\mathcal A_x}\nabla_\xi V_x\|_{L^p_{\gamma_H}}
   +m^2\big\|1_{\mathcal A_x}\|\nabla_\xi^2 V_x\|\big\|_{L^p_{\gamma_H}}
               \le C_{a,K,B,p}\tau^2.                            \tag{F11}
\]
由 [ORDER (7)](../spatial-third69/ORDER.md)，只需高高块的组对角 \(A_{0,H}\)。每项输出 \(p\) 同组输入必须为 \(-p\)，另一输入为 \(2p\ne0\)，且 \(\kappa_p\ge\sqrt3\)。所以迹恒为零，因为实矩阵的复化迹只看 \(p\) 到 \(p\) 的块。由 (1) 的系数界，
\[
 \|A_{0,H}(d)\|_{\rm HS}^2\le
     \frac{C_a}{N}\sum_{p:\ 2p\ne0}
            \kappa_{2p}^{-2}|d_{2p}|^2\le C_a m^{-2}|d|^2,\qquad
 E\|A_{0,H}(\eta)\|_{\rm HS}^2\le C_a .
\]
二倍映射原像有界，期望估计用倒平方和。对 \(|x|\le r_B\) 有 \(|x|/m\le\epsilon_B/K_-\)，故 \(\|A_{0,H}(x+\eta)\|_{\rm HS}\) 的任意固定矩一致有界。以 \(D=(I+\tau A_{0,H})^{-1}\) 计算，第零、一、二阶上端依次为
\[
  2\tau^2\|A_{0,H}\|_{\rm HS}^2,\qquad
  2\tau^2\|A_{0,H}\|_{\rm HS}\|A_{0,H}(d)\|_{\rm HS},\qquad
  4\tau^2\|A_{0,H}(d)\|_{\rm HS}\|A_{0,H}(e)\|_{\rm HS}.
\]
第一阶用 \(D-I=-\tau D A_{0,H}\) 和零迹。由此得 (F11)。这里没有把速度行列式并入真实 Wilson 规范体积。
