# 单份原作用的可扣部分及其方向导数

2026-12-17，JC11–28。沿 [JC1–10](INPUT.md)。下面所有滤波都在原单份辅助生成元 \(H\) 上，保持原 \(\beta\)、几何和律。先证明一个有限格局部估计，再给出三种在体积速度上集中的量。允许的误差阈值先固定，常数及“充分晚”均可依赖它。

## 1　两类滤波

取一只固定实多项式 \(P\) 且 \(P(0)=1\)，或 \(P(x)=e^{-s x}\) 其中 \(s>0\) 任意固定。用
\[
 \lambda(k)=4\sum_{\mu=0}^3\sin^2(k_\mu/2),\qquad
 \langle F\rangle_{\rm B}=(2\pi)^{-4}\int_{[-\pi,\pi]^4} F(k)\,dk,\qquad
 p(k)=P(2\lambda(k)).
 \tag{JC11}
\]
这是细格的四维 Brillouin 区，区别于粗胞的 \(\omega_\theta\)。规定 \(P\) 不恒为一，\(\langle p^2\rangle_{\rm B}\le1\)，允许变号及等号。记
\[
 Q(x)=\frac{1-P(x)}x,\qquad
 R=P(H)Y,\quad u=D Q(H)Y,\quad B=\frac{u}{\sqrt M},\quad
 y=\frac{Y}{\sqrt M},\quad z=\delta B=\frac{Y-R}{\sqrt M}.
 \tag{JC12}
\]
\(Q(0)\) 按连续值，热流档 \(u=\int_0^s DP_tY\,dt\)。真正的总量在每次换元和投影中仍然是 \(Y\)。

写 \(c(U)=D_B y,\ v(U)=D_B z\)。核心的三个确定数是
\[
 \boxed{\quad
 c_0=1152\langle1-p\rangle_{\rm B},\quad
 v_0=1152\langle(1-p)^2\rangle_{\rm B},\quad
 d_0=2304\langle\lambda p^2\rangle_{\rm B}.
 \quad}                                                        \tag{JC13}
\]
特别 \(c_0>0,\ v_0>0,\ 2c_0-v_0=1152(1-\langle p^2\rangle_{\rm B})\ge0\)。正性分别用 Cauchy 的等号条件和连续性。对任意 \(\epsilon>0\)，存在 \(c_\epsilon,C_\epsilon>0\)，充分晚时
\[
 \Pr_\rho\left\{|c-c_0|+|v-v_0|+
   \left|\frac{|DR|^2}{M}-d_0\right|+\frac{|z|}{\sqrt M}>\epsilon\right\}
       \le C_\epsilon e^{-c_\epsilon V}.
 \tag{JC14}
\]
这里没有假设指定裸点上的比热、作用中心极限定理或均匀谱隙。还要用
\[
 |R|+\sqrt M |z|\le C_P(V+Y),\quad
 |B|+|Dy|+|Dz|\le C_P\sqrt{1+Y/M},\quad
 \|DB\|_{\rm op}+\|D^2y\|_{\rm op}+\|D^2z\|_{\rm op}\le C_P/\sqrt M .
 \tag{JC15}
\]

## 2　局部性、热流和一个平坦矩阵近似

为避免与矩阵 \(\mathcal M\) 混淆，以下 \(F_i=1+\sum_j e^{-\kappa d(i,j)}|f_j|^2\)，\(d(i,j)=\ell_{ij}-1\)。指数 \(\kappa>0\) 可以固定得很小。令 \(T=P,Q\) 或恒等于一，\(h_T=DT(H)Y\)。逐场有
\[
 \begin{aligned}
 |(h_T)_i|&\le C_P F_i^{1/2},&
 |D_j(h_T)_i|&\le C_P e^{-\kappa d(i,j)},\\
 |D_kD_j(h_T)_i|&\le C_P\beta^{-1/2}e^{-\kappa(d(i,j)+d(i,k))},&
 |(h_T-T(2\mathcal M)f)_i|&\le C_P\beta^{-1/2}F_i .
 \end{aligned}                                                   \tag{JC16}
\]
“平坦矩阵近似”先用实际 Hessian \(\mathcal M\)，到最后求迹才用单位场。每个 \(\mathcal M\) 行和列只读固定邻域，\(|D^j\mathcal M|\) 的每个非零块至多 \(C_j\beta^{-j/2}\)，求导槽也在该邻域中。\( |f_i|\le C\sqrt\beta,\ |f|^2\le C Y \) 由每面力平方至多 \(2\beta(1-\operatorname{Re}P_p)\) 及有限重叠给出。

**多项式。** 令 \(\tau=\beta^{-1},\ L_\tau=-\tau\operatorname{tr}\nabla^2+\nabla S\cdot\nabla\)。则 \(H^lY=\beta L_\tau^l S\)。固定 \(l\) 后是每格有限支撑的光滑局部项之和，除去外面的 \(\beta\)，所有局部项及其任意固定阶未缩放导数有一致上端。由面支撑和乘积法则逐次扩大固定邻域即得。每项对 \(\tau\) 为固定次数的多项式。取一次梯度时，所有含 \(\tau\) 的项合计逐行为 \(O_l(\beta^{-1/2})\)。在 \(\tau=0\) 时，置 \(F=\nabla S\)，则
\[
 \nabla L_0^l S=(2\mathcal M)^l F+
          \text{每个局部单项至少含两份 }F\text{ 的余项}.
 \tag{JC17}
\]
这是 \(\nabla L_0 h=\mathcal M\nabla h+\nabla_F\nabla h\) 的归纳。导数打在最后一份 \(F\) 时给 \(\mathcal M F\)，打在矩阵或余项时至少留下两份。其余次数用逐边 \(|F_i|\le C\)。乘回 \(\sqrt\beta\) 给 JC16 最后一式。第一式还用 \(F_i\le C\beta\)，另两式直接按局部导数阶数。对 \(l\ge1\)，\(L_0^l S\) 的每个单项至少含两份原力，故 \(|H^lY|\le C_l(V+Y)\)。

**固定时热流。** 写 \(h_t=P_t^{(1)}f=DP_tY\)，\(0\le t\le s\)。[ZR46、48](../physical-zero173/MARK.md) 的有序热核展开和力矩估计在有限区间上给
\[
 |(P_t^{(1)}A)_i|\le C_s\sum_k e^{-3\kappa d(i,k)}P_t |A_k|,
 \qquad P_t F_i\le C_s F_i.
 \tag{JC18}
\]
第一式可取任意固定指数，逐次近邻移动的 \(l\) 阶总系数至多 \(C^l t^l/l!\)，联络搬运只在同球内。第二式也可从 \(|H F_i|\le C F_i\) 直接比较。这给 JC16 第一式。又因
\(HY=|f|^2-72V+12Y/\beta\)，有 \(H_1 f=2\mathcal M f+12 f/\beta\)。前一恒等式按每个正面四根、球面线性坐标根三计算。由 \(-HY\le72V\) 得 \(P_tY\le Y+72tV\)。

解释 JC16 的两个热流导数界。\(A_{ij}=D_j(h_t)_i\) 的方程如 [TT7](../physical-trace172/WINDOW.md)，主部为 \(\partial_t+D^*D\)。线性零阶项由 \(\mathcal M\) 逐槽作用和同球有界曲率收缩组成。新增源是 \((D\mathcal M)h_t\) 及 \(\beta^{-1}{\rm Rm}*(f,h_t)\) 的同球项，模至多 \(C_s\)，两个原槽在固定邻域。初值为 \(\mathcal M\)。在每组固定边用球内张量范数，乘 \(e^{\kappa' d(i,j)}\)。每次线性移动只改一槽固定格距，故权比有界。无矩阵势的热流是同球平行搬运的平均，取模后收缩，Duhamel 及 Gronwall 给这个加权上确界的 \(C_s\) 界。

再微分一次，保持 \(i,j,k\) 三槽。积球曲率平行，按 [OD8、10](../physical-order166/README.md) 同一协变交换，除上述逐槽线性项外只出现
\[
 (D\mathcal M)*A,\quad (D^2\mathcal M)*h_t,\quad
 \beta^{-1}{\rm Rm}*(f,A),\quad
 \beta^{-1}{\rm Rm}*(\mathcal M,h_t).
 \tag{JC19}
\]
这里星表示固定的局部槽配对，包含各槽的有限重排。粗 Laplace 交换的曲率乘最高导数仍是线性项。每个新源至少把两槽接在固定邻域，含 \(A\) 的第三槽用上段的指数，含 \(h_t\) 的项三槽都相邻。重取较小指数 \(\kappa\le\kappa'/3\)，乘 \(e^{\kappa(d(i,j)+d(i,k))}\) 后，源和初值均至多 \(C_s/\sqrt\beta\)。同样求积给所需界。这里的行列衰减没有从全张量上端擅自推出。

为证余项，设 \(E_t=e^{-2t\mathcal M}\) 为逐场有限矩阵。它及其导数满足
\[
 \begin{aligned}
 |(E_t)_{ij}|&\le C_s e^{-4\kappa d(i,j)},\\
 |(D_k E_t)_{ij}|+\sqrt\beta |(D_kD_k E_t)_{ij}|
    &\le C_s\beta^{-1/2}e^{-4\kappa(d(i,k)+d(k,j))}.
 \end{aligned}                                                     \tag{JC20}
\]
在正规架先用有限邻接的幂级数，再在一次、两次微分的有序指数积分中插入 \(D_k\mathcal M\) 或 \(D_k^2\mathcal M\)。非零项必须通过 \(k\) 的固定邻域。第二行的 \(k\) 是指定槽，未求和。由乘积法则及 \(E_t\) 与 \(\mathcal M\) 对易，
\[
 (\partial_t+H_1)(E_t f)
    =12 E_t f/\beta+(D^*D E_t) f-2\sum_k (D_k E_t)D_k f .
 \tag{JC21}
\]
粗 Laplace 的漂移项为 \(\sum_k f_k D_k E_t\)。由 JC20 和 \(2|f_j f_k|\le |f_j|^2+|f_k|^2\)，右边逐行至多 \(C_s\beta^{-1/2}F_i\)。\(E_0 f=f\)，故 JC18 与 Duhamel 给 \(h_t-E_t f\) 同一上端，可再缩小 \(\kappa\)。对 \(t\) 从零积到 \(s\) 得热流档 \(Q\) 的全部界。由此 JC15 也成立，算子范数用 JC16 行列指数和。

## 3　体积速度的集中

以下以 \(A=\sum_p\beta(1-\operatorname{Re}P_p)=Y\) 计总面价。对任意固定 \(\epsilon>0\)，先选 \(A_0,R_0\) 充分大，由 [SH34](../physical-shell169/SHELL.md) 有
\[
 \Pr\left\{Y>A_0 V\ \text{或}\
      \sum_p Y_p\mathbf1_{Y_p>R_0}>\epsilon V\right\}
      \le C_\epsilon e^{-c_\epsilon V},
 \qquad Y_p=\beta(1-\operatorname{Re}P_p).
 \tag{JC22}
\]
后者可将所有可能的超限面集 \(D_0\) 求并，上端为
\(e^{-\epsilon V/4}(1+C_0e^{-R_0/4})^{6V}\)。
用 \(\sum_i F_i^2\le C(V+\sum_p Y_p^2)\)，在两类面上分别用 \(Y_p^2\le R_0Y_p\) 和 \(Y_p^2\le 2\beta Y_p\)。因此
\[
 \frac1V\sum_i |(h_T-T(2\mathcal M)f)_i|^2
       \le C_P[(1+R_0 A_0)/\beta+\epsilon] .                         \tag{JC23}
\]
所需精度先定，然后取 \(\epsilon\)，再取 \(R_0\) 和充分大的 \(\beta\)。本式没有对四阶矩直接声称体积速度的大偏差。

对任意固定实多项式 \(C(\mathcal M)\)，令 \(U'=C(\mathcal M)f,\ Z=\delta U'\)。也可取 \(U'=u,\ Z=\sqrt M\,z\)。有
\[
 |Z|\le C'(V+Y),\qquad |U'|+|DZ|\le C'\sqrt{V+Y},\quad
 E_\rho e^{tZ}\le e^{C't^2 V}\quad(|t|\le t_0).
 \tag{JC24}
\]
多项式矩阵用局部性、\(|D\mathcal M|\le C/\sqrt\beta\) 及逐边力界。另一种取法用 JC15。为证最后一式，\(E Z=0\)，故分母 \(E e^{tZ}\ge1\)。取 \(t_0\) 足够小，用总面价在 \(Y>A'V\) 上的半指数矩，得到 \(E[Y e^{tZ}]/E e^{tZ}\le C V\)。这里 \(A'\) 先取足够大，例如尾部以 \(e^{-Y/4}e^{Y/2}\) 乘 \(e^{C'|t|V}\) 支付。微分对数母函数后分部得
\(tE[e^{tZ}U'\cdot DZ]/E e^{tZ}\)，绝对值至多 \(C |t|V\)。积分即得。故 \(Z/V\) 在任意固定非零阈值有双侧体积指数尾。

在多项式矩阵的情形还有
\[
 Z=f^\top C(\mathcal M) f-\operatorname{Tr}[\mathcal M C(\mathcal M)]
       -\sum_{i,j}(D_i C(\mathcal M))_{ij}f_j.
 \tag{JC25}
\]
末项在 \(Y\le A_0 V\) 上至多 \(C_{A_0}V/\sqrt\beta\)。迹的每一行只读固定开盒中的有限项。按 [RT115](../physical-return171/FORCE.md) 的局部树规，在盒内将非树边的单位偏差用有限邻面弦距之和控制。每行迹在同时点规变换下不变，合并球内三色后应用局部 Lipschitz 界和固定重叠。与全单位场的总迹差至多 \(C\sqrt{VY/\beta}\)。单位场的格 Fourier 块是每色
\(\lambda(k) I-D(k)D(k)^*\)，其中 \(D(k)_\mu=1-e^{ik_\mu}\)。每个动量的三色共九个横槽，纵槽及全零动量对 \(\mathcal M C(\mathcal M)\) 的迹贡献零。

故对任何在 \(\mathcal M\) 的固定谱区间上连续的实函数 \(C\)，任意固定正精度下除 \(O(e^{-cV})\) 外，
\[
 \frac1V f^\top C(\mathcal M) f
       =9\langle\lambda C(\lambda)\rangle_{\rm B}
                     +\text{所定精度内误差}.
 \tag{JC26}
\]
先作固定一致多项式逼近，因 \(|f|^2\le CY\)，再取格 Fourier 和的 Riemann 极限。对整个谱区间取逼近，包括负特征值。由 JC23、26，分别用 \(C(x)=Q(2x),\,Q(2x)(1-P(2x)),\,P(2x)^2\)，再用 \(V/M=256\) 与 JC24 的第二种取法，即得 JC13–14。没有令 \(\mathcal M\) 与 \(H_1\) 交换。

## 4　可核的尺度与不能交换的极限

对于 \(P(x)=1-x/a\)，\(\langle\lambda\rangle_{\rm B}=8,\ \langle\lambda^2\rangle_{\rm B}=72\)。因而
\[
 c_0=\frac{18432}{a},\qquad v_0=\frac{331776}{a^2}.
 \tag{JC27}
\]
\(a=32\) 给 \(576,324\)。\(a=18\) 给 \(1024,1024\)，若直接用全部 \(z\) 作位移会失去可逆裕量。\(a=16\) 有 \(v_0>c_0\)，而 \(a=9\) 达 \(v_0=2c_0\)。下面的换元允许四种情形。\(a<9\) 且为正时，本页判据不适用。

热流档 \(d_0\le C(1+s)^{-3}\)，用 \(\lambda\asymp |k|^2\) 在主区间积分即得。还有一组有限多项式。令 \(n\ge2\)，对 \(x=16(1-\cos\theta)\) 取
\[
 P_n(x)=\left(\frac{\sin(n\theta/2)}
                         {n\sin(\theta/2)}\right)^4,\qquad
   0\le P_n(x)\le1\ (0\le x\le32),\qquad d_0(P_n)\le C n^{-6}.
 \tag{JC28}
\]
平方的商是长度 \(n\) 几何和的模平方除 \(n^2\)，故四次方为 \(\cos\theta\) 的次数至多 \(2n-2\) 多项式。在 \(x=2\lambda(k)\) 处 \(\sin^2(\theta/2)=\lambda(k)/16\)，平方的乘子 \(p_n^2\le\min(1,C n^{-8}|k|^{-8})\)。按半径 \(1/n\) 分开积分给所列六次。上述常数 \(C_P\)、指数速度和充分晚阈值允许依赖 \(s\) 或 \(n\)。JC14 控制每个**固定**滤波后的归一梯度，未给沿 \(\sqrt m W\) 的作用极差一致上端。
