# 任意确定投影的两级全变差估计

采用 [第 70 轮 LOW](../spatial-low70/LOW.md)、[TAIL](../spatial-low70/TAIL.md)、[INTEGRAL](../spatial-low70/INTEGRAL.md) 的同一张固定平坦图、常值背景 \(b\) 和条件积分。周期 \(m\le l_i\le A m\)，四维点数 \(N=\prod_i l_i\)，\(m\to\infty,\ \tau=\beta^{-1/2}\)，\(0<K_-\le m\tau\le K_+<\infty\)。\(A,K_\pm\) 及足够大的截频数 \(B\) 均先固定。下文图内结论沿任意允许背景序列成立。全变差距离采用 \(\sup_C|\nu(C)-\nu'(C)|\)。

## 1　概率和两个输入

在去常值的横向空间 \(E\) 上令 \(\gamma=N(0,I_E)\)，\(P_L\) 为 \(0<\kappa<B/m\) 的投影。对 \(\xi\sim\gamma\) 写 \(x=P_L\xi,\ \eta=(I-P_L)\xi\)，使用
\[
 R=\iota_E D_b^{-1/2},\qquad w(\xi)=v(\xi)-v(x),\qquad
                  \mathscr T(\xi)=\xi+\tau w(\xi).
\]
\(v\) 按 [ORDER](../spatial-third69/ORDER.md) 取最大共轭组的速度。定义 \(\lambda_m\) 为 [INTEGRAL (9)](../spatial-low70/INTEGRAL.md) 中合并低频 \(x\) 和高频 \(\eta'\) 后，归一的真实截面输入 \(\zeta=x+\eta'\) 的概率。亦即以标准 Gaussian 为先验，用
\(1_{|x|\le m^{11/20}}1_\Omega(\eta')\exp F(x+\eta')\)
加权后归一。真实截面边为 \(e^{\tau R\zeta}e^b\)，跨缝仍乘回原图扭转因子。允许将简化末列换成原常值列，两概率的全变差差异为 \(O_{a,K,M}(m^{-1})\)，由 [FP (F5)](../pressure-ghost70/FP.md)。

记 \(\omega_m=R_m/E_\gamma R_m\)，其中 \(R_m\) 是 [INTEGRAL (11)](../spatial-low70/INTEGRAL.md) 中的非负权重。该页的换元像占比、低频尾及一致可积性给出
\[
 \begin{split}
     d_{\rm TV}\big(\lambda_m,\mathscr T_\#(\omega_m\gamma)\big)&=o(1),\\
    E_\gamma\omega_m=1,\qquad
          \lim_{L\to\infty}\limsup_m E_\gamma(\omega_m-L)_+&=0 .
 \end{split}                                                       \tag{P1}
\]
第一行可先在有界 \(|x|\) 上按真实 Jacobian 换元，再用该页
\(\mathcal Z_x/e^{B_\beta}\le C e^{|x|^2/4}\)
放开低频球。若 \(N\tau^4\) 无极限，取收敛子列使用该页结论即可。这是本页唯一需要指数积分控制之处。

令 \(Q\) 是 [LOW](../spatial-low70/LOW.md) 的完整二、四次表，\(\sigma_G^2\) 是 [FLUCTUATIONS (13)](../spatial-third69/FLUCTUATIONS.md) 的极限方差。对
\[
           X_m=\tau^2(Q(\xi)-E_\gamma Q)
                             -\tfrac12 N\tau^4\sigma_G^2
\]
有 \(\gamma\{\omega_m=0\}=o(1)\)，并在余下集合上
\(\log\omega_m-X_m=o_{\mathbb P}(1)\)。确实，先取有界 \(|x|\)，用 [TAIL (7)](../spatial-low70/TAIL.md)、[LOW (3)](../spatial-low70/LOW.md) 恢复完整 \(Q\)，再用 \(E R_m\to1\) 和低频 Gaussian 尾。这里除了极限律还用到了同一输入上的近似。特别对于固定 \(L>0\)，有
\[
      \|(\omega_m\wedge L)-(e^{X_m}\wedge L)\|_{L^1(\gamma)}=o(1).
                                                                    \tag{P2}
\]
从未要求有限格的 \(e^{X_m}\) 可积。

## 2　加权试输入的任意次体积投影

设 \(\Pi=\Pi_m\) 是 \(E\) 上任意确定的实正交投影，秩 \(r\) 允许随格大小变化。令
\[
      \mathcal B_\Pi=\sigma((I-\Pi)\xi),\qquad
             \bar\omega_m=E_\gamma(\omega_m\mid\mathcal B_\Pi).
\]
若 \(r=o(N)\)，则
\[
 \boxed{\qquad
    \|\omega_m-\bar\omega_m\|_{L^1(\gamma)}\longrightarrow0 .
 \qquad}                                                           \tag{P3}
\]
特别地，在 \(\omega_m\gamma\) 下，\(\Pi\xi\) 和 \((I-\Pi)\xi\) 的联合律在全变差下接近两个概率的乘积，前者为 \(\Pi\) 上标准 Gaussian，后者为原加权的余投影边缘。此处可让 \(r\) 包含一整张空间片的线性读数。

证明先看 \(X_m\)。由 [FLUCTUATIONS §3](../spatial-third69/FLUCTUATIONS.md) 的有限跨度逼近，对任一 \(\varepsilon>0\)，存在 \(X_m^\varepsilon\) 使
\(\|X_m-X_m^\varepsilon\|_2\le\varepsilon\)
最终成立。除去确定常数，后者是 \(N^{-1/2}\) 乘各格点的有限邻域内二、四次 Wick 多项式之和。每个邻域大小、系数上端只依 \(\varepsilon\) 与固定几何参数。这里 \(\tau^2\sqrt N\) 一致有界。为按独立实坐标作局部逼近，可在全部边的标准 Gaussian \(\bar\xi\) 上令 \(\xi=P_E\bar\xi\)，把各横向投影预先放进 Fourier 系数。这样 \(X_m^\varepsilon\) 可依赖 \(E^\perp\) 的辅助量。将 \(\Pi\) 在辅助方向延零。

因逼近只含偶次，各梯度分量均值为零。两个不相交的邻域读独立变量。每个梯度分量只涉及有界个相邻中心，二次矩至多 \(C_\varepsilon/N\)，故梯度协方差的绝对行和与算子范数均至多 \(C_\varepsilon/N\)。由投影子空间上的标准 Gaussian 方差界，
\[
 \begin{split}
 &\left\|X_m^\varepsilon-
        E(X_m^\varepsilon\mid(I-\Pi)\bar\xi)\right\|_2^2\\
 &\hspace{2em}\le E|\Pi\nabla X_m^\varepsilon|^2
            \le C_\varepsilon r/N .
 \end{split}
\]
第一步也可将多项式按 \(\Pi\) 上的 Wick 次数展开，微分使每次方差乘上该正次数。对 \(X_m\) 本身，多余的 \(E^\perp\) 方向独立，条件期望正是 \(E(X_m\mid\mathcal B_\Pi)\)。取条件期望的正交余投影不增二范数，故
\[
 \limsup_m \|X_m-E(X_m\mid\mathcal B_\Pi)\|_2\le\varepsilon .
\]
令 \(\varepsilon\downarrow0\)。由 \(t\mapsto e^t\wedge L\) 的 Lipschitz 常数为 \(L\)，(P2) 给 \(\omega_m\wedge L\) 与一个 \(\mathcal B_\Pi\) 可测量间的一范数差趋零。于是它与自身条件期望之差也趋零，上端至多前一差的两倍。最后用 (P1) 去掉 \(L\)，即得 (P3)。

## 3　真实输入的投影

若 \(r\tau^2\to0\)，则
\[
 \boxed{\qquad
       d_{\rm TV}\big(\Pi_\#\lambda_m,\Pi_\#\gamma\big)\to0 .
 \qquad}                                                           \tag{P4}
\]
在当前尺度这就是 \(r=o(m^2)\)。不要求投影按频率分块，也允许确定的投影随图和 \(b\) 改变。先证
\[
  D(\xi)=\tau\Pi w(\xi),\qquad S(\xi)=\xi+D(\xi),\qquad
      d_{\rm TV}(S_\#\gamma,\gamma)\le C\tau\sqrt r                 \tag{P5}
\]
当 \(\tau^2 r\) 充分小时成立。速度 \(w\) 在完整 Gaussian 下是二次 Wick 多项式。\(v(x)\) 恰为 \(E(v(\xi)\mid x)\)，因 \(E v(\eta)=0\)。由 [OUTPUT (3)](../spatial-pressure68/OUTPUT.md)，
\(E ww^*\preceq E vv^*\preceq C I\)。因此
\[
       E|D|^2\le C\tau^2 r,\qquad E\|D'\|_{\rm HS}^2=2E|D|^2 .
\]
取 \(\mathcal C=\{\|D'\|_{\rm HS}<1/2\}\)。该域关于原点对称且凸，因为 \(D'\) 线性。\(p=\gamma(\mathcal C)\ge1-C\tau^2 r\)。在此域内 \(S\) 单射，最小伸缩至少 \(1/2\)，行列式为正。将条件 Gaussian 推前后对标准 Gaussian 取熵，
\[
 \begin{split}
 D_{\rm KL}\big(S_\#\gamma(\cdot\mid\mathcal C)\Vert\gamma\big)
   &= -\log p+E_\gamma\left[
       \xi\cdot D+\tfrac12|D|^2-\log\det(I+D')
                                        \,\middle|\,\mathcal C\right]\\
   &\le -\log p+C\tau^2r/p .
 \end{split}
\]
因为 \(\xi\cdot D,\operatorname{Tr}D'\) 都为奇函数，其条件平均为零，而
\(\left|\log\det(I+D')-\operatorname{Tr}D'\right|\le 2\|D'\|_{\rm HS}^2\)
由高次迹级数直接得到。用熵对全变差的不等式再补回 \(1-p\)，即证 (P5)。该熵不等式可将两律投到任一事件和其补集，二元相对熵作为第一概率的函数二阶导至少为 4，即得 \(D_{\rm KL}\ge2d_{\rm TV}^2\)。

现在 \(r=o(N)\)，故可用 (P3)。在投影上 \(\Pi\mathscr T=\Pi S\)，而 \((I-\Pi)S=I-\Pi\)。对任意可测 \(|f|\le1\)，
\[
 \begin{split}
 &\left| E_\gamma[\omega_m f(\Pi\mathscr T\xi)]-E_\gamma f(\Pi\xi)\right|\\
 &\quad\le \|\omega_m-\bar\omega_m\|_1
          +2E_\gamma(\bar\omega_m-L)_+
          +2L\,d_{\rm TV}(S_\#\gamma,\gamma).
 \end{split}
\]
确实，可选 \(\bar\omega_m\) 为余投影的 Borel 函数，故截断后仍被 \(S\) 保持。且 \(E\bar\omega_m f(\Pi\xi)=E f(\Pi\xi)\)。中项由 Jensen 不超过 \(2E(\omega_m-L)_+\)。先取格极限再放大 \(L\)，合并 (P1) 得 (P4)。

## 4　可用的读数和限制

以给定 \(b\) 的截面比较 \(o(m^2)\) 条确定的边，取 \(\Pi\) 为这些位置上 \(R\) 各实行向量的张成空间投影。秩至多边数乘固定群维数。故 (P4) 适用于这些边的所有联合读数，包括任意可测路径乘积，要求两边都用同一非线性读法、同一 \(b\)、同一扭转缝。比较不需路径短或测量函数具有 Lipschitz 性。对非有界函数另须控制尾，例如 [READ](../spatial-low70/READ.md) 的高矩界。

(P3) 比较的是变换之前的加权试输入。真实空间片的边数为 \(O(m^3)\)，一般不可把 (P3) 当作对真实输入的同阶全变差结论。[PROBE](PROBE.md) 在非交换群给出真实局部读数的相反例子。以上估计均在固定图和背景下作，退回原 Wilson 概率还要控制图内积分占比，见 [原场读法](ORIGINAL.md)。
