# 增长空间盒中的两侧窄核与相对误差

采用 [FRAME](FRAME.md)、[ELECTRIC](ELECTRIC.md)。沿用 \(V=\prod_iL_i,\ M=3V,\ d=\dim G,\ r=(2V+1)d\)，\(L=\max L_i\)，\(\tau=\beta^{-1/2}\)。本页令
\[
    4\le L_i\le\beta^{1/100},\qquad
    R_*=\beta^{-1/4},\qquad
    \theta=\mathcal R R_*^2,\qquad
    a=C_1 V\theta,\quad b=C_2\theta .
\]
\(C_2\) 足够大，再取 \(C_1\) 足够大，都只依群与表示。\(a,b\) 在本页表示误差参数，中心三元组已经通过 (S4) 消去。对充分大 \(\beta\) 有 \(R_*<\rho,\ a<1/2,\ b<1/2\)。\(k_\beta\) 是 (S11) 中精确保留根约束的对称核。对 \(\|y\|_2,\|y'\|_2\le R_*\)，写 \(\delta=y'-y\)。则
\[
 \boxed{\qquad
  (1-a) h_{\tau(1-b)}(\delta)
       \ \le\ \{\, k_\beta(y,y'),\ h_\tau(\delta)\,\}
       \ \le\ (1+a) h_{\tau(1+b)}(\delta).
 \qquad}                                                          \tag{S22}
\]
花括号表示两项分别满足。实际宽度改变量至多 \(C_G L\beta^{-1/2}\)，振幅改变量至多 \(C_G L^4\beta^{-1/2}\)。特别地，\(V\le\beta^{3/100},\,\mathcal R\le 3\beta^{1/100}/2\)，故 \(b\le C_G\beta^{-49/100},\,a\le C_G\beta^{-23/50}\)，\(V\log(2\beta)=o(\sqrt\beta)\)。若按 \(\kappa=(\beta V)^{-1/3}\) 计一步低模尺度，则 \(a/\kappa\le C_G\beta^{-7/60}\)。所有空间边指数都在归一后比较，误差无 \(e^{CV}\) 常数。

设 \(B\) 是任一有界实乘子，支撑于该球。算子视作零延拓的欧氏核，\(H_s\) 表 \(h_s\) 的自由卷积。则
\[
 \boxed{\quad
        \| B(\mathcal K_\beta-H_\tau)B\|
                       \le 2a\,\|B H_\tau B\|.
 \quad}                                                            \tag{S23}
\]
\(B\) 可以包含任意磁半权和额外的实截断。比较的右端虽可随维数指数小，误差的比值仍只是 \(2a\)。在实际物理空间中使用时取共轭不变乘子；该情形右端自由算子的范数在不变子空间和全空间相同，见第 3 节。无需先知道其最大特征值的下端。

## 1　原根规变的截断

对 \(g_o=I\) 在单位附近写 \(g=e^\phi,\ \phi_o=0\)。取充分大的固定 \(C_*>0\)，先考虑
\[
                         \|D_o\phi\|_2\le C_*R_* .
\]
由 (S3)，\(\|\phi\|_\infty\le C_*\sqrt{\mathcal R}\,R_*=o(1)\)，故这确实是在单一指数图中的域。其补集满足 \(\|Dg\|_2>c_G C_*R_*\)。否则由相同的有效电阻界，
\(\|g-I\|_\infty\le c_G C_* \sqrt{\mathcal R} R_*\)，逐点有唯一小对数且对数在这球内对矩阵弦长 Lipschitz，从而 \(\|D_o\phi\|_2\le C_*R_*\)。

在补集上
\[
     \|e^y-g\cdot e^{y'}\|_2
                   \ge\|Dg\|_2-\|y\|_2-\|y'\|_2
                   \ge(c_G C_*-2)R_* .
\]
取 \(C_*\) 使 \((c_G C_*-2)^2/2\ge 12\)。在 (S11) 先把余下顶点概率积分估成一。由于 \(J_o(0)\le C_G^V\) 由 \(\|D_o\|\le\sqrt{12}\) 得到，(S7)、(S13) 给这部分对 \(k_\beta\) 的点态贡献至多
\[
      \exp(C_G V\log(2\beta)-12\sqrt\beta)\le e^{-10\sqrt\beta}.
                                                                  \tag{S24}
\]
同时 \(\|\delta\|_2\le 2R_*\)，故 \(h_{\tau(1+b)}(\delta)\ge e^{-2\sqrt\beta}\) 最终成立。于是尾项甚至可逐点吸收到 (S22) 的上端。在球内按行积分也至多 \(e^{-10\sqrt\beta}\)，因为球的体积最终小于一。这里若不固定根，常值规变的距离无法由 \(Dg\) 控制。

## 2　有限规变内完成平方

写 \(u=(y+y')/2\)，\(A=\mathcal A_{u,o}\)，
\[
          Q_u(\delta,\phi)=\tfrac12\|J_u\delta+A\phi\|_2^2 .
\]
因为 \(\delta\perp\operatorname{im}D_o\)，且
\[
   \|(J_u-I)\delta\|_2+\|(A-D_o)\phi\|_2
        \le C_G\sqrt{\mathcal R} R_*
                        (\|\delta\|_2+\|D_o\phi\|_2),
\]
故 \(Q_u\) 与 \(\|\delta\|_2^2+\|D_o\phi\|_2^2\) 有统一双边比较。由 (S14)，在第 1 节的截断内真代价 \(E\) 满足
\[
                   (1-C\theta)Q_u\le E\le(1+C\theta)Q_u .
                                                                  \tag{S25}
\]
确实 \(\max_e(a'_e)^2\le C\theta\)，
\(\sum_e(b'_e)^2\le C(\|\delta\|_2^2+\|D_o\phi\|_2^2)\)，最后一项用
\(\|u\|_2^2\|\phi\|_\infty^2\le\theta\|D_o\phi\|_2^2\)。
顶点 Haar 密度为 \(j_G^{V-1}\exp(O_G(V\theta))\)，因每个小对数的二次误差至多 \(C\theta\)。其中常数可依先前选定的 \(C_*\)。

对 \(\lambda=1\pm C\theta\)，完整的规变 Gaussian 积分为
\[
 \int_{W_o}e^{-\lambda Q_u(\delta,\phi)/\tau^2}d\phi
    =\frac{(2\pi\tau^2/\lambda)^{s_0/2}}{b_o(u)}
         \exp\!\left[-\frac{\lambda\langle\delta,g_u\delta\rangle}
                            {2\tau^2}\right].
                                                                  \tag{S26}
\]
这里 \(g_u\) 是 (S8) 的真实横向度量，满足
\((1-C\theta)I\preceq g_u\preceq I\)，由其迹亏损上端。下端积分只取第 1 节的截断。平方完成后均值为
\(\phi_* =-(A^*A)^{-1}A^*J_u\delta\)，故
\(\|D_o\phi_*\|_2\le2\|\delta\|_2\le4R_*\)。
以 \(\xi_0\) 表 \(s_0\) 维标准 Gaussian，随机偏差的格差范数至多 \(2\tau|\xi_0|/\sqrt\lambda\)，由 (S7)。若 \(C_*\ge 16\)，截去的积分占比至多
\(2^{s_0/2}e^{-c C_*^2\sqrt\beta}\)，直接用 \(E e^{|\xi_0|^2/4}=2^{s_0/2}\)。因此不需把轨道体积作为附加误差重复支付。

代入 (S11)，提出 \((2\pi\tau^2)^{-r/2}\) 后，指数之前的因子均在
\(\exp(\pm C_G V\theta)\) 之间。具体地，(S13) 的单边因子乘成 \(\exp(O_G(V\tau^2))\)，(S7) 给
\(\sqrt{J_o(y)J_o(y')}/b_o(u)=\exp(O_G(\theta))\)；
其余为 Haar 误差、\(\lambda^{-s_0/2}\) 和上述 Gaussian 尾。由 (S26) 的横向度量比较，可取 \(C_2\) 使
\[
    (1+b)^{-2}I\preceq\lambda g_u\preceq(1-b)^{-2}I .
\]
改写成已归一的 \(h_{\tau(1\pm b)}\) 只需另乘 \((1\pm b)^r\)，仍是 \(\exp(O_G(V\theta))\)。最后 \(V\theta=o(1)\)，选 \(C_1\) 足够大并吸收 (S24)，即得 (S22) 对 \(k_\beta\) 的两端。对 \(h_\tau\) 直接按指数和归一比较即可。该证明的增长条件实际只用到 \(V\mathcal R\beta^{-1/2}=o(1)\) 与 \(V\log(2\beta)=o(\sqrt\beta)\)。

## 3　差核保持相对谱精度

由 (S22) 点态有
\[
   |k_\beta(y,y')-h_\tau(\delta)|\le
          D(\delta)=(1+a)h_{\tau(1+b)}(\delta)
                                 -(1-a)h_{\tau(1-b)}(\delta).
\]
取 \(a\ge C r b\) 的充分大常数后 \(D\ge0\) 在所有 \(\delta\) 成立。另一方面，Fourier 乘子 \(e^{-s^2|p|^2/2}\) 随 \(s\) 递减，故卷积的二次型序为
\[
      (1+a)H_{\tau(1+b)}-(1-a)H_{\tau(1-b)}
                                      \preceq 2a H_\tau .         \tag{S27}
\]
两处使用了不同的序。由点态上端取模，再用 (S27)，
\[
    |\langle f,B(\mathcal K_\beta-H_\tau)B f\rangle|
               \le 2a\,\langle |B f|,H_\tau |B f|\rangle .
\]
对称性给 (S23)。若 \(B\) 保持同时共轭不变，\(B H_\tau B\) 先以点态符号变换化为 \(|B|H_\tau|B|\)。在紧支撑上后者紧且核在 \(\{|B|>0\}\) 上严格正，若非零则最高特征函数可选处处正的代表并由简单性得共轭不变。也可直接对非负最高特征函数作共轭平均。故 (S23) 的右端可在物理态空间取范数。

若确需单个正 Gaussian 作点态上端，对
\(2b\le\epsilon\le \tfrac12,\ V\epsilon\le C_0\) 有
\[
       |k_\beta-h_\tau|
          \le C_{G,C_0}\mathcal R R_*^2
                    (V+\epsilon^{-1})\,h_{\tau(1+\epsilon)} .
                                                                  \tag{S28}
\]
将 \(D\) 分成振幅差与宽度差，后者对 \(s\) 用
\(\left|s\partial_s h_s\right|\le (r+\|\delta\|_2^2/s^2)h_s\)。
在 \(1-b\le s/\tau\le1+b\) 中，用 \(h_{\tau(1+\epsilon)}\) 吸收平方乘子只需 \(C\epsilon^{-1}\)，各归一因子之比至多 \(e^{C r\epsilon}\)。例如 \(\epsilon=1/V\) 给 \(C_G V\mathcal R\beta^{-1/2}\) 的振幅。若要即使固定 \(V\) 宽度比也趋于一，可取 \(\epsilon=\beta^{-1/24}\)，此时 \(V\epsilon\le\beta^{-7/600}\to0\) 且 \(\epsilon\ge2b\) 最终一致成立。[反向检验](OBSTRUCTION.md) 说明不能随意将 (S28) 的宽度和振幅同时缩小到 \(O_L(R_*^2)\)，(S22)–(S23) 则同时保留两侧的这一精度。
