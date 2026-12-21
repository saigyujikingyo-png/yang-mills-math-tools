# 保持原核的反向读数

2026-12-17。RT19–31。沿 [RT1–7](MATCH.md) 的原匹配核和 [RT8–18](FLOW.md) 的记号。\(k=1,2\)，\(N=n-k\ge1\)，偶数 \(n\)。故 \(N=1\) 只指原两份且 \(k=1\)。中心 \(y_0\) 及支撑参数 \(C_0\) 固定后作估计，允许 \(y_0\) 随格变化。被测场上
\[
 D=\beta^{-1/2}d,\qquad \delta=D^*_{\rho^{\otimes k}},\qquad
 H^{(k)}=\delta D=\sum_{\alpha\le k}H_{0,\alpha}.
\]
积分与二范不除体积。\(W\) 是被测份上一形式，可带任意有限实列。所有估计对整张表同时求和。先取光滑且支撑在 RT17 的 \(W\)。

## 1　只在被测场上收费

把每根被测边按起点分给 \(4x+\{0,1,2,3\}^4\) 的粗点 \(x\)，记为 \(x(i)\)。在粗格上取正 Laplace \(\Delta=\nabla^*\nabla\)，其中 \((\nabla f)_{x,\nu}=f_x-f_{x+\hat\nu}\)，\(\Delta^\dagger\) 逆掉非零频。定义
\[
 \begin{split}
 a_x(W)&=\sum_{x(i)=x}g_iW_i,\qquad A=\sum_x a_x,\qquad
 F=\nabla\Delta^\dagger a,\\
 \mathcal N(W)&=\sum_{j=0}^d E_{\rho^k}[\Omega |D^j W|^2],\\
 \mathcal G(W)&=E_{\rho^k}\Omega\sum_{x,\nu}|F_{x,\nu}|^2
   =E_{\rho^k}\Omega\sum_{\theta\ne0}
                {|\widehat a(\theta)|^2\over 4\sum_\nu\sin^2(\theta_\nu/2)} .
 \end{split}                                                       \tag{RT19}
\]
\(D^j\) 用有序右架，\(\theta\in(2\pi/(L/4))\mathbb Z^4\) 取主区间，Fourier 归一为 \(M_0^{-1/2}\)。\(d,C_*\) 取足够大的固定常数。选妥后统一将 RT17 的 \(a_0\) 缩小到 \(a_0\le1/(16C_*)\)，不改变前文的上端。下列估计中的 \(\Omega=\exp(C_*s^2/B)\) 在被测场上计算，**没有零动量的 \(m|\widehat a(0)|^2\) 项**。

对任意 \(n\) 份函数 \(w\)，令
\[
 \bar w(U)=\int w(U,\Phi_{-s(U)} Z)\chi(Z)\,d\rho^N(Z)
           =\int w(U,Z)\phi(U,Z)\,d\rho^N(Z).
\]
两边在给定有限格的 \(L^2\) 上有意义，以下常数只在支撑内使用。\(H\) 为 [RT1](MATCH.md) 的真实对亏损和。核心估计是
\[
 \boxed{\quad
 |\langle\bar w,\delta W\rangle|^2
       \le C\langle w,Hw\rangle
               \left(\mathcal N(W)+\frac{\mathcal G(W)}N\right).
 \quad}                                                           \tag{RT20}
\]
它给出两种读法。

* \(n\ge4\) 取 \(v=f(U)\)，\(f\) 是任意前 \(k\) 份读数，故 \(\bar v=f\)。
* \(n=2\) 取 \(v=Jh=h(U_1)-h(U_2)\)，其中 \(h\) 只读空间边，特别可用原真号 \(e_A\)。因 \(\Phi\) 只动储备时间边，\(\bar v=h-\int h(Z)\chi(Z)d\rho(Z)\)，与 \(h\) 只差常列。此处取 \(f=h\)。也可直接取 \(v=f(U_1)\) 而不要求 \(f\) 只读空间边。

记 \(\mathcal D_m(v)=\langle v,(I-T_n^m)v\rangle\)。RT3、RT18 及 RT20 给
\[
 \boxed{\qquad
 \mathcal D_m(v)
 \ge
 \frac{c\,m |\langle f,\delta W\rangle|^2}
      {m E_{\rho^k}[\Omega |\delta W|^2]+\mathcal N(W)+N^{-1}\mathcal G(W)} .
 \qquad}                                                         \tag{RT21}
\]
分母为零取零。证明只需在 RT3 取极小点 \(w\)，写成 \(\langle\bar v-\bar w,\delta W\rangle+\langle\bar w,\delta W\rangle\)，第一项用储备 Cauchy 和 RT18，第二项用 RT20。对有界 \(v\) 还可任意分解 \(\delta W=q+b\)，把 RT21 中 \(m E\Omega|\delta W|^2\) 换成 \(mE\Omega|q|^2\)，同时把分子中的 \(|\langle f,\delta W\rangle|\) 换成
\[
       [\,|\langle f,\delta W\rangle|-2\|v\|_\infty E|b|\,]_+ .      \tag{RT22}
\]
这是因为 \(w,\bar w,\bar v\) 由 Markov 收缩得到。这里 \(\|\cdot\|_\infty\) 取逐场欧氏列范数的上确界。

## 2　把导数提到守恒方向

先对光滑 \(w\) 求导，RT12 给出
\[
 \langle\bar w,\delta W\rangle
 =\left\langle 1,\ \phi \left[\sum_i W_i D_i-A R\right]w\right\rangle .
 \tag{RT23}
\]
方括号作用在 \(w\)，系数不受导数。原因是被测 \(D_i\) 穿过 \(\Phi_{-s}\) 时产生 \(-g_iR\)。在 \(\phi\) 的相关支撑上 \(Q\ge B/2\)，即 \(R=Q^{-1}\sum L_\lambda\)，所以 RT23 中每个 \(D_i-g_i R\) 都杀死 \(Y+\sum_r\beta S(Z_r)\)。

取 [SH10–11](../physical-shell169/DUAL.md) 的时间边集合
\(I_{r,x}\)，在副本 \(r\) 内取起点为 \(4x+4z,\ z\in\{0,\ldots,b-1\}^4\) 的全部时间边三方向，\(b\) 是下文选定的充分大固定数。令
\[
 u_{r,x}^2=\sum_{j\in I_{r,x}}g_j^2,\qquad
 t_j^{r,x}={\bf1}_{j\in I_{r,x}}g_j/u_{r,x}^2,\qquad
 R_{r,x}=\sum_j t_j^{r,x}D_j,\qquad R_x^0=N^{-1}\sum_r R_{r,x}.
\]
\(R_{r,x}(\beta S_r)=1\) 几乎处处。写 \(R^0=M_0^{-1}\sum_x R_x^0\)。RT23 内的括号恰分成
\[
 \begin{aligned}
 Y_1&=N^{-1}\sum_{i,r}W_i(D_i-g_iR_{r,x(i)}),\\
 Y_2&=N^{-1}\sum_{r,x,\nu}F_{x,\nu}(R_{r,x}-R_{r,x+\hat\nu}),\\
 Y_3&=A(R^0-R).
 \end{aligned}                                                     \tag{RT24}
\]
这是 \(\nabla^*F=a-A/M_0\) 的逐场恒等式。再写
\(\psi_{r,x}=\psi_\lambda,\ \bar\psi_r=M_0^{-1}\sum_x\psi_{r,x},\
 G_r=\nabla\Delta^\dagger\psi_r\)。则
\[
 \begin{split}
 Q(R^0-R)={}&
 \sum_{r,x}(\psi_{r,x}R_{r,x}-L_{r,x})
 -\sum_{r,x,\nu}(G_r)_{x,\nu}(R_{r,x}-R_{r,x+\hat\nu})\\
 &-\frac1N\sum_{r<l}(\bar\psi_r-\bar\psi_l)
                              \sum_x(R_{r,x}-R_{l,x}). 
 \end{split}                                                       \tag{RT25}
\]
首项补齐实际速度，后两项分别消去每份内不均匀和各份均值差。特别 \(N=1\) 没有末项。涉及 \(\phi/Q\) 时可光滑使用 \(\phi/(B\eta(Q/B))\)。

所有指定的 \((G_r)_{x,\nu}\) 在储备律上的任意固定阶矩一致有界。事实上粗卷积行 \(K_{x,\nu}(y)\) 满足
\[
 \sum_y K_{x,\nu}(y)=0,\qquad
 \sum_y|K_{x,\nu}(y)|^2
 \le {1\over M_0}\sum_{\theta\ne0}{1\over4\sum_\nu\sin^2(\theta_\nu/2)}
 \le C.                                                           \tag{RT26}
\]
最后将整数频率按半径 \(j\) 分带，每带 \(O(j^3)\) 个，逆频平方至多 \(CL^2/j^2\)。给 \(O\) 后用 RT9，\(K(\psi_r-1)\) 是条件独立有界中心量的加权和，按 RT13 的指数估计即可。正阶指定导数只击中固定多个 \(\psi_{r,y}\)，故仍有任意预选有限阶矩上端。一阶导数的**全部指标平方和**也有此上端，因为一个边只击中固定个邻近 \(y\)，再用 RT26。对 \(\bar\psi_r\) 同样成立。若 \(c_\lambda\) 只用全局均值代替，RT26 的零和未必消去外部条件的慢分量。

## 3　逐对估计所用的两个事实

令 \(X_{ij}=g_jD_i-g_iD_j\)。在一对副本 \(a=\{\alpha,r\}\) 上，\(G_a\) 表示 [SH5](../physical-shell169/DUAL.md) 的全部单根角向亏投影之和加指定色保和亏投影之和。其它副本作参数。应用同一文的 SH7–14 得以下直接规则。

1. 异副本、相距固定格步的 \(X_{ij}\)，或同副本两根相同或不共面且相距固定格步的 \(X_{ij}\)，可表示成两份基本角向场及指定色跨份基本场的有限复合与系数之和。同份不共面用伴侣的共面二边作 SH9 的辅助。SH8 用混合块的两个单位奇异值，中央色任取。若系数支撑半径和两端距离为 \(O(b)\)，字长及新增局部力的总次数为 \(O(1+b)\)。每一项的末字杀死对应投影的像。将所有导数分部到系数上，按末字分组，可对任意试验 \(w_a\) 用
\[
 |\langle 1,Z_a w_a\rangle|
    \le C\sqrt{\langle w_a,G_a w_a\rangle}\,E_a^{1/2}.             \tag{RT27}
\]
这里 \(Z_a\) 是这些场的系数和，\(E_a\) 可取所有展开项伴随作用于一的二范平方和。按格点求和时每个末投影只遇固定多个邻近项。不要求系数的取值只读局部，要求的是字中的导数及显式力乘子只在局部。
2. 若另证 \(\|Z_a^*1\|^2\le C E'_a\)，则
\[
 |\langle 1,Z_a w\rangle|^2
    \le C\langle w,D_a w\rangle(E_a+E'_a).                       \tag{RT28}
\]
确实对 \(w_a=P_{\diamond,C}(K\otimes K)w\) 用 RT27，SH5 的证明给
\(\langle w_a,G_a w_a\rangle+\|w-w_a\|^2\le C\langle w,D_a w\rangle\)。余差用 \(E'_a\)。下文 \(E'_a\) 用 [OD7](../physical-order166/README.md) 的一次散度估计，若 \(Z_a=\sum_{j\in a}z_jD_j\)，只需
\(\sum_j\|z_j\|^2+\sum_{i,j\in a}\|D_i z_j\|^2\)。
只在这两份上求导。各项的方向支撑有固定重叠，故系数平方和可先逐项合计。\(N=1\) 的原两份情形，直接用 SH5 的 \(G_a\) 变分式和 RT27 即足以推出 RT21–22，下一节也说明 RT20 的处理。

具体代入时
\[
 \begin{split}
 D_i-g_iR_{r,x}&=\sum_j t_j^{r,x}X_{ij},\\
 R_{r,x}-R_{l,y}&=\sum_{i,j}t_i^{r,x}t_j^{l,y}X_{ij},\\
 \psi_{r,x}R_{r,x}-L_{r,x}
   &=\sum_{i,j}t_i^{r,x}(L_{r,x})_j X_{ij}.
 \end{split}                                                       \tag{RT29}
\]
第二行若 \(r=l\)，第三行也一样，所有时间边或重合或不共面。储备边上的 \(t\) 有小分母。SH11 给 \(E u_{r,x}^{-p}\le C_{b,p}\) 于 \(p<b^4\)，第 \(l\) 阶指定缩放导数由 \(C_l(1+u^{-1-l})\) 控制。每项至多两个 \(t\)，展开长度 \(O(1+b)\)。先取 \(b\) 使 \(b^4\) 超过所需总逆幂的固定大倍数，再取 \(\phi\) 等的固定高矩。可以先在逆幂项上用平滑截断离开 \(u=0\)，各阶只增同阶逆幂。由上述矩在二范中去截断。等式 RT29 可先作为几乎处处恒等式代入光滑 \(w\)，再对右侧作这一极限。

## 4　匹配概率、导数和求和

先说明下文处理被测导数的统一办法。任一固定 \(C\)，在 RT17 内 \(D_i\sqrt{\exp(Cs^2/B)}=(Cs/B)g_i\sqrt{\exp(Cs^2/B)}\)。对 \(C\le C_*\) 可直接在 [SH12](../physical-shell169/DUAL.md) 的分部中保留权。附加项为 \(E e^{Cs^2/B}(2Cs/B)g_i^2|u|^2\)，由 \(2C_*a_0\le1/8\) 吸收到左侧。因此可在同一权下迭代消去任何固定次显式局部力。任意所需有限个阶 \(j\) 上得到
\[
 \begin{split}
 \sum_{y} E e^{Cs^2/B}|D^j a_y|^2
       +M_0^{-1}E e^{Cs^2/B}|D^j A|^2&\le C'\mathcal N(W),\\
 \sum_{x,\nu}\sum_{\substack{I:\,|I|=j\\ I\ {\rm 在}\ x\ {\rm 附近}}}
             E e^{Cs^2/B}|D^I F_{x,\nu}|^2&\le C'\mathcal N(W)
                    \qquad(j\ge1).
 \end{split}                                                       \tag{RT30}
\]
\(C_*\) 可取到左端要求的指数常数，\(d\) 比所需导数阶数充分大。首行用局部有限重叠及对 \(y\) 的 Cauchy。次行用 RT26 逐行 Cauchy，一个指定导数只能邻近固定多个 \(x\)。没有导数时必须保留 \(\mathcal G\)。粗略界为 \(\mathcal G\le CL^2\mathcal N\)，由最低非零频及首行得到。下文把最终统一使用的指数常数取到足够大。

**\(N\ge2\)。** 将 \(\phi(Y_1+Y_2+Y_3)\) 按所用对 \(a\) 分作 \(Z_a\)。RT24 的第一行已经指定被测份和 \(r\)。第二行及 RT25 前两项只在 \(r\) 上动，均分给全部 \(l\ne r\) 的储备伴侣，用 RT29 和 SH9。RT25 末行已有指定 \(r,l\)。同一无序对中只有固定个种类，对反向标记至多合两项。用 RT28 和权 \(p=1/(n-1)\) 作 Cauchy，需估的是 \(p^{-1}\sum_a(E_a+E'_a)\)。各类逐项的上端如下，已包含 RT27 和 RT28 两部分，系数大小只列出随份数或格胞数变化的确定因子。

| 来源 | 配对数上端 | 每项因子 | 除去因子平方后每对的上端 |
| --- | ---: | ---: | ---: |
| \(Y_1\) | \(kN\) | \(1/N\) | \(C\mathcal N\) |
| \(Y_2\) | \(N(N-1)\) | \(1/[N(N-1)]\) | \(C\mathcal G\) |
| RT25 前两项 | \(N(N-1)\) | \(1/[B(N-1)]\) | \(CM_0^2\mathcal N\) |
| RT25 末项 | \(N(N-1)/2\) | \(1/(BN)\) | \(CM_0^2\mathcal N\) |

第三行的因子即 \(1/[B(N-1)]\)，因为 \(Q^{-1}=B^{-1}\eta(Q/B)^{-1}\) 在有关支撑上成立。逐项核算如下。

* 第一行用局部有限次被测导数及显式力，储备按 RT14、18、29 和 Hölder。RT28 中全部被测一阶导数击中 \(W\) 时付 \(D W\)，击中 \(\phi\) 时只需 RT18。\(t_i\) 的导数只读固定邻域，作用在 \(g_i\) 上也只读固定邻域。
* 第二行的配对完全在储备份，导数不击中 \(F\)。RT27 用指定阶储备矩，RT28 另需 RT18 的储备一阶总和。每个 \(x,\nu\) 合计只付 \(Ce^{Cs^2/B}|F_{x,\nu}|^2\)。
* 后两行同样不微分 \(A\)。RT26 后的 \(G_r\) 矩及总导数平方和、RT9 后的 \(L_{r,x}\) 矩已够。分母的倒数乘 \(B\) 是 \(\eta(Q/B)^{-1}\)，其一阶指定导数的储备矩是 \(O(1/B)\)，可求全部平方和。每格胞付 \(Ce^{Cs^2/B}|A|^2\)，合计后用 RT30 首行，得 \(CM_0^2\mathcal N\)。

将每行的配对数乘因子平方再乘 \(p^{-1}=N+k-1\)。利用 \(B=NM_0,\ k\le2\)，依次得到
\[
        C\mathcal N,\qquad C\mathcal G/N,\qquad
        C\mathcal N/N,\qquad C\mathcal N/N.                      \tag{RT31}
\]
这就证明 RT20 在 \(N\ge2\) 时成立。固定中央色的证明对每个色都成立，若用每对独立随机色，先对这一对的右侧亏损平均即可。

**原两份 \(N=1\)。** 此时 RT27 直接用同一对。第一行相同。第二行当 SH9 的辅助导数击中 \(F\) 时用 RT30 次行，未击中时用 \(\mathcal G\)。若还带显式局部力，按 RT30 前的加权 SH12 消去，导数仍在 \(x\) 附近。RT25 末项为零，前两项同样允许辅助导数击中 \(A\)，用 RT30 首行。由此得到
\[
 |\langle\bar w,\delta W\rangle|^2\le C\langle w,G_a w\rangle
                                   (\mathcal N+\mathcal G).
\]
要换成 \(D_a=I-T_a\)，在 RT28 的余差中对 **RT23 整体** 作分部。RT12 给
\[
 (\phi[\sum W_i D_i-AR])^*1
 =\phi\delta W-A\partial_s\phi+A\operatorname{div}_\rho(\phi R)
 =\phi\delta W .
\]
故余差至多 \(C\langle w,D_a w\rangle E\Omega|\delta W|^2\) 的平方根。最后用 OD7 于 \(e^{Cs^2/(2B)}W\)，按 RT30 前的办法处理附加导数，得 \(E e^{Cs^2/B}|\delta W|^2\le C'\mathcal N\)，其中余差取 RT18 实际所需的较小 \(C\)。这也避免对粗格 \(F\) 求所有远处导数。至此 RT20 对 \(N=1\) 成立。平滑稠密及各右端有界将结论延至任意 \(L^2\) 的 \(w\)。

这里的 \(m\) 只在 RT21 的源和实际读数上出现。没有从局部括号张成推断任一能量壳上的谱隙。
