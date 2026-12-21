# 按原号列出可能的对手

本页使用 [PC1–2](COUNT.md) 同一历史。有两个相隔半周的连续同号组，宽 \(s=2Nd\)，\(d=4\sigma\)，空段 \(g=1/2-s>0\)。先给不删号的矩阵界，再把它用于 [EC16](../physical-echo174/PROPAGATION.md) 的换号几何。PC3 的四胞组对应 \(N=2\)，也能单独使用第一节。各项只数原场上的两块票，两块各自都须同号。

## 1　完整频率阵的开方

对固定整数 \(N\ge2\)，用 [EC5–9](../physical-echo174/SETUP.md) 的 \(H_j\)。令
\[
 \begin{split}
 B_{jk}&=X_c\Pr\{B_0=j,\ B_{\rm opp}=k\}
       =\|G_{jk}\|_{\rm HS}^2,\qquad
 G_{jk}=H_j^N W_g H_k^N,\qquad j,k=1,\ldots,M,\\
 &\hspace{25mm}G\succeq0,\quad \|G\|\le e^{c/2},\qquad
                  \operatorname{Tr}G=X+O(1).
 \end{split}\tag{PC18}
\]
这里 \(M=X+O(1)\)，未达一致的零号不计入 \(M\)。令 \(T v=(H_j^N v)_j\)，则 \(G=T W_g T^*\)，
\(T^*T=\sum H_j^{2N}\) 是逐点非负核并逐点受 \(W_s\) 支配。作用到实函数先取绝对值给算子范数界，所以 \(\|G\|\le e^{c(s+g)}\)。计算迹时短圆只长 \(1/2\)，没有重用一周归一。从组内首片到末片的弧还剩固定正余量，按 EC3 后的换弧估计，组内不同号在半周圆上也只损失 \(O(1/X)\)。所以
\(\operatorname{Tr}G=\operatorname{Tr}W_{1/2}-O(1)\)。

每个非零胞核取一个非负单位最大特征向量 \(f_j\)，允许重根。逐点非负保证可取。零核任取非负单位向量。仍记 \(P_j=f_j f_j^*\)，定义
\[
 z_j=\|H_j^N(I-P_j)\|_{\rm HS},\qquad
              \sum_j z_j^{2/N}\le C .
 \tag{PC19}
\]
证明如下。每个 \(H_j\) 的平方范数 \(\le C\)。只删固定有界数的异常号，即可令
\(\|H_j^2-H_j\|_{\rm HS}^2\)、\(b_d({\bf1}_{C_0=j})\) 及
\(X_c|\Pr(C_0=j)-p_j|\) 都小于任给的固定小常数，因三项的总和一致有界。EC3 给其余各核平方范数 \(\le 5/4+o(1)+C\sqrt{\text{常数}}\)。取常数足够小，则至多一个特征值接近 1，所有其余特征值 \(x\) 满足 \(|x|\le1/2\)。故
\(z_j^{2/N}\le\sum_{\rm 其余}x^2\le4\|H_j^2-H_j\|_{\rm HS}^2\)。
加回异常号得 PC19。

压成一张逐项非负的对称表
\[
 G^0_{jk}=\langle f_j,G_{jk}f_k\rangle,\quad
 0\preceq G^0\preceq e^{c/2} I,\quad
 \operatorname{Tr}G^0=X+O(1),\qquad
 \boxed{\quad\sum_{j\ne k}G^0_{jk}\le M(e^{c/2}-1)+O(1).\quad}
 \tag{PC20}
\]
迹损失 \(\le\|W_g\|\sum z_j^2=O(1)\)。末式对全一向量用上端再扣对角。这是行列两边选**同一组**正向量的用途。写 \(R_{jk}=B_{jk}-(G^0_{jk})^2\ge0\)。分外行和外列两个正交余项，有
\[
 R_{jk}\le\|(I-P_j)G_{jk}\|_{\rm HS}^2+
                 \|G_{jk}(I-P_k)\|_{\rm HS}^2,\qquad
 \sum_k\|(I-P_j)G_{jk}\|_{\rm HS}^2\le C z_j^2 .
 \tag{PC21}
\]
末式由 PC18 的 \(T\) 界直接相乘。按列同样。用一次 Cauchy 及 PC19，
\[
 \boxed{\qquad
      \sum_{j\ne k}\sqrt{B_{jk}}\le M(e^{c/2}-1)+C\sqrt X .
       \qquad}\tag{PC22}
\]
因而 \(c\to0\) 时，若异号总质量 \(\sum_{j\ne k} B_{jk}\gtrsim1\)，它不可能在 \(X^2\) 个格子上普遍摊平。PC22 是单圈真实频数的限制，包含所有原号。

## 2　原表上的名单和反向界

任取 \(H\ge1\)，把 \(z_j\) 最大的前 \(\min(H,M)\) 个指标列入一个全局名单 \({\cal H}\)。由 PC19、PC21，
\[
       \sum_{j,k\notin{\cal H}} R_{jk}\le C H^{1-N} .
 \tag{PC23}
\]
对 \(j\notin{\cal H}\) 另取自身一行里最大的 \(d_0\) 个异号对手，按 \(B_{jk}\) 排，并排除 \({\cal H}\)。这里 \(d_0\ge1\) 为整数，若不足则全取。对任意源集 \(J\subset{\cal H}^c\)，若
\(\max_{j\in J}\sum_{k\ne j} B_{jk}\le A/X\)，记剩余异号总质量为 \(E_{\rm out}\)，则
\[
 \boxed{\quad E_{\rm out}
 \le C H^{1-N}+\sqrt{A/(Xd_0)}\,\{ M(e^{c/2}-1)+C\} .\quad}
 \tag{PC24}
\]
因排在名单外的每个 \(\sqrt{B_{jk}}\le\sqrt{A/(Xd_0)}\)，在 PC20 上用一次，另付 PC23。无须实际知道 \(z_j\)。只按原表在每行直接选前 \(H+d_0\) 个异号对手，剩余至多同样大。全局名单内的源行若也满足相同行和界，可以直接计 \(AH/X\)。用 PC22 也可完全免去名单和例外，得到
\[
  E_{\rm out}^{\rm 全}
  \le \sqrt{A/(Xd_0)}\,\{ M(e^{c/2}-1)+C\sqrt X\}.
 \tag{PC25}
\]
这里每行取 \(d_0\) 个。保留 \(X_c\) 的归一，式中没有除第二次 \(X\)。

在 [EC16、EC33–34](../physical-echo174/ECHO.md) 的几何中，固定 \(Q\ge3,\ N\ge Q+1\) 及允许的其余参数。若
\(m_A\le C_0 XL^2\ell\)，选好 \(J\) 使补集原号质量小于 \(1/10\)，且 \(A\) 有统一上端。做法是依 EC34、EC17 先删 \(v_j>A'/X\)，再去 PC23 的全局名单。对每个固定的 \(H\) 且充分晚的层，EC28、EC33 使
\[
 \sum_{j\in J,\ k\notin{\cal H},\ k\ne j} B_{jk}\ge a(1+H)^{-Q/(Q-1)}
 \tag{PC26}
\]
其中 \(a>0\) 可独立于 \(H\)，先固定 EC16 几何再选 \(H\)。因 \(N-1> Q/(Q-1)\)，取固定 \(H\) 使 PC23 至多右侧一半。保留主项并用 \(\max_{j\in J,k\ne j} G^0_{jk}\le\sqrt{A/X}\)，得到
\[
    c_1 \sqrt X\ \le\sum_{j\ne k}G^0_{jk}
           \le M(e^{c/2}-1)+C,\qquad
            c\ge c_2/\sqrt X .
 \tag{PC27}
\]
还存在至少 \(c_3 X\) 个源号，每行的异号总质量介于 \(c_3/X,A/X\)。给定任意固定损失 \(\varepsilon>0\)，在其中至少一半的行上只须
\[
                     d_0\le C_{\varepsilon}(1+Xc^2)
 \tag{PC28}
\]
个对手就能收回该行至少 \(1-\varepsilon\) 的异号质量。用 PC25 令总损失 \(\le\varepsilon c_3^2/2\) 即可。名单从物理频率表自身选取，允许不同源选不同名单。特别在 \(c=O(X^{-1/2})\) 的端点，每行固定数目的对手即可。没有推出同一份全局短名单。

可用完全无需选源的反向检验。令
\(L_*=\sum_{j\ne k}\sqrt{B_{jk}}\)，对任意 \(M\) 项同宽几何仍按 PC22。若
\[
  \liminf_X L_*/X>0 ,
 \tag{PC29}
\]
则 \(c\) 有正下端。更精细地，用 \(h=T^*(f_j)_j/\sqrt M\)，PC19–20 给
\(\|h\|^2\le e^{cs}\)，就算这一项已接触正偏移，也可能来自 \(\sum H_j^{2N}\)；下页直接定位触及标签的正偏移根。
