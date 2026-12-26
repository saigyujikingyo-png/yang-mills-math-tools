# 两栏上证可用一份粗报告加一个片内有限标签

本页把 [TAIL (T10)](TAIL.md) 和 [MASK (M6)](MASK.md) 中的试核费用
改成普通互信息和有限标签的条件熵。所有概率都取自同一普通圆。
固定 \(\ell=C\log R+O(1)\)，时间差一，\(t\in\{\ell,\ell+1\}\)。
两栏的掩码方式可选不作中心翻转，或按 [MASK](MASK.md) 在读每栏时
先独立作整条时间轴上的空间中心翻转，隐藏标号。
两种方式取定其一，贯穿本页的全部量。

## 1　输入与结论

在一栏的中心片上取任意有限值的同一函数 \(B\)，
可以是确定的分箱或标签。令 \(Y\) 为
[COARSE3 §2](../physical-poweraudit94/COARSE3.md) 的真实第 \(m\) 层报告。
有中心翻转时，先在施加本栏翻转后的原场生成这一栏。
每次在 \(0,t\) 处只读两栏。
定义
\[
 \begin{split}
 v_Y &=\operatorname{TV}(\mathcal L(Y_0,Y_\ell),
                         \mathcal L(Y_0,Y_{\ell+1})),\\
 A_t&=\left[I(Y_0;Y_t)-I(B_0;B_t)\right]_+
                            +H(B_t\mid B_0).
 \end{split}                                                       \tag{R1}
\]
甚至不必估计 \(B\) 与 \(Y\) 的交叉分布。若 \(A_\ell+A_{\ell+1}\)
至多按某个固定幂随 \(R\) 增长，在同一提取、粗化输入和指定相窗口下，
\[
 \boxed{\qquad
 \liminf_R\liminf_N
     v_Y\left(1+\frac{A_\ell+A_{\ell+1}}{\log R}\right)=0
       \quad\Longrightarrow\quad \Delta_\xi\ge3/(2C)
                       \ \text{对每个指定支撑相}.\qquad}            \tag{R2}
\]
若没有多项式界，将 \(v_Y\) 换成
\(v_Y+2\sum_{j>m}\sqrt{2\eta_j}\) 即可。
取 \(\log|\operatorname{range}(B)|\le R^{O(1)}\) 时，
由 [RECURSION (B10)](../../2026-12-12/physical-axis84/RECURSION.md)
用到的粗带密度上界，\(I(Y_0;Y_t)\le R^{3+o(1)}\)，多项式条件自动满足。
这是对末层独立噪声条件密度的熵上界，与字母表状态数的量级不同。

例如一份近似保存的有限标签可消去大的共同信息。只需上控完整粗报告的
互信息超出标签互信息的部分，并上控标签从一栏到下一栏的预测不确定性。
有限标签不要求空间独立、相间一致或中心自发破缺。
若只知标签的错配率 \(\varepsilon_t=\Pr(B_0\ne B_t)\)，则
\[
 H(B_t\mid B_0)\le h_2(\varepsilon_t)+\varepsilon_t\log|\operatorname{range}(B)|
\]
由先给出错配指示再给出错配时的标签即得。这里 \(h_2\) 用自然对数。

## 2　真片只用于比较

以 \(X\) 表示相应的真片，允许上述隐藏翻转。
记 \(v_X,I_X(t)\) 为两片总变差和互信息。
按 [COARSE (101)–(103)](../physical-speed94/COARSE.md) 逐栏替换，
\[
 v_X\le v_Y+2\sum_{j>m}\sqrt{2\eta_j},\qquad
 I_X(t)\le I(Y_0;Y_t)+2\sum_{j>m}\eta_j .                           \tag{R3}
\]
互信息一项直接用 \(I(F;Z)\le I(G;Z)+I(F;Z\mid G)\)。
每栏细粗联合边缘与翻转独立，故可先在另一端增给两个翻转，
再在本栏翻转后的坐标中使用原 (B9)。总变差一项见 [TAIL §6](TAIL.md)。
这两个误差均小于 \(R\) 的每个负幂。
不要求 \(Y\) 由 \(X\) 单独产生。反之，下面用作试核指标的 \(B\)
必须是本栏真片的函数。这里没有把带有邻时输入的 \(Y\) 当成这样的函数。

## 3　由标签的两张表直接造试核

令 \(\rho\) 为一张真片的密度，\(\pi_i=\Pr(B=i)\)，
删去零质量标签。取正交单位函数
\[
          e_i(x)=\sqrt{\rho(x)/\pi_i}\,{\bf1}_{B(x)=i}.
\]
令 \(P_t\) 为 \(B_0,B_t\) 的概率表，\(P_*=(P_\ell+P_{\ell+1})/2\)，
两边缘都是 \(\pi\)。矩阵
\[
      H_{ij}=\frac{P_*(i,j)}{\sqrt{\pi_i\pi_j}}
\]
的算子范数至多一，这就是条件期望的二范数收缩。
有限格真两片严格正，所以保留的每对标签都有正概率。
取 \(D_\pi=\operatorname{diag}(\pi)\)，对 \(a=t/R\) 置
\[
       L_a=D_\pi^a H,\qquad C_a=D_\pi^{1-a}H ,
\]
并在 \(e_i\) 张成的空间上实现这两个矩阵，在正交补上为零。
由算子理想性质，正好满足 [PAIR (P1)](PAIR.md) 的范数条件。
两个 \(L_a\) 按行成比例。
在 \(B(x)=i,B(y)=j\) 的胞中有
\[
 (L_a\odot C_a)(x,y)=\rho(x)\rho(y)H_{ij}^2/\pi_j.
\]
因此试表的费用 \(D_t=D(\mathcal L(X_0,X_t)\Vert L_a\odot C_a)\) 满足
\[
 \begin{split}
 D_t&= I_X(t)-H(\pi)-2E_{P_t}\log H_{ij},\\
 D_\ell+D_{\ell+1}
 &= I_X(\ell)+I_X(\ell+1)-2H(\pi)+4H_{P_*}(B'\mid B).
 \end{split}                                                       \tag{R4}
\]
在混合表中先给出选用哪张表的一位，得到
\[
 H_{P_*}(B'\mid B)
 \le \log 2+\tfrac12\sum_{t=\ell,\ell+1}H(B_t\mid B_0).
\]
按 \(I(B_0;B_t)=H(\pi)-H(B_t\mid B_0)\)，再用 (R3)，可得
\[
            D_\ell+D_{\ell+1}
 \le A_\ell+A_{\ell+1}+4\log2+4\sum_{j>m}\eta_j .                  \tag{R5}
\]
于是 (R2) 由 (T10) 或 (M6) 直接成立。
整个推导只需试核存在，不需要另外估计 \(\rho\) 或反演原转移核。

**上端的方向。** \(I(Y_0;Y_t)\) 必须用上界，标签互信息可用下界，
条件熵及 \(v_Y\) 仍须用上界。把 \(Y\) 再做任意分箱得到的互信息和
总变差通常都是下界。若已知完整粗报告在每个胞内的联合对数密度振幅，
粗表互信息加联合密度振幅的概率平均给上界，
因为对胞内乘积均匀参考律作 KL 链式分解时会减去两个非负的单端项。
总变差可分别用两套密度距各自胞平均密度的总变差加以修正，
每项至多 \(\frac12\sum_j p_j(e^{h_j}-1)\)，其中 \(p_j,h_j\)
是该套联合密度的胞概率与胞内对数振幅。
没有得到这些上端在真实原提取上的统一小量，也没有假定对任意标签
均可消去全部共同信息。
