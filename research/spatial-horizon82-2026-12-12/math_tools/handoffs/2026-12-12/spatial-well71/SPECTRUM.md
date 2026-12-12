# 各中心特征标的低能极限与热迹

令 \(\mathcal K=L^2(\mathfrak g^3)^{\operatorname{Ad}G}\)。在这个空间上用 Friedrichs 型定义
\[
 H=-\tfrac12\Delta+\tfrac12\sum_{i<j}|[x_i,x_j]|^2,\qquad
                0<E_0<E_1\le E_2\le\cdots .
 \tag{18}
\]
\(E_j\) 重数重复，从零编号。约束是群的同时共轭不变性，未对空间旋转另取商。紧预解、严格正首值、首态简单性和多项式计数的证明见 [离散谐振子](../small-valley71/OSCILLATOR.md)、[型紧性](../small-valley71/LIMIT.md)及[谱](../small-valley71/SPECTRUM.md)。简单性也可由连续热核的严格正性直接得到。

## 1　低能级

在 [FAST (1)](FAST.md) 的尺寸与归一下，令 \(\lambda_{j,\chi}\) 为真实 \(T_\beta\) 在 \(\mathcal H_\chi\) 上从大到小的本征值。保持任意给定 \(j\) 和 \(\chi\)，有
\[
 \boxed{\qquad
   -\frac1\kappa\log\frac{\lambda_{j,\chi}}{\Lambda}\longrightarrow E_j .
        \qquad}                                                     \tag{19}
\]
更确切地说，若取任意这样的空间尺寸序列，极限相同。

证明中只把 \(\kappa\) 当小参数。尽管 [OSCILLATOR](../small-valley71/OSCILLATOR.md) 起初用立方盒说明记号，(2)–(7) 的各式对任意 \(\kappa\) 和窗口成立。用 (3) 的球窗可取固定且充分小的 \(r\)，因为 \(\kappa|x|\le R_*/\sqrt V\)。令 \(\mu_j\) 为 \((I-A_\kappa)/\kappa\) 在 \(\mathcal K\) 窗口上的第 \(j\) 小值，低频结果给 \(\mu_j\to E_j\)。记 \(s_{j,\chi}=(1-\lambda_{j,\chi}/\Lambda)/\kappa\)。由 [LOCALIZE (15)](LOCALIZE.md) 和极小极大原理，
\[
  s_{j,\chi}\ge
       \min\{\mu_j,\eta_\beta/\kappa\}-\delta_\beta/\kappa .
 \tag{20}
\]
事实上可在原空间加至多 \(j\) 个条件，使 \({\cal J}f\) 与最低 \(j\) 个慢向量正交。(15) 对 \(\|{\cal J}f\|^2\) 和其互补权分别用两个下端即得。另一方向在 \(\mathcal K\) 用紧支光滑函数以型范数逼近最低 \(j+1\) 个向量。可在逼近后作 \(G\) 平均。先固定逼近，再由 (17) 得 \(\limsup s_{j,\chi}\le E_j\)。利用 (16) 完成证明，取对数不改变一阶系数。

记真实全空间首值为 \(\lambda_{0,1}\)。以中心中性空间为例，从 (19) 得
\[
   \Delta_{\rm neutral}^{\rm lat}
        =-\log(\lambda_{1,1}/\lambda_{0,1})
        =\kappa(E_1-E_0+o(1)).                                      \tag{21}
\]
若 \(Z(G)\) 平凡，这就是该格的全物理间隙。若中心非平凡，其他特征标的首值与真空差仅 \(o(\kappa)\)，它们不在 (21) 的第一激发计数内。每个特征标里按各自首值归一也有同一极限。

## 2　谱向量和可变空间

将 \({\cal J}\) 的输出延零到 \(\mathcal K\)。任意一列单位向量若
\(\langle f,(I-T_\beta/\Lambda)f\rangle\le C\kappa\)，则
\[
 1-\|{\cal J}f\|^2=o(1),\qquad
       \langle{\cal J}f,(I-A_\kappa){\cal J}f\rangle\le (C+o(1))\kappa .
 \tag{22}
\]
因此在 \(\mathcal K\) 预紧，极限型值至多 \(C\)。同一有限数目的正交低能向量经 \({\cal J}\) 映出仍渐近正交，因 \(I-{\cal J}^*{\cal J}\succeq0\)。逐个谱簇编号，对单位本征向量用 (22) 和下半连续性，极限必在对应连续谱簇，先从首态开始，再用与此前整个谱簇的正交性。每个完整谱簇的维数由 (19) 匹配，因而若 \(P_\chi\) 是其原格谱投影、\(P_*\) 是连续投影，则
\[
             \|{\cal J} P_\chi {\cal J}^*-P_*\|_1\to0 .
 \tag{23}
\]
这里 \(\|\cdot\|_1\) 是迹范数。在连续重谱内没有作一维向量选择的假设。

## 3　热迹与真实参考能

对 \(s_{j,\chi}\le\beta^{1/24}\) 的任一截止 \(b\in[0,\beta^{1/24}]\)，(16)、(20) 给
\[
            \#\{j:s_{j,\chi}\le b\}\le C(1+b)^{9d/2}.
 \tag{24}
\]
这里当低频算子在阈以下只有有限个本征值时，(20) 等价于对整个下谱空间作相同正交条件。慢计数见 [SPECTRUM (20)](../small-valley71/SPECTRUM.md)。更高部分用原电核的对角迹
\[
  \operatorname{Tr}(T_\beta/\Lambda)
    \le z_\beta^{-3V}/\Lambda \le \exp(C V\log\beta).
\]
确实未投影对角核为 \(z_\beta^{-3V}\exp(-\beta S)\)，正算子经 Gauss 投影及限制到一个中心特征标都只会减迹。在 \(n\kappa\ge t_0>0\) 处，以 \(\Lambda\) 或以该扇区首值归一的第 \(n\) 次幂，高部迹至多
\(\exp(C V\log\beta-c t_0\beta^{1/24})\to0\)，因为 \(V\le\beta^{3/100}\)。

对 \(n>0\) 可取实数，按谱取幂。故在 \(n\kappa\to t\in(0,\infty)\) 有
\[
 \begin{split}
   {\rm Tr}_{\chi}(T_\beta/\Lambda)^n&\longrightarrow
                                      {\rm Tr}_{\mathcal K}e^{-tH},\\
   {\rm Tr}_{\rm Gauss}(T_\beta/\lambda_{0,1})^n&\longrightarrow
                              |\mathcal Z|\,{\rm Tr}_{\mathcal K}e^{-t(H-E_0)} .
 \end{split} \tag{25}
\]
(23) 也给第一行经 \({\cal J}\) 双侧压缩的迹范数收敛。证明先按 (24) 对低部用 \(e^{-t_0 s/2}\) 作统一可和控制，再用每个有限簇的结论。第一行以及按**各自**扇区首值归一的第二种比较，对 \(t\ge t_0\)、\(n=t/\kappa\) 还一致，因为正的极限速率有共同下端且归一后的零速率项恒为一。按全空间首值归一时跨特征标的 (25) 只在 \(t\) 的紧区间内作此一致断言。先在每个固定盒送 \(n\) 到无穷会只留唯一首态。

保留未作电归一的原格时间转移 \(T^{\rm raw}\)。由 (19)
\[
 \log\|T^{\rm raw}\|=3V\log z_\beta
           -d\sum_{p\ne0}\omega(\ell_p)-\kappa E_0+o(\kappa).
 \tag{26}
\]
没有使用同一时间圆上的经验首态质量来修正真空能。若 \(S_2(n)=2\log\operatorname{Tr}(T^{\rm raw})^n-\log\operatorname{Tr}(T^{\rm raw})^{2n}\)，在 (25) 的同一序列上其极限为
\[
 \log|\mathcal Z|+
      2\log\operatorname{Tr}_{\mathcal K}e^{-tH}
       -\log\operatorname{Tr}_{\mathcal K}e^{-2tH}.                 \tag{27}
\]
先投中性则删去 \(\log|\mathcal Z|\)。用 (24) 的指数支配还可在任意紧正时距区间逐固定阶求导。具体地，乘上 \((-\kappa^{-1}\log(\lambda/\Lambda))^j\) 后，以 \(t_0/2\) 的迹控制即可。
