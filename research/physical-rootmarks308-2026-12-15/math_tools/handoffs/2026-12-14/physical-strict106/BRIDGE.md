# 原圆两带上的反向概率检验

在 [NEUTRAL](NEUTRAL.md) 的同一份共同提取上工作。本文把余下的中性单重问题化成**一只固定长圆、一个有限截断、一个有余量的不等式**。已有的平均条件互信息足以把它送到粗带上。对新条件本身尚未给全形状上端。

设 \(K\) 是非负对称核，\(\mu(dx\,dy)=K(x,y)^2dx\,dy\)，\(m_\mu\) 为它的单端边缘。保留总质量 \(a=\mu(1)\)，不除成概率。给 \(R\ge1\)，定义
\[
 \mathcal F_R(\mu)
 =\sup_{0\le f\le1}\left\{(m_\mu\otimes m_\mu)(f)-R\mu(f)\right\}
 =\int [\,d(m_\mu\otimes m_\mu)-R\,d\mu\,]_+ .                   \tag{31}
\]
下文 \(\|\,\|_1\) 对测度指全变差质量。若 \(\mu,\mu'\) 的质量为 \(a,a'\)，则
\[
       |\mathcal F_R(\mu)-\mathcal F_R(\mu')|
              \le(a+a'+R)\|\mu-\mu'\|_1 .                         \tag{32}
\]
由边缘收缩及两项乘积差即得。两端各自添同一个本端条件概率核，保留原坐标，(31) 完全不变。事实上两种待比较测度都添了相同的条件核，投回原坐标又得到反向不等式。这一点允许用 [R89 PLANES](../../2026-12-13/physical-real89/PLANES.md) 的共同嵌入。

## 1　第二根的可计算上端

先在有限格令 \(0\preceq K\preceq 1\) 也是迹类。设 \(b=\operatorname{Tr}K\)，\(\lambda_2(K)=1-\delta>0\)。则对任一 \(\tau>0\)
\[
 \boxed{\displaystyle
 \mathcal F_R(\mu)\ \ge\
 2\left(\big[\sqrt{(1-b\tau^2)_+}-\sqrt\delta\big]_+^4
                     -R\delta/\tau^2\right).}                    \tag{33}
\]
若核只给到几乎处处，以下 \(p(x)=K(x,x)\) 用其非负谱分解对角和定义，\(\int p=b\)。

取非负实单位第一向量，第二实本征向量若不变号就已给两个不交的非负单位向量。若变号，取它的正负两部各自归一。因核逐点非负，正部 \(f_+\) 满足
\(\langle f_+,K f_+\rangle\ge\langle f_+,Kf\rangle=\lambda_2\|f_+\|^2\)，负部同理。两种情形都得到不交非负单位 \(v_1,v_2\) 且
\[
 \langle v_i,(1-K)v_i\rangle\le\delta,\qquad
 \|(1-K)v_i\|_2\le\sqrt\delta,\qquad
 0\le\langle v_1,Kv_2\rangle\le\delta .
\]
最后一步用 \(1-K\) 的二次型 Cauchy 和支集不交。

令 \(D_i=\{p>0,\ v_i\ge\tau\sqrt p\}\)，选择 \(v_i\) 在 \(p=0\) 处为零。则
\[
 \begin{split}
 m_\mu(D_i)^{1/2}
    &\ge\|1_{D_i}K v_i\|_2
      \ge\sqrt{(1-b\tau^2)_+}-\sqrt\delta,\\
 \mu(D_1\times D_2)
    &\le\tau^{-2}\langle v_1,Kv_2\rangle\le\delta/\tau^2 .
 \end{split}
\]
第二式在矩形上用 \(K\le\sqrt{p(x)p(y)}\le v_1(x)v_2(y)/\tau^2\)。在 (31) 只试两个有向交叉矩形即得 (33)。

因此若 \(\mathcal F_R\le2-\eta,\ 0<\eta\le1,\ b\le b_0,\ b_0\ge1\)，则
\[
                1-\lambda_2\ \ge\
                     \frac{\eta^2}{4096 R b_0}.                   \tag{34}
\]
取 \(\tau^2=\eta/(32b_0)\)，若右端被违反，(33) 的括号内第一项至少 \(1-4(\eta/32+\eta/64)\)，第二项至多 \(\eta/128\)，给出矛盾。无第二根时按零根值处理。此估计允许只有单向、极不均匀的两端分布，且 \(R\) 可任意大但固定。

## 2　真实原片与原圆粗带

固定空间 \(\mathbf X\) 和圆长 \(s>0\)，时间格数取四的倍数。普通一步 \(T\) 按原普通首值归一。设 \(l=n_t/2\)，
\[
     B_N=\operatorname{Tr} T^{2l},\qquad \Pi=|D|^{-3}\sum_{e\in D^3}U_e,
 \qquad K_N=(I T I\Pi)^l .
\]
\(I\) 是 [NEUTRAL §1](NEUTRAL.md) 的**单张原片**判定，作为乘法算子。按该页 \(K_N\) 逐点非负、正半定、收缩且
\[
 \operatorname{Tr}K_N^j\ \longrightarrow\
             e^{-jsB(\mathbf X)/2}Q^\circ(js/2;\mathbf X)
                 \qquad(j=1,2,\ldots).
\]
由更短时刻的真迹上端，正谱有序根也收敛。只要求这份共同偶格提取。

令
\[
      H_N=T^l/\sqrt{B_N},\qquad
      H_N^I=I H_N I .
\]
\(H_N\) 是普通真实对径片联合概率密度的正平方根。则
\[
                 \|K_N-\sqrt{B_N}H_N^I\Pi\|_{\rm HS}=o(1).        \tag{35}
\]
确实 \(I T^l I-(I T I)^l\) 的核非负且逐点不超过 \(T^l\)。将它的核平方改成与 \(T^l\) 相乘，所得积分是普通对径圆的一端及另一端通过、半弧途中有失败的质量。该事件在 NEUTRAL §2、[SPARSE (17)](../../2026-12-13/physical-confinement86/SPARSE.md) 的好事件上不可能。乘 \(\Pi\) 不增 Hilbert–Schmidt 范数。只在这里使用全圆分支的守恒。

现先取 [PLANES](../../2026-12-13/physical-real89/PLANES.md) 的可对齐固定形状，使用其普通律 \(P\)，原对径片记 \(X,Y\)，第 \(\ell\) 层窄时间带记 \(C_1,C_2\)。两端用半圈平移对齐。定义粗带核
\[
 \begin{split}
 (H^I_{N,\ell}(c,d))^2\,dc\,dd
     &=P(C_1\in dc,C_2\in dd,\ I(X)=I(Y)=1),\\
 K_{N,\ell}&=\sqrt{B_N}\,H^I_{N,\ell}\Pi_\ell,\qquad
 d\mu_{N,\ell}(c,d)=K_{N,\ell}(c,d)^2\,dc\,dd.                    \tag{36}
 \end{split}
\]
取非负平方根。\(\Pi_\ell\) 是在粗带上作**同一空间** \(D^3\) 平坦变换的平均。由 [R89 HOLONOMY §2、§5](../../2026-12-13/physical-real89/HOLONOMY.md)，此作用从原片到粗带相容，且保持相应 Haar。这里是先对核平均再平方，不能先把概率平均再开方。粗带核无须正半定。即使没有第 \(\ell\) 层的拓扑修补证明，(36) 也有意义。

取 \(d\mu_N=K_N^2\,dx\,dy\)，右边是**核值**平方。由 (32)、(35) 及下面的嵌入，对每个固定 \(R\) 得
\[
 \lim_{\ell\to\infty}\limsup_{N\to\infty}
      |\mathcal F_R(\mu_N)-\mathcal F_R(\mu_{N,\ell})|=0 .          \tag{37}
\]

证明细节如下。原端嵌入添 \(P_{C_1|X}\)，另一端同理。粗端嵌入添
\[
                      \frac{I(X)P_{X|C_1}}{P(I(X)=1\mid C_1)} .
\]
分母为零的粗行上原权重为零，可补原来的 \(P_{X|C_1}\)。这两个嵌入都是乘条件密度的平方根，所有核可取对有限 \(D^3\) 等变的版本。故两个投影都交织到同一乘积空间的对角平均。先不作投影，把真实四元联合律乘 \(I(X)I(Y)\)。按 PLANES (P5) 的反向重建，平方根离原端提升的 \(H_N^I\) 至多 \(C\sqrt{v_\ell}\)。按 (P4) 的正向重建，平方根离
\[
        \sqrt{p_{C_1,C_2}\,I(X)p_{X|C_1}\,I(Y)p_{Y|C_2}}
\]
至多 \(C\sqrt{E_\ell}\)。两式用平方根距离的平方不超过相对熵，乘指示只缩小距离。后一表达式的单端条件核正是前述粗端嵌入。其粗底边缘和 (36) 的粗底边缘平方根距离也至多 \(C\sqrt{E_\ell}\)，由积分掉原端的收缩性。故原粗两嵌入的 Hilbert–Schmidt 距离至多 \(C(\sqrt{v_\ell}+\sqrt{E_\ell})\)。右乘共同平均，再由 (35) 及 \(\|k^2-l^2\|_1\le(\|k\|_2+\|l\|_2)\|k-l\|_2\)，得 (37)。这里的粗端条件化是计算嵌入，未对任一稀少条件值单独使用 PLANES 上端。

## 3　固定圆、稠密盒与全实形状

各形状的原端判据为
\[
 r^\circ(\mathbf X)=1
  \quad\Longleftrightarrow\quad
 \exists s>0,\ R<\infty:\quad
           \liminf_N\mathcal F_R(\mu_N)<2 .                       \tag{38}
\]
若 \(r^\circ\ge2\)，(33) 先取极限再令 \(\tau\downarrow0\)，右式不成立。若 \(r^\circ=1\)，充分大但固定的 \(s\) 上，\(K_N\) 在 Hilbert–Schmidt 范数内接近一维投影。先取有限格非负单位第一向量 \(v\)，则
\[
 \|K_N-v\otimes v\|_{\rm HS}^2
       =(1-\lambda_1)^2+\operatorname{Tr}K_N^2-\lambda_1^2 .
\]
首根随 \(N\) 趋一，右端的上极限随 \(s\to\infty\) 趋零。一维投影核平方是单端概率的独立积，(31) 为零。用 (32) 即得右式，甚至此方向上取 \(R=1\) 足够。反向允许大的 \(R\)，有助只问低概率配对是否太多。

精确处理全实形状时，可取任意紧长方块 \(J\Subset(0,\infty)^3\) 和一份在其中稠密的可对齐空间 \(J_0\)。用同一原历史、同一固定原索引和真实裸位移，沿共同偶格提取。若对 \(J_0\) 上的辅助读数有 (37)，则
\[
 \begin{split}
 &r^\circ(\mathbf X)=1\quad(\mathbf X\in J)\\
 &\quad\Longleftrightarrow\quad
 \exists\,s\text{ 可对齐},\ R<\infty,\ \eta>0:\quad
 \sup_{\mathbf X\in J_0}\liminf_{\ell\to\infty}\liminf_N
             \mathcal F_R(\mu_{N,\ell})\le2-\eta .               \tag{39}
 \end{split}
\]
必要性，\(e^{-sB}Q^\circ(s)\) 在 \(J\) 上连续，沿可对齐的递增长度单调趋一，紧性给一致收敛。用 (38) 的一维投影上端及 (37)，取 \(R=1\) 即可。充分性，用 (37) 回到原端，(34) 中 \(b_0\) 可取普通半时迹在该紧块的上端加一。下极限给各点一列格子，第二根有序极限唯一，故整个 \(J_0\) 上的中性第二根有统一上端严格小于一。按 NEUTRAL §4 的所有正时迹连续性，第二根延拓到 \(J\)。具体可对 \(e^{-sE/2}\) 按自身加权，再用正整数热矩和更短时间尾，任何离零有正距离的窗内的有序根均连续，缺根补零。由此得 (39)。无需先对粗带宽或粗层读数在所有形状上一致取限。

可对齐条件用于使用 PLANES。若固定同一指定历史而普通表通过跨盒匹配读取，(39) 只需在该普通表的一套辅助见证上成立。须给该见证及 (26) 所用额外表共同选一次子列。不能只令不同形状分别选不同的中性块。若只用原片版，(37) 及对齐限制都可删去。由 [NEUTRAL (26)](NEUTRAL.md)，在一套共同提取上逐紧块完成 (39) 就等价于全域普通 \(g_0=m\)。在稠密盒上只逐点严格小于二，没有统一余量或共同有界 \(R,s\)，不够排除孤立的偶接触。

## 4　反向条件的含义与限制

设 \(d\mu=L\,d(m_\mu\otimes m_\mu)\)，\(\mathcal F_R\) 把 \(L\ll1/R\) 的区域按**独立单端**计量。这里的 \(L\) 没有再除去总质量，若 \(a>0\)，普通的概率似然比为 \(aL\)。有
\[
 \tfrac12(m_\mu\otimes m_\mu)\{L\le1/(2R)\}
 \le\mathcal F_R(\mu)\le(m_\mu\otimes m_\mu)\{L<1/R\}.            \tag{40}
\]
故只在某一个共同长圆上证明独立抽两端时的下尾小于二即可。若另有反向相对熵或负矩一致上端，可直接控制 (40)。对每个单独的有限格取 \(R\to\infty\) 会丢失信息，务必先固定 \(R\)。

例如取二点空间的正半定转移
\[
      K_\varepsilon=\frac1{1+\varepsilon}
              \begin{pmatrix}1&\varepsilon\\\varepsilon&1\end{pmatrix},
               \qquad0<\varepsilon<1 .
\]
令 \(\varepsilon\downarrow0\)。联合核平方的正向概率互信息至多 \(\log2\)。对每个固定 \(R\ge1\)，\(\mathcal F_R\to2\)。若给每一端再复制一份相同坐标作为辅助带，两向条件互信息甚至精确为零。也可让每个复制坐标独立以趋零的概率翻转，所有联合格值严格为正，两向条件信息仍趋零。由此看出仅有正向信息、真实核在每格严格正、以及现有双向条件重建，不能直接推出 (39)。这个二点例的用途只限于校验上述逻辑。

本页给出的新实物结论包括 (35)–(37) 及统一判据 (39)。缺口只在对 (36) 证明反向小值区上端。它允许显著的剩余相关，也允许有些配对完全不能实现。
