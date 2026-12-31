# 第 229 轮　同时给整批子表定价，反推真信息的低尾

2026-12-27，诺特 NFG。[隔离复算](check.py) · [有限引理](Audit.lean) · [MOS1–10、20–26](../physical-mosaic227/README.md) · [NIL6a、28–34](../physical-interlock228/README.md) · [RL1–7](../physical-relay228/README.md)

给实得两行，独立补 \(n\) 个完整原圆。在看完所有路径以后保留任意子集，要求每个候选段上有一套**全体保留行共用**的正列权，每个真搭档的加权分数都大于该行所有其余保留项之和。允许各段用不同的列权。如下三点是本稿在真配对上的结果。

* **逆向。** 真信息低于 \(\log n-t\) 的根，任何合格子集能留下的个数，先取最大再除 \(n\) 再取期望，至多 \(e\,e^{-t/2}\)。只要包括整段即可。打分可任意依两张未配对端表，甚至可用错模型。这是对一个批次的所有子表同时计费。还有不截断的对数式 NFG8。预读少量真配对提示仍可作逆向，NFG43 允许总费用为 \(o(n\log n)\)，NFG45 给出只考整段时的精确费用曲线。
* **正向。** 只读正半臂的开积分，真信息高于 \(2\log n+O(1)\) 的根能留下，允许事后同时检验整棵分割树以及有界交叉数的段族。若给整段多乘一项由两张普通回程**对角**及一份镜臂积分算出的因子，门槛降到 \(\log n+O(1)\)，此版对任意套嵌链不付长度。误差见 NFG23，常数由希望漏掉的比例决定。若直接读实得的两臂，它们同换的局部表在整棵树上也只付 \(\log n+O(1)\)，无需回程积分，逆向读完整墙信息，见 NFG36。未知的端点边缘和信息密度都不用参与定价。
* **物理检验。** 任何合格子表在相对扰动下仍有满秩。可以看完所有路径，再找任一段、任一近似矩阵来压秩。NFG25–26 把问题交给这张实得的小表。NFG38–39 允许把各段上有交叠的小表合并计数。没有推出所需的低秩上端。另有 NFG29–31 用所有子永久式同时读出真信息的截断积分。NFG33 的严格正例表明，单根逆向的临界半次矩即使对真后验也不一致有界。

## 1　固定原件和借用的步骤

OpenAI 署名的 [Synthetic arithmetic cohomology I. Construction and Riemann–Roch](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L47-L111)，本节链接均指提交 `0364b3e06d1c3b91010358658966a9ae79491f15` 的 TeX。所读文件 SHA-256 为 `4451ae992822dce548aab3df5862002a4883bafec0f4478838a4e368aac8f36f`。区分它引述的前作、本篇给出的增量及下文重证的概率式。

1. [L23147–23260](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L23147-L23260) 追溯张量限制、渐近谱和高斯宽度。[L23261–23323](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L23261-L23323) 的共同标签把直和的值化成按宽度缩放的对数和，用到前作 H 的分型论证。[L23325–23446](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L23325-L23446) 给出扩张的充要秩检验。两端变换要对每个旁观指标共同成立。固定一个输入子对象，取所有像的和，模掉强制目标比例的关系像，所得长度正好是共同因子能达到的最大像长。本稿保留“同一张表上约束全部选择”这一要求。NFG8 通过真配对的子集重新求和，NFG18 用一次列缩放服务全部行。这里没有建立算术范畴的表示。
2. [L23610–23677、L23826–23872](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L23610-L23872) 给出的增量包括把同排矩界及远距二阶式推进到可比行数、对齐配对间有界矩阵的**精确**指数矩，证明两种赋值一致。先比较两种收缩长度，再在无穷分离处取极限，反向还需转置和张量幂，[L24228–24255](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L24228-L24255)、[L24342–24557](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L24342-L24557)。[L24576–24680](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L24576-L24680)、[L25772–25815](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L25772-L25815) 再把共同泛函送到指定寄存器和截面图。所用非阿基米德内部赋值、对齐伙伴等在 Wilson 实核上没有给定。本稿只移用先控制全体正部再读斜率的次序。NFG30 是有误差的比较。
3. [L30445–30584](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L30445-L30584) 在探针上按消掉截面的最小损失取最坏值，约化阿贝尔层的短正合列上此熵可加。[L30588–30674](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L30588-L30674) 的关键是两条件合收时第二条件须在第一条件的零纤维上算。NFG7 中先给未换的全部真对应，再在剩下的均匀排列上付一次阶乘。这是概率论证。原文的熵没有等同于互信息。特别地，[L30986–31052](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L30986-L31052) 的谱扩张要求交换的 Laurent 实现和方程证书。不同私墙核的有序积没有这些输入。

4. [L33607–33699](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L33607-L33699) 的多轴不等式使用真正的 Shannon 熵。独立输入必须可从公开输出全部恢复，每项输出要被指定的各区用本区输入及较早输出预知，交的长度给每笔条件熵加权。单轴律要求在每个实现成立，多轴只要求存在一个共同实现。[L34389–34560](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L34389-L34560) 经对偶把子对象的交改写成并。另须所有投影线性系统的长度对轴交换不变，以及标签对不交轴上每个系统的长度独立，才能换到具有完整张量积的实现，未指定的长度可以改变。对 Wilson，尚未验证一般切口满足这些前提。§9 只保留逐次揭示时扣除已知部分的步骤，直接从条件概率重证。[L36992–37025](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L36992-L37025) 的商熵保留比例则要求特定比特子群和饱和化，不能套到一个实测标记上。

## 2　给两行后的同一原圆

各向同性四维基本表示 \(SU(2)\) Wilson，正键概率 Haar、反键取逆，每张正面权 \(e^{-\beta(1-\Re U_p)}\)，实部为实半迹。真时键、点规、普通全 Gauss 迹、动量通量与重数均保留。同一裸史、原指定支撑相、共同四体积扣除。以 \(u_j=2^ju_0\) 量长，每单位 \(k\) 格，\(\beta\to\infty,\ \beta=O(\log k)\)。普通圆 \((t,x,y,z)=(4,4,8,32)k\)，\(l=2k\)。沿 \(x\) 的普通一步传递除本格首值，记 \(S\)，置 \(S_j=S^j,\ Z_j=\operatorname{Tr}S_j\)。

沿 [EXT2–4](../physical-transit222/README.md) 给 \(x\in[0,l]\)、\(t=0,l\) 两条行上的全部 \(x\) 键及 \(y,z\) 键，包含四角横键，记 \(C=c\)。两端完整墙为 \(X=(a,a'),\,Y=(b,b')\)，角上已知部分省略。未加撇的是 \(0\le t\le l\) 的私键，含全部时键和严格内横键。加撇的一臂反射回来，逆向键取逆。正半臂开积分记 \(M_c(a,b)\)，磁端面半权，双边界四分之一权。给两端后各段用原桥，分段核按顺序乘。实半迹在反射下给镜臂同一个 \(M_c\)。完整真端律及两种回程积分满足
\[
\begin{aligned}
 dP_c^{\rm dbl}&\propto M_c(a,b)M_c(a',b') S_l(Y,X)\,da\,da'\,db\,db',\\
 F_c(a,b)&=\int M_c(a',b') S_l(Y,X)\,da'\,db',\\
 R_c(a,b)&=\int M_c(a',b')d(X)d(Y)\,da'\,db',\qquad d(X)=\sqrt{S_l(X,X)} .
\end{aligned}                                                    \tag{NFG1}
\]
真半臂端律 \(P=P_c\) 的密度正比于 \(M_cF_c\)。记其两边缘为 \(\mu,\nu\)，
\[
 L=\frac{dP}{d\mu\,d\nu},\quad I=\log L,\quad
 z=\frac{S_l(Y,X)}{d(X)d(Y)},\quad h=E_{P_c^{\rm dbl}}z^{-1},\quad D_c=E_{P_c^{\rm dbl}}z^{-2}.
                                                                    \tag{NFG2}
\]
以 \(dP_c^{\rm dbl}/(hz)\) 的正臂投影为 \(Q\)，密度正比于 \(M_c R_c\)。真根始终取自 \(P\)。由正半定和 [DPP3](../physical-passage223/README.md)，
\[
 0<z\le1,\quad dP/dQ\le h,\quad 1\le h^2\le D_c,\quad
 E_C h\le \Gamma=Z_l/Z_{2l},\qquad E_C D_c=\mathfrak D= Z_l^2/Z_{2l}.
                                                                  \tag{NFG3}
\]
最后两式把两头还原为 \(S_l(Y,X)^2/Z_{2l}\) 后分别用算子范数一及对角积分。记 \(b_*(y)=dQ_Y/d\nu(y)\)，只校正右边缘，
\[
 b_*(y)=E_{P_c^{\rm dbl}}[z^{-1}\mid b=y]/h,\quad
 E_\nu b_*^2\le D_c/h^2,\quad
 \widetilde L(x,y)= L(x,y)/b_*(y),\qquad
 \int \widetilde L(x,y)\,dQ_Y(y)=1.                             \tag{NFG4}
\]
\(x,y\) 在此式为两端试值。后面只沿一个方向去掉开链末端，故左边缘不再收费。

给同一 \(c\) 后独立补 \(n\ge2\) 个原圆，每份回程各自保留。预定候选段族 \(\mathcal J\) 含整段 \(J_0\)。实得两侧切口为 \(a_{J,i},b_{J,i}\)。用三种表之一，
\[
 \begin{array}{c|c|c|c|c}
   &K_J(i,j)& q & (h_*, b_*) & B\\ \hline
 \text{正臂}&M_J(a_{J,i},b_{J,j})&1/2&(h,b_*)&1+\omega\\
 \text{对角}&M_J(a_{J,i},b_{J,j}) R_c(a_i,b_j)&1&(h,b_*)&\kappa\\
 \text{真回程}&M_J(a_{J,i},b_{J,j}) F_c(a_i,b_j)&1&(1,1)&\kappa
 \end{array}                                                     \tag{NFG5}
\]
最后一行把 \(Q\) 直接取为 \(P\)。\(\omega\) 是两两严格交叉的最大段数，\(i<i'<j<j'\) 或反向才算交叉。\(\kappa\) 是覆盖菜单所用的包含链数，逆序套嵌仍算一链。可取统一上端。首行只读本段，后两行另用整段正臂两头，未读另一臂的样本。各表可随意乘公共行列正因子。后两行的积分不能省去后仍按 \(q=1\) 收费。

## 3　所有子表同时满足的一条逆向界

此节固定 \(c\)。把右列等概率打乱，真排列记 \(\Sigma\)，不同槽即使值相同也分开。只在评价时还原真序。允许整段正表 \(K\) 看两列未配对的读数以及独立种子。任意非空的行集 \(A\) 用右槽集 \(\Sigma(A)\) 做正方子表，计算时不告诉它真实对应。记
\[
 Z_K(A)=\frac{\operatorname{per}K_{A,A}}{\prod_{i\in A}K_{ii}},\qquad
 U_K(A)=\log Z_K(A),\qquad Z_K(\varnothing)=1.                  \tag{NFG6}
\]
这是还原顺序后的写法。\(Z_K\) 随集合包含单调，因为小表中每个排列都能在新增位置不动。\(1/Z_K\) 是该子表按积权重抽时全保住的概率。

更一般，给每个 \(A\) 及已知的 \(\Sigma(A)\) 设计任意打乱后的配对概率，记其给真实对应的概率为 \(p_A\)。允许再给 \(A\) 外的正确对应。若 \(m=|A|\)，则
\[
       E\!\left[p_A\prod_{i\in A}L_i^{-1}\mid c\right]\le 1/m!,
                    \qquad L_i=L(a_i,b_i).                       \tag{NFG7}
\]
在 \(A\) 内用边缘积换掉真对，给外部资料、两列和剩余槽后，隐藏的对应均匀。所有猜测概率和至多一。严格正保证换底合法。不能把能看见 \(\Sigma|_A\) 的打分表再放进这个证明。

记 \(D_i(v)=(v-I_i)_+\)。任意实数 \(v\) 有
\[
 \boxed{\quad
 E\exp\max_{A\subseteq[n]}
       \left\{\sum_{i\in A}D_i(v)-U_K(A)\right\}
 \le\sum_{m=0}^n {n\choose m}\frac{e^{mv}}{m!}
 \le \exp(2\sqrt{n e^v}).\quad}                                \tag{NFG8}
\]
每个 \(A\) 先删掉 \(I_i\ge v\) 的行，正部和不变且 \(U_K\) 不增。对剩下的真实集合，把指数最大值上控为对**所有**集合的和，用 NFG7 的 \(p_A=1/Z_K(A)\)。最后利用 \({n\choose m}\le n^m/m!\)，非负平方和不超过和的平方。即使 \(A\) 最后由整批场中未给出的标记、所有中间墙和真实编号共同选出，也无需再给菜单付费。

若 \(\mathcal A\) 是所有使整段恒等排列**严格最优**的子集族，任一子集也满足该性质。换用 NFG7 的单点猜测（平局任选），同一证明给出
\[
 E\exp\max_{A\in\mathcal A}\sum_{i\in A}D_i(v)\le \exp(2\sqrt{ne^v}),
 \qquad
 E\max_{A\in\mathcal A}\frac{\#\{i\in A:I_i\le\log n-t\}}n
      \le e\,e^{-t/2}\quad(t\ge0).                              \tag{NFG9}
\]
在第一式中取 \(v=\log n-t+2\)，取对数 Jensen 后每个所数低行至少贡献二。此式比较的是在看到真序后能**找到**什么子表，未声称能在打乱前提下解码出该集合。反例见 §7。[DS12c](../physical-assign210/README.md) 已用阶乘检验得到单个有密度上端的标签的平方根阶。这里对全部子表同时计算每个根实际的低尾差额，另得到 NFG8、10 和常数 \(e\)。

### 3.1　另一种检验，任意逐行打分

允许用打乱后的整张表报出各行的列概率 \(p_{ij}\)，只要求每行和至多一。令 \(W_i=n p_{i,\Sigma(i)}/L_i\)。NFG7 也适用于 \(\prod_{i\in A}p_{i,\Sigma(i)}\)，因为这些乘积在单射上的和至多一。对 \(z_0\ge0\)，
\[
 E\prod_i(1+z_0 W_i)\le e^{2n\sqrt{z_0}},\qquad
 \Pr\{W_R>e^t\}\le\frac{2}{\log2}e^{-t/2}.                    \tag{NFG10}
\]
其中 \(R\) 独立均匀取行。展开所有子集，再取对数 Jensen，令 \(z_0=e^{-t}\) 即得。对一行已经揭示其余所有真对应再打分，不能复用此式。若 \(p\) 是实际后验边缘，\(c_i=\min(1,L_i/n)\)，则
\[
 \begin{split}
 E[c_i/p_{i,\Sigma(i)}]&=E\sum_j\min(1,L(a_i,b_j)/n)\le 2-1/n,\\
 \Pr\{\log(n p_{R,\Sigma(R)})-\min(I_R,\log n)>t\}
     &\le (2/\log2)e^{-t/2},\\
 \Pr\{\min(I_R,\log n)-\log(n p_{R,\Sigma(R)})>t\}
     &\le 2e^{-t}\qquad(t\ge0).
 \end{split}                                                     \tag{NFG11}
\]
第一式给两列后逐项约去真后验，再把真实搭档一项截在一，其余项用独立真边缘。第二式在 \(L_i\ge n\) 时无事可报。此处是完整永久式后验，不用 [EXC30](../physical-slab220/README.md) 的双随机缩放。

## 4　把正向费用限在每一个真正移动的圈内

令 \(C'\) 表有向简单循环，长度 \(r\ge2\)，转动视为同一圈，反向另计（两点时相同）。用 NFG5 的选定表，在还原真序后写
\[
 r_{J,C'}=\prod_{i\in C'} \frac{K_J(i,C'i)}{K_J(i,i)},\qquad
 \widetilde I_i=q\log \widetilde L(a_i,b_i),\quad
 f_i(v)=\min(1,e^{\widetilde I_i-v}).
                                                                  \tag{NFG12}
\]
这里 \(C'i\) 表后继。整段的基本估计为
\[
 \boxed{\quad E\left[r_{J_0,C'}\prod_{i\in C'} f_i(v)\mid c\right]
       \le h_*^{qr} e^{-v(r-1)}
       \le (h_*^{2q}e^{-v})^{r-1}.\quad}                        \tag{NFG13}
\]

**两种含回程的表。** 只在圈上以 \(P\le h_* Q\) 换律。整段 \(K\) 正比于 \(Q\) 的密度，乘上圈比以后，按圈顺序重配右端，得到 \(r\) 个独立 \(Q\) 对。原来的 \(r\) 个 \(f_i\) 成为这些对之间的一条闭链。任意一处用 \(f_i\le1\)，其余 \(r-1\) 处用 \(f_i\le e^{-v}\widetilde L_i\)。每次选取只通过右端参加剩余因子的 \(Q\) 对，按 NFG4 消掉一个边因子，直至链空。没有把 \(Q\) 的两个边缘当成 \(\mu,\nu\)。

**只读正臂。** 在每根 \(c\) 之外，另给 \(t=0,l\) 两行的完整回程，正反两个时间半区由此独立且同律。记这些加给的资料为 \(\mathcal B\)，\(r^+,r^-\) 为两个半区按同一圈的整段 \(M\) 比，\(g=\prod_{i\in C'} f_i(v)\) 只读正臂。条件 Cauchy 再 Jensen 给
\[
 (E[r^+g\mid c])^2\le E\big[E(r^+\mid\mathcal B)E(r^+g^2\mid\mathcal B)\mid c\big]
       =E[r^-r^+g^2\mid c].                                    \tag{NFG14}
\]
\(\mathcal B\) 包含 \(c\)。积回加给的资料后才用 NFG1，把回程上控为 \(d(X)d(Y)\) 付 \(h^r\)。整张 \(Y\) 按圈重配，两个半臂一起改名，\(d\) 的乘积不动。这又回到 \(r\) 对独立 \(Q\) 的闭链。留下 \(r-1\) 个 \(f_i^2\le e^{-2v}\widetilde L_i\)，用 NFG4 消去，开根即证 NFG13。与 [EXT6–7](../physical-transit222/README.md) 相同的两次正性在此只用在有移动的根上，测试因子改用了右边缘校正后的真信息。

### 4.1　一个起点的所有竞争圈共用一次选段保护

给有序外端，正臂内部仍按独立真桥。给任意预定的**逆封闭**循环族 \(\mathcal C\) 和权 \(d_{C'}=d_{(C')^{-1}}\ge1\)，可依有序外端。置
\[
 A_J=\sum_{C'\in\mathcal C}d_{C'}r_{J,C'} .
\]
对正臂表，任意 \(u>0\) 有
\[
 P\{\max_{J\in\mathcal J} A_J\ge u\mid\text{有序外端},c\}
       \le(1+\omega/u) A_{J_0}.                               \tag{NFG15}
\]
两种含回程的表可用 \(\kappa A_{J_0}/u\)。给有序外端后整段附加因子不变。按包含从大段到小段，给段外有序路径与两端，任一小段的每圈比的条件均值是大段同圈比。确实乘进小段的直配权，换右尾的名字，再积掉大段内部即可。逐包含链在首次过门停一次即得后者。

正臂式需要把 [MOS3–6](../physical-mosaic227/README.md) 的所有排列缩到指定圈族。说明缩减后为何仍能处理分离段。任一从起点至正位置 \(h'\) 的前缀上，要求本族的 \(A_{[0,h']}<1\)。按从右向左的桥鞅，任一前缀失败的概率至多 \(A_{J_0}\)。对每个候选 \(J\) 只查三件事，即 \(A_J\ge u\)、所有严格超段不过门、所有段外和两端的正位置通过前缀条件。记事件 \(E_J\)。若保护成功且有过门段则至少一项成立。

对每个 \(C'\) 用整段右端改配的独立桥，乘 \(r_{J_0,C'}\) 作有限测度。在该法下，只需把 \(J\) 右边连右切口在内的槽号按 \((C')^{-1}\) 还原，左前缀不动，即得到 \(r_{J,C'}\) 乘原桥在段外及两端的积分。若同一路径下两段都通过，严格包含将违反超段条件。若前段终点 \(h'\) 早于或正是后段起点，以改配桥的槽号看前缀，则前段还原所用的 \(C'\) 比等于该前缀 \((C')^{-1}\) 比的倒数。后段还原直接看到该 \((C')^{-1}\) 比。两者都得小于一，不可能。这一步只需逆封闭与权至少一。故同一圈、同一条改配桥上最多 \(\omega\) 项。于是
\[
 u P(\text{保护成功且过门}\mid\text{外端},c)
     \le\sum_J E[A_J 1_{E_J}\mid\text{外端},c]\le\omega A_{J_0}.
                                                                  \tag{NFG16}
\]
附加回程因子在两种还原下通常没有倒数关系。这解释了 NFG5 中保留两种菜单费用的原因。

### 4.2　从少数圈到共同的列权

给任意有限正表 \(K\)、集合 \(T\) 和 \(0<\delta\le1\)，称 \(T\) 通过定价检验，如果存在 \(\phi_i>0\) 使
\[
 \sum_{j\in T,\ j\ne i} K(i,j)\phi_j <\delta K(i,i)\phi_i
                       \qquad(i\in T).                         \tag{NFG17}
\]
取 \(a_0=2/\delta\)。下列充分条件可在更大的集合 \(H\supset T\) 上查，只有起点限于 \(T\)。
\[
       \sum_{\substack{C'\subset H\\ i\in C'}}
                    a_0^{|C'|} r_{C'}<1\qquad (i\in T).         \tag{NFG18}
\]
证明。将 \(K(i,j)/(\delta K(i,i))\) 的对角置零，所得非负阵记 \(B_0\)，仅用 \(T\) 中的坐标。记 \(D(A)=\det(1-B_{0,A,A})\)，空集取一。按 \(i\) 所在的圈展开行列式，
\[
 D(A)=D(A\setminus i)-\sum_{i\in C'\subset A}
             \delta^{-|C'|}r_{C'} D(A\setminus C').
                                                                  \tag{NFG19}
\]
按集合大小归纳得 \(D(A)>D(A\setminus i)/2>0\)，因为从 \(A\setminus i\) 再删 \(r-1\) 个位置，剩余的行列式至多乘 \(2^{r-1}\)，正好使用 NFG18。由此 \(1-B_0\) 的逆逐元非负。可逐次加回一行一列，先在旧块消元，新枢轴为两阶行列式之比且为正，两个非对角块原来逐项非正，对非负右端先解新坐标再回代均非负。取右端全一得 \(\phi=(1-B_0)^{-1}\mathbf1\ge\mathbf1\)。这证 NFG17。只查各个两换位不够。

反向，NFG17 令任一长度 \(r\) 的圈满足 \(r_{C'}<\delta^r\)，故整张子表的恒等排列严格最优。它还保证对重抽排列，任一保留行移动的概率至多 \(\delta^2\)。将各非对角元换成 \(K(i,j)\phi_j/[K(i,i)\phi_i]\)，其行和小于 \(\delta\)，每一圈比不变。在归一除以 \(\delta\) 后补死亡态作次随机游走。从 \(i\) 沿各简单圈首次回到 \(i\) 的事件互斥，故这些圈比之和至多 \(\delta^2\)。重抽中一个给定圈出现的概率是 \(r_{C'} Z_K(T\setminus C')/Z_K(T)\le r_{C'}\)。

## 5　两边同时计数，回到原 Wilson

设 \(m_\delta\) 是看完整批原场以后，能在 NFG5 的**每一个**候选段同时通过 NFG17 的最大保留数。各段可重新求列权，行集必须共用。只算给定 \(T,J\) 的可行性是线性不等式问题，可用 \(1-B_0\) 对全一右端是否有正解判断。确实若 NFG17 成立，按列权作对角相似后 \(B_0\) 的最大行和严格小于一，逆的几何级数收敛且逐项非负。最大化 \(T\) 仍可能要枚举。令
\[
 H_v=\{i:\widetilde I_i>v\},\quad
 \alpha=n a_0^2 h_*^{2q}e^{-v}.
\]
每个 \(i\in H_v\) 用 \(H_v\) 中经过它的全部有向简单圈和 \(d_{C'}=a_0^{|C'|}\) 作 NFG15。记起点 \(i\) 在某段上未通过 NFG18 为坏。给有序外端即可确定 \(H_v\)。给 \(c\) 后用 NFG13，长度 \(r\) 的每个指定圈若全落在 \(H_v\)，乘上的所有 \(f_i\) 都等于一。经过指定点的这类圈最多 \((n-1)\cdots(n-r+1)\)。故
\[
 \Pr\{i\in H_v,\ i\text{ 坏}\mid c\}
 \le B\sum_{r=2}^n n^{r-1} a_0^r h_*^{qr} e^{-v(r-1)}
 \le B\sum_{j=1}^{n-1}\alpha^j.                            \tag{NFG20}
\]
在 \(\alpha\le1/2\) 几何求和，其余用一，统一取 \(2B\alpha\)。删掉坏起点以后，其他点的圈和只会减少，故得到同一子集，在每一段都能同时定价。这里没有把各段的最优子集相交。

令 \(s,t\ge0,\ \ell_n=\log(n a_0^2)\)，\(v=\ell_n+s\)，记 \(G_{1/2}=\Gamma,\ G_1=\mathfrak D\)。在前两种表上用
\[
 \Pr\{\log b_*(b_i)>s/2\mid c\}\le D_c h^{-2}e^{-s},\qquad
 b_q(s)=\frac{\ell_n+s}{q}+\frac s2.                          \tag{NFG21}
\]
真回程表取 \(b_q(s)=\ell_n+s\)。记 \(\widehat Q(w)=n^{-1}\#\{i:I_i>w\}\)。由 NFG20 和 NFG9，
\[
 \boxed{\begin{split}
 E(\widehat Q(b_q(s))-m_\delta/n)_+
     &\le (\mathfrak D+2B G_q)e^{-s},\\
 E(m_\delta/n-\widehat Q(\log n-t))_+
     &\le e\,e^{-t/2}.
 \end{split}}                                                  \tag{NFG22}
\]
真回程表首行常数改为 \(2B\)。两端均是同一批的正部。取期望后特别有
\[
 \boxed{
 P(I>b_q(s))-(\mathfrak D+2B G_q)e^{-s}
 \le E\,m_\delta/n
 \le P(I>\log n-t)+e\,e^{-t/2}.\ }                             \tag{NFG23}
\]
第三表仍用改小的常数。首表的信息门槛为 \(2\ell_n+5s/2\)，次表为 \(\ell_n+3s/2\)。首表的全树可以包括所有叶段，\(\omega=1\)。即使每个保留行各自挑最难的一段，使用的列权仍由整张保留表共用。第二表中单链 \(\kappa=1\)，不能把一棵许多分离支的树当成一链。

### 5.1　允许事后取秩，允许带号近似

若 \(T\) 在某表上通过 NFG17，\(\widehat K\) 为任意实矩阵，在 \(T\times T\) 上有
\[
 |\widehat K(i,i)|\ge c_0 K(i,i),\qquad
 |\widehat K(i,j)|\le c_1 K(i,j)\quad(i\ne j),\qquad
 0<c_0,\quad 0<c_1,\quad c_1\delta\le c_0,                      \tag{NFG24}
\]
则 \(\operatorname{rank}\widehat K\ge |T|\)。确实在任何假想非零核向量中选 \(|u_i|/\phi_i\) 最大的行，第 \(i\) 行的对角项严格大于其他项的绝对值之和。这允许每行近似不同，也允许先作公共行列缩放。相对误差至多一半时可取 \(\delta=1/3\)。

例如在每个候选段的实得全表上求满足 NFG24 的最低秩 \(\mathcal R_J\)，再看所有段中最小的一个。由 NFG22，
\[
 E\left(\widehat Q(b_q(s))-\frac{\min_J\mathcal R_J}n\right)_+
        \le (\mathfrak D+2B G_q)e^{-s}.                         \tag{NFG25}
\]
可以用明确造出的任一矩阵替代最小值。这个秩只在实得矩阵上查，允许根据全部真编号、标记和场值决定怎样构造。NFG9 的逆向只用于整段原打分，不能改用看过真编号的近似去报一个隐藏配对。

### 5.2　限序及足以否证的数值

星限先定物理几何、正宽、阈值和相容步，在晚外盒及每盒自身充分细格上取原二重限，再增层，辅助长管最后。用 [EXT2](../physical-transit222/README.md)、[RL4](../physical-relay228/README.md) 时要求标准空间 \((4,8,32)\) 单位热长 S1 概率 \(p_i\) 满足 \(X_j=1/\sum p_i^2=O(1),\ X_j\sum p_i(X_jp_i-1)^2=O(1)\)，同一提取上 \(u_j^4P(\infty,u_j,u_j,u_j)\) 有共同正峰，且指定的换轴各首分量满足 [BU28](../physical-bulk201/README.md) 的固定开窗单片消失。沿这一合取，有 \(\Gamma,\mathfrak D=O(1)\)，两真完整墙的同一非零标记 \(V_\epsilon\) 在星限后送 \(\epsilon\downarrow0\) 有质量 \(p_0=p_{\rm vis}(4)>0\)，\(P(V_\epsilon,I\le b)\) 对每个固定 \(b\) 在此顺序下消失。未给标记后生成对手。

固定 \(n,\delta>0\)、统一有限 \(B\)，先按上述顺序再送 \(s\) 大。NFG22、25 给
\[
 \liminf_* E\frac{\min_J\mathcal R_J}n
       \ \ge\ \liminf_* E\frac{m_\delta}n\ \ge\ p_0.             \tag{NFG26}
\]
更强地，标记根中不能在各段共同定价者的最少删除比例（以 \(n\) 为分母）期望趋零，证明直接用 NFG20 的同一好起点集。任一固定批量上 NFG26 左端或中项严格小于 \(p_0\) 即否证该合取。这里不推断随格增长的 \(n\) 有同样的下端。

在任一 \(I\) 有扩展实弱极限 \(I_\infty\) 的共同提取上，NFG23 还给
\[
 \lim_{n\to\infty}\limsup_* E\,m_\delta/n
  =\lim_{n\to\infty}\liminf_* E\,m_\delta/n
  =P(I_\infty=+\infty).                                        \tag{NFG27}
\]
取 \(s=t=\frac12\log n\)，先按固定 \(n\) 用开闭集夹逼，再送 \(n\) 大。允许菜单随格变，只需其 \(B\) 一致有界。未要求标记以外的根都低。式中 \(\delta\) 固定。该等式与 [DS13–16](../physical-assign210/README.md) 不同之处是 NFG17 在每行把所有竞争列加起来，并同时考查多段，门槛与误差也在有限批量给出。

## 6　整批子永久式同时估计截断积分

不求列权也可使用 NFG13。给定 \(c\)，对任意 \(v\) 置
\[
 \mathcal Z_J(v)=\sum_{\sigma\in\mathfrak S_n}
       \prod_{i:\sigma i\ne i}
        f_i(v)\frac{K_J(i,\sigma i)}{K_J(i,i)} .
\]
对每个 \(A\) 同时有
\[
 U_{K_J}(A)-\sum_{i\in A}(v-\widetilde I_i)_+\le\log\mathcal Z_J(v).
                                                                  \tag{NFG28}
\]
因为 \(A\) 内的每个排列可以在 \(A\) 外取不动，\(A\) 内不动处的 \(f_i\le1\) 可删。整段排列分成不交圈后，各圈只用自己的真根，给 \(c\) 后相互独立。NFG13 给一个有 \(b\) 圈的排列（含不动点）上端 \(x^{n-b}\)，\(x=h_*^{2q}e^{-v}\)。插入第 \(j+1\) 个元素时可自成圈，或插入 \(j\) 个已有位置，故
\[
 E[\mathcal Z_{J_0}(v)\mid c]\le\prod_{j=0}^{n-1}(1+jx),\qquad
 P\left\{\max_{J,A}
 \left[ U_{K_J}(A)-\sum_{i\in A}(v-\widetilde I_i)_+\right]
 >\log\kappa+\tfrac12 n(n-1)x+s\ \middle|\ c\right\}\le e^{-s}. \tag{NFG29}
\]
给整段端点后 \(f_i\) 固定，\(\mathcal Z_J\) 沿每条由大到小的包含链为非负鞅。逐链首次过门，才积掉端点并用 \(\log(1+w)\le w\)。本式三种表都付 \(\kappa\)，不在这里用 NFG15。该界计入每一笔实际对数，特别大的错项也计在内。

举一个从打分表恢复原分布的用法。令
\[
 \begin{split}
 F(s)&=\frac1n\max_{A\subseteq[n]}
       \left\{(\log n-s)|A|-\max_{J\in\mathcal J} U_{K_J}(A)\right\},\\
 T_q(s)&=\frac1n\sum_i(\min(q I_i,\log n)-s)_+ .
 \end{split}
\]
对 \(v=\log n\)，用 NFG8 在整段统一给下界，用 NFG29 对全部段统一给上界。最后才对 \(A\) 作选择。各行自由选择时正部相加，且
\(\widetilde I_i\ge qI_i-q(\log b_*(b_i))_+\)。由 \(E_\nu b_*=1\) 有
\[
 \boxed{\begin{split}
 E\sup_{s\in\mathbf R}(F(s)-T_1(s))_+&\le 2,\\
 E\sup_{s\in\mathbf R}(T_q(s)-F(s))_+
   &\le \tfrac12 E_C h_*^{2q}+q+\frac{1+\log\kappa}{n}.
 \end{split}}                                                  \tag{NFG30}
\]
最后一表可删 \(q\) 那一项。两条上端对所有实 \(s\) 同时成立。真回程表的两端或对角表的两端都用 \(q=1\)。例如 \(A_*=\sup_s |F(s)-T_1(s)|\)，\(s+w<\log n,\ w>0\)，这两种表有
\[
 \widehat Q(s+w)-2A_*/w\le
        \frac{F(s)-F(s+w)}{w}\le \widehat Q(s)+2A_*/w.           \tag{NFG31}
\]
这是每个截断正部的割线估计。取 \(w\) 大才使误差小，不能逐点求导消掉余项。只读单臂时一侧保留 \(T_{1/2}\)。在 NFG30 上单取 \(s=0\) 还原的是截顶平均值，和 NFG27 的逃逸比例是两件事。

## 7　独立否证

### 7.1　低信息根的平方根损失

取独立的均匀 \([0,1]\) 两列，\(I=0\)。令 \(n=m^2\) 并用正表 \(K(x,y)=\exp(n^{10}xy)\)。把单位方块分成 \(m^2\) 个相等方格，从主对角上的每个非空格取一个点。保留下来的点按两坐标同时递增，数目均值至少 \(m(1-e^{-1})\)。任意一列有两点相距小于 \(n^{-3}\) 的总失败概率两列合计至多 \(2/n\)。在成功事件上，用递增顺序 \(i\) 设
\[
 \log\phi_{i+1}-\log\phi_i
       =-n^{10}(x_i+x_{i+1})(y_{i+1}-y_i)/2 .
\]
每行从本列往任一方向走一步，对数分至少下降 \(n^4/2\)，以后每步仍如此。任意固定 \(\delta>0\) 在充分大 \(n\) 通过 NFG17。取 \(t=\log n\) 即见 NFG9 的 \(e^{-t/2}\) 不能一致改善为更大指数。此例用了错表。它还说明单看每个隐蔽位置的独立猜测上端 \(1/n\)，不能代替看完真配对后选子表。

### 7.2　真后验也没有统一的临界半次矩

取 \(H\ge16\) 位二元字母，\(n=2^{H-5}\)。\(X\) 均匀，以概率
\(p_k=2^k/(64nH)\), \(0\le k<H\)，让 \(Y\) 与它恰好有前 \(k\) 位相同，第 \(k+1\) 位相反，余位独立均匀。剩余概率 \(1-\sum p_k>0\) 令 \(Y=X\)。两边缘均匀，所有格严格正。在第 \(k\) 类，\(L_k=2^{k+1}p_k\le n/2\)。

打乱右栏，按叶子到根的顺序，在每个二元前缀节点将两边尚未配完的槽尽可能配上，重值按公开槽号打破。对真配对恰属第 \(k\) 类的一行，看两个端点从长 \(k+1\) 到长 \(H\) 的前缀。任意另一个真对跨出其中一个长 \(j\) 前缀的概率为
\[
          2^{1-j}\sum_{r<j}p_r\le 2/(64nH).
\]
两路至多 \(2H\) 处，总失败率至多 \(1/16\)。再去掉任一别的端点和这两个叶子之一重合的事件，至多 \(4(n-1)2^{-H}\le 1/8\)。在余下情形，每条路上的兄弟子树均为平衡，指定真端点独自留下，恰在长 \(k\) 节点相配。因此给定第 \(k\) 类时成功率至少 \(3/4\)。反向，这个算法中在长 \(k\) 处配的行数至多为原真配对中前缀相同长度 \(\le k\) 的总行数。因为每个长 \(k+1\) 子树已经内部配到最多，不可能比真配对留更多跨界槽。

记算法所猜列为 \(g_i\)，后验边缘为 \(\pi_{ij}\)，\(R\) 是独立均匀行。于是
\[
 \Pr\{\text{猜中且属第 }k\text{ 类},\ \pi_{R,\Sigma(R)}<1/8\}
 \le\tfrac18\Pr\{\text{所猜属第 }k\text{ 类}\}\le p_k/4.           \tag{NFG32}
\]
第一步是给观测表后用 \(\pi_{R,g_R}\) 算猜中的概率。所以属于第 \(k\) 类且真后验至少为 \(1/8\) 的行概率至少 \(p_k/2\)。取 NFG10 定义中的真后验，
\[
 E\sqrt{W_R}\ \ge\ \sum_{k=0}^{H-1}\frac{p_k}2
         \sqrt{\frac{n}{8L_k}}=\frac{\sqrt H}{64}.             \tag{NFG33}
\]
在所用项上 \(L_k\le n\)，故把 \(W_R\) 换为真槽概率除以 \(\min(1,L_k/n)\) 也有此下界。NFG10–11 对每个严格小于半次的正矩给一致上端。此例检验的是在单个真实配对上按全部强度合收，未实现四维作用。

### 7.3　单臂的两倍对数在同时定价中仍会出现

在 [NIL25–31](../physical-interlock228/README.md) 的严格正放宽模型中，去掉行列因子后整段 \(1\le K_{ij}\le A=a^{m_0}\)。任一非空 \(T\) 满足 NFG17 时，取列权最小的一行，立即有
\[
                       |T|-1 < \delta A .                     \tag{NFG34}
\]
该文的批量上，依行概率 \(A/n\to0\)，同时真信息大于 \((2-o(1))\log n\) 的根比例趋一。故整棵树再任选子表也不能把首行门槛普遍降到 \((2-\varepsilon)\log n\)。保留了双对角分解、真实回程和平移，模型的局部张量数、状态数与作用振幅没有原 Wilson 约束。对角积分打分对此例另计，不能把同一 \(A\) 搬到次表。

### 7.4　量词与物理边界

* 给任意候选段的两端后验各套一次 NFG9，使用的是各段自身的真信息。全文只在整段打乱后推 NFG9 的上端。若整段从菜单移除，实得内墙可比端点多传信息。
* [DJ3–5](../physical-junction227/README.md) 的单角在给两条射线后是正核链。对其两张径向端墙，可按 \(q=1,h_*=1\) 且用 \(B=1+\omega\)，因为真端密度与开积分只差行列因子。此时逆向必须用这两张墙的 \(J\)，不能改成更粗的 \(Z_0\)。[NSY19–23](../physical-synergy227/README.md) 的谱列是给定起始资料的后验增量投影。NFG24 只涉及在一个已抽到的有限表上的秩，不把这两个算子互相替代。
* 紧致 \(U(1)\) 的反射及换序仍须保留绕数、整数通量与平坦角。三色非紧 Maxwell 先分别取规变及零模商。纵向长度 \(x\) 的首模 \(E=2a_{\rm lat}^{-1}\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\)，方盒 \(x=Y\) 细化给 \(YE\to2\pi\)，固定 \(Y\) 各盒先细化再送 \(x\to\infty\) 则为零。四维共形谱 \(E_i\asymp u_j^{-1}\) 可有有界定形热迹，伴随 Banks–Zaks 或热边界 \(\mathcal N=4\) 需另验物质、正性和开窗输入。固定厚度的三维 Ising 解禁闭点 \(Z_c/u_j\to0\) 不在固定正宽菜单内。有限概率估计没有给出四维物理隙。

## 8　直接读实得的两臂，合并各段小表上的秩损失

### 8.1　双臂同换的全体简单圈

若能读实得的两张私墙，不必先计算 NFG1 的回程积分。对 [RL14](../physical-relay228/README.md) 的开积分表保留 NFG17 的**全部**竞争列，
\[
 \begin{split}
 K_J^{(2)}(i,j)&=M_J(a_{J,i},b_{J,j})M_J(a'_{J,i},b'_{J,j}),\\
 \mu_2&=(P_c^{\rm dbl})_X,\quad \nu_2=(P_c^{\rm dbl})_Y,\quad
 I_2=\log\frac{dP_c^{\rm dbl}}{d\mu_2 d\nu_2},\\
 Q_2&=P_c^{\rm dbl}/(hz),\qquad b_2=d(Q_2)_Y/d\nu_2 .
 \end{split}                                                       \tag{NFG35}
\]
令 \(m_\delta^{(2)}\) 为全部候选段同时通过定价的最大根数。给 \(c\) 后预定 \(W(X,Y)>0\)，只要求对 \(\mu_2\) 几乎处处的 \(X\) 有 \(\int W(X,Y)d\nu_2(Y)=1\)。以 \(\widehat Q_U(v)=n^{-1}\#\{i:U_i>v\}\) 计数。则对 \(s,t\ge0\) 有
\[
 \boxed{\begin{aligned}
 E\left(\widehat Q_{\log W}(\ell_n+3s/2)-m_\delta^{(2)}/n\right)_+
    &\le (3+2\omega)\mathfrak D e^{-s},\\
 E\left(m_\delta^{(2)}/n-\widehat Q_{I_2}(\log n-t)\right)_+
    &\le e\,e^{-t/2}.
 \end{aligned}}                                                    \tag{NFG36}
\]
下端可取 \(W=e^I\)、\(e^{I_2}\)，或若干真投影似然 \(W_j\) 的预定凸组合。组合中任一项若 \(\log W_j>\ell_n+3s/2-\log\lambda_j\)，权 \(\lambda_j>0\)，该根就已计入。上端必须对完整墙打乱，不能换成只看一臂的 \(I\)。

证明。整段 \(K_{J_0}^{(2)}\) 与 \(Q_2\) 密度只差左右各自的因子。用 NFG13 的第一种证明，整段改换圈上 \(r\) 个真根的费用 \(h^r\)。取 \(q=1,\ \widetilde L=W/b_2\)，右边缘积分为一。NFG4 对 \(b_2\) 仍成立。每个候选段只读本段两张完整墙，桥是两个半臂的直积，故 NFG15 的前缀保护对完整切口逐字成立，\(B=1+\omega\)。NFG20–22 即给首式。次式是完整墙的 NFG9。RL15 在同一张局部表上直接估计涉及某根的二换位总量。这里在高信息根中先删掉少量起点，再在每一个段同时得到所有行的定价和全排列比较。次序与结论均有区别。

因此 NFG25–27 也对 \(K^{(2)}\) 成立，NFG26 的物理下端用 \(W=e^I\)，NFG27 的精确逃逸质量必须用 \(I_2\)。还可在任一实得子表 \(A\) 上分别给两臂造带号近似 \(\widehat M^\pm\)，秩为 \(r_\pm\)。设两个近似分别有 NFG24 的对角下端与其余项上端 \(c_{0,\pm},c_{1,\pm}\)，仅要求
\[
 \delta c_{1,+}c_{1,-}\le c_{0,+}c_{0,-}.
 \quad\Longrightarrow\quad
 |T\cap A|\le \operatorname{rank}(\widehat M^+\circ \widehat M^-)
                    \le r_+r_-                                  \tag{NFG37}
\]
对任一合格 \(T\) 成立，\(\circ\) 表示逐元乘。第一步把 NFG17 限制到交集，乘两臂的绝对值界后用 NFG24。第二步各写成秩一和，再两两逐元相乘。给两臂都用一半相对误差时，取 \(\delta=1/9\) 即可。这里没有把两臂当独立抽到的真根。

### 8.2　在不同段上排除重叠的根

固定前文任一种表。看完整个批次后选任意有限组 \(A_e\subset[n]\)，各自选一段 \(J_e\)。在它的 \(A_e\) 子表上用 NFG24 或 NFG37 给出 \(|T\cap A_e|\le r_e\) 的证据。也可只在某段上找到一个圈比 \(\ge\delta^{|A_e|}\) 的圈，取其根集作 \(A_e\)、\(r_e=|A_e|-1\)。选择任意非负实权 \(\lambda_e\)，同一根上各权和至多一。则
\[
 \boxed{\quad m_\delta
   \le n-\Lambda,\qquad
 \Lambda=\sum_e\lambda_e(|A_e|-r_e)_+,\qquad
 \sum_{e:i\in A_e}\lambda_e\le1 .\quad}                          \tag{NFG38}
\]
每一项括号内至多为 \(A_e\) 内被删的根数。乘权再换序，任一被删根最多付一次，即证。给定证据后最大化 \(\Lambda\) 是分数装填的线性规划。若只选一段和全体根就回到 NFG25。换上双臂的 \(m_\delta^{(2)}\)，NFG36 给出
\[
 E\left(\widehat Q_{\log W}(\ell_n+3s/2)+\Lambda/n-1\right)_+
      \le(3+2\omega)\mathfrak D e^{-s},\qquad
 \limsup_* E\,\Lambda/n \le 1-p_0.                              \tag{NFG39}
\]
第二式沿 NFG26 的物理合取，固定 \(n,\delta\)，\(\omega\) 有统一上端，用 \(W=e^I\)。只要在原律上证明某一固定批量的左端严格较大，即得矛盾。事后选证据和权须可测。取有限菜单、子表和整数秩即可，再对可行权取最大值。单臂版按 NFG22 换常数及门槛。没有给出超过此界的 Wilson 证据。

一个确定的正表示例说明为何合并能有增益。六根，三张表，分别令一对 \((1,2),(3,4),(5,6)\) 所在的二阶主块全为一，所有主对角为一，其余项 \(1/32\)。每张表恰有秩五，单独能留五根。取 \(\delta=1/2\)，各对权一，NFG38 给共同可留数至多三。每对取一个，用单位列权即可达到。另取三根，三张表对应三个不同的二元组，各取权 \(1/2\)，得共同可留数至多 \(3/2\)，取整后为一。这个例子只核实有限表推论，未要求它来自同一条 Wilson 桥。


### 8.3　双臂上端不能只读单臂

严格正的放宽模型已能分开 NFG36 的两种信息。取 \(N=m^2,\ n=m^3\)，把字母上的开积分 \(M\) 取成主对角一、其余 \(N^{-4}\)，完整回程为常数，菜单只含整段。于是两臂是真独立的两份，同一臂两边缘均匀，\(I\le\log N\)。删掉任一臂上真字母不同的根，再删掉完整左字母对与任一其他根重复的根。剩余双臂表对角为一，其他项至多 \(N^{-4}\)，单位列权在 \(\delta=1/2\) 时已足够。因此
\[
 E\,m_{1/2}^{(2)}/n
 \ge 1-2(N-1)N^{-4}-(n-1)/N^2\longrightarrow1 .
                                                               \tag{NFG40}
\]
若在 NFG36 上端误换成 \(I\)，取 \(t=\log m\)，右边至多 \(e/\sqrt m\)，趋零。此例只否证从公共行和正桥形式直接做这次替换。


## 9　整段打分事先看过提示时的逆向

现在允许整段打分先读任意提示 \(R\)，例如只报一个实得标记向量、报出最有利表的编号，或给有序左端与无序右端各自增加实测资料。\(R\) 可来自整个真场，甚至可直接使用真排列。固定 \(c\)，令 \(O\) 为原先两列未配对读数，\(\Sigma_{\bar A}\) 为 \(A\) 外的真实对应。定义在实得点求值的条件信息
\[
 j_A=\log\frac{\Pr(\Sigma\mid O,R,\Sigma_{\bar A},c)}
                       {\Pr(\Sigma\mid O,\Sigma_{\bar A},c)},\qquad
 j=j_{[n]},\qquad C_n=E j=I(\Sigma:R\mid O,C).
\]
条件概率用实得排列处的概率质量。费用 \(C_n\) 还对公共行平均。排列有限，故任意标准可测的提示均可用。这里统一用自然对数。允许每个固定 \(A\) 在给 \(O,R,\Sigma_{\bar A},c\) 后猜剩余对应，\(p_A\) 为分给真对应的概率。对 \(d_A=j_A\) 或全部 \(d_A=j\) 都有
\[
 \boxed{\quad E\exp\max_{A\subseteq[n]}
       \left\{\log p_A+\sum_{i\in A}(v-I_i)-d_A\right\}
           \le \exp(2\sqrt{ne^v}).\quad}                        \tag{NFG41}
\]
取 \(\log0=-\infty\)。逐个固定 \(A\)，先把真测度乘 \(e^{-j_A}\)。给 \(O,R,\Sigma_{\bar A},c\) 后，未揭示的排列恢复到不给提示时的条件律，提示排除了某些排列时得到的是其余项的次测度。于是每个非负积分至多等于重抽提示、使之仅依 \(O,\Sigma_{\bar A},c\) 的结果。再用 NFG7，最后才对所有 \(A\) 求和。若一律用 \(j\)，第一步改成只给 \(O,R,c\)，重抽的提示只依 \(O,c\)，一样成立。使用局部费用时，像 NFG8 那样先把集合内的高行删掉，费用也要随之换成删后集合的 \(j_A\)。若提示本来就由已给的外部对应和两张表决定，该项费用为零。

让打分表可依 \(O,R,c\)。记 \(L_t\) 为 NFG9 中所有合格子表最多能留的低信息根数，仍可事后看真对应再挑子集。对 \(u>0\)，设 \(A_*\) 为达到最大值的子表内的低根集。其本身严格最优。取 \(v=\log n-t+u\)，用单点猜测和对数 Jensen 得
\[
 \frac{E L_t}n
 \le \frac{2e^{(u-t)/2}+
                   n^{-1}\min(C_n,E j_{A_*})}{u}.              \tag{NFG42}
\]
同一个 \(A_*\) 固定取并列中的一项，两种付费各推一次再取较小。局部费用是先按样本选 \(A_*\) 再取期望，不能把它当成预定集合的互信息。若打分曾按全场选过一张表，候选共 \(N\) 张，只将选表编号作为 \(R\) 即有 \(C_n\le\log N\)。多轮提示的总费用按每一步给前文后的条件互信息相加。

一个直接的限序结论。设 \(b_n\ge0,\ b_n=o(n\log n)\)。在 NFG27 同一提取上，按原半臂 \(O\) 考查所有受 \(C_n\le b_n\) 约束的提示与整段打分，令 \(M_n\) 是 \(E m_\delta/n\) 的上确界。可只考整段，或要求对 NFG5 首行同一有界交叉数菜单的真子段也通过，每个真子段继续用其本地开积分。则
\[
 \lim_{n\to\infty}\limsup_* M_n
   =\lim_{n\to\infty}\liminf_* M_n=P(I_\infty=+\infty).          \tag{NFG43}
\]
上端取 \(t=(\log n)/2,\ u=t/2\) 用 NFG42。下端只需一张零费用的整段原表，直接用 NFG27。这包括用每根有限个比特的提示，也包括看完真场后从 \(\exp(o(n\log n))\) 张预定表中选最有利者。若允许直接给真排列，独立连续两列的 \(I=0\)，按提示把真槽设一、其余设 \(\delta/(2n)\) 即可全留，费用为 \(\log n!\)。因此这里的费用量级有实际限制。此条说的是额外提示怎样改变受限打分的逆向，不把普通网格当成原文的算术张量范畴。

### 9.1　只考整段时的精确费用曲线

仍然对打分和提示一起取上确界。只考整段，记 \(r_n\) 为不加提示、直接用原单臂 \(M_c\) 的 \(E m_\delta/n\)，\(d_n=(2n+1)\log2\)。任意有限预算 \(b_n\ge0\) 和 \(0<\eta<1/2\) 满足
\[
 \begin{aligned}
 M_n&\ge r_n+\min\left(1-r_n,
                        \frac{(b_n-d_n)_+}{n\log n}\right),\\
 M_n&\le P(I>\eta\log n)+
             \frac{2n^{-\eta/2}+b_n/n}{(1-2\eta)\log n}.
 \end{aligned}                                                     \tag{NFG44}
\]
上端在 NFG42 取 \(t=(1-\eta)\log n,\ u=(1-2\eta)\log n\)。下端在 \(b_n<d_n\) 或 \(r_n=1\) 时用原表。其余情况，提示先报原表最大合格子集 \(T\) 的行掩码和列掩码 \(\Sigma(T)\)。给这两份掩码和 \(O,c\) 后，在子表上求唯一最大积权重排列，NFG17 保证正好恢复 \(T\) 内的真实对应。无需另报这些行的真实排列。再独立抛一次成功率为
\[
 \theta=\min\bigl(1,(b_n-d_n)/[(1-r_n)n\log n]\bigr)
\]
的硬币，报结果。成功才报其余行的真实对应。三项固定开支合计至多 \(d_n\)，可变开支的条件熵至多
\(\theta E\log((n-|T|)!)\le\theta(1-r_n)n\log n\)。
这是取期望的费用，未要求每次都花同样多。将已恢复的真槽分数置一，其他全部置 \(\delta/(2n)\)，取单位列权，留下根数的期望至少为 \(n[r_n+\theta(1-r_n)]\)。

因此在 NFG27 的次序下，若 \(b_n/(n\log n)\to\lambda\in[0,\infty)\)，有
\[
 \boxed{\displaystyle
 \lim_{n\to\infty}\limsup_* M_n
  =\lim_{n\to\infty}\liminf_* M_n
  =\min\{1,P(I_\infty=+\infty)+\lambda\}.}                      \tag{NFG45}
\]
下端用 \(r_n\) 的 NFG27 及 NFG44 中连续单调的下界，上端固定 \(\eta\) 先用闭集，再增 \(n\)，最后送 \(\eta\downarrow0\)。这条费用曲线允许提示读真配对，且整段表可重新打分。若真子段必须继续使用本地开积分，额外披露的行未必在它们上面也可定价，故只保留 NFG44 的上端及零比例预算下的 NFG43。

## 10　隔离复算及覆盖范围

在项目根目录执行

```bash
python3 -IB math_tools/handoffs/2026-12-15/physical-flag229/check.py --lean
```

独立解包时把这三个文件置于同一目录。只做有限复算可直接运行 `python3 -IB check.py`。加 `--lean` 时，令 `VERIFIED_CORE` 指向本机有 Mathlib 缓存的 `VerifiedCore` 绝对路径。脚本只用 Python 标准库和现有 `elan`，既不拉包也不读取其它研究卡。

* 正确和错误表共 3,096 份，45,216 个子集，附 3,024 次正部比较。单、双臂各 135 项圈矩。取长度至四的单臂圈再逐项比对 3,024 项。
* 1,071 张子表查 2,880 次行列式递推，实际解出 838 组列权并验带号满秩。三根桥 1,536 份，外侧条件平均 5,676 项，选段 384 项，其中 72 项含交叉段。按循环数另核 46,233 个排列。
* 二元树 4,096 张表，288 个隔离搭档，769 项临界矩平方。错表按固定种子抽有限格点，整数对数价比较 55,363 次。跨段装填查 136 个子集及 24 个子式，错换投影查七组参数。提示的整体与局部扣除查 18,432 项，支持缺失时有 11 项严格上界。两份掩码与余项解码查 768 次，另核 130 组预算比例。
* 除平方根、对数、指数与割线相关的浮点复核，有限概率、行列式、权与计数用整数和有理数。有限字母和正桥仅作校验，没有生成 Wilson 样本。解析反例的极限由正文给出。
* `Audit.lean` 在 Lean 4.32.0 逐条验 54 个引理。`all_subsets`、`low_selected`、`low_constant` 从各固定子集的换底费用推出任意选择的有限式及常数。`robust_square`、`product_width`、`paired_obstruction` 在实矩阵上验满秩与两份分解所需的宽度，`fractional_packing` 验重叠费用。`advice_rebate`、`advice_budget`、`advice_coin` 核对缺支持的扣除、双费用比较及披露概率。余项含右边缘校正、镜臂 Cauchy、选段与生成函数的代数步骤。启用警告即错，逐名核查公理依赖只允许 `propext`、`Classical.choice`、`Quot.sound`。条件测度、完整桥换名、物理星限与原论文的定理没有在此形式化。

