# 第 230 轮　从独立普通圆的两个槽位读回长段条件信息

2026-12-27，主控 PRF。[输入与合订](math_tools/handoffs/2026-12-15/physical-profile230/INPUT.md) · [复算](math_tools/handoffs/2026-12-15/physical-profile230/check.py) · [Lean 有限引理](math_tools/handoffs/2026-12-15/physical-profile230/Audit.lean) · [前一轮的八篇筛选](math_tools/handoffs/2026-12-15/physical-prefix229/WATCH.md)

从一批独立普通圆抽**一个有编号的中间读数**。左右墙各洗牌一次。只看这个编号的两个真实槽位在全表后验中的联合概率，除以各自槽位概率的乘积，取自然对数。所得是一个实数。无需先固定中间读数重抽许多真条件根，也不必知道两张单墙条件边缘。只需未归一的三列原权，容许各列都带任意未知的单列因子。

* [PX29–35](math_tools/handoffs/2026-12-15/physical-prefix229/README.md) 中，沿线每段都有近邻配对足以让全表认回，不能由此认定首尾在给中间之后还有关联。这里直接逼近**同一根**的首尾条件信息密度，符号保留。无论短段如何重叠，都以它们实际需要的根数为代价。
* 对任意正三列表，若 PRF4 两端的四种对数比以高概率同时不超过 \(l\)，批量在 \(1,\ldots,N\) 均匀选，且 \(e^l/N\) 小，误差也以高概率小。PRF15 的估计只用该尾概率，允许被删部分有任意大的信息值。证明在第 \(n\) 批删掉一个**完整真元组**，表的对数归一化正好退到第 \(n-1\) 批。三组标记只在证明中用。
* 在真基本表示 \(SU(2)\) Wilson 圆，有一条无需重复条件采样的实现。若每物理单位 \(k\) 格，可以取 \(\log N=o(k^3)\)，详见 §5。批量仍可能极大。所得只将普通 S1 有界残支化为一项原表检验。尚无足以排这条残支的四维上端。

## 1　试验和真实槽位

先在任意正密度 \(p(x,b,y)\) 上工作。坐标依次为左 \(X\)、锚 \(B\)、右 \(Y\)，标准概率空间上相对三边缘积 \(\mu=P_X\otimes P_B\otimes P_Y\) 的密度写成 \(h\)。先假设对数有界，容许界随格任意增长。置
\[
 h_X=E_{\mu}(h\mid X,B),\qquad h_Y=E_{\mu}(h\mid Y,B),\qquad
 J=\log h-\log h_X-\log h_Y=i_P(X:Y\mid B).                    \tag{PRF1}
\]
若另有共同资料，全程可先给它，必须使用对应的条件边缘。以下不把 \(B\) 当成全批共同资料。

第 \(n\) 批有 \(n\) 份独立三元组。锚列保留编号，左右列独立均匀乱序，记表为 \(O_n\)，第一个锚的左右真槽为 \(U,V\)。给定表的联合后验为 \(q_{ij}\)，其边缘为 \(q_{i+},q_{+j}\)。若
\[
 H_n=\frac1{(n!)^2}\sum_{\sigma,\tau}\prod_{a=1}^n h(X_{\sigma(a)},B_a,Y_{\tau(a)}),
 \qquad H_0=1,
\]
则 \(H_n\) 是表律对独立三列底的密度。记 \(H_{n-1}^{ij}\) 为删去第一个锚、左槽 \(i\)、右槽 \(j\) 后的同一量。按余子表展开，
\[
 q_{ij}=\frac{h(X_i,B_1,Y_j) H_{n-1}^{ij}}{n^2 H_n},\qquad
 \widehat J_n=\log\frac{q_{UV}}{q_{U+}q_{+V}}.                   \tag{PRF2}
\]
三个概率来自同一张联合后验表。每个槽位恰使用一次，算 \(q\) 时可将所有 \(h\) 换成 \(p\) 或 \(p\,a(x)c(b)d(y)\)，各因子须正且有限。可以不打乱直接读 \((1,1)\)，但必须按全部相对排列结算分母。也可从打乱表的真后验抽出 \((U,V)\)，联合律不变。不能把这两个槽分别独立抽出代入。重值保留编号。

### 1.1　删根的等式

在真实槽位写三个误差
\[
 R=\log\frac{n^2 q_{UV}}{h},\qquad
 R_X=\log\frac{n q_{U+}}{h_X},\qquad
 R_Y=\log\frac{n q_{+V}}{h_Y}.
\]
右端密度都在第一份真元组取值。于是
\[
 \widehat J_n-J=R-R_X-R_Y,\qquad
 E_n R=D_{n-1}-D_n,\qquad D_n=E_n\log H_n\ge0 .                \tag{PRF3}
\]
因为删掉真实根后，余表就是独立的 \(n-1\) 份再洗牌。特别把 \(n\) 从 1 到 \(N\) 平均时，第二式给出非正数。没有假设 \(D_n\) 单调。对真元组限制到一个事件并重新归一后，同一等式仍可用任意**固定**乘积底，\(D_n\) 就取对该底的 KL。只要在实得点上有正有限的分母，允许新密度在其它点为零。

## 2　只向两端收费，坏集权重任大

取一个预定真元组事件 \(G\)，\(s=P(G)>0\)。可以只在证明中给事件。取 \(A\ge1\)，要求在 \(G\) 上
\[
             h_X,\ h_Y,\ h/h_Y,\ h/h_X\ \le A .                 \tag{PRF4}
\]
不要求对 \(B\) 给 \(X,Y\) 后的密度作同样限制。这里 \(h/h_Y\) 正是 \(X\) 对另外两列的密度比，\(h/h_X\) 对应 \(Y\)。当 \(X,B\) 与 \(Y,B\) 各有一份独立的短程拷贝时，\(h\) 本身可到 \(A^2\) 量级。

### 2.1　只在证明中揭出哪些槽属于好元组

记 \(G_1\) 为第一根在 \(G\)。此后无下标的 \(E\) 还对 \(n\) 在 \(1,\ldots,N\) 上独立均匀取平均。令旁证 \(\mathcal H\) 报出三列**每个槽**所属原元组是否好，不报对应。给定 \(O_n,\mathcal H\) 的槽位后验为 \(q'\)。因 \(\mathcal H\) 已含 \(G_1\)，
\[
 E[\log(q'_{UV}/q_{UV})\mid G_1]
  = E[D(q'\Vert q)\mid G_1]\ge0 .                               \tag{PRF5}
\]
给这些标记后，好元组和坏元组分开洗牌，给好根数 \(k\) 及标记，好表是 \(k\) 份 \(P(\cdot\mid G)\) 的同一试验。仍以原来的 \(\mu\) 为每根底，密度为 \(h1_G/s\)，好表相对熵写为 \(D_k^g\)。这里 \(k\) 只在本节表示计数。PRF2–3 在各好表上成立。由 \(k\mid n,G_1\sim1+\operatorname{Bin}(n-1,s)\)，
\[
 \begin{split}
 E[R\mid G_1]
 &\le E[D_{k-1}^g-D_k^g+2\log(n/k)-\log s\mid G_1],\\
 w_k=P(k\mid G_1)
 &=\frac1N\sum_{n=k}^N {n-1\choose k-1}s^{k-1}(1-s)^{n-k}
   =\frac{P\{\operatorname{Bin}(N,s)\ge k\}}{Ns}.
                                                                  \tag{PRF6}
 \end{split}
\]
最后一式按第 \(k\) 次命中在哪一时刻分解。权 \(w_k\) 递减，故首差之和为
\[
 \sum_{k=1}^N w_k(D_{k-1}^g-D_k^g)
 =-\sum_{k=1}^{N-1}(w_k-w_{k+1})D_k^g-w_N D_N^g\le0 .
\]
又 \(E[n/k\mid n,G_1]=(1-(1-s)^n)/s\)，遂得
\[
                          E[R\mid G_1]\le -3\log s .             \tag{PRF7}
\]
此处不用好坏两部分的熵之差。若在已知 \(G_1\) 后擅将其余 \(n-1\) 根也从好律抽出，PRF6 不再是原试验的权。

### 2.2　两个顺序各拆一次

同时取以下四个数
\[
      R_X,\quad R-R_X,\qquad R_Y,\quad R-R_Y.                    \tag{PRF8}
\]
对任一数 \(T\) 及固定 \(n\)，
\[
 E_n[1_{G_1} e^{-T}]\le 1+(A-1)/n .                              \tag{PRF9}
\]
先证 \(T=R_X\)。给表先验算真实槽对，消去后验分母，左边为
\[
 E_n\sum_i\frac{h_X(X_i,B_1)}{n}\,q(G_1\mid U=i,O_n)
 \ \le\ E_n\frac1n\sum_i\min\{A,h_X(X_i,B_1)\}.
\]
在最右端，第一个真实左槽至多给 \(A/n\)；另外 \(n-1\) 个槽只各取 \(X\) 的真边缘且与 \(B_1\) 独立，故总共至多 \((n-1)/n\)。右槽同理。对 \(T=R-R_X\)，只消去 \(q_{UV}/q_{U+}\)，保留 \(q_{U+}\)：
\[
 E_n[1_{G_1} e^{-T}]
   = E_n\frac1n \sum_j
        1_G(X_U,B_1,Y_j)\frac{h(X_U,B_1,Y_j)}{h_X(X_U,B_1)}.
                                                                  \tag{PRF10}
\]
右边仍用**真实** \(U\)，其余右槽来自别的独立根，对 \(P_Y\) 的密度比积分为一。反向同理。这个分解免去在 \(n^2\) 对中先控同时撞到原两槽或同一别根的指数矩。

### 2.3　同一份实数的恢复误差

记
\[
 d_n=-\log s+\log(1+(A-1)/n),\qquad
 \Phi(x)=(1+x)\log(1+x)-x\log x,\quad\Phi(0)=0 .
\]
由递减函数的积分上和比较，
\[
 E d_n\le-\log s+\int_0^1\log(1+(A-1)/(Nt))\,dt
          =-\log s+\Phi((A-1)/N).                                \tag{PRF11}
\]
对 PRF8 每个 \(T\)，在 \(G_1\) 下有 \(E e^{-(T+d_n)}\le1\)。对任意满足 \(E e^{-Z}\le1\) 的 \(Z\)，
\[
             m_Z=EZ\ge0,\qquad E|Z|\le m_Z+\sqrt{2m_Z}.          \tag{PRF12}
\]
这是因为 \(e^{-Z}dP\) 可在外加一点补成概率，\(P\) 在该点为零；KL 为 \(m_Z\)，而 \(EZ_-\le E(e^{-Z}-1)_+\le\sqrt{m_Z/2}\)，用二元 Pinsker。依 PRF7、11，两种次序各自满足
\[
  0\le E[(R_X+d_n)+(R-R_X+d_n)\mid G_1]\le g,\qquad
  g=-5\log s+2\Phi((A-1)/N).                                     \tag{PRF13}
\]
取两组的各一个，例如 \((R-R_Y+d_n)-(R_X+d_n)=\widehat J_n-J\)。用 PRF12 和两数根式和，得
\[
 E[|\widehat J_n-J|\mid G_1]\le 2g+2\sqrt{2g},                   \tag{PRF14}
\]
\[
 \boxed{\quad P\{|\widehat J_n-J|>\eta\}
   \le 1-s+s\,\min\{1,(2g+2\sqrt{2g})/\eta\}.\quad}              \tag{PRF15}
\]
当 \(s\to1,\ A/N\to0\)，任意固定正误差的例外趋零。无须对这个比额外乘上对数。可从一批 \(N\) 个独立根取均匀前缀，也可同时算全套前缀后取预测的中位数。后一种误差概率至多右端两倍，因锚点真值在全部前缀中相同。这里中位数需要真配对的记录，不能从仅有的乱序表中直接知道哪一批是前缀。

## 3　可以预定批量，不必随机取前缀

固定 \(n\)。先考虑全部 \(k\) 份独立按好律取得的试验，\(q^g\) 为此后验，
\[
    R_k^g=\log\frac{k^2 q^g_{UV}}{h/s},\qquad
    E^g R_k^g=D_{k-1}^g-D_k^g .
\]
分两步，把密度比仍取为**原底**的 \(h_X\) 和 \(h/h_X\)。对第一步，若好律后验的左槽边缘为零，消去分母时跳过该槽。可留下的槽满足 \(h_X\le A\)。对后一项只在 \(G\) 上消后验，也有 \(h/h_X\le A\)。每个来自别根的候选对原边缘的密度至多 \(1/s\)，于是 PRF9–10 给这两步的倒数均值各至多 \(1/s+A/k\)。Jensen 及递减积分比较给
\[
 D_k^g-D_{k-1}^g\le -3\log s+2\log(1+A/k),\qquad
 D_k^g\le k[-3\log s+2\Phi(A/k)].                                \tag{PRF16}
\]
确实 \(R_k^g\) 等于上述两步的对数和再加 \(\log s\)，不能把好律的边缘当成原边缘。

对 \(1\le j\le k\)，在好表中额外指明后 \(k-j\) 个锚的完整真配对。删除后重排槽号，余试验严格等价于 \(j\) 份好表，给真实槽对的条件熵只减。因此
\[
 E^g R_k^g=2\log k-H^g_k(U,V\mid O_k)-E^g\log(h/s)
           \le E^g R_j^g+2\log(k/j) .                            \tag{PRF17}
\]
取 \(0<\theta<1\)，在 \(j=k-\lceil\theta k\rceil+1,\ldots,k\) 平均。删根式望远镜，左端点处的散度用 PRF16 和 \(\Phi\) 的凹性支付，得到
\[
 E^g R_k^g
  \le -2\log(1-\theta)+\frac{-3\log s+2\Phi(A/k)}{\theta}.          \tag{PRF18}
\]
这里 \(x\Phi(A/x)\) 在 \(x>0\) 递增，因 \(\Phi(0)=0\) 及凹性。对空表散度取零。没有用 \(D^g_k\) 的单调性。

现在回到给 \(G_1\) 的原试验。PRF5–6 的第一行在固定 \(n\) 也成立。用 \(E_n(1/k\mid G_1)\le1/(ns)\)，得到 PRF14–15 **固定批量版**，只把 \(g\) 替换成
\[
 \boxed{\quad
 g_{n,\theta}=-5\log s+2\log(1+(A-1)/n)
       -2\log(1-\theta)+\frac{-3\log s+2\Phi(A/(ns))}{\theta}.
 \quad}                                                         \tag{PRF19}
\]
当 \(s\to1,\ A/n\to0\) 时，先固定任意 \(\theta>0\) 后令 \(\theta\downarrow0\)，或取最后一项分子的平方根截到 \(1/2\)，均有误差依概率趋零。

**一张表上各根共享。** 用第 \(a\) 个锚读 \(\widehat J_n^a\)。对所有 \(n\) 个锚的例外比例，期望仍由同一右端控制；因此该比例依概率趋零。一张真表可令各读数相关。对阈值 \(v\) 及 \(\eta>0\) 固定，除去概率至多 \(\delta^{-1}\) 倍 PRF15 右端与 \(1/(2n\delta^2)\) 之和，有
\[
 P(J>v+\eta)-2\delta\ \le\
       \frac1n\#\{a:\widehat J_n^a>v\}
       \le P(J>v-\eta)+2\delta .                                 \tag{PRF20}
\]
用 Markov 控制例外比例，再对独立**原根**的两个阈值频率各用 Chebyshev。若没有保留真实排列，可在给表后把**整批排列一起**按后验抽一次，以上概率不变。也可不抽，只读
\[
 {\cal R}_n(v)=\frac1n\sum_a\sum_{i,j}q^a_{ij}\,
        1\left\{\frac{q^a_{ij}}{q^a_{i+}q^a_{+j}}> e^v\right\}.  \tag{PRF21}
\]
若有共同资料 \(Z\)，PRF20–21 的阈值频率一律按 \(P(J>v\pm\eta\mid Z)\) 计算，再平均例外概率。此时上下两个越界的平均正部各至多 PRF15 的右端加 \(1/(2\sqrt n)\)，以条件 Jensen 和原根方差即得。PRF21 不含原密度边缘也不含任何隐藏标记。

## 4　任意根数时的轮廓

还有一种用法。在有限格上任选 \(n\ge1\)，无需先给 PRF4 的 \(A\)。记 \(L=\log n\)，
\[
 a=\log(h/h_Y),\qquad b=\log(h/h_X),\qquad
 d=J,\qquad r=i(X:Y),\qquad \log h=a+b-d .
\]
令
\[
 \begin{split}
 \phi_3&=\min\{2L,L+a,L+b,L+a+b-d-r,a+b-d\},\\
 W&=\log(n^2q_{UV}),\quad
 T_a=\log(nq_{UV}/q_{+V}),\quad T_b=\log(nq_{UV}/q_{U+}).
                                                               \tag{PRF22}
 \end{split}
\]
则 \(\widehat J_n=T_a+T_b-W\)。下面的常数都与 \(p,n\) 无关。

### 4.1　整对评分逼近一根的最小价格

对 \(m=2,3\) 列的共同洗牌试验，保一列作锚。令 \(W_m\) 是锚的真实余槽元组的后验对数概率加 \((m-1)L\)，\(\phi_m\) 为 [PX11](math_tools/handoffs/2026-12-15/physical-prefix229/README.md) 的最小价格，\(b_m\) 为集分割数。记
\[
 C_m=\log b_m+(m-1)(1+(m-1)\log 2),\qquad
 T_m=C_m+(m-1)+2(\log b_m+2).
\]
有
\[
 E|W_m-\phi_m|\le T_m .                                        \tag{PRF23}
\]
确实，按 [PX13](math_tools/handoffs/2026-12-15/physical-prefix229/README.md) 给锚的每一候选元组 \(y\) 分数
\(f(y)=p(y)/\sum_\pi n^{|\pi|-1}\prod_{D\in\pi}p_D(y_D)\)。
按候选来自哪些真根分组，所有候选分数之和 \(S\) 满足 \(ES\le1\)。在真元组上
\((m-1)L+\log f\ge\phi_m-\log b_m\)。
把 \(f/S\) 当作对后验的一份猜测，其与后验的比在真实槽取值时均值为一，故 \(E(\phi_m-W_m)_+\le\log b_m+2\)。另一侧用条件熵次可加：
\[
 E W_m\le (m-1)(L-\log(n!)/n)+I(\Sigma:O_n)/n
       \le (m-1)+E\phi_m+C_m .
\]
末步是 PX12 的逐根分割上界。合并两式即得 PRF23。

### 4.2　只揭本根另一槽

有
\[
 E|T_a-\min(L,a)|,\ E|T_b-\min(L,b)|\le T_2+2(\log 2+2).
                                                               \tag{PRF24}
\]
只证左槽。若额外告知整列右对应，锚变成正确拼好的 \((B,Y)\)，左槽的后验分数满足 PRF23 的二列式。因此 \(ET_a\le E\min(L,a)+T_2\)。反向只给本根的真 \(V\)。令候选左槽的分数为 \(\min(1,(h/h_Y)(X_i,B_1,Y_V)/n)\)，总和的均值至多二，因为其余根的 \(X\) 各与本根独立。归一后再与真实 \(q_{iV}/q_{+V}\) 比较，和上一段同法，负部均值至多 \(\log2+2\)。不把给**整列**对应的后验概率逐点代替给**一个**槽位的概率。

由 PRF23–24 在同一根得到
\[
 \begin{split}
 E|\widehat J_n-(\min(L,a)+\min(L,b)-\phi_3)|
       &\le C_{\rm pr}:=T_3+2T_2+4(\log 2+2),\\
 E\left|(\widehat J_n)_+-
     [d-(a-L)_+-(b-L)_++(r-L)_+]_+\right|&\le C_{\rm pr}.
                                                               \tag{PRF25}
 \end{split}
\]
后式只用 [NCQ22–23](math_tools/handoffs/2026-12-15/physical-cutcurve230/README.md) 的五项最小值恒等式。三张独立缩放表能给另一种有限误差估计。此处只用同一后验的一张二槽表，可接 PRF15 的趋零误差。由 \(E(J)_-\le1/e\) 得单向反查
\[
 P(J>v)\le P(\widehat J_n>v-h_0)+
 P\{\max(a,b)>L\}+ C_{\rm pr}/h_0,\quad 0<h_0<v.                 \tag{PRF26}
\]
该式未要求 \(r\) 小。若只知道 \(\widehat J_n\) 的小批上端，缺少中间项时会漏掉真正的大 \(J\)。

### 4.3　两端各能认回时，槽位间的相互信息反而会消失

逐表 \(\widehat J_n\) 的后验均值是 \(I(U:V\mid O_n=o)\)。逐批有 \(0\le E_n\widehat J_n\le\log n\)。均匀前缀另有
\[
 0\le \frac1N\sum_{n=1}^N E_n\widehat J_n\le I(X:Y\mid B).
                                                               \tag{PRF27}
\]
只在第一根将 \(X,Y\mid B\) 换成条件边缘积而保留余根时，给表后 \(U,V\) 一般仍相关，不能用这次替换证明上界。针对全批相对排列 \(\sigma,\tau\)，给定正确的整列 \(B^n\)，两侧的排列和打乱列合起来可还原真 \(X^n,Y^n\)。互信息链式分解给
\[
       0\le I(\sigma:\tau\mid O_n)\le n I(X:Y\mid B).
                                                               \tag{PRF28}
\]

令左侧互信息为 \(D'_n\)，它与 PRF3 的 \(D_n\) 不同。再以 \((U,\sigma')\) 与 \((V,\tau')\) 展开这项，\(\sigma',\tau'\) 是未删各槽的相对排列。给 \(U,V,O_n\) 后只剩 \(n-1\) 份的后验，故
\[
 D'_n-D'_{n-1}=E_n\widehat J_n+
  I(U:\tau'\mid O_n,V)+I(V:\sigma'\mid O_n,U).                 \tag{PRF29}
\]
两个余项非负。对 \(n\) 求和并用 PRF28 即得 PRF27。故对**均匀前缀**，PRF15 给出独立于指数振幅的反向必要界
\[
 P(J>v+\eta)\le P(\widehat J_n>v)+\mathrm{err}_{15}(\eta)
 \le\frac{I(X:Y\mid B)+1/e}{v}+\mathrm{err}_{15}(\eta),
 \qquad v,\eta>0.
\]
负部期望在后验两边缘积下用 \(-z\log z\le1/e\) 积分。该界本身不提供 Wilson 小量。

例如 \(B\) 含两份独立均匀大字母，\(X,Y\) 各拷贝一份，同时各有额外的一对共同字母。让字母表都趋大，错拷概率趋零且一直为正。在固定 \(n\) 时，两端从各自第一份拷贝都能配回，后验 \(q_{UV},q_{U+},q_{+V}\) 全趋一；\(J\) 则由额外字母趋于正无穷。若把额外两份改成彼此独立且同边缘，\(J=0\)。这说明给定小表的后验交互值很小有两种完全不同的解释。不能把同轮 [NCQ29](math_tools/handoffs/2026-12-15/physical-cutcurve230/README.md) 的反查限制删去。

## 5　整批只取独立普通原圆

### 5.1　两端均按无条件边缘计费

用 [NIN1–2](math_tools/handoffs/2026-12-15/physical-interior225/README.md) 和 [DLG1–6](math_tools/handoffs/2026-12-15/physical-linklaw230/README.md) 的各向同性四维基本表示 \(SU(2)\) Wilson 原圆。每单位 \(u_j=2^j u_0\) 有 \(k\) 步，\(\beta\to\infty,\ \beta=O(\log k)\)，周长按 \(t,x,y,z\) 为 \((4,4,8,32)k\)。正边取概率 Haar，一张正面一次，作用 \(\beta(1-\Re U_p)\) 取四元数实部。保留所有真实时键、Gauss 投影、扇区和重数。

* \(B\) 取 \(t=0,2k,\ 0\le x\le 2k\) 两条整行上的 \(x,y,z\) 键，含四角横键，纵向 \(x\) 键止于 \(2k-1\)。
* \(X,Y\) 各取 \(x=0,2k\) 的整张墙，含全部 \(t\) 键和 \(y,z\) 横键，**四角横键已属 \(B\)，不再复制**。三组读数不交，各自独立的根来自同一种普通圆。每份三元组内部仍用真联合律。

本布局的 \(J\) 即 NIN2 的 \(J_{HT}\) 或 [PX23](math_tools/handoffs/2026-12-15/physical-prefix229/README.md) 的 \(D_{1m}\)。PRF2 的表元可取对应的完整开段积分乘同两张整墙的真实回程。开段含全部报告，回程含四角，各面按真实分摊，端片半权、交线依切分付相应权。更直接可在全部未给原键上按未归一原 Wilson 权积分。各列虽可乘独立因子，不能把依赖两个墙的回程删掉。中心平移、规范或换轴只在整张表上按相同约定使用。

有如下无条件版本。其证明用 [同轮 DLG23–27](math_tools/handoffs/2026-12-15/physical-linklaw230/README.md)，不需固定长宽的热迹上端。
\[
 \begin{split}
 I(X:B,Y)+D(P_X\Vert Q_X)&\le C k^3\beta^{-3/160},\\
 I(Y:B,X)+D(P_Y\Vert Q_Y)&\le C k^3\beta^{-3/160}.                \tag{PRF30}
 \end{split}
\]
这里 \(Q_X,Q_Y\) 各是只用**本墙私键**的确定生成律。先每个半周的各时柱报除最后一根外的所有时键。两端角点规变固定不动，沿每条开柱的内部点规在这些键上自由传递，保住 \(B,Y\) 全部原值，故此批给 \(B,Y\) 后精确为积 Haar。各柱末键按 DLG6 的全条件密度上端 \(C(1+\beta)^{3/2}\) 逐根付费，先前报告不读当前键，条件混合保上端。共 \(O(k^2)\) 根。此处连柱积混合速率也不用。

各半墙第一层内部横键再取 Haar，仍只多 \(O(k^2\log(2+\beta))\)。以后令 \(R=\lfloor\beta^{1/10}\rfloor\)，按 DLG4–26 的开横块、时高 \(R\)、法向支撑 \(\lceil\sqrt R\rceil\) 原顺序，块底总在本墙内部，起于刚付过的首层。跨块横键和未满块同样取 Haar。特别是中间两行所给的 \(x\) 键只是法向键；离墙内层用于延拓的 \(t,y,z\) 键和未读块本身不在 \(B,Y\)。法向延拓不读另一私墙。逐块条件 KL 在真原圆上平均，得到
\[
 E D(P(X\mid B,Y)\Vert Q_X)
 \le C[k^3 R^{-3/16}+(k^3/R+k^2R)\log(2+\beta)] .
\]
链式即 PRF30。这里把底层从四角移入本墙是为了让 \(Q_X\) 不依赖中间行。右墙按同一构造。若同时把四角的连续变量复制给墙和锚，PRF1 的乘积底绝对连续性就会失效。

### 5.2　随格取任一满足余量的批量

置 \(b_k=k^3\beta^{-3/160}\)，\(l>0\)，取 \(A=e^l\)，\(G\) 为 PRF4 的四个真不等式同时成立。每项都是实得的两组信息密度，均值由 PRF30 和数据处理上控，负部期望至多 \(1/e\)。故
\[
                    1-s\le(4C b_k+4/e)/l .                     \tag{PRF31}
\]
因此对**任一预定**批量 \(n_k\) 满足 \(\log n_k/b_k\to\infty\)，取 \(l=\tfrac12\log n_k\)，由 PRF19
\[
                      \widehat J_{n_k}-J\to0
                            \quad\text{依原律概率}.             \tag{PRF32}
\]
例如 \(n_k=\lceil\exp(k^3\beta^{-1/100})\rceil\)。同一结论适用于以 \(n_k\) 为上限的均匀前缀，或离线取前缀中位数。PRF32 可同时用于有限张预定布局，只需各自满足 PRF30 的几何。这里没有把对所有固定常数成立的热迹上端改成对缩短热周的一致上端。

### 5.3　星限只用固定门槛

普通 S1 标准空间 \((4,8,32)u_j\)，单位热长概率 \(p_i\) 满足 \(X_j=1/\sum_i p_i^2=O(1)\) 和 \(X_j\sum_i p_i(X_jp_i-1)^2=O(1)\)。同一原裸史、指定支撑相、共同四体积扣除，\(u_j^4P(\infty,u_j,u_j,u_j)\) 有正峰，并取 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 各指定首分量的固定正窗单片消失。物理余量、门槛、有限菜单和相容整步先定，随后晚外盒及各盒自己的充分细格，原二重限后增层，若另有长管则后置。此合取给 [NIN2](math_tools/handoffs/2026-12-15/physical-interior225/README.md) 的 \(\liminf_*P(J>v)\ge p_0=p_{\rm vis}(4)>0\)，每个固定实数 \(v\)；只用真首根时可取 \(1/K_x(4)\)。转换为
\[
       \forall v\in\mathbb R,\ \eta>0,\qquad
       P\{{\cal R}_{n_k}(v)\ge p_0-\eta\}\longrightarrow1 .
                                                                  \tag{PRF33}
\]
在 \(v+1\) 使用必要条件，PRF21 的越界正部以误差容限 1 处理。这里随格批量只为逼近原固定阈值的指标，未把 \(v\) 取成随 \(n_k\) 增长的门槛。反过来，给定一个固定 \(v\) 和 \(\eta>0\)，只要此合取上能使左边概率在一个共同子列不趋一，便排掉它。以下给 PRF33 的三维缩放版。

## 6　无须枚举排列

本节将前面删整根与 [NCQ9–11](math_tools/handoffs/2026-12-15/physical-cutcurve230/README.md) 的分数配对合用。**输出用一张 \(n^3\) 格的缩放表**，免去 \((n!)^2\) 个排列求和，也免去三个不同的二列试验。输入仍是每一候选的联合权。计算这些权本身可能比缩放难得多。

三维格 \(v=(i,a,j)\) 指左槽、锚槽、右槽。令 \(Q_v>0\) 为 \(h_v\) 乘三个单槽因子后使每个槽的总和等于一的唯一表。令 \(P_v=q^a_{ij}\) 为真联合后验的单根表，三轴同样平衡。两表总和均为 \(n\)。近似表 \(B_v>0\) 也可由原权乘单槽因子得到，只须每个锚槽总和为一。在本节 \(B_v\) 是一个数，与中间列 \(B\) 分开。给任何三轴平衡非负表 \(H\)，记
\[
 \mathcal E=\frac1n\sum_v H_v\log(H_v/B_v),\qquad
 \mathcal L= E\,\frac1n\sum_v P_v\log(P_v/B_v).
\]
精确缩放可用 \(B_v=H_v=Q_v\)。若提前停止，可用 NCQ11a 作 \(H\) 算出非负残差 \(\mathcal E\)。\(B_v\) 只能读乱序表与独立种子；\(H\) 作为证明见证可以更强。以后求一根的平均取均匀真根 \(i\)，或保证算法在按任一列重编号时等变。

### 6.1　碰撞收费和一句配平恒等式

分析时还原真实编号，记 \(Y^i\) 为第 \(i\) 个完整三元组，\(h_S\) 为列集 \(S\) 的联合对单列乘积的密度。令
\[
 S_i(v)=\{\ell:v_\ell=i\},\qquad
 \alpha(v)=\{S_i(v)\ne\varnothing\},\qquad
 \lambda_{iS}=\sum_{v:S_i(v)=S}H_v,\quad S\ne\varnothing .
\]
\(\alpha\) 表示所有非空组构成的分割，\(\sum_{S\ni \ell}\lambda_{iS}=1\)。对 \(0<z\le1\)，\(L'=\log(nz)\)，取
\[
 f_v=\frac{h_v n^{1-|\alpha(v)|}z^{3-|\alpha(v)|}}
              {\prod_{S_i(v)\ne\varnothing}h_{S_i(v)}(Y^i)} .
\]
按产生候选的独立原根积分，分母与真积分底消去，故 \(E\sum_v f_v/n\le1+3z+z^2\)。以 \(G_i=\log(n^2 B_{i^3}/h(Y^i))\) 记缩放误差。逐样本有
\[
 \begin{split}
 \frac1n\sum_iG_i
 ={}&\frac1n\sum_v H_v\log(H_v/f_v)-\mathcal E\\
 &+\frac1n\sum_{i,S}\lambda_{iS}
             \big[(|S|-1)L'-\log h_S(Y^i)\big].                  \tag{PRF34}
 \end{split}
\]
这是因为 \(\log(B_v/h_v)\) 是单槽之和，按任何平衡表求和都一样。第一项用对数和及 Jensen 从下估到 \(-\log(1+3z+z^2)\)，不把 \(f\) 当成概率。另一方面，给乱序表后真实配对服从后验，故
\[
                   \mathcal L=ER-E_iG_i .                       \tag{PRF35}
\]

### 6.2　三列分数配对的额外一项

把 \(\log h_S-L'\) 在三个二元组上记为 \(c_{12},c_{13},c_{23}\)，整组写 \(c_*=\log h-2L'\)。令
\[
 B_*(L')=\max(0,c_{12},c_{13},c_{23},c_*),\qquad
 B_f(L')=\max\{B_*(L'),(c_{12}+c_{13}+c_{23})/2\}.
\]
PRF34 最后一行逐根至少为 \(-B_f(L')\)。把给整组的系数先提出，其余二元权在三角形上满足各点入射权至多一。其极点只有空集、一条满边或三边各半。可直接验证：有一边为零时余下两者之和至多一，全正时极点要求三个约束都紧。单列用余权补足。三槽对应的实际 \(n^3\) 表本身未必有整分解。

记 \(D_-=\max_{i,j,k\ {\rm 互异}}[-i(Y_i:Y_j\mid Y_k)]_+\)，此式下标指同一根的列。对两条有公共顶点的边，
\[
         c_{ik}+c_{jk}\le c_*+D_- .
\]
取两条最大边，第三条不超过 \(B_*\)，故
\[
 0\le B_f(L')-B_*(L')\le D_-/2,\quad P(D_->t)\le3e^{-t},
 \qquad B_*(L)=\log h-\phi_3(L).                                \tag{PRF36}
\]
只在三列上用这个极点表。高阶空间的分数覆盖不直接套这张清单。

### 6.3　缩放表逼近真实槽位后验

给 PRF4 的 \(G,A,s\)，设 \(1\le A<n\)。取 \(z=\sqrt{A/n}\)，故 \(nz=A/z\)。将 \(G\) 再交 \(\{h_{XY}\le A/z\}\)，其中 \(h_{XY}=dp_{XY}/d(P_XP_Y)\)。所得 \(G'\) 的概率 \(s'\ge s-z\)。PRF38 中先取 \(s'>0\)；若为零，不用好根的估计，将好集一项置零即可。确实 \(G\) 内 \(h\le A h_X\)，积去 \(B\) 时 \(\int h_X\,dP_B=1\)，而 \(h_{XY}\) 的积底均值为一。在 \(G'\) 上三对的密度都至多 \(nz\)，且 \(h\le A^2\)，故 \(B_f(L')=B_*(L)=0\)。

设 \(\delta=1-s'\)，\(\psi_C(\delta)=\delta[1+\log(C/\delta)]\)，在零处取零。坏集上的正误差用指数尾，而非 \(E[1_{(G')^c}\log h]\)。为此对 PX11 的每个 \(j\) 块分割，\(j=2,3\)，按 [NCQ7–8](math_tools/handoffs/2026-12-15/physical-cutcurve230/README.md) 取后验表 \(P_v\) 作每个锚的猜测，给出
\[
                 P(W-\phi_3>t)\le(15/\log2)e^{-t/3}.            \tag{PRF37}
\]
直接证明：对任取 \(a\) 份真根，换成这些根各块独立的密度，给齐块内对应及其余根的匹配。剩余 \((a!)^{j-1}\) 种配对等概率。给每个锚槽的候选概率和为一，去掉全体单射约束只增乘积和。故 \(V_i=n^{j-1}P_{i^3}\exp(-J_\pi(Y^i))\) 的指定 \(a\) 项积均值至多 \(n^{a(j-1)}/(a!)^{j-1}\)。于是 \(E\prod_i(1+e^{-t}V_i)\le \exp(jn e^{-t/j})\)，取对数 Jensen 再除以 \(n\log2\) 给出单分割尾。完整块项恒无正误差。这里仅在证明中还原真根，猜测只能由打乱表形成。

令 \(C=15/\log2\)，\(u_\theta=-2\log(1-\theta)+[-3\log s'+2\Phi(A/(ns'))]/\theta\)。PRF5–7、18 在固定 \(n\) 和 \(G'\) 上给 \(E[R\mid G'_1]\le-3\log s'+u_\theta\)。坏根则逐点满足
\[
 R+B_f(L')\le (W-\phi_3)_++ D_-/2+2\log(1/z).
\]
因根上 \(R=W-\log h\)，真正可能很大的量 \(\log h-\phi_3\) 已经相消。对概率 \(\delta\) 的集上尾积分，再用 PRF34–37，有
\[
 \boxed{\quad
 \mathcal L\le E\mathcal E+\log(1+3z+z^2)+s'(-3\log s'+u_\theta)
       +3\psi_C(\delta)+\tfrac12\psi_3(\delta)+2\delta\log(1/z).
 \quad}                                                        \tag{PRF38}
\]
若 \(\delta\) 降得特别慢，最后一项应另选 \(z\)。PRF34–38 对任意
\(\sqrt{A/n}\le z<1\) 仍成立，只须在 \(G'\) 中取 \(h_{XY}\le nz\)，此时 \(\delta\le1-s+A/(nz)\)。例如
\(z=\max\{\sqrt{A/n},1-s\}\)
使 \(\delta\le2z\)。从而
\[
     s\to1,\ A/n\to0,\ E\mathcal E\to0
           \quad\Longrightarrow\quad \mathcal L\to0 .           \tag{PRF39}
\]

令 \(J_n^{\rm sc}=\log[B_{UaV}/(B_{Ua+}B_{+aV})]\)，在均匀锚 \(a\) 的两个真槽上算。对每个锚，\(P,B\) 各是概率分布，对数比的均值是该行 KL，行列边缘按数据处理只减。PRF12 与 Jensen 给
\[
                  E|J_n^{\rm sc}-\widehat J_n|
                   \le 3(\mathcal L+\sqrt{2\mathcal L}).         \tag{PRF40}
\]
PRF21 以 \(B\) 作权时，从真 \(P\) 改到 \(B\) 的平均 TV 另至多 \(\sqrt{\mathcal L/2}\)。故只需这张三维表即可得到 PRF32–33。它**不要求**缩放表能由一份排列律生成；中间只比较了各锚的两槽边缘。

### 6.4　有限步的误差与原权精度

给近似正表元 \(\widetilde K_v\)，假定对某些单槽因子 \(a_{\ell,j}>0\)
\[
 \left|\log\frac{\widetilde K_v}{h_v\prod_{\ell=1}^3 a_{\ell,v_\ell}}\right|
       \le\varepsilon \quad\text{所有 }v .                     \tag{PRF41}
\]
用 \(\widetilde K\) 缩放到每个锚和一，只需在 PRF38 多付 \(2\varepsilon\)。PRF34 平衡只用于消去单槽项；本来真对角均值与 \(H/n\) 平均的误差各至多 \(\varepsilon\)。对随机近似规则，可在逐表恒等式上直接支付**实际最大误差的期望**，或对每张表用满足 PRF41 的确定后备值。不能把已知对少数原格的精度当成全表精度。

可给出一个粗的迭代上限。令 \(\omega=\operatorname{osc}\log\widetilde K\)，从原表开始逐轴按槽和相除。任何时刻各轴自己的累计因子最大最小比至多 \(e^\omega\)，因为更新即以其它两轴加权行和的倒数重置该轴。平衡过一轴后全表和为 \(n\)，故每格至少 \(e^{-4\omega}/n^2\)。按 NCQ11a 的每次精确修补得 \(T\le B\)，各槽补缺 \(H=T+(H-T)\)，缺额质量比为 \(d=1-\sum_v T_v/n\in[0,1]\)，即 NCQ11a 中未归一缺额除以 \(n\)。逐格 \(H_v\le1\)，故
\[
 \begin{split}
   H_v\log(H_v/B_v)
     &\le (H_v-B_v)_+(1+4\omega+2\log n),                       \tag{PRF42}\\
   \mathcal E &\le d(1+4\omega+2\log n).                        \tag{PRF43}
 \end{split}
\]
第一行对 \(t\log t\) 用区间 \([1,e^{4\omega}n^2]\) 上的导数上端，\(t<1\) 时左端非正；第二行用 \(T\le B\)。

给 \(0<\delta<1\)，在一整轮依次平衡三轴、最后平衡锚轴后的时刻验 \(d\)。从第一次平衡后总和为 \(n\) 的表开始计算。令 \(v_j\) 为第 \(j\) 轴平衡前槽和除以 \(n\) 后与均匀律的 TV。前向一步改变归一化表的 TV 恰为 \(v_j\)，该轴在本轮结束时欠额至多其后两步的 TV 之和。由 NCQ11a，
\(d\le v_2+2v_3\)。一次平衡使 \(D(Q/n\Vert B/n)\) 减少至少 \(2v_j^2\)。因此每轮若 \(d>\delta\)，至少减 \(2\delta^2/5\)。初次平衡一轴后，由 \(Q_v\le1\) 和上述下界，初值至多 \(4\omega+2\log n\)。做至多
\[
               1+\left\lfloor\frac{5(4\omega+2\log n)}
                                      {2\delta^2}\right\rfloor    \tag{PRF44}
\]
个整轮，必有一次 \(d\le\delta\)。每轮 \(O(n^3)\) 次实算术。取 \(\delta=o(1)/(1+4\omega+2\log n)\)，精度和迭代成本均有显式界。以上是实数运算界，未把每步舍入视为零成本。

### 6.5　原格积分还要多少钱

可用一个有限的确定性实现来量化剩余瓶颈。令 \(m_p=O(k^4)\) 为全圆面数。给 \(0<\varepsilon\le1\)，取
\[
 D+1\ge \max\{4e\beta,\ \log_2(2m_p/\varepsilon)\}.
\]
每面去掉公共 \(e^{-2\beta}\)，以 \(\sum_{j=0}^D[\beta(1+\Re U_p)]^j/j!\) 替 \(e^{\beta(1+\Re U_p)}\)。一面相对漏量为均数至多 \(2\beta\) 的 Poisson 上尾，按指数矩至多 \((2e\beta/(D+1))^{D+1}\)。整乘积的对数失真至多 \(\varepsilon\)，逐点正，故对**每一个**三列组合的未知原边积分同样成立。每根未知键四元数总次至多 \(6D\)。用 \(z=(\sqrt p\,e^{i\theta},\sqrt{1-p}\,e^{i\varphi})\)，三球 Haar 即均匀 \(dp\) 和两个独立角均匀。每角 \(6D+1\) 点先消非零频，剩 \(p\) 的次数至多 \(3D\)，再用 \(3D+1\) 点 Gauss 即足，都是正权。由此 \(\omega\le2\beta m_p+2\varepsilon\)。

沿 \(z\) 空间轴分层，状态取一层全部横键及出向键，未给键各有 \(O((D+1)^3)\) 个值。一个面只看一层或相邻两层。用闭迹逐层收缩，每个表元在
\[
              \operatorname{poly}(k,D)\,
                       \exp\{Ck^3\log(D+2)\}                    \tag{PRF45}
\]
次实算术内可得，此处网格节点与权重预给。只用四则运算也可把每根键的状态换成四元数四个次数，至多 \((6D+1)^4\) 种。单项式任一次数为奇即积分为零，四个次数为 \(2r_j\) 时积分为 \(\prod_j(1/2)_{r_j}/(2)_{\sum_jr_j}\)，括号是上升阶乘。这由四维独立标准高斯分离半径直接得到。每跨层展开相邻面因子，以相同量级的状态数积去旧层，仍满足 PRF45。保持首尾闭合，没有把一个开段范数替代原圆。取 \(\varepsilon=1/k\)，则 \(D=O(\log k)\)，PRF45 对数为 \(O(k^3\log\log k)\)。汇总 \(n^3\) 个表元和 PRF44 时，选 §5.2 的例子，缩放部分对数为 \(o(k^3)\)，**本实现的主成本仍是积分**。PRF45 未收取得独立普通圆根的代价。该有限算法不构成可行的生产规模建议。

## 7　同一批还能检验什么

### 7.1　把四个误差一次支付

PRF14–15 可加强。写 \(\Delta=\widehat J_n-J\)。按两次配对恒等式
\[
 \frac14\sum_{T\ {\rm in\ PRF8}}e^{-T-d_n}
    = e^{-R/2-d_n}\cosh(\Delta/2)\cosh((R_X-R_Y)/2).
\]
PRF9 和对数 Jensen 给
\[
 E[\log\cosh(\Delta/2)+\log\cosh((R_X-R_Y)/2)\mid G_1]\le g/2 .
                                                               \tag{PRF46}
\]
因而 PRF15 中括号内误差项可用 \(g/[2\log\cosh(\eta/2)]\)，固定批量取 PRF19 的 \(g_{n,\theta}\)。这保留了两种次序的共同偏差相消。审计还要看三项分别收敛时，PRF12–13 给 PRF8 中各项的条件一阶绝对矩至多 \(g+\sqrt{2g}+E d_n\)。

### 7.2　一次表估计所有批量的理论曲线

在 \(N\) 份上置 \(L_0=\log N,\ c=i(B:XY)\)。为对称写法，真槽还原为 \((1,1,1)\)。用这张表取
\[
 T_c=\log\frac{N q^1_{11}}{\sum_a q^a_{11}}.
\]
分母是左、右两槽被配成一对的后验概率。换锚即得 PRF24 的同界。定义
\[
 \begin{split}
 \Psi(l)&=\min(l,a)+\min(l,b)-\min(2l,\log h,l+\min(a,b,c)),\\
 \widetilde\Psi(l)&=\min(l,T_a)+\min(l,T_b)
                 -\min(2l,W,l+\min(T_a,T_b,T_c)).
                                                               \tag{PRF47}
 \end{split}
\]
所有带后验的输入只从这一张表取。对 \(0\le l\le L_0\)，第一式的四个输入可无损换成
\(\min(L_0,a),\min(L_0,b),\min(L_0,c),\phi_3(L_0)\)。
确实新添的 \(2L_0,L_0+\min(a,b,c)\) 和 \(l+L_0\) 都不减小已有最小值。设 \(M\) 是对应四个读数误差的最大值，则
\[
       \sup_{0\le l\le L_0}|\widetilde\Psi(l)-\Psi(l)|\le3M,
       \qquad\widetilde\Psi(L_0)=\widehat J_N .                 \tag{PRF48}
\]
后式因 \(W\le2L_0,\ W\le L_0+\min(T_a,T_b,T_c)\)，各 \(T\le L_0\)。由 PRF23–24，\(EM\) 有绝对上端。误差界同时成立所指是**同一根的理论曲线**，不表示在每个前缀上重算的随机读数之间也有这样的小误差。

在原 Wilson 布局，对所有 \(l\ge0\) 还有趋零版本：
\[
                 \sup_{l\ge0}|\widetilde\Psi(l)-\Psi(l)|
                   \ \longrightarrow\ 0
                  \qquad\text{依概率},                          \tag{PRF49}
\]
这里 \(\log N/b_k\to\infty\)。因为 \(I(B:X,Y)\le I(X:B,Y)+I(Y:X,B)\)，三种换锚的 PRF31 均成立。对 PRF8 各项用 PRF46 后的绝对矩界，\(W-\log h,T_a-a,T_b-b,T_c-c\) 同时依概率趋零。再用最小值的 Lipschitz 性，本次连 \(l\le L_0\) 都无需假设。换锚的三张后验是同一联合表的转置，PRF38–40 的比较也只需一次。单槽边缘在三轴都归一的精确 \(Q\) 可直接同用；数值近似在只平衡锚轴时，换锚要再按该轴槽和归一，KL 链式只会少收新锚边缘的 KL。

### 7.3　适用边界

1. 本轮在有界 S1 残支上，把“给齐两行后的两墙信息逃逸”转成未钉独立原圆的三列缩放检验。给任一指定 \(v\)，只须把 PRF33 或其缩放版的成功概率在同一合取上压到严格小于一。PRF30 排除了按墙格数保持正信息密度的具体传递方式。两者都没有证明全墙上尾紧。无界 \(X_j\) 的另一分支不在这里。
2. 删根、分割、缩放本身在紧致 \(U(1)\) 和三色 Maxwell 上仍可用，不能以之排除无隙。PRF30 用真实单面权和三球六钉，紫外方差小仍不够。自由纵模 \(2\pi/x\) 在方盒 \(x=Y\) 乘 \(Y\) 得 \(2\pi\)，固定 \(Y\) 令 \(x\to\infty\) 时趋零。这里固定长宽与后置长管从未交换。
3. 正表几何不区别四维伴随 Banks–Zaks 或热边界 \(\mathcal N=4\) 共形例。它们不具备本文原纯 Wilson 的单边六面密度，但这尚未给出原作用的大距优势。固定物理厚度 \(Z_c=1/T_c\) 的三维 Ising 解禁闭点不沿本文增长形状，不能被有限格上的信息界排除。辅助随机化只在槽位上进行，无物理时间解释。
4. 若在面积上有上端 \(I(X:B,Y)+I(Y:B,X)\le Ck^2\)，同一证明只需 \(\log N/k^2\to\infty\)。此推论是条件式。即使有此面积界，仍未给出原物理门槛所需的常数级反向估计。

[独立程序](math_tools/handoffs/2026-12-15/physical-profile230/check.py) 分别核算两次删根、两种预定批量、四项逆矩、全轮廓、表缩放与完全积分的小型对照。[Lean 文件](math_tools/handoffs/2026-12-15/physical-profile230/Audit.lean) 只验证列名所指的代数、有限和与标量推论，不含原作用的连续积分和物理提取。
