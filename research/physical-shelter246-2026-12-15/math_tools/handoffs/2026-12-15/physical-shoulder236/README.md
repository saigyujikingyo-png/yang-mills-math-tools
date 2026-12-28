# 第 236 轮　穿过两段已知行的编号与回返率

2026-12-27，诺特，式号 NSD。[有限复算](check.py) · [Lean 引理](Audit.lean) · [真小框 MTX](../physical-mouth234/README.md) · [随机候选端 TB](../physical-tube194/README.md) · [交面上端 DAL](../physical-arealaw231/README.md)

给一行原键上的两段 \(A\)，中间缺口为 \(G\)，小框外壳为 \(S\)。先给远时间带 \(T\)，这一步只花两段空弧的普通迹。再从两侧沿 \(x\) 同时向缺口走。给定 \(B=(A,T)\)，独立抽 \(n\) 份剩余外场，公平地用其中一份补全框内，藏起编号。给缺口后按真实后验重抽编号，认回原编号的概率记作 \(a_{n,G}\)，包括对整张候选表的平均。

* **平均费用。** 记 \(E\) 为剩余外场，\(I'=I(E:G\mid B)\)。只用固定正长普通迹上端就有 \(0\le I(G:S\mid A)-I'\le C_{\rm gap}\)。在每个有限格，
\[
 \boxed{\quad I'\ \le\ {\cal M}_G
   :=\sum_{n=2}^{\infty}\frac{a_{n,G}-1/n}{n-1}
       \ \le\ I'+\gamma_{\rm E} .\quad}                         \tag{NSD1}
\]
这里 \(\gamma_{\rm E}=0.57721\ldots\) 是欧拉常数，两端常数在一般正通道上都最优。在 [DAL9–22](../physical-arealaw231/README.md) 的原历史输入下，取到 \(\log n=O(k^2 L_k)\) 就只漏 \(o(1)\)，\(L_k\) 为对数的固定次幂。§3 还给一份真场上可读的随机截断。
* **实得标记。** 在二行表上用号 \(+1,-1\)。固定表后原号与回返号的相关记作 \(\rho\)，两行中有标记记作 \(H_\cup\)。记 \(L=i(G:S\mid A)\)。在固定正长普通迹有界时，
\[
 \boxed{\quad
 \big[\ \forall b_0\ {\rm fixed},\
    P(H_\epsilon=1,L\le b_0)=o_{\rm v}(1)\ \big]
 \quad\Longleftrightarrow\quad
 {\mathbb E}[H_\cup(1-\rho)]=o_{\rm v}(1).\quad}                 \tag{NSD2}
\]
[MTX6](../physical-mouth234/README.md) 给左边。这里的逆向界允许低分事件只落在标记的一小块上。§2 给显式平方下端。
* **时间读法。** 令指针沿两肩作惰性随机游走，向内删一层，向外按真条件补回一层。在缺口末端给两种重抽概率。取相同源、同一时长 \(h\asymp k^2\)，在候选表 \(\mathcal C\) 内两次平稳相关之差**精确**等于
\[
                 c\, (a_{n,G}(\mathcal C)-1/n),\qquad c\asymp1.             \tag{NSD3}
\]
这里用表内的认回率，表平均后再得 NSD1 的分子乘 \(c\)。系数只由一维游走算出，二行符号源对应 \(c\rho\)。两链各自都有 \(\asymp k^{-2}\) 的隙。§4 说明如何只读一次越过末端又回到肩上的路径。每步所用条件核包含整段真实积分，这笔计算量没有估小。
* **还差的上端。** §5 在原场整色热浴上把肩长平均的能量从 \(O(k^2 L_k)\) 压到 \(O(L_k)\)。这一消去作用于能量，缺口上的平方信号仍须控制。§6 的正表说明，单靠未钉传递的迹、交面大小和连续两肩，缺口可以保住整笔 \(k^2\) 信息。本稿没有得到同史 Wilson 的 \(O(1)\) 上端。

## 1　从完整小框到两个同步向内的截面

### 1.1　原律、取限和远时间带

沿用 [MTX §1](../physical-mouth234/README.md)。四维普通周期 \((t,x,y,z)=(4,4,8,32)k\)，基本表示 \(SU(2)\)，正键用概率 Haar，反向取逆。正面各计一次，面权 \(\exp[-\beta(1-\Re U_p)]\)，实部为实半迹。保留真时键、点规、全 Gauss 正迹、动量、通量及重数、指定支撑相、同一裸史及共同四体积扣除。用同一 Selected 与 Poetry、\(k=u_jd_N\) 的相容取整、\(u_j=2^ju_0\)、\(\beta\to\infty,\ \beta=O(\log k)\)。先定有限物理菜单、几何余量、阈值及取整，在充分晚的外盒上各取充分细的原格，原细格限、外盒限、最后增加物理层，辅助长管在这些限之后。\(o_{\rm v}(1)\) 表取星上限后再令标记截断 \(\epsilon\downarrow0\)。

需用 MTX6 时，同一提取上普通 S1 标准空间 \((4,8,32)u_j\) 的单位热长全谱概率 \(p_i\) 满足 \(X_j=(\sum p_i^2)^{-1}=O(1)\)、\(X_j\sum p_i(X_jp_i-1)^2=O(1)\)，另有 \(u_j^4P(\infty,u_j,u_j,u_j)\) 正峰及指定首分量内 [BU28](../physical-bulk201/README.md) 的开窗消失。\(H=H_\epsilon\) 用 [WLV3](../physical-walls233/README.md) 同一真根上 \(x=0\) 墙的非零标记之并，极限质量 \(p_{\rm vis}(4)>0\)。标记按原 \(x\) 传递定义，不能从候选表重新指定。有限表恒等式均独立于这组物理合取。

取 \(0<a<b<2k\)，三段长度除以 \(k\) 有固定正下端。\(d/k\) 固定充分小，\(p=a-d,\ q=b+d\)，边界留至少两格余量，绕满 \(y,z\)。在 \(t=0\)，取 \(G\) 为 \(a<x<b\) 的 \(y,z\) 正键及 \(a\le x<b\) 的 \(x\) 正键。\(K\) 是起点在 \(p\le x\le q,\ |t|\le d\) 的全部正键，\(A\) 是 \(K\) 内这行其余 \(x,y,z\) 正键，含起点 \(x=q\) 的正 \(x\) 键。\(S\) 是所有与 \(K\) 共面的区外正键。以下 \(B\) 只指本稿的公共读数，不沿用 WLV 的两行记号。令
\[
 T=\{\text{起点 } |t|>d\text{ 的全部正键}\},\qquad
 E=K^c\setminus T,\qquad B=(A,T),\qquad L'=i(G:E\mid B).
\]
键集也代表其读数。\(P\) 为普通短圆真律，\(i\) 是真条件密度比的自然对数，\(I=\mathbb E i\)。给 \(A,S\) 后 \(K\setminus A\) 和其余区外条件独立。故在**同一份场**上
\[
 \begin{split}
 L&=L_T+L',\qquad L_T=i(G:T\mid A),\\
 0\le\mathbb E L_T
 &\le I(G,A:T)\le \log(Z_{g_1}^{(t)} Z_{g_2}^{(t)}/Z_{4k}^{(t)})
        =:C_{\rm gap}.
 \end{split}                                                     \tag{NSD4}
\]
沿 \(t\) 在两面各留 \(g_i\asymp d/2\) 的空弧，\(Z\) 为普通首根归一迹，见 [NSR3](../physical-sources226/README.md)、[CL9](../physical-closure220/README.md)。用到固定正长迹的地方取其同史上端 \(C_{\rm gap}=O(1)\)。这一步在给 \(T\) 之前做。[NSY §1](../physical-synergy227/README.md) 已用同类远带处理整行。

任一真信息密度 \(J\) 有 \(P(J\le-v)\le e^{-v}\)，由在真律下积 \(e^{-J}\) 得到。故 \(\mathbb E(L_T)_+\le C_{\rm gap}+1\)。对于 \(v>0\)，
\[
 \begin{split}
 P(H,L'\le b_0)&\le P(H,L\le b_0+v)+(C_{\rm gap}+1)/v,\\
 P(H,L\le b_0)&\le P(H,L'\le b_0+v)+e^{-v}.
 \end{split}                                                     \tag{NSD5}
\]
先在固定 \(v\) 下取标记限，再增 \(v\)。这就能在 NSD2 互换 \(L,L'\)。

### 1.2　先抽候选表，再抽一份内场

给实得 \(B\)，按 \(P(dE\mid B)\) 独立抽 \(E_1,\ldots,E_n\)，记 \(\mathcal C=(B,E_1,\ldots,E_n)\)。另取公平编号 \(\sigma\)，只用 \(E_\sigma\) 抽一份内场 \(u\) 即 \(K\setminus A\)。\(H_j=H(B,E_j)\) 可读，因为 \(x=0\) 墙已在区外。候选表按未筛选的真律抽，最后才乘标记。固定表时
\[
 P_{\mathcal C}(\sigma=j,du)=\frac1n\,\frac{w_j(u)}{Z_j}\,du,\qquad
 w_j=\prod_{f:\ f\cap(K\setminus A)\ne\varnothing}
             e^{-\beta(1-\Re U_f)},\qquad Z_j=\int w_j(u)\,du .    \tag{NSD6}
\]
\(du\) 是概率积 Haar，面在 \((B,E_j,u)\) 求值。每个 \(Z_j\) 都要保留。直接把 \(w_j\) 当联合权会把编号先验改成正比于 \(Z_j\)。平摊表与编号后 \((B,E_\sigma,u)\) 恰是原律，给表后 \(G\) 的边缘则是 \(n\) 行条件律的等权混合。

用 \(V_0=\sigma,\ V_D=G,\ D=d+1\)。在 \(0\le i<d\) 令 \(V_{i+1}\) 为两墙 \(x=p+i,q-i\) 上起点 \(|t|\le d\) 的私有 \(t,y,z\) 正键。固定表后有真非齐次链
\[
                    V_0\longrightarrow V_1\longrightarrow
                    \cdots\longrightarrow V_d\longrightarrow G . \tag{NSD7}
\]
在任一对这些墙上给足切向键。跨相邻 \(x\) 层的面只涉及该两层的切向键和两层间的纵键。左墙向右出的纵键在内，右墙向右出的在外。已知 \(A,T\) 后，无面同时触及两墙严格内外的活动键。特别，外端 \(x=q\) 的私有正 \(x\) 键和 \(x=p-1\) 处的外键都留在入口一侧。每个段内积分包含自己的纵键，墙面只计一次。所得入口因子依赖编号，后面各段均相同，最后一段包含缺口和中心余场的联合积分。把终段权向外积成 \(h_i\)，相邻正核写为
\[
             \frac{D_i(y,z)h_{i+1}(z)}{h_i(y)}\,dz,\qquad
              h_i(y)=\int D_i(y,z)h_{i+1}(z)\,dz .                \tag{NSD8}
\]
终端取 \(h_D=1\)，入口归一依 NSD6，反向核由固定表的实际边缘作 Bayes 反转。两墙是一个联合状态。逐段有正密度，不能据此给任一钉住的行指定自伴谱。这个构造沿用 [TB3、9](../physical-tube194/README.md) 的真实端表，在本题先用 NSD4 去掉远时间带的费用。

## 2　标记能否通过两肩

以下 \(O=V_i,\ 1\le i\le D\)，也可取任一内场报告。给 \(B\) 记 \(\mu=P_{O\mid B}\)，\(\ell_j(o)=p(o\mid B,E_j)/p(o\mid B)\)。固定表时后验为 \(\ell_j/\sum_l\ell_l\)。从编号到 \(O\) 再重抽编号的核及认回率为
\[
 K_{jl}^{O}=\int\frac{\ell_j\ell_l}{\sum_b\ell_b}\,d\mu,\qquad
 a_{n,O}(\mathcal C)=\frac1n\operatorname{Tr}K^O,\qquad
 a_{n,O}=\mathbb E_{\rm tab}a_{n,O}(\mathcal C).             \tag{NSD9}
\]
\(K^O\) 对称、逐项严格正、保常、半正定，固定格上常数根简单。用 \(b(\sigma)=e_\sigma-\mathbf1/n\) 及 \(f_i=\mathbb E_{\mathcal C}[b(\sigma)\mid V_i]\)，其中条件期望按固定表内律，以下用 \(\langle\ ,\ \rangle_{\mathcal C}\) 指此内积。表外平均另写 \(\mathbb E_{\rm tab}\)。由后验平方及 NSD7，
\[
 \begin{split}
 \|f_i\|_{\mathcal C}^2&=a_{n,V_i}(\mathcal C)-1/n,\\
 \mathbb E_{\mathcal C}[f_i\mid V_j,\ldots,V_D]&=f_j,\qquad
 \|f_i-f_j\|_{\mathcal C}^2=\|f_i\|_{\mathcal C}^2-\|f_j\|_{\mathcal C}^2,
                 \quad 0\le i\le j\le D .
 \end{split}                                                     \tag{NSD10}
\]
首行 \(i=0\) 取 \(a_{n,V_0}=1\)。后验是给**整条后缀**的条件期望，故能沿所有切口望远镜求和。给两个不同候选数时各自用自己的表。

### 2.1　二行的逆向界

取 \(O=G,\ n=2\)，\(\xi(1)=1,\ \xi(2)=-1\)，\(\sigma'\) 为回返号。按 [TB15](../physical-tube194/README.md)，
\[
 \rho=\mathbb E_{\mathcal C}[\xi(\sigma)\xi(\sigma')]
     =2a_{2,G}(\mathcal C)-1
     =1-2\int\frac{\ell_1\ell_2}{\ell_1+\ell_2}\,d\mu .
\]
对任意实数 \(b_0,v\)，
\[
 \boxed{\quad e^{-b_0}P(H,L'\le b_0)^2
 \ \le\ \mathbb E_{\rm tab}[H_1(1-\rho)]
 \ \le\ 2\{P(H,L'\le v)+e^{-v}\} .\quad}                       \tag{NSD11}
\]
左端把被积式限制到两行同时有标记且 \(\ell_j\le e^{b_0}\)。此时 \(2/(\ell_1+\ell_2)\ge e^{-b_0}\)。在 \(P_B(dB)\mu(do)\) 上先按**两份先验**独立积分，得到
\[
 e^{-b_0}\mathbb E_{B,o}
    \left(\int 1_{\{H(B,e)=1,\ \ell_e(o)\le e^{b_0}\}}
                  \ell_e(o)\,P(de\mid B)\right)^2 .
\]
再用 Jensen 即得。右端以第一行为真，错误后验为 \(\ell_2/(\ell_1+\ell_2)\)。在 \(\ell_1>e^v\) 时，这个数至多 \(e^{-v}\ell_2\)，给真行和 \(G\) 后第二行仍按先验，\(\ell_2\) 的均值为一。两端都需要按原先验平均，不能用于任意指定的两行。

令 \(H_\cup=\max(H_1,H_2)\)。换成并集时 NSD11 中项只增不减，至多加倍。结合 NSD5 即 NSD2。若 \(z(B)=P(H=1\mid B)\)，还有
\[
 \mathbb E_B\big[\,2z-z^2-\mathbb E_{\rm tab}(\rho\mid B)\,\big]_+
 \le\mathbb E_{\rm tab}H_\cup(1-\rho)=o_{\rm v}(1).              \tag{NSD12}
\]
因为 \(2z-z^2\) 是给底后并集的质量。特别，\(\liminf_*\mathbb E_{\rm tab}\rho\ge p_{\rm vis}(4)\)。标记取并的益处在 \(0<z<1\) 处。

### 2.2　同一张表上的多列方向

对一般 \(n\)，记 \(K=K^G,\ h_0=\sum H_j,\ D_H=\sum H_j(1-K_{jj})\)。同样有
\[
 \mathbb E_{\rm tab}D_H
    \le n\{P(H,L'\le v)+(n-1)e^{-v}\}.                         \tag{NSD13}
\]
固定表，在均匀号空间将所有标记坐标向量投到常数的正交补，所得张成空间记作 \(\mathcal V_H\)，维数 \(h_0-1_{\{h_0=n\}}\)。任意 \(g\in\mathcal V_H\)，
\[
 \delta_g:=\langle g,(1-K)g\rangle
       \le nD_H\|g\|^2,\qquad
 \sum_{i=0}^{D-1}\|f_{i,g}-f_{i+1,g}\|_{\mathcal C}^2=\delta_g,
 \quad f_{i,g}=\mathbb E_{\mathcal C}[g(\sigma)\mid V_i].       \tag{NSD14}
\]
确实，取只在标记号上非零的 \(c\)，中心化后为 \(g\)。若 \(h_0<n\)，则由 Cauchy 得 \(\|g\|^2\ge(1-h_0/n)\|c\|^2\)。若全有标记直接取 \(c=g\)。\(1-K\) 在标记坐标子块上的最大根受该子块迹 \(D_H\) 控制。最后用 NSD10。对每个**固定** \(n\)，MTX6 使 \(nD_H\) 的表平均趋零，所有这些方向从入口至缺口总共只付一次损失。任取长度 \(\asymp k\) 的连续内段，平均相邻损失为 \(o_{\rm v}(1)/k\)。没有把固定 \(n\) 的标记结论外推到指数多行。

若只关心全表平均，给 \(w\ge0\) 有
\[
 P\{L'>\log n+w\}-e^{-w}\le a_{n,G}
       \le P\{L'>\log n-w\}+e^{-w}.                            \tag{NSD15}
\]
左侧由 NSD13 令全部标记为一。右侧对低分部分先让 \(\sigma\) 公平、\(G\sim\mu\) 独立，再乘回真实密度 \(\ell_\sigma\le n e^{-w}\)。独立时真号的后验分数均值恰 \(1/n\)。这与 [EXN1](../physical-near229/README.md) 的全排列观测不同，此处只插入一行。

## 3　把各个表长的回返率加起来

### 3.1　固定一份读数的精确余项

在 \(P_B(dB)\mu(do)\) 下固定 \(B,o\)。令 \(X=\ell_e(o)\)，\(e\sim P(de\mid B)\)，则 \(X>0,\ \mathbb E X=1\)。真行在给 \(o\) 后的倍率 \(X_\sharp\) 服从 \(x\,P_X(dx)\)，其余行仍按 \(P_X\) 独立。取独立的单位指数变量 \(U\)，写
\[
 \begin{split}
 \phi(t)&=\mathbb E e^{-tX},\quad F(t)=1-\phi(t),\quad
 q(t)=F'(t)=\mathbb E_\sharp e^{-tX_\sharp},\\
 r_x(t)&=(1-e^{-tx})/x,\qquad
 F(t)=\mathbb E_\sharp r_{X_\sharp}(t),\qquad
 \tau=U/X_\sharp,\quad W=\phi(\tau).
 \end{split}                                                     \tag{NSD16}
\]
这里 \(\mathbb E_\sharp\) 按真行倍率积分，含 \(U\) 时另积独立指数律。给 \(B,o\) 的平均回返率是
\[
 a_n(B,o)=\mathbb E\frac{X_\sharp}{X_\sharp+X_2+\cdots+X_n}
            =\mathbb E W^{\,n-1}.                               \tag{NSD17}
\]
第二式可按独立指数竞争得到。\(a_n(B,o)\ge1/n\)，因为在给 \(B,o\) 的真实表律下等于后验概率的平方和均值。**给 \(B,o\) 后的表律已经改变**，对全先验表它的密度是 \(\sum_j\ell_j(o)/n\)。若再指定哪个编号为真，才得到 NSD16 的一真行加独立其余行。平均 \(B,o\) 得 NSD9。

写
\[
 J=\mathbb E_\sharp\log X_\sharp,\qquad
 \mathcal A=\sum_{n=2}^\infty\frac{a_n(B,o)}{n-1}
             =\mathbb E[-\log F(\tau)] .
\]
非负求和可用 Tonelli。每个有限格的原报告在紧空间上有严格正的连续密度，倍率上下有界，常数可随格变。由 \(1-e^{-U}\) 均匀分布，
\[
 \begin{split}
 \mathcal A-J-1
 &=\mathbb E_\sharp\int_0^\infty x e^{-tx}
                  \log\frac{r_x(t)}{F(t)}\,dt\\
 &=\int_0^\infty \left\{\mathbb E_\sharp\frac{e^{-2tx}}{r_x(t)}
                       -\frac{q(t)^2}{F(t)}\right\}dt\\
 &=\int_0^\infty \mathbb E_\sharp
    r_x(t)\left(\frac{e^{-tx}}{r_x(t)}-\frac{q(t)}{F(t)}\right)^2dt
 \ \ge\ 0,\qquad x=X_\sharp .
 \end{split}                                                     \tag{NSD18}
\]
先在有限正区间分部积分。零端 \(r_x/F\to1\)，无穷端有指数因子，固定格下一致，最后一行非负可取极限。中行的两项在零端要合并保留。

另一方面 \(q(t)\le F(t)/t\le1\)，且 \(P(\tau>t)=q(t)\)，故 \(q(\tau)\) 均匀。令 \(\gamma_{\rm E}=\mathbb E[-\log U]\)，则
\[
 \mathcal A-J=\gamma_{\rm E}+\mathbb E[-\log(F(\tau)/\tau)]
               \le\gamma_{\rm E}+1 .
\]
减去 \(\sum_{n\ge2}1/[n(n-1)]=1\)，再积 \(B,o\)，得
\[
 I(E:O\mid B)\le
 {\cal M}_O:=\sum_{n=2}^\infty\frac{a_{n,O}-1/n}{n-1}
            \le I(E:O\mid B)+\gamma_{\rm E}.                    \tag{NSD19}
\]
若固定 \(B\) 后用 \(l\) 份条件独立的 \((E,O)\) 共用一个编号，每行是一整组 \(l\) 份外场，通道用对应的积，则 NSD19 的中项除以 \(l\) 与原互信息相差至多 \(\gamma_{\rm E}/l\)。这是按整行取积，不能把单份回返率直接取幂。

独立时 \(X=1\) 取到下端。上端可取 \(X_\sharp=c_M e^{MZ}\)，\(Z\) 均匀于 \([0,1]\)，\(c_M=(1-e^{-M})/M\)，于是 \(\mathbb E_\sharp(1/X_\sharp)=1\)。在给 \(Z,U\) 后，对另一份 \(Z'\) 作积分，\(q(\tau)\) 与 \(F(\tau)/\tau\) 都趋于 \(Z\)，因为相应被积函数在 \(Z'<Z\) 时趋一，在 \(Z'>Z\) 时趋零。由 \(-\log q(\tau)\) 始终服从单位指数律得一致可积，故 \(\mathcal A-J-1\to\gamma_{\rm E}\)。这种倍率可由单位圆上的真通道实现。取输入均匀，令输出相对输入的圆周位移密度为 \(P_X(dx)=x^{-1}P_{X_\sharp}(dx)\) 的分位数函数，密度积分一，输出均匀。此例只说明一般正通道的常数。

### 3.2　真编号初次输给别行的时间

给一份真样本 \((B,E,G)\)，其余外场按先验独立抽。取真行的钟 \(U/\ell_E(G)\)，各竞争行的钟为各自独立单位指数变量除以该行倍率。记 \(N\ge1\) 为第一只更早的竞争钟的**竞争行序号**。同乘公共分母可只用 \(p(G\mid B,E_j)\)，各行 NSD6 的归一仍不可漏。给 \(B,G,X_\sharp,U\)，\(N\) 服从成功率 \(F(\tau)\) 的几何律。由此
\[
 P(N\ge n)=a_{n,G},\qquad
 {\cal M}_G=\mathbb E\left[\sum_{j=1}^{N-1}\frac1j\right]-1.     \tag{NSD20}
\]
真行对数倍率即 \(L'\)。令 \(Y=-\log F(\tau)\)，则
\[
 Y=L'-\log U-\log(F(\tau)/\tau),\qquad
 P(\log N-Y>v\mid B,G,X_\sharp,U)\le e^{1-e^v}\le e^{-v}.       \tag{NSD21}
\]
这里 \(v\ge0\)，末界用 \((1-F)^{\lfloor e^v/F\rfloor}\)。又 \(F(\tau)\le U/X_\sharp\)，用竞争行并界并积 \(U\)，得
\[
 \begin{split}
 P(\log N<L'-v\mid B,G,E)&\le e^{-v},\\
 P(\log N>L'+v\mid B,G)&\le 3e^{-v/3}.
 \end{split}                                                     \tag{NSD22}
\]
第二式把正超出分给 NSD21、\(-\log U\) 和 \(-\log q(\tau)\)，最后一项只在按真行平均时有此尾。于是 NSD2 的低分条件也等价于 \(P(H,N\le m)=o_{\rm v}(1)\) 对每个固定正整数 \(m\) 成立。上尾用于有标记事件时可直接去掉标记来界误差。

若先对竞争和钟积分，写 \(S_\sharp=\mathbb E[\sum_{j<N}1/j\mid B,G,E]\)，则
\[
 S_\sharp-L'-\gamma_{\rm E}\ge0,\qquad
 \mathbb E[(S_\sharp-L'-\gamma_{\rm E}-v)_+\mid B,G]\le e^{-v}.
                                                                    \tag{NSD23}
\]
给 \(\tau\) 后调和和的均值为 \(Y\)，故 NSD21 及 Jensen 给出此式。NSD18 的下端多出了 \(1-\gamma_{\rm E}\)，那一步也要先按真行积分。

### 3.3　交面上端与有限截断

以下一段另用 [DAL §1、§3–5](../physical-arealaw231/README.md) 原历史及其纸面输入，特别是 DAL9、14 的条件壳估计。令 \(L_k=C(1+\log(2+k))^C\ge1\)，沿该文限序已合入物理层多项式。\(G,A,S\) 分属有限张平片。对 \(S\) 只需 \(x=p-1,q+1\) 及 \(t=\pm(d+1)\) 上的键。\(G,A\) 在同一片上按 \(a,b\) 分开，边缘处按正键唯一归属。各垂直交面处先分片，闭矩形几何包络可以延至交面，相邻块不重复报键。无需切出一条一格厚的平行小片。由 DAL22 至 DAL2 的三组条件版，
\[
                   P\{L>L_k(k^2+v)\}\le e^{-v},\quad v\ge0,
 \qquad I(G:S\mid A)\le L_k k^2 .                              \tag{NSD24}
\]
增大 \(L_k\) 可同时覆盖本文固定布局。这里按真条件平均，没有取 \(A=a_0\) 的逐值上确界。

同样可控内部整墙。以下只取充分细格使肩区长度至少两层，§5.3 的两处平均均有定义。取 \(r=1+\lfloor d/4\rfloor,\ s=1+\lfloor3d/4\rfloor,\ m=s-r\asymp k\)，\(T_1\) 只含起点 \(t=\pm(d+1)\) 的两张完整片。给 \(V_1,A,T_1\) 后，\(V_r\) 的内积分与 \(E,T\setminus T_1\) 无关，由 NSD7 的第一个分隔及面跨度得到。记 \(I_i=I(E:V_i\mid B)\)，\(i\ge1\)，在原律计算。故
\[
 I_r\le I(E,V_1,B:V_r)=I(V_1,A,T_1:V_r)\le L_k k^2,\qquad
 {\cal M}_{V_r}\le L_k k^2+\gamma_{\rm E}.                    \tag{NSD25}
\]
两对 \(x\) 墙和三片 \(t\) 平面在交处先切开，平行面间有正物理距离。可把墙的几何包络从 \(|t|\le d\) 延至 \(|t|\le d+1\)，\(T_1\) 上的键只给 \(T_1\)。这也是 DAL22 的固定片数用法。后续所有 \(i\ge r\) 用 NSD10 的单调性，不需为 \(\asymp k\) 张薄条逐张调用 DAL。

取 \(R=\lceil\exp(3L_k k^2)\rceil\)，调和和只取到 \(n=R+1\)。NSD19 左侧各居中项非负，由 NSD20，
\[
 \begin{split}
 0\le{\cal M}_G-\sum_{n=2}^{R+1}\frac{a_{n,G}-1/n}{n-1}
 &\le\mathbb E(\log N-\log R)_+\\
 &\le L_k e^{-k^2}+4e^{-k^2/8}=o(1).
 \end{split}                                                     \tag{NSD26}
\]
第一行用 \(\sum_{j=R+1}^{N-1}1/j\le(\log N-\log R)_+\)。按 NSD4、21，\(\log N\) 至多是 \(L\) 加四个非负量，即 \((-L_T)_+,(-\log U)_+,-\log q(\tau),(\log N-Y)_+\)。各自的尾都受 \(e^{-v}\) 控，给它们各留 \(k^2/8\)，给 \(L\) 留 \(2L_k k^2\)，余量够用。直接积 NSD24 和上述四尾即可，无须独立。表长仍可能极大。

## 4　两种可逆删补过程的时间相关性

在一张固定表上工作。用 \(g(\sigma)\) 表示任一均值为零的实号或向量号，\(f_{i,g}\) 如 NSD14。此节可直接取 \(g=b\)，也可在二行表上取 \(g=\xi\)。要保留的方向是到过 \(G\) 再回来的那部分。若原信号一直停在入口附近，仅测到起点附近的高相关并不能确定它到过哪里。

### 4.1　状态只保留一条后缀

记 \(\ell=D+1=d+2\)。指针位置 \(i=0,\ldots,D\) 公平，给定位置按固定表上的真律取后缀 \((V_i,\ldots,V_D)\)。定义一步 \(\mathcal R_\alpha\)，\(0<\alpha\le1\)。

* 概率 \(1/2\) 留在原处。
* 概率 \(1/4\) 向内。若 \(i<D\) 就删掉 \(V_i\)。若 \(i=D\) 则留在末端，另以概率 \(\alpha\) 从表内真边缘独立重抽 \(G\)，余下保持。
* 概率 \(1/4\) 向外。若 \(i>0\) 就在头部按 \(P_{\mathcal C}(dV_{i-1}\mid V_i)\) 补回一层。若 \(i=0\) 则保持。

NSD7 保证补一层只需紧邻状态，入口处按表内实际后验补编号。终端重抽用等权混合。两种操作在真后缀律下互为伴随，故这是可逆正半定保常核。把每个位置的函数 \(u_i\) 拉到同一整条真链，范数按该链记。直接展开得到
\[
 \begin{split}
 \|u\|^2&=\ell^{-1}\sum_{i=0}^D\|u_i\|_{\mathcal C}^2,\\
 \langle u,(1-\mathcal R_\alpha)u\rangle
   &=\frac1{4\ell}\left(\sum_{i=0}^{D-1}\|u_i-u_{i+1}\|_{\mathcal C}^2
            +\alpha\operatorname{Var}_{\mathcal C}u_D\right).
 \end{split}                                                     \tag{NSD27}
\]
若全局均值零，平方和至多是减去常数 \(\mathbb E_{\mathcal C}u_D\) 后的平方和，再用 Cauchy 得上端
\(2\ell^2\sum_{i<D}\|u_i-u_{i+1}\|_{\mathcal C}^2+2\ell\operatorname{Var}_{\mathcal C}u_D\)。
因而 \(1/(128\ell)\le\alpha\le1\) 时非常数谱隙至少 \(1/(1024\ell^2)\)，只看指针的第一非常数余弦给至多 \(\sin^2(\pi/(2\ell))\)。两链都没有额外不变的 \(G\) 方向。

### 4.2　末端更新消掉未曾到口的贡献

令 \(P_0\) 为指针本身的 \(\ell\times\ell\) 反射游走矩阵，内点对角 \(1/2\)，端点 \(3/4\)，邻点 \(1/4\)。令
\[
 D_\alpha=P_0-\frac\alpha4 e_D e_D^*,\quad
 h=16\ell^2,\quad \alpha_*=\frac1{128\ell},\quad
 W_0=\{r,\ldots,s-1\},\quad
 c=\ell^{-1}\mathbf1_{W_0}^*(D_{\alpha_*}^h-D_1^h)\mathbf1_{W_0}.
                                                                    \tag{NSD28}
\]
此处 \(W_0\) 是一段肩的位置。取源 \(v(i,\cdot)=1_{W_0}(i)f_{i,g}\)，记
\(C_\alpha(g;\mathcal C)=\langle v,\mathcal R_\alpha^h v\rangle\)。则
\[
 \boxed{\quad
 C_{\alpha_*}(g;\mathcal C)-C_1(g;\mathcal C)
   = c\,\|f_{D,g}\|_{\mathcal C}^2,\qquad
 \frac{m^2}{2\ell^2}\le c\le1 .\quad}                            \tag{NSD29}
\]

先固定指针路径，包括在末端向内尝试的次数 \(Q\)，与场独立。凡 \(Q=0\) 的路径两链贡献相同。若 \(Q>0\)，到达末端时已经删去全部前缀，只剩 \(G\)。只要发生一次真重抽，尾端读数与起始读数独立，因中心化贡献为零。若未发生重抽，返回时各层都按真条件补回，给 \(G\) 后起止两份前缀独立，投到 \(G\) 都给 \(f_{D,g}\)。途中回头任意多次也成立，因为给终态 \(G\) 后每次删补都保相应的后缀边缘。故权为 \((1-\alpha_*)^Q1_{\{Q>0\}}\)。从 \(i\) 到 \(j\) 积掉路径即 \(D_{\alpha_*}^h(i,j)-D_1^h(i,j)\)，得到等式。更一般，给指针路径且未重抽，最深到过 \(j_*\)，起止均在肩上时对应平方恰为 \(\|f_{j_*,g}\|_{\mathcal C}^2\)。只到肩内的项在差中全部消去。

下证系数的统一下端。\(P_0\) 的特征函数为常数和 \(\cos(\pi j(i+1/2)/\ell)\)，根为 \(\cos^2(\pi j/(2\ell))\)，\(1\le j<\ell\)。故
\[
 |P_0^t(i,j)-1/\ell|
 \le(2/\ell)\sum_{a\ge1}\exp(-ta^2/\ell^2)
 \le\sqrt{\pi/t}\quad(t>0).
\]
于是 \(P_0^h(i,j)\ge0.99/\ell\)，\(t\ge\ell^2\) 时 \(P_0^t(i,j)\le3/\ell\)。\(D_1\) 半正定，付出末端边界 \(u_{D+1}=0\) 后其能量为 \(\frac14\sum_{i=0}^D(u_i-u_{i+1})^2\)。由 \(\sum_i u_i^2\le\ell^2\sum_i(u_i-u_{i+1})^2\)，有 \(\|D_1\|\le1-1/(4\ell^2)\)。保留前 \(\ell^2\) 步对角，再用谱界及 Cauchy，
\[
 D_1^h(i,j)\le3e^{-15/4}/\ell\le 3/(40\ell).
\]
最后按首个重抽作并界，
\[
 0\le P_0^h(i,j)-D_{\alpha_*}^h(i,j)
 \le\frac{\alpha_*}{4}\sum_{t=0}^{h-1}
             P_0^t(i,D)P_0^{h-1-t}(D,j)\le30\alpha_* .           \tag{NSD30}
\]
前半和后一半各用长段 \(3/\ell\)，短段求和至多
\(1+8\ell+2\sqrt{8\pi}\ell\le20\ell\)。合得每个差元至少 \(1/(2\ell)\)。取肩的正比例区间就不付固定单点回访的概率损失。

从 \(\mathcal R_{\alpha_*}\) 的一条平稳路径看，NSD28 的 \(c\) 是起止皆在 \(W_0\)、至少一次末端尝试且没有实际重抽的概率。给这个事件，分别从起止后缀按反向核独立补至编号，所得二编号的联合概率精确为 \(K^G_{jl}/n\)。因此可以只在这个事件上读两个号。所用条件是对独立指针和重抽用的硬币，候选表及原场没有被另作倾斜。对 \(g=b\) 取内积就是两个号相同的指示减 \(1/n\)，对 \(g=\xi\) 则是两个号的乘积。完成这项试验无须直接对缺口评分，仍要能按真条件桥抽样。

### 4.3　嵌套读数与整笔信息

给任一预定的缺口读数 \(J_0=J_0(G)\)，允许依赖公共底 \(B\)。把末端向内尝试时的保持分支换成按给 \(J_0,\mathcal C\) 的真律重抽 \(G\)，独立全重抽分支 \(\alpha\) 不动。记核为 \(\mathcal R_{\alpha,J_0}\)。原版对应 \(J_0=G\)。这是用条件投影 \(Q_{J_0}\) 替代恒等，NSD27 的能量另增 \((1-\alpha)\|(1-Q_{J_0})u_D\|_{\mathcal C}^2/(4\ell)\)，谱隙界照旧。因为 \(Q_{J_0}^Q=Q_{J_0}\) 对 \(Q>0\) 成立，NSD29 右端改为
\[
              c\,\|\mathbb E_{\mathcal C}[g(\sigma)\mid J_0]\|^2 .
\]
令
\[
 \mathcal T(J_0)=\sum_{n\ge2}\frac{\mathbb E_{\rm tab}
    \langle v,(\mathcal R_{\alpha_*,J_0}^{\,h}
              -\mathcal R_1^{\,h})v\rangle}{n-1},\qquad g=b .
\]
两项各自都可求和，因源的总平方至多 \((m/\ell)\mathcal M_{V_r}\)，固定格有限。由 NSD19、29，
\[
 \boxed{\quad
 \frac{\mathcal T(J_0)}c={\cal M}_{J_0},\qquad
 \left|\frac{\mathcal T(G)-\mathcal T(J_0)}c-
           I(E:G\mid B,J_0)\right|\le\gamma_{\rm E}.
 \quad}                                                         \tag{NSD31}
\]
这里 \(J_0\) 不依赖候选表的私行。两次偏差都在 \([0,\gamma_{\rm E}]\)，相减只付一次。若按某种次序逐根公开 \(G\)，对应各差非负，整段求和时中间项逐项相消。特别，原目标有
\[
 \mathcal T(G)/c-\gamma_{\rm E}\le I(G:S\mid A)
             \le \mathcal T(G)/c+C_{\rm gap}.                  \tag{NSD32}
\]
只想反查 MTX6 时，二行表和 \(g=\xi\) 已经够用。若在某固定几何上 \(\mathbb E_{\rm tab}H_\cup[c-C_{\alpha_*}(\xi;\mathcal C)+C_1(\xi;\mathcal C)]\) 不趋零，则在上述普通迹上端下由 NSD2 反驳 MTX6。

还有一项无需指定步数的精确读法。在去常空间上
\[
 \left\langle v,\big[(1-\mathcal R_\alpha)^{-1}
                  -(1-\mathcal R_1)^{-1}\big]v\right\rangle
   =\frac{4m^2}{\ell}(\alpha^{-1}-1)\|f_{D,g}\|_{\mathcal C}^2 .
                                                                    \tag{NSD33}
\]
证明只需按每个位置投到 \(G\) 函数。这一子空间及其正交补同时约化两核，补空间上两核相同。投影后的源为 \(1_{W_0}f_{D,g}\)，在中心化的 \(G\) 方向只剩指针矩阵 \(D_\alpha\)。解 \((1-D_\alpha)u=1_{W_0}\)，求和得 \(\alpha u_D/4=m\)。不同 \(\alpha\) 的解只差常数向量，差即 \(4m(\alpha^{-1}-1)\)。按均匀位置内积得到 NSD33。这也说明裸指针的慢尺度由几何指定，关键信息在源与末端的重合。

## 5　原场的整色热浴与中间一次保留缺口

另回到 NSD6 的整份私场和一个编号，始终固定同一张表。下面的投影取真实条件律，所有归一按 NSD6。用 \(P_G\) 表只给 \(G\) 的条件投影，作用于函数时相当于保留 \(G\)，更新其余全部私键及编号。这个投影是一笔整块更新。它和独立重抽 \(G\) 是两种不同操作。

### 5.1　肩长平方消在哪一项

先取向量源 \(b\)。记 \(\|\cdot\|_\oplus^2\) 为每个表上取平方范数，再按表平均、对 \(n\ge2\) 以 \(1/(n-1)\) 加权求和。此时 \(\|f_i\|_\oplus^2={\cal M}_{V_i}=:M_i\)，\(i\ge1\)。入口 \(b\) 本身的这项和发散。取
\(w=m^{-1}\sum_{i=r}^{s-1}f_i\)，则
\[
 P_Gw=f_D,\qquad I'\le M_D\le\|w\|_\oplus^2
     =\frac1{m^2}\sum_{i=r}^{s-1}(2(i-r)+1)M_i\le M_r .          \tag{NSD34}
\]
等式用 NSD10 的交叉内积 \(M_{\max(i,j)}\)，保留了每个表内所有候选方向。

令 \(P_x\) 保留编号和其余场，重抽 \(x\) 层上的全部切向私键。任一层至多碰到一个 \(f_i\)，用 \(f_{i+1}\) 替代该项，替代后的函数已经不读活动层。每项至多碰到两层。由条件投影最佳性及 NSD10，
\[
 \boxed{\quad\sum_x\|(1-P_x)w\|_\oplus^2
       \le \frac2{m^2}(M_r-M_s)
       \le \frac2{m^2}(I_r-I_s+\gamma_{\rm E})=O(L_k).\quad}     \tag{NSD35}
\]
末界用 NSD25。若改用共同的非负权 \(\theta_i\) 且 \(\sum\theta_i=1\)，上端为 \(2\sum\theta_i^2(M_i-M_{i+1})\)，其最小值为 \(2/\sum(M_i-M_{i+1})^{-1}\)。有零差时把全部权放在该处。正差时由 Cauchy 或配方，权正比于差的倒数。取权依整张表时应先用表内的平方差，再平均。这里的 \(m^{-2}\) 正好消去 NSD25 的 \(k^2\)。它没有出现在 NSD34 的缺口投影前。

按 [NIN14](../physical-interior225/README.md) 的偶周期四色，每面四色各一。\(P_c\) 同时重抽一个颜色的全部私键，编号不动。给同色以外的场后各活动键独立。先在每个 \(x\) 层把切向同色合为一组，所有纵向活动键另为一组。条件方差张量化及 [WLV11](../physical-walls233/README.md) 给
\(\|(1-P_c)w\|^2\le\sum_x\|(1-P_x)w\|^2\)，因纵向组不影响 \(w\)。以下两个投影用正键起点定区。

* \(R_{\rm out}\) 联合重抽编号和 \(x<p+r-1\) 或 \(x>q-r+1\) 的私键。
* \(R_{\rm in}\) 重抽 \(p+s-1<x<q-s+1\) 的私键，包含 \(G\)，编号不动。

二者均保持参与平均的截面。令
\[
                 \mathcal L=(R_{\rm out}+R_{\rm in}+
                                   \sum_{c=1}^4P_c)/6 .
\]
这是正半定自伴保常收缩。一切固定方向须被每个投影固定。正密度与积 Haar 等价，四色覆盖全部私键，故这样的方向只依编号，\(R_{\rm out}\) 再使其为常数。没有把表也作为更新量。

### 5.2　单个号的双向时间界

先固定 \(n,\mathcal C\)。取单位中心化号 \(g\)，将 \(w\) 的 \(f_i\) 换为 \(f_{i,g}\)，记 \(w_g\)。按 [TB12–14](../physical-tube194/README.md) 的相邻损失和 NSD35 的逐表证明，
\[
 \|w_g-g\|^2\le\delta_g,\qquad
 \langle w_g,(1-\mathcal L)w_g\rangle\le2\delta_g/m^2 .           \tag{NSD36}
\]
对任意整数 \(t\ge0,\ 0<\Delta<1\)，令 \(\Pi_\Delta=1_{(1-\Delta,1)}(\mathcal L)\)。用 \(1-x^t\le t(1-x)\) 于 \([0,1]\)，分别对 \((1-\mathcal L^t)^{1/2}\) 和 \(1-\Pi_\Delta\) 用三角不等式，
\[
 \begin{split}
 1-\langle g,\mathcal L^t g\rangle
   &\le (1+\sqrt{2t}/m)^2\delta_g,\\
 \|(1-\Pi_\Delta)g\|^2
   &\le (1+\sqrt{2/\Delta}/m)^2\delta_g .
 \end{split}                                                     \tag{NSD37}
\]
由 NSD13–14，对每个固定 \(n\) 及 \(\Delta=A_0/k^2,\ A_0>0\) 固定，标记限下除趋零的表概率外，\(\Pi_\Delta\) 在 \(\mathcal V_H\) 上单射。此处计谱投影维数，未假定整色算子紧。慢的方向可以全部留在肩上，NSD37 本身只有一个方向的推论。

解决这个问题只需在中间加一次 \(P_G\)。固定表时记
\[
 B_t(g)=\langle g,\mathcal L^t P_G\mathcal L^t g\rangle
         =\|P_G\mathcal L^t g\|^2,\qquad b_t=1+2\sqrt t/m .
\]
则有逐表双边式
\[
 \boxed{\qquad
       \frac{\delta_g}{2}\le1-B_t(g)
              \le\{b_t^2+(1+b_t)^2\}\delta_g .\qquad}            \tag{NSD38}
\]
写 \(u=\mathcal L^t g\)。正收缩给 \(\|g-u\|^2\le1-\|u\|^2\)。又 \(1-B_t=1-\|u\|^2+\|(1-P_G)u\|^2\)。对 \((1-P_G)g\) 用三角及平方二倍界就得到左侧。右侧先按 NSD37 的 \(2t\) 版压 \(1-\|u\|^2\)，再用 \(\|(1-P_G)u\|\le\sqrt{\delta_g}+\|g-u\|\)。

特别，二行号 \(g=\xi\) 有 \(\delta_g=1-\rho\)。对任一预定 \(t=O(k^2)\)，NSD2 等价于
\[
           \mathbb E_{\rm tab}H_\cup[1-B_t(\xi)]=o_{\rm v}(1).  \tag{NSD39}
\]
原号和末号都可直接读，真正跨口的要求在中间的保留步骤。称它为整色热浴的相关性时必须注明这个额外的块。

### 5.3　整笔信息也可用热浴时间读回

回到调和加权，令 \(D_0=\lfloor m/2\rfloor\)，用前半段平均
\(\bar w=D_0^{-1}\sum_{i=r}^{r+D_0-1} f_i\)。对次数不超过 \(D_0\) 的任意实多项式 \(p_0\)，有
\[
             P_G p_0(\mathcal L)\bar w=p_0(1) f_D .              \tag{NSD40}
\]
逐表与任意 \(z(G)\) 配对，把更新词按自伴性移到 \(z\) 上。一色使支撑向外至多走一格。\(R_{\rm in}\) 只会把新增支撑扩至第 \(s\) 对墙，因条件权只读跨界的面。走了至多 \(D_0\) 步，起点仍在 \(p+s-1-D_0\le x\le q-s+1+D_0\) 内，严格位于所用每对墙之间。\(R_{\rm out}\) 对这种函数无效，其余投影只涉及内键，函数无需读取编号。用分隔可把与每个 \(f_i\) 的内积换成与 \(b\) 的内积。存下的所有投影都保持 \(b\)，遂得 NSD40。这里 \(b\) 的使用只在固定表内。此步是 [TB6](../physical-tube194/README.md) 的有限传播在原键上的应用。

令 \(S_t\) 为 \(t\) 步公平正负一游走。第一类 Chebyshev 多项式满足 \(x^t=\mathbb E T_{|S_t|}(x)\)，在 \([-1,1]\) 上 \(|T_j|\le1\)。用 NSD40 处理 \(|S_t|\le D_0\) 的全部项，其余用 \(P(|S_t|>D_0)\le2e^{-D_0^2/(2t)}\)，得
\[
 \begin{split}
 \|P_G\mathcal L^t\bar w-f_D\|_\oplus
   &\le4e^{-D_0^2/(2t)}\sqrt{M_r},\\
 \big|\langle\bar w,\mathcal L^tP_G\mathcal L^t\bar w\rangle_\oplus-M_D\big|
   &\le8e^{-D_0^2/(2t)}M_r .
 \end{split}                                                     \tag{NSD41}
\]
从 \(t=1\) 到 \(\lfloor D_0^2/(10\log(2+k))\rfloor\)，NSD25 使第二行统一为 \(o(1)\)。这给出了整笔信息的时间读法，只需把 NSD32 中的 \(\mathcal T(G)/c\) 换成 NSD41 的相关性并容许 \(o(1)\)。用 \(M_r\) 付误差时，能取到的步数为 \(k^2/\log k\) 量级。对单个标记号的 NSD38 可以取足 \(k^2\) 步。

也可只看窄谱区。取
\[
 p_\Delta(x)=\frac{T_{D_0}(2x/(1-\Delta)-1)}
                    {T_{D_0}((1+\Delta)/(1-\Delta))}.
\]
它在 \([0,1]\) 上模至多一，在 \([0,1-\Delta]\) 上模至多 \(2e^{-2D_0\sqrt\Delta}\)。这由分母 \(\cosh(2D_0\operatorname{atanh}\sqrt\Delta)\) 得到。由 NSD40，
\[
 \begin{split}
 I'&\le M_D\le\|\Pi_\Delta\bar w\|_\oplus^2
                   +4e^{-4D_0\sqrt\Delta}M_r,\\
 \|P_G\Pi_\Delta p_\Delta(\mathcal L)\bar w-f_D\|_\oplus
       &\le2e^{-2D_0\sqrt\Delta}\sqrt{M_r}.
 \end{split}                                                     \tag{NSD42}
\]
取 \(D_0\sqrt\Delta=3\log(2+k)\) 时，第二行两向量的平方范数相差 \(o(1)\)。这与 [NOD18–19](../physical-odd234/README.md) 同用有限传播和多项式，此处保留完整原口和编号，源是肩上后验的平均。第一行只给充分上端，第二行的缺口投影能去掉到不了口的慢方向。

## 6　反例、与旧稿的分工和复算

### 6.1　一条慢号可以到不了口

取二行表两种不同入口，编号公平取号 \(\xi\)。沿 \(d\asymp k\) 个二元截面，每步独立以 \(k^{-4}\) 概率翻号，末步 \(G\) 重取独立公平号。可取原外场是一个公平号，条件于抽到正负各一行。所有转移严格正。这里 \(1-\|f_{i,\xi}\|^2=1-(1-2k^{-4})^{2i}=O(k^{-3})\) 对所有肩内层成立，而 \(\rho=0\)。因此平均号 \(w_\xi\) 与 \(\xi\) 的平方距离 \(O(k^{-3})\)，用 NSD35 的逐表第一步只付 \(O(k^{-5})\) 能量。相应单点链的整色热浴在 \(O(k^2)\) 步后仍几乎记得入口。NSD29 两次相关之差为零，NSD38 的 \(B_t(\xi)\) 在 \(t=O(k^2)\) 时也趋零，后者由 \(\|(\mathcal L^t-1)\xi\|^2=o(1)\) 和 \(P_G\xi=0\) 得到。仅凭慢谱会错收这个例子。

相反，已知无表通道的最大中心相关很小，也可以有实得信息逃逸。按 [TB §4.4](../physical-tube194/README.md)、[RT §5](../physical-return207/README.md) 的乘积例，取 \(M\) 个独立公平二态通道，相关 \(q=M^{-1/4}\)。非平凡 Walsh 方向的最大奇异值为 \(q\to0\)。信息密度是 \(M\) 个独立 \(\log(1+q\sigma_j\tau_j)\) 之和，均值 \(\sim\sqrt M/2\)，方差 \(O(\sqrt M)\)，故在概率下趋于正无穷。NSD11 仍给随机二行表几乎总能认回。不能把固定表后的慢谱平均成无表谱。

### 6.2　已知整行可以保住一整笔交面信息

取一个周期长度大于 \(2d+1\) 的正链，每层隐藏 \(M=k^2\) 个独立公平号 \(X_i\)，每步报告
\[
          A_i=X_i X_{i+1}\eta_i,\qquad
          P(\eta_{ij}=-1)=k^{-5},
\]
各位相乘，噪声独立。单步权为 \(2^{-M}P(\eta_i=A_i X_i X_{i+1})\)，各位的耦合强度为 \(\frac12\log(k^5-1)=O(\log k)\)。不钉报告时传递矩阵每项 \(2^{-M}\)，半正定且所有正整数长的首根归一迹都是一。取 \(A=(A_0,\ldots,A_{2d-1})\)，\(E=(X_0,X_{2d})\)，\(G=X_d\)。这段没有绕满圆，给 \(X_0,\eta\) 后其余 \(X_i\) 与公开字 \(A\) 一一对应，故 \(A\) 独立于 \(X_0,\eta\)，也独立于 \(G\)。于是
\[
 M(\log 2-h_2(p_d))=I(X_0:G\mid A)
    \le I(E:G\mid A)\le M\log2,\quad
 p_d=\frac{1-(1-2k^{-5})^d}{2},                                \tag{NSD43}
\]
\(h_2\) 是自然对数的二元熵。每个 \(d\asymp k\) 都有 \(p_d\le dk^{-5}\)。只用左端已可以 \(O(Mdk^{-5})\) 的错误概率恢复整字，故真后验给实得 \(G\) 的概率依概率趋一。这里可用最大后验的错误不大于该恢复误差，再用 \(1-\sum p_j^2\le2(1-\max p_j)\)。实得信息密度为 \(M\log2+o_P(1)\)，且逐值不超过 \(M\log2\)。两肩都给足、所有这些长度一起平均仍有 \(\asymp k^2\) 的费用。

也可让两肩与缺口完全同类，且保留点规对称。用 \(M\) 份独立的两行 \(\mathbb Z_2\) 纯规条，横向周期长于 \(3d+1\)，纵向仅一格、自由边界。\(X_i\) 是两行间的竖键，\(R_i,T_i\) 是下、上行横键。每面权 \(\exp(J R_iX_iT_iX_{i+1})\)，\(J=\tfrac12\log(k^5-1)\)。每个顶点的相邻键同翻保持各面不动。积掉下行仍是常数传递，直接抽样为 \(X,T\) 独立公平，\(R_i=T_iX_iX_{i+1}\eta_i\)。在连续的 \(3d\) 步上取下行头尾各 \(d\) 步为 \(A\)，中间 \(d\) 步为 \(G\)。给 \(B=(A,T)\)，取 \(E=(X_0,X_{3d})\)。于是
\[
 \begin{split}
 I(G:T\mid A)&=I(G:X_0\mid B)=I(G:X_{3d}\mid B)=0,\\
 I(G:E\mid B)&=M(\log2-h_2(p_{3d})).
 \end{split}                                                     \tag{NSD44}
\]
给 \(T\) 和所有噪声后，下行这段仍为独立公平号，与任一单端联合也如此。给两端时每位只约束一个积。具体地，给定整段下行和 \(T\)，单份两端的联合概率为
\(\frac14(1+X_0 X_{3d}\prod_{i<3d} R_iT_i\,(1-2k^{-5})^{3d})\)。
只要中间有一步未报，两端联合就是均匀。两式相除即得 NSD44，实得信息仍为 \(M\log 2+o_P(1)\)。这次两条单臂即使分别估到零，也会漏掉联合依赖。

NSD43–44 同时有未钉迹和目标交面量级的尾界。这些是一般正表，未验证 DAL9 的历史核与条件壳，也没有四维基本表示 \(SU(2)\) 的原作用。它们只限制从 NSD24–25、相邻分隔和迹大小继续推理的办法。若要直接利用 DAL9 中比 NSD24–25 更强的内容，这个例子没有作出判定。

### 6.3　与旧稿的分工

* [TB6–15](../physical-tube194/README.md) 已给单柱的独立端表、二行重叠、固定表奇偶传递、慢窗和相邻平方损失。NSD6–10 及 NSD36–37 直接承接这些方法。此处在普通 S1 有界支的 MTX 小框上保留可见标记，新增 NSD11 的低分逆界、NSD18 的非负余项、NSD29 的时间差以及 NSD38、41 的口投影检验。没有调用 TB1 的无界支合取。
* [EXI1–7](../physical-current234/README.md) 在给定一只锚时比较同根和自由混合，优化有向流。这里两只具体外场都由同底独立抽出。与 [PRF](../physical-profile230/README.md) 的独立整圆洗牌相较，本稿需按给定公共底的真条件律反复抽样，且要保留各行的 \(Z_j\)。[RT](../physical-return207/README.md) 在真端对上读分段交替重抽后的密度。NSD29 利用后缀的逐层删补及末端两种刷新率。
* [MTX](../physical-mouth234/README.md) 给同根实得下端及原作用加热路径的上端，[NSH](../physical-scaleheat235/README.md) 以两份补全的互换费用控制同口热积分。本稿只用 MTX6 提供物理输入，NSD1、29 不依赖任何试补全的优劣。[WLV](../physical-walls233/README.md) 对两份真根作变号交换，此处固定表后只补一份私场。热浴谱、指针谱和物理 \(x\) 传递谱各有不同底。
* 紧致 \(U(1)\) 的正通道也有 NSD19。非紧三色 Maxwell 需先处理点规、平坦模和通量，方盒 \(x=Y\) 的纵模在细化后有 \(YE\to2\pi\)，固定 \(Y\) 再伸 \(x\) 时趋零。此处的时间读法不能区分这两种红外限。伴随 Banks–Zaks 候选、热边界 \(\mathcal N=4\) 等对照须另给相应正律和同史输入。固定临界厚度 \(1/T_c\) 的三维 Ising 型解禁闭也没有本文的同比几何。均未由本稿推出质量隙。

### 6.4　可复算范围

在包含预建 VerifiedCore 及 Mathlib 的工作区内，从本目录运行

~~~sh
python3 -IB check.py --lean
~~~

* NSD4–15 核对三组小框共 113688 次单面切口判定，360 张含重行的有理数表，6 份有偏的 \(A,T,E,G\) 联合律及 10 份两臂联合末权的非齐次正链。按真表平均和固定表谱分开检查。
* NSD16–26 在 24 组倍率上按对数时间分段做 Gauss 积分，同逐词枚举核对至六行的回返矩、分部积分余项、几何停止和截断的尾。没有用浮点积分代替 NSD18 的符号证明。
* NSD27–33 在四条小链上构造整套可变长后缀状态及两种更新，另用不同吸收边界的指针矩阵恢复最深到访层的分布。核对二值和四值末端、仅保留一位、逆算子差，并在 12 种长度上检验全体起止点的系数。
* NSD34–44 在 10 条严格正的七层二元链上枚举 128 个状态，逐项核对条件投影、整色能量、口投影、时间相关和多项式。含末端独立重置、几乎无损的两种对照。另核对 6 个公开字通道的未钉核与信息量级，以及两行规条的 1168 份完整公开字和 168 组只给两肩的端点分布。

共 145072 项，浮点恒等式误差和上界的正超出量最大约 \(8.0\cdot10^{-12}\)。Lean 4.32.0 的 40 条有限代数引理逐条打印公理，检查只允许标准三项。没有形式化 Wilson 几何、条件测度、分部积分、极限或算子谱定理。未开生产链，未使用外部样本。
