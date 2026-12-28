# 第 191 轮 EX　固定方圆上，一对墙要给多少条交叉切口传递信息

2026-12-18。式号 FXI。用[原物理输入](../physical-stride168/INPUT.md)、[两段差及带检验 FP7–12](../physical-polar189/README.md)、[两向墙 FC1–5、18–20](../physical-cap190/README.md)、[内核密度 NP28–32](../physical-perimeter190/README.md)。前五节的检验不读真号，第六节另准予读取横向号。

## 结果

固定双厚单室，令 \(W\) 为在本室中能将一对普通中心像分到 TV 至少 \(\delta>0\) 的真实一次变号权。假定沿所考察的层 \(W\to\infty\)。

* 在整个外框上固定一对竖墙。另选 \(k\) 对横墙，由内向外编号。给同一对竖墙和外部两片后，逐对横墙的**真实联合律到各自边缘积的密度**，在越线权抽号、给号抽普通根的试验中，以至少 \(\delta-o(1)-O(\epsilon)\) 的概率，在所有前缀 \(2\le m\le k\) 上同时不低于 \(\epsilon(c_\epsilon W)^{m-1}\)。两向可在同一根上一起要求。此项可取实际格步层数，不对格步热迹作估计。还可将固定的起点改成事先选好的非空子列的首点。
* 让这一对竖墙只交出一份共用消息。每对横墙各拿这份消息、自己的原边、外部两片，用任意概率密度预测真实内室。取 \(k=\lfloor c(\log W)^{1/3}\rfloor\)。以接近 \(\delta\) 的概率，**消息的信息密度加上所有预测的截断对数损失至少为 \(k\log W-O_\epsilon(k)\)**。这里对数损失用同一次实得内室在原内核和预测核下的对数密度差正部，每次最多计 \(\log W\)。若消息只有 \(\exp(o((\log W)^{4/3}))\) 种，在该事件上任意固定 \(0<\gamma<1\) 时，除 \(o(k)\) 对以外，真实密度都超过预测密度 \(W^\gamma\) 倍。交换方向有 \(k=\lfloor c\log\log W\rfloor\) 版。两种消息可各自选择。
* FXI26–28 给不用真号的有界事件及上端。并不要求一次给出整个原内核的有限秩逼近。只要共用一份足够短的消息，给每对横墙后在实得内室不过分低估真密度，即可应用。**尚未在 Wilson 史上证明这种预测可行。**

与 NP38–42 在每处先给整对公共墙后的条件密度相比，第一项考察**不同切口彼此**的联合费用。第二项即使对一个不保留条件独立性的随机压缩也成立。它分别扣除每个交点和共用墙的两两信息，避免将共同边的短程相关直接计成传递的信号。全篇保持普通单位方圆。

进一步让一份消息读满整场。用同一张横向完整号表同时帮助 256 个平移室，FXI33 对每室只扣掉整表信息预算的 \(1/256\)。此式允许读到完整的横向号，也允许消息由内室自身生成。

## 1　原输入、摆法和外部权

四维基本表示 \(SU(2)\) 纯 Wilson。正边底为概率 Haar，反边取逆，正向基本面一次，\(\Re\) 为半迹。在同一裸历史、指定相、共同四体积减法上保留全 Gauss 迹、真空、真实动量、通量、整数重数及尾。\(u_n=2^nu_0\)，\(K_n\) 为空间 \(u_n(4,8,32)\) 的首根归零热迹。沿普通 S1 全尾，工作方圆四边 \(L a_{\rm lat}=16u_n\)，各周计一，
\[
 X=K_n(1)^2/K_n(2)\to\infty,\quad X\{K_n(1)K_n(3)/K_n(2)^2-1\}=O(1),
 \quad dP=Z^{-1}\exp[-\beta\sum_p(1-\Re U_p)]\,dU .
 \tag{FXI1}
\]
先定每个有限物理前缀的长度、布局、精度和公倍数，在足够晚的参考外盒按同史取相容细格，依原序加细、扩外盒，再增长物理层。涉及随 \(W\) 选的网，可在每层预排到 \(1+\lceil(1+\log X)^{1/3}\rceil\) 的所有有限网格。下文细到裸格的部分只用有限原场条件律。热估计处一律用实际正整步，取偶倍对齐并留舍入余量。

按 [SS12–13](../physical-sheet186/JUMP.md) 取 \(T=(Z_0,Z_{1/8})\) 两张完整原片及严格等变号 \(F_t=F(T)\)。记 \(P_i=P(\cdot\mid F_t=i)\)，\(p_i=P(F_t=i)\)。取平坦中心 \(g\)，在读到的原边上保留同一截口标架。用 [SS21、26–27](../physical-sheet186/RATES.md) 的一次变号真权 \(a_i=a_{ig}{\bf1}_{gi\ne i}=a_{gi}\)，其中 \(a_{gi}\) 简记同一缝在搭档上的权，\(\sum_i a_i^2\le C_0\)。令 \(Y\) 为内室所有原边，\(\sigma_i=P_i^Y\)，
\[
 d_i={\rm TV}(\sigma_i,\sigma_{gi}),\quad
 S_\delta=\{i:gi\ne i,\ d_i\ge\delta\},\quad
 W=\sum_{i\in S_\delta}a_i,\qquad
 \Sigma=\frac1W\sum_{i\in S_\delta}a_i P_i .
 \tag{FXI2}
\]
取 \(0<\delta\le1\)，\(W>0\)，TV 为事件上确界。小先验 \(p_i<c_0/X\) 的号及搭档只有常数个，连零行先计入 \(O(1)\) 权。由 [NT4](../physical-transfer188/README.md) 有 \(W\le C\sqrt X\)。若报告只读一部分，先用内室全边的上端。纯 \(x\) 作用可将截口放在未读处，此时 \(d_i=0\)。

外框 \(R_*=I_*\times J_*\times\mathbb T^2_{y,z}\) 严格装在 \(0<t<1/8\)，两区间宽均小于 \(1/16\)。\(Y\) 在其中一只闭矩形 \(R_0\) 上，四侧均有固定正余量。按一个方向 \(\nu\) 固定一对公共墙 \(C\)，将正交方向的一对切口 \(B_j\) 由内向外依次放置。具体为
\[
\begin{array}{c|c|c|c}
 \nu & C & R_j & B_j\\ \hline
 t & I_*\times\partial J_* & I_j\times J_* & \partial I_j\times J_*\\
 x & \partial I_*\times J_* & I_*\times J_j & I_*\times\partial J_j
\end{array}
\qquad R_0\Subset R_1\subset\cdots\subset R_k=R_* .
\tag{FXI3}
\]
省略共同的 \(y,z\) 两周。墙取切向原边。角上公共边只给 \(C\)，从每个 \(B_j\) 删除。每个 \(B_j\) 自身两边可同时移动。最内切口与 \(Y\) 仍隔固定正距。两套布局可共享一根，但每套的 \(C\) 是自己那对墙。给外部两片写 \(P_T=P(\cdot\mid T)\)，\(\rho_T=P_T^Y\)。概率密度都对各自原边的概率 Haar 底取，继续用同一字母。令 \(K_j\) 为给 \(C,B_j\) 后在 \(R_j\) 上的原 Wilson 内核投到 \(Y\)，\(K_*=K_k\)。所有下面出现的 \(P_T\) 在 \(\Sigma\) 下保持原义，因为倾斜只看 \(T\)。

## 2　先在同一份实得内室保住全部密度下端

由 FC4–5 的原面分解，给所有非内部边后 \(Y\) 的条件律仍是 \(K_j\)。每张触及严格内部边的基本面全在闭框内。角的 \(y,z\) 边两侧共同取一次，外面的公共墙延长段不影响核。特别对任一 \(m\)，
\[
 {\cal L}(Y\mid T,C,B_1,\ldots,B_m)=K_1,\qquad
 {\cal L}(Y\mid T,C,B_j,\ldots,B_k)=K_j .
 \tag{FXI4}
\]
给 \(T\) 用 [XD67](../physical-diagonal176/MULTI.md) 将整个 \(R_*\) 和外部两片在 \(P_i\) 下拆开。记 \(D_*\) 为全框，\(Q_i=P_i^{D_*}\)。有
\[
 \sum_i a_i E_{P_i}{\rm TV}(P_T^{R_*},P_i^{R_*})\le C,\quad
 \sigma_i=Q_i K_*,\qquad
 \Sigma\{K_*(Y)>L_0\rho_T(Y)\}\ge\delta-C\sqrt{L_0/W}-C/W .
 \tag{FXI5}
\]
第一式把两片合回其真实联合边缘，按 NT4 从普通平均改成无权和再上权。为复核第三式，FP12 对 \(D_*\) 的两份差张量用共同测试 \(\int\min(K_r(y),K_{r'}(y))\,dy\)，这里 \(r,r'\) 是两份框。将最小值写作共用阈值的积分，得到
\[
 A_i=\int\!\!\int_0^\infty
 ((Q_i-Q_{gi})\{r:K_r(y)>s\})^2\,ds\,dy,\qquad \sum_i a_i A_i\le C .
 \tag{FXI6}
\]
按 \(s\le2L_0(\sigma_i+\sigma_{gi})(y)\) 分开，低段由 Cauchy 付 \(\sqrt{4L_0 A_i}\)，高段由两行各自的 \(P_i\{K_*(Y)>2L_0\sigma_i(Y)\}\) 和搭档项支付。两段之和上控 \(2d_i\)。按 FXI2 成对加权，用第一式对 \(\rho_T(Y)>2\sigma_i(Y)\) 付 \(C/W\) 即得 FXI5。真正的两窗只需放下两份外框。没有把单号最优测试填入 FP12。

以下取固定 \(0<\epsilon<\delta/40\)。固定小 \(b_\epsilon>0\) 使 \(C\sqrt{b_\epsilon}\le\epsilon\)，置 \(L_0=b_\epsilon W\)，\(b_\epsilon\le1\)。给 \(T\) 先独立抽一份 \(Y\sim\rho_T\) 和按本方向实测联合律抽取的一份 \((C,B_1,\ldots,B_k)\) 资料，记此积律为 \(Q\)。在 \(Y,C,B_k,\ldots,B_j\) 上真律对 \(Q\) 的密度由 FXI4 恰为 \(K_j(Y)/\rho_T(Y)\)。在 \(G=\{K_*(Y)>L_0\rho_T(Y)\}\) 中，若从外向内首次降到 \(\epsilon L_0\) 以下，首次事件在这一步可见，故
\[
 \sum_j\Sigma\{\text{在 }G\text{ 中首次低于门槛于 }j\}
 \le\epsilon L_0 Q(G)\le\epsilon .
 \tag{FXI7}
\]
\(Q\) 的 \(T\) 边缘取 \(\Sigma^T\)。故两向可同时要求
\[
 K_j(Y)\ge \epsilon b_\epsilon W\rho_T(Y)\quad(1\le j\le k_\nu,\ \nu=t,x)
 \qquad\text{以 }\Sigma\text{ 概率至少 }\delta-3\epsilon-C/W .
 \tag{FXI8}
\]
只对两向分别扣去首次事件。这里没有把两次的 \(\delta\) 下端相乘或相加。

对两向共有
\[
 \eta_C=E_{\Sigma^T}{\rm TV}(P_T^{Y,C},\rho_T\otimes P_T^C)=o(1).
 \tag{FXI9}
\]
先按 FXI5 还原 \(P_i\)，失 \(O(1/W)\)。横墙给号后按 XD67 处理。竖墙整体可视作从 \(x\) 周外侧绕回的一条带，同 \(Y\) 两侧仍隔正隙，用 [NC4、39](../physical-corridor189/README.md) 在越线集合上重排，得 \(O(W^{-2\alpha})\) 及常数权，\(\alpha>0\) 只依赖固定几何。任何给 \(C,T\) 后抽的消息 \(S\) 都可替换上式的 \(C\)。故以损失至多 \(2\eta_C\) 有 \(P_T^{Y\mid S}(Y)\le2\rho_T(Y)\)。密度在真样本点取值。

## 3　所有内移切口的联合代价

给 \(T,C\) 后用 \(p\) 表示真密度，\(\rho_C=P_T^{Y\mid C}\)。记
\[
 D_m=\frac{p(B_1,\ldots,B_m)}{\prod_{j=1}^m p(B_j)},\qquad
 Z_m=D_m^{-1}\prod_{j=2}^m\frac{K_j(Y)}{\rho_C(Y)},\quad Z_1=1 .
 \tag{FXI10}
\]
由 FXI4，在保留 \(Y\) 时，真律相对先取真 \((Y,B_1)\) 再独立抽其它 \(B_j\) 边缘的密度仍是 \(D_m\)。在后一个积律里，给 \(Y\) 后每一因子的期望为一，因为 \(\int K_j(y)p(B_j)dB_j=\rho_C(y)\)。故对逐个增加 \(B_j\) 的真滤过，\(Z_m\) 为均值一的非负鞅。也可直接对其首次超过 \(1/\epsilon\) 的事件逐项积分，总概率至多 \(\epsilon\)。在两向并用 FXI8–9 得
\[
 \boxed{\quad D_m\ \ge\ \epsilon(c_\epsilon W)^{m-1}
 \quad(2\le m\le k_\nu,\ \nu=t,x),\quad c_\epsilon=\epsilon b_\epsilon/2,\quad}
 \tag{FXI11}
\]
同根概率至少 \(\delta-5\epsilon-o(1)\)。可沿实际偶格逐层放至 \(k_\nu=\lfloor cL\rfloor\)，或在任一预定的递增子列中重新起算。未要求所有不同子列同时命中。

特别地，给定同一对 \(C,T\) 后，切口的总相关量是联合律到边缘积的 KL。其平均有
\[
 E_\Sigma\log D_m
 \ \ge\ (\delta-5\epsilon-o(1))\big[(m-1)\log(c_\epsilon W)+\log\epsilon\big]-1 .
 \tag{FXI12}
\]
此处取 \(W\) 足够大使方括号非负，负部用 \(E_\Sigma(1/D_m)=1\)。这一步单独仍会受短程相关影响。下面将切口间隔加大到能用正时热表的范围，再问同一对公共墙至少要告诉这些切口多少内容。

## 4　正时短移与共用消息

### 4.1　哪些切口可以在给外部后合看

取根上互相相隔至少 \(a/k\) 的 \(k\) 对切口，\(a>0\) 固定。两侧预留窄带等距内移即可。置 \(B=(B_1,\ldots,B_k)\)，
\[
 Z=\log\frac{p_T(Y,B)}{\rho_T(Y)\prod_j p_T(B_j)},\qquad
 E_{\Sigma^T}{\rm TV}\left(P_T^{Y,B},\rho_T\otimes\bigotimes_j P_T^{B_j}\right)=o(1)
 \tag{FXI13}
\]
在下列宽度范围成立，固定常数 \(c>0\) 充分小，
\[
 \begin{array}{ll}
 \nu=t:&2\le k\le c(\log W)^{1/3},\\
 \nu=x:&2\le k\le c\log\log W .
 \end{array}
 \tag{FXI14}
\]
因此 \(\Sigma\{Z>\log2\}=o(1)\)。FXI13 的积没有给公共墙。先用 FXI5 换回各 \(P_i\)，真联合和各边缘总费用 \(O((k+2)/W)\)。

沿 \(t\)，各横墙按两张实际的 \(t\) 截面处理，在 \(Y\) 的固定时间包络内保留两端真桥。用 [NT7](../physical-transfer188/README.md) 于 \(O(k)\) 个分点，最短间距至少 \(a'/k\)，将所有分点换成各号的独立 \(f_i^2\) 片，再补同端点真桥。在比较律中 \(Y,B_1,\ldots,B_k\) 独立。各自换回真实边缘的 TV 至多联合换律的 TV。对正常号变差平方和及越线平均有
\[
 \sum_i {\rm TV}\left(P_i^{Y,B},\sigma_i\otimes\bigotimes_jP_i^{B_j}\right)^2
 \le C(k+2)^2 e^{C k^3},\qquad
 E_{\Sigma}\big[{\rm TV}_{F_t}\big]\le C(k+2)e^{C k^3}/W .
 \tag{FXI15}
\]
末项用 \(\sum a_i^2\le C_0\)，\( {\rm TV}_{F_t}\) 取左式对应号的 TV。常数吸收有限例外。由 \(W\le C\sqrt X\) 及小 \(c\) 保证 NT7 的热尾下端，右边趋零。没有在 \(a_{\rm lat}\) 处套用 NT7。

沿 \(x\)，直接用 [NC36–41](../physical-corridor189/README.md) 的全室网格比较，按越线集重排，给号误差上端为
\[
 C e^{Ck^3}W^{-2\alpha_k},\qquad \alpha_k\ge e^{-C'k}.
 \tag{FXI16}
\]
各条竖切口及 \(Y\) 在共同短时间窗内，两两沿 \(x\) 隔开。将每对切口重新合并到本号联合边缘至多多付 \(k\) 次相同的联合比较，吸收到 \(e^{Ck^3}\) 的常数中。选 \(cC'<1/2\) 即可。这个方向不能直接沿用 FXI15 的幂，因为原号仍按 \(t\) 轴取。

### 4.2　任意压缩也必须付的费用

现在固定每向一张 FXI14 的网。给 \(T,C\) 用一份私有随机数抽 \(S\)，所有 \(j\) 共用它。两向可用不同的 \(S\)。每个预测器只读 \(T,S,B_j\)，输出内室上的一个概率密度 \(q_j\)，允许逐层、逐格、逐 \(j\) 改变。压缩后不要求 \(B_j\) 仍构成马尔可夫链。可以将任意公共随机种子先固定并在最后平均。下文消息先取有限字母，可作随机编码。对可数或连续消息，有相应条件密度且信息有限时公式相同。全边 \(C\) 自身可直接用于下一段的总相关式。

给 \(T,S\)，密度用 \(p_s\)，\(\rho_s=p_s^Y\)。写 \(G_S\) 为给 \(T,S\) 后 \(Y,B_1,\ldots,B_k\) 的总相关信息密度，
\[
 G_S=\log\frac{p_s(Y,B)}{\rho_s(Y)\prod_jp_s(B_j)},\quad
 U_j=\frac{q_j(Y)}{\rho_s(Y)},\quad
 \theta_j(s,y)=\int \frac{q_j(y\mid T,s,b)}{\rho_s(y)}\,p_s(b)\,db .
 \tag{FXI17}
\]
\(p_s(b)\) 是第 \(j\) 个切口的边缘。所有比值只在实得支撑上使用。原有限格严格正，给 \(T,S\) 的边缘也对各组的概率 Haar 底等价。以 \(Y\) 的边缘积分，\(E_\Sigma\theta_j=1\)。由 FXI17 中的积律，逐项先积各 \(B_j\) 再积 \(Y\)，得
\[
 E_\Sigma\!\left[e^{-G_S}\prod_{j=1}^k
           \frac{1+U_j}{1+\theta_j(S,Y)}\right]=1 .
 \tag{FXI18}
\]
这要求的是**每个 \(j\) 自己的一份切口**。让 \(q_j\) 随意看到所有其它切口会破坏等式。

两次 Markov 加对数凹性，除 \(2\epsilon\) 概率外，
\[
 \sum_j\log(1+U_j)\le G_S+\log(1/\epsilon)+k\log(1+1/\epsilon).
 \tag{FXI19}
\]
与 FXI8–9 合用。把真实核被低估的损失截到 \(\log W\)，写
\[
 L_j=\min\{\log W,\,[\log(K_j(Y)/q_j(Y))]_+\},\qquad
 L_j\ge\log(c_\epsilon W)-\log(1+U_j).
 \tag{FXI20}
\]
\(W>1\)，预测为零时取上截点。右边可能为负，仍有下端。故以至少 \(\delta-7\epsilon-o(1)\) 的概率在两向同根有
\[
 \boxed{\quad G_S+\sum_j L_j\ge k(\log W-C_\epsilon).\quad}
 \tag{FXI21}
\]
这一步在任一预选网成立，包括格步网，不要求 FXI13。用 \(S=C\) 可令 \(q_j=K_j\)，FXI11 另能给所有前缀的同根论断。

### 4.3　从切口间的相关量到一份墙消息的实际大小

在 FXI14 的网内，对任意变量 \(U\) 写 \(\imath(S;U)=\log[p_T(S\mid U)/p_T(S)]\)，省略共同条件 \(T\)。令 \(J=\imath(S;C)\)。按密度相除有
\[
 G_S=Z+\imath(S;Y,B)-\imath(S;Y)-\sum_j\imath(S;B_j).
 \tag{FXI22}
\]
每个交点的成对贡献恰好被扣去。对 \(V=Y,B_1,\ldots,B_k\) 各有 \(E e^{-\imath(S;V)}\le1\)。给 \(C,T\) 后消息独立于 \(Y,B\)，也有 \(E\exp(\imath(S;Y,B)-J)\le1\)，直接将分母的编码概率约去即可。对 \(k+1\) 项的负指数先作算术平均再用一次 Markov。因此除 \(2\epsilon+o(1)\) 的概率外
\[
 G_S\le J+\log2+(k+2)\log(1/\epsilon).
 \tag{FXI23}
\]
用到 FXI13 的只是 \(\{Z>\log2\}\)。本式没有把趋零的 TV 放大 \(e^J\) 倍。

综合两向，仍在越线权抽得的同一普通根及消息试验中，
\[
 \boxed{\quad
 \Pr_\Sigma\left\{J_\nu+\sum_{j=1}^{k_\nu} L_{\nu,j}
   \ \ge\ k_\nu(\log W-C'_\epsilon)\quad(\nu=t,x)\right\}
 \ \ge\ \delta-11\epsilon-o(1).\quad}
 \tag{FXI24}
\]
若消息至多 \(R\) 种，给 \(T\) 后 \(J\le-\log p_T(S)\)，故 \(\Pr\{J>\log(R/\epsilon)\}\le\epsilon\)。取两向各自 \(R_\nu\)，再失 \(2\epsilon\)，由 FXI20、24 对任一 \(0<\gamma<1\) 同时有
\[
 \frac{\#\{j:K_j(Y)\le W^\gamma q_j(Y)\}}{k}
 \le\frac{C'_\epsilon+\log(R/\epsilon)/k}{(1-\gamma)\log W}.
 \tag{FXI25}
\]
这给结果中所说的绝大多数切口。若允许无限消息且 \(E_\Sigma\sum_j L_j=o(k\log W)\)，则由 \(E_\Sigma[J]_-\le1\)，每个方向的 \(E_{\Sigma^T}I_{P_T}(S;C)\) 至少为 \((\delta-o(1))k\log W\)，先固定 \(\epsilon\)，再让它趋零。上端只需关心预测低估真核的方向。

## 5　只读原片和原作用的上端检验

用 \(t\) 向内移，在所有 \(2\le k\le k_{\max}=1+\lceil(1+\log X)^{1/3}\rceil\) 上预排 FXI13 的规则几何。对每个 \(k\)，任取一份读 \(C,T\) 的编码，至多 \(\lfloor e^{k^4}\rfloor\) 个字母，再取上述预测器。令
\[
 H_k=\frac1k\sum_{j=1}^k {\bf1}_{K_j(Y)>2q_j(Y)},\qquad
 \lambda(dT)=\frac{\mathcal X}{h}
 \big[(\omega_{r+h}-\omega_r)_+\big]_T(dT),\qquad
 \mathcal B=\lambda(dT)P_T .
 \tag{FXI26}
\]
\(H_k\) 可对消息私币平均。\(K_j\) 由给闭框的真作用积分求得。这个密度比试验不读号。按 [FP43–45](../physical-polar189/README.md)、FC18–19 取第一段 \(0,1/8\)，第二段 \(3/8,1/2\)，第二段再平移 \(h=1/8\)，电闭合在 \(7/8\)。\(\mathcal X\) 是普通调平单位迹，四片律 \(\omega\) 皆用普通分母。必须在四片上先取正部，再投到 \(T\)。于是 \(\|\mathcal B-\sum_i a_iP_i\|_{\rm var}\le C\)。

取 \(\epsilon=\delta/80\)，在 FXI14 的上端选 \(k=\lfloor c(\log W)^{1/3}\rfloor\)，\(c\le1/4\) 再满足 FXI15。若 \(W\) 足够大，\(k\ge2\) 且 \(\log R\le k^4\le k\log W/64\)。用 FXI25 的 \(\gamma=1/2\) 并令 \(W>4\)，有 \(E_\Sigma H_k\ge\delta/4\)，常数对所有编码及预测器一致。因为 \(0\le H_k\le1\)，
\[
 W E_\Sigma H_k\le\mathcal B(H_k)+C,\qquad
 W E_\Sigma H_k\le C+C\sqrt{X E_P H_k}.
 \tag{FXI27}
\]
后一项对正常号用 \(p_i\ge c_0/X\)、\(\sum a_i^2\le C_0\) 与 Cauchy。小 \(W\) 吸收到常数即得
\[
 \boxed{\quad
 W\le C_\delta\left[1+
 \max_{2\le k\le k_{\max}}\ \inf_{S,q}
       \min\{\mathcal B(H_k),\sqrt{X E_P H_k}\}\right].\quad}
 \tag{FXI28}
\]
每个 \(k\) 都可用任何特定可行方案。也可将费用中的 \(H_k\) 换成两倍的逐切口平均 \({\rm TV}(K_j,q_j)\)，因为给 \(C,T,B_j,S\) 后的真 \(Y\) 律为 \(K_j\)。允许随机消息不会改变这个证明。若只给每网 \(X^A\) 种消息，\(A>0\) 固定，在 \(W\ge \exp(C_A(1+\log X)^{3/4})\) 时仍有 \(\log R\le k\log W/64\)，故用这一上端代替 FXI28 方括号中的一也成立。该换档没有得到统一常数。

**为何没有把未知号直接当成消息。** \(F_t\) 本来就由外部两片确定，给了它仍须付 FXI24 的费用。\(F_x\) 读满 \(t\) 周，取竖墙作 \(C\) 时并非其函数。下节允许用 \(F_x\) 作消息，代价改由多室分担。给号后有低秩的单片热窗，也没有直接给出相交条件下的低损预测。将 \(C\) 的任意连续值无损装进一枚实数，不能用有限字母的 FXI25。

## 6　允许横向完整号，按多个平移室摊还

实际的 \(F_x\) 能看见整周。以下不要求消息来自公共墙。取一个至多 \(R\) 个值的 \(S\)，可依赖**全场**，包括所有内室和切口，也可随机化。特别可取 \(S=F_x\) 或有限张其它方向的号表。只抽一次，所有位置和切口共用这一个值。此时不能在给 \(S,T,C,B_j\) 后将真内室律认作 \(K_j\)。仍将原作用内核 \(K_j\) 在原样本的值用来作比较。

沿 \(t\) 内移，取 FXI14 允许的 \(k=\lfloor c(\log W)^{1/3}\rfloor\)。在 \(t,x\) 平面取一张固定的 \(m_t\times m_x\) 网，按网平移整只 \(R_*\)，间隙严格为正，横向各室在同一时间带，纵向各排也留正隙，避开 \(T\) 的两片。这里可用两片所切的两条弧，因 \(T\) 仍在每个闭框之外。比如两宽严格小于 \(1/16\)，可在短弧放 2 排，长弧放 14 排，每排 16 室，\(m=m_tm_x=256\)。网格先固定整步余量。记室号为 \(l\)，每室可用自己的预测器 \(q_{lj}(Y_l\mid T,S,B_{lj})\)。按 FXI26 取 \(H_{k,l}\)，这些事件可读全场，不调用给 \(S\) 的重新填桥。

全部试验仍用同一 \(\Sigma\)。由 [XD9](../physical-diagonal176/CUTS.md) 的偶移和 SS12，平移后反读的 \(Y_l\) 行与 \(Y\) 行，按普通号平均的 TV 之和为 \(O_m(1/X)\)。用 NT4 换到越线权即有
\[
 \frac1W\sum_{i\in S_\delta} a_i d_i(Y_l)\ge\delta-O_m(1/W),\qquad
 E_{\Sigma^T}{\rm TV}\left(P_T^{Y_1,\ldots,Y_m},\bigotimes_l P_T^{Y_l}\right)=o(1).
 \tag{FXI29}
\]
后一式先以 XD67 在给号后分开 \(T\) 和各时间排，再在每排用 NC4、39 沿 \(x\) 逐室分开，最后用 FXI5 的第一步还原各个给 \(T\) 边缘。固定个操作，误差仍趋零。特别 FXI5、8 的证明对每个位置可以在**同一越线集合**上做，第一项下端只需用该集合的平均可分度。FXI13、15 同样成立。各位置的大密度事件无需交集。

固定一室，省略 \(l\)。记 \(d=[\imath(S;Y)]_+\)。由于 \(S\) 允许用到 \(Y,B\)，给 \(S,T\) 后的部分密度可能为零。FXI18 的等号改成 \(\le1\)，将真实支撑放大到积律全支撑即可，\(E\theta_j\le1\) 也足够。FXI19 不变。在 FXI8 事件上 \(\rho_s(Y)=\rho_T(Y)e^{\imath(S;Y)}\)，因而
\[
 L_j\ge \log(\epsilon b_\epsilon W)-d-\log(1+U_j),\qquad
 G_S\le\log(R/\epsilon)+(k+1)\log(1/\epsilon)+\log2 .
 \tag{FXI30}
\]
第二式在除 \(2\epsilon+o(1)\) 的事件外成立。直接在 FXI22 用 \(\imath(S;Y,B)\le-\log p_T(S)\) 以及 \(k+1\) 个负指数的算术平均，无须 \(J\)。联用 FXI19 和 \(\sum L_j\le k\log2+kH_{k,l}\log W\) 得
\[
 \Pr_\Sigma\left\{
 H_{k,l}+\frac{\min(d_l,\log W)}{\log W}
 \ge 1-\frac{\log R}{k\log W}-\frac{C_\epsilon}{\log W}
 \right\}\ge\delta-7\epsilon-o(1).
 \tag{FXI31}
\]
这里 \(d_l=[\imath(S;Y_l)]_+\) 专指信息密度正部，中心行距仍写作 \(d_i(Y_l)\)。超过 \(\log W\) 的部分可截去，因为余下右侧至多一。

给 \(T\) 后写 \(Z^\square\) 为所有 \(Y_l\) 的联合密度除以边缘积的对数，\(G^\square\) 为再给 \(S\) 后的对应量。FXI22 的同一消元给
\[
 \sum_l\imath(S;Y_l)=Z^\square+\imath(S;Y_1,\ldots,Y_m)-G^\square,\qquad
 \limsup \frac{\sum_l E_\Sigma\min(d_l,\log W)}{\log W}
 \le \limsup\frac{\log R}{\log W}.
 \tag{FXI32}
\]
确实，FXI29 使 \(Z^\square\le\log2\) 除去 \(o(1)\) 质量。\(E e^{-G^\square}\le1\)，联合信息项至多 \(-\log p_T(S)\)，各负部的均值不超过一。取 \(\log(1/\epsilon)\) 和 \(\log(R/\epsilon)\) 为前两项的门槛，删去的部分按 \(m\log W\) 支付。先取上极限，再让 \(\epsilon\) 趋零即得。

将 FXI31 按位置平均，若 \(\log R=O(\log W)\)，有
\[
 \boxed{\quad
 \liminf\frac1m\sum_{l=1}^m E_\Sigma H_{k,l}
 \ge \delta-\frac1m\limsup\frac{\log R}{\log W}.\quad}
 \tag{FXI33}
\]
特别在 \(W\ge X^\theta\) 支上，给横向完整号 \(S=F_x\) 后右侧仍至少为 \(\delta-1/(m\theta)\)。若在所有预排网的 \(H_{k,l}\) 位置平均上证明 FXI27 的任一右侧为 \(O(1)\)，则
\(\limsup\log(1+W)/\log X\le1/(m\delta)\)。这是带实测条件的幂次上端。与 FXI28 的区别在于这里一份消息可直接看整场，必须扣掉它本身给内室的信息。不可在每个位置重选一张不同的号表再只付一次 \(\log R\)。不过同一个 \(F_x\) 可以在各室当地两张完整切片上按同一规则读取。XD9 和 SS12 给任意预排偶移的普通改号概率 \(O(1/X)\)，用 NT4 在 \(\Sigma\) 下改号概率 \(O(1/W)\)。对 \(m\) 处合并后仍为 \(o(1)\)。故各室在当地读横号所得的有界 \(H_{k,l}\) 也满足 FXI33。这个换读只针对号，无权把完整横墙的原核也搬过去。

可实际取 \(q_{lj}\) 为给 \(T\)、实测 \(F_x\) 和 \(B_{lj}\) 的普通 \(Y_l\) 条件密度。它由原面权在相应号事件上积分给出。对这个选择，若对所有网和室
\(\mathcal B\{K_{lj}(Y_l)>2q_{lj}(Y_l)\}=O(1)\)，上述幂次上端就成立。真实条件律在再给公共墙时可能变化。FXI9 只给固定短墙的单独比较，没有证明这里的尾上端。

## 7　独核长圆费用及边界

按 [IW2、6–14](../physical-interface190/README.md) 的布局，取空间缺口内 \(0<r<1/2\)，长圆时间 \(T'\ge2\)（与本稿的外片 \(T\) 区分）。令 \(A_q\) 为普通 \((q,1,1)\) 截面在共同扣除下按一周计的最大指数正部，\(A_*=\max_{q=r,3r/2,2r,1} A_q+(1-r)A_1\)。核对如下。

1. 在 \(x\) 读静态 \(t\ell\) 时，长度 \(q\) 的磁迹改从 \(t\) 读为普通带 \(C_\ell\) 的迹。G3 控制 \(\sum v^2 e^v\)，PE4 在时间 1、2 给共同 \(H_{2,n}+O_r(1)\)。由割线和二阶导，在时间 1 的一阶导为 \(O_r(1)\)。沿已知实谱积分二次，IW6 的误差为 \(O_r((1+T')^2e^{T'A_q})\)。G7 用 \(r,3r/2,2r\) 的组合恰消主项。长度 \(1-r\) 的其余核必须再付最大根。沿 \(x\) 由 G6 对任意正长取长极限，再用普通压强逐轴单调，费用至多 \(e^{(1-r)T'A_1}\)。[NW11](../physical-weld187/README.md) 的 \(tg\to t\ell\to t\ell+x\ell\to x\ell\) 前两次只改 \(x\) 电闭合，静态行含 \(t,\ell\)。末步在 \(t\) 看 \(x\ell\)，静态行含 \(\ell\)，两处真空隙付奇热迹常数。这给 IW7–8 的合并上端。去掉所有缝后就没有这些奇热迹上端。
2. IW9 将窗内 \(|e^{vs}-1|\) 付 \(v|s|e^{vA_1}\)，窗外只作用于 \(V\)。IW10 的逐点式来自 \(|W_\eta-P_i|\le W_\eta-H_i+|H_i-P_i|\) 与 \(P_i f_i=f_i\)，其中 \(H_i=W_\eta\circ{\bf1}_{F=i}\)。将 \(W_w f_i-f_i\) 的平方和按 IW9 支付。于是每次切首隙的误差只用固定短端平方和与右侧长核的算子范数。递推中左乘的是概率 \(\sigma_i\)，得到 IW11 的一次步数损失。真实桥内部保留。
3. IW12 对两处空段 \(1,1+h\) 相换作差，\(h=1+j\eta\)。窗内的一阶 Taylor 余项除以 \(h\) 后至多 \(C(1+h)s^2e^{(1+h)A_1}\)，窗外用时间 1 热尾。与 FP8–10 一样，迹类误差先拆秩一向量，再对两端取绝对值。非对角质量和对数矩阵分别付 HS，余下弧付算子范数。对角恢复行时由 IW11 和 \(\sum a_i^2=O(1)\) 支付。\(T'=2w+3+j(w+2\eta)\)，故 \((1+T')^2/h=O_{\eta,w}(1+j)\)。末份先取奇投影，再对倒数第二份取差，IW14 的指数仍含 \((w+2\eta)A_*j\)。这个推导没有自动消掉大根。本稿 FXI13–25 改在同一单位圆上用正时分点，所得是原场预测的必要条件，未借用任意长圆的一致小误差。

## 8　反向表、物理对照和复算

**两向可同时达到对数费用。** 取 \(G=\mathbf F_2^m\times\mathbf F_2\)，\(N=|G|\)，\(\chi_j(u,b)=(-1)^{j\cdot u+b}\)。每个 \(j\) 有正负两种号，各复制 \(N\) 份，每号权 \(1/N\)。给定号 \((j,s)\)，令 \(D_{k^2}\) 相对均匀底密度 \(1+s\lambda\chi_j\)，\(0<\lambda<1\)。由外向内走到 \(D_0\)，每步概率 \(1-\eta\) 抄前值，概率 \(\eta\) 重抽均匀，\(0<\eta\le 1/(4k^2)\)。令 \(Y=D_0\)。每个 \((a,b)\in\{1,\ldots,k\}^2\) 有独立均匀 \(K_{ab}\)，按与两个坐标递增相容的次序给 \(r(a,b)\in\{1,\ldots,k^2\}\) 编号。横墙 \(H_a\)、竖墙 \(V_b\) 分别为
\[
 H_a=(K_{ab})_b,\qquad V_b=(K_{ab}+D_{r(a,b)})_a .
 \tag{FXI34}
\]
翻转所有 \(D\) 的末位，将正负号交换。固定 \(H_k\) 或固定 \(V_k\)，对面各墙在未给公共墙时独立均匀，整族与 \(Y\) 独立。每对相交墙恢复一个 \(D_r\)，其余未配对坐标是独立均匀掩码。两种单向链都满足 FXI4，且所有可见变量 \(H,V,Y\) 给号后联合密度严格正。真内核为 \((1-\eta)^r\delta_{D_r}+(1-(1-\eta)^r){\rm Unif}(G)\)。在整条链不重抽的事件上，每个密度比至少 \(3N/(4(1+\lambda))\)。此事件概率至少 \(3/4\)。当 \(\delta\le3\lambda/4\) 时 \(W=N,\ \sum a_i^2=1\)。传完整的公共墙恰用 \(k\log N\) 信息，预测无损。若只传其中 \(l\) 项，\(l\) 个配对可以无损，余下取本号边缘，在不重抽事件上每项损失为 \(\log N+O_\lambda(1)\)。两向能同时出现这个量级。

整份记录是从 \(D_{k^2}\) 经过共同随机核产生的。按 NP46 的 Walsh 求和，双窗差张量的变差质量至多 \(8\lambda^2\)，复制号已按真权计。加固定 \(h\) 份同号侧信息，展开 \(\prod_{l=1}^h(1+s\lambda\chi_j(d_l))\)，逐项先积最后两份独立均匀底，费用至多 \(8\lambda^2(1+\lambda)^h\)。抽象表没有给普通多轴正转移、四维 Wilson 面、全号完整截面或原史，不能拿作物理反例。它防止只靠盲墙、切口独立、中心平方与内核 Markov 性宣称矛盾。

物理对照沿 [FP §9](../physical-polar189/README.md)、[NC §5](../physical-corridor189/README.md) 和 [原式 (29)、(54)–(60)](../physical-stride168/INPUT.md)。

* 紧致 \(U(1)\) 每个固定物理盒先加细，\(\beta=B_0\log(1/a_{\rm lat}), B_0>8\)，保留磁分量。\(v_s=\coth(\pi s/32)\)，一色或三独立色 \(q=1,3\) 的 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^q<1\)。二元检验没有把连续平坦角量化成真离散号。
* 固定耦合三色 Maxwell 在 \((x,Y_1,Z_1)\) 上取热周 \(\rho x\)，逐形状连续化并保留整数电磁通量。\(a_{\rm lat} E_\gamma=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\)。固定 \(Y_1,Z_1\) 延长 \(x\)，热秩有界而 \(Y_1E_\gamma\to0\)。固定 \(Z_1\) 取 \(x=Y_1\to\infty\)，有 \(Y_1E_\gamma\to2\pi\)，通量因子按 \([x/(\rho Z_1)]^3\) 增长，三时比 \(64/27\)。同比方盒的反动量双模 \(4\pi<32\)。
* 两味伴随 Dirac 的形式两圈因子 \(2-40u\) 在 \(1/20\) 消失，不决定 Banks–Zaks 红外相。固定形状有限共形正热迹含两档不同正根 \(u,v\)，重数 \(p,q\) 时三迹差有 \(pquv(u-v)^2>0\)。热 \(\mathcal N=4\) 的平坦方向、换轴反周期自旋结构和正热迹需另验，周期超迹不能替代。
* 固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界点给 \(Z_c/u_n\to0\)，固定裸热层数给 \(N_\tau a_{\rm lat}\to0\)。\(\beta\asymp\log L\) 下 \(4\sin^2(\pi/L)\ll1/\beta\)，紫外模 \(8\sin^2((\pi/2)/2)=4\) 不控制低根。保留原同色保和、共同 Gram、两种时间、\(d\chi\)、有序色括号及全部混合项。信息、压缩和裸格步均没有物理质量单位。

在本目录或项目根执行

~~~sh
python3 -IB check.py --lean
python3 -IB math_tools/handoffs/2026-12-15/physical-incline191/check.py --lean
~~~

[check.py](check.py) 用标准库复算原边几何、正马尔可夫链、随机编码、首次事件、双向有限反表、短时费用和物理标尺。[Audit.lean](Audit.lean) 用只读 Lean 4.32.0 与 Mathlib 单线程检查有限代数和误差方向，警告作错并逐条核验公理。本次复算核了 451,584 个基本面、1,792 个正链前缀、1,920 个随机编码原子及 256 张可读全场的二元编码表。后者有 248 张使 FXI18 在扩大支撑后成为严格不等式。Lean 共 63 条有限引理。原面分解、可测选择、上游谱和极限由正文及所引条目承担。未产生生产样本。FXI28 右端在原史上尚无常数上界，本文没有排除 \(W\to\infty\) 或 \(D_g\to\infty\)，没有给出无界支退出、单尺度 32 或指定相物理正隙。
