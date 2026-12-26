# 第 182 轮狄拉克　从总作用读号到两个小盒读号

2026-12-17。编号 DMO。接 [原式 (29)](../physical-stride168/INPUT.md)、[DY1–8、35–36、40–41、103](../physical-energy180/README.md)、[DZ1–5、14–23](../physical-thermal181/README.md)、[CR1–7](../physical-cross181/ROOT.md) 和 [TU25–26](../physical-tube181/README.md)。下面的概率均在同一有限原格上定义。

## 短报告

把基本面作用均分给相邻四个格胞。总作用 \(x=\beta S/L^2\)。一块格胞的份额除以其体积分数后记为该块作用。在第一室的 \(x_1,t\) 平面内，取一只半圈乘半圈的盒，作用记为 \(I\)。另一块沿时间取对面的四分之一圈，空间全取，作用记为 \(O\)。这两个实数在 CR 第一对无条件壳的内外分别可读。

**可只测一张两实数联合表。** 记 \(J\) 为 \((I,O)\) 的真实联合律。取任意长 \(M\) 的实区间 \(D\)，把表限制在 \(D^2\) 得次概率 \(J_D\)，不重新归一。对任意次概率 \(P\)，记
\[
 {\cal H}_k(P)=\int\min\{d(P\otimes P),\,k\,d(P\otimes P)^\times\}.
\]
上标交换两份的第二坐标。\(M=X+O(1)\) 是号数。若 \(A\) 为原两片号，\(Q=E|e_A-E[e_A\mid x]|^2\)，则
\[
 \boxed{\quad
 \sup_{|D|=M}{\cal H}_{M^2}(J_D)
       \le \sum_j p_j^2+C Q^{1/4}.
 \quad}
\]
故一张这样的表留有正重叠即给 \(\liminf Q>0\)。既不用首谐波和双热圆的上端，也不用完整壳的交比。DMO43–47 给有限格分箱的误差方向。DMO48–52 另给不选实区间的加权版本，右端的 \(Q^{1/4}\) 改为 \(Q\)。

**若继续测完整壳，原来的指数可改成幂。** 记 \(H\) 为 CR 第一对壳的 \({\cal H}_1\)，或直接取 \({\cal H}_1(J)\)，\(Z\) 为 DY24 的轴向首谐波。对任意固定 \(h_0>0\)，有
\[
 \boxed{\quad H\ge h_0
     \quad\Longrightarrow\quad
 Q\ge c_{h_0}(1+E|Z|/M)^{-3}.
 \quad}
\]
只付一阶绝对矩。证明还给出任何递增凸函数下 \(|I-O|\) 与 \(|Z|\) 的双向比较，及所有固定非零四维格动量的同类上端。若 \(H\) 留有正量而 \(Q\to0\)，第一谐波在单根角亏损和七批亏损中被迫进入 \(0<\lambda\le C Q^{2/3}/(M^2L^2)\)。对每个真实整数 \(n\) 都有 \(Q\le C_h(n)+C(1-\Gamma_n)\)。取 \(n=m_A\)，若上面的实测量迫使 \(Q\) 留正下端且 \(C_h(m_A)\to0\)，就得原式 (29) 的固定下降。

**新用到的原作用事实。** 在每次对折的两只子盒上，给定贯穿全盒的一对对径端片后，两份作用独立同律。其均值为父盒作用。用一批严格内侧的时间边作相反的两次条件倾斜，可以在几乎全部质量上把父盒密度下控为子盒密度的平方乘常数。沿两次切分传播的是**同一个**实轴读号函数。父盒某个号的正确集合可以碎成任意多段。

**不用壳时还有一次幂。** DMO57–58 改测两只互补时间半圈的标量联合表。其交换重叠留正量就有 \(Q\ge c(1+E|Z|/M)^{-1}\)。两只半圈相接，不能用第一室壳的重叠替换这项输入。

**首谐波的原格上端。** DMO59–70 把小立方盒全部平移。远处两盒的协方差有同一项，在非零模上精确消去。只用原短时 B1、B17、XT4 及 U92，在 \(q\asymp(\log X)^{1/3}\) 时，原点压强对称差 \({\cal P}(\lambda)=O(q^4)\) 给 \(\sigma\le Cq^2/\lambda\)。另接 DA1 的逐点无源斜率档，得 \(\sigma\le C[1+L^2(1+\log\beta)^C/(\beta^2(\log X)^{2/3})]\)。此项是原历史上对非零模的上端，尚未到 \(O(M)\)。

尚未在指定 Wilson 历史上证明表重叠、完整壳重叠或原号的末时刻七批上端。没有排尽普通 S1、极慢支或零标记堆积，没有推出单尺度 32 或物理质量隙。

## 1　同史及几何

保留原支撑相、原尾、首根一份、共同四体积减法、完整 Gauss 迹、通量、动量及整数重数。先固定有限物理前缀、几何、精度，在充分晚的参考外盒中取相容充分细格，随后扩外盒，最后增物理层。普通 S1 无界支的首根归零热表 \(K_j\) 在空间 \(u_j(4,8,32)\) 读，\(u_j=2^j u_0\)。工作圆沿用 DY3 的有界 \(c\)，四边同长。
\[
 \begin{gathered}
 X=K_j(1)^2/K_j(2)\to\infty,\quad
 X[K_j(1)K_j(3)/K_j(2)^2-1]=O(1),\\
 La_{\rm lat}=16u_j,\quad 8\mid L,\quad V=L^4,\quad
 L\ge X^4,\quad \beta\to\infty,\quad \beta=O(\log L).
 \end{gathered}\tag{DMO1}
\]
每条正边取概率 Haar 单位四元数，反边取逆，实部为基本半迹。每张正向面一次。令
\[
 \begin{gathered}
 S=\sum_p(1-\Re U_p),\quad d\rho=e^{-\beta S}dU/Z_{\rm W},\quad
 y_n=\frac{\beta}{4L^2}\!\!\sum_{p\subset n+[0,1]^4}\!(1-\Re U_p),\\
 Y(w)=\sum_n w_n y_n,\qquad x=Y(1)=\beta S/L^2,\quad
 Z=Y(e^{2\pi i (n_t+1/2)/L}),\quad \sigma^2=E|Z|^2 .
 \end{gathered}\tag{DMO2}
\]
首谐波比 DY24 多一个固定的单位相位。时间片上的空间面各入相邻两步一半，跨时面整入该步。以下所有反射都反射格胞中心，切面经过格点。\(A=a(U_{-L/8},U_{L/8})\) 为 [B11](../physical-bands140/README.md) 的原号，\(h=e_A\)。在实轴上固定原后验众数 \(l\)，同票取最小号，空处任意可测补全。
\[
 \begin{aligned}
 p_j&=\Pr(A=j),\quad a_*=\max_j p_j\le5/(4M),\quad
 p_\circ=\sum_jp_j^2=1/M+O(M^{-2}),\\
 \delta&=\Pr(l(x)\ne A)\le Q\le2\delta,\qquad
 \Pr(A\circ g\ne A)\le2Q .
 \end{aligned}\tag{DMO3}
\]
末式用于保原律与 \(x\) 的变换 \(g\)，只要两端都被 \(l(x)\) 读对即成立。\(p_\circ\) 用 \(\sum_j(Mp_j-1)^2=O(1)\)。

把第一室中心 \(x_1=L/4\) 平移为空间坐标 \(s=0\)。写 \(C(d,m)\) 表圆上中心为 \(d\)、宽 \(m\) 的格胞起点区间 \([d-m/2,d+m/2)\)。未列坐标全取。令 \(B(F)=Y({\bf1}_F)/f\)，\(f=|F|/V\)。
\[
 \begin{aligned}
 T_+&=B\{n_t\in C(0,L/2)\},\qquad T_-=B\{n_t\in C(5L/8,L/2)\},\\
 I&=B\{n_t\in C(0,L/2),\ n_s\in C(0,L/2)\},\\
 O&=B\{n_t\in C(L/2,L/4)\}.
 \end{aligned}\tag{DMO4}
\]
因 \(L/4<\lfloor9L/32\rfloor\) 且 \(3L/8>\lfloor11L/32\rfloor\) 对充分晚的格成立，\(I,O\) 的全部面严格分居 CR1 第一室内壳以内、外壳以外。没有给第二室的过去。两条对折路线是
\[
      x\longrightarrow T_+\longrightarrow I,\qquad
      x\longrightarrow T_-\longrightarrow O .
 \tag{DMO5}
\]
第一步分别沿时间切圆，两条路线的起点不同。第二步到 \(I\) 时沿 \(s\) 轴切圆。到 \(O\) 时把 \([3L/8,7L/8)\) 分为 \([3L/8,5L/8)\) 和 \([5L/8,7L/8)\)，切面在 \(5L/8\) 与 \(L/8\)。每次所用切面都是全格的两张对径片。

## 2　对折时原号可用，标量密度有反向上端

### 2.1　给切片后取号的办法

一次对折中，父盒作用为 \(T\)，子盒及其反射像为 \(B,B'\)。记反射轴的两张固定片上全部切向边为 \(W\)。基本面不会同时触到两个开半圆的未给边。给 \(W\) 后面作用和 Haar 分开，反射逐点保留 \(W\)，交换两半。格胞中落在切面上的面份额在给 \(W\) 后是常量。因而
\[
           {\cal L}(B,B'\mid W)=\mu_W\otimes\mu_W,\qquad
                    T=(B+B')/2.
 \tag{DMO6}
\]
每次沿该轴平移、换轴，把原读号的两张片移入一个开半圆，再反射到另一个开半圆。得到 \(A_1,A_2\)，各与 \(A\) 失配至多 \(2Q\)，给 \(W\) 后独立同律。另用私种子按 \({\cal L}(A_1\mid W)\) 投一票 \(J_W\)，给 \(W\) 后与原场独立。于是
\[
 {\cal L}(J_W)=(p_j),\quad
 \Pr(J_W\ne A)\le\Pr(A_1\ne A_2)+\Pr(A_1\ne A)\le6Q .
 \tag{DMO7}
\]
保留真先验很重要。若每个号在小区间里都另付 \(O(Q)\) 的先验误差，区间增长时会损失下文的幂次。

### 2.2　相反方向的倾斜

以下给出对子盒的原作用估计。用 \(m_W\) 表示一份非负次密度，\(\lambda_W\) 表示给 \(W\) 后 \(T\) 的律。存在统一常数使
\[
 \boxed{\quad
   m_W(u)du\le\mu_W,\quad E(1-\textstyle\int m_W)\le C e^{-cV},
             \qquad \lambda_W(du)\ge c\,m_W(u)^2du.
 \quad}\tag{DMO8}
\]
不要求每个固定 \(W\) 都有大质量。最后一个不等式是测度序。

在 \(B\) 的严格内侧选择时间边，三空间起点均为偶数，去掉距盒界两格以内的边。对所用固定几何，最终至少有 \(c_0 V\) 根，互不共面，其六张面均由本盒收足。给其余原边 \(W_*\)，其中含 \(W\)。按 DY35，令 \(a_i=\beta|\text{六钉}_i|\)，\(b=1/f\in\{2,4\}\)。有
\[
 \begin{gathered}
 B=\nu_*+\frac b{\sqrt V}\sum_i(w_i-E_*w_i),\qquad
 \nu_*=E[B\mid W_*],\\
 w_i\text{ 条件独立},\quad
 q_{a_i}(w)\ \propto\ e^{-w}\sqrt{w(2a_i-w)}\,{\bf1}_{0<w<2a_i}.
 \end{gathered}\tag{DMO9}
\]
零参数按常数。称至少半数 \(a_i\ge3\beta\) 的外部为好。若不足半数，因各坏星的六张面缺损和至少三，必有 \(S\ge c_1V\)。取所有正边都在单位元半径 \(\beta^{-1/2}\) 内，Haar 体积与逐面三角给 \(Z_{\rm W}\ge e^{-C V(1+\log\beta)}\)。故坏外部至多 \(e^{-c\beta V}\)。这一步不把外部当自由边界。

好外部上写 \(K_*(\theta)=\log E_* e^{\theta(B-\nu_*)}\)。在 \(|\theta|\le\sqrt V/(4b)\) 内倾斜把 \(w_i\) 改成 \(q_{d a_i}\) 变量除以 \(d=1-b\theta/\sqrt V\)。小参数有界，大参数的分母只用 \([1,2]\) 即给常数乘 \(\sqrt{d a_i}\) 的下端。因而中心三阶绝对矩一致有界，好根在一段固定区间有统一密度下端，方差有正下端。得
\[
 c_2\le K_*''(\theta)\le C_2,\qquad
 \Pr_*(|B-\nu_*|>\alpha\sqrt V)\le 2 e^{-c_\alpha V}.
 \tag{DMO10}
\]
这里 \(\alpha>0\) 取固定充分小。给任一 \(|u-\nu_*|\le\alpha\sqrt V\)，可选上述范围内的 \(\theta\) 使倾斜均值为 \(u\)。倾斜密度 \(p_{*,\theta}\) 在 \([u-1,u+1]\) 有统一正下端，上端也统一。为核对 DY36 的应用，中心化特征函数在每个固定频窗内与方差 \(K_*''(\theta)\) 的高斯相差 \(O_R(V^{-1/2})\)。每只好根在未缩放变量中含固定质量的公共均匀分量，故对 \(|z|\le c_3\sqrt V\) 的整和特征函数有 \(e^{-c_4 z^2}\) 上端。更高处去掉两只好根后有 \(e^{-c_5 V}\) 上端，两只留下的密度一致有界，按二范与缩放积掉其特征函数的乘积只付 \(C\sqrt V\)。反演得所述上下端，常数不依外部及所选倾斜。

以 \(p_*\) 表好外部的未倾斜密度。对 \(|h|\le1\)，在上述中心范围，恰有
\[
 \frac{p_*(u+h)p_*(u-h)}{p_*(u)^2}
 =\frac{p_{*,\theta}(u+h)p_{*,\theta}(u-h)}{p_{*,\theta}(u)^2}
 \ \ge c_6.
 \tag{DMO11}
\]
不单独估两个平移比。令
\[
 v_W(u)=E[{\bf1}_{\rm good}p_*(u)\mid W],\quad
 m_W(u)=E[{\bf1}_{\rm good}{\bf1}_{|u-\nu_*|\le\alpha\sqrt V}p_*(u)\mid W].
 \tag{DMO12}
\]
对外部混合用 Cauchy，\(v_W(u+h)v_W(u-h)\ge c_6m_W(u)^2\)。两份都只取 \(v_W\) 的次密度，均值的密度为
\[
               2\int v_W(u+h)v_W(u-h)\,dh\ge 4c_6 m_W(u)^2 .
 \tag{DMO13}
\]
这给 DMO8。损失仅在 \(m_W\) 的平均质量中。若在左端也先把两份都截到各自的中心区间，在区间边界会丢掉本证明的点态下端。

## 3　同一个后验众数在两只盒上读号

取任意实区间 \(D\)，其长度为 \(R\)，令
\[
 E_j=D\cap l^{-1}(j),\qquad e_B(D)=\Pr(B\in D,\ l(B)\ne A).
 \tag{DMO14}
\]
给 \(W,J_W=j\) 后，写 \(f(u)={\bf1}_{D\setminus E_j}m_W(u)\)，\(z=\lambda_W(D\setminus E_j)\)。由 DMO8，\(\int f^2\le C z\)。取两份 \(f\)，其均值仍在 \(D\)。若均值不在 \(E_j\)，质量至多 \(z\)。若在 \(E_j\)，用一次反射 Cauchy，得
\[
 \begin{aligned}
 \left(\int f\right)^2
 &\le z+2\int_{E_j}\!\int f(u+h)f(u-h)\,dh\,du\\
 &\le z+2 |E_j|\int f^2 \le (1+C|E_j|)z.
 \end{aligned}\tag{DMO15}
\]
这里 \(|E_j|\) 为 Lebesgue 长度。既没有分箱计数，也无需一号只有一峰。

令 \(\beta_D\) 为丢失的子盒次质量在 \(D\) 中的平均值再加 \(\Pr(B\in D,J_W\ne A)\)，\(\gamma_D=\Pr(T\in D,J_W\ne A)\)。因 \(E|E_{J_W}|=\sum_jp_j|E_j|\le a_*R\)，对 DMO15 取根再对切片与票取平均，有
\[
 \boxed{\quad e_B(D)\le \beta_D+
          C\sqrt{(1+R/M)\big(e_T(D)+\gamma_D\big)}.\quad}
 \tag{DMO16}
\]
在任意至多 \(d\) 重覆盖的区间族上，\(\sum_D(\beta_D+\gamma_D)\le C d(Q+e^{-cV})\)。由 DY103 的 \(Q\ge c\exp(-CV/M^2)\)，任一这里出现的 \(e^{-cV}\) 最终可由 \(Q\) 吸收。若不作这项吸收，可在相应上端用 \(Q+e^{-cV}\)。

令 \(D_i\) 为至多固定 \(d\) 重覆盖、各长至多 \(R\) 的任意可数区间族，\(b_R=[Q(1+R/M)^3]^{1/4}\)。因 \(\sum_i e_x(D_i)\le d\delta\)，第一步平方求和，第二步四次求和，得
\[
 \begin{aligned}
 \sum_i e_{T_\pm}(D_i)^2&\le C_d(1+R/M) Q,\\
 \boxed{\quad \sum_i\big(e_I(D_i)+e_O(D_i)\big)^4
       \le C_d(1+R/M)^3 Q=C_d b_R^4.\quad}
 \end{aligned}\tag{DMO17}
\]
例如次步的平方根项取四次方后只付 \((1+R/M)^2\sum_i(e_T(D_i)+\gamma_{D_i})^2\)。对同一组区间连续应用两步，换组时须在新组上重作第一步。单个 \(D\) 上两只盒的失败总质量至多 \(C b_R\)。这是未条件化的联合质量，不能将它当成给极小区间后的条件错误率。更一般地，固定 \(d_0\) 次等分，格点适配、仍有固定正体积，末只盒 \(B\) 满足
\[
          \sum_i e_B(D_i)^{2^{d_0}}
       \le C_{d,d_0}(1+R/M)^{2^{d_0}-1} Q .
 \tag{DMO18}
\]
后续应用只取两次。未在增长分割深度上使用统一常数。

## 4　一个区间、整条实轴和原壳

### 4.1　用真号只在证明中限制两份原记录

对质量不超过一的表 \(P\)，可连续也可离散，写 \(P^{(2)}=P\otimes P\)，\(\times\) 只交换两份的第二坐标。用任一共同底取密度，记
\[
 {\cal H}_k(P)=\int\min\{dP^{(2)},k\,dP^{(2)\times}\},
       \qquad k\ge1 .
 \tag{DMO19}
\]
保留次质量。如果表的两侧各自经同一种局部读法或私种子后处理，交换和处理对易，\({\cal H}_k\) 只会增加。若 \(P_0\le P\)，则 \({\cal H}_k(P_0)\le{\cal H}_k(P)\)。

现在 \(P\) 是原场的一份次概率在两侧读数上的像，允许原场先乘任意 \([0,1]\) 权。左右各从本侧读一个号。记表质量为 \(s\)，表中任一侧所读的号与真号 \(A\) 不同的总质量为 \(e\)，两侧号表为 \(\pi_{ij}\)。把两侧都读对且真号为 \(j\) 的质量记为 \(m_j\le p_j\)。则
\[
 \boxed{\quad {\cal H}_k(P)\le 2s e+\sum_jm_j^2+
                                \sqrt k\, a_* e .\quad}
 \tag{DMO20}
\]
证明时可把小者权乘回两份原记录，任一份错误至多付 \(2se\)。两份都对且同号至多付 \(\sum_jm_j^2\)。两份都对且真号 \(i\ne j\) 时，真侧用 \(m_i m_j\)，交换侧**只留两边报告**，至多 \(k\pi_{ij}\pi_{ji}\)。小者不超过 \(\sqrt k\, a_*(\pi_{ij}+\pi_{ji})/2\)。对有序号求和，\(\sum_{i\ne j}\pi_{ij}\le e\)。真号无须在任一侧可测。这是 TU26 的次概率用法。

取 \(J={\cal L}(I,O)\)，\(J_D={\bf1}_{D^2}J\)，两端都用 \(l\)。由 DMO17、20，对所有长至多 \(R\) 的区间同时有
\[
 \boxed{\quad
 \sup_D{\cal H}_k(J_D)\le p_\circ+C(1+\sqrt{k}/M)b_R,
 \qquad
 Q\ge\frac{c\, [\sup_D{\cal H}_k(J_D)-p_\circ]_+^4}
                 {(1+\sqrt{k}/M)^4(1+R/M)^3}.
 \quad}\tag{DMO21}
\]
例如 \(k=M^2,\ R=C_0 M\)，只须**一只**这样的区间有固定正重叠。可在同一格先扫描所有区间再取最大的。实际测试不读号、不估 \(l\)，也不读 \(x\)。不知道 \(M\) 的精确加性修正时，阈值用 \(X^2\)、区间长用 \(X\) 仍成立，只改常数。

另一个独立检验是有符号分离和的秩。若表 \(R_0\) 是至多 \(r\) 个乘积有限有符号测度的和，\(p_j^\downarrow\) 为先验降序，用 \(\|\cdot\|_{\rm var}\) 表质量全变差范数，两概率间等于两倍 TV，则
\[
  \|J_D-R_0\|_{\rm var}
       \ge J(D^2)-\sum_{j\le\min(r,M)} p_j^\downarrow-C b_R .
 \tag{DMO22}
\]
把表映到两侧所读的号，真表离 \(\operatorname{diag}m\) 的一范至多 \(e\)。对 \(R_0\) 的像的列空间正交余投影取迹，投影条目绝对值至多一，丢掉的对角质量至多所列先验和，且 \(\sum m_j=s-e\)。因此即使拟合允许负系数，在一段长 \(O(M)\) 的区间内给出显著优于该界的拟合，也给 \(Q\) 固定下端。

### 4.2　不选中心，只看两侧的实际差

令 \(p_R^{\rm gap}=\Pr(|I-O|>R)\)，\(R>0\)。对双份真记录与交换记录，两份自身差有一只大于 \(R\) 时先付 \(2p_R^{\rm gap}\)。两只交叉差都大于 \(R\) 时，在交换律下付 \(k(p_R^{\rm gap})^2\)。余下四个实数之间有三条长度至多 \(R\) 的边连通，故直径至多 \(3R\)。

按第一份 \(I\) 所在的 \([iR,(i+1)R)\) 分组，四个数全在 \(D_i=[(i-3)R,(i+4)R)\)。置 \(s_i=J(D_i^2)\)，\(e_i\) 为该方块中有一端读错的质量。于是
\[
 \sum_i s_i\le7,\qquad \sum_i e_i^4\le C b_R^4 .
 \tag{DMO23}
\]
每组中有一份错误最多付 \(2s_i e_i\)。两份都对且同号跨组共付 \(p_\circ\)，因为第一份所属的窄区间已唯一指定。其余每组至多付
\[
 \min(s_i^2,\sqrt k\,a_* e_i)
    \le s_i^{6/7}(\sqrt k\,a_* e_i)^{4/7}.
 \tag{DMO24}
\]
故由 Hölder
\[
 \boxed{\quad
 {\cal H}_k(J)\le
 p_\circ+2p_R^{\rm gap}+k(p_R^{\rm gap})^2+
 C\left[b_R+\left(\frac{\sqrt k}{M}b_R\right)^{4/7}\right].
 \quad}\tag{DMO25}
\]
若只测 DMO19 在四数直径不超过 \(3R\) 上的积分，可直接去掉两项 \(p_R^{\rm gap}\)。这个有界读数在 \(R=O(M), k=O(M^2)\) 时也是无须选区间的一次检验。

在 CR1 第一室的无条件原壳上，令 \(P_{\rm sh}\) 为两壳联合律，\(D_{\rm sh}\) 为两份外壳互换的正向交比。由 DZ21 的逐面分隔，给壳后可各自在内、外按原条件积补 \(I,O\)，所以
\[
 E\min(1,k/D_{\rm sh})={\cal H}_k(P_{\rm sh})\le{\cal H}_k(J).
 \tag{DMO26}
\]
只在原边完整分隔上作这一步。没有将条件第二室、删中心位后的壳或重配裸点的表代入。对任何 \(k\ge1\)，若 \({\cal H}_k(J)\ge h_0>0\)，取任意满足 \(p_R^{\rm gap}\le c_{h_0}/\sqrt k\) 的 \(R\)，常数充分小，则
\[
 \boxed{\quad Q\ge
      c'_{h_0}(1+R/M)^{-3}\min(1,M^4/k^2).\quad}
 \tag{DMO27}
\]
确实 DMO25 迫使 \(b_R\ge c'_{h_0}\min(1,M/\sqrt k)\)。本式容许用实测的尾概率。特别 \(k=1\) 且 \(Q\to0\) 时，\(|I-O|>c_{h_0}M Q^{-1/3}\) 必有固定正概率。与单用二阶信息给出的 \(\sqrt{\log(1/Q)}\) 档相比，这项使用了两次真实条件反射和 DMO11。

## 5　用一只首谐波控制硬切盒的一阶绝对矩

本节不读号。仅用 DMO2、6 的四轴反射与平移，不借 DZ15 的二阶比较。对复随机量写 \(F\preceq_c G\) 表示对每个凸非减函数 \(\Phi:[0,\infty)\to[0,\infty)\) 有
\[
                    E\Phi(|F|)\le E\Phi(c|G|).
 \tag{DMO28}
\]
有限格量逐格有界。此记号可串联。若 \(F_a\preceq_c G\) 且 \(\sum_a|t_a|\le b\)，则 \(\sum_a t_a F_a\preceq_{bc}G\)，直接用三角与 Jensen。各项无需独立。

### 5.1　给定一对原片，交换一半

固定轴，层号 \(j=0,\ldots,L-1\)，\(N=L/2,\ \theta_j=2\pi(j+1/2)/L\)。取 \(v\) 为只依另三轴位置的任意复权。令
\[
 s_j={\bf1}_{j<N}-{\bf1}_{j\ge N},\quad
 c_r(j)=\cos(r\theta_j),\quad f_r(j)=s_j c_r(j).
 \tag{DMO29}
\]
因 \(c_r\) 关于 \(j\mapsto -1-j\) 为偶，\(Y(v f_r)\) 为两个给切片后独立同律的半圈和之差。给这两只和各加同一份第三个独立半圈和，每份相加后的边缘恰为 \(Y(v c_r)\)。于是
\[
                    Y(v f_r)\preceq_2 Y(v c_r).
 \tag{DMO30}
\]
第三份只用来证明凸序，没有改动 (29) 的两份。若 \(v\) 为定值，\(Y(c_1)\preceq_1 Z\) 用换轴。若需在已有 \(v\) 上新增一轴，先用 \(r=0\)，得 \(Y(vs)\preceq_2Y(v)\)。

以 \(\widehat f(k)=L^{-1}\sum_j f(j)e^{-ik\theta_j}\)。平移 \(f\) 后用模一权平均，有
\[
 \frac1L\sum_{a=0}^{L-1}e^{2\pi i k a/L} f(j-a)=\widehat f(k)e^{ik\theta_j}.
 \tag{DMO31}
\]
对实 \(f\) 可取正负两频得到 \(c_k\)，代价至多 \(1/|\widehat f(k)|\)。逐项合并上下半周及求有限正弦和给
\[
 |\widehat s(1)|=\frac{2}{L\sin(\pi/L)}\ge\frac2\pi,\qquad
 |\widehat f_1(2)|=\frac{\csc(\pi/L)+\csc(3\pi/L)}L\ge\frac4{3\pi}.
 \tag{DMO32}
\]
第二式用 \(2\cos\theta\sin(2\theta)=\sin(3\theta)+\sin\theta\)。从 \(c_1\) 经 DMO30 得 \(f_1\)，经 DMO31–32 得 \(c_2\)，再经 DMO30 得 \(f_2\)。故 \(Y(v f_r)\preceq_C Y(v)\) 对 \(r=1,2\) 成立。首轴取 \(v=1\) 时，两只右端均可用 \(Z\)。

### 5.2　还原任何一段的阶跃

置 \(\tau_a f(j)=f(j-a)\)，\(\Delta=2-\tau_1-\tau_{-1}\)，\(\lambda_r=4\sin^2(\pi r/L)\)，\(d=\delta_0-\delta_{-1}\)。除 \(0,-1,N,N-1\) 外逐项有 \(\Delta f_r=\lambda_r f_r\)，在四处补回翻号的一项得
\[
       (\Delta-\lambda_r)f_r
        =2\cos(\pi r/L)\big(d-(-1)^r\tau_N d\big).
 \tag{DMO33}
\]
令 \(G\) 为零均值的周期卷积逆核，卷积取和。明确地，\(G(j)=C_L-j(L-j)/(2L)\) 对 \(0\le j<L\)，常数使和为零。则 \(\Delta G=\delta_0-1/L,\ \sum_j|G(j)|\le L^2/8\)。对 \(g_m={\bf1}_{[0,m)}-m/L\)，\(\Delta g_m=(1-\tau_m)d\)。两只 \(f_r\) 为奇，均值零。用 DMO33 消掉对面的脉冲，得精确式
\[
 \boxed{\quad
 g_m=\frac{1-\tau_m}{4}
      \sum_{r=1,2}\frac{f_r-\lambda_r G*f_r}{\cos(\pi r/L)}
      \quad(0\le m\le L).
 \quad}\tag{DMO34}
\]
因 \(L\ge8\)，分母至少 \(1/\sqrt2\)，\(\lambda_r\sum|G|\le\pi^2r^2/2\)。所有系数的绝对值总和有统一上端。故对任意平移的 \(g_m\)
\[
             Y(g_m)\preceq_C Z,\qquad
             Y(vg_m)\preceq_C Y(v).
 \tag{DMO35}
\]
第一式从非零首模开始，没有为生成阶跃而付 \(Y(1)=x\)。第二式用于已生成的非空乘积。把一只长方盒的指标展开为各轴均值与 \(g_m\) 的乘积之和，减掉常数，先用第一式，再反复用第二式。任何实际长度的长方盒 \(F\) 都满足
\[
   Y({\bf1}_F)-(|F|/V)x\preceq_C Z,\qquad
   I-x,\ O-x,\ I-O\preceq_C Z .
 \tag{DMO36}
\]
后三只各自成立。以各轴阶跃展开 \(e^{2\pi i k_\nu (j+1/2)/L}\)，单轴相邻跳变总绝对值至多 \(2\pi |k_\nu|\)，另付一个模一常数，\(|k_\nu|\) 取模 \(L\) 最短代表。乘开各轴再扣常数模，有
\[
 Y(e^{2\pi i k\cdot n/L})\preceq_{C\prod_\nu(1+2\pi |k_\nu|)} Z
                           \qquad(k\ne0).
 \tag{DMO37}
\]
二阶矩仍以 DZ15 的常数一更好。这里新得到一阶、任意凸尾和各固定正整数矩。

反方向，把 \(I-O\) 的权在全部四轴平移后投到时间第一频率。该系数模为 \((2+2\sqrt2)/(L\sin(\pi/L))\)，两块分别位于零点与半圈，故相减时相加。因此
\[
 \boxed{\quad Z\preceq_C I-O,\qquad
             E|I-O|\asymp E|Z|,\qquad
 E(|I-O|-C r)_+\le C E(|Z|-r)_+.\quad}
 \tag{DMO38}
\]
这些是积分比较，不能由此将两只同阈值的尾概率逐点比较。

## 6　实际时刻的下降与动量位置

置 \(z_1=E|Z|\)。在 DMO27 可取 \(R=C_{h_0}\min(\sqrt k\,z_1,k^{1/4}\sigma)\)，用 DMO36 的一次、二次矩分别付尾。故
\[
 \boxed{\quad {\cal H}_k(J)\ge h_0\ \Longrightarrow\
 Q\ge c_{h_0}\frac{\min(1,M^4/k^2)}
       {[1+M^{-1}\min(\sqrt{k}\,z_1,k^{1/4}\sigma)]^3} .\quad}
 \tag{DMO39}
\]
尤其 \(k=1\) 时即短报告。若 \(Q\to0,\ H\ge h_0\)，由 DMO27、38，某个 \(r=c_{h_0} M Q^{-1/3}\) 满足 \(E(|Z|-r)_+\ge c'_{h_0}r\)。允许很少的原场承担这个下端。未把一阶矩的下端写成同概率下端。

仍取同一两份原场、预定同一整色和每对同名边各自的保和重抽。\(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\)，\(Q_e\) 给外部与六钉内积，整色为逐根的乘积。原式 (29) 做楔列并扣换序。令 \({\sf A}=\sum_e(1-Q_e), B_{\rm ang}=1-K\)，令 \(m_A\) 是真实辅助 \(\exp(-v{\cal D}^*_\rho{\cal D})\) 的平稳异号率首次达 \(1/4\) 的正整数，\({\cal D}=\beta^{-1/2}\nabla\)。对任意实际 \(n\ge1\) 由 DY7 取
\[
 C_w(n)=\langle w,K^n w\rangle-\|E[w\mid x]\|^2,\quad
 {\cal L}_n=1-\Gamma_n,\qquad 0\le Q-C_h(n)\le C {\cal L}_n .
 \tag{DMO40}
\]
因此 DMO21、27、39 的 \(Q\) 下端直接传给同一次 \(C_h(n)+C{\cal L}_n\)。特别 \(C_h(m_A)=o(1)\) 时，任意一只给固定下端的检验便给固定下降。保持 \(H\ge h_0,\ Q\to0\)，令 \(r\) 如上，\(u=C/(r^2L^2)\)。由 DY40–41，逐个取 \(D_0={\sf A}, B_{\rm ang}\)，有
\[
 \begin{gathered}
 \|{\bf1}_{(0,u]}(D_0)Z\|^2\ge \sigma^2/2,\qquad
 C_Z(n)\ge c\sigma^2\exp[-C n Q^{2/3}/(M^2L^2)].
 \end{gathered}\tag{DMO41}
\]
这里用 \(\sigma\ge z_1\gtrsim r\)。还可用有界的 \(P=Z/|Z|\)，零点按零。时间平移使两只读数给定 \(x\) 后的均值为零，\(\langle P,Z\rangle=z_1\)。两只亏损算子的零窗由 DY7 只付 \(C e^{-cV}\cdot12\beta L^2\)，高于 \(u\) 的 \(Z\) 的二范由 DY40 至多 \(C'/(L\sqrt u)\)。取 \(u\) 中常数足够大得
\[
 \boxed{\quad
 \|{\bf1}_{(0,u]}(D_0)P\|^2\ge c z_1^2/\sigma^2,\qquad
 C_P(n)\ge c (z_1/\sigma)^2\exp[-C n Q^{2/3}/(M^2L^2)] .
 \quad}\tag{DMO42}
\]
没有假定 \(z_1/\sigma\) 有正下端。两只输入都在时间第一动量及空间零动量，\({\sf A}\) 与整格平移对易，故该侧谱投影仍在同一动量。七批只断言输入的位置。若 \({\cal L}_n+C_h(n)\to0\)，DMO41–42 的窗和指数内可把 \(Q\) 改成这两项之和，调整固定常数即可。辅助时刻没有作物理传递长度。

## 7　有限格上只交两实数的表

### 7.1　先对连续分布作分箱误差估计

把 \(I,O\) 各按宽 \(\Delta_0>0\) 的半开区间分箱，起点任取。各在自己的箱内独立补均匀，得 \(\widehat I,\widehat O\)。取 DMO9 的两批严格内时间边，互不共面，各有 \(N_F\) 根，\(F=I,O\)。给其余边后 \(A\) 已定，两批独立。取 \(\beta\ge1\)。当 \(a\ge3\) 时 \(q_a\) 在 \([1,2]\) 的密度至少 \(\omega=e^{-2}/2\)，分母用 \(\sqrt{2a}\int_0^\infty e^{-w}\sqrt w\,dw\le\sqrt{2a}\)。每只好根可拆出质量为 \(\omega\) 的独立均匀分量。令
\[
 \begin{aligned}
 Z_{\rm low}&=e^{-48V}\left(\frac2\pi\int_0^{1/\sqrt\beta}\sin^2 t\,dt\right)^{4V},
 &m_F&=\lfloor\omega N_F/4\rfloor,\\
 b_0&=\sum_{F=I,O}\left(\frac{\exp(-3\beta N_F/2)}{Z_{\rm low}}
                                     +\exp(-\omega N_F/16)\right).
 \end{aligned}\tag{DMO43}
\]
把每条边的球角限制到 \(1/\sqrt\beta\)，每面缺损至多 \(8/\beta\)，故 \(Z_{\rm low}\le Z_{\rm W}\)。不足半数好根的费用在第一项。否则由均匀分量的独立选择，取负一次指数矩，选中数不足 \(m_F\) 的概率不超过第二项。对充分大的格两只 \(m_F\ge2\)。

\(m\) 个单位均匀之和的密度关于中心对称且单峰，逐次卷一段后用两端差分即可归纳。其上端由 Fourier 反演至多
\[
 \frac1\pi\int_\mathbb R|\sin v/v|^m\,dv
 \le\frac1\pi\left(\sqrt{7\pi/m}+\frac2{m-1}\right)\le\frac4{\sqrt m}.
 \tag{DMO44}
\]
在 \(|v|\le1\) 用 \(1-v^2/7\)，外侧用 \(1/|v|\)。乘 \(4/\sqrt V\) 后密度的总变差至多 \(2\sqrt{V/m}\)，再卷其他量不增。在每个箱上，用箱长乘该箱内的变差上控函数与箱均值之差的一范。给选择位、外部和原号后分别应用，得
\[
 {\rm TV}({\cal L}(A,I,O),{\cal L}(A,\widehat I,\widehat O))
 \le \epsilon_0=\min\left(1,b_0+\Delta_0\sum_{F=I,O}\sqrt{V/m_F}\right).
 \tag{DMO45}
\]
其中 \(b_0\) 最终指数小，\(\sum\sqrt{V/m_F}=O(1)\)。若 \(m_F<2\)，本处只报一。

令 \(D\) 为整箱的并且仍为一区间，\(J_D^{\rm bin}\) 为留在 \(D^2\) 的箱号次概率表。补均匀后再积分，交换与真配对的箱内因子约尽，故 \({\cal H}_k\) 精确等于箱表的值。在补均匀后的原记录上用 \(l\)，错误只多 \(\epsilon_0\)，DMO20 直接给
\[
 \boxed{\quad {\cal H}_k(J_D^{\rm bin})
    \le p_\circ+(2+\sqrt k\,a_*)\big(C b_R+\epsilon_0\big).\quad}
 \tag{DMO46}
\]
这里没有将分箱 TV 乘 \(k\)。对 \(k=M^2\) 仍只付常数倍的 \(\epsilon_0\)。单独用后处理单调性只能得到箱表偏大的方向，不能由此向连续表转交正下端。DMO46 与 DMO21 可分别使用。

### 7.2　从原边包围箱表

按 [XL97–100](../physical-slab180/README.md) 的弦距 \(\eta\) 代表箱保留 Haar 箱质量，记代表读法、代表作用权均加波号。令 \(r_0=24\beta L^2\eta\)，\(\tilde p_{\rm edge}\) 为代表 \(I,O\) 任一坐标距任一箱界至多 \(r_0\) 的代表概率。原边权的 TV 至多 \(\min(1,e^{48\beta V\eta}-1)\)，在同一原边箱中每张面半迹变化至多 \(4\eta\)，故每只盒的归一作用变化至多 \(r_0\)。先换权再按代表读数，得
\[
 \left|{\cal H}_k(J_D^{\rm bin})-
       {\cal H}_k(\widetilde J_D^{\rm bin})\right|
 \le 4(1+k)\left[\min(1,e^{48\beta V\eta}-1)+\tilde p_{\rm edge}\right].
 \tag{DMO47}
\]
因为限制后的一范误差至多未限制 TV 的两倍，张量平方再付两倍，最后对小者的两项分别估计。此处的权与代表误差确实乘 \(1+k\)。连续 Haar 下各非空严格内时间边的六钉为零的事件为零测，给其余边只须检查一个对面边。因此固定格各读数无原子，细化边箱可使右端趋零。求和规模可以很大，没有把小型复算当成原史上的实证。

## 8　不选实区间的一张加权表

任意两正测度的共同部分记 \(P\wedge R\)，即在共同底上取密度的小者。对 DMO5 的任一路，在第 \(j\) 次对折，令 \(T_j,B_j\) 是相应父、子作用，\(W_j\) 为该次两张完整切片，\(\#\) 表示推前。置 \(g_0=1\) 并依次取
\[
 \begin{aligned}
 \nu_j&=(W_j,T_j)_\#(g_{j-1}\rho),\qquad
 \xi_j=(W_j,B_j)_\#\rho,\\
 g_j(\omega)&=\frac{d(\nu_j\wedge\xi_j)}{d\xi_j}
                          (W_j(\omega),B_j(\omega)).
 \end{aligned}\tag{DMO48}
\]
零密度处取零。只有普通条件概率，无须出现原号、挑选的短区间、两倍热圆或已知的 \(Q\)。允许 \(g_{j-1}\) 依赖整个场，下一步先推前再取共同部分。若直接把两次未加权的密度比逐场相乘，未必有下面的支配。

给 \(W_j\) 按 DMO7 投票，票只在证明中使用。因
\((W_j,B_j)_\#(g_j\rho)=\nu_j\wedge\xi_j\le\nu_j\)，对票的误判概率可以直接比较，再分别换回原号，有
\[
  E[g_j{\bf1}_{l(B_j)\ne A}]\le
             E[g_{j-1}{\bf1}_{l(T_j)\ne A}]+12 Q .
 \tag{DMO49}
\]
确实两边对票取同一条件核，换真号各付 \(6Q\)，两只权均不超过一。记两路终点权为 \(g_I,g_O\)，令 \(g=\min(g_I,g_O)\)、\(J_g=(I,O)_\#(g\rho)\)。在 \(J_g\) 上任一端错号合计至多 \(2(\delta+24Q)\)，DMO20 给
\[
 \boxed{\quad
 {\cal H}_k(J_g)\le p_\circ+50(2+\sqrt k\,a_*)Q.
 \quad}\tag{DMO50}
\]
特别 \({\cal H}_{M^2}(J_g)\) 给 \(Q\) 的一次下端，常数不依 \(M\)。此方案要计算给完整切片后的作用分布。它与 DMO46 的普通箱表是两种不同的实验。

若只愿测各自未加权的切片差，令 \(d_j={\rm TV}((W_j,T_j)_\#\rho,\xi_j)\)，两条路线分开计。总质量每次至多损 \(d_j\)，因为给父测度去掉的质量在共同部分中至多损一次。因而
\[
 E(1-g)\le \sum_{\text{两路},j} d_j,\qquad
 {\cal H}_k(J_g)\ge{\cal H}_k(J)-2(1+k)\sum_{\text{两路},j}d_j .
 \tag{DMO51}
\]
还可免去末项中的 \(k\) 倍数。直接由 \(E[g\,{\bf1}_{\rm error}]\le50Q\) 和 DMO20 得
\[
       {\cal H}_k(J)\le p_\circ+
                (2+\sqrt k\,a_*)\left(50Q+\sum_{\text{两路},j}d_j\right).
 \tag{DMO52}
\]
没有证明这些 \(d_j\) 很小。对 \(g\) 的计算，DMO48 指明必须保留的**共同**切片。只比较两张无条件一维直方图会让共同部分虚增。DMO47 的有限误差处方专用于未加权的 DMO46。

## 9　两项反向核查

### 9.1　撤去区间、权与宽度时，反射分解还不够

这是有独立连续余量的有限概率模型。取等概率 \(A\in\{1,\ldots,M\}\)，四行两列，令 \(r\ge1\)。每格有 \(Mr\) 个二元位，依 \(M\) 组各 \(r\) 个排列。给 \(A=j\)，每行独立。第 \(j\) 组两列各用独立公平位，其他组两列共用公平位，各组与各位置独立。第 \(a,b\) 格的数为
\[
 B_{ab}=100\sum_{\ell=0}^{Mr-1}9^\ell d_{ab\ell}+\eta_{ab},\qquad
 x_*=\tfrac18\sum_{a,b}B_{ab},
 \quad I_*=(B_{00}+B_{10})/2,\quad O_*=(B_{20}+B_{21})/2 .
 \tag{DMO53}
\]
\(\eta\) 为独立的 Haar 单位四元数实部。先分前后两行时给 \(A\)，前两行再分列时给 \(A\) 和前两行全部共用位，后两行再分行时只给 \(A\)。每一次都有 DMO6–7 的同律独立和精确号。把 \(8x_*/100\) 四舍五入读九进制位，无进位。除第 \(j\) 组外全部为偶，第 \(j\) 组没有一个奇位的概率为 \(2^{-r}\)。而 \(I_*\) 给号后分布不变并与 \(O_*\) 条件独立。因此
\[
     Q_*\le2^{1-r},\qquad
 {\cal H}_k({\cal L}(I_*,O_*))=1\qquad(k\ge1).
 \tag{DMO54}
\]
此处只核两层条件分解和无区间的实数表。没有 Wilson 的逐面作用、全体反射切面、普通热谱或真实壳。它不能否证原壳的重叠下端。它说明要从这几次对折直接删去 DMO21 的限制，还须另证一项。

### 9.2　两次均值能给固定读法的多大损失

取 \(\{0,\ldots,d-1\}^n\) 中平方范数相同的最大一层 \(S_0\)，以 \(4d\) 进位编码为实整数，\(N=|S_0|\ge d^n/[1+n(d-1)^2]\)。取独立四份均匀码。四数均值落回 \(S_0\) 当且仅当四数全同。因无进位，逐位均值仍在同一球面要求各点相同，恒等式为
\[
    4\sum_{i=1}^4\|v_i\|^2-\|\textstyle\sum_i v_i\|^2
                      =\sum_{i<j}\|v_i-v_j\|^2 .
 \tag{DMO55}
\]
使一只**预设**误判集合为这些码的固定小邻域。将码乘 100 再各加独立 \([-1,1]\) 上均匀量，邻域半径二。子值总在误判集合内，四数均值只有 \(N^{-3}\) 的概率在内。两数均值的相应概率为 \(N^{-1}\)。宽度 \(R=O((4d)^n)\)，令 \(d=n\to\infty\)，则 \(N=R^{1-o(1)}\)。这个例子检验固定集合在反复均值中的立方损失，未证明在**最优后验众数**或真实 Wilson 历史中该幂最优。

## 10　物理对照与限序

沿用 [DZ73–74](../physical-thermal181/README.md) 和 [XL101–102](../physical-slab180/README.md) 的对照口径。

* **紧致 \(U(1)\)、一色与三色 Maxwell。** 给一轴所有边同加角 \(\alpha\)，面和本稿所有作用读数不变，绕轴一圈相位多 \(e^{iL\alpha}\)。不能由本稿的检验读回平坦角。自由模型去纵向与谐和后，比热为 \(3n_c(V-1)/(2V)\)，\(n_c=1,3\)。紧圆磁模亲和 \([4v_1 v_3/(v_1+v_3)^2]^{n_c}<1,\ v_j=\coth(\pi j/32)\)。纵向周期 \(x_b\) 的首模给
\[
 a_{\rm lat}E=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x_b),
 \qquad x_b E\to2\pi,\qquad
                   \lambda_{\rm aux}^{(2)}=8\sin^2(\pi a_{\rm lat}/x_b).
 \tag{DMO56}
\]
  固定横宽 \(Y,Z_b\)，先增纵长 \(x_b\)，则 \(YE\to0\)。令 \(x_b=Y\to\infty\)，固定 \(Z_b\)，则 \(YE\to2\pi\)。三色只改自由重数，保留整数电磁通量时按 \(\varrho^{-3}\) 读的三迹比为 \(64/27\)。单拉传递方向而固定空间 \(x_b\)，则模能仍为 \(2\pi/x_b\)，须再增宽。都没有拿来代换 DMO1 的四轴同放大。
* **共形和含物质。** 固定形状正热表 \(1+3e^{-t/2}\) 的三迹差 \(3e^{-1/2}(1-e^{-1/2})^2>0\)，热秩有界但能量可按盒长倒数消失。形式两圈项 \(2-40z\) 在 \(z=1/20\) 的零点不足以判定 Banks–Zaks 相。带热自旋的超对称共形对照须随换轴搬运反周期条件，超迹不能充作正概率，积掉物质也未必保留 DMO6、9。
* **三维 Ising 与 UV。** 固定临界热宽 \(Z_c=1/T_c\) 而增大三向可有三维临界慢化，此时 \(Z_c/u_j\to0\)。固定裸 \(N_\tau\) 加细时 \(N_\tau a_{\rm lat}\to0\)。两者均未沿 DMO1。若 \(\beta\asymp\log L\)，则 \(4\sin^2(\pi/L)\ll1/\beta\)，把 \(O(1/\beta)\) 乘 \(a_{\rm lat}^{-2}\) 不能给出物理正质量。\(k=\pi/2\) 的紫外正弦余弦对也有逐点常平方和，DMO41–42 的窗只属辅助角亏损。原式 (58) 的 \(d\chi\)、有序色括号及混合项均未删，未赋逐项正号。

## 11　同一原圆的两项加强

### 11.1　只切一刀可以换到一次幂

若只查标量表，可以完全保留空间，在同一时轴上取互补的半圈 \(B,B'\)。时间端片的空间面在两边各半。令 \(J^{\rm half}={\cal L}(B,B')\)。此处 \(x=(B+B')/2\)，两个半圈都只要一次对折。它们接触，未在这两只盒间调用 CR 壳分隔。DMO16、20 直接给
\[
 \begin{aligned}
 b_R'&=[Q(1+R/M)]^{1/2},\\
 \sum_i (e_B(D_i)+e_{B'}(D_i))^2 &\le C_d(b_R')^2,\qquad
 {\cal H}_k(J_D^{\rm half})\le p_\circ+C(1+\sqrt{k}/M)b_R' .
 \end{aligned}\tag{DMO57}
\]
整轴用 \(\min(s_i^2,y_i)\le s_i^{2/3}y_i^{2/3}\) 和 Hölder。DMO25 的两只尾概率相应改用 \(\Pr(|B-B'|>R)\)，方括号改成 \(b_R'+(\sqrt k\,b_R'/M)^{2/3}\)。DMO35 给 \(B-B'\preceq_C Z\)。于是
\[
 \boxed{\quad {\cal H}_k(J^{\rm half})\ge h_0
   \ \Longrightarrow\
 Q\ge c_{h_0}\frac{\min(1,M^2/k)}
          {1+M^{-1}\min(\sqrt k\,z_1,k^{1/4}\sigma)}.\quad}
 \tag{DMO58}
\]
特别 \(k=1\) 时分母只有一次。若 \(Q\to0\)，DMO41–42 对此实验可用 \(Q^2\) 代 \(Q^{2/3}\)。要用 DMO45 的分箱法时，时间边给定后的尺度改为 \(2/\sqrt V\)，所以 \(\sum\sqrt{V/m_F}\) 的系数另乘二。没有断言 \(J^{\rm half}\) 的重叠可由两壳重叠推出。

### 11.2　远处两只小立方盒的共同协方差

下面给首谐波一项同格上端。它用普通 S1、[B1、B11–12、B17](../physical-bands140/README.md)、[XT4](../physical-towers178/README.md)，**不要求 \(Q\) 小**。令 \(q\ge 8\)，\(m=\lfloor L/q\rfloor\)，\(f=(m/L)^4\)，取起点为 \(a\) 的格胞立方盒 \(F_a=a+[0,m)^4\)。这里用未除体积分数的作用
\[
            B_a=Y({\bf1}_{F_a}),\qquad
            W_4=\|B_0-EB_0\|_4,\qquad b=(L/2)e_t .
 \tag{DMO59}
\]
固定 \(q\) 时只用固定物理正长。若使用 B1 给到 \(K_*(\log X)^{-1/3}\) 的实际短时上端，则可取 \(8\le q\le\kappa(\log X)^{1/3}\)，\(\kappa>0\) 充分小先定，吸收 B17 的 \(d/8\) 及取整损失。每个物理层的所需整步在该层加细前先定。

称 \(a\) 为远移，当某一轴的最短移距至少 \(2m\)。则存在**同一张**二实数联合律 \(\nu\)，使
\[
 \sup_{a\ {\rm 远移}}{\rm TV}({\cal L}(B_0,B_a),\nu)
       \le \epsilon_q=\min(1,C e^{C q^3}/X),\qquad
          \nu=\sum_j p_j\,\mu_j\otimes\mu_j ,
 \tag{DMO60}
\]
其中 \(\mu_j={\cal L}(B_0\mid A=j)\)，两边缘精确等于 \(B_0\) 的律。证明时先把给出分离的轴换到时间轴。立方盒的形状与作用均不变。将两盒延伸为两条宽 \(m\) 的完整原带，两隙至少 \(m\)，把格胞末端边纳入闭带。B17 只用于这两条带。缩回小盒后，把两带自己的宽 \(m\) 号分别换成标准原号，B12 平均错号至多 \(C e^{Cq^3}/X\)。再将第二盒移回相同参考位置，用 XT4 的全格平移。具体地，同场两标签失配 \(\eta\) 时，带标签的单侧读数律在 TV 中至多改 \(\eta\)，据边缘及三角不等式把混合权和两套行条件律逐一换回，总费用至多常数倍。每个方向都得到上式的 \(\nu\)，不需要原场上横号等于纵号。没有把所有小盒同时换成独立积。

以 \(C(a)=\operatorname{Cov}(B_0,B_a)\)，\(c_*=\sum_jp_j(\int u\,d\mu_j-EB_0)^2\)。令 \(d_a^2=E(B_0-B_a)^2\)，\(d_*=d_b\)。由两边缘相同及 Cauchy
\[
 \begin{gathered}
 \sup_{a\ {\rm 远移}}|C(a)-c_*|\le C\sqrt{\epsilon_q}\, W_4^2,\qquad
 C(a)=C(0)-d_a^2/2,\\
 \frac1V\sum_a\cos(2\pi a_t/L) C(a)=|\widehat{{\bf1}_{F_0}}(e_t)|^2\sigma^2,\qquad
 |\widehat{{\bf1}_{F_0}}(e_t)|=f\,\frac{\sin(\pi m/L)}{m\sin(\pi/L)}
                    \ge 2f/\pi .
 \end{gathered}\tag{DMO61}
\]
Fourier 权按 \(V^{-1}\) 归一。中式来自把平移盒和的模平方展开，以一个起点平移回零。减掉共同的 \(C(b)\)，在远移上用首行。其余位置至多 \(4^4fV\) 个，且余弦非负，故余项只需 \(C(a)-C(b)\le d_*^2/2\)。反向由 DZ18 对两只不交盒取差。得到
\[
 \boxed{\quad
 d_*^2\le2 f\sigma^2,\qquad
 \sigma^2\le C\left(\frac{d_*^2}{f}
                       +\frac{\sqrt{\epsilon_q}}{f^2} W_4^2\right).
 \quad}\tag{DMO62}
\]
首项及 \(d_*\) 对常模都不敏感。如果只知 \(W_4\)，用 \(d_*\le2W_4\)。选足够小的 \(\kappa\) 使 \(\sqrt{\epsilon_q}\le f\)，即得 \(\sigma\le Cq^2W_4\)。此处始终是 \(L^4\) 个格胞和四向同时分离，不能用一个一维环的体积分数替代。

### 11.3　用有界相位从余项中也撤掉未区分常模

DMO60 也适用于 \(\zeta_a=\exp(i\theta B_a)\)。联合律在交换两坐标下不变，因为绕两盒中点的整格反射保持原律。用实部相关，远移误差至多 \(C\epsilon_q\)，近移的差上端用
\(E|\zeta_0-\zeta_b|^2/2\le\theta^2 d_*^2/2\)。同样的余弦求和给
\[
 E\left|\frac1V\sum_a e^{2\pi i a_t/L} e^{i\theta B_a}\right|^2
                      \le C(f\theta^2 d_*^2+\epsilon_q) .
 \tag{DMO63}
\]
逐场把相位乘 \(e^{-i\theta f x}\)，模长不变。把指数展开到线性项，余项模至多 \(\theta^2(B_a-fx)^2/2\)。由 DZ18，\(E(B_a-fx)^2\le f\sigma^2\)。对任意 \(\theta>0\)，
\[
 z_1\le C\left(\frac{d_*}{\sqrt f}
       +\frac{\sqrt{\epsilon_q}}{f\theta}+\theta\sigma^2\right),
 \qquad
 \boxed{\quad z_1\le \frac{C}{\sqrt f}
                    (d_*+\epsilon_q^{1/4}\sigma).\quad}
 \tag{DMO64}
\]
零端按极限取。末式中每一项都来自非零模，允许常模任意大。若 \(z_1\ge c_0\sigma\) 且上列 \(\kappa\) 足够小，则 \(d_*\asymp_{c_0}\sqrt f\,\sigma\)。此处只对实际均方量作判断，未把有界相位的低频极限当成概率密度。

### 11.4　两次均匀压强读数给首谐波上端

取同一工作格的 \(p(s)=V^{-1}\log\int e^{-sS}dU\)。对 \(0<\lambda\le L^2/2\) 写
\[
 {\cal P}(\lambda)=V\,[p(\beta(1+\lambda/L^2))+
                         p(\beta(1-\lambda/L^2))-2p(\beta)] .
 \tag{DMO65}
\]
这只对称差也在原裸点由
\(\log E e^{\lambda(x-Ex)}+\log E e^{-\lambda(x-Ex)}\) 精确给出。没有假设移动后的裸点具有 DMO1 的热谱。用 [U92](../physical-uniform147/README.md) 的格胞压强比较，盒内同一系数，外面仍用 \(\beta\)，得
\[
 \log E e^{\lambda(B_0-EB_0)}+\log E e^{-\lambda(B_0-EB_0)}
      \le f{\cal P}(\lambda).
 \tag{DMO66}
\]
每项由 Jensen 非负。若 \(f{\cal P}(\lambda)\le C_0\)，用 \(2\cosh u\ge u^4/12\) 得 \(W_4\le(24e^{C_0})^{1/4}/\lambda\)。接 DMO62，在 \(\sqrt{\epsilon_q}\le f\) 时
\[
        \boxed{\quad
        f{\cal P}(\lambda)\le C_0
             \ \Longrightarrow\  \sigma\le C_{C_0}q^2/\lambda .
        \quad}\tag{DMO67}
\]
例如固定 \(c_0>0\) 取 \(\lambda=c_0q^2/M\)，只要求 \({\cal P}(\lambda)=O(q^4)\) 即给 \(\sigma=O(M)\)。与只用总作用二阶上端的区别在于对称差预算随 \(q\) 增长。DMO39 仍需相应的重叠前件。

另列接 [DA1](../physical-audit149/README.md) 无源斜率后的数值量级。只把该稿的逐点斜率作为上游估计，不对误差求导。令 \(\Lambda_\beta=C(1+\log\beta)^C\)，\(\eta_\beta=\Lambda_\beta(\beta^{-2}+\beta^{-1}L^{-2})\)。因 \(L\ge 2\lceil(2\beta)^3\rceil\) 最终成立，DA1 在本格 \([\beta/2,3\beta/2]\) 给
\[
 |p'(s)+9/(2s)+c_{\rm vac}/s^2|\le C\eta_\beta/\beta,\qquad
 {\cal P}(\lambda)\le C(\lambda^2+\lambda L^2\eta_\beta).
 \tag{DMO68}
\]
第二式积分两边斜率，显式两项的变化率上端 \(C/\beta^2\)。取 \(\lambda=q^4/(q^2+L^2\eta_\beta)\le q^2\)，有
\[
 \boxed{\quad \sigma\le C\left(1+\frac{L^2\eta_\beta}{q^2}\right).
 \quad}\tag{DMO69}
\]
仅有固定正长的 B1 时，先固定 \(q\) 过物理层限，再让 \(q\) 增长，给 \(\sigma=o(L^2\eta_\beta)\)。使用上列原短时范围时，可取 \(q\asymp(\log X)^{1/3}\)。对 CR 第一对无条件壳的 \(H\ge h_0\)，代 DMO39 即有
\[
 \boxed{\quad
 C_h(n)+C{\cal L}_n\ \ge Q\
     \ge c_{h_0}\left[1+\frac{L^2\eta_\beta}
                          {M(\log X)^{2/3}}\right]^{-3}.
 \quad}\tag{DMO70}
\]
若用 DMO58 的两半标量重叠，末次幂改为负一。DMO69 是按原裸点、同格、同物理层的上端，仍可能远大于 \(M\)。即使重叠成立，DMO70 的右端也可能趋零。由此不能单独声称原式 (29) 的固定下降。

## 12　复算与交接

从项目根运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-mode182/check.py --lean
~~~

[check.py](check.py) 只读 Python 3、NumPy 及项目既有 Lean 4.32.0 与 Mathlib 缓存。输入全在脚本中确定构造，无下载、生产链、证明对象或持久输出。[Audit.lean](Audit.lean) 核 70 条有限和及标量引理，逐条核对公理仅用标准清单。条件概率、连续 Haar 反演、正传递、谱窗与物理限序仍由正文解析论证。

| 范围 | 实际复算 |
|---|---|
| DMO1–13 | \(8^4\) 四元数场逐张计算 24,576 张面，16 种原格反射，四次切分共 64 对镜像边赋值，并验 29 种更大格周的壳位置。30 次 Haar 倾斜及分部，96 次相反移位的卷积密度比。 |
| DMO14–27、43–52 | 计数测度的有限影子上，4,928 项均值比较、1,408 项平均误差和 80 项共同部分及对照表比较。有理数精确复算 144 项完整表、216 项限制表、108 项七重分组。另验 998 项均匀和常数。计数版本的对角质量不能代替 DMO8。 |
| DMO28–42、57–58 | 10 个格周共 738 条阶跃、20 条投影。四张正传递表各穷举 256 条闭路，核对 576 项递增凸函数比较。未模拟实际 \(m_A\) 或七批链。 |
| DMO53–56 | 8,192 组带号进位配置，6 只整数球层，四方向紧圆平移、两色数的 Maxwell 限序、共形热表和紫外读数。 |
| DMO59–70 | 四维平移的直接卷积与协方差 Fourier 恒等式。另用公共常量加独立二元噪声的对照，检查 12 组远移协方差、48 组相位、48 组压强与 365 项有理数预算。这个对照不证明 B17 或 DA1。 |

本机数值比较按绝对误差除以一和参照最大模中的较大者计，最大 \(3.64\times10^{-12}\)，来自四维格逐边复核。确定性分数比较无舍入。分析侧可先核 DMO8 的相反倾斜、DMO15 的两次受限取样和 DMO60 的换轴条件边缘，再试 DMO46 的 \(R=M,\ k=M^2\) 或 DMO58 的 \(k=1\)。热表短时估计与 DA1 只进入第 11 节相应上端。原号的七批剩余相关仍须独立控制。
