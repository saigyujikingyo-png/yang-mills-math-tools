# 第 201 轮　任意固定辅助时长，原圆的两张单片各报一位

2026-12-21。狄拉克路，式号 DOB。接[本轮输入](../physical-bulk201/INPUT.md)、[DPE1–6、31–36、41、83、96](../physical-persistence200/README.md) 和 [DAP9–14](../physical-aperture199/README.md)。全篇普通圆部分不用 PA2。

**只做一次真滞后。** 原物理周期 \((4,T,8,32)\) 保持不动。整圆从平稳值按原作用更新全部边，分别在辅助时刻 \(0,cN^2\) 读**同一位置的一张空间片**，\(N\) 是长度四的格数。任意预定 \(c>0\) 都行。每侧另用独立静态片作比较。两侧各报一位，令 \(\Delta=\Pr(C_0=C_1)-1/2\)。只需原物理整圈的开配分，不需求辅助热核、热迹或首根。

* 用 \(T^2\) 个独立候选中最接近本片的一个，见 DOB17–23。有普通正峰，沿共同层列 \(\Delta\ge e^{-C(1+c)T}\)。无峰时每个固定 \(T\) 在原限和层限后 \(\Delta\le e^{-T^2/k_*}/16\)。\(k_*\) 是无峰端的同一有限热秩。若能从上端约束这一项，就有双向判据。§4.1 还可让无峰端在大固定 \(T\) 直接为零。
* 要高概率的识别，可以独立重复上述真滞后。两栏都只收二进制串。DOB26–29 给实际信息密度、误报率，以及无需知道常数的样本数。
* 要辨认**同一张启动片**，给该片后按真实条件律独立生成整圆，各自再更新恰好 \(cN^2\)。每次只报一位。在正峰列上，用 \(O((1+\log K)e^{C(1+c)T})\) 次，实际报告的信息密度至少 \(\log K-\varepsilon T\)，失率指数小。这里 \(K\) 是物理时间整圈首根归零热迹。若只要固定的正线性门槛，次数可以完全不依赖 \(K\)。DOB36–54 的终片读法可只用给定长时长的两片律选定。无峰端扣除公用随机数后即使给出全部终片也无法从这些启动位读出超过 \(\log k_*+o_P(1)\) 的信息。
* §10 把 \(\log K\) 推到**任意固定阶 \(1+\alpha>1\) 的热 Rényi 熵** \(\ell_\alpha\)。在标准热秩有界的正峰列上可取 \(2\log K-\varepsilon T\) 门槛。除任意固定 \(c\) 的同片启动副本外，这两项加强在相应短的固定辅助时长上仅用**一对真片**就能实现。DOB90 用静态参考片的 Gram 表消去少量重根，无需求解本征函数。若标准热秩发散，§16.1 在每个固定盒和任意固定 \(c\) 上仅用一对真片，就能在任给固定失率下将实际信息密度逼近热 Shannon 熵至有界误差。
* §11 给同片启动副本的有限随机读法。除静态片和开配分外，只调用给定一片后按真实条件补圆、再恰走 \(cN^2\) 的抽样。可去掉最小化训练和辅助密度。终栏仍一片报一位，但每位所需的内部补圆次数上端可达双指数，见 DOB116。
* §12 连条件补圆也去掉。只用独立平稳的真滞后对，把**启动字相同**的试验收在一起，藏起编号，交出右栏位串。实际信息密度仍可逼近热熵。用 \(\exp(o(T^2))\) 次就有不读任何热迹或辅助密度的双向检验，见 DOB130–131。这里同字的各次启动片可以不同。左右独立时，分选后的右栏与目标字仍严格独立。
* §7 的副本则全部共用一份**完整的**平稳原场。不给它的任何坐标。每个编号上的前后两片仍是真滞后 \(cN^2\)，分别由从这份原场出发的两个分支产生。两栏交叉计分，不同编号所用的滞后在预定的任意窄邻域内。可在这个试验中保住线性信息密度，直接用开配分，不需条件补圆和事先训练。§14 把两栏门槛推进到热熵。DOB152 还给出不读热迹、峰高或辅助密度的同根错配试验。
* §13 给真正同一完整启动值，所有分支的时长都恰为 \(cN^2\)。给启动片时，或可从终栏高概率辨认它，或只读两张终片各一位就能分辨两种分支规律。DOB139–142 的第二项恰是给定启动片后仍存的整圆涨落，未将它置零。若给片后逐次独立补圆并报完整终片，DOB135 去掉了次数中 \(\log K\) 的因子。
* §17 不要求压力可微。给同一启动片后真实独立补圆，逐次恰走 \(cN^2\)。把一次实际信息密度同边缘为真实热权的单根自信息放在一起，DOB168、173 给一侧偏差和期望的上端。次数足够时，实际互信息至少为热 Shannon 熵减一个有界量，即便 \(L/T\) 无上端。这里各次报告整张终片。

**限度。** 本文没有给一次真滞后在任意 \(c\) 上的正线性信息下端。§8 构造光滑连通紧空间、逐点正传递、原整圆单位阵扩散的对照。它具有 DPE31 的原型和指数热迹，却在大固定 \(c\) 上连给定整个启动值后的单片对数密度都一致指数小。对这个类，指数级副本开销确实可能需要。这个对照没有四维 Wilson 的换轴与局部空间结构。尚未在真实四维作用上证明所缺的反向上端。

## 1　同一原史与两种时间

沿 [FN1、32b](../physical-front164/README.md)、[普通 S1 全尾](../physical-spectra116/RECORDS.md) 和 DPE1–6 的四维各向同性基本表示 \(SU(2)\) Wilson 历史。指定支撑相，正边概率 Haar，反向取逆，正基本面各一次，用半迹。共用四体积减法及完整 Gauss 正热谱，保留重数、平移标记、通量和真实换轴。以 \(u_m=2^m u_0\) 为单位。每个有限前缀先定实布局、分点、精度与相容整数步，在每个原外盒依原提取加细，再依原提取扩外盒。只在所得共同实表上增层 \(m\)，最后增整数 \(T\)。原格上的附加量取同序上、下极限。有限前缀可以很大。

第一周取 \(8\mid N\)。一步物理核含半磁权和点规投影，除以本空间首根，记 \(S\)。空间片可报点规轨道。记
\[
 K_j=\operatorname{Tr} S^j,\quad K=K_N,\quad R=K_{N/2}/K,\quad
 L=\log K,\quad d^2(x)=S^N(x,x),\quad \pi(dx)=d^2(x)\,dx/K ,
 \quad A(x,v)=\frac{S^N(x,v)}{d(x)d(v)} .
 \tag{DOB1}
\]
\(dx\) 为片上 Haar 底。\(A\) 也等于未归零整圈开配分 \(W_N(x,v)\) 除以两端对角值的几何均值。该量与 \(K\) 的归零方式分开。整圆真律为 \(\mathcal P\)，全部原边含时间连接键以单位三球度量更新。以下辅助时长系数已把 \(N^2\) 吸入算子，
\[
 G=\beta^{-1}d_{\mathcal P}^*d,\quad P_t=\exp(-tN^2 G),\qquad
 Jf(\omega)=f(X_0(\omega)),\quad D_t=J^*P_tJ,\qquad
 (U,V)=(X_0(\omega_0),X_0(\omega_{cN^2})).
 \tag{DOB2}
\]
\(X_0\) 为物理时间零片。\(D_t\) 是两次报告的条件转移，同时用来记相对 \(\pi\) 的密度。每个 \(t>0\) 上有正光滑的原变量热核。\(D_t\) 正半定、保常数、自伴收缩。没有使用 \(D_{t+s}=D_tD_s\)。求谱幂仅在 \(P_t\) 上。无任何长时混合输入。

令 \(b_m=u_m^4 P(\infty,u_m,u_m,u_m)\)，此处 \(P\) 指上游压力。按 DAP9–13、[DDR58–60](../physical-drift198/README.md)，有普通正峰 \(\limsup_m b_m>0\) 时，有 \(\gamma,C_R>0\) 及同一条层子列，充分大的每个固定 \(T\) 上，子列足够晚及充分细的相容格满足
\[
 L\ge\gamma T,\qquad R\le K^{10},\qquad \log R\le C_R T .
 \tag{DOB3}
\]
不假定 \(L=O(T)\)。若 \(b_m\to0\)，沿 [L1](../physical-scaling115/CLOSE.md) 所列全部前提及 DAP14，对每个固定 \(T\)，
\[
       \lim_m\lim_{\rm orig} K=k_*<\infty,\qquad
       \lim_m\lim_{\rm orig} R=1
 \tag{DOB4}
\]
且同一个 \(k_*\) 为正整数。下文的无峰结论都带这些上游前提。每个有限格上的概率比较不需先知道哪一支成立。

采用 [DPE4、31、33、35](../physical-persistence200/README.md) 的三个有限格事实。下标 \(t\) 表 DOB2 的真两片，独立片用 \(\pi^2\)。
\[
 \begin{gathered}
 0<A\le1,\qquad E_{\pi^2}A\le K^{-1},\qquad
 \tau=E_{\pi^2} A^2=K_{2N}/K^2,\qquad (K R^2)^{-1}\le\tau\le K^{-1},
 \\
 E_a A^{-1/n}\le r^{\sigma/n},\qquad
 r=K_{N-2b}/K\le R^{4b/N},\qquad
 n=20,\quad \sigma=25/2,\quad
 1\le b\le N/4,\quad 0<aN^2\le b^2/512 .
 \end{gathered}
 \tag{DOB5}
\]
尤其 \(a_0=2^{-30},\ b=\lfloor N/1024\rfloor\) 在 \(N\ge4096\) 时允许。下端只把 DOB5 用于短时 \(a\)。在 DOB4 下，对**任意固定** \(t\ge0\)，同一只圆的真两片有 \(A\to1\) 于概率。确实在 DPE27、31 取 \(b=N/8\) 和足够大的固定 \(D_*\)，指数可小但为正，右端趋一。

## 2　公用方向和任意删减下的一位读法

### 2.1　只需有限个开配分

对 \(S\) 取实正交谱 \(z_i,\phi_i\)，记
\[
 p_i=z_i^N/K,\quad f_i(x)=\sqrt K\,\phi_i(x)/d(x),\qquad
 F(x)=(\sqrt{p_i} f_i(x))_i,\qquad \|F(x)\|=1,\quad
 A(x,v)=\langle F(x),F(v)\rangle .
 \tag{DOB6}
\]
\(f_i\) 在 \(L^2(\pi)\) 中正交归一，\(p_i\le1/K\)。取一份公用的独立标准实高斯序列 \(\xi\)，令
\[
 B_\xi(x)=\operatorname{sgn}\sum_i \xi_i F_i(x),\quad
 B(x)=(B_\xi(x))_\xi\in{\cal H}=L^2(d\Pr_\xi),\qquad
 \langle B(x),B(v)\rangle=\Phi(A(x,v)),\quad
 \Phi(y)=\tfrac2{\pi_{\rm circ}}\arcsin y,\quad y/2\le\Phi(y)\le y .
 \tag{DOB7}
\]
\(\pi_{\rm circ}\) 为圆周率。每个固定输入的级数在二范及几乎处处收敛，取逐项极限的可测版本。末式见 [DPE83](../physical-persistence200/README.md)，也可按二维高斯扇形直接计算。给始终独立于这份高斯的有限名单后，只需以 \(A\) 作协方差，生成名单上的有限高斯向量。若要求两侧分开发报，§15 给出使用有限公用 Gram 表的任意精度版本。后文的单比特指报告长度，不含公用方向表与计算开配分的代价。

### 2.2　先由片选比较者

任取 \(0<p,q\le1\)。以下 \(p,q\) 与谱权 \(p_i\) 分开。选择实可测表
\[
 {\cal Z}_{p,q}=\left\{z(x,w):0\le z\le q^{-1},\quad
        d_z(x)=\int z(x,w)d\pi(w)\le1,\quad \int z\,d\pi^2=p\right\}.
 \tag{DOB8}
\]
表可随格变化，须在本次试验和抽公用方向之前选定。零表行允许。本文只改读法，实际启动律和漂移不改变。给本片 \(x\)，以 \(z(x,w)d\pi(w)\) 选比较片 \(w\)，所剩概率 \(1-d_z(x)\) 取 \(w=x\)。重复抽样时各侧用自己的私随机数。记
\[
 A_z(x)=\tfrac12\int z(x,w)(B(x)-B(w))d\pi(w),\quad
 \bar A_z=\int A_zd\pi,\quad H_z=A_z-\bar A_z,\qquad
 Q_c(z)=\langle JH_z,P_c JH_z\rangle_{\mathcal P;{\cal H}} .
 \tag{DOB9}
\]
这里 \(A_z\) 是符号差的向量，\(A\) 是物理核。按 \(\xi\) 逐坐标都有 \(|A_{z,\xi}(x)|\le d_z(x)\)。故 \(Q_c(z)\in[0,p]\)。相同的 \(z\) 在两侧共用。

给 \(x\) 和上面的 \(w\)，再独立取 \(x'\sim\pi\) 及按同法选的 \(w'\)。报一个取值 \(\pm1\) 的私随机位，给四片及公用方向后其均值为
\[
        \tfrac14(B_\xi(x)-B_\xi(w)-B_\xi(x')+B_\xi(w')) .
 \tag{DOB10}
\]
两侧除了真滞后和公用方向以外都独立。每一侧给 \(x,\xi\) 后均值 \(H_{z,\xi}(x)/2\)，只给 \(\xi\) 后均值零。记两位为 \(C_0,C_1\)，于是
\[
 \boxed{\qquad
    \Delta_c(z)=\Pr_c(C_0=C_1)-\tfrac12=\tfrac18 Q_c(z)\ge0 .
 \qquad}
 \tag{DOB11}
\]
独立片下即使给公用方向，同号率也精确为半。若只验事件，不想采高斯，在两侧依 DOB10 排列四片 \(x_i,v_j\)，\(s=(1,-1,-1,1)\)。给这些片后，同号率为
\[
      \tfrac12+\tfrac1{32}\sum_{i,j=1}^4 s_i s_j\,\Phi(A(x_i,v_j)).
 \tag{DOB12}
\]
这条式子只在选比较片不读 \(\xi\) 时按此计算。

## 3　一次长滞后的下端

取 DOB5 的任意短时 \(a\)，令 \(\bar B=\int B\,d\pi\)。有
\[
 \langle J H_z,P_a J B\rangle
   \ \ge\ \tfrac14 p^{n+1} r^{-\sigma} -\frac1{qK} .
 \tag{DOB13}
\]
确实，以 \(d_z(U)/p\) 重权短滞后的真联合，负幂 Jensen 给
\[
 E_a[d_z(U)A(U,V)]\ge p^{n+1}r^{-\sigma}.
 \tag{DOB14}
\]
用 DOB7 得到 DOB13 的正项。含比较片 \(w\) 的项由 \(z\le1/q\) 及 \(E_{\pi^2}\Phi(A)\le1/K\) 至多扣 \(1/(2qK)\)。中心化再扣 \(\langle\bar A_z,\bar B\rangle\le1/(2K)\)，因为其中的比较片内积非负且 \(d_z\le1\)。没有把 \(V\) 在给定 \(U\) 后视作独立片。

置
\[
 \theta=\max(1,c/(2a)),\quad
 h=(p^{n+1}r^{-\sigma}-4/(qK))_+,\qquad
 \mu=(h^2/(16p))^\theta .
 \tag{DOB15}
\]
对每一表都成立
\[
                 \boxed{Q_c(z)\ge p\mu .}
 \tag{DOB16}
\]
先将 \(P_a\) 移到 \(JH_z\) 上，与范数一的 \(JB\) 作 Cauchy，得 \(Q_{2a}\ge h^2/16\)。当 \(c>2a\)，在 \(JH_z\) 的非负谱测度上用 \(y\mapsto y^\theta\) 的 Jensen，得 \(Q_c\ge Q_{2a}^\theta p^{1-\theta}\)，总质量至多 \(p\)。其余时段用单调性。这里保持的是**同一位读法对自己的协方差**，没有延拓单个事件的概率次序，也没有在整圆演化途中重抽片。

### 3.1　最接近的一个，完全显式的单次试验

给 \(x\)，独立抽 \(M\) 张静态片，选 \(A(x,\cdot)\) 最大的一张作 \(w\)，并列取最早的。任一事件被选中的概率至多 \(M\) 倍原边缘概率，所得表 \(z_M\in{\cal Z}_{1,1/M}\)。由 DOB10，每侧另需一份独立的静态本片和同样一份候选池。一对真滞后之外共 \(4M+2\) 张独立静态片。记 \(\Delta_M(c)=\Delta_c(z_M)\)。

直接在 DOB5 取 \(a_0\)。在 \(R\le K^{10}\) 上有 \(r^{-\sigma}\ge K^{-125/256}\)。所以
\[
 \boxed{\quad
 K^{131/256}\ge8M\quad\Longrightarrow\quad
 \Delta_M(c)\ge \tfrac18\left(R^{-25/256}/64\right)^{\max(1,2^{29}c)}
 \quad(R\le K^{10},\ N\ge4096).
 \quad}
 \tag{DOB17}
\]
只用 \(h\ge r^{-\sigma}/2\) 及 \(r\le R^{1/256}\)。不需要在原限前估计 \(\log K\) 的上端。

无峰时需要按行核对。由 DOB5–6，
\[
 m_2(x)=\int A(x,w)^2d\pi(w)=\sum_i p_i^2 f_i(x)^2\le1/K,\qquad
 \int m_2d\pi=\tau,\qquad E_{\pi^2} A(1-A)\le 1/K-\tau .
 \tag{DOB18}
\]
因此在 DOB4 下，固定任意 \(0<\eta<1\)，
\[
 \pi\{w:A(x,w)>1-\eta\}\longrightarrow 1/k_*
       \quad\text{于 }L^1(d\pi(x)).
 \tag{DOB19}
\]
确实 \(m_2\) 到 \(1/K\) 的一范差恰为 \(1/K-\tau\)，指示与 \(A^2\) 的差逐点至多 \(C_\eta A(1-A)\)。独立 \(M\) 张的最大值因此趋于零一分布，零端质量 \((1-1/k_*)^M\)。而
\[
 8\Delta_M(c)\le \|A_{z_M}\|_2^2
       \le\tfrac12 E[1-\Phi(\max_{j\le M} A(x,w_j))] .
 \tag{DOB20}
\]
这里第二步为给本片后对比较片的平方 Jensen。故每个固定 \(M,T\)，对辅助时长甚至一致地有
\[
   \limsup_m\limsup_{\rm orig}\Delta_M(c)
                  \le (1-1/k_*)^M/16\qquad(b_m\to0).
 \tag{DOB21}
\]
以 \(M=T^2\) 定义
\[
 D_T(c)=\limsup_m\liminf_{\rm orig}\Delta_{T^2}(c),\qquad \log 0=-\infty .
 \tag{DOB22}
\]
任意预定 \(c>0\) 上，
\[
 \boxed{\quad \limsup_m b_m>0
       \ \Longleftrightarrow\quad
       \liminf_{T\to\infty} T^{-1}\log D_T(c)>-\infty .\quad}
 \tag{DOB23}
\]
最内限号可换上极限，最外可换上极限。正峰端 DOB17 在共同列上给 \(-C(1+c)\) 的下端，无峰端 DOB21 给 \(-\infty\)。也可取任意 \(M/T\to\infty,\ \log M=o(T)\)。整个检验不含依赖峰高的读法。

## 4　怎样读出两档概率

### 4.1　取上分位时，无峰一端直接为零

若可求静态单片行的分位数，给本片 \(x\) 后选 \(A(x,\cdot)\) 最大的 \(q\) 份概率，阈值等号按一个比例收入，使所收概率恰为 \(q\)。在所收的概率上归一为表 \(z^q\in{\cal Z}_{1,q}\)。给 \(x\) 后逐张独立抽 \(\pi\) 直至入选，平均要 \(1/q\) 张。也可以直接积分。若 \(q<1/k_*\)，DOB19 使入选的 \(A\) 趋一，故
\[
        \limsup_m\limsup_{\rm orig}\sup_{c\ge0}\Delta_c(z^q)=0
              \qquad(b_m\to0,\quad T,q\text{ 固定}) .
 \tag{DOB24}
\]
任取 \(q_T\downarrow0,\ \log q_T^{-1}=o(T)\)。DOB17 的证明对这个表仍成立，只须用 \(q_T^{-1}\) 代 \(M\)。于是
\[
 \limsup_m b_m>0\quad\Longleftrightarrow\quad
 \limsup_m\liminf_{\rm orig}\Delta_c(z^{q_T})>0\quad
                    \text{ 在任意大的固定 }T\text{ 上成立}.
 \tag{DOB25}
\]
正峰时实际上所有充分大 \(T\) 都成立。这条零判据只需在每个固定 \(T\) 后判断正负，不需约定固定的指数速度。无峰端先取层限再增 \(T\) 不可省去。

### 4.2　独立真副本，既不补圆也不训练

回到 \(M=T^2\)。各自独立重复整项 DOB10，公用方向只在**本次**两侧之间共用，不随结果调节。两侧均衡之后，哪怕不报告公用方向，给符号 \(\alpha,\beta'\in\{-1,1\}\)，
\[
 \Pr(C_0=\alpha,C_1=\beta')=\tfrac14(1+2\Delta_M(c)\alpha\beta'),
 \quad
 2\Delta_M(c)^2\le I(C_0:C_1)\le4\Delta_M(c)^2 .
 \tag{DOB26}
\]
下端将 \(\tfrac12[(1+x)\log(1+x)+(1-x)\log(1-x)]\) 的二阶导 \(1/(1-x^2)\ge1\) 积分，取 \(x=2\Delta_M(c)\)。上端用 \(\log(1+u)\le u\)。这份单次读数的对数密度在同号时为 \(\log(1+2\Delta_M(c))\)，优势可以指数小。

一个不预调常数的做法是取 \(r_T=\lceil e^{3T^{3/2}}\rceil\) 对独立真副本。两栏各报 \(r_T\) 位。以同号比例为 \(S_T\)，设
\[
      t_T=e^{-T^{3/2}},\qquad {\cal E}_T=\{S_T\ge1/2+t_T\}.
 \tag{DOB27}
\]
沿 DOB3 的列在充分大固定 \(T\) 后 \(\Delta_M(c)\ge2t_T\)。无峰时按 DOB21 在同样限序有 \(\Delta_M(c)\le t_T/2\)。二项独立和的两尾于是给
\[
 \begin{array}{ll}
 \Pr({\cal E}_T^c)\le e^{-2r_T t_T^2} &\text{在正峰列},\\
 \Pr({\cal E}_T)\le e^{-r_Tt_T^2/2} &\text{在无峰端},\\
 \Pr_{\rm ind}({\cal E}_T)\le e^{-2r_Tt_T^2} &\text{在任意两栏独立时}.
 \end{array}
 \tag{DOB28}
\]
此处及下文的有界和估计可对每项的中心化对数母函数取两阶导。值域宽度为 \(d\) 时，倾斜后方差至多 \(d^2/4\)，积分后再选指数参数即可。在事件上换到两栏独立的底，记这两串的实际信息密度为 \(\imath_{\rm iid}\)，则
\[
 \Pr\{\imath_{\rm iid}<r_T t_T^2\}
       \le e^{-2r_Tt_T^2}+e^{-r_Tt_T^2}
     \quad\text{在正峰列},\qquad
 I_{\rm iid}\longrightarrow0 \quad\text{在无峰端}.
 \tag{DOB29}
\]
后式依原限、层限、长盒限，用 DOB26 的 \(4r_T\Delta_M^2\) 即够。若预先选了充分大的固定 \(C_0\)，可把 \(T^{3/2}\) 全换成 \(C_0 T\)。这一节收费的是许多**独立启动值**。下一节将信息集中到一个待辨认的启动值上。

## 5　任意一批比较者与长时长上的同一个读法

### 5.1　最小协方差及无峰端的全曲线

对每张有限格定义
\[
 {\cal Q}_c(p,q)=\min_{z\in{\cal Z}_{p,q}}Q_c(z).
 \tag{DOB30}
\]
在 \(L^2(\pi^2)\) 里许可集非空、闭凸且有界。\(z\mapsto H_z\) 是到 \(L^2(\pi;{\cal H})\) 的有界线性映射，\(Q_c\) 又是乘上 \(P_{c/2}J\) 后的平方范数。故由弱紧性和弱下半连续性有最小者。可用逐次加密的有限分割，取 \(z\) 在两个参数分格上的条件期望。常数上端、行和上端与总质量都保留，二范逼近给目标值逼近。每个有限表的二次型只由 DOB12 的真实两时刻律和独立片给出。

在 DOB4 的原限和层限后，以 \(k=k_*\) 记，固定 \(p,q,c,T\)，有
\[
 \boxed{\quad
 {\cal Q}_c(p,q)\longrightarrow
 \begin{cases}
 (p-1/(kq))_+^2/[4(1-1/k)],& k>1,\\
 0,&k=1 .
 \end{cases}\quad}
 \tag{DOB31}
\]
证明先置 \(b_1(x)=\int\Phi(A(x,w))d\pi(w)\)。由 DOB18，\(\Phi(y)-y^2\) 在两个端点为零且连续，故 \(b_1\to1/k\) 于一范，\(\int\Phi(A)(1-\Phi(A))d\pi^2\to0\)。记 \(B^\circ=B-\bar B\)。DOB5 后的无峰真滞后结论给
\[
 \|B^\circ\|_2^2\to1-1/k,\qquad
 \|(P_{c/2}-1)JB\|_2^2
       \le 2(1-E_{c/2}\Phi(A))\longrightarrow0 .
 \tag{DOB32}
\]
对所有表一致地，
\[
 \begin{aligned}
 2\langle H_z,B^\circ\rangle
 &=\int z(x,w)[1-\Phi(A(x,w))-b_1(x)+b_1(w)]d\pi^2\\
 &\ge p-1/(kq)-o(1).
 \end{aligned}
 \tag{DOB33}
\]
把 \(JB^\circ\) 换成 \(P_{c/2}JB^\circ\) 的误差趋零，再用 Cauchy 给 DOB31 下端。\(k=1\) 时所有下端取零。

当 \(k>1\)，令 \(d_1=\min(kp,1/q),\ d_0=(p-d_1/k)/(1-1/k)\)，两者均在 \([0,1/q]\)。先取
\[
 z_0(x,w)=d_0+(d_1-d_0)\Phi(A(x,w)),\qquad
      A_{z_0}=\tfrac12 d_0 B^\circ+o_{L^2}(1).
 \tag{DOB34}
\]
次式由对比较片的 Cauchy 和 \(\int\Phi(A)(1-\Phi(A))\to0\)。行和在一范中趋于 \(p\)。把高于 \(p\) 的行等比缩小到 \(p\)，低于的行从余量 \(1/q-z_0\) 按比例补至 \(p\)。总一范改动趋零，共同上端给二范改动也趋零，故 \(Q_c\le\|H_z\|_2^2\) 给相同的上端。当 \(k=1\) 用常数表 \(p\)。没有先给极限整片假定一个可见的 \(k\) 类标签。

### 5.2　由最小者得到逐片保证

取任一最小者 \(z_*\)。只在终片 \(v\) 报 DOB10 的一位 \(Y\)，表用 \(z_*\)。给启动片 \(x\) 及公用方向后，\(V\) 按 DOB2 的真条件行取。比较启动片 \(x\) 与另一张 \(w\)，定义这个**单次**条件均值
\[
 m(x,w)=E[(B_\xi(x)-B_\xi(w))Y\mid U=x]
      =\tfrac12\langle B(x)-B(w),(D_c H_{z_*})(x)\rangle_{\cal H}.
 \tag{DOB35}
\]
第一个期望也积公用方向，\(w\) 在该式中为给定测试点。对任一 \(z\in{\cal Z}_{p,q}\)，沿 \(z_*\) 到 \(z\) 的线段取右导数，
\[
   \int z\,m\,d\pi^2
   =\langle JH_z,P_c JH_{z_*}\rangle
       \ge {\cal Q}_c(p,q)\ge p\mu .
 \tag{DOB36}
\]
若用距最小值至多 \(\varepsilon\) 的表，平方范数的投影不等式给
\(\|P_{c/2}J(H_z-H_{z_*})\|_2\le\sqrt\varepsilon\)
对该近优表成立。用于 DOB35 后，DOB36 对所有测试表至多损 \(\sqrt{p\varepsilon}\)。下文取最小者。有限表可取 \(\varepsilon<p\mu^2/4\) 而只损一半门槛。

若 \(\mu>0\)，必有
\[
 \boxed{\quad
 \pi\{x:\pi\{w:m(x,w)<\mu\}\ge q\}<p .
 \quad}
 \tag{DOB37}
\]
反之将坏行按共同系数缩到总质量 \(p\)，每个坏行在其低分集合上用归一化的 \(\pi\)，得到一个违背 DOB36 的表。因此选定的**同一个**终片读法，除了不足 \(p\) 的启动质量，在每张余片上对超过 \(1-q\) 的竞争者都能保住均值差。优化只看给定的 \(c\) 及静态片，短时 \(a\) 不用在试验或训练时实现。

只从这一份真滞后也能得到行密度量。记 \(\imath_c(x,v)=\log D_c(x,v)\)，\({\rm TV}\) 取事件上确界。对 DOB37 的每个好 \(x\) 取一个达标 \(w\)。若 \(V\) 按独立片取，给 \(\xi\) 后 \(Y\) 均值零。由于 DOB35 的量在 \([-2,2]\)，
\[
 \begin{gathered}
 {\rm TV}(D_c(x,\cdot)\pi,\pi)\ge\mu/4,\qquad
 \Pr_c\{\imath_c(x,V)\ge\mu/8\mid U=x\}\ge\mu/8,\\
 I(U:V)\ge(1-p)\mu^2/8 .
 \end{gathered}
 \tag{DOB38}
\]
第二式将 TV 写成行下 \(E(1-e^{-\imath_c})_+\)。末式可在密度超过一的集合及补上用对数 Jensen，二点 KL 对第一项概率的二阶导至少四。DOB38 仍容许指数小的 \(\mu\)。

若只要一个反向量，可允许所有终片 \(\pm1\) 读法，给公用方向在 \(\pi\) 下均衡。记按 DOB35 取得的 \(m\) 为 \(m_Y\)，设
\[
 {\cal G}_c(q,t)=\sup_Y \pi\{x:\pi\{w:m_Y(x,w)<t\}<q\}.
 \tag{DOB39}
\]
DOB37 给 \({\cal G}_c(q,\mu)\ge1-p\)。DOB7 给 \(|m_Y(x,w)|\le E_\xi|B_\xi(x)-B_\xi(w)|=1-\Phi(A(x,w))\)。因此对固定 \(q<1/k_*\)、\(t>0\)，无峰端 \({\cal G}_c(q,t)\to0\) 由 DOB19 直接得到。即使 \(Y\) 取遍所有片函数，比较者与被比较片仍用同一个 DOB7 公用方向，不得借比较者的值改动终片读法。

## 6　只认一张真启动片，所有副本的滞后都恰为 \(cN^2\)

### 6.1　试验与定量误差

取 \(U\sim\pi\)。给 \(U\) 后按 \(\mathcal P(d\omega\mid X_0=U)\)**独立**生成 \(r_0\) 只原圆，逐只独立更新全部边到 \(cN^2\)。每次读 \(V_i=X_0(\omega_{i,cN^2})\)。每一对 \((U,V_i)\) 的边缘都恰为真两片，给 \(U\) 后 \(V_i\) 独立，行都是 \(D_c(U,\cdot)\pi\)。不把此联合解释成给一份完整原场再分支。本节只有同一张片被指定为启动条件，演化中没有边固定。

每次用各自独立的公用方向 \(\xi_i\)。对任何候选 \(x\) 只需它的 \(r_0\) 位 \(X(x)=(B_{\xi_i}(x))_i\)。终栏取 DOB35 的 \(Y_i\)，一张终片只报一位。记 \(\Xi=(\xi_i)_i,\ Y=(Y_i)_i\) 及
\[
 S(x)=r_0^{-1}\sum_i B_{\xi_i}(x)Y_i,\qquad
 e_0=\exp(-r_0\mu^2/32).
 \tag{DOB40}
\]
在 DOB37 的好 \(x\) 及达标 \(w\) 上，给 \(U=x\) 后分数差均值至少 \(\mu\)，每项宽度四，故 \(S(x)-S(w)<\mu/2\) 的概率至多 \(e_0\)。给 \(M_0-1\) 份彼此独立且与本次启动和公用方向无关的静态候选，真启动胜过全部候选至少 \(\mu/2\) 的失率至多
\[
                         p+(M_0-1)(q+e_0).
 \tag{DOB41}
\]
真实报告无需计算 \(D_c\) 的点值。训练最小者的费用另计。

实际条件信息密度记为
\[
 {\cal I}_{\rm bit}=\log\frac{\Pr(X(U),Y\mid\Xi)}
                   {\Pr(X(U)\mid\Xi)\Pr(Y\mid\Xi)},\qquad
 {\cal I}_{\rm raw}=\log\frac{d{\cal L}(U,V_1,\ldots,V_{r_0})}
                         {d\pi\,d{\cal L}(V_1,\ldots,V_{r_0})}.
 \tag{DOB42}
\]
第一式概率在实得字上取，方向表自身的熵没有计入。第二式的终栏底是混合后的真实终栏边缘。对任意 \(y>0\)，两项各自满足
\[
 \boxed{\quad
 \Pr\{{\cal I}<\log(1/q)-2y\}
       \le p+(2+e_0/q)e^{-y}.
 \quad}
 \tag{DOB43}
\]
为证，给全部报告和方向，取
\[
 R_*(x)=\pi\{w:S(w)\ge S(x)\},\quad
 E_*=\{R_*(U)\le q e^y\}.
 \tag{DOB44}
\]
以 DOB40 的条件界在好 \(x\) 上对 \(w\) 积分，得 \(E[R_*(x)\mid U=x]\le q+e_0\)。故 \(\Pr(E_*^c)\le p+(1+e_0/q)e^{-y}\)。若启动栏独立，则固定终栏和方向后 \(E_*\) 的概率至多 \(q e^y\)，按分数从大到小排，平手全部收入即可。事件只读两串和方向，故在事件上换底得 DOB43 的首种读法。对第二种，把公用方向和私随机数按原核附加到两律上，密度比仍为 \(\exp{\cal I}_{\rm raw}\)，独立底上的事件概率不动。没有由平均互信息的数据处理直接推断逐点不等式。

### 6.2　几乎整个 \(\log K\) 及完全预定的次数

在 DOB3 的共同列上，取任意 \(0<\zeta<\gamma/4\)。令
\[
 \begin{gathered}
 0<\nu\le1/4,\quad 50\nu C_R\le\zeta/4,\quad
 b=\lfloor\nu N\rfloor,\quad a=\nu^2/2048,\quad
 \theta=\max(1,c/(2a)),\quad p=e^{-\zeta T/100},\\
 qK\ge e^{\zeta T},\quad q\le1,\qquad
 \delta=\exp(-2\theta\zeta T).
 \end{gathered}
 \tag{DOB45}
\]
充分细的原格有 \(b\ge\nu N/2\)，故 DOB5 适用且
\[
 \sigma\log r\le50\nu C_R T,\qquad
 p^{21}r^{-\sigma}\ge e^{-23\zeta T/50},\qquad
 h\ge \tfrac12 e^{-\zeta T/2},\qquad \mu\ge\delta
 \tag{DOB46}
\]
于充分大固定 \(T\)。末项只需 \(e^{\zeta T}\ge64\)。后文可把 DOB40–41 中的 \(\mu\) 换成较小的 \(\delta\)。

先取
\[
 q=e^{\zeta T}/K,\quad r_0=\left\lceil32\delta^{-2}(1+L+T)\right\rceil,
 \quad M_0=\lfloor K e^{-2\zeta T}\rfloor .
 \tag{DOB47}
\]
则 \(e_0\le q\)，在 DOB43 用 \(y=\zeta T\) 得
\[
 \boxed{\quad
 \Pr\{{\cal I}<L-3\zeta T\}\le p+3e^{-\zeta T},\qquad
 \Pr\{\text{真者未以 }\delta/2\text{ 的余量胜出}\}
       \le p+2e^{-\zeta T}.
 \quad}
 \tag{DOB48}
\]
这是给本格 \(K\) 后的读法，只用确定的静态数。若不愿用 \(K\) 选长度，任取 \(0<\rho<\gamma\)，再选 \(0<\zeta<(\gamma-\rho)/4\)，令
\[
 q=e^{-(\rho+3\zeta)T},\quad
 r_0=\left\lceil32\delta^{-2}(1+(\rho+3\zeta)T)\right\rceil,\qquad
 M_0=\lfloor e^{\rho T}\rfloor .
 \tag{DOB49}
\]
此时 \(qK\ge e^{\zeta T}\)，同样失率下，两种信息密度门槛可用 \((\rho+\zeta)T\)。若 \(L\) 远大于 \(T\)，没有用与 \(L\) 无关的报告长度索取整个 \(L\)。事实上全体 \(M_0\) 份候选独立，均匀隐藏真者序号时，固定公用随机数与候选表后，终栏 \(r_0\) 位最多给出 \(2^{r_0}\) 种答案。因此任何成功率都至多 \(2^{r_0}/M_0\)。

### 6.3　反向只看启动位

在无峰端，固定 \(T,r_0\) 和任意小 \(\eta>0\)，DOB19 给出本片的高亲和邻居的质量趋 \(1/k_*\)。对这些邻居，每位不一致的均值至多 \((1-\Phi(1-\eta))/2\)。其余邻居中 \(A\) 趋零的一组仍可能偶然报出同码。先送原限、层限，再令 \(\eta\downarrow0\)，只用同码质量的下端得到
\[
 \Pr\big\{\pi\{w:X(w)=X(U)\}<1/k_*-\varepsilon\big\}
       \longrightarrow0\qquad(\varepsilon>0).
 \tag{DOB50}
\]
在任意终栏上都有
\[
 {\cal I}_{\rm bit}\le-\log\pi\{w:X(w)=X(U)\}.
 \tag{DOB51}
\]
右侧取给定方向表后的静态字概率。故 \({\cal I}_{\rm bit}\le\log k_*+o_P(1)\)，这里上端在固定 \(T\) 先读。即使终栏报出的内容扩至全部 \(V_i\) 仍成立。相同结论对 **\({\cal I}_{\rm raw}\)** 没有证明。只要预定 \(r_0(T)\) 每个 \(T\) 是有限数就行。若依 DOB47 选次数，无峰时每个固定 \(T\) 的尾部也有一个共同有限上端，可先对最长的字用 DOB50。

任意固定 \(c>0\)，无须知道 \(\gamma,C_R\)，可直接取
\[
 r_0(T)=\lceil e^{T^{3/2}}\rceil,\quad
 q_T=e^{-\sqrt T},\quad p_T=e^{-\sqrt T},\qquad
 {\cal E}^{\rm bit}_T=\{{\cal I}_{\rm bit}\ge\tfrac12\sqrt T\}.
 \tag{DOB52}
\]
终片用 \({\cal Z}_{p_T,q_T}\) 的 DOB30 最小者。正峰列上 \(p_T\ge e^{-\zeta T/100}\)，DOB46 的 \(h,\mu\) 下端依然有效，\(e_0\le q_T\)。在 DOB43 取 \(y=\sqrt T/4\)。因此
\[
 \liminf_T\limsup_m\liminf_{\rm orig}\Pr({\cal E}^{\rm bit}_T)
       ={\bf1}_{\{\limsup_m b_m>0\}}.
 \tag{DOB53}
\]
同样可用 DOB39 的单次读数，
\[
 \boxed{\quad
 \liminf_T\limsup_m\liminf_{\rm orig}{\cal G}_c(e^{-\sqrt T},e^{-T^{3/2}})
       ={\bf1}_{\{\limsup_m b_m>0\}} .
 \quad}
 \tag{DOB54}
\]
两式最内可改上极限。也可在 DOB52 以 \(q_T=e^{-\rho T}\) 和门槛 \(\rho T/2\) 取某个充分小的固定 \(\rho>0\)，有正峰时存在这种 \(\rho\)，无峰时每个 \(\rho>0\) 都给零。

## 7　共用完整启动值，不给启动片，也不求长时长两片密度

上节给同一片后要按真实条件律独立抽其余变量。现在只抽**一份完整平稳原场**。两栏分别从这一份出发，到一组指定时长后各报一位。每个编号对应一对真滞后 \(cN^2\)。本节须明确，计分时跨编号乘积的时长也会用到，不能由只给 \(D_c\) 的孤立样本实现。

### 7.1　由一小段正实轴恢复短时乘子

给 \(0<a<s_0,\ w>0\)，取整数 \(J_0\ge1\)，设 \(d=w/J_0,\ \alpha=(s_0-a)/d\)。令 \(u_j\) 为下列多项式的系数，其中 \((\alpha)_k=\alpha(\alpha+1)\cdots(\alpha+k-1)\) 和 \((\alpha)_0=1\)，
\[
 \sum_{j=0}^{J_0} u_j y^j
     =\sum_{k=0}^{J_0}\frac{(\alpha)_k}{k!}(1-y)^k,\quad
 \sum_j u_j=1,\quad
 W=\sum_j|u_j|\le [2e(1+(s_0-a)/w)]^{J_0}.
 \tag{DOB55}
\]
取系数绝对和，用
\(\sum_{k\le J_0}(\alpha)_k/k!=(\alpha+1)_{J_0}/J_0!\)
和 \(J_0!\ge(J_0/e)^{J_0}\) 即得。置
\[
 \lambda=\min\{\log 4,\ a/[4e(s_0-a+w)]\},\quad
 R_s(x)=\sum_j u_j e^{-(s_0+jd)x}.
\]
则在整个非负谱轴有
\[
        0\le e^{-ax}-R_s(x)\le e^{-\lambda J_0}
            \qquad(x\ge0).
 \tag{DOB56}
\]
确实取 \(y=e^{-dx}\)，把 \(y^{-\alpha}\) 在 \(1-y\) 展开，全项为正。若 \(x\ge J_0/[4e(s_0-a+w)]\)，直接以 \(e^{-ax}\) 估尾。否则对 \(k>J_0\)，有
\[
 \frac{(\alpha)_k}{k!}(1-e^{-dx})^k
 \le [e(1+\alpha/k)dx]^k\le4^{-k}.
 \tag{DOB57}
\]
余项相加得 DOB56。这是带符号的线性组合。下文只对实得符号读数做相同线性运算，未用负权生成任何场。

### 7.2　两栏没有公用边值

任给 \(0<w\le c/4\)，安排
\[
 s_j^+=c/2+jd,\qquad s_j^-=c/2-jd,\qquad
 d=w/J_0,\quad 0\le j\le J_0,\quad
 0<a\le(c/2-w)/2 .
 \tag{DOB58}
\]
前栏按 \(s_0=c/2\)，后栏按 \(s_0=c/2-w\) 取 DOB55 系数，后栏将编号倒过来与 DOB58 对齐。记 \(W_\pm\) 为各自系数绝对和，\(\lambda_*\) 为两个 DOB56 指数中的小者。令
\[
 R_\pm=\sum_j u_j^\pm P_{s_j^\pm},\qquad
    \|R_\pm-P_a\|\le e^{-\lambda_* J_0},\qquad 0\preceq R_\pm\preceq P_a .
 \tag{DOB59}
\]
它们作用在未切的整圆空间。没有断言 \(R_\pm\) 逐点保正。

抽 \(\omega\sim\mathcal P\)。对 \(i=1,\ldots,r_1\) 与所有 \(j\)，给这同一份 \(\omega\) 后独立走两支，辅助时长分别为 \(s_j^\pm N^2\)，两端只读 \(U_{ij}^\pm=X_0(\omega_{ij}^\pm)\)。同一编号 \(i,j\) 的两栏恰为真滞后 \(cN^2\)。跨 \(j,k\) 的两栏滞后恰为 \((c+(j-k)d)N^2\)。这两条都由可逆性和整圆半群给出。重复的分支使用独立驱动，绝不在已更新以后再固定某处的原边。

每个 \(i\) 共用一个独立方向 \(\xi_i\)，报两张二进制表，分数为
\[
 S_*=\frac1{r_1}\sum_{i=1}^{r_1}
     \left(\sum_j u_j^+ B_{\xi_i}(U_{ij}^+)\right)
     \left(\sum_j u_j^- B_{\xi_i}(U_{ij}^-)\right).
 \tag{DOB60}
\]
只监视分数时每个方向至多需要 \(2(J_0+1)\) 张片的 Gram 表。独立对照取 \(\omega,\widetilde\omega\) 为两份独立的完整平稳原场，前栏共用第一份，后栏共用第二份，公用方向不变。这样每一栏内部的真实联合保留。下式在真试验令 \(\widetilde\omega=\omega\)。
\[
 \begin{aligned}
 M_R(\omega,\widetilde\omega)&=
    \langle R_+ JB(\omega),R_- JB(\widetilde\omega)\rangle_{\cal H},\\
 M_a(\omega,\widetilde\omega)&=
    \langle P_a JB(\omega),P_a JB(\widetilde\omega)\rangle_{\cal H},\\
 E|M_R-M_a|&\le2e^{-\lambda_*J_0},\\
 \Pr\{|S_*-M_R|\ge t\}&\le
          2\exp(-r_1 t^2/(2W_+^2W_-^2)).
 \end{aligned}
 \tag{DOB61}
\]
条件于两份启动值，\(M_R\) 是分数均值，各个 \(i\) 独立，单项绝对值至多 \(W_+W_-\)。第三行只用每份启动的边缘、DOB59 和二范 Cauchy。因此即使给完整启动值后各个读数的条件律非常不同，这一步也不对单个实得起点声称一致的外推误差。

### 7.3　原根上的失守率

另设 \(2aN^2\le b^2/512\) 以便用 DOB5。在真试验中给 \(\omega\) 后，若仅在证明中独立各走 \(aN^2\)，展开 \(M_a(\omega,\omega)\) 就是相应两片的 \(\Phi(A)\) 的条件均值。故由条件负幂 Jensen，
\[
 E_{\rm true} M_a^{-1/n}\le2^{1/n}r^{\sigma/n},\qquad
 M_a\ge0,\qquad E_{\rm ind}M_a\le K^{-1}.
 \tag{DOB62}
\]
末两项来自原片配对和 DOB5、7。实际试验没有这两个短时读数。取 \(0<t<1/2\)，则
\[
 \begin{aligned}
 e_*&=8e^{-\lambda_*J_0}/t+
                   2\exp(-r_1 t^2/(32W_+^2 W_-^2)),\\
 \Pr_{\rm true}\{S_*<t\}&\le (4t r^\sigma)^{1/n}+e_*,
 &\Pr_{\rm ind}\{S_*\ge t\}&\le2/(Kt)+e_* .
 \end{aligned}
 \tag{DOB63}
\]
将 DOB61 的两份误差各限制到 \(t/4\)。真端用 \(M_a\ge2t\)，独立端只须 \(M_a<t/2\)。

在 DOB3 的共同列上给任意 \(0<\rho<\gamma\)，选 \(0<\zeta<(\gamma-\rho)/4\)，按 DOB45 选 \(\nu,b\)，改取 \(a=\min(\nu^2/4096,c/8)\)。可用以下参数，
\[
 \begin{aligned}
 t&=e^{-\zeta T},\qquad
 J_0=\left\lceil(\rho+4\zeta)T/\lambda_*\right\rceil,\qquad
 r_1=\left\lceil32 W_+^2 W_-^2 t^{-2}(\rho+3\zeta)T\right\rceil .
 \end{aligned}
 \tag{DOB64}
\]
于是 \(e_*\le 10e^{-(\rho+3\zeta)T}\)，真端失率指数小，独立端误报至多 \(12e^{-(\rho+3\zeta)T}\)。用 \({\cal I}_*\) 记**两张二进制表**在给全部公用方向后的实际联合对数密度比，可在 \(S_*\ge t\) 上直接换底，
\[
       \boxed{\quad
       \Pr_{\rm true}\{{\cal I}_*<\rho T\}
                \le C e^{-\eta T}\quad(\eta>0).
       \quad}
 \tag{DOB65}
\]
对原片表的实际对数密度比也成立。每栏还可各自丢掉方向，把它当作共有私币时，两张表可能自带方向信息，故 DOB65 只在说明过的条件底上解释。若要找出 \(\lfloor e^{\rho T}\rfloor\) 份独立完整启动中与前栏同根的那一份，逐候选对比后取唯一达标者即可，未中和误中的并仍指数小。每一个候选的内部都要按后栏的共根律抽取。

固定 \(w/c\in(0,1/4]\) 后，所需时长种类为 \(O(1+(1+c)T)\)，分支数和每栏报告位数至多 \(e^{C(1+c)T}\)。更小的 \(w\) 也可预取。比如 \(w=c/(4T)\)，在每个固定 \(T\) 仍为有限菜单，时长种类同阶，对数开销为 \(O((1+c)T\log(2T))\)。同编号时长之和始终精确为 \(c\)。跨编号误差虽趋零，不能据此将全部 \(P_{s_j^\pm}\) 改为 \(P_{c/2}\)。

### 7.4　无峰和两个同根限序

无峰端固定 \(T,J_0,r_1\)。任何两份由同一完整启动独立走有限时长后所得的片，在原限和层限后都满足 \(A\to1\)。同根各片和未公开的启动片也一样。故每个 \(i\)，同根的所有位与启动片对 \(\xi_i\) 的符号相同，失率趋零。因系数和等于一，在真端 \(S_*\to1\)。独立端则可将各个 \(i\) 的乘积换成两份启动片符号的乘积。由 DOB19、7，给两片后同号率为 \((1+\Phi(A))/2\)，所以沿 DOB64
\[
 \begin{aligned}
 \lim_{T\to\infty}\lim_m\lim_{\rm orig}
     \Pr_{\rm ind}\{S_*\ge t\}&=1/k_*,\\
 {\cal I}_*&\le\log k_*+o_P(1)
                  \quad\text{于每个固定 }T\text{ 的原限与层限}.
 \end{aligned}
 \tag{DOB66}
\]
第一行用 \(r_1t^2\to\infty\)，在相关为零的部分用有界和上端。第二行可按 DOB50 的邻居质量证明。给方向时前栏整表与重复启动字的分布的 TV 平均趋零。固定有限字母表上实得字的条件概率因而只差 \(o_P(1)\)，再用 DOB51 即得。这个无峰反向不要求对独立启动的所有裸片逐项控制最高频率信息。

### 7.5　若坚持一致地逼近热乘子

这里只给标量逼近的代价。设 \(0<a\le s_0/2,\ s_j\ge s_0\)，在 \(x\ge0\) 上以 \(m_0\) 项 \(\sum_j v_j e^{-s_j x}\) 逼近 \(e^{-a x}\)，一致误差 \(\epsilon\)。则
\[
 \epsilon\ge 2^{-1/2}\prod_j\frac{s_j-a}{s_j+3a}
               \ge 2^{-1/2}e^{-8a m_0/s_0},\qquad
 \sum |v_j|\ge 2^{-s_0/a}\epsilon^{1-s_0/a}
                     \quad(0<\epsilon\le1/2).
 \tag{DOB67}
\]
相同节点先合并，放回重复因子只会削弱下端。用底 \(e^{-2a x}dx\) 作最小平方投影。记最优余项为 \(f\)，有理式
\[
  F_f(z)=\int_0^\infty f(x)e^{-(z+2a)x}dx
       =\frac1{z+3a}-\sum_j\frac{v_j^*}{z+s_j+2a}
 \tag{DOB68}
\]
在 \(s_j\) 全为零。它等于一常数乘
\((z+3a)^{-1}\prod_j (z-s_j)/(z+s_j+2a)\)。
在 \(-3a\) 取留数一，再代入 \(a\)，有
\(F_f(a)=\|f\|_2^2=(4a)^{-1}\prod_j[(s_j-a)/(s_j+3a)]^2\)。
一致逼近的平方积分至多 \(\epsilon^2/(2a)\)。用 \(\log(1+4a/(s_0-a))\le8a/s_0\) 即得。绝对和的下端在 \(x=a^{-1}\log(1/(2\epsilon))\) 直接代入即可。固定比例窗口、固定精度指数时，DOB55–57 在节点数与系数绝对和的对数上达到同阶。

窗口趋窄还有单独的开销。若 \(s_j\in[s_0,s_0+w]\)，取
\(D=(e^{-a/s_0}-e^{-1})/(1+e^{-1})>0\)。
对任意整数 \(l\ge1\)，
\[
   D^l\le \epsilon+
      \left(\frac{w}{(e+1)s_0}\right)^l\sum_j|v_j| .
 \tag{DOB69}
\]
将 \(((y-e^{-1})/(1+e^{-1}))^l\) 的系数用在 \(x=i/s_0,\ 0\le i\le l\) 的函数值上。系数绝对和为一，真值给 \(D^l\)，每个节点的绝对值按微分中值至多给括号的 \(l\) 次幂。固定 \(a,s_0\)，若 \(\epsilon\le e^{-\eta T}\)，取 \(l\) 为充分小固定倍数的 \(T\) 即知 \(w\asymp T^{-1}\) 时系数绝对和的对数至少为 \(c_1T\log T\)。此处只限制一致逼近整条谱轴的线性读法，不是所有识别器的下界。

## 8　一个需要指数多副本的光滑紧空间对照

下面只检验由 DOB5、正传递、真实圆和光滑单位阵扩散能推到多远。构造的片是连通平坦环面，每个时间格位都更新。物理整圈热迹至少按维数指数增长。可是某一固定辅助时长以后，**给定任意完整启动值**，一张终片对单片边缘的对数密度都一致指数小。全段不借长时混合假设。

### 8.1　一列环面

取大偶数 \(D\)。这里 \(D\) 只扮演增长参数，不解释成四维 Wilson 盒上的空间坐标。先取余体积为一的格 \(\Lambda\subset\mathbb R^D\)，使
\[
 \min_{\xi\in\Lambda^\vee\setminus0}|\xi|\ge\sqrt D/8,\qquad
 \sqrt P\,\mathbb Z^D\subset \Lambda^\vee
 \tag{DOB70}
\]
其中 \(P>\max(D,64)\) 为素数。给出存在性证明。在 \(\mathbb F_P^D\) 中取均匀的 \(D/2\) 维子空间 \(C\)，令
\(\Lambda^\vee=P^{-1/2}\{z\in\mathbb Z^D:z\bmod P\in C\}\)。
余体积由指数 \(P^{D/2}\) 得一。每个非零向量落在子空间的机会为
\((P^{D/2}-1)/(P^D-1)<P^{-D/2}\)。非零的 \(P\) 倍向量长度已超过 \(\sqrt{PD}/8\)。把其余可能过短的整数点各加单位立方体，计数上端为
\[
   {\rm vol}\,B_{\sqrt D(\sqrt P/8+1/2)}
       \le [\sqrt{2\pi_{\rm circ} e}(\sqrt P/8+1/2)]^D<P^{D/2}.
 \tag{DOB71}
\]
第一步体积估计将球上为一下界的径向高斯积到全空间，第二步用 \(\sqrt{2\pi_{\rm circ} e}<5\) 和 \(1/8+1/(2\sqrt P)<3/16\)。并集界得 DOB70。下文固定一只这样的格。记片空间 \(X=\mathbb R^D/\Lambda\)，底为概率 Haar。

### 8.2　每步都是实际高斯面权

先用有限组非零频率 \(\xi\in\Lambda^\vee\) 和正权 \(w_\xi\)，取
\[
  E(x)=\left(\frac{\sqrt{w_\xi}}{2\pi_{\rm circ}}
             \big(\cos(2\pi_{\rm circ}\xi\cdot x),\sin(2\pi_{\rm circ}\xi\cdot x)\big)\right)_\xi,
    \qquad\sum_\xi w_\xi\,\xi\xi^\top=I .
 \tag{DOB72}
\]
可先给一组整格基充分小的相同正权。余下矩阵严格对角占优，对每个非零非对角元 \(b_{ij}\)，按其符号用 \(\sqrt P(e_i\pm e_j)\) 付 \(|b_{ij}|/P\)，余量正对角用 \(\sqrt P e_i\) 支付。于是 \(E\) 为光滑单射，微分等距。置
\[
 t_0=1/(16\pi_{\rm circ}),\quad \beta_N=N/(2t_0),\qquad
 S_N(x,y)=Z_N^{-1}\exp(-\beta_N |E(x)-E(y)|^2/2).
 \tag{DOB73}
\]
只在此节 \(S_N\) 指一步核。常数 \(Z_N\) 使行和为一。核只依差，逐点正。它的 Fourier 系数在每个频率都严格正，因为每个 \(\exp(a\cos\theta)\) 展开后正负各次幂的系数均正，所选频率又含整格基。故已经以首根归零。取整圆真律和单位阵生成元
\[
 d\mathcal P=K^{-1}\prod_{j\bmod N} S_N(x_j,x_{j+1})\,dx_j,\qquad
      G=\beta_N^{-1}d_{\mathcal P}^*d .
 \tag{DOB74}
\]
\(K=\operatorname{Tr} S_N^N\)，任一片的边缘均匀。每个有限 \(D,N\) 上连通、紧、光滑且严格椭圆。

此例有 DOB5 的**同一组常数**。逐项核对 [DPE7–31](../physical-persistence200/README.md) 即可。DPE7–13 用到的正核、平方根谱与静态条件分解都保留。DPE14 的两个欧氏末端改成 \(E(x_j),E(x_{j+1})\)，桥方差率 \(1/\beta_N\)，原核的归一常数与端点无关，故 DPE17–18 的后向热式不改。求原变量的梯度时每个末端的微分范数至多一，每片至多出现两次。没有连接键，DPE20 的系数至多 \(2((1-u)^2+u^2)\le2\)。由此 DPE21–31 的换底、型导数和逆幂原样成立。这里特意没有把环面上的绕圈高斯核逐步展开后忘掉绕数导数。

### 8.3　先逐盒加细

对固定 \(D\)，记 \(\rho_N(\xi)\) 为 DOB73 的一步 Fourier 系数。在零点 \( |E(y)-E(0)|^2=|y|^2+O_D(|y|^4)\)，远离零点有正下界。换元 \(y=z/\sqrt N\)，用局部高斯支配，在 \(1-\rho_N\) 中用 \(1-\cos\) 的二阶式，得
\[
     N(1-\rho_N(\xi))\longrightarrow
        4\pi_{\rm circ}^2 t_0 |\xi|^2
 \tag{DOB75}
\]
对任一固定 \(\xi\)。为核对热迹的尾，用半径 \(1/\sqrt N\) 球上 \(S_N(0,y)\ge c_D N^{D/2}\)，有
\[
  1-\rho_N(\xi)\ge c'_D\min(|\xi|^2/N,1),\qquad
     \sum_\xi \rho_N(\xi)^2\le C_D N^{D/2}.
 \tag{DOB76}
\]
首式缩到单位球，频率小时在更小球用二阶下端，非零紧频段由连续性和严格正，趋无穷时按一方向积分振荡余项趋零。次式用 Parseval 和核的最大值。于是 \(|\xi|\le\sqrt N\) 上的半圈及整圈权受共同高斯支配，余下按第二式乘 \((1-c'_D)^{N/2-2}\) 即可。

写
\[
 \Theta_t(y)=\sum_{\xi\in\Lambda^\vee}
 e^{-4\pi_{\rm circ}^2t|\xi|^2} e^{2\pi_{\rm circ}\mathrm i\,\xi\cdot y}
   =(4\pi_{\rm circ}t)^{-D/2}
                  \sum_{\ell\in\Lambda}e^{-|y+\ell|^2/(4t)} .
 \tag{DOB77}
\]
第二式的每个 Fourier 系数由欧氏高斯积分直接给出。由 DOB75–76，
\[
 \lim_N K=\Theta_{t_0}(0)\ge2^D,\qquad
 \lim_N R=\Theta_{t_0/2}(0)/\Theta_{t_0}(0)\le2^{D/2},
 \qquad \lim_N\log K\le C D .
 \tag{DOB78}
\]
前两项用右侧的绕圈和。末项用 DOB70，在 \(\sqrt D/8\) 的整数倍之间按壳计数。以 \(\sqrt D/16\) 为半径的不交球给第 \(j\) 壳上端 \((2j+3)^D\)，从 \(j=1\) 起相加
\(\sum_j [(2j+3)\exp(-4\pi_{\rm circ}^2t_0 j^2/64)]^D\)
至多为固定常数的 \(D\) 次幂。故充分大固定 \(D\) 及各自充分细格有 DOB3 的数值条件，\(T\) 换成 \(D\)。没有在 \(N\) 随 \(D\) 同增时调用逐盒误差界。

### 8.4　真正整圆扩散中强制存在的共同平移

写 \(D_\alpha=\sum_j\partial_{x_j^\alpha}\)，总平移保持 DOB74。将原单位阵分解为到对角方向的正交投影及补投影，
\[
    G=G_\perp-\frac1{N\beta_N}\sum_{\alpha=1}^D D_\alpha^2,
 \qquad
   P_c=e^{-cN^2 G_\perp}
           \exp\!\left(2t_0 c\sum_\alpha D_\alpha^2\right).
 \tag{DOB79}
\]
\(G_\perp\) 为补投影对应的同底散度型。它的光滑常扩散矩阵和光滑漂移在紧环面上给保概率半群，且与所有共同平移交换。可在每个共同平移 Fourier 空间验证分解，也可将补投影扩散另加一份独立的共同平移布朗运动，乘积法则即得原生成元。故任给整圆启动值 \(\omega\)，终片行密度 \(H_c(\omega,v)\) 为某份片概率卷上 \(\Theta_{2t_0 c}\)。所有位置、所有 \(N\) 一致有
\[
 \begin{aligned}
 \sup_{\omega,v}|H_c(\omega,v)-1|
 &\le\sum_{j\ge1}\exp[D(\log(2j+3)-\pi_{\rm circ} c j^2/128)]\\
 &\le 2e^{-\pi_{\rm circ} c D/256}=:\eta_{D,c},
                    \qquad c\ge256 .
 \end{aligned}
 \tag{DOB80}
\]
这里 \(\log(2j+3)\le j^2\log5\)。尤其 \(\sup|\imath_c|\le2\eta_{D,c}\)。每一根正交于常数的片函数提升后只有非零共同平移频率，按 DOB79 甚至有
\[
     Q_c(z)\le e^{-\pi_{\rm circ} c D/128}Q_0(z)
                 \qquad(c\ge0).
 \tag{DOB81}
\]
故 DOB17 中指数随 \(cD\) 线性增长的阶，对这一较大的类不能普遍降掉。

若 \(r_0\) 张终片在同一份完整启动后独立分支，或给同一张启动片后各自补圆再独立走，均有
\[
 I(\text{共同启动资料}:V_1,\ldots,V_{r_0})\le r_0\eta_{D,c}^2
                    \qquad(c\ge256).
 \tag{DOB82}
\]
在固定启动下，各行相对均匀底的 KL 至多为密度减一的平方积分。积底的 KL 扣掉终栏边缘的 KL 后才是互信息。取共同启动为一张片时，给片的行是 \(H_c\) 的条件平均。公用方向独立时可带在条件中，后续两侧各自处理不能增大此信息。于是要在此例给固定正倍数的 \(D\) 信息，次数至少为 \(C_1D e^{\pi_{\rm circ} cD/128}\)。同样结算适用于 \(r_0\) 个独立的真滞后对。这个下界针对明确的抽样律，不推出 Wilson 原场的必要样本数。

## 9　物理门槛反查

### 9.1　三色自由 Maxwell 在同一固定热长

沿 [DAP49–56](../physical-aperture199/README.md)、[DPE63–66](../physical-persistence200/README.md)，非零实横模取整场单位扩散。紧平坦角保留实提升和整数绕数，磁通量与时间绕数在辅助过程保持。物理边长 \(l=(T,8,32)\) 固定加细，在非零波数 \(k\) 上设
\[
 Q=8\pi_{\rm circ}\sqrt{\sum_i(k_i/l_i)^2},\quad
 \rho=\operatorname{sech}(Q/2),\quad
 r_c(Q)=
 \frac{\sum_{j\in\mathbb Z}e^{-c(Q^2+4\pi_{\rm circ}^2j^2)}/(Q^2+4\pi_{\rm circ}^2j^2)}
      {\sum_{j\in\mathbb Z}1/(Q^2+4\pi_{\rm circ}^2j^2)} .
 \tag{DOB83}
\]
\(\rho\) 是静态物理对径的相关，\(r_c\) 是同片真辅助滞后。对每一份实振子，直接积 DPE66 的亲和度得
\[
 E_c A_k=\left(1+\frac{\rho^2(1-r_c)}{2(1-\rho^2)}\right)^{-1/2},
       \qquad E_{\rm ind} A_k=
              \left(1+\frac{\rho^2}{2(1-\rho^2)}\right)^{-1/2}.
 \tag{DOB84}
\]
这里只在本节 \(A_k\) 表单模因子。对全部非零波数有六份实振子的计数，共轭对按两个实相位。取 \(k_2=0,\ k_3=1,\ |k_1|\le T/32\)，每个固定 \(c>0\) 下 \(r_c\) 有共同正下端，\(\rho\) 在 \((0,1)\) 中的一个紧段。因此有正比例于 \(T\) 个独立实模，各个因子之比有大于一的共同下端。其余因子比均至少一。独立底全部振子的负对数和为 \(O(T)\)。确实
\[
        \tfrac12\log(1+\rho^2/(2(1-\rho^2)))
              \le -\log(1-e^{-Q})+\log(1+e^{-Q}).
 \tag{DOB85}
\]
右端由 \(1-\rho^2=\tanh^2(Q/2)\) 得到。按正级数展开，每项的纵向非零波数和至多 \(C T/j\)，两横向和有共同上端，纵向零而横向非零的项有指数尾。裸格正弦弦线给相同型支配，可先逐盒加细。

固定耦合磁通量的静态独立命中率为整数高斯权的平方和，至少 \((1+T)^{-C}\)。每一方向的高斯系数及倒数在固定其余边长后都至多按 \(T\) 的幂增长，比较零项与整和即可。平坦角含全绕数，单角对角热核为常数，独立底的 \(E A\) 等于首根归零热迹的倒数。该热迹也为至多多项式的整数高斯和。紧角和磁标记的真滞后亲和度均值不小于独立底，由正半定辅助半群作用于片特征向量即得。因此对完整自由对照
\[
  E_{\rm ind} A\ge e^{-C T},\qquad
  E_c A\ge e^{d_c T}E_{\rm ind} A,\qquad d_c>0 .
 \tag{DOB86}
\]
对 \(M=T^2\) 及任意 \(z\in{\cal Z}_{1,1/M}\)，DOB13 的直接估计给
\[
   \langle JH_z,P_cJB\rangle\ge
   \tfrac14 E_c A-\tfrac12(M+1)E_{\rm ind}A
       \ge \tfrac18 E_c A
 \tag{DOB87}
\]
于充分大 \(T\)。用 \(P_{c/2}\) 在两端作 Cauchy 给 \(Q_c(z)\ge (E_c A/8)^2\)。特别自由色可以通过 DOB23 的正峰端。甚至每个上述带内实振子的符号乘积均值为 \(\Phi(r_c)\)，对固定 \(c\) 有共同正下端。取全部这些独立模的平均，DOB28 同法在一对原片上得到
\(\Pr\{\imath_c\ge d'_cT\}\ge1-Ce^{-d'_c T}\)。
因此 §8 的上端不能直接搬到 Maxwell，也不能只依赖扩散型和热迹把 DOB23 证明为无峰端。

### 9.2　换限序及其他反例

* [紧致 \(U(1)\)](../../2026-12-14/physical-neutral106/CONTROLS.md) 在 \(\beta=B_0\log(1/a_{\rm lat}),\ B_0>8\) 的无缺陷对照，平坦紧角使逐盒热秩发散，非零横模保留三时严格凸性。以 \(v_j=\coth(\pi_{\rm circ} j/32)\)，一色、三色的三时比上端 \([4v_1v_3/(v_1+v_3)^2]^r<1,\ r=1,3\)。这条历史不具普通 S1。未把保绕数提升的自由扩散替换成紧 Wilson 原作用更新。
* [三色 Maxwell 的换序](../physical-hodge136/README.md) 先逐个物理盒加细，再取空间 \((x,Y,Z)\)、热长 \(\rho_0 x\)。纵模 \(xE\to2\pi_{\rm circ}\)，方盒 \(Y=x\) 有 \(YE=2\pi_{\rm circ}\)，反向一对零总动量有 \(4\pi_{\rm circ}<32\)。只固 \(Z\) 而增 \(x=Y\) 时，平坦通量因子渐近 \([x/(\rho_0 Z)]^3\)，三时比留 \(64/27\)。固定 \(Y,Z\) 只增 \(x\) 时 \(YE\to0\) 且热秩有界。DOB83 的固定热长下有线性多个带内模，换热长以后不能沿用这个计数。
* 对等边共形，若普通全热迹有正有限极限，则 \(X_m\) 有界。两正热根 \(u,v\) 的重数为 \(a,b\) 时，三迹差仍有 \(abuv(u-v)^2\)。有界热秩与 DOB3 的长管正峰可以同时出现。没有从形式两圈零点推断伴随 Banks–Zaks 相存在，热边界超杨–米尔斯还需平坦方向及反周期换轴。本文没有把其行列式或超迹代入 DOB5。
* 固定三维 Ising 解禁闭临界宽 \(Z_c=1/T_c\) 时 \(Z_c/u_m\to0\)，若固定裸层数则宽度在原限内趋零。都没有 DOB1 的共同实布局。
* 紫外反查中，裸 \(O(1/\beta)\) 可以大于 \(4\sin^2(\pi_{\rm circ}/L_{\rm lat})\)，换成物理平方单位另有 \(a_{\rm lat}^{-2}\)。波数 \(\pi_{\rm circ}/2\) 的正余弦平方和为一，辅助根仍可为 \(8\sin^2(\pi_{\rm circ}/4)=4\)。[原 (29)、(54)–(60)](../physical-stride168/INPUT.md) 的同参双根、整色逐对保和、原号减交换号、共同 Gram、两片可见、正窗乘子及其导数、逐面有序色括号和混合项仍须一起保留。DOB60 的分支既没有做这个双根更新，也不替代带乘子导数的距离矩。

## 10　消去少数重热根后，门槛能从首根推进到热熵

DOB48 的门槛接近 \(L=-\log\max p_i\)。单看 \(A^2\) 的独立均值就可望把 \(L\) 换成 \(-\log\tau\)。下面再作一步，允许取**任意固定阶 \(1+\alpha>1\)** 的热 Rényi 熵。阶可任意靠近一。无需在单片上求删掉的本征函数。只用一组独立的静态片和同一个整圈开配分做正交投影。改进不仅适用于任意固定 \(c\) 的 DOB48，在够短且固定的时间上还适用于**一对**真片。

### 10.1　独立参考片的 Gram 表

记 \(p_i\) 按降序，\(C=\int F(x)\otimes F(x)d\pi(x)\)。这是迹一正算子，谱正好为 \(p_i\)。取 \(m_0\) 张独立 \(\pi\) 参考片 \({\cal D}\)，与所有原根独立。\(P_{\cal D}\) 为它们的 \(F\) 向量所张成空间上的正交投影，\(V_{\cal D}=I-P_{\cal D}\)。定义
\[
 s_j=\sum_{i\le j}p_i,\quad
 F_{\cal D}=V_{\cal D}F,\quad
 A_{\cal D}(x,v)=\langle F_{\cal D}(x),F_{\cal D}(v)\rangle,\quad
 a_{\cal D}(x)=\|F_{\cal D}(x)\| .
 \tag{DOB88}
\]
这些数由原 Gram 表的投影余量给出。若表奇异可依次保留使维数增加的行。\(A_{\cal D}\) 可为负。任意这样的表，不论它如何选取，
\[
 E_\pi(1-a_{\cal D}^2)=\operatorname{Tr}(P_{\cal D} C)\le s_{m_0},
 \qquad E|A-A_{\cal D}|^2\le s_{m_0}
 \tag{DOB89}
\]
第二个期望取任何两个边缘为 \(\pi\) 的片的耦合，固定表后仍要有这两个边缘。第一步将投影对角写在 \(C\) 的本征基下，权至多一且总和至多 \(m_0\)。第二步只需一侧投影的平方长度。

还有平均平方的改进，
\[
 \boxed{\quad
 E_{\cal D} E_{\pi^2} A_{\cal D}^2
       =E_{\cal D}\|V_{\cal D} C V_{\cal D}\|_{\rm HS}^2
       \le \frac{s_{m_0+1}}{m_0+1} .
 \quad}
 \tag{DOB90}
\]
确实按顺序增一张参考片 \(w\)，记当下的剩余投影为 \(V\)，\(f=VF(w)\)。捕获的迹增加量为
\[
  \frac{\langle f,C f\rangle}{\|f\|^2}
      \ge \langle f,Cf\rangle,\qquad
 E_w\langle f,C f\rangle=\|VCV\|_{\rm HS}^2 ,
 \tag{DOB91}
\]
在 \(f=0\) 处记左侧为零。随着参考表加长，右端 HS 平方逐根不增。把由零张到 \(m_0+1\) 张的期望增量相加，再用 DOB89 给 DOB90。这个估计没有付裸片维数，也没有用带噪估计的逆矩阵。

### 10.2　这一组公用随机数怎样产生一位

每次公用菜单取 \(\Xi_0=({\cal D},\xi_1,\xi_2)\)，两个独立高斯方向都在剩余向量上读符号。以
\[
 B^*_{\Xi_0}(x)=a_{\cal D}(x)^2
        \prod_{l=1}^2\operatorname{sgn}\langle\xi_l,F_{\cal D}(x)\rangle,
 \qquad
 H^*(x,v)=E_{\Xi_0}B^*_{\Xi_0}(x)B^*_{\Xi_0}(v)
 \tag{DOB92}
\]
作位的**条件均值**，其绝对值至多一。报位时另取私随机数。给表后，两个符号的核相乘给
\(a_{\cal D}(x)^2a_{\cal D}(v)^2
\Phi(A_{\cal D}(x,v)/(a_{\cal D}(x)a_{\cal D}(v)))^2\)，
零分母处取零，\(\Phi\) 作奇延拓。于是
\[
 \begin{aligned}
 \tfrac14 E_{\cal D}A_{\cal D}^2\le H^*(x,v)&\le E_{\cal D}A_{\cal D}^2,
 &E_{\pi^2}H^*&\le s_{m_0+1}/(m_0+1),\\
 H^*(x,v)&\ge A(x,v)^2/8-
                  \tfrac14 E_{\cal D}|A(x,v)-A_{\cal D}(x,v)|^2 .
 \end{aligned}
 \tag{DOB93}
\]
末行用 \(r^2\le2(r-t)^2+2t^2\)。不能直接把删列后变号的内积当作正的试验核。

将 DOB9–11、30、35 中的 \(B\) 全改成 \(B^*\)，公用菜单也相应改掉。每个新表的 \(d_z\) 和范数上端不变。DOB10 给四个条件均值的有符号组合，仍能报一位。独立的启动候选与真启动也各自只报以 \(B^*\) 为条件均值的一位。重作 DOB13 时，对 \(A^2\) 用负幂 \(1/(2n)\)，投影损失用 DOB89，得
\[
 \begin{aligned}
 h_*&=\left(p^{2n+1}r^{-2\sigma}-2s_{m_0}-16/[q(m_0+1)]\right)_+,\qquad
 \mu_*=(h_*^2/(256p))^\theta,\\
 \langle J H_z^{\rm new},P_a JB^*\rangle
 &\ge p^{2n+1}r^{-2\sigma}/16-s_{m_0}/8-1/[q(m_0+1)],\\
 Q_c^{\rm new}(z)&\ge p\mu_* .
 \end{aligned}
 \tag{DOB94}
\]
上标 \({\rm new}\) 只表示用 DOB92 替代符号后的 DOB9。末行在中行右端为正时作 Cauchy 和谱 Jensen，否则由非负性。DOB35–38、40–44 只用有界位、内积和二次型，所以仍成立，门槛改用 \(\mu_*\)。特别 DOB44 中计算独立候选的尾概率时，要连同候选自己的私随机数一起积掉。

### 10.3　任意固定阶，只接原热迹

先选正有理数 \(\alpha\)，取相容整数步。令
\[
 \ell_\alpha=-\frac1\alpha\log\sum_i p_i^{1+\alpha}
       =\frac{(1+\alpha)L-\log K_{(1+\alpha)N}}{\alpha},
 \quad d_\alpha=\frac{\alpha}{1+\alpha},\quad
 L\le\ell_\alpha\le L+2\log R,\quad
 s_j\le\exp\{d_\alpha(\log j-\ell_\alpha)\}.
 \tag{DOB95}
\]
上端由对数 Jensen 先取 Shannon 熵，再由
\(E_p e^{(-N\log z_i)/2}=R\)。
末式为 Hölder。热迹比的首根和共同减法都相消。以下阶固定，不需在裸格加细时将 \(\alpha\) 送零。若目标为任意实阶 \(1+\alpha>1\)，可先选稍小的正有理数 \(\alpha'\)。由 Hölder，\(t\mapsto\log\sum_i p_i^{1+t}\) 凸且在零为零，故 \(\ell_{\alpha'}\ge\ell_\alpha\)，按前者的相容整数步做试验即可。次数中的 \(1+\ell_{\alpha'}\) 在 DOB3 上也至多为 \(1+21\ell_\alpha\)。

在 DOB3 的列上取 \(0<\varepsilon<\gamma/6\)，记 \(u=d_\alpha\varepsilon\)，选
\[
 \begin{gathered}
 m_0=\max(T^2,\lfloor e^{\ell_\alpha-\varepsilon T}\rfloor),\quad
 q=\min(1,e^{2\varepsilon T-\ell_\alpha}),\quad
 p=e^{-uT/200},\\
 0<\nu\le1/4,\quad 50\nu C_R\le u/8,\qquad
 b=\lfloor\nu N\rfloor,\quad a=\nu^2/2048,\quad
 \theta=\max(1,c/(2a)),\quad \delta_* =e^{-2\theta uT}.
 \end{gathered}
 \tag{DOB96}
\]
在充分大的固定 \(T\) 上，
\[
 \begin{aligned}
 s_{m_0}&\le e^{-uT},&
 q(m_0+1)&\ge e^{\varepsilon T},&
 \sigma\log r&\le uT/8,\\
 p^{41}r^{-2\sigma}&\ge e^{-91uT/200},&
 h_*&\ge\tfrac12 e^{-uT/2},&
 \mu_*&\ge\delta_* .
 \end{aligned}
 \tag{DOB97}
\]
取
\[
 r_0=\left\lceil32\delta_*^{-2}(1+\ell_\alpha+T)\right\rceil,
 \qquad M_0=\lfloor e^{\ell_\alpha-3\varepsilon T}\rfloor .
 \tag{DOB98}
\]
在 DOB43 取 \(y=\varepsilon T\)，得到同一启动片、所有辅助时长恰为 \(cN^2\) 的加强版，
\[
 \boxed{\begin{aligned}
 \Pr\{{\cal I}<\ell_\alpha-4\varepsilon T\}&\le
                  e^{-uT/200}+3e^{-\varepsilon T},\\
 \Pr\{\text{真者未以 }\delta_*/2\text{ 的余量胜出}\}&\le
                  e^{-uT/200}+2e^{-\varepsilon T}.
 \end{aligned}}
 \tag{DOB99}
\]
信息密度可用 DOB42 中任一项。公用菜单中的全部参考表都已放在条件中。参考表按每个公用方向组各自独立取，代价可能很大，未把它们算作逐次报告位数。若直接有物理谱，可固定删掉热权最大的 \(m_0\) 个方向，代替随机参考表。此时 \(E_{\pi^2}A_{\cal D}^2\le p_{m_0+1}\le1/(m_0+1)\)，足够用于 DOB94。不过下文无峰端用的是原来的随机参考表。

### 10.4　短时只需一对真实片

仍用 DOB96，先固定任意 \(0<a'\le a\)。按 DOB5 有
\[
 \Pr_{a'}\{A< e^{-uT/4}\}\le e^{-uT/(8n)} .
 \tag{DOB100}
\]
用 DOB89、93 和 Markov，除去概率至多 \(4e^{-uT/2}\)，
\(E_{\cal D}|A-A_{\cal D}|^2\le e^{-uT/2}/4\)。
故以 \(t=e^{-uT/2}/32\)，
\[
 \Pr_{a'}\{H^*<2t\}\le e^{-uT/(8n)}+4e^{-uT/2},\qquad
 \Pr_{\pi^2}\{H^*\ge t/2\}\le64e^{-\ell_\alpha+(\varepsilon+u/2)T}.
 \tag{DOB101}
\]
这一节只读原圆上的 \(U,V\) 一次。对同两片独立重复 DOB92 的公用菜单，分别报条件均值 \(B^*\) 的符号位，给片和菜单后私随机数各自独立。令 \(d\) 为每侧位数，取通过事件为平均符号积至少 \(t\)。若
\[
              d=\left\lceil8t^{-2}(1+\ell_\alpha+T)\right\rceil ,
 \tag{DOB102}
\]
则真端和独立端在 DOB101 上各加至多 \(e^{-\ell_\alpha-T}\) 即得漏报和误报上端。故对一对真实片及这两串位给公用菜单后的实际信息密度，分别有
\[
 \boxed{\quad
 \Pr_{a'}\{{\cal I}<\ell_\alpha-3\varepsilon T\}
                      \le C e^{-\eta T}\qquad(\eta>0).
 \quad}
 \tag{DOB103}
\]
也可只验原始两片，直接以 \(H^*\) 及 DOB101 换底。这里 \(d\) 的指数可随 \(\varepsilon\) 选得任意小，保持的固定短时系数也随之选择。

无峰时由 DOB4、95，在各大固定 \(T\) 的尾部 \(m_0=T^2\)。又
\[
  E_{{\cal D},\pi}a_{\cal D}^2
      \le E(1-\max_{j\le m_0} A(x,w_j)^2)
        \longrightarrow(1-1/k_*)^{T^2}.
 \tag{DOB104}
\]
这里右端的箭头只用于中间上界。任一启动位在给片和菜单后的条件均值模为 \(a_{\cal D}^2\)，与公平币的 KL 至多 \(a_{\cal D}^4\)。给启动片和菜单后各次启动位条件独立且与终栏独立。用产品公平币作参考，启动位与任意终栏给菜单后的互信息至多为位数乘 \(E a_{\cal D}^2\)。DOB98、102 的位数在无峰端每个固定 \(T\) 的后段至多 \(e^{O(T)}\)，故按先后限序该信息趋零。没有将这种无峰上端推给未编码的两张真片。

### 10.5　在热秩有界的正峰列上，至少逼近两倍 \(L\)

另设 DOB3 的子列上，[FN1](../physical-front164/README.md) 的标准热秩 \(X_m\) 有界。这里不把空间长 \(T\) 的 \(K\) 当成 \(X_m\)。按 [M1–2](../physical-move119/README.md) 记
\(A_m(x)=q_m x+B_m(x)\)，其中 \(x B_m(x)\) 非增且 \(0\le B_m(T)\le C/T\)。对每个固定 \(x>0\)，[#107 (3)](../../2026-12-14/physical-mark107/README.md) 给 \(Z_m(1,x)=O_x(1)\)。在 \(T\ge1\) 上按首根与一时迹夹住 \(Z_m(T,x)\)，得到原限后的关系
\[
 \begin{aligned}
  0&\le\log Z_m(T,x)-T A_m(x)\le\log Z_m(1,x)-A_m(x)=O_x(1),\\
 L&=T B_m(4)+O(1),\\
 \log K_{(1+\alpha)N}
    &=T B_m(4(1+\alpha))+O_\alpha(1)
                  \le L/(1+\alpha)+O_\alpha(1).
 \end{aligned}
 \tag{DOB105}
\]
第二、三行在真实换轴后分别扣去 \(4A_m(T)\)、\(4(1+\alpha)A_m(T)\)。所以
\[
 \ell_\alpha\ge\frac{2+\alpha}{1+\alpha} L-O_\alpha(1) .
 \tag{DOB106}
\]
因 \(L=O(T)\)，任给 \(\varepsilon_0>0\)，可先取充分小的固定正有理 \(\alpha\)，再取充分小的固定 \(\varepsilon\)，在 DOB99、103 中用
\[
                     \boxed{{\cal I}\ \ge\ 2L-\varepsilon_0 T}
 \tag{DOB107}
\]
作门槛，失率仍为 \(C e^{-\eta T}\)。前者在预定的任意固定 \(c\) 上用同一启动片的条件副本。后者在相应短时内只用一对真片。这条加强来自同一长盒热表与短时亲和度的组合，没有叠加两只独立启动的费用。在热秩无界的平台上，DOB105 的 \(O_x(1)\) 未必成立，§16.1 在固定布局上另作估计。

## 11　只用静态片和给片后恰行 \(cN^2\) 的抽取器，去掉最小化训练

DOB53 的启动位和终位都能通过**有限、预定层数**的随机试验产生。这里去掉对最小者、辅助两片的密度和短辅助时长抽取器的依赖。代价是终片持有人还要自己多次按条件独立补圆，次数可能极大。给它的真实输入仍只有一张片。本节也适用于 DOB99–107 中任意固定长滞后的部分。

### 11.1　先写一条有限规则

取 \(0<p,q\le1\)，\(0<t<1/2\)。固定使用 DOB7 或 DOB92。以 \(Q_c,m_z,Y_z\) 统一记相应的 DOB9、35、10，\(m_z(x,w)\) 就是把 DOB35 中最小者换成任意表 \(z\)。允许表的总质量可变，行和至多一。设
\[
 M=\lceil 2/q\rceil,\quad q_\circ=1/M,\qquad
 R_0=\left\lceil8 t^{-2}\log(2M/t)\right\rceil,\qquad
 J_0=\lceil1/t\rceil,\qquad
 \inf_{z\in{\cal Z}_{p,q_\circ}}Q_c(z)>5t .
 \tag{DOB108}
\]
末项只用于证明。试验不询问是否成立，也不使用数值 \(p\)。

从零表 \(\bar z_0=0\) 开始。已有前 \(j-1\) 个规则时，其均匀混合记作 \(\bar z_{j-1}\)。第 \(j\) 个规则给 \(x\) 后按如下办法选比较片。

1. 独立抽 \(M\) 张静态片 \(w\)。对每个 \(w\)，用 \(R_0\) 次独立试验估 \(m_{\bar z_{j-1}}(x,w)\)。每次给 \(x\) 真实独立补一只圆并走到 \(cN^2\)，读终片 \(v\)。取全新公用菜单，在 \(x,w\) 各报一位 \(X_x,X_w\)，在 \(v\) 报 \(Y_{\bar z_{j-1}}\)。此处菜单只在该内部试验共用，与外部要报告的菜单无关。
2. 将 \((X_x-X_w)Y_{\bar z_{j-1}}\) 在为零时替作等概的 \(\pm2\)，否则不变。所得数在 \(\{-2,2\}\)，均值正是 \(m_{\bar z_{j-1}}(x,w)\)。若样本平均至多 \(2t\)，就接受该 \(w\)。取按原编号首个接受者，全不接受则退回 \(x\)。
3. 记选中而未退回的核为 \(z_j(x,w)d\pi(w)\)，更新 \(\bar z_j=j^{-1}\sum_{i=1}^j z_i\)。实施混合只需先均匀选一个旧编号。DOB10 内的两次选片各用独立的编号和私随机数。递归总是调用更小的编号，零表总是退回本片。

全部试验可先按完整的有限树生成，再读是否接受。每一格指定的内部演化都按给定启动片的真实整圆条件律起步，且**恰走 \(cN^2\)**。根输入若是静态片，则树中每个预先编号的插槽都有静态启动边缘。选择之后不对中选者宣称此边缘。各层的条件关联保留。未把嵌套下去的整条路解释成从同一整圆出发的一段连续演化。

### 11.2　平均表的二次型强迫大多数规则给出逐片余量

令 \(h(b)\) 为 \({\rm Binom}(R_0,(2+b)/4)\le R_0(1+t)/2\) 的概率，\(g(x)=\int h(m_{\bar z_{j-1}}(x,w))d\pi(w)\)。记 \(m=m_{\bar z_{j-1}}\)。由独立尝试，
\[
 z_j(x,w)=h(m(x,w))\sum_{\ell=0}^{M-1}(1-g(x))^\ell\le M,\quad
 d_{z_j}(x)=1-(1-g(x))^M .
 \tag{DOB109}
\]
两式不是实施规则时所需的输入。用宽度四的 Hoeffding，\(b<t\) 时 \(h(b)\ge1-t/(2M)\ge1/2\)，\(b>3t\) 时 \(h(b)\le t/(2M)\)。置
\[
 E_{j-1}=\{x:\pi\{w:m_{\bar z_{j-1}}(x,w)<t\}\ge q\},
 \qquad \lambda_j=\int z_jd\pi^2 .
 \tag{DOB110}
\]
在 \(E_{j-1}\) 上，\(g(x)\ge q/2\)，所以 \(d_{z_j}(x)\ge1-e^{-1}>1/2\)。另一方面，高于 \(3t\) 还接受的总概率至多 \(t/2\)，其分数至多二。于是
\[
 \tfrac12\pi(E_{j-1})\le\lambda_j,\qquad
 \langle P_{c/2}JH_{z_j},P_{c/2}JH_{\bar z_{j-1}}\rangle
       =\int z_j m_{\bar z_{j-1}}d\pi^2\le4t .
 \tag{DOB111}
\]
这里仍只用 DOB35 的线性恒等式。每个 \(Q_c(z_j)\le1\)。展开范数平方，
\[
 \begin{aligned}
 j^2 Q_c(\bar z_j)&\le(j-1)^2 Q_c(\bar z_{j-1})+8(j-1)t+1,\\
 Q_c(\bar z_{J_0})&\le4(1-1/J_0)t+1/J_0\le5t,\\
 \frac1{J_0}\sum_{j=1}^{J_0}\pi(E_{j-1})
       &\le\frac2{J_0}\sum_{j=1}^{J_0}\lambda_j<2p .
 \end{aligned}
 \tag{DOB112}
\]
末行因为若平均质量至少为 \(p\)，就能将平均表按同一系数缩到质量 \(p\)，其上端仍为 \(1/q_\circ\)，二次型只会缩小，与 DOB108 冲突。证明用的是二次型的平均表。报位时需抽下面的编号。

### 11.3　只在开头抽一次编号

在 \(0,\ldots,J_0-1\) 均匀抽一个公用编号 \(I\)，整列外部副本都用 \(Y_{\bar z_I}\)。外部每份菜单仍独立取。只有终片持有人运行上述递归，在给定自己这一张终片后各用新的私随机数。按 DOB112，联合看编号和真启动片，坏行概率小于 \(2p\)。因此 DOB41、43 中换成
\[
       p\ \mapsto\ 2p,\qquad \mu\ \mapsto\ t,\qquad
       e_0=\exp(-r_0t^2/32)
 \tag{DOB113}
\]
即成立。对位串的信息密度要再给公用编号。对于原始两栏的信息密度，终栏私用的整棵树是给终片后的条件核，换底后并不多出一项。无峰时 DOB50–51 和 DOB104 的上端全保留。只需某个固定编号的存在时，也能直接在 DOB112 中选一个好编号。

具体地，在 DOB45–49 或 DOB96–99 中仍取原先的 \(p,q\)，分别记下端为 \(\delta\) 或 \(\delta_*\)。由于 \(q_\circ\ge q/3\)，DOB46 或 DOB97 的误差项至多多付因子三，下端在充分大固定 \(T\) 上不改。分别取
\[
 t=p\delta/8\quad\hbox{或}\quad t=p\delta_*/8,\qquad
 r_0=\left\lceil 32t^{-2}(1+\log(1/q)+T)\right\rceil .
 \tag{DOB114}
\]
DOB108 成立。取原先的 \(M_0\) 仍能在上述信息门槛和指数小的失率下识别真者。外部报告数的阶未改。若求完全预定、不问物理常数的准则，在 DOB52 保留 \(r_0,q_T,p_T\)，只用 DOB7，取
\[
                        t=e^{-T^{4/3}} .
 \tag{DOB115}
\]
则正峰列上 DOB108 最后一项的左侧至少为 \(e^{-C(1+c)T}\)，且 \(e_0\le q_T\)，故 DOB53 逐字成立。此处对长滞后的使用只剩下抽取，连选终片读法的训练也不读长滞后概率表。

必须区分外部报告数和内部条件抽取次数。若 \(C_j\) 是实现一个 \(Y_{\bar z_j}\) 所需的最多内部整圆演化次数，则
\[
 C_0=0,\qquad C_j\le2MR_0(1+\max_{i<j}C_i),\qquad
          1+C_j\le(1+2MR_0)^j .
 \tag{DOB116}
\]
另付各个菜单的静态比较片、参考片和开配分。在 DOB114 中，仅上式给出的次数上端可达双指数。这条规则用于给出有限试验和独立的反向门槛，不声称实现这种读法是廉价的。

## 12　连条件补圆也删去，按同一启动字收集独立真滞后

现在只给出**独立平稳整圆与其各自一次真滞后**。不调用给定一片后的抽取器，不训练最小者，也不采任何别的辅助时长。先读每侧的有限个符号位。允许一个只看左栏的分选者，把启动字相同的试验收在一起。藏起中选编号，只交出相应的右栏字。以下在普通正峰列上给出原先的线性信息门槛。外部真滞后的总次数对完全预定的检验可取 \(\exp(o(T^2))\)。付出的代价有两项。各次共用的是**同一个启动字**，字内各自的真实启动片可不同。失率也改为趋零的幂次。

### 12.1　用一个有限的公用菜单压缩真实两片

任选 DOB7，或 DOB92 且取
\(m_0=\max(T^4,\lfloor e^{\ell_\alpha-\varepsilon T}\rfloor)\)。
记相应位核为 \(H=\Phi(A)\) 或 \(H^*\)，\(s=0\) 或 \(s_{m_0}\)。门槛 \(u>0\) 只需在 DOB3 原列后段满足一种指数余量，
\[
      E_{\pi^2} H\le e^{-u-\kappa T},\qquad
      s\le e^{-\kappa T}\qquad(\kappa>0).
 \tag{DOB117}
\]
例如 DOB7 取 \(u=L-\varepsilon T\)，或 \(u=\rho T\) 且 \(\rho<\gamma\)。DOB92 取 \(u=\ell_\alpha-2\varepsilon T\)，用 DOB95–97 即得。若只求未知峰高的识别，用 DOB7 和 \(u=\sqrt T\)。相应参数若在别的分支变负，定义时把 \(u\) 截至非负。

固定
\[
 q=e^{-u},\qquad p=T^{-1/1024},\qquad v=T^{-1/4},\qquad
       d=\left\lceil 8(T+u)\sqrt T\right\rceil .
 \tag{DOB118}
\]
一次性抽 \(d\) 份菜单 \(\Xi\)，以后全表共用。一张片报 \(d\) 位组成的字，DOB92 每边每次仍各用独立的私随机数。固定 \(\Xi\) 后记字的静态律为 \(\Pi\)，零质量字不用，\(G_x=x/\sqrt d\) 是字 \(x\in\{\pm1\}^d\) 对应的单位向量。给完整原场，先读片再对私随机数求期望，把字函数提为整圆函数，记该收缩为 \(J_\Xi\)。于是两字间的条件转移为
\[
        C_b=J_\Xi^*P_b J_\Xi,\quad
        A_z^{\Xi}(x)=\tfrac12\sum_w\Pi_w z(x,w)(G_x-G_w),
        \quad Q_b^\Xi(z)=\langle A_z^\Xi,C_b A_z^\Xi\rangle_\Pi .
 \tag{DOB119}
\]
仅在 DOB119 内，\(b\) 表示任意辅助时长系数。\(J_\Xi\) 未必等距。后文只需对称表，此时 \(A_z^\Xi\) 的均值精确为零。所有字上的内积均按字的真实概率计算。

为证明选一项抽样中**不用实现**的短时。取固定 \(0<b_0\le1/4\)，使 \(50 b_0 C_R\le1/32\)，令
\[
  \nu=b_0\log T/T,\qquad a=\nu^2/2048,\qquad
  b=\lfloor \nu N\rfloor,\qquad
  \sigma\log r\le(\log T)/32,\qquad p^{41} r^{-2\sigma}\ge T^{-1/8}.
 \tag{DOB120}
\]
这里 \(b\) 再指 DOB5 的格步数，末项用 \(41/1024+1/16<1/8\)。先固定 \(T\)，再取各自充分细的格。

给两张原片 \(U,V\)，记所报字 \(X,Y\)。在抽菜单前，逐位乘积在给片后独立，均值 \(H(U,V)\)。同时考虑短滞后 \(a\) 和独立片，分别用宽度二的 Hoeffding 再对菜单用 Markov。除去菜单概率 \(4e^{-2(T+u)}\)，固定同一菜单有
\[
 \max\big\{\Pr_a,\Pr_{\pi^2}\big\}
 \left\{|\langle G_X,G_Y\rangle-H(U,V)|>v\mid\Xi\right\}
                         \le e^{-2(T+u)} .
 \tag{DOB121}
\]
实指两种概率各有该上端。故以下结论同时对**全部**由此菜单确定的字表成立，不需枚举字表。

对任意 \(z\) 对称、\(0\le z\le1/q,\ d_z\le1,\ \sum\Pi_x\Pi_w z(x,w)\ge p\) 的字表，得
\[
 \begin{aligned}
 2\langle A_z^\Xi,C_a G\rangle_\Pi
 &\ge p^{41}r^{-2\sigma}/8-s/4-e^{-\kappa T}
           -2v-2(1+1/q)e^{-2(T+u)}
     \ge T^{-1/8}/16 ,\\
 Q_c^\Xi(z)&\ge (T^{-1/4}/1024)^{\max(1,c/(2a))}
           \ge\exp(-C T^2/\log T).
 \end{aligned}
 \tag{DOB122}
\]
首项按 DOB93、94 的负幂 Jensen，用 \(d_z(X)\) 重权，DOB7 时只需 \(\Phi(A)\ge A^2/8\)。对比较字 \(W\) 先独立抽片和报位，\(W,Y\) 在去掉 \(z\) 后独立，故用 DOB117 和 \(z\le1/q\)。DOB121 的好事件两处各花 \(v\)，坏处第一项有行和上端一，第二项有 \(1/q\) 上端。末行用 \(\|J_\Xi G\|_2\le1,\ \|J_\Xi A_z^\Xi\|_2\le1\) 和 DOB16 的谱论证。这个下端只在证明中对整圆算子取幂。

### 12.2　同字的多张终报告怎样给实际信息密度

先考察一个中间联合。抽 \(X\sim\Pi\)，给 \(X\) 后按 \(C_c(X,\cdot)\) 独立生成 \(r_1\) 张终字 \(\mathbf Y=(Y_i)\)，其中
\[
                 r_1=\left\lceil\exp(T^2/\sqrt{\log T})\right\rceil .
 \tag{DOB123}
\]
若已知足够大的常数，指数可换成 \(C_1 T^2/\log T\)。以下的所有概率都给定菜单。记
\[
  \Lambda_x(\mathbf y)=\frac{\Pr(X=x\mid\mathbf Y=\mathbf y)}{\Pi_x},
 \quad h_x(\mathbf y)=\Lambda_x(\mathbf y){\bf1}_{\{\Lambda_x(\mathbf y)<1/q\}},
 \qquad z(x,w)=E_{\mathbf Y} h_x(\mathbf Y)h_w(\mathbf Y).
 \tag{DOB124}
\]
这张表对称，\(z\le1/q\) 由 \(h_x\le1/q,\ E h_w\le1\)。又 \(\sum_w\Pi_w h_w\le1\)，所以行和至多一。其总质量满足
\[
       \sum_{x,w}\Pi_x\Pi_w z(x,w)
          = E_{\mathbf Y}\Big(\sum_x\Pi_x h_x(\mathbf Y)\Big)^2
          \ge\Pr\{\log\Lambda_X(\mathbf Y)<u\}^2 .
 \tag{DOB125}
\]
此表只用于证明，读法无须知道任何后验概率。

为给同一张表一个上端，给 \(\mathbf Y\) 后从后验独立抽两字 \(X,W\)。记 \(E\) 为两字的 \(\Lambda\) 都小于 \(1/q\)。写 \(B=A_z^\Xi,\ f=C_c B,\ \widehat B=r_1^{-1}\sum_i B(Y_i)\)。任取其中一个后验字连同 \(\mathbf Y\) 都恢复中间联合。因此
\[
 \begin{aligned}
 Q_c^\Xi(z)
 &=\tfrac14 E\big[{\bf1}_E
       \langle G_X-G_W,f(X)-f(W)\rangle\big]\le r_1^{-1/2},\\
 E\|f(X)-\widehat B\|^2&\le r_1^{-1},\qquad
 E\|f(W)-\widehat B\|^2\le r_1^{-1}.
 \end{aligned}
 \tag{DOB126}
\]
首行用对称性，再插入**同一个** \(\widehat B\)，用 \(\|G\|=1\) 和第二行。第二行给一个后验字后，用条件独立及 \(\|B\|\le1\)。即使 \(B\) 由整份联合选定，它在抽数据前已经固定。没有在给两个后验字后调用独立性。若 DOB125 的概率至少为 \(\sqrt p\)，DOB122 与 DOB126 冲突。于是
\[
                \Pr\{\log\Lambda_X(\mathbf Y)<u\}<\sqrt p .
 \tag{DOB127}
\]
这直接是实际条件信息密度下端，仅用终栏位串。它还给出 DOB124 后验表的二次型上端。

### 12.3　完全预定数目的独立真滞后

抽一张静态目标片，报 \(X\)。再独立抽
\[
                  B_0=\left\lceil 2^{d+1} r_1/p\right\rceil
 \tag{DOB128}
\]
对真滞后，各走一次 \(cN^2\)，按**同一个** \(\Xi\) 报左、右字。分选者只看目标与左栏，依原顺序留下左字为 \(X\) 的前 \(r_1\) 项。把这些项的右字串原样交出。若不足，改发由 \(r_1\) 张独立静态片所生的右字串。不公布编号、匹配总数、失败位或其他信息。若原左右片相互独立，则发出的右字串严格服从 \(\Pi^{r_1}\) 且与 \(X\) 独立，即使各个字的静态概率很不均匀也成立。

给 \(X=x\)，选满的概率为 \(\beta_x=\Pr\{{\rm Binom}(B_0,\Pi_x)\ge r_1\}\)。给定选满时，留下的右栏联合正是 §12.2 的条件积。又
\[
 \Pr\{\Pi_X<p\,2^{-d}\}\le p,\qquad
 \Pi_x\ge p\,2^{-d}\ \Longrightarrow
      1-\beta_x\le 2^{r_1}(1-\Pi_x/2)^{B_0}\le e^{-r_1/4}.
 \tag{DOB129}
\]
记中间联合的右栏边缘为 \(P\)，实际发出的边缘为 \(P'\)。在中间联合下 \(P'/P>T\) 的概率至多 \(1/T\)。在选满且 \(\beta_X\ge1/2\) 的部分，实际联合的概率质量至少为中间联合质量的一半。因此对于目标字与实际发出字串给菜单后的信息密度 \({\cal I}_{\rm sort}\)，
\[
 \boxed{\quad
 \Pr\{{\cal I}_{\rm sort}<u-\log(2T)\}
   \le \sqrt p+p+e^{-r_1/4}+1/T+4e^{-2(T+u)} .
 \quad}
 \tag{DOB130}
\]
严格说可先抽中间联合，再以 \(\beta_X\) 的概率保留，否则用独立串。保留时密度比至少为 \(\Lambda_X\beta_X P/P'\)。所以即使没有公布是否选满，换底仍成立。本节是由独立真对作分选的联合读数。没有由此推出目标片与未经分选的整批右栏本身相关。

### 12.4　无峰上端和规模

用 DOB7 时，目标字给 \(\Xi\) 的最大自信息上端依然是 DOB50–51 的 \(\log k_*+o_P(1)\)，不论终栏怎样选取。用 DOB92 和 \(u=(\ell_\alpha-2\varepsilon T)_+\) 时，无峰端在每个充分大固定 \(T\) 上的后段有 \(m_0=T^4,\ u=0\)。按 DOB104，单个符号可与独立公平币耦合，失率的上极限至多 \((1-1/k_*)^{T^4}/2\)。先给全部片和菜单再独立使用私随机数，整表包括备用字串的耦合失率至多
\((1+2B_0+r_1)d(1-1/k_*)^{T^4}/2\)，仍趋零。全用公平币时两个报告独立。故实际联合与给菜单后的独立底之间的 TV 也趋零，信息密度的任意固定正门槛被超过的机会趋零。这里比较的是联合与带相同菜单的条件积，边缘替换再付两次耦合误差即可。

取 DOB7 和 \(u=\sqrt T\)。分选与报位不读 \(K,R\) 或峰高。对每个预定 \(c>0\)，
\[
  \boxed{\quad
  \liminf_T\limsup_m\liminf_{\rm orig}
       \Pr\{{\cal I}_{\rm sort}\ge\tfrac12\sqrt T\}
        ={\bf1}_{\{\limsup_m b_m>0\}},\qquad
        \log B_0=O(T^2/\sqrt{\log T}) .
  \quad}
 \tag{DOB131}
\]
若要正线性门槛，任选固定 \(0<\rho<\gamma\) 再取 \(u=\rho T\)，次数同阶。若要整个热熵减 \(\varepsilon_0 T\)，可改用 DOB117 的热熵门槛，\(\log B_0=O(T^2/\sqrt{\log T}+\sqrt T\,\ell_\alpha)\)，另付静态参考表。DOB107 的两倍 \(L\) 门槛也保留，失率用 DOB130。以上各次都走原辅助时长，证明中 \(a\) 依赖 \(T\) 且只在固定 \(T\) 的原限之前选择。

## 13　全部终片共用一只完整原根，所有分支都恰走 \(cN^2\)

这里给同一张启动片和一列终片。比较两种联合。第一种每次给片独立补圆，第二种只补一次，所有分支从**同一完整启动值**出发。两者的每一对启动与终片完全同律。对第二种，在全部时长都固定为 \(cN^2\) 时得到一个二择下端。任意固定 \(c>0\)，或者终栏能高概率辨认启动片，或者只用两张终片各报一位就能分辨这两种分支规律，优势至少指数小。后一项衡量给片后尚存的整圆涨落。

### 13.1　后验表同时检验两种条件律

令 \(r_2\) 为分支数，两种启动按上文定义。终栏报告 \(Y\) 可暂取所有终片 \(V_1,\ldots,V_{r_2}\)。设 \(U\sim\pi\) 是真实启动片，记
\[
 \imath(U,Y)=\log\frac{d{\cal L}(U,Y)}{d\pi\,d{\cal L}(Y)},\quad
 \lambda_x(Y)=e^{\imath(x,Y)},\quad
 h_x(Y)=\lambda_x(Y){\bf1}_{\{\lambda_x(Y)<1/q\}},\quad
 z(x,w)=E_Y h_x(Y)h_w(Y).
 \tag{DOB132}
\]
有限格上 \(c>0\) 的条件行有光滑密度。下文加独立的删片核时，两律仍可按共同的片加空字底求密度。DOB124–125 在此用积分逐字成立。特别 \(z\) 对称，行和至多一，\(z\le1/q\)，质量至少为 \(\Pr\{\imath<\log(1/q)\}^2\)。对这样的表，取 DOB7 或 DOB92 的 \(B\)，有 \(\bar A_z=0,\ H_z=A_z,\ \|H_z(x)\|\le1\)。记
\[
 f_z=D_c H_z,\qquad
 {\mathfrak d}_c(z)=Q_{2c}(z)-\|D_c H_z\|_2^2
   =\|(I-JJ^*)P_c JH_z\|_2^2\ge0.
 \tag{DOB133}
\]
其中 \(JJ^*\) 为整圆上关于一张启动片的条件期望。给 \(Y\) 抽两份独立后验片，如 DOB126，任意同一个仅用 \(Y\) 的估计量 \(\widehat H_z\) 都给
\[
           Q_c(z)^2\le E\|\widehat H_z-f_z(U)\|^2 .
 \tag{DOB134}
\]
这条上端对**由 DOB132 构成的表**成立。不能在任意预选表上套用。

给片独立补圆时，用 \(\widehat H_z=r_2^{-1}\sum_i H_z(V_i)\)，右端至多 \(1/r_2\)。若共用一份完整原根 \(\omega\)，同一估计量在给 \(\omega\) 后的均值为 \(P_c J H_z(\omega)\)，所以右端至多 \({\mathfrak d}_c(z)+1/r_2\)。给 \(U\) 再平均时，终片的相关性恰由 DOB133 支付。全程没有把给 \(\omega\) 的独立误作给 \(U\) 的独立。

特别地，用 DOB96–97 的 \(p,q,\delta_*\)，若质量至少 \(p\)，将表按比例缩到 \(p\)，得 \(Q_c(z)\ge p\delta_*\)。因此取 \(r_2> (p\delta_*)^{-2}\) 时，**给片独立补圆**的原始终片列满足
\[
       \Pr\{\imath<\ell_\alpha-2\varepsilon T\}<\sqrt p.
 \tag{DOB135}
\]
次数只需 \(e^{C(1+c)T}\)，即使 \(\ell_\alpha/T\) 无上端，也无须另乘 \(\ell_\alpha\)。这里终栏报完整单片，故不违反 DOB49 之后的位数计数。相同论证适用于 DOB45 的 \(L-\zeta T\)。

### 13.2　删片读法使无峰端只留下一个空字

为取得双向判据，需要控制终栏在无峰时还携带的其他信息。采用 DOB92，先给一般 \(m_0\)。记
\[
 \varphi(x)=E_{\cal D}a_{\cal D}(x)^2,\quad
 \bar\varphi=E_\pi\varphi,\quad M=\lceil1/q\rceil,\qquad
 g(x)=\tfrac12\big(\varphi(x)+1-(1-\bar\varphi)^M\big).
 \tag{DOB136}
\]
各终片 \(V_i\) 以 \(g(V_i)\) 的概率原样报出，否则报同一个空字，私随机数独立。此处只改报告。实际抽取无需知道 \(g\)。掷公平币，一面抽静态参考表后用 \(a_{\cal D}(V_i)^2\) 作通过概率，另一面把 \(V_i\) 改成独立静态片，连同独立参考表试 \(M\) 次，至少一次通过即报出原终片。不传递任何其他资料。

所有许可对称表都满足
\[
 \|H_z(x)\|^2\le\tfrac12(\varphi(x)+\min(1,\bar\varphi/q))
             \le 2g(x),\qquad
 E_\pi g\le(1+M)\bar\varphi/2,\qquad
 Q_0(z)\le\bar\varphi .
 \tag{DOB137}
\]
第一式对 DOB9 积分用平方 Jensen 和
\(\|B^*(x)\|^2=E_{\cal D}a_{\cal D}(x)^4\le\varphi(x)\)，再用 \(1-(1-h)^M\ge(1-e^{-1})\min(1,Mh)\)。末项先积分再用对称行和。估计 \(H_z(V_i)\) 时，报片就用 \(H_z(V_i)/g(V_i)\)，报空就用零，\(g=0\) 处 \(H_z=0\)。这只是给定报告后的理论估计量，无需在发报时知道后验表。条件均值不变，二阶矩至多二。DOB134 现在给
\[
 Q_c(z)^2\le
 \begin{cases}
  2/r_2, &\text{给片独立补圆},\\
  {\mathfrak d}_c(z)+2/r_2, &\text{共用一份完整原根}.
 \end{cases}
 \tag{DOB138}
\]
两行各用各自报告构成 DOB132，未共用后验律。

### 13.3　两张终片各报一位就能读出的第二项

DOB133 对任一对称表有一个两分支读法。共用菜单，各终片分开按 DOB10 和 DOB92 报一位。记这次的同号率为 \(P_{\rm full}\) 或 \(P_{\rm slice}\)，没有使用 DOB136 的删片。则
\[
        P_{\rm full}-P_{\rm slice}={\mathfrak d}_c(z)/8 .
 \tag{DOB139}
\]
给完整启动值或只给启动片分别平方条件均值即可。各分支行走时长都是 \(cN^2\)。共用完整原根时两终片的边缘对等于真滞后 \(2cN^2\) 的对，给片独立补圆时对应 \(D_c^2\)。此处没有声明两终片之间也是滞后 \(cN^2\)。

令 \({\mathfrak D}_c(q)\) 为 DOB133 在**所有质量**、行和至多一、上端 \(1/q\) 的非负对称表上的上确界。用 DOB96–97 的参数、\(r_2\ge4(p\delta_*)^{-2}\)，则共用一份完整原根且按 DOB136 报告时，
\[
 \boxed{\quad
   \Pr\{\imath<\ell_\alpha-2\varepsilon T\}<\sqrt p
         \quad\text{或}\quad
   {\mathfrak D}_c(q)\ge(p\delta_*)^2/2 .
 \quad}
 \tag{DOB140}
\]
若第一项失败，第二项已由该联合自己的后验表实现。两端都有原始概率解释。这个结论没有把第二项自动并入第一项。也没有在不知道哪一项成立时交付一个总能成功的同原根译码器。

### 13.4　预定参数上的反向

取
\[
 m_0=T^4,\qquad q=p=e^{-\sqrt T},\qquad r_2=\lceil e^{T^{3/2}}\rceil .
 \tag{DOB141}
\]
正峰列上 \(s_{m_0}\le T^4/K\)。在 DOB90 还可直接用
\(\|V C V\|_{\rm HS}^2\le\|C\|_{\rm HS}^2=\tau\le1/K\)。
因此 DOB94 中的 \(1/(m_0+1)\) 各可换成 \(1/K\)。取充分小的固定 \(\nu\) 和 \(a=\nu^2/2048\) 后，\(p^{41}r^{-2\sigma}\ge e^{-\gamma T/2}\)，其余两项至多 \(e^{-\gamma T+o(T)}\)。于是所有许可表质量至少 \(p\) 时 \(Q_c(z)\ge e^{-C(1+c)T}\)。不需知道 \(\gamma\) 选择报告。无峰端 DOB104 给出先后极限中 \(\bar\varphi\) 的上端 \((1-1/k_*)^{T^4}\)。故 \({\mathfrak D}_c(q)\le\bar\varphi\)，且见到任一非空报告的机会至多 \(r_2(1+M)\bar\varphi/2\)，都足够小。在全空事件上 \(\imath\le-\log\Pr\{Y\text{ 全空}\}\)。

记在共用完整原根的试验中
\[
 W_T=\max\!\left(\Pr\{\imath\ge\sqrt T\},
               {\bf1}_{\{{\mathfrak D}_c(q)\ge e^{-T^{3/2}}\}}\right).
 \quad
 \boxed{\liminf_T\limsup_m\liminf_{\rm orig} W_T
        ={\bf1}_{\{\limsup_m b_m>0\}}.}
 \tag{DOB142}
\]
若给片独立补圆，只需第一项。与 §7 不同，本节给启动片，所有内部和外部的真实演化都用同一个时长。DOB139 是两种分支律之差，能否在四维 Wilson 真律上压低它与第一项，本文仍未解决。

## 14　不给完整原根的任何坐标，两栏信息也可推至热熵

把 §§7、10 合并时有一个损失要避免。若把 DOB61 的谱逼近误差直接与 \(e^{-\ell_\alpha}\) 比较，在热秩很高的列上会把时长种类也提高到 \(\ell_\alpha\) 阶。下述二阶矩界只在同根一侧需要逼近误差，所需的时长种类对固定窗口仍为 \(O(T)\)。这一节恢复 DOB58 的窄时窗，仍明确使用跨编号的不同滞后。

### 14.1　独立两栏的平方，不付外推系数的全部代价

令 \(B^*_{\cal D}\) 为固定一份参考表后 DOB92 的位均值向量，内积核记为 \(H_{\cal D}\)。可按 DOB92 后的两个反正弦乘积求它。给定参考表，仍有 \(0\le H_{\cal D}\le A_{\cal D}^2,\ \|B^*_{\cal D}\|\le1\)。在 DOB61 的 \(M_R,M_a\) 中把 \(B\) 换成 \(B^*_{\cal D}\)。定义
\[
 C_0=\int B^*_{\cal D}(x)\otimes B^*_{\cal D}(x)d\pi(x),\qquad
 C_\pm=E_\omega[(R_\pm J B^*_{\cal D})\otimes(R_\pm J B^*_{\cal D})].
 \tag{DOB143}
\]
这些都是未减均值的二阶矩。给定向量与两侧作二次型，DOB59 给 \(0\preceq C_\pm\preceq C_0\)。所以在独立两栏，
\[
 \begin{aligned}
 E_{\rm ind}[M_R^2\mid{\cal D}]
   &=\operatorname{Tr}(C_+ C_-)\le\operatorname{Tr}(C_0^2)
      =E_{\pi^2}H_{\cal D}^2,\\
 E_{\cal D} E_{\pi^2}H_{\cal D}^2
   &\le E_{\cal D}E_{\pi^2} A_{\cal D}^2
      \le\min((m_0+1)^{-1},K^{-1})=:D_0 .
 \end{aligned}
 \tag{DOB144}
\]
首行比较迹时逐因子与正算子配对，无需二阶矩彼此交换。末行用 DOB90 和 DOB141 后的压缩上端。

一份参考表给两栏全程共用。第一种读法按 DOB60，把符号换成 DOB92 的私随机位，每个 \(i\) 另用两份独立公用方向。分数记为 \(S_{\rm bit}\)。第二种直接读终片，积分掉方向和私随机数，只留一份静态参考表，分数记为
\[
 S_{\rm gram}=\frac1{r_1}\sum_{i=1}^{r_1}\sum_{j,k}
      u_j^+ u_k^- H_{\cal D}(U_{ij}^+,U_{ik}^-),\qquad W=W_+W_- .
 \tag{DOB145}
\]
给参考表和两份启动值后，两种分数均值都是 \(M_R\)，单次绝对值都至多 \(W\)，故 DOB61 最后一行仍成立。在独立两栏，给 \({\cal D}\) 后跨栏的任何两张片都相互独立，单次 DOB145 平方的期望至多 \(W^2 E_{\pi^2}H_{\cal D}^2\)。按两份原根作条件方差分解并用 DOB144，得到
\[
 \begin{aligned}
 E_{\rm ind} S_{\rm gram}^2&\le(1+W^2/r_1)D_0,\\
 \Pr_{\rm ind}\{S_{\rm bit}\ge t\}
       &\le 4D_0/t^2 + 2\exp(-r_1 t^2/(8W^2)).
 \end{aligned}
 \tag{DOB146}
\]
对位串不能直接使用第一行，私随机位在低均值时仍有接近一的方差。

### 14.2　同根一侧的门槛

给 \(\omega,{\cal D}\) 后，\(M_a(\omega,\omega)\) 是两支各走短时 \(aN^2\) 后的 \(H_{\cal D}\) 条件均值。由非负性，
\(\Pr_{\rm true}\{M_a<2t\}\le 2\Pr_{2a,{\cal D}}\{H_{\cal D}<4t\}\)。
DOB93 末行在固定参考表上去掉期望后仍成立。故对两种分数都有
\[
 \Pr_{\rm true}\{S<t\}
 \le 2( \sqrt{64t}\,r^\sigma)^{1/n}
        + s_{m_0}/(8t)
        + 8e^{-\lambda_*J_0}/t
        + 2\exp(-r_1t^2/(32W^2)) .
 \tag{DOB147}
\]
这里 \(2aN^2\le b^2/512\)。若 \(A^2\ge64t\) 且 \(|A-A_{\cal D}|^2\le16t\)，则 \(H_{\cal D}\ge4t\)。用 DOB5、89 付两项，另两项按 DOB61。

按 DOB96 选 \(m_0,\nu,u\)，取 \(a=\min(c/8,\nu^2/4096)\)，并令
\[
 \begin{gathered}
 t=e^{-uT/2}/64,\quad
 J_0=\lceil(1+u)T/\lambda_*\rceil,\quad
 r_{1,\rm gram}=\lceil32 W^2 t^{-2}(1+T)\rceil,\quad
 r_{1,\rm bit}=\lceil32 W^2 t^{-2}(1+\ell_\alpha+T)\rceil .
 \end{gathered}
 \tag{DOB148}
\]
同根失率指数小，独立误报至多 \(C e^{-\ell_\alpha+(\varepsilon+u)T}\)。给公用菜单后的两栏位串信息密度，以及两栏完整终片阵列的实际信息密度，各自按上式的次数，满足
\[
         \boxed{\quad
          \Pr_{\rm true}\{{\cal I}_*<\ell_\alpha-3\varepsilon T\}
                   \le C e^{-\eta T}\quad (\eta>0).
         \quad}
 \tag{DOB149}
\]
对完整片阵列，附同一份独立参考表后换底，原始密度比不变。完整片阵列达到该门槛的次数中不含 \(\ell_\alpha\)，但求分数要付静态参考表，未把这张表计入分支数。标准热秩有界时仍可用 DOB107。

### 14.3　连峰高和热迹都不用的同根错配

使用 DOB145 前的**一位读法**。给前栏一份完整原根，另有 \(M=\lfloor e^{\sqrt T}\rfloor\) 栏候选，各自按后栏的规则走，其中均匀一个与前栏共用原根，其余各有独立的完整原根。所有候选与前栏共用同一份静态参考表和各个 \(i\) 的公用方向，驱动与私随机数逐分支独立。取
\[
 m_0=T^4,\qquad
 a=\min(c/8,2^{-36}),\quad b=\lfloor N/4096\rfloor,\quad
 J_0=\lceil T^{3/2}\rceil,\quad r_1=\lceil e^{T^{7/4}}\rceil .
 \tag{DOB150}
\]
选择分数最大的候选，平手等概。固定任意 \(0<w\le c/4\)。只为证明考虑
\(t=\max(K^{-1/3},e^{-T^{4/3}})/64\)。
在 DOB3 有
\[
 r^\sigma\le K^{125/1024},\qquad
 \log r^\sigma=O(T),\qquad s_{m_0}\le T^4/K,\qquad
     W\le e^{O(T^{3/2})}.
 \tag{DOB151}
\]
充分细格上 \(2aN^2\le b^2/512\)。DOB147 第一项指数小，由 \(125/1024<1/6\) 和两个 \(t\) 分量分别估计。其余三项趋零。DOB146 的独立误报乘 \(M\) 仍趋零，因 \(D_0/t^2\le4096 K^{-1/3}\)。在无峰端，全部位串与同样长的独立公平币可按 DOB104、§12.4 耦合，失率趋零。只是所有位用同一参考表，给定片和公用菜单后逐位耦合仍可用并集界。因此
\[
 \boxed{\quad
 \liminf_T\limsup_m\liminf_{\rm orig}
        \Pr\{\text{前栏在 }M\text{ 栏中选对同根者}\}
        ={\bf1}_{\{\limsup_m b_m>0\}} .
 \quad}
 \tag{DOB152}
\]
本试验的分数计算不使用 \(t,b,K,R\)，也不读隐藏的完整启动值。每个匹配编号的时长和恰为 \(c\)。纵然将窗口缩成 \(w=c/(4T)\)，只多付 \(\log W=O(T^{3/2}\log T)\)，上述次数仍够。它没有去掉同根读法里的跨编号滞后。

## 15　两侧不能会合计算 Gram 表时的有限读法

DOB12 可以在资料收齐后积分公用方向。若要求两侧分开，各自只拿到本侧片、预发的有限公用表和私随机数，则直接按两侧合在一起的 Gram 表采高斯还不够。这里给出原格上任意指定 TV 精度的分开发报。精度可先按固定前缀选定，整个过程不需要物理本征函数。无穷方向表上的等式保留原义。

### 15.1　平均剩余长度

另取 \(m\) 张独立静态片作公用参考表 \(\mathcal B\)，与前文所有数据独立。令 \(V=I-P_{\mathcal B}\)，\(v_i=\langle e_i,V e_i\rangle\)，基取 DOB6 的热基。利用
\(\sum_i\sqrt{p_i}=\sqrt K R\) 和 DOB90，有
\[
 \begin{aligned}
 E_\pi\|VF\|^2
   &=\sum_i p_i v_i
     \le\left(\sum_i p_i^2 v_i^2\right)^{1/3}
          \left(\sum_i\sqrt{p_i v_i}\right)^{2/3},\\
 \sum_i p_i^2 v_i^2
   &\le\|C^{1/2}V C^{1/2}\|_{\rm HS}^2
      =\|V C V\|_{\rm HS}^2,\\
 E_{\mathcal B,\pi}\|VF\|
   &\le \left(KR^2/(m+1)\right)^{1/6}.
 \end{aligned}
 \tag{DOB153}
\]
第一行是两因子的 Hölder。第二行先只取对角，再在迹中轮换。末行先用 DOB90、\(s_{m+1}\le1\) 和凹性，再开方。这里的辅助参考表可以很大，不能因每侧只报一位就将其略去。

### 15.2　在公用有限子空间上读符号

对 DOB7，将 \(F(x)\) 投到 \(\mathcal B\) 所张成的空间。对 DOB92，将 \(F_{\mathcal D}(x)\) 投到**合并** \(\mathcal B,\mathcal D\) 的空间，位均值的振幅仍用原 \(a_{\mathcal D}^2\)。两侧事先按相同次序对公用 Gram 表正交化，跳过零余量。每个方向在该有限空间上只需一份标准实高斯坐标表。各侧再用本片对公用表的开配分求投影坐标。另一侧不需要收到本片的值、它与公用表的内积或其投影坐标。

在同一完整方向上耦合，给向量 \(f\ne0\) 和投影 \(\widehat f\) 后，两符号不一致的概率为
\[
 \frac1{\pi_{\rm circ}}\arccos\frac{\|\widehat f\|}{\|f\|}
   =\frac1{\pi_{\rm circ}}\arcsin\frac{\|f-\widehat f\|}{\|f\|}
   \le\frac{\|f-\widehat f\|}{2\|f\|} .
 \tag{DOB154}
\]
零投影可约定报正。DOB92 的两个方向用并集界，再按相同私均匀数发位，位均值的振幅为 \(\|f\|^2\)，故单个位失配率至多 \(\|f-\widehat f\|\)。\(f=0\) 时同用公平币。合并表使
\(\|F_{\mathcal D}(x)-\widehat F_{\mathcal D}(x)\|\le\|VF(x)\|\)。
对 DOB10，四项均值差按原系数用三角不等式即可。

若把所有待尝试的发位位置预先列出，片边缘相对 \(\pi\) 的密度上端之和为 \(A_0\)，且各位置所用方向在读片后仍为独立于该输入的新方向，则全部位表的 TV 误差至多
\[
       A_0\left(KR^2/(m+1)\right)^{1/6}.
 \tag{DOB155}
\]
同一方向可供多张片共用，只需各张输入片不依赖该方向。按首次出错耦合自适应步骤。DOB109 的整棵树、DOB128 的全部未分选字和备用字均可先列出。DOB8 中已选比较片的边缘上端可用 \(1+1/q\)，最近片读法也可先把全部候选列出。公用参考表与目标片之间必须独立，不能拿本次要分辨的片当作公用表外发。

本格即使不知道热迹，也有显式额度。令 \(n_\square\) 为整圆正基本面数，原 Wilson 权先写成 \(\exp[-\beta\sum(1-\tfrac12{\rm Tr}\,U_\square)]\)，每面权在 \([e^{-2\beta},1]\)。概率 Haar 下，半圈原配分 \(Z_{N/2}\le1\)，整圈原配分 \(Z_N\ge e^{-2\beta n_\square}\)。首根和四体积项约掉后
\[
 KR^2=\frac{Z_{N/2}^2}{Z_N}\le e^{2\beta n_\square},\qquad
 m\ge e^{2\beta n_\square}(A_0/\delta)^6
 \quad\Longrightarrow\quad \text{位表 TV 误差}\le\delta .
 \tag{DOB156}
\]
这是允许随裸格增长的公用计算量上端，绝非有界物理开销。所有实数读法仍按可求给定精度的原开配分解释。若需有限小数，在固定有限格、固定有限表上再提高精度即可。正交化可按允许的误差把近零谱投影舍掉，正交投影失配由 DOB154 控制。

最后说明信息密度。可在完整公用方向中附上独立的 \(\mathcal B\)，再把有限读法用到的坐标取作该方向在有限空间的坐标。新读法其余公用坐标全不使用，故给全部坐标与只给需要的那部分具有同一密度比。若联合 \(P\) 与条件独立底 \(Q\) 的 TV 改动分别至多 \(\delta,2\delta\)，则任一事件 \(E\) 满足
\[
 \widehat P\{\log(d\widehat P/d\widehat Q)<h\}
       \le P(E^c)+\delta+ e^h\big(Q(E)+2\delta\big).
 \tag{DOB157}
\]
只在 \(E\) 上换底即得。反向若 \(P\{\log(dP/dQ)>h\}\le b\)，则
\[
 (1-e^{-y})\,\widehat P\{\log(d\widehat P/d\widehat Q)>h+y\}
         \le b+\delta+2e^h\delta\qquad(y>0).
 \tag{DOB158}
\]
可在联合和两侧各自的边缘上分别使用 DOB155。故按试验长度与信息门槛先选足够小的 \(\delta\)，例如使 \(e^{|h|}\delta\) 小于本次许可失率，便可把相应概率检验搬到有限分开发报。DOB23、53、131、152 也可事先令 \(\delta\le e^{-T^3}\)。DOB25 的精确零判据需要在每个固定 \(T\) 再令逼近误差趋零。

## 16　把门槛同实际热 Shannon 熵对齐

以下量都在 DOB1 的**本盒**算，\(Y_i=-\log p_i\)，\(H_{\rm th}=E_pY\)。它们不是裸片相对 Haar 的微分熵。对固定有理 \(s<1\) 取相容步，有
\[
 \begin{aligned}
 \Psi_T(s)&=T^{-1}\log E_p e^{sY}
         =T^{-1}\left[\log K_{(1-s)N}-(1-s)L\right],\\
 -\Psi_T(-\alpha)/\alpha
     &=\ell_\alpha/T\le H_{\rm th}/T\le\Psi_T(\eta)/\eta,
                     \qquad \alpha>0,\quad 0<\eta<1 .
 \end{aligned}
 \tag{DOB159}
\]
只用相容整数热迹和 Jensen，不交换原限与求导。真实换轴后，第一行中方括号等于
\(\log Z_m(T,4(1-s))-(1-s)\log Z_m(T,4)\)。
首根及共同四体积减法都消失。

### 16.1　发散标准热秩，任意固定时长上只读一对真片

沿标准 \(X_m\to\infty\) 的列。取 [#107 (3)](../../2026-12-14/physical-mark107/README.md) 的 \(h_m\asymp X_m\)，它与长盒 \(K\) 不同。每个固定 \(T\) 和每个固定 \(s<1\) 在原限后有
\[
 \begin{gathered}
 T\Psi_T(s)=s\log h_m+O_{s,T}(1/h_m),\qquad
 H_{\rm th}=\log h_m+O_T(1/h_m),\qquad
 \ell_\alpha=\log h_m+O_{\alpha,T}(1/h_m),\\
 \Pr_p\{|Y-\log h_m|\ge v\}\le
     \frac{C_{s,T}}{h_m(\cosh(sv)-1)}
                       \qquad(0<s<1,\ v>0).
 \end{gathered}
 \tag{DOB160}
\]
各项热量均按原限上、下端读。因为所有固定布局都用同一份 \(Z=h_m+O(1)\)。最后一式将 \(s,-s\) 合成 \(\cosh-1\)。因此 DOB99、103、135、149 的相应门槛在该支都可取 \(H_{\rm th}-\varepsilon_0 T\)，沿 DOB3 时仍为指数小的失率。没有对 \(T\) 与 \(h_m\) 同增时的 \(O_T\) 作一致性假设。

在任一固定盒，以下另给**一次任意固定时长**的精度。照 [DPE27、29、31、43](../physical-persistence200/README.md)，取 \(b=N/8\) 及一个足够大的固定 \(D_*=D_*(c)\)，使
\[
       E_c A^{-1/n_c}\le r^{\sigma_c/n_c},\quad
       n_c=9D_*+11,\quad \sigma_c=(9D_*+16)/2,\quad r\le R^{1/2}.
 \tag{DOB161}
\]
固定 \(T\) 时 \(\log R=O_T(1)\)，由 #107 (3) 及归零因子有界。给 \(y\ge1\)，置 \(t=e^{-y} r^{-\sigma_c}/4\)。只读同一对片，独立抽
\(d=\lceil8t^{-2}(1+L+y)\rceil\) 个公用方向，每侧按 DOB7 报 \(d\) 位。用符号积平均至少 \(t\) 为事件。真端在 \(A\ge4t\) 时条件均值至少 \(2t\)，独立端在 \(\Phi(A)\le t/2\) 时条件均值至多 \(t/2\)。在事件上换底得
\[
 \boxed{\quad
 \Pr_c\{{\cal I}< L-\log(2/t)-y\}
          \le e^{-y/n_c}+3e^{-y}.
 \quad}
 \tag{DOB162}
\]
这里 \({\cal I}\) 可取位串给公用方向后的实际信息密度，或原片间的信息密度。真端另付的抽位误差至多 \(e^{-L-y}\)，独立端事件概率至多 \(2/(Kt)+e^{-L-y}\)，故上式成立。若不想用热迹决定 \(t\)，固定盒先给 \(\log R\) 的任一共同上端即可。

由 DOB95，对于任意要求的固定失率 \(\delta>0\)，存在常数 \(C_{c,T,\delta}\)，只需每侧 \(C_{c,T,\delta}(1+\log h_m)\) 位，真信息密度即以至少 \(1-\delta\) 的概率达到
\(H_{\rm th}-C_{c,T,\delta}\)。
在 DOB3 的列上取 \(y=T\) 则损失为 \(O_c(T)\)，失率指数小。故 \(H_{\rm th}/T\to\infty\) 时这给相对误差趋零的一对真片。该估计允许 \(O_c(T)\) 大于有界标准热秩列上的 \(H_{\rm th}\)，不能由它断言后一支的任意固定时长也有一次正线性下端。

### 16.2　有界标准热秩，区分左右导数

沿 DOB105 的列，再按固定紧段抽出 \(B_m\to B\)。紧段凸性和共同上端给局部一致性。对固定小 \(s\)，在原限后
\[
 \begin{aligned}
 \Psi_T(s)&=B(4(1-s))-(1-s)B(4)+O_s(T^{-1})+o_m(1),\\
 h_+&=B(4)-4 B'_+(4),\qquad h_-=B(4)-4 B'_-(4),\\
 2B(4)&\le h_+\le h_- .
 \end{aligned}
 \tag{DOB163}
\]
这里 \(o_m(1)\) 先在固定 \(T\) 上读。以 \(s=-\alpha\) 从左趋零，第一行极限函数的左斜率为 \(h_+\)，再以正 \(s\) 趋零，右斜率为 \(h_-\)。对任意 \(\epsilon>0\)，事先固定两条足够近的有理割线，再在充分大固定 \(T\) 用指数 Markov，得到
\[
 \Pr_p\{Y/T\notin[h_+-\epsilon,h_-+\epsilon]\}
       \le 2e^{-\eta T},\qquad
    h_+-\epsilon\le H_{\rm th}/T\le h_-+\epsilon
                   \qquad(\eta>0).
 \tag{DOB164}
\]
左尾使用负 \(s\)，右尾使用正 \(s\)。第二项直接用 DOB159，不靠尾端一致可积性。在 DOB99、103、130、135、140、149 所列的各自试验上，任意 \(\rho<h_+\) 都可取 \(\rho T\) 门槛，失率和二择条件依各原式。若 \(B\) 在 \(x=4\) 可微，这就允许 \(H_{\rm th}-\varepsilon_0 T\)。若不可微，本文在 \(x=4\) 保留两条斜率的区别。

也可事先另取一个充分接近四的固定实周期 \(x<4\)，仍用原历史和同一减法。\(B\) 凸，故能选可微点使 \(B(x)-xB'(x)\) 任意接近 \(h_-\)。由 \(xB(x)\) 非增和 DOB105，此布局的 \(L/T\) 在相应列上仍有共同正下端，\(\log R=O(T)\)。DOB95–103 用的只有这两个长盒尺度条件和相应整数步上的 DOB5。因此在这个邻近布局的同片启动试验上能取任意预定的 \(\rho T,\ \rho<h_-\)。此时 \(N\) 指周期 \(x\) 的格数，所有辅助系数按该 \(N\) 读。这一步明确换了物理周期，没有将 \(x=4\) 的左导数当作在该原周期上已证的统一可达率。

## 17　不要求压力可微，整条热自信息分布与实际信息密度的同一耦合

§16.2 在可能的角点区分两条斜率。现在给片独立补圆，允许报完整终片，仍逐次恰走任意预定的 \(cN^2\)。增加次数后，即使两条斜率不同，也能让**实际互信息**达到热 Shannon 熵减一个有界量。更具体地，下面给出一个边缘严格为热权 \(p_i\) 的随机根号 \(I\)，连同真实报告，使 \((-\log p_I-\imath)_+\) 的期望有界。它不把分布可能很宽的 \(-\log p_I\) 换成每次都相同的 \(H_{\rm th}\)。

### 17.1　由后验二次型恢复整条热向量

给同一片 \(U\) 后独立补 \(r_2\) 只圆并按 §6 演化，令 \(Y=(V_1,\ldots,V_{r_2})\) 为所有终片，\(\imath=\imath(U,Y)\) 为 DOB132 的原始对数密度比。在 DOB132 取消截断，即 \(h_x=\lambda_x\)。所得 \(z\) 对称，行和为一。有限格上热核严格正且光滑，所有这些密度均有界，证明不需知道上界。记
\[
 Zf(x)=\int z(x,w)f(w)d\pi(w),\qquad
 g(Y)=E[F(U)\mid Y],\qquad
 V_y=E[\|F(U)-g(y)\|^2\mid Y=y],\quad V_*=EV_Y .
 \tag{DOB165}
\]
以 \(T_Y f=E[f(U)\mid Y]\) 记，则 \(Z=T_Y^*T_Y\)，\(0\preceq Z\preceq I\) 且 \(V_*=\langle F,(I-Z)F\rangle\)。在 DOB9、132–134 直接取 \(B=F\)。这几式只用向量范数至多一，故仍成立，且
\[
 2H_z=(I-Z)F,\qquad 4\|H_z\|_2^2\le V_*,\qquad
                  Q_c(z)\le r_2^{-1/2}.
 \tag{DOB166}
\]
取任何 DOB5 的短时 \(a\)，\(\theta=\max(1,c/(2a))\)。因 \(Q_0(z)\le1\)，按 DOB16 的谱 Jensen 反读，\(Q_{2a}(z)\le r_2^{-1/(2\theta)}\)。又
\[
 \begin{aligned}
 \|(I-D_a)F\|_2^2&\le 1-E_a A\le 1-r^{-\sigma}\le\sigma\log r,\\
 V_* &=2\langle H_z,D_a F\rangle+2\langle H_z,(I-D_a)F\rangle\\
     &\le 2r_2^{-1/(4\theta)}+\sqrt{V_*\,\sigma\log r},\\
 \boxed{\quad V_*\le 4r_2^{-1/(4\theta)}+\sigma\log r .\quad}
 \end{aligned}
 \tag{DOB167}
\]
首行用 \(D_a\) 正收缩及 DOB14。第二行首项把 \(P_a\) 作到 \(JH_z\) 一侧，末行用二倍积。若给终片阵列后再独立抽一份后验片 \(U'\)，便有 \(E[1-A(U,U')]=V_*\)。这是后验恢复的平方误差，不需从辅助根重建物理根。

### 17.2　逐根号的耦合

只为分析，给 \(U\) 后按 \(\Pr\{I=i\mid U\}=|F_i(U)|^2\) 抽一个号，与真实演化条件独立。由 DOB6，\(\Pr\{I=i\}=p_i\)。记 \(E_i=-\log p_i,\ E_I=-\log p_I\)。以下所有阈值在同一份耦合上成立。置
\[
 {\cal L}(v)=\int_0^1\min(1,v/w)\,dw
       =\begin{cases}
       0,&v=0,\\
       v(1+\log(1/v)),&0<v\le1,\\
       1,&v\ge1 .
       \end{cases}
 \quad
 \boxed{\Pr\{E_I-\imath>s\}\le
               2V_*+2{\cal L}(2e^{-s}+2V_*)\quad(s\ge0).}
 \tag{DOB168}
\]

给定 \(Y=y\)，用 \(P_y,E_y\) 表对应后验概率和期望。对任意实 \(b\) 有正算子不等式
\[
 E_y[{\bf1}_{\{\imath<b-s\}}F(U)\otimes F(U)]
      \preceq e^{b-s} C .
 \tag{DOB169}
\]
这仅因所积部分的后验密度 \(\lambda_x(y)<e^{b-s}\)。用 \(\mathsf V_b\) 表示热坐标中 \(E_i\ge b\) 的谱投影。则 \(\|\mathsf V_b C \mathsf V_b\|\le e^{-b}\)。在方向 \(\mathsf V_b g(y)\) 上用 DOB169，在它的正交补上以 \(F-g\) 结算平方长度，得
\[
 \begin{aligned}
 E_y[{\bf1}_{\{\imath<b-s\}}\|\mathsf V_b F\|^2]&\le e^{-s}+V_y,\\
 P_y\{\imath<b-s\}\ \|\mathsf V_b g(y)\|^2&\le2(e^{-s}+V_y).
 \end{aligned}
 \tag{DOB170}
\]
第二行可直接在 \(\mathsf V_b g(y)\) 的单位方向上用 \(|g_{\rm dir}|^2\le2|F_{\rm dir}|^2+2|F_{\rm dir}-g_{\rm dir}|^2\)，零向量时显然。

写 \(w_i=|g_i(y)|^2,\ W_i=\sum_{j\ge i}w_j\)，热权按降序。即便能量重合，\(\|\mathsf V_{E_i}g\|^2\ge W_i\)。由
\(|F_i|^2\le2w_i+2|F_i-g_i|^2\)，得
\[
 \begin{aligned}
 P_y\{E_I-\imath>s\}
 &\le 2V_y+2\sum_{i:w_i>0} w_i
                \min(1,2(e^{-s}+V_y)/W_i)\\
 &\le 2V_y+2{\cal L}(2e^{-s}+2V_y).
 \end{aligned}
 \tag{DOB171}
\]
在区间 \([W_{i+1},W_i]\) 以右端点作递减函数的下和，总长度至多一。再用 \({\cal L}\) 的凹性得 DOB168。抽取的热根号没有作为额外信息交给任一方。

### 17.3　只对 \(O(T)\) 宽的区间积分

即使 \(L/T\) 无界，也可避开 \(L V_*\) 的损失。令 \(G=L-\sigma_c\log r_c\)，其中 \(r_c=K_{3N/4}/K\)，\(n_c,\sigma_c\) 来自 DOB161。\(H=L+2\log R\)。有
\[
 \Pr\{E_I>H+2u\}\le e^{-u},\quad
 \Pr\{\imath<G-3u\}\le e^{-u/n_c}+2e^{-u}
                   \qquad(u>0).
 \tag{DOB172}
\]
首式用 \(E_p e^{(E_I-L)/2}=R\)。第二式先看第一对 \(U,V_1\)，以 \(A\ge e^{-u}r_c^{-\sigma_c}\) 作事件。真端未通过的概率至多 \(e^{-u/n_c}\)，在事件上换底，信息密度低于 \(G-2u\) 的质量至多 \(e^{-u}\)。加入其余终片时，实际信息密度相加的条件信息密度低于 \(-u\) 的概率至多 \(e^{-u}\)，由条件密度倒数的均值至多一即得。没有使用逐点信息随报告数单调。

用
\((E_I-\imath)_+\le (E_I-H)_++(G-\imath)_++\min(H-G,(E_I-\imath)_+)\)。
前两项按 DOB172，末项用 DOB168。由凹性与零点，\({\cal L}\) 次可加，而 \({\cal L}(2e^{-s})\le2(1+s)e^{-s}\)。故
\[
 \boxed{\quad
 E(E_I-\imath)_+
  \le 10+3(n_c+2)+(2\log R+\sigma_c\log r_c)
                      [\,2V_*+2{\cal L}(2V_*)\,] .
 \quad}
 \tag{DOB173}
\]
该上端也控制 \(H_{\rm th}-I(U:Y)\)。全过程只对实得的对数密度比作标量积分。

### 17.4　三个次数尺度

取 \(D\ge2\)，允许依赖 \(T\)。按原顺序在每个固定 \(T\) 选
\[
 \nu=1/(TD),\quad b=\lfloor\nu N\rfloor,\quad a=\nu^2/2048,\qquad
 r_2=\left\lceil\exp\{4096(1+c)T^2D^2\log D\}\right\rceil .
 \tag{DOB174}
\]
DOB3 的列上充分大固定 \(T\) 有 \(V_*\le(4+50 C_R)/D\)。因此
\[
 \boxed{\quad
 E(E_I-\imath)_+\ \le\ C_c\big(1+T\log(2D)/D\big),
 \qquad I(U:Y)\ge H_{\rm th}-C_c\big(1+T\log(2D)/D\big).
 \quad}
 \tag{DOB175}
\]
常数还允许依赖 DOB3 上端，次数本身不需要这个上端。\(D\) 取充分大的固定数，就能在任给固定失率下使实得信息密度达到 \(E_I\) 减固定常数，见 DOB168。取 \(D=\log T\) 则平均损失为 \(o(T)\)。取 \(D=T\log T\) 则损失有界，\(\log r_2=O_c(T^4\log^3 T)\)。这些终片都与同一启动片配对，逐次按真实条件独立补圆，辅助时长只有 \(cN^2\)。该结论允许 \(I(U:Y)\) 更大，不能把热熵当作此联合的上端。它也没有去掉报告整张片与多次补圆的代价。

## 18　能排除什么

| 可只在普通真圆上提出的反向问题 | 若证成，可得到的结论 |
|---|---|
| 某个固定 \(c>0\) 上，DOB22 的同号优势沿长盒的对数除 \(T\) 有下极限 \(-\infty\) | 由 DOB23 排除全部普通正峰 |
| 对某组 \(q_T\downarrow0,\ \log(1/q_T)=o(T)\)，DOB25 或 DOB30 在 \(p=1\) 的相应固定大盒上有零上端 | 只要能沿无穷多 \(T\) 同时排掉每条层子列，即排除普通正峰 |
| DOB39 的长时长读法无法在 DOB54 的门槛上逼近一，或 DOB53 的同片启动码信息低于门槛 | 同样排除普通正峰，不必约束原始裸片的全部信息 |
| DOB131 的同字分选报告在给定门槛上的通过率，按同限序有上端严格小于一 | 排除普通正峰，全用独立真滞后，不需给片条件抽样 |
| 同一整圆共根时，DOB142 的启动辨认和 DOB139 的两分支差能同时压在门槛下 | 排除普通正峰，各分支恰走给定的同一时长 |
| DOB175 的原片阵列在同一列上有 \(I(U:Y)\le H_{\rm th}-\omega(1)\) | 用 \(D=T\log T\) 时矛盾。若每条可能的正峰列都有此缺口，则排除普通正峰 |
| DOB152 中互相错配的整圆分支有统一的正失率下端 | 排除普通正峰，须用该试验的窄时窗与同根联合 |
| 只证明一次长滞后的信息密度没有正线性下端 | 通常还缺一项输入。DOB80 表明上述一般机制允许这件事与指数热迹同时发生 |

本文没有在真实四维作用上取得表中所需的上端。没有证明普通 S1、单尺度 32 或指定相的物理质量隙，也未将任何辅助低根解释成物理质量。实际试验可使用大批独立原根、给单片后的条件副本或共一份完整原根的两栏。三者的条件律、可读报告与失率已经分列。


## 19　独立复算

在本目录运行

~~~sh
python3 -IB check.py --lean
~~~

[check.py](check.py) 只用本地 Python、NumPy、SciPy、mpmath 和既有 Lean 缓存。固定种子，单线程。对 [Audit.lean](Audit.lean) 直调项目的 Lean 4.32.0，用隔离的 Mathlib 依赖路径，逐项查 188 条声明及其公理清单。仅允许 \(\mathtt{propext}\)、\(\mathtt{Classical.choice}\)、\(\mathtt{Quot.sound}\)。脚本不向封箱目录写文件。

* 脚本完整枚举六条有限环和整环热浴。将原压缩和真分支分别与幂级数及隐根联合复算，核对 243 个加权时滞。独立求 72 个凸二次最小值并用线性贪心复核，检查 240 个平台最小值、18,256 组码字平手排序和 1,872 组有理均衡位分布。
* 枚举 2,486 张含重复行和变号余量的参考表，直接比较正交化、Gram 广义逆、捕获迹与平均剩余长度。另以 115 位十进制精度查 324 组乘子和 12 个最小平方投影，检查 348 组共根时长配对、164 组两栏投影后的二阶矩和 328 项条件失率。
* 另查 18 组有理首中分布、360 次递归更新、16 组严格余量、72 张后验压缩表、8 项严格有理后验尾、30 组精确分选和 72 组删片联合。另有 36 组平台热谱、12 组两侧斜率不同的正热迹、54 个整向量后验和 270 组热根与实际信息的耦合尾，其中 162 项上端低于一。紧环面及 Maxwell 检验只复核相应控制公式。有限环是代数与概率复算的样本，没有运行生产 Wilson 模拟。

Lean 覆盖有限和、加权 Jensen、位均值、二次变分、行删减、换底与平手排序、乘子及窗口代价、参考表迹预算、熵和热斜率、有限递归、后验二次型、经验均方误差、有限表读法、热割线与后验尾积分下和中的标量关系。四维 Wilson 历史、真实条件律的存在、无限维算子与极限论证、热秩分支及物理结论均由正文及所列上游承担。
