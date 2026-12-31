# 第 240 轮　两片靠拢时，短时间带怎样穿过远处的一只矩形

2026-12-27，式号 TSL。[有限复算](check.py) · [Lean 引理](Audit.lean) · [近片和单臂 ET38–51](../physical-thermal203/README.md) · [同一标记 EA9–12](../physical-arms204/README.md) · [实热列 POS19–20、42–44](../physical-positive239/README.md) · [相对球体积 DEN18、32–35](../physical-positive239/Dense.md)

**两轴加强。** 在同一物理合取上，用 [XZH12](../physical-shifts240/README.md) 和 [THN11](../physical-thinning240/README.md) 可将近一方向数提高到 \(c_{\eta,r,s}Y_s\theta/(hT)\)，单矩形标签数提高到 \(c_{\eta,r,s}\sqrt{Y_s/(hT)}\)。TSL34–40 给出证明及任意固定份额筛选后的版本。下文先保留只用一个半移的结论。

**单轴条件结论。** 在同一普通圆上取相隔短正时间 \(h\) 的两张片，每张片各漏一处横口，位置可以相差半周。去掉长回程在两个漏口间的作用，只留两个各自的端点权。给实得两张余片后，短时间带里从一只口到另一只口的条件期望算子，必须有至少
\[
                 c_{\eta,r,s}Y_s\sqrt{\theta/(hT)}
\]
个奇异值平方落在 \([1-\theta,1]\)。结论在真余片概率至少 \(1-\eta-o_*(1)\) 上成立，要求 \(0<hT\le c_\eta\theta\)，\(0<\theta<1\)。\(Y_s\) 是普通热权的 \(1+s/4\) 阶 Rényi 有效维数，\(Y_4=X(T)\)。见 TSL16。两口之间任一段成对的内墙也得保留这些方向。若给余片后只求 TV 意义下固定正的重叠，允许正概率律有带符号的低秩展开，所需秩仍至少为 \(c_{\eta,r,s}Y_s/\sqrt{hT}\)。见 TSL19。

**只验一只矩形。** 固定任一宽小于 \(T/2\)、高为 \(h\) 的内部矩形。只读其上下两底、左右端墙及一道中墙。中墙对端墙联合的条件信息密度，按**原圆**抽样，高概率至少为
\[
          \tfrac12\log Y_s+\tfrac14\log(1/(hT))-C_{\eta,r,s}.
\]
这里仅给本矩形两底。真正中墙可换为开积分任一非负分解所产生的标签。对近似生成这组三墙的任意公共标签信道，TSL29 给出 TV 重叠的上端。TSL30、33 允许带符号的低秩展开。反射只用一次，所需的两个远处漏口、另一只镜像矩形和全部外部都已从检验中拿掉。还缺在同史 Wilson 场上与这些要求冲突的上界。

## 1　原圆和端点乘积

沿 [SEC1–5](../physical-sectors238/README.md)、[POS1–5](../physical-positive239/README.md) 的同一物理合取。四维各向同性基本表示 \(SU(2)\) Wilson 普通圆，正键各取概率 Haar，反向取逆，几何正面各乘一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。积分真正时间键，保留 Gauss 全迹、实际整数重数、中心扇区和动量、原指定支撑相、裸历史及共同体积减法。假设普通全尾 S1、标准 \((4,8,32)\) 空间单位热长热秩有界、DAP10 普通正峰及每个横轴首分量内 [BU28](../physical-bulk201/README.md) 的单片固定开窗信号消失在同一提取上成立。

以 \(u_m=2^m u_0\) 量长，工作圆 \((t,x,y,z)=(4,T,8,32)\)，\(T\ge4\) 为固定整数，一单位有 \(k\) 格，\(N=4k\)。先定 \(T\)、全部正宽正距、有限菜单、阈值、所需平移分母和取整余量，在充分晚的原外盒及每盒充分细的相容格读原二重限，再增层号，合记 \(*\)。标记精度按 EA4–12 取。最后才长 \(T\)。短时 \(0<h<1\) 和阈值可随 \(T\) 先定，\(j/k\to h\)，按相容正整步 \(j\) 做积分。写有限格界时用 \(h=j/k\)。未给逐格缩至一步的结论。

普通时间一步核 \(S\) 除以其首根，逐点正、实对称、\(0\preceq S\preceq I\)。正谱列的本征值写成 \(z_i=\exp(-E_{i,k}/k)\)，实单位列为 \(\phi_i\)。用 \(du\) 表原片底 Haar。记
\[
 \begin{split}
 Z_{t,k}&=\operatorname{Tr}S^{tk},\qquad K_k=Z_{4,k},\qquad
 w_i=z_i^N/K_k,\qquad \pi(du)=S^N(u,u)\,du/K_k,\\
 Y_{s,k}&=\left(\sum_i w_i^{1+s/4}\right)^{-4/s}
    =\left(K_k^{1+s/4}/Z_{4+s,k}\right)^{4/s},\qquad
 Y_s=\lim_*Y_{s,k},\quad s>0 .
 \end{split}                                                    \tag{TSL1}
\]
\(s\) 是算热权的增量，在全文固定。实幂只在谱表上用。由 POS3、SEC2，\(\gamma T\le\log K,\ \log Z_1\le CT,\ \log Y_s\le C_s T\)，\(K,Z_1\) 表相应极限。\(r\) 是横轴首簇根数。

写 \(U=X_0=(A,G), V=X_h=(B,H), a=(A,B)\)。各漏口可取任意预设的正宽，沿 \(x\) 不超过 \(T/8\)，其余两向绕满。进出口的 \(x\) 键归口，端线横键可归余片，口内先留稍窄的正宽全缺段。允许两口位置错开。设 \(P\) 为原圆真律，以下随所列变量取其边缘。令 \(D(u)=\sqrt{S^{N-j}(u,u)}\)。用一份**未归一**的短臂测度 \(Q\) 同 \(P\) 比较，
\[
 \begin{split}
 P(du\,dv)&=K_k^{-1}S^j(u,v)S^{N-j}(u,v)\,du\,dv,\\
 Q(du\,dv)&=K_k^{-1}D(u)S^j(u,v)D(v)\,du\,dv,\\
 P&\le Q,\qquad 0\le\|Q\|-1\le\Delta:=Z_{4-h,k}/K_k-1
                      \le ChT+o_*(1)\quad(hT\le1).
 \end{split}                                                     \tag{TSL2}
\]
点态支配是长臂正半定的对角 Cauchy，总质量用 \(\langle D,S^jD\rangle\le\|D\|_2^2=Z_{4-h,k}\)。\(\log Z_{t,k}\) 在 1 到 4 间凸，故 \(\log(1+\Delta)\le(h/3)\log(Z_{1,k}/K_k)\)。这也复核 [ET41–42](../physical-thermal203/README.md) 的短时账。两份都可保留整个短带，在给定两端后补同一真短桥，支配和总质量差不变。

固定余片的短带条件概率记 \(\mu_a=Q(\cdot\mid a)\)。特别在口对上
\[
 \begin{split}
 J_a(g,l)&=D(A,g)S^j((A,g),(B,l))D(B,l),\\
 \mu_a(dg\,dl)&=J_a(g,l)\,dg\,dl/\int J_a,\qquad
 \widehat P(da\,d\omega)=P^a(da)\mu_a(d\omega).
 \end{split}                                                     \tag{TSL3}
\]
这里 \(l\) 为口 \(H\) 的取值，\(\omega\) 可含短带内部。总有 \(\widehat P\le Q\)，故 \(\operatorname{TV}(\widehat P,P)\le\|Q\|-1\le\Delta\)，TV 取半一范。直接在 \(\mu_a\) 上研究谱，而抽取 \(a\) 用原 \(P^a\)。没有假定每个余片下 \(P(\cdot\mid a)\) 和 \(\mu_a\) 一致接近。\(D(A,g)\) 可依整张初片，\(D(B,l)\) 同理。二者只各自作用于一个未知口。

## 2　同时保留热权与小距离的试向量

### 2.1　截去大权重，再作张量积

用 [POS19–20](../physical-positive239/README.md) 的真方向 \(v(u)\)，下文省略原格下标。对两个方向记 \(d(v,w)=\|v-w\|\)。在真实谱基中
\[
 v_i(u)=\sqrt{w_i}\phi_i(u)/\sqrt{\pi(u)},\qquad
 \|v\|=1,\quad E_\pi[v\otimes v]=\operatorname{diag}(w_i),\quad
 0\le\langle v(u),v(u')\rangle
   =\frac{S^N(u,u')}{\sqrt{S^N(u,u)S^N(u',u')}}\le1.                 \tag{TSL4}
\]
\(\pi(u)\) 在此指原片密度。记 \(\alpha(v)=\|(I-\mathcal T)v\|/2\)，\(\mathcal T\) 是 \(x\) 半周平移的正交作用。由 [DEN1、18](../physical-positive239/Dense.md)，
\[
 \pi(\alpha<1/2)\le Ce^{-cT}+o_*(1),\qquad
 E_P d(v(U),v(V))^2\le C hT+o_*(1).                               \tag{TSL5}
\]

给 \(0<\epsilon<1/2,\ b\ge1\)，先定
\[
 w_*=\epsilon^{-4/s}/Y_{s,k},\quad
 \mathcal B=\{i:w_i\le w_*\},\qquad P_{\mathcal B}=L,\qquad
 t(v)=\|Lv\|^2,\qquad m_b=\lceil b^2\rceil .
\]
由 TSL1，\(\sum_{i\notin\mathcal B}w_i\le w_*^{-s/4}\sum_i w_i^{1+s/4}=\epsilon\)。令 \([x]_0^1=\min(1,\max(0,x))\)，取
\[
 \begin{split}
 \chi(v)&=[8(t(v)-3/4)]_0^1[4(\alpha(v)-1/4)]_0^1,\\
 F(v)&=\chi(v)(Lv)^{\otimes2}\otimes v^{\otimes m_b},\qquad
 \mathcal K(v,w)=\langle F(v),F(w)\rangle .
 \end{split}                                                      \tag{TSL6}
\]
\(F(U)\) 简记 \(F(v(U))\)。在 TSL4 的方向上，\(0\le\mathcal K\le1\)。保留部分取二次张量，既使其内积非负，也能在远处直接付一次热权。方向的高次张量始终用完整谱。逐格可取可分实 Hilbert 张量空间，无需把它搬入物理能谱。

门槛函数的 Lipschitz 常数至多 \(16+4\)。二次张量差至多 \(2d\)，末项用 \(1-u^{m_b}\le m_b(1-u)\) 于 \(u=\langle v,w\rangle\in[0,1]\)。在 \(\alpha\ge1/2\) 上有 \(1-\|F\|^2\le8(1-t)\)。所以
\[
 \|F(v)-F(w)\|\le24 b\,d(v,w),\quad
 E_\pi(1-\|F\|^2)\le8\epsilon+Ce^{-cT}+o_*(1),\quad
 E_Q\|F(U)-F(V)\|^2\le C b^2hT+o_*(1).                           \tag{TSL7}
\]
末式先按 \(P\) 用 TSL5，再以点态上界四支付 \(Q-P\)。下文常用
\[
 E_Q[1-\mathcal K(v(U),v(V))]\le
      8\epsilon+C(e^{-cT}+b^2hT)+o_*(1)=:\mathcal E.
                                                                    \tag{TSL8}
\]
展开两向量平方差，或先在 \(P\) 做同一展开再移到 \(Q\)，都给此式。\(o_*(1)\) 可依预设参数。

### 2.2　协方差的算子范数

记 \(C_F=E_\pi[F\otimes F]\) 为未中心化二阶矩。我们要用
\[
          \|C_F\|_{\rm op}\le \frac{1000\,\epsilon^{-4/s}}{bY_{s,k}}.
                                                                    \tag{TSL9}
\]
先在传限前指定能整分横格周的二幂 \(M\ge bY_{s,k}\)。可用 TSL1 的共同上界先给足分母。按 [DEN32–34](../physical-positive239/Dense.md) 的轨道估计，在固定中心 \(v\) 写 \(w=v(W), W\sim\pi\)，则
\[
 E_\pi[\alpha(w)e^{-b^2d^2/2}1_{\{d\le1/2\}}]
      \le M^{-1}+\frac{5\sqrt{2\pi}}b\,p_v,\qquad
 p_v=\pi\{d(v,w)\le1/2\}.                                       \tag{TSL10}
\]
其有限群输入只要 \(\alpha(w)|A_z|\le1+10z|A_{1/2}|\)，其中 \(A_z\) 是轨道上落入半径 \(z\) 球的下标集，\(0<z\le1/2\)。先平均轨道，再对 \(b^2 z e^{-b^2z^2/2}\,dz\) 积分，超过 \(1/2\) 取截断半径。即使 \(1\le b<\sqrt2\) 也可如此算。

若 \(\chi(v)>0,\ d\le1/2\)，则 \(\langle Lv,Lw\rangle\ge t(v)-d\ge1/4\)。由 TSL4
\[
 p_v\le16c(v),\qquad c(v)=E_\pi\langle Lv,Lw\rangle^2
                =\sum_{i\in\mathcal B}w_i|v_i|^2\le w_* .
\]
在近球上用 \(\chi(w)\le4\alpha(w)\) 和 \(\langle v,w\rangle^{m_b}\le e^{-b^2d^2/2}\)。在远处保留二次内积，付 \(e^{-b^2/8}\le2/b\)。故
\[
 E_\pi\mathcal K(v,w)\le4/M+60p_v/b+2c(v)/b\le1000w_*/b .         \tag{TSL11}
\]
零门槛的行直接为零。核对称逐项非负，在其二次型内用 \(2xy\le x^2+y^2\) 即得算子范数上端。此核算子和 \(C_F\) 是同一映射 \(g\mapsto\int gF\,d\pi\) 的两个平方，遂得 TSL9。

## 3　给了两张余片，怎样对任意投影取上端

令 \(T_a\) 是 TSL6 的张量空间上任意依实得两余片 \(a\) 可测选择的正算子，逐 \(a\) 有 \(\operatorname{Tr}T_a\le R\)。允许依全部已知原作用、条件积分、格和几何来选，不能看真实的 \(G,H\) 或另外的场。\(R\) 在固定 \(T\) 先给定。则
\[
 E_P\min(1,\langle F(U),T_aF(U)\rangle)
 \le Ce^{-cT}+\frac{1000r\,\epsilon^{-4/s}R}{bY_{s,k}}+o_*(1).
                                                                    \tag{TSL12}
\]
\(U\) 可换 \(V\)，\(P\) 可换 \(\widehat P\) 或 \(Q\) 并在右侧加 \(\Delta\)。截在一处是为了不把 \(R\) 乘到未标记质量上。

**依赖关系的核对。** 取第三张真整片 \(W=X_{-\delta}\)，先定很小的正数 \(\delta\)，三张片互隔正余量。用 \(F(W)\) 代 \(F(U)\)，由 TSL5、7 在真圆上所付至多 \(C Rb\sqrt{\delta T}+o_*(1)\)。[EA10–12](../physical-arms204/README.md) 及 [POS43–44](../physical-positive239/README.md) 给 \((a,W)\) 的联合比较，在任意小的总变差余量内由下列正测度之和给出，
\[
       \sum_{\nu=1}^r q_\nu(da)\,\nu_\nu(dW)+E_0(da\,dW),
       \qquad \nu_\nu\le \pi,\qquad \|E_0\|\le Ce^{-cT}+o_*(1).      \tag{TSL13}
\]
\(q_\nu\) 各为概率。具体做法是先把两张待读片微移，在同一个非零标记下分别替换它们的余片，另一张余片及 \(W\) 保留于相应的正距外读数中。两处漏口不必相交。再取消标记才用整片联合的 TV 连续性移回，保留微移比较律作为右侧。每个给标记的 \(W\) 次概率由真单片律支配。于是用 TSL9，逐 \(\nu,a\) 在 \(\pi\) 下对**未截**二次型取上端 \(\operatorname{Tr}(T_a C_F)\le R\|C_F\|\)。在误差和 \(E_0\) 上只用一。先做固定 \(\delta\) 的传限和标记比较，再令 \(\delta\downarrow0\)。所选 \(T_a\) 在替换前后是同一函数，只有传给它的实参改变。这里不需要对高能方向、余片条件概率密度或 \(\|T_a\|\) 给跨 \(T\) 的统一连续模。

## 4　短臂上的近一奇异值和 TV

### 4.1　从口侧奇异函数得到的投影

对 TSL3 的 \(\mu_a\)，令
\[
 C_a:L^2(\mu_a^G)\to L^2(\mu_a^H),\qquad
 C_a f(l)=E_{\mu_a}(f(G)\mid H=l),\qquad
 r_\theta(a)=\#\{i:\sigma_i(C_a)^2\ge1-\theta\}.
\]
常数列计入。每一格上 \(J_a\) 是紧群上的严格正连续密度，除以两边密度平方根，便在固定 Haar 空间上得到 Hilbert–Schmidt 核。计数和有界 Borel 谱投影可随 \(a\) 可测选择。以下明确区分两个投影。

令 \(\Lambda_a=1_{[1-\theta,1]}(C_a^*C_a)\)，在 \(G\) 侧的函数空间上。在张量空间上令 \(\Pi_a\) 投到
\[
 \operatorname{ran}(B_a\Lambda_a),\qquad
 B_a w=\int w(g) F(A,g)\,d\mu_a^G(g).
\]
它至多 \(r_\theta(a)\) 维。可用 \(1_{(0,\infty)}(B_a\Lambda_a B_a^*)\) 定义，不必在重根中逐个选可测列。对张量向量逐坐标作用 \(\Lambda_a\)，所得 \(g\) 函数取值落在 \(\operatorname{ran}\Pi_a\)。由点态最优投影和条件预测的均方最优性，
\[
 \begin{split}
 \theta E_{\mu_a}\|(I-\Pi_a)F(U)\|^2
 &\le\theta\|(I-\Lambda_a)F(U)\|_{L^2(\mu_a^G)}^2\\
 &\le\|F(U)\|_{L^2(\mu_a^G)}^2-\|C_a F(U)\|_{L^2(\mu_a^H)}^2\\
 &\le E_{\mu_a}\|F(U)-F(V)\|^2 .
 \end{split}                                                        \tag{TSL14}
\]
最后一步用 \(F(V)\) 作为只看 \(a,H\) 的预测。中间各项可按任一可数正交基求和。

置 \(D_R=\{a:r_\theta(a)\le R\}\)，在 TSL12 取 \(T_a=1_{D_R}\Pi_a\)。在原 \(P\) 下对 \(1_{D_R}\) 拆出 \(1-\|F(U)\|^2\)、投影平方和残差平方。只在残差上用 \(P\le Q\)，按 \(Q^a\) 积 TSL14，得
\[
 P^a(D_R)\le 8\epsilon+Ce^{-cT}
   + \frac{1000r\,\epsilon^{-4/s}R}{bY_{s,k}}
   + C b^2 hT/\theta +o_*(1).                                      \tag{TSL15}
\]
式中没有逐 \(a\) 以原真密度去除 \(Q^a\)。\(\theta\) 可以很小，对每个固定 \(T\) 它在传限前已定。

给 \(0<\eta<1\)、\(s>0\)。先选充分小的 \(\epsilon=\epsilon(\eta)\)，取 \(b^2=c_\eta\theta/(hT)\ge1\)，\(c_\eta>0\) 充分小。再取 \(R\) 为 \(bY_s\) 的足够小固定倍数。故充分大 \(T\) 时
\[
 \boxed{\quad
 P^a\{ r_\theta(a)\ge c_{\eta,r,s}Y_s\sqrt{\theta/(hT)}\}
            \ge1-\eta-o_*(1),\qquad 0<hT\le c_\eta\theta .
 \quad}                                                            \tag{TSL16}
\]
各下界常数可减小，均不依 \(h,\theta\) 和缺口宽。对真 \(P(\cdot\mid a)\) 本身也成立，TSL14 从头用这份概率即可。把两份结果要求在同一余片上时可各用 \(\eta/2\)。并未从两个条件概率的 TV 差直接推断谱接近。

### 4.2　只留内墙

沿 \(x\) 将两口分开，使两条相连的通道都有正长。沿从 \(G\) 到 \(H\) 的两个方向，各选一列有序横截面。每级合两截面为 \(W_i\)，各含 \([0,h]\) 内全部时间键和严格内部的 \(y,z\) 键，已给的底部和顶部交线只在 \(a\) 内。截面与两口、同路相邻截面间留正余量。可用不同的两列间距。按 [ET38](../physical-thermal203/README.md) 的真实原面分隔，在给 \(a\) 的 \(\mu_a\) 下
\[
                 G\ \longrightarrow W_1\longrightarrow\cdots
                 \longrightarrow W_n\longrightarrow H               \tag{TSL17}
\]
是一条 Markov 链。事实上每对墙将短柱切成两块，固定墙及上下两底以后，每张面只触及一侧的活动键。TSL3 的两个额外因子各只放在自己一侧。对 \(P(\cdot\mid a)\) 未去掉长回程时，这条分解一般不成立。

任一内部两级的条件期望 \(C_{ij}\) 两端复合收缩即得 \(C_a\)，故逐序号 \(\sigma_l(C_{ij})\ge\sigma_l(C_a)\)。TSL16 在同一好余片上同时传给所有这些内部墙对，不另付墙数。这里仍以 \(\mu_a\) 的边缘归一，保留真实左右外权。尚不能据此在单条通道上随便删掉另一通道的条件。

### 4.3　带符号展开的 TV 逼近

另一个检验允许两张表连余片的分布也不相同。记 \(\operatorname{ov}(P_1,P_2)=\int\min(dP_1,dP_2)=1-\operatorname{TV}(P_1,P_2)\)（概率）。给 \(a\) 的候选口对律 \(\widetilde P_a\) 是非负概率，允许其联合为至多 \(R\) 个有限**有符号**乘积测度之和，因子可依 \(a\) 选择。这一条件也可换成只有 \(\widetilde P_a\) 的条件期望算子秩至多 \(R\)。

令 \(m_a(g)=E_{\widetilde P_a}(F(V)\mid G=g)\)。这些向量几乎处处落在至多 \(R\) 维的空间中。确实任取 \(R+1\) 个坐标，条件均值乘 \(G\) 边缘后给出至多 \(R\) 个有符号测度的线性组合，因而这些条件均值线性相关。用可数坐标及二阶矩算子即可。取 \(\Pi_a\) 为 \(E_{\widetilde P_a}(m_a\otimes m_a)\) 的支撑投影，在候选余片律的零集上可置零并在超秩时置零。这使它对 \(P^a\) 也处处合规。

固定 \(0<\lambda<1\)。在 \(\|\Pi_a F(U)\|>\lambda\) 的行上用 \(P\) 的质量，其余行上在重叠部分先按 \(P\) 支付 \(1-\mathcal K\)，再按候选支付 \(\mathcal K\)。后者的行均值为 \(\langle F(U),m_a(g)\rangle\le\lambda\)。这里用到了 TSL6 的非负内积。于是
\[
 \operatorname{ov}(P^{a,G,H},\widetilde P)
    \le\mathcal E+\lambda+Ce^{-cT}
          +\frac{1000r\,\epsilon^{-4/s}R}{\lambda^2 bY_{s,k}}+o_*(1).
                                                                    \tag{TSL18}
\]
高行用 TSL12 取 \(T_a=\lambda^{-2}\Pi_a\)。目标换成 \(\widehat P\) 可在右侧加 \(\Delta\)。若目标只取 TSL17 的任意两级 \(W_i,W_j\) 和 \(a\)，用 \(\mu_a\) 给定两级后向两端分别补 \(G,H\)，两侧核各自只需对应那一级。对目标和候选施同一对补全核，秩上端不变，重叠只增。即便候选在原边缘零集有质量也可先延拓各自的核。内部墙对的目标换回 \(P\) 再加一份 \(\Delta\)。

取 \(b^2=c_\eta/(hT)\)，按 TSL16 的次序先定 \(\epsilon,\lambda\) 和 \(c_\eta\)，得到对上述全部检验
\[
 \boxed{\qquad
       \operatorname{ov}\ge\eta\quad\Longrightarrow\quad
       R\ \ge\ c_{\eta,r,s}Y_s/\sqrt{hT},
       \qquad 0<hT\le c_\eta .
 \qquad}                                                          \tag{TSL19}
\]
下端按同一极限序取，有固定余量后在充分晚、充分细格成立。候选若在个别 \(a\) 超秩，可先扣掉这部分候选质量。TSL19 的近似对象是联合概率。没有用开积分逐点的乘法误差替换 TV，也不要求候选的两端边缘和真边缘相同。

## 5　只用一只矩形的两底和三墙

### 5.1　先指定一条通道上的标签

取横宽 \(0<d<T/2\)、时间高 \(h\) 的一只矩形，绕满 \(y,z\)。在该矩形内记

* \(f\) 为 \(t=0,h\) 两底，含沿 \(x\) 的直键和两端在内的 \(y,z\) 键。
* \(e=(l,r')\) 为左右两道私墙，各含带内所有时间键和严格内部的 \(y,z\) 键。
* \(K_f(l,r')\) 为真实开积分。按面分隔，内场和各法向连接键全积，给定的底和墙不再积。只在界面上的面可分半权，角上按所属相邻块分权。两端权可分别移入相邻区域，约定前后一致。

在每格上取任一可测非负分解及其条件抽签法，
\[
 \begin{split}
 K_f(l,r')&=\int A_f(l,z)B_f(z,r')\,d\omega_f(z),\\
 \nu(dz\mid f,e)&=\frac{A_f(l,z)B_f(z,r')}{K_f(l,r')}\,d\omega_f(z),\\
 \ell(f,e,z)&=\log\frac{d\nu(\cdot\mid f,e)}{d\rho_f}(z).
 \end{split}                                                      \tag{TSL20}
\]
标签空间取标准 Borel，底可用概率或可测的 \(\sigma\)-有限参考底。分解只依本矩形的底，等式可按原端墙 Haar 几乎处处。比较概率 \(\rho_f\) 可任意依 \(f\) 选择。密度比在奇异部分取 \(+\infty\)，可在两概率之和下取可测密度后相除。记 \(P^\nu\) 为真抽 \(f,e\) 后补一次 \(z\)。特别，沿 \(x\) 在矩形内部任意固定正余量处切一堵真中墙 \(M\)，分解成两半开积分，\(\nu\) 就是给两底、两端后 \(M\) 的真实条件分布。原外部面权在给 \(f,e\) 后完全消去。

### 5.2　一次反射去掉另一只矩形

平移原普通圆，使矩形严格落在 \(0<x<T/2\)。可先缩小两口宽，令 \(G\) 以 \(x=0\) 为中心，\(H\) 以 \(x=T/2\) 为中心，与这只矩形及其镜像都留正隙。取相容格的原层反射 \(x\mapsto-x\)。两只矩形在提升格上的底都在 \(a\) 中。给真短带场后，第一处用 TSL20，第二处把第一处的整套规则按反射拉回，含定向键取逆。两处用独立私币。以下 \(P^\nu,Q^\nu\) 也表示保留短带和这两个标签的扩充测度，各自边缘由上下文指定。

记 \(D_\pm=\{\ell_\pm\le\log L_0\}, L_0>0\)，\(\ell_-\) 用反射后的底和规则。给 \(x=0,T/2\) **两堵完整环墙**后，两边在真圆下条件独立且镜像同律。两事件的条件概率是同一个数，所以
\[
             P^\nu(D_+)^2\le P^\nu(D_+\cap D_-) .                  \tag{TSL21}
\]
只在未给 \(a\) 的原圆上用这一步。无需对 \(Q\) 的两个端点权证明任何空间反射正性。

令 \(Z=(Z_+,Z_-)\)。在 \(Q^\nu\) 下，给 \(a,Z\) 后 \(G,H\) 独立。确实两只矩形中的联合补全权各有一次 \(K_f\) 被 TSL20 分母消去，余下是 \(A_f B_f\) 乘积。在两条通道上各切一次后，含 \(G\) 的区域与含 \(H\) 的区域各积分自己的原键。外部因子 \(D(A,g),D(B,l)\) 也已分开。这个分解的几何与 [ET38](../physical-thermal203/README.md) 一致。它允许同一端的两条通道在区域内部任意耦合。

用 \(Q^\nu\) 的条件均值 \(m(a,Z)=E_{Q^\nu}[F(V)\mid a,Z]\)，零集上取零，\(\|m\|\le1\)。写 \(X=\langle F(U),m(a,Z)\rangle\)，由条件独立有
\[
   E_{Q^\nu}X=E_Q\mathcal K,\qquad
   E_{P^\nu}(1-X^2)\le E_{Q^\nu}(1-X^2)
          \le2E_Q(1-\mathcal K)\le2\mathcal E .                    \tag{TSL22}
\]
未归一 \(Q^\nu\) 下两边是积分，公式中没有把 \(E_{Q^\nu}1\) 写成一。两处的补全核相同，故 TSL2 的支配仍成立。

在 \(D_+\cap D_-\) 上，给定短带原场的标签次概率受 \(L_0^2\rho_a\) 支配，\(\rho_a=\rho_{f_+}\otimes\rho_{f_-}\) 按反射记。这个乘积只依 \(a\)。先在原律中给整个短带后积掉标签，得到
\[
 \begin{split}
 T_a &=L_0^2\int m(a,z)\otimes m(a,z)\,d\rho_a(z),
                   \qquad \operatorname{Tr}T_a\le L_0^2,\\
 E_{P^\nu}1_{D_+\cap D_-}X^2
    &\le E_P\min(1,\langle F(U),T_a F(U)\rangle).
 \end{split}                                                      \tag{TSL23}
\]
这里即使 \(\rho_a\) 给了 \(Q^\nu\) 下的标签零集质量，也可取上述零延拓。必须在原短带上先截到一，再用 TSL12。直接把未标记质量乘 \(L_0^2\) 将失掉任意短时版本。

合并 TSL12、21–23 就得到只含**第一只矩形**的检验，
\[
 \boxed{\quad
 P^\nu\{\ell\le\log L_0\}^{\,2}
    \le 2\mathcal E+Ce^{-cT}
        +\frac{1000r\,\epsilon^{-4/s} L_0^2}{bY_{s,k}}+o_*(1).
 \quad}                                                           \tag{TSL24}
\]
此处 \(P^\nu\) 只需原 \(f,e\) 边缘和本处标签抽签。几何中另一通道、未读两口及其外权都不在检验里。给 \(0<\eta<1\)，按 \(\eta^2\) 的预算确定 \(\epsilon,c_\eta\)，取 \(b^2=c_\eta/(hT)\ge1\)。在 \(0<hT\le c_\eta\) 取足够小的 \(c_{\eta,r,s}\) 即有
\[
 \boxed{\quad
 P^\nu\!\left\{\ell\le\log\!\left[
    c_{\eta,r,s}\,Y_s^{1/2}(hT)^{-1/4}\right]\right\}
       \le\eta+o_*(1).
 \quad}                                                           \tag{TSL25}
\]
有限标签数 \(m\) 时可取均匀 \(\rho_f\)，必有 \(\ell\le\log m\)。因而任何这样的精确非负分解至少需 TSL25 的标签数量。更强的是，对任意 \(\rho_f\)，真后验落在低密度比区域的质量受同一个界。不能据此把给定本底的 \(l,r'\) 直接当作彼此可预测，检验量涉及中间标签对**联合**端墙的读数。

### 5.3　中墙的信息密度

取 \(\rho_f=P^\nu(dz\mid f)\)，记 \(p=P^\nu\) 在 \((f,e,z)\) 的联合。令 \(I=\log(dp_{z\mid f,e}/dp_{z\mid f})\)。对真中墙，在 \(0<hT\le c_\eta\) 时有
\[
 I=\log\frac{p(M\mid f,l,r')}{p(M\mid f)},\qquad
 I\ge\tfrac12\log Y_s+\tfrac14\log(1/(hT))-C_{\eta,r,s}
       \quad\text{除真概率 }\eta+o_*(1).                          \tag{TSL26}
\]
分母按只给本矩形两底时的**原联合**端墙律积分，未给另一通道、近端或两张完整余片。由 \(E_p e^{-I}\le1\) 还可给均值下端。固定 \(T\) 充分大后，每个正 \(h\) 都先取其原限。再按预设的任意小正 \(h\) 检验，右侧对数可以任意大，无需把新格步压到短于一格。

## 6　公共标签与任意标签信道的 TV 反查

对 TSL26 的 \(p\)，允许近似生成器改变 \(f\) 和 \(e\) 边缘。按下列次序生成，输出 \(f,e,z\)，中间标签 \(Y\) 不输出，
\[
    d\widetilde p^+
     =d\widetilde p_f\,d\widetilde p_{e\mid f}\,
            d\gamma_{f,e}(y)\,d\beta_{f,y}(z),\qquad
    \widetilde I=\log\frac{d\gamma_{f,e}}{d\tau_f}(Y).              \tag{TSL27}
\]
\(\tau_f\) 是任意依 \(f\) 的比较概率。公共标签给定后两头独立的模型也有这一形式，先按边缘抽 \(e\)，再取公共标签的后验即可。两头的读法和标签空间都可以随底改变。给 \(R,B_0>0\)，有
\[
 \operatorname{ov}(p,\widetilde p)
   \le p\{I\le\log B_0\}
       +\widetilde p^+\{\widetilde I>\log R\}+\sqrt{R/B_0}.
                                                                    \tag{TSL28}
\]
确实，先扣掉候选的高密度比部分。余下次概率受
\(R\,\widetilde p_f\widetilde p_{e\mid f}\beta_f^\circ\) 支配，其中
\(\beta_f^\circ=\int\beta_{f,y}\,d\tau_f(y)\)。在 \(I>\log B_0\) 上，用重叠的几何平均上端，再用 \(p_{e,z\mid f}>B_0 p_{e\mid f}p_{z\mid f}\)，得余下重叠至多
\[
 \sqrt{R/B_0}\ E_p
 \sqrt{\frac{\widetilde p_f}{p_f}
            \frac{\widetilde p_{e\mid f}}{p_{e\mid f}}
            \frac{\beta_f^\circ}{p_{z\mid f}}}
 \ \le\ \sqrt{R/B_0}.
\]
最后一步给 \(f\) 用 Cauchy，再积 \(f\) 的亲和度。真中墙情形每格有严格正连续密度。一般标签也可用同一论证，按 \(p_{e,z\mid f}\) 与真条件积律的和取密度，另纳入比较律。候选三因子相对于各自真边缘的奇异部分对重叠无贡献。对条件积律为零处，去掉这些奇异部分后的候选乘积也为零。

在 \(0<hT\le c_{\eta/4}\) 下代 TSL25，取失率 \(\eta/4\) 的门槛 \(B_0=c_{\eta/4,r,s}Y_s^{1/2}(hT)^{-1/4}\)，令 \(R=(\eta/4)^2 B_0\)。则
\[
 \boxed{\quad
 \operatorname{TV}(p,\widetilde p)\le1-\eta
 \ \Longrightarrow\
 \widetilde p^+\!\left\{\widetilde I>
    \log\!\left[c'_{\eta,r,s}Y_s^{1/2}(hT)^{-1/4}\right]\right\}
          \ge\eta/2-o_*(1).
 \quad}                                                           \tag{TSL29}
\]
均匀比较给有限公共标签数的下端。取 \(\tau_f=\widetilde p^+(dy\mid f)\) 则得到候选信道自身信息密度的必要正尾。即使只用近似核重抽中墙，并把底与两端完全按真律抽取，TSL29 也适用，此时联合 TV 就是条件 TV 的真平均。取公共标签的结论不要求它自身就是 TSL20 的开积分分解。

## 7　两种带符号的单矩形近似

### 7.1　生成端对与中墙时的平均奇异值总和

仍用 TSL26 的 \(p\)。对任意候选概率 \(\widetilde p\)，给它自身的 \(f\) 后，在自身两边缘上作 \(e\) 到 \(z\) 的条件期望。令 \(D_f\) 为其奇异值总和，不是迹类则记 \(+\infty\)。此时也有
\[
 \boxed{\qquad
 \operatorname{ov}(p,\widetilde p)
      \le p\{I\le\log B_0\}
         +\sqrt{E_{\widetilde p_f}D_f/B_0}.
 \qquad}                                                         \tag{TSL30}
\]
直接在各底上使用条件期望的奇异展开。若 \(D_f<\infty\)，该算子是 Hilbert–Schmidt，故候选条件联合相对于自身两边缘积有密度 \(k_f(e,z)\)。确实，所得平方可积核在每个矩形上的积分都给出原联合。对实奇异系写
\[
  0\le k_f(e,z)=\sum_i \sigma_i b_i(e)c_i(z)
       \le u(e)v(z),\qquad
  u(e)^2=\sum_i\sigma_i b_i(e)^2,\quad v(z)^2=\sum_i\sigma_i c_i(z)^2 .
\]
两平方在相应边缘下的积分各为 \(D_f\)，级数右边几乎处处有限。故 \(u\,d\widetilde p_{e\mid f}\) 与 \(v\,d\widetilde p_{z\mid f}\) 的质量之积至多 \(D_f\)。在这一个底上归一，就可用 TSL28 的几何平均估计，将 \(R\) 换成 \(D_f\)。给共同底密度 \(p_f,\widetilde p_f\) 后，这一底的高分重叠至多 \(\sqrt{p_f\widetilde p_f D_f/B_0}\)。最后积 \(f\) 用 Cauchy。只需 \(D_f\) 可测，可取两边可数生成的递增有限分割，在有限分割的归一联合表上算奇异值总和，再取上确界。分割投影强收敛到恒等，迹范数按有限秩收缩配对取上确界，故此式也涵盖无穷值。没有跨底选奇异向量的要求。

因此在 \(0<hT\le c_{\eta/4}\) 下任何具有至少 \(\eta\) 重叠的候选，其 \(E_{\widetilde p_f}D_f\) 至少为 \(c_{\eta,r,s} Y_s^{1/2}(hT)^{-1/4}\)。奇异值逐个至多一，故此下端也适用于候选的平均普通秩，包括允许有限有符号乘积展开的非负候选。TSL30 对精确真律本身也适用。这里未推出只给本底后单通道必有同量级的近一奇异值。

### 7.2　在一只矩形上直接代换开积分

还可只给 \(f\) 选一个非负试核 \(\widetilde K_f(l,r')\)，其普通秩至多 \(R\)。允许使用有符号分离展开，要求每项同两边外权相乘后绝对可积，固定格上有界的分离因子就足够。令 \(W=\widetilde K_f/K_f\)，在 §5 的镜像位置使用反射后的同一规则。若 \(0\le W\le1\)，本节只需检查 \(E_P W\)。允许超出一时另设
\[
 v=E_P\min(1,W),\qquad M=E_{\widehat P}(W_+W_-)<\infty .           \tag{TSL31}
\]
\(W_\pm\) 分别指两只镜像矩形，不表示正负部。第二项可用两处 \(E_Q W_\pm^2\) 的几何平均上控。**仅在超出一时**，这个版本的第二项仍依赖外部。用 TSL21 的同一条件平方，得到
\[
 E_{\widehat P}\min(1,W_+W_-)
 \ \ge\ E_P[\min(1,W_+)\min(1,W_-)]-\Delta
 \ \ge\ v^2-\Delta .                                               \tag{TSL32}
\]
若 \(v^2>\Delta\)，按 \(W_+W_-\,d\widehat P/M\) 改权，给 \(a\) 的端口联合普通秩至多 \(R^2\)。这是把 TSL17 两条通道上的开积分同时替换后，先展开两个试核，再将两端各自积分的结果。在改权的 \(a\) 零集上任取积律即可。与 \(\widehat P\) 的整带重叠至少为 \((v^2-\Delta)/\max(1,M)\)，投到 \(a,G,H\) 只会增加重叠。按 TSL19 得
\[
 \boxed{\quad
     v\ge\eta,\quad M\le C_0
     \ \Longrightarrow\
     R\ge c_{\eta,C_0,r,s} Y_s^{1/2}(hT)^{-1/4}
       \qquad(0<hT\le c_{\eta,C_0}).
 \quad}                                                           \tag{TSL33}
\]
特别当 \(0\le\widetilde K_f\le K_f\)，\(M\le1\) 自动成立。此时只在本矩形的真实 \(f,e\) 上给出平均保留比例 \(E_P(\widetilde K_f/K_f)\) 即可。无须逐对保证相对误差，也无须两条通道各自另给一个近似。两项 TSL30、33 使用两种不同的归一，单看一个未带外权的开积分奇异值之和不能当作 TSL30。

**与相邻检验的差别。** [ET35、38–39、47、50](../physical-thermal203/README.md) 已有单臂换配费用、两条开条的一致相对秩检验及短时的高信息密度。TSL16 用归一条件期望的近一谱，TSL18–19 处理联合概率重叠，TSL24–33 只留一只真实矩形。这里的数量级同时计热权和时间。没有将 [DEN41](../physical-positive239/Dense.md) 的多时整圆账摊成逐带的信息。也没有把未归一的 \(S^j\) 在原 Haar 底上的奇异值当作 TSL14 的条件奇异值。

**为何仍要近一谱的独立证明。** 取 \(d\) 份独立公平位，每位经翻转率 \(1/4\) 的信道。单对联合矩阵是 \(\left(\begin{smallmatrix}3&1\\1&3\end{smallmatrix}\right)/8\)，在归一的条件期望上奇异值为 \(1,1/2\)。乘积后第二个奇异值仍为 \(1/2\)，信息密度却是 \(d\) 个独立有界量之和，均值为 \(d[(3/4)\log(3/2)+(1/4)\log(1/2)]>0\)，随 \(d\) 线性增长且相对集中。这说明只用高信息密度不能推出 TSL16。该正表仅检验这一推断。

## 8　使用 \(x,z\) 两轴的增强与筛选

### 8.1　三张真实半移缝

本节在 §1 同一合取上另用 [XZH1、11–12](../physical-shifts240/README.md) 已证的三个半移缝和 [THN9–11](../physical-thinning240/README.md) 的二维小球估计。单轴 TSL4–33 不需这些结果。在 \(x,z\) 各按本周的 \(1/M\) 做实际格平移，\(M\) 为预定相容二幂。写 \(U_g\) 为乘积群 \((\mathbb Z/M)^2\) 的作用，取
\[
 \alpha_2(v)=\min_{g\in\{(M/2,0),(0,M/2),(M/2,M/2)\}}
                \tfrac12\|(I-U_g)v\|,\qquad
 \pi(\alpha_2<1/2)\le Ce^{-cT}+o_*(1).                             \tag{TSL34}
\]
此处对应 XZH12 的 \(100,001,101\)，未用 \(010\)。最小值仍是 1-Lipschitz。将 TSL6 的 \(\alpha\) 换为 \(\alpha_2\) 得 \(\chi_2,F_2,\mathcal K_2\)。由 \((2a-1)^2\ge0\)，
\([4(a-1/4)]_0^1\le4a^2\)，故 \(\chi_2\le4\alpha_2^2\)。TSL7–8 的结论保持，常数可更换。

对 \(\chi_2(v)>0\) 仍有 \(p_v\le16c(v)\)。THN11 取 \(D=2,\ R=1/2\)，得
\[
 E_\pi[\alpha_2(w)^2\,1_{\{d(v,w)\le z,\ d(v,w)\le1/2\}}]
     \le M^{-1}+1024 z^2 p_v\qquad(z>0).                         \tag{TSL35}
\]
对 \(z>1/2\) 在 \(1/2\) 截断后放大右端。乘 \(b^2 z e^{-b^2z^2/2}dz\) 积分，零次与二次矩为 \(1,2/b^2\)。因此近球、远球分别给
\[
 \begin{split}
 E_\pi[\mathcal K_2(v,w)1_{d\le1/2}]&\le 4/M+8192 p_v/b^2,\\
 E_\pi[\mathcal K_2(v,w)1_{d>1/2}]&\le e^{-b^2/8}c(v)\le3c(v)/b^2,\\
 \|C_{F_2}\|_{\rm op}&\le 132000\,w_*/b^2.
 \end{split}                                                     \tag{TSL36}
\]
远球用 \(\max_{t\ge0}t e^{-t/8}=8/\mathrm e<3\)。按 TSL1 先给 \(M\ge b^2Y_{s,k}\)，最后一行是 \(4+8192\cdot16+3=131079\) 向上放宽后的 Schur 界。有限群余项仍按 \(1/M\) 计。

### 8.2　逐条替换

TSL12、15、18、24 中的
\[
          \frac{1000r\epsilon^{-4/s}}{bY_{s,k}}
       \quad\text{改为}\quad
          \frac{132000r\epsilon^{-4/s}}{b^2Y_{s,k}} .
\]
相应投影、条件均值及检验向量均用 \(F_2\) 重取。TSL13 的标记始终来自原 \(x\) 方向，第三张真片先取固定正距再靠拢，一切带内概率和反射都不变。代回原来的 \(b^2\)，得以下加强。各行可以分别选择正的常数，传限余量与前文相同。

* 对 \(0<hT\le c_\eta\theta\)，TSL16 与 TSL17 的内墙对都给
\[
 P^a\{r_\theta(a)\ge c_{\eta,r,s}Y_s\theta/(hT)\}
       \ge1-\eta-o_*(1).
                                                                  \tag{TSL37}
\]
* 对 \(0<hT\le c_\eta\)，TSL19 的全部目标都有
\[
          \operatorname{ov}\ge\eta\quad\Longrightarrow\quad
                R\ge c_{\eta,r,s}Y_s/(hT).                         \tag{TSL38}
\]
* 对 \(0<hT\le c_\eta\)，给 TSL20 的任意比较底 \(\rho_f\)，令
\[
      B_\eta^{(2)}=c_{\eta,r,s}\sqrt{Y_s/(hT)},\qquad
      P^\nu\{\ell\le\log B_\eta^{(2)}\}\le\eta+o_*(1).              \tag{TSL39}
\]
  因此 TSL26 的信息下端变为 \(\tfrac12\log Y_s+\tfrac12\log(1/(hT))-C_{\eta,r,s}\)。在 \(0<hT\le c_{\eta/4}\) 下，TSL28 用 \(B_0=B_{\eta/4}^{(2)}\)，TSL29 的信道门槛为 \((\eta/4)^2B_0\)，同样有 \(\eta/2-o_*(1)\) 的必要正尾。TSL30 用相同的 \(B_0\) 给平均奇异值总和至少 \((\eta/2)^2 B_0\)。TSL33 仍在 \(0<hT\le c_{\eta,C_0}\) 使用，按 TSL32 的保留份额代 TSL38，单只试核的普通秩至少为 \(c_{\eta,C_0,r,s}\sqrt{Y_s/(hT)}\)。

### 8.3　先筛选，再用新边缘算信息

可用单轴的 \(B_\eta^{(1)}=c_{\eta,r,s}Y_s^{1/2}(hT)^{-1/4}\) 或双轴的 \(B_\eta^{(2)}\)，以下记为 \(B_\eta\)，取相应的 \(0<hT\le c_\eta\)。令 \(p=P^\nu\) 在本矩形的 \((f,e,z)\) 上。考虑保留概率至少为 \(\xi>0\) 的任意筛选，其筛后联合 \(q\) 满足 \(q\le p/\xi\)。筛选可看完整原场和标签。更一般地直接给任一满足该支配的概率 \(q\)。重新计算
\[
 I_q=\log\frac{dq_{z\mid f,e}}{dq_{z\mid f}},\qquad
 q\{I_q\le\log B_\eta-u\}\le(\eta+o_*(1))/\xi+e^{-u}
               \qquad(u>0).                                      \tag{TSL40}
\]
确实，TSL20 允许取比较底 \(\rho_f=q_{z\mid f}\)，在筛后零底上任取延拓。于是 TSL25 或 TSL39 的原概率上端除以 \(\xi\) 即给 \(q\{\ell\le\log B_\eta\}\) 的界。又 \(I_q-\ell=\log(dq_{z\mid f,e}/dp_{z\mid f,e})\) 在 \(q\) 下几乎处处成立。具体地，对 \(q\) 下几乎每个 \(f,e\)，令 \(d_*=dq_{z\mid f,e}/dp_{z\mid f,e}\)，有
\[
     E_q[e^{-(I_q-\ell)}\mid f,e]
           =\int_{\{d_*>0\}} dp_{z\mid f,e}\le1.
\]
由 Markov 不等式给第二项。比值只需在筛后正质量处计算。TSL20 有给定 \(f\) 后的共同标签底，筛后也有共同底。把筛后条件密度按 \(q_{e\mid f}\) 平均得到 \(q_{z\mid f}\) 的密度，在其为零处几乎所有筛后条件密度也为零，故筛后联合相对于条件边缘积仍绝对连续。若要求给定的新失率，先选 \(\eta\) 为该失率乘 \(\xi\) 的小固定倍数，再选 \(u\)。TSL28 和 TSL30 属于概率不等式，可以直接用 \(q,I_q\) 及这个新门槛重作。筛后未假定反射正性或原来的中墙补全核保持不变。

## 9　复算范围

在本目录运行 `python3 -IB check.py --lean`。使用已有 NumPy、Lean 4.32.0 与 Mathlib 缓存。共核 840 次短臂支配及 Schur 界，2016 个两端掩码，6048 个真实条件谱窗，3024 个模和慢变量的错位开口。六点 Ising 空间圈逐项求和 786432 组三层构形，保留实际补弧，核对 3072 份条件链、21 份镜像事件、18 份同步开积分替换以及标签切断后 \(P\) 与 \(Q\) 的区别。另查 672 个带符号秩展开、576 个任意标签信道、29375 次有理幂和八个独立噪声乘积。单矩形进一步核 1440 个迹范数界、5760 个筛后重算界。双平移另核 260 个轨道小球、192 个协方差 Schur 界和 117 次混合轨道估计，保留有限群余项。混合轨道含两次单轴半移均能分辨、合在一起却完全不动的样本。最大浮点等式残差小于 \(2\times10^{-13}\)。

Lean 以警告作错，逐名核对 47 条有限和与标量引理，公理限标准三项。积分、条件核的可测性、谱与张量算子论证、原场几何和极限仍见正文。以上均为有限模型复核，没有四维生产采样，未证明或排除物理合取。
