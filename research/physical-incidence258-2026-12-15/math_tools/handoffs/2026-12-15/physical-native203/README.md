# 第 203 轮　单位速率的单片缺口与两侧电面力

2026-12-21，诺特路，式号 NG。接[本轮输入](../physical-slit203/INPUT.md)、[WN1、12–18、29–45](../physical-window202/README.md)、[QA2、58–65](../physical-quiet202/README.md)、[DAP32–38](../physical-aperture199/README.md)。

**单片的明确分支。** 在原场上只给时间零片的余段，带外所有边一律积分。对缺口内的真条件边缘跑原三球度量、单位系数的扩散。以下三项适用于这一只算子，未随试词改速。

* 有一项全静态检验。按真圆再抽下一张片，计算给定初片的热列方差和两侧电面力的条件协方差。前者的均值已是 \(O(T/N)\)。若用这项方差加权后，后者乘 \(\beta\) 的最大根仍是 \(O(1)\)，就有单片版 WN17、18、26。允许最大根的加权量增至 \(o(T^{1/3})\) 仍可让任意固定时长的缺口失配趋零，见 NG6–14。
* 若在宽 \(g\asymp T^{-1/3}\) 的单片缺口上，一次固定时长后热列仍有正的均方失配，则真条件电面力必须满足 NG22 的有符号和下端。若每个缺口的对角项有界，**相隔固定正物理距离的不同缺口**必须共同承担一项正下端。这里不同缺口只在分析中合用。每次实际演化只动一处。另有一组只用单片边缘的二阶导下端，其同一组场的加权散度却很小，见 NG27–28。
* **一般的逆向估计确实会失败。** §5–8 给出一条固定势的紧群链，电核就是 \(e^{\beta\,\Re(xy^{-1})}\)，正传递，归一化后的全作用 Hessian 一致有界。沿 \(N\) 与 \(\beta\) 的同一列，真圆有两个非消失热权，而单位速率单片扩散的首个非常数根乘 \(N\) 后为 \(\asymp\sqrt\beta\)。连替换为均方逼近的弱导数试词也不能恢复所需能量。这个例子没有四维 Wilson 磁面、点规投影和开窗消失，不能据此判定原场落在哪一支。

**另有一个对本轮通用的提高。** §10 在原场单片消失支上把谱计数与近同号时的标签指数提高到 \(h_*=A(4)-4A'_+(4)\)，严格高于 \(\lim T^{-1}\log X(T)\)。对 NG2 的硬标签仍要热列失配趋零。对 DR10 的完整四维窄竖段则可直接提高两张名单的条件信息与秩下端。首根交叉时不把右导数换成平均斜率。

原 \(SU(2)\) Wilson 的 NG6 所需上端、或 NG22 的相反方向，仍待证明。没有使用 PA2 或可辨变号。

## 1　原几何和单片算子

沿 WN §1 的四维各向同性基本表示 Wilson 原史，正向边取概率 Haar，反向取逆，面半迹每正面一次。保留实际时间键、全 Gauss 迹、整数重数、动量和通量、共同四体积减法、指定支撑相。单位 \(u_m=2^m u_0\)，周期 \((t,x,y,z)=(4,T,8,32)\)，\(N\) 为时间整周格数。每批固定有限物理菜单，充分晚原外盒及其中充分细的相容格，先读原二重限，再物理层 \(m\)，最后增管长 \(T\)。\(o_*(1)\) 逐固定菜单在前两种限消失。实际热转移只用真整步。位置取整均留余量。

普通 S1、标准空间热秩有界和普通正峰用 WN1 的共同提取。沿 \(t\) 首根归一的正传递为 \(S\)，实本征列 \(\phi_i\)，根 \(z_i\)。用 \(K_j=\operatorname{Tr}S^j,\ K=K_N,\ R=K_{N/2}/K,\ p_i=z_i^N/K,\ X(T)=1/\sum p_i^2\)。有 \(\gamma T\le \log K\le CT,\ \log R\le CT,\ \log(X(T)/K)\ge cT-C\)，末式用 QA63–64。

原圆律为 \({\bf P}\)，初片 \(U\) 的边缘为 \(\pi\)，\(Y\) 为真下一格的空间片。置
\[
 \begin{split}
 d_N(u)^2&=S^N(u,u),\qquad d\pi(u)=d_N(u)^2\,du/K,\\
 F_i(u)&=z_i^{N/2}\phi_i(u)/d_N(u),\quad
 \langle F(u),F(v)\rangle = S^N(u,v)/(d_N(u)d_N(v)),\\
 |F|&=1,\quad E_\pi F\otimes F=\operatorname{diag}(p),\qquad
 d_1:=E\|F(U)-F(Y)\|^2\le12(K_{N-1}/K-1)\le C T/N .
 \end{split}                                                        \tag{NG1}
\]
末行是 DAP35–36。各 \(L^2\) 内积默认包含输出列的求和。求导可先用有限列再取限。完整列也是光滑 Hilbert 值函数，按半圆核 \(S^{N/2}(u,\cdot)/d_N(u)\) 的等距实现直接可见。

在 \(U\) 的 \(x\) 方向删正宽 \(g\) 的一处，绕满 \(y,z\)，跨口边归缺口 \(G\)，余片为 \(A\)。给定 \(A=a\)，用 \(\pi_a=\pi(dG\mid a)\)。本文只用
\[
    H_G=\frac N\beta d_G^*d_G,\qquad
    P_s^G=e^{-sH_G},\qquad
    \langle f,H_G f\rangle=\frac N\beta E_\pi\|d_G f\|^2.              \tag{NG2}
\]
算子为各 \(\pi_a\) 上的直积分。\(d_G^*\) 按 \(\pi\) 或逐纤维按 \(\pi_a\) 完全相同。条件外仅给 \(A\)，相邻整片和所有真时间键都未冻结。每个三球半径一，系数矩阵为单位阵。此处 \(s\) 对应 \(sN\) 的裸辅助时长，即按整周平方归一为 \(s/N\)。没有把它当作物理转移长度或全场固定正的平方归一时长。固定格为光滑严格正密度，紧椭圆纤维可作谱分解。下文只数保持外露边不动的点规不变量中的根。

## 2　只用真圆的静态充分条件

令 \(W\) 为原圆面半迹之和。对初片空间边，将正、负时间方向各自相邻电面的半迹和取梯度，记为 \(B_+,B_-\)。两项均按初片的同一切向标架。令
\[
 B=B_++B_-,\quad \bar B=E[B\mid U],\quad
 C(U)=\beta\operatorname{Cov}(B\mid U),\quad
 Z=E[F(Y)\mid U],\quad
 h(U)=1-\|Z\|^2 .
                                                                    \tag{NG3}
\]
给 \(U\) 后 \(Y\) 的真核为 \(S(U,Y)S^{N-1}(Y,U)/d_N(U)^2\)，需要 \(B\) 时两侧按真后验补键。若给同一 \(U\) 后独立抽 \(Y,Y'\)，则 \(h=1-E[\langle F(Y),F(Y')\rangle\mid U]\)，可只用 NG1 的标量核。由条件投影
\[
 E\|F-Z\|^2+E h=d_1,\qquad
 dZ=\beta\,\operatorname{Cov}(F(Y), B\mid U).                        \tag{NG4}
\]
第二式直接微分真条件密度。磁力是已给初片的函数，在居中后消去。只用 \(B_+\) 会漏掉补弧得分。对任一输出实方向先把协方差与一个单位输入切向配对，用条件 Cauchy，再按输出正交基平方求和，得到
\[
 \beta^{-1}\|dZ\|_{\rm HS}^2\le h\,\|C\|_{\rm op},\quad
 C=\beta^{-1}\nabla^2\log\pi-E[\nabla_U^2 W\mid U].                 \tag{NG5}
\]
\(\log\pi\) 指对积 Haar 的对数密度。每根边在六个面内，每个面同边测地二阶导和异边混合二阶导的块范数都至多一，故末项算子范数至多 24。常数与边数无关。

以下静态量只读原积分。上端可用 NG5 的正曲率部分加 24 替代 \(\|C\|_{\rm op}\)。
\[
             \mathcal B=\frac NT E_\pi[h\|C\|_{\rm op}] .
                                                                    \tag{NG6}
\]
若保留 \(h\) 的原质量而未除以 \(T/N\)，会弱一个格步量级。由平移等变性，完整热列的每个 \(x\) 边栏总导数平方期望相同。对只删一处，令 \(a_G\) 为含口边的栏数除以全周栏数，可取 \(a_G\le(g+O(N^{-1}))/T\)。于是
\[
  \langle Z,H_G Z\rangle\le T a_G\,\mathcal B,\qquad
  D_s(G):=E\|F(U_s)-F(U)\|^2
       =2\langle F,(1-P_s^G)F\rangle
       \le 4d_1+4sT a_G\,\mathcal B .                             \tag{NG7}
\]
\(U_s\) 是按 NG2 从真初片启动的终片。后一式在 \(1-P_s^G\) 的平方根范数下插入 \(Z\)，再用 \(1-e^{-x}\le x\)。平移只在未给余片前使用。

### 2.1　把能量和标签结论落到一张片上

本节另假定在每个长轴首分量上所有固定开窗均无信号，正是 QA2 的单片条件。只用普通 S1 时不直接代入本节。令 \(r\) 为长轴首簇数，\(g\ge D T^{-1/3}\) 且 \(D\) 固定充分大，\(g\le T/2\)。对正算子 \(C_a=E[Z\otimes Z\mid A=a]\) 令 \(s_n\) 表前 \(n\) 个根之和。由 QA58–61 或 WN15 的单片证明
\[
 E(1-\operatorname{Tr}C_A)=E h,\qquad
 E s_n(C_A)\le \sqrt{rn/X(T)}+Ce^{-cT}+o_*(1).                    \tag{NG8}
\]
具体可先将任意依赖 \(a\) 的秩 \(n\) 投影作用在 \(Z\) 上，再换为 \(F\)，费用至多 \(2\sqrt{d_1}\)。将片移至预定正小量 \(d\le e^{-2T}/T\)，再付 \(C\sqrt{dT}+o_*(1)\)。用 QA2 的至多 \(r\) 项乘积混合，各项对移后列的二阶矩之和为 \(\operatorname{diag}(p)\)，取各自前 \(n\) 个方向的共同张成空间。故捕获量至多前 \(rn\) 个 \(p_i\) 之和，Cauchy 给 NG8。这里没有用极薄带消失或随 \(T\) 一致的真实时间移片速度。

令 \(D_A(t)\) 数 NG2 纤维上 \([0,t]\) 的根，含常数。低窗投影作用在全部标量 \(Z_i\) 上时，右 Gram 捕获量至多 \(s_n(C_A)\) 若 \(D_A(t)\le n\)。窗外用总能量除以 \(t\)，得
\[
 \Pr\{D_A(t)\le n\}\le \sqrt{rn/X(T)}
                +T a_G\,\mathcal B/t+Ce^{-cT}+o_*(1).             \tag{NG9}
\]
对任一事前选定的 \(b_T\ge1\)，若固定 \(T\) 的内限和层限上包有 \(\mathcal B\le b_T\)，任意固定失率 \(\eta>0\)，在至少 \(1-\eta-o_*(1)\) 的余片上，
\[
  D_A(C_\eta g b_T)>\lfloor c_\eta X(T)/r\rfloor,\qquad
  \operatorname{Tr} e^{-[c'_\eta T/(g b_T)]H_G}
                    \ge K e^{c'T}.                              \tag{NG10}
\]
第二式用 \(\log(X(T)/K)\ge cT-C\) 和足够小的 \(c'_\eta\)。各常数不依赖细格。若 \(g b_T\to0\)，还可取 \(t=\sqrt{g b_T}\)，\(n=\lfloor X(T)/T\rfloor\)，失率趋零。

以下也能测一个稀有函数。改用 \(L^2(\pi(dv))\) 中 \(F(U)(v)=\sqrt{w(U,v)}\)，其中 \(w\) 是对径片对对积底的密度比。\(Z_v\) 取同一个等距像。置 \(d_a(v)=E[w(U,v)\mid A=a]\)。由 DAP8、QA2，真对径片对满足
\[
 \Pr\{\log(w/d_A)<\log K-2b\}
       \le e^{-b/2}+r e^{-b}+C e^{-cT}+o_*(1).                   \tag{NG11}
\]
在每个给定 \(a\) 上，\(d_a>e^b\) 的 \(\pi\) 质量至多 \(e^{-b}\)，混合的每份第二边缘都不超过 \(\pi\)。取 \(b=\sqrt T\)，定义
\[
  H_{a,v}=(Z_v-e^{(\log K-3b)/2}\sqrt{d_a(v)})_+,
  \qquad H_{a,v}:=0\quad\text{若 }E[Z_v^2\mid a]>2d_a(v).        \tag{NG12}
\]
正部弱导数收缩，删去条件在纤维上固定。由 Markov，支撑质量至多 \(2e^{-\log K+3b}\)。按 \(a,v\) 的边缘积平均，所留平方质量至少 \(1-3e^{-b/2}-r e^{-b}-Ce^{-cT}-6\sqrt{d_1}-o_*(1)\)。确实先用 \(F\) 截幅，在 NG11 好集上只损失至多 \(2e^{-b/2}\) 的平方比例。再用 \(x\mapsto(\sqrt{x}-c)_+^2\) 一阶 Lipschitz 和 \(\int|Z_v^2-w|\le2\sqrt{d_1}\) 换列，删去费用至多是后一积分的两倍。总能量至多 NG7 的上端。故典型余片上至少一份 \(H_{a,v}\) 非零且 Rayleigh 商 \(\le C_\eta g b_T\)。若 \(\alpha_a\operatorname{Ent}_{\pi_a}(f^2)\le\langle f,H_G f\rangle\) 对所有条件点规不变试词成立，则由支撑上的相对熵下端得到
\[
                         \alpha_a\le C_\eta g b_T/T .            \tag{NG13}
\]

WN29、39 的标签 \(I=I(U)\) 也能只按单片消失选。构造中 WN32–33 对 \(F\) 使用 NG8 的投影估计，WN40–42 不用带宽。预定至多 \(e^{\theta T}\) 个缺口和同等数量的滞后试验，取小的固定 \(\theta>0\)。可选同一张标签表，\(M=\lfloor e^{\theta T}\rfloor\)，各试验满足
\[
 \begin{split}
  E\operatorname{TV}({\cal L}(I\mid A),\operatorname{Unif}_M)
       &\le e^{-\theta T}+o_*(1),\\
  \Pr\{I(U_s)\ne I(U)\}
       &\le 2\sqrt{D_s(G)}+e^{-\theta T}+o_*(1).
 \end{split}                                                     \tag{NG14}
\]
故 \(s g b_T=o(1)\) 时真同号率趋一。给同一余片的独立补全则趋零。若还要可求导的不交代表，将 WN31–37 的 \(B\) 换成 \(Z\)，NG4 给均方逼近，NG5–6 给总费用 \(\beta^{-1}E\sum_i\|dh_i\|^2\le C T b_T/(\varepsilon N)\)。这是单片构造。选择表时用全部试验的并集，不按更新结果重选表。


## 3　逆向用许多缺口，每次仍只演化一处

这部分不用开窗消失。只用 NG1 和原面作用。固定 \(s>0\)，取 \(g\asymp T^{-1/3}\)。在全周等距预定 \(q\asymp T/g\) 个互不相交的同宽缺口 \(G_i\)，例如取 \(q=\lfloor T/(3g)\rfloor\)，格取整后各口间有正余量。可以先选基准口，再取整数平移。\(F\) 允许投到任何共同的固定输出子空间。需要平移等变时保留完整重根空间。记 \(H_i=H_{G_i}\)，\(d_i\) 为口内梯度，\(d_1\) 在 NG1 及费用公式中仍表示那里的标量损失，下文将它写成 \(d_{\rm step}\) 以免混淆。设
\[
 \begin{split}
 \tau=sN/\beta,\quad u_i&=(1+sH_i)^{-1}F,\qquad
 J_i=\sqrt\tau\,d_i u_i,\qquad
 \eta_i=\langle F,F-u_i\rangle,\quad \bar\eta=q^{-1}\sum_i\eta_i,\\
 \delta_\pi J_i&=(F-u_i)/\sqrt\tau,\qquad
 \|F-u_i\|_2^2+\|J_i\|_2^2=\eta_i\le1,\qquad
 2\eta_i\le D_s(G_i)\le4\eta_i .
 \end{split}                                                       \tag{NG15}
\]
\(J_i\) 的其余槽延零，\(\delta\) 是相应测度的微分伴随。末式与对应列同时使用，来自 \(x/(1+x)\le1-e^{-x}\le 2x/(1+x)\)。\(u_i\) 也是在 NG2 中取均值为 \(s\) 的独立指数时刻所得的条件均值。没有用指数时刻替换最终检验。固定格的光滑性可先对有限列处理，逐余片求解带单位质量项的紧椭圆方程。系数随余片光滑，作差商后逆算子的 \(L^2\) 范数至多一，再用椭圆正则逐阶微分即可。下列涉及二阶导的必要条件只须有限列。

将各 \(J_i\) 拉回真圆，仍只在初片的第 \(i\) 个口有活动槽。定义矩阵
\[
 \begin{split}
  L_i&=(B-\bar B)\mathbin{\lrcorner} J_i,\\
  M_{ij}&=\beta E_{\bf P}\langle L_i,L_j\rangle
     =E_\pi\sum_\ell C(U)(J_i^\ell,J_j^\ell).
 \end{split}                                                       \tag{NG16}
\]
\(\ell\) 遍历输出列，收缩只在切向槽。\(M\) 为正半定 Gram，不要求逐项非负。由条件期望和分部积分
\[
 \delta_{\bf P}J_i=\delta_\pi J_i-\beta L_i,\qquad
 E\langle\delta_{\bf P}J_i,F(U)-F(Y)\rangle=\eta_i/\sqrt\tau .
                                                                    \tag{NG17}
\]
在四维底上 \(Y\) 的边与 \(U\) 不交，故与 \(F(Y)\) 的配对严格为零。在给定 \(U\) 后，右式的两部分散度按第一式正交。先把所有口相加，再用一次 Cauchy，得
\[
 \boxed{\quad
  \bar\eta^2\le d_{\rm step}
        \left(\bar\eta+\frac{sN}{q^2}\sum_{i,j} M_{ij}\right).
 \quad}                                                            \tag{NG18}
\]
对任意有限列，右端可直接取 NG1 的完整损失。关键是所有缺口共用**同一份** \(F(U)-F(Y)\)，以及同一底上的有符号和。逐口各作一次 Cauchy 会丢掉 \(q\) 倍。

若完整列的 \(D_s\) 在某条共同提取上有正的下端，所有平移口都相同。可令
\[
 {\cal I}=\{k:-N\log z_k\le 2\log R+T\},\qquad
  \# {\cal I}\le K R^2 e^{T/2},\qquad
  \sum_{k\notin{\cal I}}p_k\le e^{-T/2}.                           \tag{NG19}
\]
用 \(E_p z_k^{-N/2}=R\) 和逐个热权求和。舍去的 \(\eta\) 至多末项。以下所有逆向结论都可只在这组事前热列上作。对固定 \(T\)，需要的列数上端与细化无关。

### 3.1　同一口内能否用给定余片后的固定方向解释

先给出一条没有试词的原场上端。任给余片 \(A_i=a\)，在第 \(i\) 口各三球上取固定左不变标架中的任意单位向量 \(v=v(a)\)。它可依赖全部余片。置 \(X=\sqrt\beta\,vW\)。沿此向量同时走测地线，体积不变，\(|\nabla^2 W(v,v)|\le24\)。用带符号的位移 \(t/\sqrt\beta\)，积分后的分子与原配分相同。Taylor 下端给
\[
 E[e^{tX}\mid A_i=a]\le e^{12t^2},\qquad
 E[e^{C(U)(v,v)/192}\mid A_i=a]\le 5/3,\qquad
 E[C_{G_i G_i}(U)\mid A_i=a]\preceq24 I .                         \tag{NG20}
\]
第二式因 \(C(U)(v,v)=\operatorname{Var}(X\mid U)\)，用 Jensen 及 \(2e^{-x^2/48}\) 双侧尾积分。第三式可直接对第一式在零作二阶比较。这里的 \(X\) 含磁力，它在给 \(U\) 后的方差中才消失。三式无须知道最坏余片的配分下端。

写 \(\mathscr J_i=\sum_\ell J_i^\ell\otimes J_i^\ell\)。若给余片后有固定方向 \(v_k(a)\) 与非负权 \(w_k(U)\) 使 \(\mathscr J_i\preceq\sum_k w_k v_k\otimes v_k\)，则
\[
 M_{ii}\le192\sum_k E_{A_i}
  \left[\operatorname{Ent}_{\pi_{A_i}}(w_k)
                     +\log(5/3)\,E_{\pi_{A_i}} w_k\right].        \tag{NG21}
\]
对 \(w_k\) 归一作熵不等式即可，零质量项取零。若有仅依赖 \(a\) 的正矩阵 \(D(a)\succeq\mathscr J_i\)，还可用 \(24 E\operatorname{Tr}D\)。两种条件都允许按余片转向。只知 \(E\operatorname{Tr}\mathscr J_i\le1\) 时不能自行代入 \(D=E[\mathscr J_i\mid A_i]\)。这正是高维或极稀有方向可能逃逸的位置。

### 3.2　必须看到多远的条件力相关

若在上述列上 \(\bar\eta\ge\eta_0>0\)，由 NG1、18，充分大固定 \(T\) 的后段有
\[
             \boxed{\quad
                  \frac{T}{q^2}\sum_{i,j} M_{ij}\ge c_{\eta_0}/s .
             \quad}                                                \tag{NG22}
\]
设 \(A_*=\max_i M_{ii}\)，用 \(|M_{ij}|\le(M_{ii}+M_{jj})/2\)，还可把 \(A_*\) 改成平均对角。以两口的最短物理距离计，每口至多 \(C(1+d/g)\) 个口在距离 \(d\) 内，含自身。故对任意固定 \(d>0\)
\[
 \frac{T}{q^2}\sum_{\operatorname{dist}(G_i,G_j)>d}M_{ij}
           \ge c_{\eta_0}/s-C A_*(d+g).                           \tag{NG23}
\]
若对角保持有界，取充分小而固定的 \(d\) 即得正下端。若全部贡献都来自宽 \(O(g)\) 的邻域，则平均对角至少为 \(c/(sg)\)。NG20 排除了靠每个余片下事先给定的单一单位方向无代价地获得这一发散。若用 NG21 的方向表，条件熵或总重量也要相应发散。

逆用时，只要 \(A_*\) 有界，且每个固定 \(d>0\) 的左端上包非正，就可推出 \(D_s(G)\to0\)。更强而不依赖热列的充分检验为，对 \(C_{ij}\) 的真实条件协方差块取
\[
        g\,\max_i\sum_j
        \operatorname*{ess\,sup}_{U}\|C_{ij}(U)\|_{\rm op}=o(1).
                                                                    \tag{NG24}
\]
此时由 NG15、16，\(Tq^{-2}\sum M_{ij}=o(1)\)。NG24 收费于最坏构型，NG23 只按真底收费。用完整列或 NG19 后换回完整列皆可接 NG14。反过来，若典型余片的 \(D_A(t)\) 在某固定 \(t>0\) 上远小于 \(X(T)\)，则也能进入 NG22。确实把 NG8 用在 \(F\) 上，若 \(\Pr\{D_A(t)\le n\}\ge\epsilon>0\)，则
\[
 D_s(G)\ge 2(1-e^{-st})
            \big(\epsilon-\sqrt{rn/X(T)}-C e^{-cT}-o_*(1)\big).    \tag{NG25}
\]
此处才需要开窗消失。若已测得热列失配，NG22–24 自身只用原圆。

## 4　同一批场的散度与二阶导

NG23 还能改为弱导数检验。对两处距离至少 \(d>0\) 的缺口，充分细格没有同时含两口活动边的面。不同三球上的联络可交换。先在真圆分部，再按 NG17 正交分解，得
\[
  \beta M_{ij}
   = E_\pi \sum_{\ell}\sum_{a\in G_i,\ b\in G_j}
             (\nabla_b J_i^\ell)_a\,(\nabla_a J_j^\ell)_b
             -\langle\delta_\pi J_i,\delta_\pi J_j\rangle .
                                                                    \tag{NG26}
\]
\(a,b\) 含正交切向标号。确实将 \(\delta_{\bf P}J_i\) 移至另一项，交换异球微分与伴随，额外项是 \(-\beta\nabla_{ab}^2 W=0\)，再把 \(b\) 微分移回。NG15 使最后一项的绝对值至多 \(\beta/(sN)\)。在 NG23 的归一下全部这些项只费 \(T/(sN)\)。所以若对角有界但仍有失配，远处的两向导数必须有正的有符号配对。任意一个方向只读本口邻域都会使相应乘积为零。一般 \(u_i\) 在解条件问题时用到了整个余片。

无须先控制对角。令 \(J=\sum_i J_i\)，视作只动 \(U\) 的向量值切场。由 NG15、17 及真圆分部公式
\[
 \begin{split}
 E\|J\|^2&\le q,\qquad
 E\|\delta_\pi J\|^2\le \beta q^2/(sN),\\
 \frac{\beta q^2\bar\eta^2}{sN d_{\rm step}}&\le E\|\delta_{\bf P}J\|^2\\
   &= E\sum_{\ell,a,b}(\nabla_b J^\ell)_a(\nabla_a J^\ell)_b
      +E\sum_\ell(2I-\beta\nabla_U^2 W)(J^\ell,J^\ell)\\
   &\le E\|\nabla_U J\|_{\rm HS}^2+(2+24\beta)q .
 \end{split}                                                       \tag{NG27}
\]
中间等式与 NG26 同样分部。同球交换多出单位三球的 Ricci \(2I\)。\(J\) 一般不是整个片上的梯度，故交叉项只在最后一步才换成平方上端。若 \(d_{\rm step}=0\)，NG17 已迫使 \(\bar\eta=0\)。

在 NG22 的失配支上，原史 \(\beta\to\infty\)，因 \(g\to0\)，末项相对主下端可吸收。于是
\[
 \frac{E\|\nabla_U J\|_{\rm HS}^2}{\beta}
       \ge c_{\eta_0}\frac{q^2}{sT},\qquad
 \frac{E\|\delta_\pi J\|^2}{E\|\nabla_U J\|_{\rm HS}^2}
       \le C_{\eta_0}\frac{T}{N},\qquad
 \frac{E\|\nabla_U J\|_{\rm HS}^2}{\beta E\|J\|^2}
       \ge \frac{c'_{\eta_0}}{sg}.                              \tag{NG28}
\]
以上三量都在一张真实空间片上，涉及的 \(J_i\) 均由 NG2 的单位速率解给定。若只知道原四维作用的 Hessian 是 \(O(\beta)\)，NG27 中 \(\delta_{\bf P}\) 不能改为 \(\delta_\pi\)。下一例定量说明这种问题。


## 5　紧群反查的构造

以下换模型，局部记号从本节起重置。考察一条时间链，每层只有一个单位四元数 \(X\in S^3\)，用概率 Haar。取固定单位向量 \(e\)，\(z=X\cdot e\)。记 \(\Re\) 为半迹。取一个固定光滑的偶函数 \(V\)，传递为
\[
  L_\beta(X,Y)=\exp\{\beta[V(z)/2+X\cdot Y+V(Y\cdot e)/2]\},
     \qquad X\cdot Y=\Re(XY^{-1}).                               \tag{NG29}
\]
逐点严格正，展开指数为张量幂 Gram 得算子半正定。作用只含邻时电核及固定单点势，全作用的负对数 Hessian 除以 \(\beta\) 后的算子范数对周长与 \(\beta\) 一致有界。下面证明可以取 \(N\asymp e^{\Gamma\beta}/\beta\)，使首根归一后 \(K_N\to1+e^{-2}\)，但真圆单片上的 \(N\beta^{-1}d^*d\) 的首个非常数根趋于无穷。这里没有冻结任何一部分坐标。

### 5.1　确定一只与 \(\beta\) 无关的势

用
\[
 b=\tfrac1{10},\quad k=\tfrac1{20},\quad c(u)=\sqrt{1-u^2},
 \quad r=1/c(b),\quad \alpha=r-1+k b^2,\quad
 f_0(u)=bu+\tfrac\alpha2 u^2-\tfrac k4 u^4 .
                                                                    \tag{NG30}
\]
\(f_0'>0\) 在 \([-1,1]\) 一致有正下端，\(1<r<1.006\)。给 \(0\le z\le1\)，令
\[
 g(z)=\max_{-1\le v\le1}
             \{f_0(v)+zv+c(z)c(v)\},\qquad T_0(z)=\arg\max_v .
                                                                    \tag{NG31}
\]
在整球上等价于最大化 \(f_0(Y\cdot e)+X\cdot Y\)。对 \(z<1\)，负半轴上严格递增，正半轴上的二阶导 \(\alpha-3kv^2-c(z)/c(v)^3\) 严格递减，一阶导从正变负，唯一极大点非退化。最优横向与 \(X\) 同向，横截面的两个曲率也严格为负。在 \(z=1\) 唯一极大点为 \(e\)，切 Hessian 是 \(-(1+f_0'(1))I\)。因此球上的非退化一致，且结论延至略负的 \(z\)。用一阶式可核对
\[
 \begin{split}
 T_0(0)=b,\qquad T_0(z)>z\ (0\le z<1),\qquad T_0'(z)>0\ (0\le z<1),\\
 g'(0)=b,\quad g'(z)=T_0(z)-z c(T_0(z))/c(z)>0\ (0\le z<1),\\
 \lim_{z\uparrow1}\frac{1-T_0(z)}{1-z}
                    =(1+f_0'(1))^{-2}<1 .
 \end{split}                                                       \tag{NG32}
\]
例如在 \(v=z\) 时一阶导为 \(f_0'(z)\)，而在根处对 \(z\) 的混合导为 \(1+zv/[c(z)c(v)]\)。靠近一时把 \(c(z)v=c(v)(z+f_0'(v))\) 平方，隐函数定理给端点光滑性。代回也给 \(g\) 光滑。由紧性，有固定 \(\rho<1\) 使 \(1-T_0(z)\le\rho(1-z)\)。

直接用 \(V(z)=f_0(|z|)-g(|z|)\) 已是 \(C^2\)。为让势光滑，选固定偶的光滑截断 \(\chi\)，在 \([-1/2,1/2]\) 为一，在 \([-1,1]\) 外为零。取足够小且固定的 \(\epsilon>0\)，在零附近改成
\[
 f(z)=f_0(z)+\tfrac12\chi(z/\epsilon)
     [g(z)-g(-z)-f_0(z)+f_0(-z)],\qquad V(z)=f(|z|)-g(|z|).
                                                                    \tag{NG33}
\]
支撑外 \(f=f_0\)。方括号是 \(O(z^3)\)，故改动的 \(C^2\) 范数为 \(O(\epsilon)\)。保留 \(f'>0\)，且 NG31 的正支及其向负侧的一小段完全不变，因极大点在 \(v>b/2\)，与修改处有一致的严格高度差。现在 \(V\) 在零附近是两个光滑函数的偶部之差。还有
\[
              V(z)\le -1-c_0(1-|z|)\qquad (c_0>0).              \tag{NG34}
\]
确实在 NG31 取 \(Y=X\) 给 \(-1\)，非极点时严格，由 \(g'(1)=f_0'(1)/(1+f_0'(1))\) 得线性余量。以后 \(c,C\) 作常数时与函数 \(c(u)\) 分开。

### 5.2　异号两点的极大位置

若 \(X\cdot e=u\ge0,\ Y\cdot e=-v\le0\)，横向角按最有利值取。需比较
\[
 H(u,v)=f(u)+f(v)-uv+c(u)c(v),\qquad H_*=f(b)+c(b)=g(0).
\]
在 \([0,1]^2\) 上
\[
 H_*-H(u,v)\ \ge\ c[(u+v-b)^2+(uv)^2].
                                                                    \tag{NG35}
\]
等号的零点仅 \((0,b),(b,0)\)，两处一阶导为零、二阶负定。下面直接验算。先用未改的 \(f_0\)，记 \(p=u+v,\ w=uv,\ h=p-b,\ D=c(u)c(v)\)。有
\[
 \begin{split}
 r^2(1+w-bp)^2-D^2&=r^2(h-bw)^2,\qquad
 D\le r(1+w-bp)-\frac{(h-bw)^2}{2(1+w)},\\
 H-H_*&\le -\tfrac14(h-bw)^2+\tfrac{r-1}2 h^2
       -\tfrac k4(p^2-b^2)^2+k(p^2-b^2)w-\tfrac k2 w^2\\
 &\le -0.247h^2-0.0275w^2+0.155|h|w
        \le -(h^2+w^2)/500 .
 \end{split}                                                       \tag{NG36}
\]
首行不等式是 \(c(p/(1+w))\) 在 \(b\) 的二阶上端，因 \(c''\le-1\)。第二行用 \(1+w\le2\)，第三行只用 \(p+b\le2.1\)。末步可配方。NG33 的修改近 \((0,b)\) 只改 \(O(u^3)\)，另一点同理，余集上用严格余量。两点处 \((h,w)\) 对 \((u,v)\) 的 Jacobian 可逆。这就证明 NG35。对同号点的总最大值是 \(1+2f(1)\)，只在两同极位置达到。定义
\[
                     \Gamma=1+2f(1)-H_*>0 .                     \tag{NG37}
\]

## 6　首根比较必须同时控制稀有点

设首根为 \(\lambda\)，相应严格正本征列为 \(\psi\)。可由紧自伴算子的 Rayleigh 极值取绝对值，再用逐点严格正性得正且简单。令
\[
 m(X)=e^{\beta f(z)}+e^{\beta f(-z)},\quad
 p(X)=\int e^{\beta X\cdot Y}m(Y)\,dY,\quad
 P(X,dY)=e^{\beta X\cdot Y}m(Y)dY/p(X).
\]
\(P\) 只是用于证明的核。真实首根变换用 \(m_*=e^{\beta V/2}\psi\)，满足
\[
 \lambda m_*=e^{\beta V}\int e^{\beta X\cdot Y}m_*(Y)dY,\qquad
        \lambda\asymp\beta^{-3/2},\qquad m_*\asymp m              \tag{NG38}
\]
后两式需适当选择 \(\psi\) 的正归一。所有比较常数在整个球上一致，包括异号过渡点。下面证明。

### 6.1　一致的单步估计

写 \(z_0=|z|,\ d(X)=1-z_0\)。存在严格正 Lipschitz 函数 \(a\) 使
\[
 \begin{split}
  Q_\beta(X):=e^{\beta V(z)}p(X)/m(X)
   &=\beta^{-3/2}(a(z_0)+O(\beta^{-1/2})),\\
  E_{P(X,\cdot)}\big(|Y\cdot e|-T_0(z_0)\big)^2&\le C/\beta,\\
  E_{P(X,\cdot)}d(Y)&\le\rho_1 d(X)+C/\beta
                        \quad(\rho<\rho_1<1).
 \end{split}                                                       \tag{NG39}
\]
后两行在给 \(P\) 乘任一固定的、上下有界且有正下端的函数再逐行归一后仍成立，常数可变，\(\rho_1\) 可预定。该批核对 Haar 的逐点密度都至多 \(C\beta^{3/2}\)。

证明时可先设 \(z\ge0\)。在 \(m(Y)\) 的正支上，NG31–32 给唯一非退化极大点和一致邻域外的严格余量。局部球坐标中指数减去最大值后为 \(-y^t B y/2+O(|y|^3)\)，\(B\succeq cI\)，余项及体积密度有一致界。缩放 \(\sqrt\beta\,y\)，在小邻域内用 \(C\beta |y|^3 e^{-c\beta|y|^2}\) 控制指数误差，得到首因子 \(\beta^{-3/2}a(z)\)、相对误差 \(O(\beta^{-1/2})\) 及到极大点的二次距离均值 \(O(1/\beta)\)。\(a\) 是局部 Haar 密度乘 \((2\pi)^{3/2}/\sqrt{\det B}\)，沿 \(z\) 光滑，端点可由旋转对称的光滑球函数在极点取偶展开。

在 \(z\) 与零分开时，负支指数严格较低。把负支最优点翻成正的 \(Y\cdot e\) 或只换 \(f\) 的符号，即得严格余量。近零时两支的极大值为 \(g(z),g(-z)\)，差至少 \(c z\)，按 NG33 恰等于 \(f(z)-f(-z)\) 的邻域可预先固定。权比乘上两首因子的差只多 \(O(z e^{-c\beta z})\)。两极大点的绝对高度相差 \(O(z)\)。故 NG39 前两行成立。第三行在主极大点附近用
\[
 d(Y)=\tfrac12\min_{\sigma=\pm1}|Y-\sigma e|^2
 \le(1+\delta)(1-T_0(z_0))+C_\delta |Y-Y_{\rm max}|^2 .
\]
若来自另一支且 \(z\) 近零，右侧还需 \(O(z)\)，其权重至多 \(C e^{-c\beta z}\)。取 \((1+\delta)\rho<\rho_1\)。上述单步集中与余量估计在有界改权后仍可逐项使用。密度上端用最大被积函数除以对应的积分下端。

### 6.2　首根列上一致的相对误差

在 \([0,1]\) 定义
\[
  A(t)=\prod_{j=0}^{\infty}\frac{a(T_0^j(t))}{a(1)},\qquad
           a(t)A(T_0(t))=a(1)A(t).
\]
这是固定的严格正 Lipschitz 函数。对数级数由 \(1-T_0^j(t)\le\rho^j\) 一致收敛。由 NG32 和端点光滑性，在一的某个邻域有 \(T_0'\le\rho'<1\)。固定有限次后所有轨道都在此邻域，故各次迭代的 Lipschitz 常数可加。以下在球上取 \(A=A(|z|)\)，\(P_A\) 为按 \(A(Y)\) 改权的行归一核。NG39 给
\[
 Q_\beta\frac{P A}{A}
  =\beta^{-3/2}a(1)(1+O(\beta^{-1/2})),\qquad
 \lambda=\beta^{-3/2}a(1)(1+O(\beta^{-1/2})).                      \tag{NG40}
\]
首式用 \(A(T_0(|z|))\) 替 \(P A\) 只费 \(O(\beta^{-1/2})\)。次式在 \(R=m_*/(m A)\) 的最大点、最小点用 NG38 的方程即得。取 \(\max R=1\)。代回得 \(R=(1+O(\beta^{-1/2}))P_A R\)，误差逐点一致。于是对 \(n=\lceil C_1\log\beta\rceil\) 有
\[
          R=(1+o(1))P_A^n R,\qquad
          \sup_X|R(X)-1|=o(1).                                    \tag{NG41}
\]
下面证第二式。首根简单给 \(R\) 在赤道反射下不变。取 \(C_1\) 足够大。由 NG39，\(n-1,n\) 步后从任何起点到 \(\mathcal D_L=\{d(X)\le L/\beta\}\) 都有至少 \(1-C/L\) 的质量。先固定足够大的 \(L\)。任意同帽两点间的 \(P_A\) 对 Haar 密度至少 \(c_L\beta^{3/2}\)，因指数距最大值至多 \(O_L(1)\)，用 NG39 的积分上端即可。

从 \(R\) 最大点出发，\(n-1\) 步后至少一帽有 \(1/4\) 的质量。再走一步，在这只帽上的密度处处至少 \(c_L\beta^{3/2}/4\)。NG41 首式给 \(n\) 步后 \(1-R\) 的期望为 \(o(1)\)，由反射对称，\(\beta^{3/2}\int_{\mathcal D_L}(1-R)dX=o(1)\)。最后从任意点出发，\(n\) 步核对 Haar 的上端为 \(C\beta^{3/2}\)，故 \(\sup_X P_A^n(1-R)\le C/L+o(1)\)。先增 \(\beta\) 再增 \(L\) 即得 NG41。这样在指数罕见的过渡点也有 \(m_*(X)=m(X)A(|z|)(1+o(1))\)，无须外推近极点的近似。

## 7　真传递的两个热权

令 \(S=L_\beta/\lambda\)，首根变换的平稳律记 \(\mu\)，其一步核 \(P_*\) 就是 \(P\) 中把 \(m\) 换成 \(m_*\)。由 NG38，\(P_*\) 仍满足 NG39 后两行。令
\[
 q_\beta=\Pr_{\mu P_*}\{(X\cdot e)(Y\cdot e)<0\},\qquad
 Z=\iint m_*(X)m_*(Y)e^{\beta X\cdot Y}\,dX\,dY .
\]
分子与分母都用同一只 \(Z\) 归一。则
\[
 Z\asymp\beta^{-3}e^{\beta(1+2f(1))},\qquad
 q_\beta Z\asymp\beta^{-2}e^{\beta H_*},\qquad
 q_\beta\asymp\beta e^{-\Gamma\beta}.                              \tag{NG42}
\]
第一式在两个同极的六个实切向上用二次上下端。也可用 \(f'>0\) 和同帽下界。第二式可直接沿 \(u,v\) 积分。三球 Haar 的高度密度正比于 \(c(u)\)，横向是单位二球。两横向的内积在 \([-1,1]\) 均匀，故角平均给出
\[
 c(u)c(v)\, E_\omega e^{\beta c(u)c(v)\omega}
       =e^{\beta c(u)c(v)}\,\frac{1-e^{-2\beta c(u)c(v)}}{2\beta}.
                                                                    \tag{NG43}
\]
用 NG35 的两个半邻域，各有 \(1/\beta\) 的面积量级。NG43 另付 \(1/\beta\)。删去 \(u\) 或 \(v\) 小于 \(\beta^{-3/4}\) 的部分，只损失 \(O(\beta^{-1/4})\) 的相对质量。理由是这一窄条宽度除以 \(1/\sqrt\beta\)，另一坐标仍用高斯上端。以上用的 \(m_*/m\) 只需一致正的两端界。

### 7.1　除两个方向外有固定间隔

由 NG34、38
\[
 0<S(X,Y)\le C\beta^{3/2}
   e^{-c\beta[d(X)+d(Y)+|X-Y|^2]},\qquad
 \operatorname{Tr} S\le C .                                      \tag{NG44}
\]
对角积分等于迹，可用 NG29 的非负秩一展开求和。令 \(D_\pm\) 为 \(\mathcal D_L\) 的两个极帽。NG44 平方积分给
\(\|1_{(D_+\cup D_-)^c} S\|_{\rm HS}\le C e^{-c L}\)（改变 \(c,C\) 吸收多项式）。任意在 \([1/2,1]\) 上的单位谱向量，帽外平方质量至多 \(4C^2e^{-2cL}\)，先作用该窗内的逆算子即可。换到 \(L^2(\mu)\) 的 \(P_*\) 后，各位置平方质量不变。同帽 \(P_*(X,dY)\ge c_{L}\mu(dY)\)，由 NG38–39、42 和同帽密度下端。每帽 \(\mu(D_\pm)\ge c>0\)。

若任一接近一的谱窗有三个方向，可选单位函数在每帽分别积分为零。Dirichlet 型只留同帽积分即至少
\[
 c_{L}\sum_{\sigma=\pm}\mu(D_\sigma)
                         \int_{D_\sigma}|h|^2\,d\mu\ \ge\ c'_{L}>0 .
                                                                    \tag{NG45}
\]
先固定大 \(L\)，再把谱窗缩到小于此余量，矛盾。因此第三根至多 \(1-c_2\)。反之用 \(\operatorname{sgn}z\) 测试，第二根 \(l_\beta\ge1-2q_\beta\)，它是单重的奇根，奇性指反射 \(z\mapsto-z\)。取 \(L^2(\mu)\) 归一的实本征函数 \(h_\beta\)，定号使
\(\|h_\beta-\operatorname{sgn}z\|_{L^2(\mu)}^2=O(q_\beta)\)，由第三根间隔即得。

### 7.2　稀有异号边上的本征函数符号

在 \(\mu\) 底上取 \(P_*\) 的核。对 \(m\ge2\)，除常数与第二根以外的余核绝对值至多
\[
       (1-c_2)^{m-1}
        \sqrt{P_*(X,X)P_*(Y,Y)}\le (1-c_2)^{m-1} e^{C\beta}.       \tag{NG46}
\]
对角可用 NG38、42 和紧性粗估。谱展开的点值可由一步正核的连续 Gram 展开和 Cauchy 得到。也可只用两步的行二范数，在第一项改为 \(m-2\) 次幂。取 \(m=\lceil\beta^2\rceil\)，对 \(X\) 及其反射点用真 \(m\) 步核非负，得 \(1-l_\beta^m h_\beta(X)^2+o(1)\ge0\)。故 \(\|h_\beta\|_\infty\le1+o(1)\)。

在 \(z\ge\beta^{-3/4}\) 上，由 NG39 的两支比较，下一点的 \(Y\cdot e\ge b/2\) 除至多 \(C e^{-c\beta^{1/4}}\) 的概率。其后 \(n=\lceil C_1\log\beta\rceil\) 步越到 \(b/2\) 以下的失率仍趋零。由 NG39，终点在正帽 \(D_+\) 的概率至少 \(1-C/L-o(1)\)。最后一步在此帽对 \(\mu\) 的密度至多 \(C_{L}\)，因对 Haar 的上端为 \(C\beta^{3/2}\)，而此帽 \(\mu\) 密度至少 \(c_{L}\beta^{3/2}\)。用 \(P_*^n h_\beta=l_\beta^n h_\beta\)、帽内 \(L^2\) 逼近和帽外一致上端，先增 \(\beta\) 再增 \(L\)，得
\[
 \sup_{|z|\ge\beta^{-3/4}}|h_\beta(X)-\operatorname{sgn}z|=o(1),
           \qquad 1-l_\beta=(2+o(1))q_\beta .                     \tag{NG47}
\]
第二式的下端只保留 NG42 后未删的异号边，对每条这样的边本征函数平方差趋四。上端是符号试验。仅有整个球的均方逼近不能直接给异号边下端。

取 \(N=8\lfloor 1/(8q_\beta)\rfloor\)，于是 \(Nq_\beta\to1\)。对任意固定 \(a>0\) 的整步逼近，由 NG44、47 和第三根间隔
\[
 K_{\lfloor aN\rfloor}\longrightarrow 1+e^{-2a},\qquad
 K_{N-1}/K_N-1\sim\frac{2e^{-2}}{1+e^{-2}}q_\beta,\qquad
 \frac{d\pi_N}{d\mu}(X)
   =\frac{1+l_\beta^N h_\beta(X)^2+o(1)}{K_N}\asymp1 .             \tag{NG48}
\]
\(\pi_N\) 是**真圆单片**。最后误差一致，用 NG46 于 \(m=N\)。这里给出了真实边缘的两端界，不能只用固定点的首根极限代替。


## 8　真圆单片扩散比转移快多少

以 \(p_N(z)\,dz\) 记 \(\pi_N\) 的高度律。它在每个横向二球上均匀。由 NG38–39、42、48
\[
 \begin{split}
 p_0&:=p_N(0)\asymp\beta^{3/2}e^{-\Gamma\beta}
                       \asymp \sqrt\beta\,q_\beta,\\
 \frac{p_N(z)}{c(z)}
   &\asymp p_0\exp\{\beta[f(|z|)+g(|z|)-H_*]\}
    \ \ge c\,p_0 e^{c\beta|z|},\qquad
             p_N(z)/c(z)\le C\beta^{3/2}.
 \end{split}                                                       \tag{NG49}
\]
例如 \(\mu\) 的密度为 \(m_*(X)\int e^{\beta X\cdot Y}m_*(Y)dY/Z\)。下端使用 \(f'\) 的正下端和 \(g'\ge0\)。上端使用两同极最优。

写 \(\Delta_N\) 为 \(\beta^{-1}d_{\pi_N}^*d\) 的首个非常数根。则
\[
        \boxed{\quad
        \Delta_N\asymp p_0,\qquad N\Delta_N\asymp\sqrt\beta
                       \asymp\sqrt{\log N}\ \longrightarrow\infty .
        \quad}                                                     \tag{NG50}
\]
上端取在 \(|z|\le1/\beta\) 上线性连接两个符号、以外等于符号的函数。它是奇函数，方差趋一，NG49 给总能量 \(O(p_0)\)。

下端先取只依赖高度的光滑函数 \(j\)。在正半侧沿高度从零积分，用 Cauchy，以全半侧能量乘以下式
\[
 \int_0^1 p_N(z)\int_0^z\frac{dw}{(1-w^2)p_N(w)}\,dz
                             \ \le\ C/(\beta p_0) .                \tag{NG51}
\]
即得 \(\int_0^1 |j-j(0)|^2p_N\) 的上端。确实 \(w\le1/2\) 处直接用 NG49 的指数下端。\(w\ge1/2\) 时先积分 \(z\)，\(\int_w^1 p_N(z)dz\le C\beta^{3/2}(1-w)^{3/2}\)，恰好消去分母的端点幂，余下的 \(e^{-c\beta/2}\) 吸收多项式。负半侧相同。一般函数先取横向二球均值，再用二球的方差界。后者可用两独立均匀点之间的短大圆弧，从沿线的 Cauchy 和旋转不变性直接得常数 \(\pi^2\)。三球梯度平方是 \((1-z^2)|\partial_z j|^2+(1-z^2)^{-1}|\nabla_{S^2}j|^2\)，故两项都受控，完成 NG50。

特别地，按 NG1 取这只真圆的热列 \(F_N\)。其第二坐标为奇，平方质量趋于 \(p_*=e^{-2}/(1+e^{-2})>0\)。任意 Hilbert 值弱导数逼近 \(Z_N\) 满足 \(\|Z_N-F_N\|_{L^2(\pi_N)}=o(1)\) 时，以及在该单片的单位速率扩散 \(U_s\) 上，都有
\[
 \begin{split}
 \frac N\beta E_{\pi_N}\|dZ_N\|^2_{\rm HS}
                &\ge N\Delta_N(p_*-o(1))\longrightarrow\infty,\\
 E\|F_N(U_s)-F_N(U)\|^2
                &\ge2(1-e^{-sN\Delta_N})(p_*-o(1)).
 \end{split}                                                       \tag{NG52}
\]
取 \(s=\beta^{-1/2}\) 仍有正下端。于是 NG7 用在唯一的整片上还给
\(N E[h\|C\|_{\rm op}]\ge c\sqrt\beta\)，尽管 \(N E h\) 有界且 NG20 的固定方向估计只需把 24 换成一个常数。这个逃逸已出现在一维时间和一个固定紧群变量上。上游的一步 \(O(1/N)\) 和两片高斯桥界不能自动给单片单位速率的结论。

若横排 \(T\) 条独立拷贝，则热迹和热秩取 \(T\) 次方。任意非空固定缺口在给余片后的单片谱隙仍为 NG50，因乘积的谱由各谱相加。这里每份拷贝的开窗已有时间信号。该扩展没有补上四维等轴换向、空间磁面或开窗消失。反查只针对从正传递、电面核、固定光滑局部势、作用 Hessian 上端和热列一步损失直接推出逆向估计的尝试。

### 8.1　系数与临界时长

还可算出 NG50 的常数和临界尺度上的实得失配。令
\[
 D=\begin{pmatrix}c(b)-\alpha&1\\1&r^3-\alpha+3kb^2\end{pmatrix},
 \qquad d_*=D_{22},\quad \delta_*=\det D,\quad
 a_*=e^{-2},\qquad C_0=\left(\frac2\pi\right)^2 A(0)A(b).
\]
\(D\) 是 \(-\nabla^2 H(0,b)\)，正定由 NG35 给出。按 NG41 的归一，令 \(p_\mu\) 为 \(\mu\) 的高度密度。有
\[
 \begin{split}
  q_\beta Z&\sim C_0 e^{\beta H_*}
              \frac{2\pi}{\beta^2\sqrt{\delta_*}},\\
  p_\mu(0) Z&\sim C_0 e^{\beta H_*}
              \frac{2}{\beta^{3/2}}\sqrt{\frac{2\pi}{d_*}},\\
 \frac{p_0}{\sqrt\beta\,q_\beta}
          &\longrightarrow\frac{1}{1+a_*}
                            \sqrt{\frac{2\delta_*}{\pi d_*}} .
 \end{split}                                                       \tag{NG53}
\]
前两式用 NG43。首行有两种符号次序，每种两个鞍点，各给一个半平面高斯积分 \(\pi/(\beta\sqrt{\delta_*})\)，角积分另有 \(1/(2\beta)\)。在 \(u\asymp\beta^{-1/2}>0\) 时 \(m(u)/e^{\beta f(u)}\to1\) 于每个正的缩放坐标，且该比至多二。第二行在 \(u=0\) 须保留 \(m(0)=2\)，另一端两种符号各是一维整线高斯。NG35 给缩放后的可积支配。最后一行用 NG48，奇函数在赤道为零。

固定 \(x\in\mathbb R\)，令 \(z=x/\beta\)。两支在 \(m\) 内的相对因子趋于 \(e^{\pm bx}\)，在 \(p\) 内也如此，因为 \(f'(0)=g'(0)=b\)。NG41 的连续 \(A\) 在这两处分别只付 \(A(0),A(b)\)。按 \(P_*\) 抽下一点时，两支分别集中在高度 \(\pm b\)。由 NG47 和一步本征方程，逐个固定 \(x\) 有
\[
 h_\beta(x/\beta)\to\tanh(bx),\qquad
 \frac{p_N(x/\beta)}{p_0}\to
       D_0(x):=\cosh^2(bx)+a_*\sinh^2(bx).
                                                                    \tag{NG54}
\]
这里第二本征函数按高度记，因第二根简单、与符号函数内积非零，保持 \(e\) 的旋转固定该列。\(a_*\sinh^2\) 是真闭圆贡献。若用首根平稳律代替真圆，这一项会消失。

记 \(R_+=\int_0^{1/2}[(1-w^2)p_N(w)]^{-1}dw\)，\(B_+\) 为 NG51 左端。由 NG49、54 及 NG51 对 \(w\ge1/2\) 的余项估计，
\[
 \beta p_0 R_+\longrightarrow
 I_*=\int_0^\infty \frac{dx}{D_0(x)}
     =\frac{\arctan\sqrt{a_*}}{b\sqrt{a_*}},\qquad
 \beta p_0 B_+\longrightarrow I_*/2 .                              \tag{NG55}
\]
第一式令 \(t=\tanh(bx)\) 即得。第二式把 NG51 的积分交换，余下因子 \(\int_{x/\beta}^1 p_N(z)\,dz\to1/2\)，在 \(0\le x\le\beta/2\) 同用 \(C e^{-cx}\) 支配。只读高度的方差常数至多 \(B_+\)，因为正负半侧能量各付一次且常数相同。一般函数的方差常数至多 \(\max(B_+,\pi^2)\)，按横向条件分解并用梯度平方的两个相加项。另一方面，在正半侧取
\[
 j_\beta(z)=\frac1{R_+}\int_0^{\min(z,1/2)}
                     \frac{dw}{(1-w^2)p_N(w)}
\]
并奇延拓。平方质量趋一，因为 \(|z|\ge1/2\) 的质量趋一，能量恰为 \(2/(\beta R_+)\)。故两端相合，
\[
 \frac{N\Delta_N}{\sqrt\beta}\longrightarrow
 c_*:=\frac{2}{(1+a_*)I_*}\sqrt{\frac{2\delta_*}{\pi d_*}} .
                                                                    \tag{NG56}
\]

若 \(s_\beta\sqrt\beta\to t\in[0,\infty]\)，在 NG52 同一实验上
\[
        E\|F_N(U_{s_\beta})-F_N(U)\|^2
                  \longrightarrow 2p_*(1-e^{-c_*t}) .             \tag{NG57}
\]
确实 \(j_\beta\) 零均值，归一 Rayleigh 商与 \(\Delta_N\) 的比趋一。以它的归一谱权看，原始根除以 \(\Delta_N\) 后至少为一，均值趋一，故依概率趋一。用有界指数函数，或在 \(t=\infty\) 时直接用谱隙。由 NG47–48，\(F_N\) 的第二坐标与 \(\sqrt{p_*}\, j_\beta\) 二范差趋零，首坐标与常数 \(1/\sqrt{1+a_*}\) 二范差趋零，其余坐标平方质量之和趋零。终点仍按 \(\pi_N\)，故可同时换掉两端。这里 \(s_\beta\) 从头到尾都是 NG2 的时长参数。

## 9　尺度和外推边界

* **紧致 \(U(1)\)** 也有逐边一阶分部和局部 Hessian 上端，平坦角需保留绕数，磁通量需保留各个扇区。库仑场强的固定开窗可有非零信号，不能预设单片消失。NG29 也未把紧致 \(U(1)\) 当作四维 Wilson 反例。
* **三色 Maxwell** 的一个非零横模可直接验算。作用为 \(\frac\beta2\sum_j[(x_{j+1}-x_j)^2+\omega^2x_j^2]\)，\(\nu=2\operatorname{arsinh}(\omega/2)>0\)。周期三对角矩阵给
\[
 \operatorname{Var}x_0=\frac{\coth(N\nu/2)}{2\beta\sinh\nu},\qquad
 C=2+\omega^2-2\sinh\nu\tanh(N\nu/2)\le2,\qquad
 N\Delta=2N\sinh\nu\tanh(N\nu/2).                                 \tag{NG58}
\]
  可把无限线的 \(e^{-\nu|j|}/(2\beta\sinh\nu)\) 按周期求和，再用 NG5 算力方差。最后上界用 \(\tanh(N\nu/2)\ge\tanh(\nu/2)\)。三色各横模作直和。长度 \(x\) 上第一波的 \(Y\) 单位物理能量为 \(2(Y/a_{\rm lat})\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x))\)。方盒 \(x=Y\) 给 \(2\pi\)，先连续限再固定 \(Y\) 拉长 \(x\) 则趋零。平坦角和磁通量不在非零振子公式内。
* **自由双模** 中正弦和余弦同频并不使梯度消失。裸波数 \(\pi/2\) 给 \(\omega^2=2\)，单片的 \(N\Delta\sim2\sqrt3 N\)。整场上含两个方向的裸 Laplace 根可为 \(4\)，不能拿来作本算子的根。**裸格伪质量** 的 \(O(1/\beta)\) 格平方量回物理平方单位还需 \(a_{\rm lat}^{-2}\)，没有给统一物理隙。
* **Banks–Zaks 与热边界 \(\mathcal N=4\)** 可以有固定形状热自由能和局部信号。含物质场时必须另查时间边界、换轴后的正迹、辅助型与局部 Hessian。这里的普通热迹没有换成超迹。**固定短边临界 Ising** 的物理短边固定后除以 \(u_m\) 趋零，不能用本稿固定正紧形状的限序。离散翻转链也没有这里的三球梯度。

## 10　多次抽签提高所留熵，允许首根交叉

这一节回到 §1 原场。用同轮[狄拉克 DR6–25](../physical-repeat203/README.md) 的两次抽签、共同部分和短名单思路。以下改为多次抽签，另在**估计碰撞率时**排除在重热权方向上投影太大的少量输入。真实报告仍读原非负列，不读被投影后的变号列。这样可同时提高 NG9、14 和 DR24–25 的指数。只给单片余段时，用 QA2 的单片消失就够。

### 10.1　可达的热权指数

对 \(0<\theta\le1\)，记
\[
 {\cal R}_\theta=-\frac1\theta\log\sum_i p_i^{1+\theta},
 \qquad
 \log X(T)={\cal R}_1\le{\cal R}_\theta\le
             -\sum_i p_i\log p_i\le\log K+2\log R\le C_0 T.          \tag{NG59}
\]
这是 \(1+\theta\) 阶 Rényi 熵。上端用 Jensen 和 \(E_p z_i^{-N/2}=R\)。取 \(C_0\ge1\) 留内限余量。在共同减法下用 [AX1–2、49、59](../physical-axes202/README.md) 的换轴首指数 \(A(s)\)。先逐固定有理 \(\theta\) 及管长取原限，真步相容。热谱归零常数和共同体积项都在下式消去，
\[
 \begin{split}
 \lim_{T\to\infty}\lim_*\frac{{\cal R}_\theta}T
   &=h_\theta:=\frac{(1+\theta)A(4)-A(4+4\theta)}{\theta},\\
 h_*:=\lim_{\theta\downarrow0}h_\theta
   &=A(4)-4A'_+(4)>h_{1/2}>h_1
                    =\lim_{T\to\infty}\lim_*\frac{\log X(T)}T .
 \end{split}                                                       \tag{NG60}
\]
确实 \(\sum p_i^{1+\theta}=Z_T(4+4\theta)/Z_T(4)^{1+\theta}\)。换轴余迹在 \(4\le s\le8\) 对固定 \(s\) 只费 \(O_s(1)\) 的对数。严格性用 \(A\) 凸和 AX59 给的过点每条实解析首根芽的严格正曲率。充分短的右邻域由某一条芽领先，故从 4 起的割线严格高于右切线，且起点相同的割线在 6 和 8 斜率也严格不同。此处没有用有限格严格凸去保证极限严格凸。若 \(\theta_T\downarrow0\) 每个 \(T\) 先定，右邻域的余迹有统一界，\(\theta_T T\to\infty\) 时仍得 \(h_*\)。也可先逐固定 \(\theta\) 再作慢对角。若过点芽斜率不同，\(A'_+(4)\) 是最大斜率。Shannon 熵的线性系数用 AX59 的重数平均斜率，可能更大。本稿不声称上述速率最优。

先看 NG9。把该式的平方根项替为
\[
 \sum_{i\le rn}p_i^\downarrow
       \le \big(rn\, e^{-{\cal R}_\theta}\big)^{\theta/(1+\theta)}
                                                                    \tag{NG61}
\]
即可，直接用 Hölder。NG25 同样替换。故在 NG10 的同一能量条件下，取 \(w\to\infty,\ w=o(\theta T)\)，根数可取
\(\lfloor e^{{\cal R}_\theta-w/\theta}/r\rfloor\)。让 \(\theta\) 缓慢趋零，得 \(\exp(h_*T-o(T))\) 量级的根数。这项改进还适用于 [SL3、6、21](../physical-slit203/README.md) 中各自的算子，不改变其速率假设。

### 10.2　用舍去的方向估计碰撞，标签不做谱截断

记 \(C_F=E F\otimes F\)。取整数 \(m_0\ge2\)，与物理层 \(m\) 分开。令
\[
 k={\cal R}_\theta-2w/\theta,\qquad
 \Pi={\bf1}_{[0,e^{-k}]}(C_F),\qquad
 {\cal G}=\{u:\|(1-\Pi)F(u)\|^2\le e^{-w}\}.
                                                                    \tag{NG62}
\]
由 \(\sum_{p_i>e^{-k}}p_i\le e^{\theta k}\sum_i p_i^{1+\theta}=e^{-2w}\)，坏集质量至多 \(e^{-w}\)。在两个好输入上，\(\Pi\) 两侧的正交性给
\[
 0\le\langle F,F'\rangle^{m_0}
 \le 2^{m_0-1}\big(|\langle\Pi F,\Pi F'\rangle|^2+e^{-m_0 w}\big).
                                                                    \tag{NG63}
\]
这里先按 \(m_0\) 次幂分开两项，第一项再用模至多一。只取两次时，第二项未必小到可以乘上指数大的标签数。

给任一预定余片 \(A\)，取极小的**固定正**物理时间 \(d_0(T)\)，令 \(Y\) 是该时刻完整片。此节的 \(Y\) 不再是 NG1 的下一格。用 QA2 将 \((A,Y)\) 真律与至多 \(r\) 项的 \(\sum q_i\otimes\sigma_i\) 取公共部分，\(\sum_i\sigma_i=\pi\)。用此部分对真律的密度作权，再删 \(U\notin{\cal G}\) 及 \(d(\sum q_i)/d{\bf P}^A>e^w\) 的部分，得 \(0\le\eta\le1\)。若有奇异部分，只取绝对连续部分的导数。由 DR14–15 的同一换底，
\[
 E(1-\eta)\le Ce^{-cT}+(1+r)e^{-w}+o_*(1),\qquad
 C_A^+:=E[\eta\,\Pi F(Y)\otimes\Pi F(Y)\mid A]
                        \preceq e^{w-k} I .
                                                                    \tag{NG64}
\]
确实每个 \(\sigma_i\le\pi\)，且 \(\Pi C_F\Pi\preceq e^{-k} I\)。\(\operatorname{Tr}C_A^+\le1\)。给同一 \(A\) 后独立抽两份全部变量，原本的 \(U,U'\) 仍按各自真条件边缘。由 NG1 对应的 DAP36 多步式 \(E\|F(U)-F(Y)\|^2\le C T d_0+o_*(1)\)，先取足够小的 \(d_0\) 使换平方内积的误差至多 \(e^{-2C_0T}+o_*(1)\)。于是
\[
 E\big[\eta\eta'\langle F(U),F(U')\rangle^{m_0}\big]
 \le 2^{m_0-1}\big(e^{w-k}+e^{-m_0w}+e^{-2C_0T}\big)+o_*(1).
                                                                    \tag{NG65}
\]
第一项是 \(E\operatorname{Tr}((C_A^+)^2)\) 的上端。所有删去的质量只收进 NG64，一次也不乘标签数。换 \(F\) 为任意精细有限分割下的格概率平方根列时，先把 NG65 左边按均方逼近换回 \(F\)，各个固定 \(T,m_0\) 的额外误差可计入 \(o_*(1)\)。

### 10.3　硬标签与名单的共同构造

用 \(p(U)\) 表对径真后验 \(w(U,y)\,d\pi(y)\) 在一份有限分割上的概率向量，此处 \(p(U)\) 与 NG1 的热权 \(p_i\) 分开。设另一份要保持的非负单位列 \(\Phi\) 的同分割平方概率向量为 \(r'\)。先假定
\[
 E\sum_{\ell:r'_\ell>e^D p_\ell(U)} r'_\ell\le e^{-v},\qquad
       D\ge0,\quad v\gg\log T .                                    \tag{NG66}
\]
单片取 \(\Phi=F,\ r'=p(U),D=0\)，这时从头到尾报告一个编号。若在原场更新一段四维竖段，可用 DR6–7 的 \(\Phi\)，\(D\le C\nu T+35v\) 可按右端预定，\(\nu\) 是证明用带的时间比例。条件 Jensen 保证同一分割上 NG66 成立。没有把 \(\Phi\) 当作只读初片的函数。

取 \(m_0\) 张相互独立的标准指数时钟表，每张表两端及两率共用。每张按 \(\xi_\ell/p_\ell\) 或 \(\xi_\ell/r'_\ell\) 取最小时刻，零权排末。将有序 \(m_0\) 元赢家组按独立均匀表逐组映射到 \([M]\)，得到初片号 \(I^0\) 和 \(\Phi\) 号 \(I^\Phi\)。取
\[
 m_0 w\ge 2 C_0 T,\qquad
 M=\left\lfloor\exp\{k-4w-m_0(D+\log 2)\}\right\rfloor .           \tag{NG67}
\]
参数取到 \(M\ge2\)。给 \(A\) 与时钟后，\(I^\Phi\) 的原赢家组在映射前按 NG64 留 \(\eta\) 权，另要求每枚赢家满足 NG66 中的上端。总损失期望至多 NG64 的损失加 \(m_0e^{-v}\)。给两输入后在一张表的同赢家且保留的概率至多
\(e^D\sum_\ell\sqrt{p_\ell(U)p_\ell(U')}\)，因为每个保留位置的联合命中概率不超过两份边缘的较小者。独立时钟把这个界取 \(m_0\) 次幂。故条件次概率表碰撞率的平均至多 \(e^{m_0D}\) 乘 NG65 的上端。对 \(I^0\) 可去这个因子。再按 WN33 的独立编号表作一次二阶矩，TV 只收一次损失及碰撞率乘 \(M\) 后平方根的一半，得对两号分别有
\[
 E_{\rm 表}E_A\operatorname{TV}({\cal L}(I\mid A),\operatorname{Unif}_M)
 \le C(e^{-cT}+(1+r)e^{-w}+m_0e^{-v})+o_*(1).                    \tag{NG68}
\]

给任何一份保持原边缘的预定起终耦合，记
\(d_\Phi=E\|\Phi-\Phi'\|^2\)，这里撇号表示**实际终点**。WN40 逐表给
\[
 E_{\rm 表}\Pr\{I^\Phi\ne(I^\Phi)'\}\le 2m_0\sqrt{d_\Phi}+o_*(1).
                                                                    \tag{NG69}
\]
若只求正的成功率，两份非负单位列的内积为 \(u\) 时，单表同赢家率至少 \(u^2/4\)，故平均下端至少 \((1-d_\Phi/2)^{2m_0}/4^{m_0}-o_*(1)\)。两者均可对至多 \(e^{\kappa T}\) 种预排更新同时选定表，误差再加 \(e^{-\kappa T}+o_*(1)\)，其中 \(\kappa>0\) 充分小。确实按 DR19–21 在相互独立的两组起终对间替换时钟，并将编号表按第一个赢家划给相同组。组间耦合失率至多 \(2m_0\) 乘四个跨组列内积之和。故同号率在随机表上的方差至多 \(8m_0\|E\Phi\|^2+o_*(1)\)。对 \(F\) 用 \(\|EF\|^2\le1/K\)，对 DR6 用 DR21。Chebyshev 加并集即可。对多项式个余片的 NG68 及以下名单未命中率用总和的 Markov，共同选表。

若需要把 \(\Phi\) 号落回单片，每张表按 \(p(U)\) 取前 \(J=\lceil e^{D+2v}\rceil\) 个位置，所有组合的编号组成名单 \(S_0(U)\)，大小至多 \(Q=J^{m_0}\)。按 DR13 的单表论证，在好赢家位最小时刻至多 \(e^v\) 时，该位在初片率下的时刻至多 \(e^{D+v}\)，此前的候选数均值至多 \(e^{D+v}\)。故未命中 \(I^\Phi\) 的平均概率至多 \(m_0(2e^{-v}+e^{-e^v})\)。单片 \(\Phi=F\) 直接取 \(Q=1\)。若 \(m_0\sqrt{d_\Phi}=o(1)\)，始末的名单 \(S_0,S_1\) 以 \(1-o(1)\) 的概率交于同一真号。

给某个 \(A_j=a\)，称编号为轻，若它在第一份名单的真条件边缘出现率至多 \(Q e^v/M\)。非轻编号至多 \(M e^{-v}\) 个，由 NG68 真号在全部预定余片同时为轻，除 \(o(1)\) 失率。第一份条件边缘下，任意固定的第二份名单与它交于轻号的概率至多 \(\tau_0=Q^2 e^v/M\)。按 DR23–25 在真条件边缘积上逐个换底，若有 \(q_0\le T^a\) 个余片，则
\[
 \Pr\left\{\min_{j\le q_0}\imath(S_0:S_1\mid A_j)
                  \ge \log M-2\log Q-2v-\log q_0\right\}
                       \ge 1-o(1).                               \tag{NG70}
\]
同样的事件可用于报告细化。按 DR25 允许事后选择分析位置，给 \(A_j\) 的次概率矩阵按逐项一范数总误差 \(\Delta<1\) 作有符号逼近时，秩的平均和至少 \((1-o(1)-\Delta)_+^2/[4\tau_0(1+\Delta)]\)。保留选择概率和第一名单的条件边缘。若只有正成功下端，则 NG70 和秩式的 \(1-o(1)\) 均换成相应的正成功下端再减 \(o(1)\)。

### 10.4　两种时标下都能用的参数

取 \(v=\sqrt T,\ m_0\to\infty\) 充分慢，\(m_0\le T^{1/8}\)，令 \(w=2C_0 T/m_0,\ \theta\asymp m_0^{-1/2}\) 取有理数。若 \(m_0D=o(T),\ m_0\sqrt{d_\Phi}=o(1)\)，NG60、62、67 给
\[
 \log M=h_* T+o(T),\quad \log Q=o(T),\qquad
 \min_{j\le q_0}\imath(S_0:S_1\mid A_j)\ge h_*T-o(T)
                         \quad\text{以概率 }1-o(1).               \tag{NG71}
\]
取慢对角时按若干固定 \(m_0\) 的菜单分别保证内限，再对管长分段，不需对联合增长的格数作假设。

* 对 NG2 的**单位速率单片缺口**，只要 NG7 或 NG18 横跨所选菜单给 \(D_s=o(1)\)，可得 \(Q=1\) 的共同硬标签。特别在 NG6 有界且 \(s\) 固定、\(g\asymp T^{-1/3}\) 时，可取 \(m_0\asymp T^{1/24}\)。
* 对同轮 **DR10 的完整四维竖段**，时长 \(cN^2\)，\(\Lambda=cg=o(1)\) 时取 \(\nu=\sqrt{\Lambda}+T^{-1/2}\)，有 \(d_\Phi\le C\Lambda/\nu,\ D\le C\nu T+35v\)。故可取上述慢 \(m_0\)。固定 \(c\)、\(g\asymp T^{-1/3}\) 时仍可取 \(m_0\asymp T^{1/24}\)。只给单片余段的 NG64 用 QA2，若要把所给变量增加至极薄余带，须另有 WN11。该条用两端各一张单片名单，不把四维滞后缩成 NG2，也没有从名单交集推出单个硬号保持。
* 若 DR10 的单次 \(\Lambda\le C\) 固定，对任意小的固定 \(\epsilon_0>0\)，可先取小的固定 \(\theta\)，再取 \(m_0\) 充分大固定使 \(w=2C_0 T/m_0\) 的各项损失足够小，最后取固定小 \(\nu>0\)。DR10 给 \(1-d_\Phi/2\) 严格正下端，故 NG69 后的幂下端仍为与 \(T\) 无关的正数。可使 NG70 的门槛至少为 \((h_*-\epsilon_0)T\)，成功概率有正下端。这里没有覆盖固定 \(c>0\) 的全场 \(\Lambda=cT\)。

## 11　独立复算

在本目录执行 `python3 -IB check.py --lean`。需要 Python 3、NumPy、项目的 Lean 4.32.0 及已有 Mathlib 缓存。只读缓存，不写文件、不联网、不做生产采样。有限检查和 Lean 标量均不能代替连续证明、原场提取和物理输入。

从项目根也可直接运行 `python3 -IB math_tools/handoffs/2026-12-15/physical-native203/check.py --lean`。脚本和[Lean 文件](Audit.lean)都在同目录，所有参数和数据生成式见[复算脚本](check.py)。

| 对应项 | 有限复算及可见的反查 |
|---|---|
| NG1–7 | 逐条枚举 3480 条有限圆路径，用有理数核对双臂和条件分母。另以 24 个单位四元数上的 288 组中心行扰动重算导数，漏掉补臂时 120 组误差超过 \(10^{-5}\)。固定 \(\beta=4.5,N=6,X=1\) 的误差超过 \(0.06\)。 |
| NG9、15–28 | 54 个有限维提升与显式谱热核、线性求解互核。只留对角项在这 54 例均不能维持 NG18。两角与隐藏自旋用 497664 个积分表项检验条件得分及交叉分部，非对角项各有 24 组正负例。 |
| NG29–48 | 1089 个有理网格点分开核算常数项与根式系数。五种 \(\beta\) 在 144、288 点的三球高度求积上验算未修补的 \(C^2\) 势，横角另作 96 点求积。这一有限传递只取旋转不变子空间，脚本内的径向热迹不代表全迹。 |
| NG49–57 | 用未修补的 \(f_0\) 分别积分两个缩放鞍点和赤道高度。三档 \(\beta\) 另以 137 个高度重算正负两支权，删去闭圆因子时相对误差超过 \(0.08\)。用独立离散变分及直接积分核对 \(I_*\approx9.5823082871,\ c_*\approx0.00320869508\)，另查临界时刻的二状态谱式。极限的首根比较与光滑修补按正文证明。 |
| NG58 | 36 个周期三对角矩阵，直接求逆、钉住一格后求逆及 Schur 补互核。 |
| NG59–71 | 192 组真实共用指数时钟的碰撞幂。谱截断得到的 Gram 共出现 384 个负表项，故只在估计中使用。对三枚二元赢家的全部 256 张编号表作有理数复算。独立双能级例给三种熵率约 \(0.32785,0.37803,0.45267\)，另加交叉芽验证右斜率和平均斜率不可互换。 |

另取 \(10^6\) 个等权输入，每个输入有 \(1/100\) 的公共率和 \(99/100\) 的独占率。异输入单表同赢家率为 \(1/199\)。独立输入共用两张表时的赢家组碰撞率超过 \(26/10^6\)，四张表则低于 \(1.001/10^6\)，均按有理数复算。

脚本用固定种子，浮点求积只检验数值和量纲。Lean 对 67 条标量或有限和命题逐一检查公理，只允许 `propext`、`Classical.choice`、`Quot.sound`。其中 `fullSaddle` 从未修补四次式、根式恒等式及区间条件推出 NG35 的 \(1/500\) 下端。没有形式化椭圆正则、Laplace 渐近、Wilson 提取或概率空间上的整篇论证。

