# 第 234 轮　一行原键上能否以有界代价反向生成

2026-12-27。主稿 MTX。[全轮入口与复算](math_tools/handoffs/2026-12-15/physical-mouth234/INPUT.md) · [原两根的窄谱窗](math_tools/handoffs/2026-12-15/physical-walls233/README.md) · [单行的静态平方](math_tools/handoffs/2026-12-15/physical-odd234/README.md)

**问题。** 已知一行中间缺去一段 \(G\)，旁边两段为 \(A\)，包住缺段的小框外边界为 \(S\)。能否从一条只看 \(A\) 和当前噪声读数的规律出发，重建这段对 \(S\) 的依赖？这里检验在真实原场的哪些样本上付出了代价。只知道平均费用发散时，所有损失可能来自一小撮样本。

**结果。** 在 [WLV3](math_tools/handoffs/2026-12-15/physical-walls233/README.md) 的同史物理合取下，对任意预定的固定小框、任意固定 \(b_0\) 有
\[
 \boxed{\qquad
 \liminf_* P\{L>b_0\}\ge p_{\rm vis}(4),\qquad
 L=\log\frac{p(G\mid A,S)}{p(G\mid A)}.
 \qquad}                                                         \tag{MTX1}
\]
任取 §3 的试表，初态只需一份真场和一次独立热扰动。保持外部不动，原场内部与读数共同演化。令 \(W\) 是在这条路径上积分一次的原作用平方残差。对每个 \(h,w\ge0\)，
\[
 \begin{split}
 P\{L\ge h,\ W\le w\mid A\}
    &\le \exp\big[-(\sqrt h-\sqrt{w+\varepsilon})_+^2\big],
       \qquad\varepsilon=O(|G|e^{-6T}),\\
 \liminf_*P\{W>b_0\}&\ge p_{\rm vis}(4),\qquad T=\log(2+k).
 \end{split}                                                    \tag{MTX2}
\]
第一行是有限格不等式，\(L\) 在末读数上取。第二行的试表可随格变。把 \(P(W>b_0)\) 在共同提取上压到严格低于可见质量就足以反查。§5 还给无须模拟联合随机路径的一份原场上界。§6 在同一 Wilson 律内构造反例，说明若把原场冻结再积噪声，实得残差可在概率下趋零。这一步区分了两种相同均值的读法。

## 1　原作用和共同限序

四维基本表示 \(SU(2)\)，每条正键用概率 Haar，反向取逆。每个正面一次，权为 \(\exp[-\beta(1-\Re U_p)]\)，实部取半迹。普通周期按 \((t,x,y,z)=(4,4,8,32)k\)，保留点规、所有时间键、完整 Gauss 迹、扇区、动量重数、指定支撑相及同一裸史的共同四体积减法。\(k=u_j d_N,\ u_j=2^j u_0,\ \beta\to\infty,\ \beta=O(\log k)\)。星限先固定物理菜单、分段、余量、阈值及相容取整，再取晚外盒、其中充分细格、物理层 \(j\to\infty\)。辅助长管只在这些限之后增大。\(o_{\rm v}(1)\) 表先取星上限，最后送标记截断 \(\epsilon\downarrow0\)。

物理合取沿普通 S1 标准空间 \((4,8,32)u_j\) 的同一提取，单位热长归一全谱概率 \(p_i\) 满足 \(X_j=(\sum p_i^2)^{-1}=O(1)\) 及 \(X_j\sum_i p_i(X_jp_i-1)^2=O(1)\)。另取 \(u_j^4P(\infty,u_j,u_j,u_j)\) 正峰、全部指定首分量内 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的开窗消失。用 [EA1–6](math_tools/handoffs/2026-12-15/physical-arms204/README.md)、[EV17–20](math_tools/handoffs/2026-12-15/physical-reflect209/README.md) 的共同截面及 [WLV3](math_tools/handoffs/2026-12-15/physical-walls233/README.md) 在真同根上的标记。\(H_\epsilon\) 是 \(x=0\) 墙上所有非零标记之并，极限质量 \(p_{\rm vis}(4)\)。原标记的能量定义取 \(x\) 传递，不能把分量编号当成原支撑相。

在 \(t=0,2k\) 两张片读 \(0\le x\le2k\) 去程的两行 \(B\)，含各点 \(y,z\) 正键和起点 \(0,\ldots,2k-1\) 的正 \(x\) 键。记 \(X,Y\) 为 \(x=0,2k\) 两张完整切向墙扣掉已知量。原圆律记 \(P\)。WLV3 给 \(P(H_\epsilon=1,J\le v)=o_{\rm v}(1)\)，\(J=i_P(X:Y\mid B)\)，\(v\) 任意固定，\(i\) 表信息密度。若从两根反号试表出发，也可用 [NOD2–3](math_tools/handoffs/2026-12-15/physical-odd234/README.md) 给这个输入。

在去程取 \(0<a<b<2k\)，三段长度除以 \(k\) 均有固定正下端。在 \(t=0\) 取 \(G\) 为 \(a<x<b\) 的全部 \(y,z\) 键及 \(a\le x<b\) 的全部 \(x\) 键。取内区 \(K\) 为起点在 \(a-d\le x\le b+d,\ |t|\le d\) 的全部正键，绕满 \(y,z\)，\(d/k\) 固定充分小。\(A=B\cap(K\setminus G)\)，\(S\) 是区外与区内共面的全部正键。用同一 \(P\) 定义所有条件密度。选 \(d\) 时留出至少两格的几何余量。对有限批不同小框，均可用同一 \(H_\epsilon\)。

## 2　连外壳也参加的低分事件

取 \((G_0,A_0,S_0)=(G,A,S)\)。用 \(t\mapsto2k-t\) 取第 1 框，法向正键反向后变成前一起点的逆，内区按键集镜像。因而 \(D_i=\{L_i\le b_0\}\) 恰互为镜像，两份 \(L_i\) 都用原短圆的条件分母。由 [NOD4–5](math_tools/handoffs/2026-12-15/physical-odd234/README.md)，\(J\) 是无口条件的 \(i(X:Y\mid B\setminus(G_0,G_1))\) 加 \(L_0+L_1\)，再减五项真条件信息密度。这用给定各自 \(A_i,S_i\) 后私内区与外部独立。连给定处于另一行的变量也保持其所在位置。无口项期望至多 \(C_{\rm gap}\)，由两段正宽的普通迹上端控制。任一信息密度的负部均值不超过 \(1/{\rm e}\)。故 \(v>2b_0\) 时
\[
 P(H_\epsilon D_0D_1)\le P(H_\epsilon=1,J\le v)
              +\frac{C_{\rm gap}+6/{\rm e}}{v-2b_0}.               \tag{MTX3}
\]
事件连写表示交。先取标记限，再增 \(v\)。两只框的外壳都包含在内，[NOD14a](math_tools/handoffs/2026-12-15/physical-odd234/README.md) 的开段单片乘积式不能直接用于这个事件。

所需的是一次普通反射。写 \(S_l\) 为 \(x\) 传递首值归一的 \(lk\) 步核，\(Z_l=\operatorname{Tr}S_l\)。对 \(0\le F\le1\) 的 \(0\le x\le2k\) 段读数，插入核记 \(V_F\)，逐元 \(0\le V_F\le S_2\)。[BU6–8](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的 \(r\) 个首列取有限格不交非负单位代表 \(\xi_\nu\)，\(d_*=\sum_\nu\xi_\nu\)。引入有限测度
\[
 q(F)=r^{-1}\langle d_*,V_F d_*\rangle,\qquad q(1)=1+o_*(1).
\]
异列项总和为 \(o_*(1)\)，因逐项受 \(S_2\) 控制而各列的 \(S_2\) 误差趋零。同列项即 [EV18](math_tools/handoffs/2026-12-15/physical-reflect209/README.md) 开段混合，归一仅差 \(o_*(1)\)。

对全并标记，EA4 在任一端都是 \(1_{\{d_*^2\ge\epsilon S_1(x,x)/Z_1,\ d_*>0\}}\)。不论 \(F\) 是否读两端，都有
\[
 \begin{split}
 q(F)&\le\sqrt\epsilon+\sqrt{Z_4 P(H_\epsilon F)},\\
 P(H_\epsilon F)&\le P\{H_\epsilon(0)\ne H_\epsilon(2k)\}
                 +\frac{rZ_1}{\epsilon Z_4}q(F).
 \end{split}                                                       \tag{MTX4}
\]
第一行把未标记部分按 \(\|(1-H_\epsilon)d_*\|^2\le r\epsilon\)、\(\|S_2\|\le1\) 压去。标记部分对两端和开段用 Cauchy，第一因子平方为有回程 \(S_2(y,x)\) 的 \(Z_4 P(H_\epsilon F)\)，第二因子平方至多
\(\int d_*^2(x)d_*^2(y)S_2(x,y)/S_2(y,x)\,dxdy\,/r^2=1\)。
第二行在两端都留标记时，用
\[
 S_2(y,x)\le\sqrt{S_2(x,x)S_2(y,y)}
          \le\sqrt{S_1(x,x)S_1(y,y)}
          \le Z_1 d_*(x)d_*(y)/\epsilon .
\]
首值归一与正转移在这里都用到了。第二个不等号可从 \(S_2\preceq S_1\) 和连续核的对角逼近得到。

按 [EV22](math_tools/handoffs/2026-12-15/physical-reflect209/README.md) 的长圆比较，\(q\) 在该半盒上继承
\[
                   q(D_0)^2\le q(D_0D_1)+o_*(1).                 \tag{MTX5}
\]
具体地，在任意固定大 \(x\) 周期的真圆，给 \(t=k,3k\) 切向墙后两半独立同律至反射，条件概率平方即给此界。插入函数继续用短圆数表。在首簇截断后的开段上，所有有界读数的比较误差随辅助长圆长度最后增大而消失。没有对某个首列单独使用反射正性。

由 MTX3、4 首行，\(q(D_0D_1)=o_*(1)\)，因为左边与 \(\epsilon\) 无关。用 MTX5 再以固定 \(\epsilon\) 回代 MTX4 第二行，最后用 EA6。得到
\[
          P(H_\epsilon=1,L\le b_0)=o_{\rm v}(1).                  \tag{MTX6}
\]
这给 MTX1。有限菜单取并可在同一份真场上保留共同事件。这里把 [WC14](math_tools/handoffs/2026-12-15/physical-windowcut214/README.md) 的镜像筛选用于完整口、原纵键和真实外壳。下文需要 MTX6 的实得密度版本，不能以 \(E[L\mid A]\) 的发散替代。

## 3　同一份原场和一条加热路径

以下先固定有限格。给定 \(A\) 和所有区外键，私内区 \(I=K\setminus A\) 的条件密度为 \(w(U)\)，只需 \(A,S\) 和内区原面。把触及 \(I\) 的每张面计一次。若只取相对式可不算归一。令 \(n=|G|\)。沿用 [NOD7–10](math_tools/handoffs/2026-12-15/physical-odd234/README.md)，\(F_e=J_e u_e\)，其中 \(u_e=\beta\sum_{p\ni e}\Re U_p\)，\(J_e\) 是 \(U_e\) 上单位三球度量的三条左乘导数。\(F=(F_e)_{e\in G}\)。\(V=(V_e)_{e\in G}\) 是另一列键，导数为 \(D\)。所有积分按概率 Haar。记 \(\kappa_s\) 为从单位点出发、生成元 \(\Delta_{S^3}\) 的热密度。目标联合密度为
\[
 \theta_s(U,V)=w(U)\prod_{e\in G}\kappa_s(U_e^{-1}V_e),
 \qquad r=T-s,\quad 0\le r<T .                                  \tag{MTX7}
\]
这里 \(r\) 仅为反向热时，和 §2 的重数无关。\(s\) 变小时把噪声拿掉。\(V\) 的速度用左乘基向量，\(\Delta_V=\sum D_i^2\)。\(i\) 遍历 \(G\) 上的键及三个方向，写 \(E_i=D_i+J_i\)。因同左乘消去相对旋转，\(E_i\log\theta_s=F_i\)。\(J_i,D_i,E_i\) 在积 Haar 上均反自伴。

### 3.1　试表与伴随校正

预测 \(b=b(A,V,s)\) 不读 \(S\)。私键 \(j\in I\) 的向量校正 \(C_j\) 可读 \((A,S,U,V,s)\)，须满足
\[
                \int \theta_s C_j\,dU_j=0                       \tag{MTX8}
\]
逐份固定其余键。取有限格光滑试表，要求 \(b\) 光滑延拓到闭时段，\(b,C_j\) 在 \(s\downarrow0\) 有界，允许界依赖格。可直接用 NOD10 的 \(e^{-u_j}(a_j-M_j a_j)\)，其中 \(M_j\) 在 \(j\in G\) 时按热底积分 \(N_j=U_j^{-1}V_j\)，其余按 Haar。试表可取有理多项式。设 \(C=\sum_j C_j\)，
\[
 h_*=F-C-b,\qquad
 \operatorname{div}_{U_j}(\theta_s Y_j)=2\sum_iD_i(\theta_s C_{j,i}). \tag{MTX9}
\]
右侧按该键 Haar 积为零。只需求一颗三球上的 Poisson 方程，再取梯度除以 \(\theta_s\)。凡不含此键的权因子可留在公式里，不可在 \(D_i\) 微分前直接约掉依赖 \(V_i\) 的因子。归一常数不依赖 \(V\)，全部约去。

也可从任意矩阵 \(B_{j,di}\) 直接产生一对试表，
\[
 C_{j,i}=\theta_s^{-1}\sum_d J_{jd}(\theta_s B_{j,di}),\qquad
 Y_{j,d}=2\theta_s^{-1}\sum_iD_i(\theta_s B_{j,di}).              \tag{MTX10}
\]
\(d=1,2,3\)，两种微分在不同变量上故可交换。在 \(s\) 近零处截掉 \(B\) 即可保证有界。此版只读六面力、单球热核导数及试表。对一般 MTX8，先解每个分量的一球 Poisson 得 \(B\)，所以无须在整盒解散度。

### 3.2　共同噪声的演化

先取一份原场和独立 \(N_e\sim\kappa_T\)，令 \(V_e=U_eN_e\)。保持外部及 \(A\) 不动，按如下时变生成元演化，
\[
 \mathcal L_r
    =\sum_i \big[E_i^2+2F_i E_i-(F_i+D_i\log\theta_s)J_i\big]
            -2 C\cdot D+\sum_{j\in I}Y_j\cdot J_j .              \tag{MTX11}
\]
二阶项用同键同方向同一 Brownian 增量，系数 \(\sqrt2\)。特别 \(V\) 的漂移是 \(2(F-C)\)，对 \(V\) 函数的扩散项为 \(\Delta_V\)。

**核验所有时刻。** 在 \(\theta_s\) 上，方括号的 Haar 伴随逐项为
\[
 E_i^2\theta_s-2E_i^2\theta_s+J_i(E_i+D_i)\theta_s
                       =-D_i^2\theta_s .                         \tag{MTX12}
\]
余项由 MTX9 抵消。因此 \(\partial_r\theta_{T-r}=\mathcal L_r^*\theta_{T-r}\)。任取 \(\delta>0\)，在 \([0,T-\delta]\) 为紧流形上的光滑随机流，系数及导数有界。由解的唯一性或对反向测试函数积分，时刻边缘正是 MTX7。再由各截短解相容得到 \([0,T)\) 的路径。\(V\) 的漂移和噪声在每个格上一致有界，嵌入欧氏空间后其鞅部分有有限二次变差，故 \(V_*=V_{T-}\) 存在，且 \((A,S,V_*)\) 的律等于 \((A,S,G)\)。没有要求 \(Y_j\) 在零时有界或全部私内场有路径极限。原标记在固定外部的 \(x=0\) 墙上，全程保持。

读数为
\[
                 W=\int_0^T\|h_*(U_r,V_r,T-r)\|^2\,dr .          \tag{MTX13}
\]
其 \(A\) 条件均值恰为 NOD11 的 \(R(A)\)。若只求均值，任取时刻的真边缘均可用。求小费用路径所占的比例时须保留共同演化，固定一份原场再对所有噪声积分没有这个性质。

## 4　有限格尾界及系数一

令 \(0<\alpha<1,\ \lambda=\alpha/(1-\alpha)\)。给定 \(A,S\) 后解**只用于证明**的正标量方程
\[
 (\partial_r+\Delta_V+2b\cdot D)u=0,\qquad
 u(T,V)=p(V\mid A,S)/p(V\mid A),                                \tag{MTX14}
\]
右端 \(p\) 表真实未加热的 \(G\) 密度。对 \(S\mid A\) 平均，得 \(E_{S\mid A}u(r,V)=1\) 对每个 \(V\) 成立，因为同一个 \(b\) 不读 \(S\)。令 \(g=D\log u\)。沿 MTX11，
\[
 u(r,V_r)^\alpha \exp[-\lambda\!\int_0^r\!\|h_*\|^2]
\]
的漂移除以自身为
\[
 2\alpha h_*\cdot g-\alpha(1-\alpha)|g|^2-\lambda|h_*|^2
       =-\lambda|h_*-(1-\alpha)g|^2\le0.                       \tag{MTX15}
\]
取 \(\delta\downarrow0\) 时用有界收敛。\(L\) 取在 \((A,S,V_*)\)。初始 \(V_0\) 密度是平移后乘积热核的混合。对 \((S,V_0)\) 按 \(P(dS\mid A)\,dV_0\) 作 Hölder，再用密度幂的凸性，
\[
 E[e^{\alpha L-\lambda W}\mid A]
      \le \left(\int\kappa_T^{1+\lambda}\right)^{n/(1+\lambda)} . \tag{MTX16}
\]
不能在这一步把 \(S\) 也钉死。对每个预定试表单独成立，不能先看 \(S\) 再在大量 \(b\) 中免费选最好的一个。若预先给可数菜单条件权 \(p_j(A)>0,\ \sum p_j=1\)，各自以任意耦合共同计算，给第 \(j\) 项多付 \(\log(1/p_j)\) 即可在指数尾上取并。

\(T\ge1\) 时三球的 \(l(l+2)\) 谱和齐性给
\[
 \|\kappa_T-1\|_\infty\le5e^{-3T}=d_T,\quad
 D(\kappa_T\Vert1)\le\log\int\kappa_T^2\le5e^{-6T}.
\]
前一和首项为 \(4e^{-3T}\)，其余相邻比至多 \(9e^{-5T}/4\)，后一和把时长加倍。在 \(\kappa_T\) 下，\(\log\kappa_T\) 的振幅至多
\(a_T=\log((1+d_T)/(1-d_T))\)。对其对数矩母函数沿 \([0,\lambda]\) 用二阶导不超过 \(a_T^2/4\)。MTX16 的对数至多
\[
 \frac{n}{1+\lambda}(5\lambda e^{-6T}+\lambda^2a_T^2/8)
 \le\lambda\varepsilon,\qquad
 \varepsilon=n\max(5e^{-6T},a_T^2/8).                           \tag{MTX17}
\]
取 \(\lambda=(\sqrt{h/(w+\varepsilon)}-1)_+\) 得 MTX2。特取 \(\lambda=1\)，直接用二阶热积分还得
\[
 P\{L\ge h,W\le w\mid A\}\le \exp[w+5ne^{-6T}/2-h/2].           \tag{MTX18}
\]
当 \(T=\log(2+k)\) 时 \(n=O(k^3)\)，故末时成本为 \(O(k^{-3})\)。由 MTX6、18 先固定 \(h,w\) 取标记限，再增 \(h\)，即得 \(P(H_\epsilon=1,W\le w)=o_{\rm v}(1)\)。各口共用原始场，允许各另走一条辅助路径。它们的初始场、保留的标记和每一路的末端边缘都按原式，有限并集仍保全额。

### 4.1　超过大阈值时逐样本的方向

给任意 \(0<\delta<1\)，取 \(0<\lambda<\delta/(1-\delta)\)，MTX16–17 直接给
\[
 P\{L\ge h,\ W\le(1-\delta)L\mid A\}
 \le\exp\{\lambda\varepsilon-
       [\lambda/(1+\lambda)-\lambda(1-\delta)]h\}.              \tag{MTX19}
\]
系数一可由未知的后验实现，费用是计算它。固定一格，\(m_+,m\) 是按 \(A,S,V\) 和只按 \(A,V\) 的 \(F\) 条件均值。用 \(b=m\)，校正取到 \(C=F-m_+\)。具体地，把私键预先任意排序，在 \((V,N_G,U_{I\setminus G})\) 的 NOD10 乘积底上写
\[
 a_j=\frac{e^{u_j}}{w}\Big(\prod_{i<j}M_i\Big)[w(F-m_+)] .
\]
首因子不读第 \(j\) 个私变量，故 \(e^{-u_j}(I-M_j)a_j\) 求和望远镜到 \(F-m_+\)，因 \(\prod_{i\in I}M_i[w(F-m_+)]=0\)。所有量逐格光滑，热时零端用光滑初值的热半群。这也把 NOD13 的光滑类下确界改为最小值。此处 \(w\) 指内区面权。

此时 \(V\) 本身按真反向热路径走。\(p_s^+,p_s\) 分别为给 \(A,S\) 和给 \(A\) 的加热密度。由 Haar 分部，\(D\log p_s^+=m_+,\ D\log p_s=m\)。将 \(\partial_s p_s^\pm=\Delta p_s^\pm\) 代入 \(\log(p_s^+/p_s)\) 的反向微分，得
\[
 L=L_T+W_*+M,\qquad
 L_T=\log(p_T^+/p_T)(V_0),\quad
 \langle M\rangle_T=2W_*,\quad W_*=\int_0^T\|m_+-m\|^2\,dr.      \tag{MTX20}
\]
\(M\) 是零初连续鞅的末值。\(L_T\) 的正负尾一致紧，由 \(E L_T\le5ne^{-6T}\) 和真信息的负尾。且 \(P(\pm M>\delta W_*+u)\le e^{-\delta u}\) 由指数鞅。在可见事件上，\(W_*/L\) 因而依概率趋一，即对任意 \(\delta>0\)，\(P(H_\epsilon=1,L>0,|W_*/L-1|>\delta)=o_{\rm v}(1)\)。同样的比值上端不适用于随意选的试表。

## 5　每次只需一份原场和一个热时的反查

本节不要求模拟 MTX11。以下 \(P^\to\) 先取一份真场，给该场令 \(V_s=G N_s\)，独立乘积热运动由零走至 \(T\)。定义
\[
 q(s,A,S,V)=\|m_+-b\|^2,\qquad W_b=\int_0^T q(s,A,S,V_s)\,ds.     \tag{MTX21}
\]
MTX2、19 仍成立，因 §4.1 取 \(C=F-m_+\) 后，反向 \(V\) 恰以漂移 \(2m_+\) 走，与正向热路径倒序同律。也可从转移密度 \(\kappa_{s-u}(v^{-1}z)p_u^+(z)/p_s^+(v)\) 直接验证。此时 \(L\) 读在同一份原场的 \(G\) 上。这里 \(b\) 只读 \((s,A,V)\)。

### 5.1　去掉后验和整条噪声路径

固定 \(\zeta>0\) 和 \(b\)。任取光滑 \(\phi(s,A,S,V)>0\)，末值 \(\phi(T,\cdot)\le1\)。允许读外壳 \(S\)。记 \(\mathscr L=\partial_s+\Delta_V\)。任取 MTX8 的向量校正 \(C_j\)，此处对加权力校正。设
\[
 \begin{split}
  Y&=\phi(F-b)-\sum_j C_j,\\
  \mathcal B(\phi,C)&=E_P\phi(0,A,S,G)
       -\int_0^T E_{P,\kappa_s}
           \left[\zeta\|Y\|^2/\phi-\mathscr L\phi\right]_+ ds .
 \end{split}                                                       \tag{MTX22}
\]
右侧积分只需原场与**一个时刻**的独立热变量，可均匀取时刻再乘 \(T\)。不求 \(L\)、内框条件分母或累计费用。逐格有
\[
 \boxed{\quad
 \sup_{\phi,C}\mathcal B(\phi,C)=E^\to e^{-\zeta W_b}.
 \quad}                                                           \tag{MTX23}
\]
对固定 \(b\) 左边是凹目标，\(\|Y\|^2/\phi\) 是二次函数的透视。若同时改变 \(b\)，不可据此宣称联合凹性。

**证明。** 沿正向路径对 \(\phi(s,V_s)\exp[-\zeta\int_0^s q]\) 求导取均值。末值至多 \(e^{-\zeta W_b}\)。漂移的负部受 \([\zeta q\phi-\mathscr L\phi]_+\) 控制。再以 \(E[Y\mid s,A,S,V]=\phi(m_+-b)\) 和条件 Jensen 即得下端。反向取
\[
 \phi(s,v)=E_{s,v}\exp[-\zeta\int_s^T q(u,A,S,V_u)\,du].
\]
它是光滑正函数，逐格有正下界，末值一，\(\mathscr L\phi=\zeta q\phi\)。按 MTX20 前的构造取 \(\sum C_j=\phi(F-m_+)\)，余项恒零，达到等号。对固定格光滑 \(b\)，只用多项式试表也能逼近上确界。先对 \(\phi\) 留严格的正值和末端余量，按所需导数用球谐截断和 \(z=e^{-s}\) 多项式逼近。NOD13 的乘积底逼近给校正的 \(L^2\) 收敛，严格正下界使透视项在 \(L^1\) 中收敛。

可用更大的非负多项式 \(R\) 上包扣项。逐场只需核
\[
 R\ge0,\qquad
 \begin{pmatrix}
       R+\mathscr L\phi&\sqrt\zeta\,Y^\top\\
       \sqrt\zeta\,Y&\phi I
 \end{pmatrix}\succeq0 .                                         \tag{MTX24}
\]
在 \(\phi>0\) 上取 Schur 补即可。把 NOD10 的 \(e^{-u_j}\) 以有限多项式替换时，以 \(|u_j|\le6\beta\) 的 Taylor 余项计入矩阵或整个扣项的统一余量。若 \(\|Y-\widetilde Y\|\le e\)，\(\|\widetilde Y\|\le B,\ \phi\ge c>0\)，扣项再加 \(\zeta e(2B+e)/c\) 即足。正部连续，留严格余量再一致上包，不损逐格上确界。按 NOD15–16 积掉热时和噪声，只余真实 Wilson 多项式矩。这里允许任意严密的逐点上包，未断言一个预定次数的平方和锥足够。

### 5.2　实际要跨过的数

MTX6、18 对每个固定 \(w\) 给 \(P(H_\epsilon,W_b\le w)=o_{\rm v}(1)\)。令 \(w\to\infty\)，即使试表逐格变化，
\[
 \limsup_*\sup_{b,\phi,C}\mathcal B(\phi,C)
       \le 1-p_{\rm vis}(4)\le 1-r/\lim_* Z_4.                 \tag{MTX25}
\]
上确界在极限内可逐格取近优者，因为尾界与表无关。这里 \(r\) 恢复为 §2 首簇重数。若能构造一套可验证的表使 MTX22 严格越过右侧并留固定余量，就排除物理合取。允许所有有限格次序，但必须对真实历史证明余量。即使 \(\mathcal B\) 为负，有限格不等式仍有效。

若只要求一项**关于有界轨道代价的概率上界**，还可用下式代替指数。取 \(0<w_0<\infty\)，取逐格常数 \(B_0>T(6\beta\sqrt n+\sup|b|)^2\)。令 \(H(s,A,S,V,a)\ge0\) 光滑，\(0\le a\le B_0\)，\(H_a\ge0\)，\(H(T,\cdot,a)\ge1_{\{a\ge w_0\}}\)。与标记 \(H_\epsilon\) 无关。取 \(R_*=F-b-\sum C_j\)，则
\[
 \begin{split}
 P^\to(W_b\ge w_0)\le{}&E H(0,A,S,G,0)\\
   &+\int_0^T E_{P,\kappa_s}\sup_{a\in[0,B_0]}
       [\mathscr L H+H_a\|R_*\|^2]_+\,ds .                      \tag{MTX26}
 \end{split}
\]
取下确界为等号。先对 \(a_s=\int_0^s q\) 用链式，按 \(a\) 取上确界后再对校正作条件 Jensen。反向取光滑非降 \(f\downarrow1_{[w_0,\infty)}\)，令 \(H=E_{s,v}f(a+\int_s^T q)\)，并取到 \(R_*=m_+-b\)。漂移为零。若在 \(w_0\) 有原子，须从上逼近。此处标量上确界在**积分内**，不能以某一个冻结的累计数代替。

## 6　真四维反例与排除范围

### 6.1　冻结一份原场可能漏光

同一框内预选 \(j\in I\setminus G\) 距口至少两格及含它的一张内面 \(p\)。给其余键，\(x=(1-\Re U_p)/2\) 在 \(U_j\) 的 Haar 底上为 \({\rm Beta}(3/2,3/2)\)。取
\[
 \delta=e^{-8\beta}/k,\quad m=\lceil k/\delta\rceil,\quad
 c_m=M_j x^m=\frac{(3/2)_m}{(3)_m},\qquad \psi=x^m/c_m .
\]
升阶乘之比给 \(c_m\asymp m^{-3/2}\)。给其余键真条件密度对 Haar 至多 \(e^{12\beta}\)，故
\[
 P(x>1-\delta)\le C e^{12\beta}\delta^{3/2}=O(k^{-3/2}),\qquad
 \psi\,1_{\{x\le1-\delta\}}\le C m^{3/2}e^{-k}.                    \tag{MTX27}
\]
取 \(b=0\)，只用一根键的 NOD10 校正。\(P_k(u)=\sum_{l=0}^k u^l/l!\)，令
\[
 a_j=P_k(u_j)F-\psi M_j(P_k(u_j)F).
\]
有 \(M_j a_j=0\)。未校正掉的向量为
\[
          (1-e^{-u_j}P_k(u_j))F+e^{-u_j}\psi M_j(P_k(u_j)F).
                                                                    \tag{MTX28}
\]
沿原 \(\beta=O(\log k)\) 全部次数、实值上界至多多项式增长，第一项由 Taylor 一致超多项式小。第二项在 MTX27 小帽外亦然。试表随格但预定，且变换随原 \(F\) 的伴随框。固定一份原场再积分 \(s,N\) 得 NOD §4 的 \(\mathcal R(U)\to0\) 依概率，因为这里残差不读 \(s,N\)。该收敛无需假设物理合取。在物理合取下，MTX6 与此收敛说明不能把 MTX2 的 \(W\) 换成 \(\mathcal R\) 使用，不能先对 \(\mathcal R\) 截尾再宣称获得 MTX25 的正向证书。MTX11 中 \(Y_j\) 保留了原地读数缺掉的通量。若只把 \(C\) 从 \(V\) 漂移扣掉而令 \(Y_j=0\)，一般破坏 MTX12。

### 6.2　即使不作物理合取，两条读法也可严格分开

这里检验的是取 \(b=0\) 的绝对费用。把 MTX14 的末值改成 \(p(G\mid A,S)\)，基准为概率 Haar。取
\[
                          L'=\log p(G\mid A,S).
\]
因热半群保 Haar，MTX16–19 仍成立，且可逐 \(A,S\) 使用。下列结论在同一普通 Wilson 圆上只需 \(\beta\to\infty\) 及上述尺寸与热时，
\[
 \frac{L'}{n\log\beta}\longrightarrow 1\quad\text{依概率},\qquad
 \lim_* P\{W<(1-\delta)n\log\beta\}=0\quad(\delta>0,\ b=0).        \tag{MTX29}
\]
MTX29 本身只需 \(\beta\to\infty\)。若同时用 MTX28 的具体表取得静态小值，沿用 §6.1 的 \(\beta=O(\log k)\)，无需物理合取。用 §4.1 的确切校正 \(F-m_+\) 且仍取 \(b=0\) 时，\(W/(n\log\beta)\to1\) 依概率。

**下端。** 记 \(\ell=b_{\rm right}-a\) 为口的格长，\(M=(8k)(32k)\)，\(n=(3\ell-2)M\)。选 \(x=a,\ldots,b_{\rm right}-2\) 的全部 \(xy,xz\) 面，共 \(m=2(\ell-1)M\) 张。给定 \(A,S\) 后在 \(G\) 的积 Haar 底先揭全部 \(x\) 键，随 \(x\) 递增，每张面都引进一根新的 \(y\) 或 \(z\) 键。第一层的横键已在 \(A\) 内给定。因此这些有向面矩阵独立 Haar。写 \(D\) 为其作用 \(1-\Re U_p\) 之和。全圆每键都落在单位元半径 \(\beta^{-1/2}\) 球，给 \(-\log Z_{\rm raw}(\beta)\le C\,\mathrm{Vol}\log\beta\)。负对数配分凹，故 \(E\sum_p(1-\Re U_p)\le-\log Z_{\rm raw}(\beta)/\beta\)。平移不改变每个方向的均值，非负性给 \(E D\le C m\log\beta/\beta\)。取 \(\tau=\log^2\beta/\beta\)，则 \(P(D>m\tau)=o(1)\)。另一方面单球 Haar 上 \(E\exp[-(1-\Re U)/\tau]\le C\tau^{3/2}\)，故
\[
 P\{L'\le v\}\le o(1)+e^v(C'\tau^{3/2})^m.                       \tag{MTX30}
\]
这里先按真 \(P(dA,dS)\) 取条件底，未将任意坏墙的真作用期望替为普通均值。因 \(3m/(2n)\to1\)，这给下端。

**上端。** \(x=a,\ldots,b_{\rm right}-2\) 的所有 \(x\) 键在给 \(A,S\) 后恰为独立 Haar。逐条纵线由固定的左端沿线用内部点规消去，共 \((\ell-1)M\) 个可动内顶点。它们不碰 \(A,S\)。积分时同一内部顶点的所有其它键一同换元。其余 \((2\ell-1)M\) 根逐根揭示，给已知量的每根密度是六钉单键条件密度的正混合。对 \(|s|\le6\beta\)，
\[
 \sup_x \frac{e^{s\cdot x}}{\int e^{s\cdot y}dy}
        \le C(1+\beta)^{3/2} .
\]
在最大点半径 \((1+|s|)^{-1/2}\) 球积分即可。乘起给 \(L'\le(2\ell-1)M\log[C(1+\beta)^{3/2}]\)，正好有同一首项。由 MTX19 得 \(W\) 的下端。最优校正时在 MTX20 中把 \(p_s\) 换成一，\(L_T'\) 的初始负尾和正部均值由同一热核界控制，故等价成立。

**含义。** 给 \(A\) 不给 \(S\) 也有相同的首项，作差只剩 \(L\)。即使真 \(L\) 很小，\(b=0\) 仍要付 MTX29。基准场必须自身能生成正确的短距集中。这里没有假定能用小字典计算该基准。

### 6.3　交叉核查

* [EXI9、25–27](math_tools/handoffs/2026-12-15/physical-current234/README.md) 的入口差流可能正负都有，须区别概率入口与差分入口。比如一步二点，初端 \(\pi=(1,0),\rho=(1/2,1/2), C=1\)，核对角 \(9/10\)。以 \((0,-1/2)\) 出流只付正向短缺给出 \(1/6\)，真实差费用 \(8/21\)。另一类错误是只控制走过的付费边而放任终点。一次强制换名可使付费边费用为零，成功条件需同时限制端点律。
* [ORB1–19](math_tools/handoffs/2026-12-15/physical-orbit234/README.md) 以可回放的随机选择精确实现 WLV4，接缝两行必须选到不同列才收，真输入平均费用不推得对抗输入最坏界。算法精确性和 MTX25 的反向不等式分开。
* [DGS1–2](math_tools/handoffs/2026-12-15/physical-gauss234/README.md) 在三色非紧 Maxwell 与实标量上给出定宽空窗和 \(m=o(k)\) 的假阳性。因此以 WLV1 反查时须固定正物理宽。它不证明同一空窗在 Wilson 上成立。紧致 \(U(1)\) 另有通量和绕数，不能由非紧线性化代替。自由场取长向第一非零动量的横极化时，方盒 \(x_b=Y_b\) 先细化给 \(Y_b E\to2\pi\)，固定 \(Y_b\) 后送 \(x_b\to\infty\) 则为零。
* MTX14–26 的一般热方程没有自动排除共形窗口的群判据。Banks–Zaks 及热边界 \(\mathcal N=4\) 要另核物质权、边界与 BU28，六面力不可原样替换。在本支几何所有正宽随 \(u_j\) 增长，固定 Ising 临界厚度 \(Z_c=1/T_c\) 给 \(Z_c/u_j\to0\)，不在固定正宽试验中。辅助球面热时也不提供物理质量。
* 本轮削去的是一种读法和一项概率损失。MTX25 留下一条原场、有界目标、单时刻可验的具体不等式。没有得到超过 \(1-p_{\rm vis}(4)\) 的真实四维表，没有对其他分支下结论，没有证明统一低温预算或任一新质量隙。
