# 第 190 轮 EX　用内室的一对中心像检验两向相交的墙

2026-12-18。式号 FC。沿[原史输入](../physical-stride168/INPUT.md)、[WR1–23](../physical-window189/RIM.md)、[FP3、7、12、43–48](../physical-polar189/README.md)、[NC4–5](../physical-corridor189/README.md)。

## 结果

* 把内室的真实记录和中心翻转配成一对候选。**同一个原圆、同一个内室、同一外框**，两个方向各用一枚随机票，就能无偏读出两向的条件预测损失。打票时无须输入外部号、移动号的先验或本号最优判决。FC4–10 写出原作用积分。保留内室的无向轨道是这个试验的一部分。
* FC11–17 将每个方向的全部整数内移步宽同时控制在 \(C d/k\)。允许 \(k\) 达到相容格上的实际可用层数。没有逐层累加谱误差，也没有对数损失。FC18–25 把两段差的正部接到这项检验。若可辨变号权无界，则用原核筛出的同一批根上，两向各有一条去常数的慢方向，**同一条外墙函数适用于全部步宽**。内室只需放得下一份。
* FC26–32 给不筛外片的上端判据。对任意一对有界的单墙函数，把它们的和拿来解释两向同时缓慢的内室信号。由解释后剩余的正部，可直接上控可辨变号权。普通原圆的均值只须证到 \(O(1/X)\)，未归一两段差的均值只须证到 \(O(1)\)。这个上端本身仍缺四维真律输入。
* FC33–36 另给一个外框到内室的密度检验。无界权迫使真实内室核在相对于任一共同参考律的高密度部分承担可量化的费用。它不需要解墙算子的谱。

## 1　同一条史及相交边界

四维基本表示 \(SU(2)\) 纯 Wilson，正边底为概率 Haar，反向取逆，正面各一次，\(\Re\) 为半迹。沿同一裸历史、原指定相和共同四体积减法，保留完整的 Gauss 迹、通量、动量、整数重数及尾。\(u_n=2^nu_0\)，空间 \(u_n(4,8,32)\) 上首根归零的热迹为 \(K_n\)。工作方圆四边 \(La_{\rm lat}=16u_n\)，各周记一，普通 S1 全尾取
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\{K_n(1)K_n(3)/K_n(2)^2-1\}=O(1),\quad
 \mathcal X=\operatorname{Tr}W_1=X+O(1),\quad
 dP=Z_P^{-1}e^{-\beta\sum_p(1-\Re U_p)}\,dU .
 \tag{FC1}
\]
每个有限物理前缀先定布局、固定分母和精度，取足够晚的参考外盒及相容细格，先加细再扩外盒，最后增长物理层。只对正物理距离的固定布局调用上游热估计。以下网格的精细部分在每个有限原格上直接做条件积分。\(X\) 没有改作格边数。

记 \(T=(T_0,T_1)\) 为 \(t=0,1/8\) 两张完整原片，把 [SS12](../physical-sheet186/JUMP.md) 的 \(F=F_t\) 直接置于这两端。若先用其它固定片对，改号费 \(O(1/X)\)，在固定正精度的界中可略降门槛。取 \(g\in\mathbf F_2^3\) 的片上平坦中心作用 \(C_g\)。仅计 \(gi\ne i\)，\(a_i=a_{ig}=a_{gi,g}\) 为 [SS21、26–27](../physical-sheet186/RATES.md) 的真实一次变号权，\(\sum_i a_i^2\le C\)。写 \(P_i=P(\cdot\mid F=i)\)，先验 \(p_i=P(F=i)\)。按 [NT4](../physical-transfer188/README.md) 小于 \(c/X\) 的先验只有常数个，连搭档可付 \(O(1)\) 权。先验为零的行不进入条件积分。两个概率的 TV 是事件上确界，\(\|\cdot\|_{\rm var}\) 是变差质量。

取 \(Y\) 为内矩形 \(R_0\) 的整份原边，\(R_0\Subset R_*\)，两矩形均为 \(t,x\) 的区间乘上绕满的 \(y,z\)。时间支撑位于 \((0,1/8)\) 中一条宽严格小于 \(1/16\) 的弧，沿 \(x\) 留固定正空隙。各处留固定舍入余量。任一内报告的可辨权由这份全记录的可辨权控制。定义
\[
 \rho_i=P_i^Y,\quad \partial_i=\rho_i-\rho_{gi},\quad
 d_i=\tfrac12\|\partial_i\|_{\rm var},\quad
 S_\delta=\{i:gi\ne i,\ d_i\ge\delta\},\qquad
 W_\delta=\sum_{i\in S_\delta}a_i,\quad 0<\delta\le1 .
 \tag{FC2}
\]
整条原圆等变给 \(\rho_{gi}=(C_g)_*\rho_i\)。纯 \(x\) 作用的缝放在空隙，\(d_i=0\)。以下取在 \(Y\) 上确有翻转的截口。一般记录若先作了非等变投影，先在其原边上取 FC2。

按 WR4 在两矩形之间放严格嵌套的区间 \(I_0,\ldots,I_k\) 和 \(J_0,\ldots,J_k\)，内室与最内切口仍隔固定正距。下标 \(0,0\) 的框包住 \(R_0\)。所有层只占四条预留的固定侧带。记
\[
 R_{ab}=I_a\times J_b\times\mathbb T^2,\quad
 D_{ab}=\partial R_{ab},\quad
 H_a=\partial I_a\times J_*\times\mathbb T^2,\qquad
 V_b=I_*\times\partial J_b\times\mathbb T^2 .
 \tag{FC3}
\]
墙取其上的全部切向原边，保留原标架。角上 \(y,z\) 边同时属于两墙，按同一变量积分。沿 \(x\) 内移时公共墙 \(C_x=H_a\)，沿 \(t\) 内移时 \(C_t=V_b\)。延长部分始终在当前闭矩形外或边界上。记 \(\widehat C_x\) 为装下所有 \(H_a\) 的两条固定厚横带，\(\widehat C_t\) 为装下所有 \(V_b\) 的两条固定厚竖带。两种分别与 \(Y\) 在时间或空间隔开正距。\(\widehat C_\nu\) 只用来统一估计，**不给它做矩形内部的条件**。

### 对 WR 的核对

1. WR1–8 的公平轨道、两次投影及角点成立。两端在闭矩形、至少一端在严格内部的原边划作内部。带有这种边的基本面含严格内点，该面各坐标只跨一步，故全在闭矩形内。其余纯边界边恰在四侧的切向边中。给定 \(D_{ab}\) 后，内部只看这些原面，给外部再加号或轨道都不改变核。原稿中对**外部号**的后验若加上延长墙，后验一般会改变。WR6 把小框后验的平方增量写成上界是必要的。
2. WR9 的两个法向用不同的单墙报告，竖墙须用 NT24h 的窄 \(x\) 向和短时间窗。WR10 的行列计数对奇数 \(k\) 也成立。WR11 用 \(h'^2\) 支付两项低方差，WR12–13 由投影得到。WR14 的亲和度不等式及 WR15 的逐点消元均成立。WR16–17 用的先验是给公共墙后的真实外墙边缘。若只读有限个墙位，原有常数成立。
3. WR18–20 的反向投影成立。WR21–23 在确有相应的正隙和放置余量时成立。还有一种不增室的做法。对 \(\mu_i=(P_i+P_{gi})/2\)，把本号最优读数取作 \(\phi_i=\operatorname{sgn}(d\partial_i/d(\rho_i+\rho_{gi}))\)，平局取零。两号的均值恰为 \(\pm d_i\)。由 [XD67](../physical-diagonal176/MULTI.md) 和 NC4，将 \(Y\) 分别与两套 \(\widehat C_\nu\) 在给号后分开。固定误差下只有常数个例外号。若 \(B\) 为号方向，\(s=E[B\mid C_\nu]\)，则对 \(b=E[\phi_i\mid D_{ab}]\) 有
   \(\operatorname{Var}(b\mid C_\nu)\ge d_i^2(1-s^2)+2d_i E[(B-s)(\phi_i-d_i B)\mid C_\nu]\)。
   这是用 \(d_i(B-s)\) 对 \(b-E[b\mid C_\nu]\) 配平方，再用内核。末项的平均绝对值由前述分开误差控制。固定墙位用 WR9，故两向可同时保住接近 \(d_i^2\) 的方差。这一补充仍按号选 \(\phi_i\)。下面改在内室本身做两点试验。

## 2　把号从条件积分和检验中一起去掉

将 \(y,C_g y\) 作为一份无向轨道 \(W=[Y]\)。按固定的原边、矩阵坐标次序作字典序选择，定代表 \(y_+(W)\) 和 \(y_-(W)=C_g y_+(W)\)。\(Z=\pm1\) 表实际观察到哪份。这里的 \(Z\) 是内室方向，和外部号的方向不同。所取原边有一条被乘 \(-1\)，作用无固定点。对给定的 \(D=D_{ab}\)，用真实内部 Wilson 核 \(K_D\)，相对于 \(Y\) 的概率 Haar 底写密度 \(k_D\)。对 \(Y=y_\pm\) 固定，把其余内部边按概率 Haar 积去，令
\[
 B_\pm(D,W)=\int\exp\!\left[-\beta\sum_{p\,\text{触及内部边}}
                                  (1-\Re U_p)\right]_{Y=y_\pm}\,dU_{\rm free},
 \qquad
 A_{ab}=\frac{B_+-B_-}{B_++B_-}
       =\frac{k_D(y_+)-k_D(y_-)}{k_D(y_+)+k_D(y_-)} .
 \tag{FC4}
\]
有限格上两数严格正。给 \(W\) 的底是等权双点，故不需雅可比修正。若换代表，\(Z,A\) 同时换号。用相同原格在矩形外乘任意非负可积权，记所得非零有限测度为 \(Q\)，条件期望按其归一版本。权可以只看 \(T\) 或 \(F\)。令 \(\mathcal F_{ab}\) 为所有非内部边和 \(W\) 生成的域。由原面分解，
\[
 A_{ab}=E_Q[Z\mid\mathcal F_{ab}]=E_Q[Z\mid W,D_{ab}],\qquad
 |A_{ab}|\le1,\qquad
 \int A_{ab}^2\,dP_i\ge d_i^2 .
 \tag{FC5}
\]
最后一式因 \(E_{P_i}|E_{P_i}[Z\mid W]|=d_i\)，用塔式和 Jensen。现在可以加入延长公共墙，\(A_{ab}\) 不变。原因是目标在内部。即使给 \(W\) 改变了内部边缘，外部仍只经闭边界进入。

固定一行或一列，方向下标写 \(j\)，另一下标不动。较内框记 \(j-d\)，\(1\le d\le j\)。域 \(\mathcal F_j\) 随 \(j\) 缩小，给 \(W,D_j\) 时小框上的积分仍只需原内部核。因而
\[
 \begin{split}
 L_{j,d}&=E_Q[(A_{j-d}-A_j)^2\mid\mathcal F_j]
     =E_Q[A_{j-d}^2\mid W,D_j]-A_j^2,\\
 E_Q[A_{j-d}\mid\mathcal F_j]&=A_j,\qquad
 L_{j,d}=L_{j,1}+E_Q[L_{j-1,d-1}\mid\mathcal F_j],\qquad L_{j,0}=0 .
 \end{split} \tag{FC6}
\]
这个 \(L\) 是同一原格的有界函数，取值在 \([0,1]\)，**完全不依赖外部权**。下文用 \(L_{\nu,d}\) 表在所选 \(a,b\) 的两个方向各取一次。

### 每向只用一票

一票在给定框和 \(W\) 后，以 \(B_\pm/(B_++B_-)\) 抽出 \(\widehat Z\)。一种有限实现是先给两个候选等概率，另对全部自由边提议独立 Haar，按 FC4 的指数接受，失败时连候选重提。若共有 \(N\) 张触及面的正向计数，单次接受率至少 \(e^{-2\beta N}\)。这是可定义性和有限代价，未给实用速度。

从同一根取 \(Z,W\) 和各层真边界。各向独立掷公平的 \(J_\nu=\pm1\)，正时在内移框投票，负时在当前外框投票。两方向各读
\[
     D_\nu=2J_\nu Z\widehat Z_\nu,\qquad
     P_\nu=(1-J_\nu)Z\widehat Z_\nu .
 \tag{FC7}
\]
给整根后只平均票和私币，有 \(E[D_\nu\mid\text{根}]=Z(A_{j-d}-A_j)\)。再给 \(W,D_{ab}\) 平均真实内部，
\[
 \boxed{\qquad E_Q[D_\nu\mid W,D_{ab}]=L_{\nu,d},\qquad
                E_Q[P_\nu\mid W,D_{ab}]=A_{ab}^2 .\qquad}
 \tag{FC8}
\]
用 \(E_Q[ZA_{j-d}\mid\mathcal F_{j-d}]=A_{j-d}^2\) 即得。没有把两向的条件概率相乘。一对票只估一个预定步宽的两个均值。门槛、最大值和正部要对实际条件均值做，不能直接用单票代入。

再给公共墙和轨道，写
\[
 \mathcal G_x=\sigma(W,H_a),\quad\mathcal G_t=\sigma(W,V_b),\quad
 s_\nu=E_Q[Z\mid\mathcal G_\nu],\quad v_\nu=\operatorname{Var}_Q(A_{ab}\mid\mathcal G_\nu),
 \qquad \ell_{\nu,d}=E_Q[L_{\nu,d}\mid\mathcal G_\nu].
 \tag{FC9}
\]
在固定的 \(\mathcal G_\nu\) 上，\(s_\nu\) 也是本行或列每一层 \(A_j\) 的均值。外墙上令 \(f_\nu=A_{ab}-s_\nu\)，令 \(\mathcal P_{\nu,d}\) 对给定公共墙、轨道及内移墙作条件期望。基准测度在整个操作中都用同一 \(Q\)。由最佳平方预测不劣于直接取 \(A_{j-d}-s_\nu\)，
\[
 \|f_\nu\|^2=v_\nu,\qquad |f_\nu|\le2,\qquad
       0\le v_\nu-\|\mathcal P_{\nu,d}f_\nu\|^2\le\ell_{\nu,d}.
 \tag{FC10}
\]
这里给定了内室的无向轨道，内部过渡核也要按 \(W\) 重加权。FC10 不宣称未给轨道的 WR8 算子有同一个范数。

## 3　两向、所有内移宽度、同一根

令 \(k\ge2\)，独立均匀取 \(a,b\in\{\lceil k/2\rceil,\ldots,k\}\)，记平均为 \(\mathbb E_{a,b}\)。定义
\[
 U_\nu=\max_{1\le d\le j}\frac{k}{d}L_{\nu,d},\qquad
 V_\nu^{\rm loss}=\max_{1\le d\le j}\frac{k}{d}\ell_{\nu,d},
 \qquad j=b\ (\nu=x),\quad j=a\ (\nu=t).
 \tag{FC11}
\]
任取 \(z>0\)。在一行用 \(u=z/k\)，令 \(M_j=\max_{0\le d\le j}(L_{j,d}-ud)\)。FC6 的递推给
\[
    M_j+u{\bf1}_{M_j>0}\le L_{j,1}+E_Q[M_{j-1}\mid\mathcal F_j],
    \qquad M_0=0 .
 \tag{FC12}
\]
在正值时对达到最大值的正步宽扣去第一步，余下由前一层最大值的条件期望支付。零值时右边非负。这一步不把未来的最优步宽当成预定。取期望相消，
\[
 u\sum_{j=1}^k Q^\circ\{M_j>0\}
 \le\sum_{j=1}^k E_Q L_{j,1}=E_Q A_0^2-E_Q A_k^2\le1,
 \qquad Q^\circ=Q/Q(1).
 \tag{FC13}
\]
对 \(\ell\) 也成立。因 \(\mathcal G_\nu\) 固定于整行或整列，给它后 \(\ell_{j,d}=\ell_{j,1}+\ell_{j-1,d-1}\) 逐点成立。对后半网格平均并合并两向，
\[
 \boxed{\quad
 \Pr_{Q^\circ,a,b}\{\max_\nu U_\nu>z\}\le4/z,\qquad
 \Pr_{Q^\circ,a,b}\{\max_\nu V_\nu^{\rm loss}>z\}\le4/z .\quad}
 \tag{FC14}
\]
可在四侧预留带内每次各移一个偶格步，取 \(k=\lfloor cL\rfloor\)，\(c>0\) 固定充分小。FC12–14 只用原格塔式，不需要在 \(1/k\) 处估热迹。若只考察 \(U_\nu\)，可直接在 **每个** \(P_i\) 下应用 FC14。于是
\[
 i\in S_\delta\quad\Longrightarrow\quad
 \Pr_{P_i,a,b}\{A_{ab}^2\ge\delta^2/4,\ \max_\nu U_\nu\le16/\delta^2\}
       \ge \delta^2/2 .
 \tag{FC15}
\]
下端只用 FC5 和 \(A^2\le1\)。对真正的去常数慢方向还须处理公共墙可能已经解释了全部信号的情形。

### 单墙的有符号费用

令 \(0\le w_i\le a_i\) 任意，\(m=\sum_i w_i\)，\(\Sigma=\sum_i w_i P_i\)。权无须在二点轨道上相等。对任何 \(|f|\le1\) 有
\[
  \left|\int Z f(W,\widehat C_\nu)\,d\Sigma\right|
         \le C(1+\sqrt m),\qquad \nu=t,x .
 \tag{FC16}
\]
取 \(h(c,y)=Z(y)f([y],c)\)，对 \(y\) 为奇。先将 \(P_i^{\widehat C_\nu,Y}\) 改成本号的边缘积。横带分时，按 XD67、NT4 只费常数。竖带分空间，可从矩形外面绕回把两条竖带包成一条弧，和 \(Y\) 仍有两道正隙。记联合减边缘积为 \(\Delta_i\)。FP3 不带侧信息时直接给 \(X\sum p_i(\Delta_i h)^2\le C\)。故在正常号上用 \(\sum_i w_i^2\le C\) 即只费常数。这里 \(h\) 是所有行共用的，允许按墙内的实际数据变化。NC4 另可给固定精度版本。

记 \(\tau_i=P_i^{\widehat C_\nu}\)。积表上的剩余是 \(\tfrac12\sum_i w_i\int\partial_i h_c\,d\tau_i(c)\)。FP12 用 \(Y\) 作两份窗，\(\widehat C_\nu\) 作侧信息。侧信息原先与 \(Y\) 的时间支撑可以交叠，使用的是它自己的条件行，证明中将它整段另行平移，按 [XD9](../physical-diagonal176/CUTS.md) 反读即可。此处三份记录各自宽 \(<1/16\)，都有同一条 \(x\) 空隙。FP12 的侧信息取竖带**原支撑**，不读此前用作分隔的包络。对平方表测 \(h_c\otimes h_c\)，得到
\[
 \left|\sum_i w_i\int\partial_i h_c\,d\tau_i\right|^2
 \le m\sum_i a_i\int(\partial_i h_c)^2\,d\tau_i\le Cm .
 \tag{FC17}
\]
于是 FC16。两条固定厚带一次给所有横墙或所有竖墙的测试，常数不含 \(k\)。此处没有给整张相交框套单墙结论。若 \(w_i=a_i\) 全取，第一份窗直接取侧信息，第二份取 \(Y\)，在 [FP7 及其单窗翻转](../physical-polar189/README.md) 中只需一份 \(Y\)，主项已是纯奇，故 FC16 还可改成 \(O(1)\)。分开后的两份窗在时间上另行布置，缝不越过其标架。

## 4　用真实两段差筛出可辨的根

第一段 \(T=(0,1/8)\) 包住外框，第二段端片为 \(3/8,1/2\)，再移 \(h=1/8\)，闭合缝置于 \(7/8\)。按 FP43–45，\(\omega_{r+h},\omega_r\) 都是同一普通配分作分母的扭转推前，保留四张完整原片，后段坐标反读。取正部时先保持四片完整，
\[
 \lambda(dT)=\frac{\mathcal X}{h}
           \big[(\omega_{r+h}-\omega_r)_+\big]_T(dT),\qquad
 \mathcal B(dT,dU)=\lambda(dT)P(dU\mid T),\qquad
 \left\|\mathcal B-\sum_i a_iP_i\right\|_{\rm var}\le C .
 \tag{FC18}
\]
两段跨度都是 \(1/8\)，两隙先为 \(1/4,1/2\)，后为 \(3/8,3/8\)。若端片值是 \(x_0,x_1,y_0,y_1\)，正部的密度为共同的 \(W_{1/8}(x_0,x_1)W_{1/8}(y_0,y_1)/h\) 乘
\[
  [W_{3/8}(x_1,y_0)W_{3/8}(y_1,C_gx_0)
   -W_{1/4}(x_1,y_0)W_{1/2}(y_1,C_gx_0)]_+ .
 \tag{FC19}
\]
桥内重抽取原条件律。FC18 的末式直接由 FP43 的端片比较延拓，因为 \(F\) 已是 \(T\) 的函数。补弧只用于定义完整的普通根。没有对两张扭转表各自归一，也不把投影后才取正部的值用于 FC18。

设 \(Q_T^Y=P(Y\in\cdot\mid T)\)，用给定两端的普通真桥，置
\[
 d(T)={\rm TV}(Q_T^Y,(C_g)_*Q_T^Y),\qquad
 \sum_i a_i E_{P_i}|d(T)-d_i|\le C,\qquad
 \left|\int d(T)^q\,d\lambda-\sum_i a_i d_i^q\right|\le C_q\quad(q\ge1).
 \tag{FC20}
\]
确实，\(T\) 两张片和 \(R_*\) 可放在三个固定正隙时段，按 XD67 给号分开后把两片改回真实联合边缘。所得无权行误差和在正常号上为 \(O(1)\)。由于 \(F=F(T)\)，该项控制 \(\sum_i a_i E_{P_i}{\rm TV}(Q_T^Y,\rho_i)\)。中心推前再付一次，FC18 给最后一式。这个计算也可以用 \(E[Z\mid W,T]\) 的绝对值在给定 \(T\) 后积分。

任意 \(0<\tau\le1\)，取 \(G=\mathbf1_{d(T)\ge\tau}\)，\(Q=G\mathcal B\)，\(m=Q(1)\)。则
\[
 W_{2\tau}-C_\tau\le m\le W_{\tau/2}+C_\tau,\qquad
 E_Q A_{ab}^2\ge\tau^2\quad(m>0).
 \tag{FC21}
\]
超过一的门槛按空集。前两项用 FC20，末项给 \(T\) 后用 FC5 的同一 Jensen 证明。\(G\) 只用于按真端片筛选，后面的 FC28 不要求这个筛选。尤其不要求 \(W_\delta/D_g\) 有正下端。

将 \(Q\) 投到 \(R_*\) 内，按 FC18 和 XD67 可在变差质量 \(O(1)\) 内换成 \(\Sigma\)，权为 \(w_i=a_iE_{P_i}G\)。它们的和为 \(m+O(1)\)。因此按 FC16，在每个框上
\[
 \int |s_\nu|\,dQ\le C(1+\sqrt m),\qquad
 \int s_\nu^2\,dQ\le C(1+\sqrt m).
 \tag{FC22}
\]
取 \(f=\operatorname{sgn}s_\nu\) 即得。没有逐个连续墙值除以小概率。

取 \(c=\tau^2/8\)，\(z=64/\tau^2\)。在 \(\{v_\nu<c\}\) 上 \(A_{ab}^2\) 的归一积分至多 \(c+E_Q s_\nu^2\)。在 \(\{A_{ab}^2<c\}\) 上至多 \(c\)。再用 FC14 去掉两种损失的超标事件，合计至多 \(8/z\)。由 FC21 和 \(A_{ab}^2\le1\) 得
\[
 \boxed{\quad
 \Pr_{Q^\circ,a,b}\!\left\{
 \begin{array}{l}
 A_{ab}^2,v_x,v_t\ge\tau^2/8,\\
 L_{\nu,d},\ell_{\nu,d}\le64\tau^{-2}d/k
       \quad(\nu=t,x,\ 1\le d\le j)
 \end{array}\right\}
 \ge\frac{\tau^2}{2}-C\frac{1+\sqrt m}{m}.\quad}
 \tag{FC23}
\]
故在同一事件上，对 FC10 的同一个外墙输出有
\[
  1-\frac{\|\mathcal P_{\nu,d}f_\nu\|^2}{\|f_\nu\|^2}
                  \le512\,\tau^{-4}\frac{d}{k}
   \quad(\nu=t,x,\ 1\le d\le j).
 \tag{FC24}
\]
有限原格上给 \(\mathcal G_\nu\) 的外墙先验要用 FC18–21 的筛选表。不能把它改成任一自由边界的先验。FC23 也给一个直接的计数式。以 \(N_\tau\) 为 FC23 括号内事件按 \(Q\) 的未归一质量，对框位平均，零质量时置零。由 FC21、23 和吸收平方根项，
\[
                W_{2\tau}\le C_\tau(1+N_\tau),\qquad
                N_\tau\le W_{\tau/2}+C_\tau .
 \tag{FC25}
\]
其中的换档很重要。门槛上若有原子，FC20 没有给同一门槛的双向常数误差。

## 5　不筛外片的普通原圆上端

固定 \(B\ge0\)，\(z=16(1+4B)/\delta^2\)。只用一根的 \(W,D_{ab},H_a,V_b\) 和原内核，写 \(A=A_{ab}\)，\(E=\{\max_\nu U_\nu\le z\}\)。给两个实函数 \(f_x(W,H_a),f_t(W,V_b)\)，各自绝对值至多 \(B\)，允许依格、\(a,b\) 重新选择。定义
\[
 R_f={\bf1}_E[A^2-2A(f_x+f_t)]_+,\qquad
 0\le R_f\le1+4B,\qquad R_f\le{\bf1}_E(A-f_x-f_t)^2 .
 \tag{FC26}
\]
这里没有给 \(T\)，也不按号或轨道号选函数。对 \(Q=P\) 或 FC18 的 \(\mathcal B\)，只需它在 \(R_*\) 中的推前，取
\[
          J_Q=\inf_{f_x,f_t}\mathbb E_{a,b}\int R_f\,dQ .
 \tag{FC27}
\]
可用任何选定函数的实际积分取代下式右边相应的下确界。若计算条件损失过贵，去掉 \({\bf1}_E\) 也是上界。主判据为
\[
 \boxed{\qquad
 W_\delta\le C_{\delta,B}\left[1+
                \min\{J_{\mathcal B},\sqrt{XJ_P}\}\right] .
 \qquad} \tag{FC28}
\]
普通原圆可从头到尾只用 \(P\)，无需计算 \(d(T)\) 或任何缝。另一项只在端点上用未归一两段差。两种上界中任意一种成立即够。允许预先挑选 \(k\)，也可对所有允许的整层数取下确界，常数一致。

**证明。** 只在证明中令 \(\Sigma=\sum_{i\in S_\delta}a_iP_i\)，质量 \(w=W_\delta\)。由于 \(f_\nu\) 对当前的 \(\mathcal F_{ab}\) 可测，FC5、16 直接给
\[
 \int A^2\,d\Sigma\ge\delta^2 w,\qquad
 \left|\int A f_\nu\,d\Sigma\right|
       =\left|\int Z f_\nu\,d\Sigma\right|\le CB(1+\sqrt w).
 \tag{FC29}
\]
若将 \(f_x,f_t\) 合成可任读整框的一个函数，这一步就没有依据。先按未截断的算式积分，再按 FC14 支付 \(E^c\) 的质量。故
\[
 \mathbb E_{a,b}\int R_f\,d\Sigma
       \ge\delta^2 w-CB(1+\sqrt w)-4(1+4B)w/z
       \ge\tfrac12\delta^2 w-C_{\delta,B}.
 \tag{FC30}
\]
不需要判断两个单墙大值事件是否相交。\(R_f\ge0\)，故 FC18 给同一积分在 \(\mathcal B\) 下的下端，只多付常数。普通原圆则写 \(r_i=\mathbb E_{a,b}E_{P_i}R_f\)，对正常号用
\[
 \left(\sum_{i\in S_\delta,\ p_i\ge c/X}a_i r_i\right)^2
 \le C\sum_{p_i\ge c/X}r_i^2
 \le C(1+4B)X\,\mathbb E_{a,b} E_PR_f .
 \tag{FC31}
\]
加回常数个小先验号，分别取下确界即得 FC28。右端的 \(X\) 与热秩来自同一条史。

**如何给出可复算的上端或下端。** 对有限分箱，可把各个 \(f_\nu\) 的值作为区间 \([-B,B]\) 上的变量。每个根的费用用一个非负变量支配 FC26 方括号内的仿射式，按根权求和再最小化。若只对函数的输入分箱，且根积分确知，所得是 FC27 的上界。对有限正表还可取 \(0\le h\le {\bf1}_E\) 给下界。记 \(Q'\) 是框位平均和 \(Q\) 的乘积，\(L_\nu=(a,b,W,C_\nu)\) 为投影。则
\[
 J_Q\ \ge\ \int h A^2\,dQ'
     -2B\sum_{\nu=x,t}\|(h A Q')_{L_\nu}\|_{\rm var}.
 \tag{FC32}
\]
逐点用 \([u]_+\ge hu\) 在 \(E\) 内代入即可。有限表对此下端取最大即相等，因 \(h\) 与两组函数值在有限长方体内，目标是双仿射，有限极小极大给交换。连续原场只需要不等式。有限生产样本的经验最优值不自动给真律的上界。

## 6　外框到内室的密度费用

墙上常见的另一个障碍是内室核相对于公共基准有很高的尖峰。以下对任一固定外框成立，连内移也不需要。设 \(\pi\) 是 \(Y\) 上中心不变的参考概率，取概率 Haar 或 \(P^Y\) 都可。假定在每个有限格以下密度平方可积，积分允许先按该格的有限上界计算。记
\[
 b_D=\frac{dK_D}{d\pi},\qquad p_i^Y=\frac{d\rho_i}{d\pi},
 \qquad \Gamma_M(D)=\int b_D(b_D-M)_+\,d\pi,\quad M>0 .
 \tag{FC33}
\]
\(p_i^Y\) 是密度，\(p_i\) 仍为原号先验。对任意移动号子集 \(S\) 设 \(w=\sum_S a_i\)。则
\[
 \boxed{\qquad
  2\sum_{i\in S}a_i d_i^2
       \le C M\sqrt w+\sum_{i\in S}a_i E_{P_i}\Gamma_M(D) .
 \qquad} \tag{FC34}
\]
证明。\(D\) 本身可作为 FP12 的侧信息，此时仍在单独的时间位置放两份 \(Y\)。像 FC17 那样取 \(h_D=b_D\wedge M\)，得 \(|\sum_S a_i E_{P_i}\partial_i h_D|\le CM\sqrt w\)。由内核，\(p_i^Y=E_{P_i} b_D\)。中心不变性与 Cauchy 给
\[
 \int (p_i^Y-p_{gi}^Y)p_i^Y\,d\pi
    =\tfrac12\int(p_i^Y-p_{gi}^Y)^2\,d\pi\ge2d_i^2 .
 \tag{FC35}
\]
截去的余项上界为 \(\int p_i^Y E_{P_i}(b_D-M)_+\,d\pi\)。对每个 \(y\)，非负随机变量及其非降函数的协方差非负，用两份独立副本相减再相乘即得。故余项至多 \(E_{P_i}\Gamma_M\)，证毕。\(\Gamma_M\) 一般无统一有界性，不能用 FC18 的 TV 误差直接换它。

取 \(S=S_\delta\)，\(w\to\infty\) 时令 \(M=c_\delta\sqrt w\) 且 \(Cc_\delta\le\delta^2\)，便有 \(\sum_S a_i E_{P_i}\Gamma_M\ge\delta^2 w\)。反之，任意固定 \(M\)，正常号的余项用 Cauchy 和 NT4 支付，小先验号直接在 FC34 前剔除，得到
\[
 W_\delta\le C_\delta\Big(1+M^2+
            \sqrt{X E_P\Gamma_M(D)^2}\Big) .
 \tag{FC36}
\]
特别，若存在每格共同的参考概率使 \(b_D\le M\) 一致成立，就能排除这项可辨权发散。这里的共同参考不能依 \(D\) 挑选。有限格正性没有提供这个一致上端。

## 7　有限反查与物理边界

**两向的一次量级。** 取相互独立的公平 \(H_k,V_k\)，令外部位 \(B=H_kV_k\)，沿两条臂向内各乘独立误差位，均值 \(r=1-1/(4k)\)，即 \(H_{j-1}=H_j E^h_j\)，\(V_{j-1}=V_j E^v_j\)。内报告 \(Z=H_0V_0 E\)，\(E\) 独立、均值 \(\rho=3/4\)。翻转全部 \(H\) 及 \(Z\)，轨道 \(W\) 是常量。单臂与 \(Z\) 在给 \(B\) 后独立，单臂也不辨 \(B\)。合看两臂 \(A_{ab}=\rho H_aV_b r^{a+b}\)，两给号行的 TV 是 \(\rho r^{2k}\ge3/8\)。向内 \(d\) 步的 \(L\) 为 \(\rho^2 r^{2(a+b-d)}(1-r^{2d})\)，一步的相对损失具有 \(1/k\) 量级。对任意单臂函数之和，\(E[A(f_x+f_t)]=0\)。因此单靠投影、两个盲臂及共同两票不能改成更小的普遍量级。此表没有四维 Wilson 的多向磁行或任意多号的 FP12 费用。

**格点反查。** [check.py](check.py) 沿周期四维边图逐面验证 691,200 个基本面及 7,680 次角边的双墙归属。另在正权稀疏方格枚举 262,144 个状态，内室有两自旋，轨道非平凡，格内保留角面耦合，给外部作正倾斜。逐格对照给外部、给真边界、保留轨道、去掉轨道和加长墙的结果。外部号的后验确可因加长墙而改变。其他复算含非均匀概率树上的 12,525 个最大值递推、1,225 对有理票、384 个单墙平方检验、4,300 个两向内移、512 组密度截断及 128 个四端点格。数值方格和超越函数只作浮点核对，未生成四维生产样本。

物理对照沿 [FP §9](../physical-polar189/README.md)、[NC §5](../physical-corridor189/README.md) 的同一输入。

* 紧 \(U(1)\) 每个固定物理盒先加细，\(\beta=B_0\log(1/a_{\rm lat})\)，\(B_0>8\)，保留磁分量。令 \(v_s=\coth(\pi s/32)\)，一色或三独立色 \(q=1,3\)，则 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^q<1\)。连续平坦角不能用两张离散票替代。
* 固定耦合三色 Maxwell 保留整数电磁通量，空间 \((x,Y,Z)\)，热周 \(\varrho x\)。每个形状先连续化，\(a_{\rm lat}E_\gamma=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\)。固定 \(Y,Z\) 延长 \(x\)，热秩有界，\(YE_\gamma\to0\)。固定 \(Z\) 而 \(x=Y\to\infty\)，\(YE_\gamma\to2\pi\)，通量因子 \([x/(\varrho Z)]^3\) 的三时比为 \(64/27\)。同比方盒的反动量双模 \(4\pi<32\)。
* 伴随 Banks–Zaks 候选及热边界 \(\mathcal N=4\) 若有固定形状有限归零共形热迹，热秩有限。两不同正热根 \(u,v\) 和重数 \(p,q\) 对三迹差贡献 \(pquv(u-v)^2\)。两味伴随 Dirac 的形式两圈零点 \(1/20\) 没有决定真实红外相。热 \(\mathcal N=4\) 的平坦方向、正热迹及换向反周期自旋结构另查，周期超迹不能代用。
* 固定 \(Z=Z_c=1/T_c\) 的三维 Ising 解禁闭临界满足 \(Z_c/u_n\to0\)。固定裸热层数则 \(N_\tau a_{\rm lat}\to0\)。两者均离开同比形状。裸格 \(p=\pi/2\) 双模给 \(8\sin^2(p/2)=4\)，最低模 \(4\sin^2(\pi/L)\ll1/\beta\) 不能据此截掉。条件票、\(k\) 及 FC24 都没有物理质量单位。保留[原式 (29)、(54)–(60)](../physical-stride168/INPUT.md) 的同色保和、共同 Gram、两种时间、\(d\chi\)、有序色括号及所有混合项。

**未证项。** FC28 和 FC36 的右端仍待在真实四维加细史上作一致上控。哪怕每个 \(W_\delta\) 都有界，所有移动号在这只厚窗上都不可辨仍容许 \(D_g=\sum_i a_i\) 增长。本文未证明 \(D_g=O(1)\)、S1 无界支退出、单尺度 32 或指定相物理正隙。

## 8　复算

在本目录或项目根分别执行

~~~bash
python3 -IB check.py --lean
python3 -IB math_tools/handoffs/2026-12-15/physical-cap190/check.py --lean
~~~

[Audit.lean](Audit.lean) 使用只读 Lean 4.32.0 和 Mathlib 缓存，核验 48 条有限引理，警告作错并逐条检查公理。最大值包络的标量步骤、有限和伸缩、两票、平方表及截断在核验内。原作用条件分解、上游谱与多向桥估计、可测选取及极限仍由正文和所引资料承担。

有现成的有限四端点表时，在本目录可另行复算 FC18–21。

~~~bash
printf '%s\n' '{"earlier":[[3,1],[1,3]],"later":[[2,2],[2,2]],"bridge":[["3/4","1/4"],["1/2","1/2"]],"h":"1/8","tau":"1/2"}' | python3 -IB check.py --gate -
~~~

前两表为同尺度的 \(\mathcal X\omega_r,\mathcal X\omega_{r+h}\)，行是第一段两端，列是第二段两端。`bridge` 各行给第一段真桥内的 \(Y\) 律，相邻两列为一对中心像，精确数可用分数字符串。示例的两行权各为 8，距离为 \(1/2,0\)，总质量 16，筛中 8，一次矩 4，二次矩 2。若端片先做了粗分箱，结果只属于这个有限试验。尤其正部与粗分箱不交换，不能把输出当成原表的筛中上界。
