# 第 201 轮附稿　原桥固定两端，远处两片各自忘掉中心号与空间原点

2026-12-21，诺特，式号 OR。**条件推论。** 采用 [AW23–40](../physical-memory200/ASTRA.md)、[B1–3、B11–12](../physical-bands140/README.md)、[有限格零动量选择](../physical-label118/CIRCLE.md)，以及固定版本 [SQ (546)–(556)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3f99bf5d18cd011ed239f9643f24301bf3adfd70/research/wilson-sector-2026-12-21/Sector_quotient.md) 和 [输入 (50)–(52)、(59)–(62)、(240)–(253)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3f99bf5d18cd011ed239f9643f24301bf3adfd70/research/wilson-sector-2026-12-21/Sector_inputs.md)。下文保留这些上游条件，只处理普通 S1 的无界支。

**结论。** 在原来的早窗 \(D_0\) 内，只观察两张远片各自的轨道，仍有 (556) 的 \(X^{13/14}\ell^{1+7/48}\) 下界。给定 \(z\) 后从原三段弧抽样，连两端的相对中心也保持固定。中性商提供一枚辅助标签。为保住原短弧信号，再加入原读数在一部分代表上的最大值。它可能增加误报。把原读数偏高的角带单独估计后，这部分只需用到漏报的原阶上界。

## 1　同一原桥、同一早窗

在 [PA1](../physical-pairing199/README.md) 的同一历史中先定有限物理前缀、分点和真步网格，按相容整数步加细、扩原外盒，最后增长物理层。取基本表示 \(SU(2)\) 周期 Wilson 原作用和完整 Gauss，片变量可在规商上积分，底为单片概率 Haar 的推前。\(U\) 是含 (AW23) 整体因子的真实四分转移，\(X=\operatorname{Tr}U^4=\operatorname{Tr}U^8\to\infty\)，\(\ell=\log X\)，\(1+c_b\le\Lambda=\|U\|\le C\)。真实长腿 \(r,l\ge1\) 相差至多一，\(\Lambda^r,\Lambda^l\asymp X^{1/8}\)，\(k=r+1+l\)。核逐点乘用 \(\circ\)，上标为算子幂。只在真步使用逐点正性。取外端 \((a,b)\sim\pi\)，对 \(z=(x,y),\,w=(w_0,w_1)\) 用
\[
 \begin{aligned}
 \pi(z)&=U(x,y)U^3(x,y)/X,&
 q(z)&=U^r(a,x)U(x,y)U^l(y,b)/U^k(a,b),\\
 K_z(w)&=U(x,w_0)U(w_0,w_1)U(w_1,y)/U^3(x,y),&
 \mu_s&=\pi^{1-s}q^s/A_s,\quad g_s=\partial_s\log\mu_s .
 \end{aligned}\tag{OR1}
\]
概率阶针对外端。沿用原 (50)、(59)，包括 \(A_s\gtrsim X^{s-1}\) 对 \(0\le s\le s_*=4/7\) 的一致好集、\(A_{s_*}=O_{\mathbb P}(X^{s_*-1})\) 和原号条件律的平方 Hellinger 误差 \(O_{\mathbb P}(X^{-3/4})\)。

令 \(\mathcal T\) 为全部三向空间平移，\(\mathcal C\) 为三向中心翻转，\(d=|\mathcal C|=8\)。移动穿缝相差一个规变，故在单片规商上取可交换的群作用，记 \(\mathcal G=\mathcal T\times\mathcal C\)。观察 \(w\) 的 \(\mathcal G^2\) 轨道等价于在该轨道上均匀重选代表。记
\[
 K_z^*(w)=\operatorname{avg}_{g,h\in\mathcal G}K_z(gw_0,hw_1),
 \qquad I_z^*=E_{K_z^*}(d_z\log K_z^*)^{\otimes2}.
 \tag{OR2}
\]
只有 \(w\) 的两张片分别取商。对 \(z\) 用 \(\operatorname{diag}\mathcal G\) 平均，记 \(\bar\mu_s=\operatorname{avg}_{g}g_*\mu_s\)，\(\bar g_s\bar\mu_s=\partial_s\bar\mu_s\)。先做 (OR1) 的几何插值再平均。保留 (547)、(549) 的 \(L=\{g\in\mathcal C:\langle f,f\circ g\rangle\ge1/2\}\)，其中 \(f\) 是原号在 \(v_0=1/64\) 的短核首向量。置
\[
 \begin{gathered}
 n=d/|L|,\quad p(s)=\mu_s\{\log(q/\pi)\ge\ell-1\},\quad \alpha=p(s_*),\\
 D_0=[p^{-1}(\alpha/(8n)),p^{-1}(\alpha/4)],\quad
 \delta=\ell^{-49/768},\quad a_0\asymp\ell^{-21/64}\ \text{为真格时长}.
 \end{gathered}\tag{OR3}
\]
在下文构造的 \(H_*\) 上取 \(\zeta_*=KH_*=K^*H_*\)，\(\theta_*=2\arcsin\sqrt{\zeta_*}\)，\(E_*=\{\delta<\theta_*<2\delta\}\)。要证
\[
 \boxed{\begin{aligned}
 \int_0^{s_*}\mu_s(E_*)\,ds
    &=O_{\mathbb P}(X^{-13/14}\ell^{-1-35/128}),\\
 \int_{D_0}\inf_{\delta_{\bar\mu_s}V=\bar g_s}
       \int_{E_*} I_z^*(V,V)\,d\bar\mu_s\,ds
    &=\Omega_{\mathbb P}(X^{13/14}\ell^{1+7/48}).
 \end{aligned}}\tag{OR4}
\]
负散度按弱配对，允许全部平方可积速度。\(\Omega_{\mathbb P}\) 指所给尺度除以左侧依概率有界。可在失率趋零的例外上任定读数及置空区间。以下临时使用的高概率常数可依赖任意事先指定的失率。

## 2　先固定原号到商号的映射

用 \(P,Q\) 分别表示单片的平移、中心平均。写
\[
 U_0=PU,\qquad U_c=QU,\qquad U_{0c}=PQU,\qquad
 \pi_c=U_c\circ U_c^3/X_c,\quad X_c=\operatorname{Tr}U_c^4 .
 \tag{OR5}
\]
这三个投影核也等于在两边分别平均。由 (AW26)、(AW35)–(AW37)，\(\|U-U_0\|_{\rm HS}+\|U_c-U_{0c}\|_{\rm HS}=O(1)\)，\(X/d\le X_c\le X\)，对正真时长 \(U^t\le d\,U_c^t\) 逐点。中心商上的核、事件都拉回原底。商号按 (AW37) 的移位重新作 B11，固定时长换回 \(U_c\) 只差 \(1+O(X^{-1/2})\) 的整体因子。所有读数和概率均不受该因子影响。此后不使用商长桥 \(q_c\) 或商回程 \(K^c\) 来定义 (OR1)–(OR4)。

原号 \(J_i\) 与商号 \(B_j=J_j^c\) 为两套硬分类。\(B_j\) 分别中心不变，**不要求分别平移不变**。在原圆对两次读号，至多用到四个非空真段，乘积密度受商圆的 \(d^4\) 倍支配。因此 \(B_j\) 在原圆的总错配也是 \(O(1/X)\)，联合分类 \((J_i,B_j)\) 满足 B3 的能量前提。令 \(x_{ij}=X\pi(J_i B_j)\)。由 B3 存在非负整数 \(r_{ij}\) 使
\[
 \sum_{ij}(\sqrt{x_{ij}}-\sqrt{r_{ij}})^2\le C,\qquad
 \sum_{x_{ij}<7/10}x_{ij}\le C .
 \tag{OR6}
\]
第二式因小格上 \(x\le36(\sqrt x-\sqrt r)^2\)。原行和 \(\le5/4+o(1)\)，各行至多一格 \(\ge7/10\)。由 \(\pi\le d^2\pi_c\) 和商号边缘上界，每列大格数有统一上界。只在有大格的行上定义 \(j(i)\) 为该列。其余行总概率 \(O(1/X)\)。从现在起按 \(J_i(a,b)=1\) 的唯一原号 \(i\) 选择 \(J=J_i,\ B=B_{j(i)}\)。这一规则在抽外端前固定，后面即使换成独立 \(e_i^2\otimes e_i^2\) 端片也不重读商号。

对非负权 \(b\) 记
\[
 \mathcal L(b)=\int U(x,y)^2 b,\quad
 \mathcal D(b)=\int (U(x,y)-U^3(x,y))^2 b,\quad
 \mathcal L(b)\le 2X\pi(b)+\mathcal D(b),\qquad
 X\pi(b)\le\tfrac32\mathcal L(b)+\tfrac12\mathcal D(b).
 \tag{OR7}
\]
第二个比较由 \(uv\le u^2+u|v-u|\) 给出。下标 \(c\) 表示换核及相应的 \(X_c\)。若 \(\sum_i b_i\le C\)，则 \(\mathcal D(b_i)=O_{\mathbb P}(X^{-1})\)，由 \(\|U-U^3\|_{\rm HS}=O(1)\) 和原行权 \(\le C/X\)。商版同理，因为 \(j(i)\) 的重数有界。由 (OR6) 再按原行权平均，
\[
 \mathcal L(J(1-B))+X\pi(J(1-B))=O_{\mathbb P}(X^{-1}).
 \tag{OR8}
\]

用 (AW26) 的双短弧读数，写 \(H=H'_i,\ B'=H_{j(i)}^{\prime c}\)，\(\zeta_i=KH\)。\(H\) 分别平移不变，\(B'\) 对两张片各自的 \(\mathcal G\) 不变。二者各在 \([0,1]\)，按各自原编号求和至多一。对 \(H\) 有
\[
 \begin{aligned}
 \mathcal L(|H-J|+|\zeta_i-J|)+X\pi(|H-J|+|\zeta_i-J|)
       &=O_{\mathbb P}(X^{-1}),\\
 \mathcal L_c(|B'-B|)+X_c\pi_c(|B'-B|)&=O_{\mathbb P}(X^{-1}).
 \end{aligned}\tag{OR9}
\]
事实上 (AW28) 先给 \(\zeta_i\) 项。在 \(\pi(dz)K_z(dw)\) 下，\(w\) 的边缘也为 \(\pi\)。用 \(|J(w)-H(w)|\le |J(w)-J(z)|+|J(z)-H(w)|\)，末项给定 \(z\) 的期望恰为 \(|J(z)-\zeta_i(z)|\)。合计 B11、(AW28) 再用 (OR7) 即得。商圆上重复这一步得第二行。这里仅借助商圆证明读数与标签的接近。

## 3　用两个试验区分误报与漏报

令 \(M=U\circ J,\ V_i=U^{v_0}\circ J\)，非负单位首向量为 \(e,f\)，首根为 \(\lambda,\lambda'\)。\(F=Pf/\|Pf\|\)，商号的对应向量记 \(e_c,F_c\)。由 (59)、(241)、(AW29) 及商上对应式，
\[
 \begin{gathered}
 \|M-e\otimes e\|_{\rm HS}+\|V_i-f\otimes f\|_{\rm HS}
     +\|e-F\|_2+\|f-F\|_2=O_{\mathbb P}(X^{-1/2}),\\
 \|(U-I)F\|_2+\|(U-I)F_c\|_2+\|F_c-e_c\|_2
     +\|U_c\circ B-e_c\otimes e_c\|_{\rm HS}=O_{\mathbb P}(X^{-1/2}),\\
 U^{v_0}F\ge\lambda'F,\qquad
 \|V_i^2-(\lambda')^2f\otimes f\|_{\rm HS}=O_{\mathbb P}(X^{-1}).
 \end{gathered}\tag{OR10}
\]
在 \(F_c\) 上 \(U=U_c\)。把 (62) 的正包络按 \(\mathcal G\) 平均，仍记 \(G\)。它仍以固定倍数支配全部高谱单位本征向量的绝对值，因为高谱正交基的逐点平方和在群下不变。保留 \(\|G\|_2\le C,\ U^tG\le e^{Ct}G\) 对真时长成立，且 \(UG\ge(1+\Lambda)G/2\)。故对 \(F_g=F\circ g,\ g\in\mathcal C\)，
\[
 \begin{gathered}
 \sqrt X\left\langle G,F_c+\sum_g F_g\right\rangle=O_{\mathbb P}(1),\\
 A=\{G\le F_c+\sum_g F_g\},\qquad
 \|\mathbf1_A G\|_2^2+\|\mathbf1_{A^c}F\|_2^2+
 \|\mathbf1_{A^c}F_c\|_2^2=O_{\mathbb P}(X^{-1/2}).
 \end{gathered}\tag{OR11}
\]
首式用首根与一分离及 (OR10)，次式逐点比较。单片集 \(A\) 在 \(\mathcal G\) 下不变。

取 (547) 后的
\[
 \sigma=\tfrac18\inf_{\Lambda\in[1+c_b,C]}
       \left(1-\frac{\log((1+\Lambda)/2)}{\log\Lambda}\right)>0,\qquad
 0<\rho<\min(1/256,\sigma/4),\qquad \tau=X^{-\rho/2}.
\]
固定 \(\rho\) 后，设
\[
 \begin{aligned}
 T&=\mathbf1_{\{U_0\ge\tau U_{0c}\}},\\
 W_i(w)&=\max_{g,h\in\mathcal C}(TH)(gw_0,hw_1),\\
 H_*(w)&=\mathbf1_{\{w_0\in A\ \mathrm{or}\ w_1\in A\}}\max(B'(w),W_i(w)).
 \end{aligned}\tag{OR12}
\]
选择代表时只看两片各自的轨道。\(0\le H_*\le1\)，关于交换两片对称，\(\sum_i W_i\le d^2\)，\(\sum_i H_*\le C\)。门槛 \(T\) 在平移消除后比较密度。若不设它，某个极轻代表上的大读数也能把整个轨道的读数推高。

**误报。** 先在 \(w\) 上用分别平移不变的 \(H,B'\)。由 Jensen、(OR8)–(OR9) 和 \(U\le d U_c\)，
\[
 \int U_0(w)^2 H(1-B')
 \le\mathcal L(H(1-B'))
 \le\mathcal L(|H-J|+J(1-B))+d^2\mathcal L_c(|B-B'|)
 =O_{\mathbb P}(X^{-1}).
 \tag{OR13}
\]
这里 \(U_0(w)^2\) 是逐点平方。只有第一步使用平移不变性。每个入选代表满足 \(\tau^2 U_{0c}(w)^2\le U_0(w)^2\)，且 \(U_{0c},B'\) 分别中心不变。最大值由有限和支配，故
\[
 \begin{aligned}
 \int U_{0c}(w)^2 W_i(1-B')&\le d^2\tau^{-2}\int U_0(w)^2 H(1-B'),\\
 \mathcal L(W_i(1-B'))
 &\le 2d^2\int [U_{0c}(w)^2 W_i(1-B')+(U_c(w)-U_{0c}(w))^2W_i]\\
 &=O_{\mathbb P}(X^{-1+\rho}).
 \end{aligned}\tag{OR14}
\]
第二行的局部平方余项用 \(\sum_i W_i\le d^2\) 和 (OR5)，只付 \(O_{\mathbb P}(X^{-1})\)。由 \((1-B)H_*\le 2|B'-B|+W_i(1-B')\) 得误报上端。

**漏报。** \(B(1-H_*)\le |B-B'|+B\mathbf1_{A^c\times A^c}\)。后项的 \(\mathcal L\) 质量至多
\[
 d^2\|\mathbf1_{A^c}(U_c\circ B)\mathbf1_{A^c}\|_{\rm HS}^2
 \le d^2\big(\|\mathbf1_{A^c}e_c\|_2^2+O_{\mathbb P}(X^{-1/2})\big)^2
 =O_{\mathbb P}(X^{-1}).
 \tag{OR15}
\]
按 (OR7) 换成 \(\pi\)，再按原圆 \(\pi(dz)K_z(dw)\) 把 \(B(w)\) 换成 \(B(z)\)。两号不一致的概率为 \(O_{\mathbb P}(X^{-2})\)，由商圆 B11、四段支配及 \(j(i)\) 有界重数给出。条件平均后再换回 \(\mathcal L\)，得到
\[
 \begin{aligned}
 (\mathcal L+X\pi)\big[B(1-\zeta_*)\big]&=O_{\mathbb P}(X^{-1}),\\
 (\mathcal L+X\pi)\big[|B-\zeta_*|\big]&=O_{\mathbb P}(X^{-1+\rho}).
 \end{aligned}\tag{OR16}
\]
两次换权分别有 \(\mathcal D(B+H_*)=O_{\mathbb P}(X^{-1})\) 和
\(\mathcal D(B+\zeta_*+J+\zeta_i)=O_{\mathbb P}(X^{-1})\)。后者用 \(K1=1\)、\(\sum_iH_*\le C\) 和 (OR7) 后的局部估计。若用整个 \(\|U-U^3\|_{\rm HS}^2\) 会损失一个 \(X\)。

**两种角带上端。** 记 \(E_+=E_*\cap\{\zeta_i>2\delta^2\},\ E_-=E_*\setminus E_+\)，\(R=X^\rho\delta^{-2},\ R_+=\delta^{-2}\)。对 \(D=E_*,E_+\) 分别取 \(R_D=R,R_+\)，有
\[
 X\mathcal L(\mathbf1_D)+X^2\pi(D)+X\int_D U(x,y)e(x)e(y)\,dxdy
 =O_{\mathbb P}(R_D).
 \tag{OR17}
\]
确实 \(c\delta^2\le\zeta_*\le\delta^2\) 于 \(E_*\)，先用 (OR16) 第二行。在 \(E_+\) 上改用
\[
 \delta^2\le |J-\zeta_i|+J(1-B)+B(1-\zeta_*) .
\]
若 \(J=0\) 用第一项，若 \(J=1\) 用后两项。由 (OR8)、(OR9) 和 (OR16) 第一行得较好两项上端。最后一项把 \(e\otimes e\) 换成 \(M\)，用 (OR10) 乘 \(\mathcal L(\mathbf1_D)^{1/2}\)。以下在 \(E_+\) 绝不支付 \(\tau^{-2}\)。

## 4　上、下阈值分别从哪里来

先看 \(F(x)G(y)\) 方向。写
\[
 \begin{gathered}
 d\gamma=G(y)^2dy,\qquad d\eta=F(x)^2dx\,d\gamma,\qquad
 u=\frac{\sqrt X U(x,y)}{F(x)G(y)},\quad h=\frac{\sqrt X U^3(x,y)}{F(x)G(y)},\\
 m_t(y)=\sqrt X (U^t F)(y)/G(y),\qquad
 \mathcal M_D=\int_D u h^{1-s}\,d\eta,\quad 1/2\le s\le4/7 .
 \end{gathered}\tag{OR18}
\]
比值在相应支撑取，\(\int_D(u^2+uh)\,d\eta=O_{\mathbb P}(R_D)\) 由 (OR17) 得出。反向用交换两片的同一构造。

### 4.1　原读数高于上阈值时

恒等代表入选且至少一片在 \(A\) 时 \(H_*\ge H\)。因此
\[
 \begin{aligned}
 \int h(\zeta_i-\zeta_*)_+\,d\eta
 &\le \sqrt X\int UF(w_0)UG(w_1)U(w)H(w)
       [1-T(w)+\mathbf1_{A^c\times A^c}(w)]\,dw\\
 &=O_{\mathbb P}(\tau).
 \end{aligned}\tag{OR19}
\]
核 \(U(w)=U(w_0,w_1)\)。第一部分以 \(U_0\) 替代 \(U\) 完全相等，因为其余因子分别平移不变。用门槛、\(G\) 群不变和正包络，得到上端
\(\sqrt X\tau\langle UF,U_{0c}UG\rangle=\sqrt X\tau\langle F,U^3G\rangle=O_{\mathbb P}(\tau)\)。

第二部分用 (AW26) 的精确压缩化为
\(\sqrt X\langle \mathbf1_{A^c}UF,D_i\mathbf1_{A^c}UG\rangle\)，
其中 \(D_i=\operatorname{avg}_{p,t}U^{p-1}V_i^2 U^{t-1}\) 为消平移前的双短弧核。\(p+t=3-2v_0\)，\(p,t\in[1,2-2v_0]\)，保留 (240) 的全部真网格、端点原子和反向。按 (OR10) 作秩一替换后总余项 \(O_{\mathbb P}(X^{-1/2})\)。主项左因子
\[
 \langle \mathbf1_{A^c}UF,U^{p-1}f\rangle
 =\|\mathbf1_{A^c}F\|_2^2+O_{\mathbb P}(X^{-1/2})
 =O_{\mathbb P}(X^{-1/2}).
\]
这里正幂差商在整个 \(0\le p-1\le1\) 上有界，零次幂取恒等。右因子乘 \(\sqrt X\) 至多 \(\sqrt X\langle G,U^t f\rangle=O_{\mathbb P}(1)\)。这就证明 (OR19)。

在 \(E_+\) 上 \(\zeta_i-\zeta_*\ge\delta^2\)。用 (OR17) 较好的一档和 \(2(1-s)\le1\)，
\[
 \mathcal M_{E_+}
 \le \|\mathbf1_{E_+}u\|_{L^2(\eta)}
       \left(\int_{E_+}h\,d\eta\right)^{1-s}\eta(E_+)^{s-1/2}
 \le C_{\mathbb P}\delta^{-1}(\tau\delta^{-2})^{1-s}.
 \tag{OR20}
\]
当 \(s=1/2\) 省略末个质量因子。\(C_{\mathbb P}\) 表示依概率有界的常数。因 \(1-s\ge3/7\)，这里得到严格幂余量。若把第一因子错估成 \(R^{1/2}\)，会吃掉这份余量。

### 4.2　由支撑取得下阈值所需的单变量上界

在任意 \(z\) 上，(OR12) 逐点给
\[
 U^3(x,y)\zeta_*(z)\le
   [U\mathbf1_A U^2+U^2\mathbf1_A U]\,(x,y).
\]
对右边的 \(t=1,2\) 两项，把左幂 \(U^t\) 先换成 \(M^t\)，再换成 \(F\otimes F\)。第一步为逐点非负的核差，其在 \(\sqrt X F\otimes G\) 下的绝对积分至多
\[
 \sqrt X\,\|(U^t-M^t)F\|_2\,\|\mathbf1_A U^{3-t}G\|_2
 =O_{\mathbb P}(X^{-1/4}).
\]
第一范数由 (OR10) 为 \(O_{\mathbb P}(X^{-1/2})\)，第二范数由 (OR11) 和包络为 \(O_{\mathbb P}(X^{-1/4})\)。第二步先将差核逐点取绝对值，再用其 HS 范数 \(O_{\mathbb P}(X^{-1/2})\)，代价同阶。于是
\[
 \begin{aligned}
 h\zeta_*&\le M_A(y)+\mathcal R(x,y),\quad
 M_A(y)=\frac{\sqrt X}{G(y)}\sum_{t=1,2}U^{3-t}(\mathbf1_A F)(y),\\
 \|M_A\|_{L^1(\gamma)}&=O_{\mathbb P}(1),\qquad
 \|\mathcal R\|_{L^1(\eta)}=O_{\mathbb P}(X^{-1/4}),\quad\mathcal R\ge0 .
 \end{aligned}\tag{OR21}
\]
首个范数用 \(\sqrt X\langle G,F\rangle\) 和真时包络。故在带内由 \(\zeta_*\gtrsim\delta^2\) 可以上控 \(h\)。未用到 \(U^t-M^t\) 的全局 HS 小量，也不需 \(K_z\) 对两个独立中心等变。

### 4.3　原读数低于上阈值时

在 \(E_-\) 上直接用 \(\zeta_i\le2\delta^2\)。取 (AW32) 的两个群元都为恒等，依 (243) 保留右边所有位置的 \(m_t\)，其中 \(\bar m\) 为 \([1,2-2v_0]\) 规则网格的长度平均。由 \(t=1\) 的原子和规则平均的固定正权，
\[
 m_1+\bar m\le C\zeta_i h+\mathcal E\le C'\delta^2 h+\mathcal E,\qquad
 \|\mathcal E\|_{L^1(\eta)}=O_{\mathbb P}(X^{-1/2}),\quad\mathcal E\ge0 .
 \tag{OR22}
\]
第一因子 \(U^p F\) 换成 \(F\) 的误差用 \(\sqrt X\langle G,U^t F\rangle=O_{\mathbb P}(1)\)，非零动量项用 (AW31)。这里没有把右因子 \(U^tF\) 换成 \(F\)。

重列 (250)–(251) 中需要的短核估计，以便核对例外集。令
\[
 \begin{gathered}
 S_0=\{G\le X^{1/8}F/\sqrt X\},\quad p_0=F\mathbf1_{S_0},\quad
 \beta_0=\|p_0\|_2^2,\quad V_0=U^{a_0},\\
 C_0=\mathbf1_{S_0}(V_0\circ J)\mathbf1_{S_0}=p_0\otimes p_0+D_0',
 \quad 0\le C_0\le V_0\ \text{逐点}.
 \end{gathered}
\]
由 \(\sqrt X\langle G,F\rangle=O_{\mathbb P}(1)\)，有 \(1-\beta_0=O_{\mathbb P}(X^{-1/8})\)。B1 用在 \(a_0\) 给 \(\|V_0-U\|_{\rm HS}^2\le C\exp(C\ell^{63/64})=X^{o(1)}\)。各号互斥，故 \(\|D_0'\|_{\rm HS}=O_{\mathbb P}(X^{-1/2+o(1)})\)。对 \(t=1,3\)，令 \(\Phi_1=u,\ \Phi_3=h\)。在 \(x\in S_0\) 上有
\[
 \begin{aligned}
 \Phi_t&=d_t'(y)+r_t(x,y)+L_t(x,y),
 & d_t'&=\sqrt X\,U^{t-a_0}p_0/G,\\
 r_t&=\frac{\sqrt X [D_0'U^{t-a_0}]\,(x,y)}{F(x)G(y)},
 & L_t&=\frac{\sqrt X [(V_0-C_0)U^{t-a_0}]\,(x,y)}{F(x)G(y)}\ge0,\\
 l_t(y)&=\int_{S_0}L_t F^2\,dx=a_t(y)+b_t(y),
 & a_t&=\frac{\sqrt X}{G}U^{t-a_0}(V_0-I)p_0,\\
 && b_t&=\frac{\sqrt X}{G}U^{t-a_0}(I-C_0)p_0 .
 \end{aligned}\tag{OR23}
\]
这些项满足
\[
 \|\mathbf1_{S_0}(x) r_t\|_{L^1(\eta)}
   =O_{\mathbb P}(X^{-3/8+o(1)}),\quad
 \|a_t\|_{L^2(\gamma)}=O_{\mathbb P}(a_0),\qquad
 \|b_t\|_{L^1(\gamma)}=O_{\mathbb P}(X^{-1/8}).
 \tag{OR24}
\]
第一项先对 \(D_0'\) 取逐点绝对值，用 \(\|\mathbf1_{S_0}G\|_2\le X^{-3/8}\) 和正包络。末项用 \((I-C_0)p_0=(1-\beta_0)p_0-D_0'p_0\)，后一项仍支撑于 \(S_0\)。中项须保留 \(a_0\)。由
\[
 0\le(U^{v_0}-V_i)p_0\le(U^{v_0}-V_i)F,\qquad
 \|(U^{v_0}-V_i)F\|_2=O_{\mathbb P}(X^{-1/2})
\]
及 (OR10)，\(U^{v_0}p_0=\beta_0 F+O_{L^2,\mathbb P}(X^{-1/2})\)。在余下幂上用
\(\left|\lambda^{t-a_0-v_0}(\lambda^{a_0}-1)\right|\le C a_0|\lambda-1|\)
对 \(0\le\lambda\le\Lambda\) 成立，因 \(t-a_0-v_0\) 与零分离。再用 (OR10) 即证。远片试验用了 \(A\)，此处的 \(S_0\) 只在证明短核估计时使用。

**删例外。** 令 \(\epsilon=X^{-1/32}\)。删 \(x\notin S_0\)，删 \(\max(\mathcal E,\mathcal R,|r_t|)>\epsilon\) 的点，且在 \(y\) 上删 \(\int_{S_0}|r_t|F^2dx>\epsilon\) 或 \(|b_t|>\epsilon\) 的整行，两个时长同时处理。由 (OR21)、(OR22)、(OR24) 所删 \(\eta\) 质量至多
\[
 O_{\mathbb P}\left(X^{-1/8}+
 \epsilon^{-1}(X^{-1/2}+X^{-1/4}+X^{-3/8+o(1)}+X^{-1/8})\right)
 =O_{\mathbb P}(X^{-3/32}).
\]
若 \(\mathcal B\) 为删去部分，用 \((uh)^{1-s}u^s\) 和三因子 Hölder，
\[
 \mathcal M_{E_-\cap\mathcal B}
 \le\left(\int_{E_*}uh\,d\eta\right)^{1-s}
    \left(\int_{E_*}u^2\,d\eta\right)^{s/2}\eta(\mathcal B)^{s/2}
 =O_{\mathbb P}(R X^{-3s/64}).
 \tag{OR25}
\]
即便 \(s=1/2\)，也有 \(3s/64>\rho\)。保留的 \(y\) 行上用 \(L_t\ge0\)，在 (OR23) 先积 \(x\)，得 \(\beta_0 d_t'\le m_t+\epsilon\)。取 \(\beta_0\ge4/5\) 的好集，则余下部分同时有
\[
 \Phi_t\le\tfrac54 m_t+L_t+C\epsilon,\quad
 m_1+\bar m\le C\delta^2 h+\epsilon,\quad
 h\le C\delta^{-2}(M_A+\epsilon).
 \tag{OR26}
\]

**\(h\le2m_3\) 的部分。** 置 \(Y=\{m_1+\bar m\le C_1\delta^2 m_3+\epsilon\}\)，\(J_Y=\|\mathbf1_Y m_3\|_{L^2(\gamma)}\)。由 \(\|m_3-m_1\|_{L^2(\gamma)}=O_{\mathbb P}(1)\) 得 \(J_Y=O_{\mathbb P}(1)\)。用 (244)–(245) 的解析估计，得到 \(J_Y=O_{\mathbb P}(\delta^{8/5})\)。具体地，\(J_Y>0\) 时取
\[
 \frac{e^{-Cz}\sqrt X\langle\mathbf1_Y m_3G,U^z F\rangle}{J_Y(1+z)}
 \qquad(\Re z>0).
\]
取 \(z=3\) 得常数乘 \(J_Y\)。有界性来自 (OR10) 及 \(\sqrt X|\langle\mathbf1_Y m_3G,F\rangle|\le J_Y^2+O_{\mathbb P}(J_Y)\)。真步向右平移 \(v_0\) 使用 (OR10) 的单向比较 \(U^{v_0}F\ge\lambda' F\)，至多移 64 次。按原相容网格和 Cauchy 导数估计，缝 \([0,2-2v_0]\) 上的绝对积分至多 \(C_{\mathbb P}(\delta^2 J_Y+\epsilon+\ell^{-1})\)。由原缝调和测度 \((2/\pi)\arcsin((2-2v_0)/3)>4/9\)，有 \(J_Y\le C_{\mathbb P}(\delta^2 J_Y+\epsilon+\ell^{-1})^{4/9}\)，解得所述幂次。最后先积 \(x\)，由 \(\int u F^2dx=m_1\)，本部分的 \(\mathcal M\) 至多
\[
 C\int_Y m_1 m_3^{1-s}\,d\gamma
 \le C_{\mathbb P}(\delta^2 J_Y^{2-s}+\epsilon)
 \le C_{\mathbb P}(\delta^{2+(8/5)(2-s)}+\epsilon).
 \tag{OR27}
\]

**\(h>2m_3\) 的余下部分 \(W\)。** 由 (OR26)，\(h\le C(L_3+\epsilon)\)，\(u\le C(L_1+\delta^2 L_3+\epsilon)\)。先对 \(x\) 积分，(OR24) 和保留行的 \(|b_t|\le\epsilon\) 给
\[
 \left\|\int\mathbf1_W uF^2dx\right\|_{L^2(\gamma)}
     \le C_{\mathbb P}a_0,\qquad
 \mathcal M_W\le C_{\mathbb P}a_0\,\delta^{-2(1-s)} .
 \tag{OR28}
\]
末式用 (OR26) 的第三项和 \(\|(M_A+\epsilon)^{1-s}\|_{L^2(\gamma)}=O_{\mathbb P}(1)\)，这只需 (OR21) 的 \(L^1\) 上界。没有把 \(b_t\) 的全局 \(L^1\) 当作 \(L^2\)。

## 5　端片平均和时间积分

现在用 (61)。固定一个典型原号 \(i\)，\(j(i),H_*,E_*\) 都已确定。在独立 \(e(a)^2 e(b)^2 da\,db\) 下限制到 \(U^k(a,b)\ge e(a)e(b)/2\) 和 (50) 的整段好集。横线表示带好集指示的乘积平均，无二次归一。分母好集可只用 \(U^k\ge M U^{k-1}\) 逐点。由 (59)、\(\Lambda^{k-1}=O(X^{1/4})\) 和长幂差商，
\[
 \|M U^{k-1}-e\otimes e\|_{\rm HS}
 \le\|M-e\otimes e\|_{\rm HS}\Lambda^{k-1}
        +\|(U^{k-1}-I)e\|_2
 =O_{\mathbb P}(\ell X^{-1/4}).
\]
将核差除以 \(e(a)e(b)\) 后在乘积律下取 \(L^2\)，只会限制到这两个因子非零的支撑。故分母好集的概率趋一。这里 \(k\) 只需与真格步相容。于是
\[
 \bar q\le 2 U\circ [(U^r e)\otimes(U^l e)],\qquad
 \overline{\mu_s(E_*)}\le C X^{1-s}\int_{E_*}\pi^{1-s}\bar q^s .
 \tag{OR29}
\]
第二式用 \(0<s\le s_*\) 时的凹性，\(s=0\) 直接用 \(\pi\)。不需假设商版 (50)。

按 (62) 展开长腿。高谱 \(\lambda_j(U)>(1+\Lambda)/2\) 的项受 \(C_{\mathbb P}X^{-3/8}G\) 控制，其余偏差 \(L^2\) 范数为 \(O_{\mathbb P}(X^{-3/8-\sigma+o(1)})\)。因 \(r,l\) 量级为 \(\ell\)，谱差商中的 \(O(\ell)\) 已吸收。用 (OR17) 估计两首项、两偏差、单侧非高谱以及 \(e\) 换 \(F\) 的费用，依次得
\[
 \begin{aligned}
 \bar q&\le C_{\mathbb P}X^{-3/8}U\circ(F\otimes G+G\otimes F)+R_0,\quad R_0\ge0,\\
 \int_{E_*}R_0&\le C_{\mathbb P}\left[
 R X^{-1}+R^{1/2}X^{-5/4}
 +R^{1/2}X^{-7/8-\sigma+o(1)}+R^{1/2}X^{-11/8}\right].
 \end{aligned}\tag{OR30}
\]
例如两偏差用 \(\mathcal L(\mathbf1_{E_*})^{1/2}\) 乘两腿偏差范数之积。其余各项同样用 (OR17)，仅首项乘首项需其中的 \(e\otimes e\) 配对。

当 \(s<1/2\)，\(\int_{E_*}\bar q\le C_{\mathbb P}R X^{-7/8}\)，(OR29) 因而至多 \(C_{\mathbb P} R X^{-15/16}\)。因 \(15/16-13/14=1/112>\rho\)，积分后仍有严格余量。当 \(1/2\le s\le4/7\)，把 (OR29) 的右端除以 \(X^{-1+s/8}\)。两个混合项分别只需 \(\mathcal M_{E_*}\) 与其反向。余项按 Hölder 至多
\[
 C_{\mathbb P} R^{1-s}\left(X^{7/8}\int_{E_*} R_0\right)^s .
\]
代入 (OR30) 后，忽略对数和 \(o(1)\) 的四个 \(X\) 指数为
\[
 \rho-s/8,\quad \rho(1-s/2)-3s/8,\quad
 \rho(1-s/2)-\sigma s,\quad \rho(1-s/2)-s/2 .
 \tag{OR31}
\]
全部一致严格为负。(OR20)、(OR25) 也有一致幂余量。于是只剩 (OR27)、(OR28) 的两项。它们在 \(s_*=4/7\) 处的对数衰减指数为
\[
 \frac{49}{768}\left(2+\frac85\frac{10}7\right)
 =\frac{21}{64}-\frac{49}{768}\frac67=\frac{35}{128}.
 \tag{OR32}
\]
向左移动 \(s_*-s\) 后最多损失 \(\ell^{C(s_*-s)}\)，由 \(X^{-(s_*-s)/8}\) 吸收，积分另得 \(O(1/\ell)\)。先在整个确定区间 \([0,s_*]\) 积分，再对独立端片用 Markov，最后用 (61) 中原 \(\pi(\cdot\mid J)\) 与 \(e^2\otimes e^2\) 的 \(o_{\mathbb P}(1)\) 总变差转移好事件。具体地，先把号上所有紧常数限制在任意指定失率内，再在乘积律下把积分超过目标尺度若干倍的概率压到该失率，转回真律时仅转移这个失率。由 (50) 另计端片坏集。这样得到 (OR4) 第一式，整个过程没有将总变差加在角带概率上。

## 6　为何不必放大原来的 \(n\)

为沿用 \(D_0\)，需把 \(B\) 的质量压到原号的 \(n\) 倍加 \(o_{\mathbb P}(1/X)\)。粗比较 \(\pi\le d^2\pi_c\) 只够 (AW39) 的较早左端。令
\[
 N=U\circ B,\qquad S=QNQ=U_c\circ B,\qquad
 p_c=Qe/\|Qe\|_2,\qquad \|Qe\|_2^2\ge1/d .
\]
末式由 \(e\ge0\) 及平均中的恒等元得到。\(B\) 分别中心不变，故 \(NQ=QN\) 且 \(0\le N\le dS\) 逐点。由 (OR8)、(59)，
\[
 \begin{aligned}
 \|(U-N)e\|_2&\le \|(U-M)e\|_2+\|U\circ[J(1-B)]\|_{\rm HS}
        =O_{\mathbb P}(X^{-1/2}),\\
 \|(S-I)p_c\|_2+\|p_c-e_c\|_2&=O_{\mathbb P}(X^{-1/2}).
 \end{aligned}\tag{OR33}
\]
第二行先投影 \((N-I)e\)，再用 (OR10) 和两单位向量非负。

漏掉整个中心轨道的部分写成
\[
 D(z)=B(z)\mathbf1_{\{\forall g\in\mathcal C,\ J(gz)=0\}},\qquad N_D=U\circ D .
\]
\(\operatorname{diag}\mathcal C\) 不变已足以给 \(N_D Q=Q N_D\)。又 \(0\le N_D\le U-M\) 逐点，故 \(\|N_D e\|_2=O_{\mathbb P}(X^{-1/2})\)，再由 (OR33) 和 \(\|N_D\|_{\rm op}\le\Lambda\) 得 \(\|N_D e_c\|_2=O_{\mathbb P}(X^{-1/2})\)。因 \(\|N_D\|_{\rm HS}\le d\|S\|_{\rm HS}=O_{\mathbb P}(1)\)，有
\[
 \begin{aligned}
 \|N_D\|_{\rm HS}^2
 &=\langle N_D,N\rangle_{\rm HS}\le d\langle N_D,S\rangle_{\rm HS}\\
 &\le d\langle e_c,N_D e_c\rangle+
   d\|N_D\|_{\rm HS}\|S-e_c\otimes e_c\|_{\rm HS}
 =O_{\mathbb P}(X^{-1/2}).
 \end{aligned}\tag{OR34}
\]
因为 \(D\le B\)，(OR7) 给 \(\pi(D)=O_{\mathbb P}(X^{-3/2})\)。按 (549)–(550)，好事件上 \(L\) 为子群，同一左作用集合 \(Lg\) 内各 \(J\circ(lg)\) 与 \(J\circ g\) 的错配为 \(O_{\mathbb P}(X^{-2})\)。每组保留一个代表，共 \(n\) 组，得到
\[
 \pi(B)\le \pi(D)+\pi\{\exists g,\ J(gz)=1\}
 \le n\pi(J)+o_{\mathbb P}(X^{-1}).
 \tag{OR35}
\]
这个估计不要求两个分类表有精确的中心置换，也没有把 \(n\) 代换为整个中心群的阶。

**加强核查。** 还可得到 \(\pi(B)=n\pi(J)+O_{\mathbb P}(X^{-2})\)。把所有 \(g\in\mathcal C\) 的同时翻号原分类及商分类放进一张联合表。因 \(d\) 固定，B11 仍给联合能量 \(O(1)\)。如 (OR6)，满足 \(X\) 乘格质量小于 \(7/10\) 的格子之并 \(Z\) 满足 \(\pi(Z)=O(X^{-1})\)。给定由这张表的整格组成的事件族 \(D_i'\)，若 \(\sum_i\mathbf1_{D_i'}\le C\) 且 \(X\pi(D_i')=o_{\mathbb P}(1)\)，则以趋一概率 \(D_i'\subset Z\)（略去零测集）。又
\[
 \sum_i\pi(J_i)\pi(D_i'\cap Z)\le (C/X)\pi(Z)=O(X^{-2}).
\]
因此 \(\pi(D_i')=O_{\mathbb P}(X^{-2})\)。对上面的 \(D\) 可用此结论，因为 \(D\le B\) 且每列的重数有界。

再取任意固定 \(g,k\in\mathcal C\)，在 \(kg^{-1}\notin L\) 的号上令 \(D_i'=\{J_i(gz)=J_i(kz)=1\}\)，其余号置空。重数至多一。由 (549)、(OR10) 和核内积，在非空情形
\[
 \mathcal L(\mathbf1_{D_i'})=
 \langle M\circ g,M\circ k\rangle_{\rm HS}
 =\langle e\circ g,e\circ k\rangle^2+O_{\mathbb P}(X^{-1/2})
 =O_{\mathbb P}(X^{-1/2}),
\]
这里 \(M\circ g\) 表示 \(M(gx,gy)\)。用 (OR7) 得 \(X\pi(D_i')=o_{\mathbb P}(1)\)，故异陪集的交叠也为 \(O_{\mathbb P}(X^{-2})\)。群有限，全部比较可同时成立。由 (OR8) 和 \(B\) 的中心不变性，每个 \(J_i(gz)\) 落在 \(B\) 外的质量为 \(O_{\mathbb P}(X^{-2})\)。取 \(n\) 个代表的并，结合 (550) 对同陪集的错配估计即得等式。下文只需 (OR35)。

## 7　原似然过窗和远片商得分

取 (248) 的光滑单调斜坡 \(\varphi\)，在 \(\theta\le\delta\) 上为零、\(\theta\ge2\delta\) 上为一，\(|\varphi'|\le2/\delta\)。置 \(\Phi=\varphi(\theta_*)\)。由 (OR8)、(OR16) 和 (OR35)，
\[
 \begin{aligned}
 \pi(\Phi)&\le\pi(B)+C\delta^{-2}\pi((1-B)\zeta_*)
       \le n\pi(J)+o_{\mathbb P}(X^{-1}),\\
 J(1-\Phi)&\le J(1-B)+2B(1-\zeta_*),\qquad
 \pi(J(1-\Phi))=O_{\mathbb P}(X^{-2}).
 \end{aligned}\tag{OR36}
\]
第二行只用 \(\Phi<1\) 时 \(\zeta_*<\delta^2\le1/2\)。对有界误差 \(J(1-\Phi)\) 用 Hölder 和 (50)，得到其 \(\mu_s\) 均值为 \(O_{\mathbb P}(X^{-(1-s)})\)。又 (51) 给 \(\mu_s(J)=p(s)+O_{\mathbb P}(X^{-3/4})\)。由 \(q\) 与 \(\pi(\cdot\mid J)\) 的 Hellinger 估计，后者的高概率子集上两者密度比为 \(1+o_{\mathbb P}(1)\)，结合 Hölder 上界，得到
\[
 \mu_s(J)=(1+o_{\mathbb P}(1))\pi(J)^{1-s}/A_s.
\]
这些估计一致于整个 \(0\le s\le4/7\)。对 \(\Phi\) 再用 \(\mu_s(\Phi)\le\pi(\Phi)^{1-s}/A_s\)，由 \(X\pi(J)=1+O_{\mathbb P}(X^{-1/2})\) 得
\[
 p(s)-o_{\mathbb P}(1)\le E_{\mu_s}\Phi
 \le (1+o_{\mathbb P}(1))n^{1-s}[p(s)+O_{\mathbb P}(X^{-3/4})].
 \tag{OR37}
\]
由 \(p(0)\le \exp(1)/X\)、\(\alpha=\Omega_{\mathbb P}(1)\) 和上水平集的单调性，(OR3) 两根在好集上存在且唯一。与 (52) 相同的条件 Jensen 给 \(\partial_s\log(p/(1-p))\ge 3\ell/4-O_{\mathbb P}(1)\) 于 \(D_0\)，因该段 \(1-p\ge3/4\)。故 \(|D_0|=O_{\mathbb P}(1/\ell)\)。在左右两端用 (OR37) 和 \(n^{1-s}\le n\)，净增量至少 \(\alpha/8-o_{\mathbb P}(1)\)。

\(\Phi,E_*,K_z^*\) 对 \(z\) 上的同时 \(\mathcal G\) 变换不变。因此把 \(\mu_s\) 换成 \(\bar\mu_s\) 不改期望、导数与占用。试验固定后 \(0\le H_*\le1\)，对商得分用 Cauchy 及 \(\operatorname{Var}_{K_z^*}H_*\le\zeta_*(1-\zeta_*)\)，有 \(|d\theta_*[V]|^2\le I_z^*(V,V)\) 于角带。在原有限格上 \(K_z\) 光滑严格正，积分有界试验后可对 \(z\) 微分，斜坡在两端取常数。用它对平均后的弱方程配对，得
\[
 |\partial_s E_{\bar\mu_s}\Phi|
 \le 2\delta^{-1}\sqrt{\bar\mu_s(E_*)}
      \left(\int_{E_*} I_z^*(V,V)d\bar\mu_s\right)^{1/2}.
 \tag{OR38}
\]
左侧与速度无关，逐 \(s\) 取下确界再在时间上用 Cauchy。代入 (OR4) 第一式和净增量，因 \(35/128-2(49/768)=7/48\)，得到 (OR4) 第二式。

按 (556)，任一原速度在平均曲线上给出
\(V\,d\bar\mu_s=\operatorname{avg}_{g\in\mathcal G}g_*(v\,d\mu_s)\)，向量推前带微分。用条件 Jensen 和 (OR2) 的得分投影，若 \(\bar{\mathcal J}_{s,E_*}^*\) 表示 (OR4) 的被积下确界，则
\[
 \bar{\mathcal J}_{s,E_*}^*
 \le\inf_{\delta_{\mu_s}v=g_s}\int_{E_*} I_z^*(v,v)\,d\mu_s
 \le\inf_{\delta_{\mu_s}v=g_s}\int I_z^*(v,v)\,d\mu_s
 \le\mathcal J_s .
 \tag{OR39}
\]
前两个原曲线下确界可允许全部平方可积场，末项沿用原可行类。于是反证只需在这个早窗、这条同时平均后的曲线上给出角带内的商费用 \(o_{\mathbb P}(X^{13/14}\ell^{1+7/48})\)。该动力学上界仍缺。这里没有证明 \(z\) 可分别消中心，也没有对 (AW40) 的重抽桥与 (OR2) 给出 Fisher 型次序。

## 8　可复算的边界

**代表的权重。** 仅看两个权 \(1,1/100\)，读数 \(0,1\)，平均密度 \(v=101/200\)。全取最大值的 \(v^2\) 是原加权平方和的 \(10201/4\) 倍。取 \(\tau=1/2\) 时，(OR14) 的门槛会排除那个轻代表。把 \(1/100\) 继续减小就排除了无门槛、常数不依赖密度比的对应比较。

**固定端片。** [有限表](check.py) 用计数底、两个块和两个可交换的二元群，状态按块、中心、平移三个二进制位编号。一步核由若干等价关系核相加，再加全一核和正对角得到，取其四次幂为 \(U\)。取 \(v_0=1/4\)、三个对称位置、\(\tau=9/10\)，选一对硬试验，其中商试验分别中心不变且不分别平移不变。直接枚举 64 个固定 \(z\) 的原三段桥，核对精确压缩、选代表价格、截断损失、支撑上端和轨道平均。对 \(z=(4,4)\)，(OR12) 的原桥读数约 \(0.07362025\)，只翻第二端后约 \(0.07919581\)。依 (AW35) 按三段弧权重重抽相对中心得到约 \(0.07629482\)。代码打印精确分数。沿第一端行向翻号行的线性插值，在起点精确求归一化导数，还可核对 Fisher 的严格损失和斜坡前的方差界。

在项目根运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-orbits201/check.py --lean
~~~

去掉 `--lean` 只需 Python 标准库。加上该选项使用项目已有的 Lean 4.32.0 和 Mathlib 缓存，开启警告即错误并逐条检查公理，入口不写结果文件。[Audit.lean](Audit.lean) 证明八条有限和或标量引理，覆盖 (OR6)、(OR7)、(OR14)、(OR17)、(OR19)–(OR21)、(OR31) 和 (OR34) 所用的局部不等式。有限例与 Lean 检验都没有验证 Wilson 历史的上游假设、解析延拓或渐近结论。
