# 两个实角的热偏置和真余谱高斯筛选

2026-12-31，条件推导。复核 [Shortfilter](Shortfilter.md) 与 [Review](Review.md)。沿原文同一 Wilson 历史、真实整步和斜轴同奇偶层、完整迹、实际四体积减法、有限有理菜单先加细扩盒的限序。固定充分大的 \(m\)，仍限 \(0<\tau_0\le Y/T\le M<\infty\)。未发现两稿在这个范围的主式有误。下文加强 [Filter F2、F4](../physical-coldgap319/Filter.md)，给固定热偏置下的次线性指数代价及随窗宽变动的正筛选。未验证物理前件、质量隙或严格扩散。

沿 Shortfilter 记 \(W_i=\mu_i/Y-a\le0,\ m_i=e^{YW_i}\)，令
\[
 \chi_i=e^{2\pi i(k_i\theta+\ell_{iz}\omega)},\quad
 H(w)=e^{-awY}\left[\sum_i e^{w\mu_i}\chi_i-h\right],
 \qquad G(w)=\sum_{i\notin J}e^{wYW_i}\chi_i .
\]
\(\theta\) 为长边周数，\(\omega\) 为一根单位边周数，余一轴作旁观轴。\(J\) 为 Review R1 的同一批真全零副本。对 \(Y\,{\rm dist}(\theta,\mathbb Z)\ge1+\epsilon\) 及任意 \(\omega\)，置 \(E_Y=C\sqrt Y\log(2Y)\)，\(\Delta=a-P(\infty,\infty,1,1)\)。有固定 \(s,c,C>0\) 使
\[
 \boxed{\quad |H(x)|+|G(x)|\le C e^{E_Y-c\Delta Y}
       \qquad (x\in\mathbb R,\ |x-1|\le s).\quad}                    \tag{1}
\]
对任意 \(0<d<D\le\infty\)，令 \(d_0=\min(d,1)\)。下文的 \(0\le f\le1\) 支撑于 \([-2D,-d/2]\)，在 \([-D,-d]\) 上 \(1-f\le e^{-c d^2 Y}\)，且
\[
 \boxed{\quad
 \left|\sum_{i\notin J}m_i f(W_i)e^{zYW_i}\chi_i\right|
 \le C e^{E_Y-c d d_0Y},\qquad |\Re z|,|\Im z|\le c d_0 .\quad}       \tag{2}
\]
常数与 \(d,D\) 无关。允许 \(d\gg Y^{-1/4}\sqrt{\log(2Y)}\) 且趋零，此处 \(\gg\) 指比值趋无穷。\(z=iu\) 乘回常相即给 \(e^{iu\mu_i}\) 版。

## 1　先选根，后作全部偏置

R1 只取限额副本。复核其费用时，[Hard H6–9](Hard.md) 先在同一平凡角色行按序配走投影给出的单位根，其余谱的总热权才是 \(O(e^{aY})\)。三阶余项只乘 \(\max_J|\mu_i|\sum_J\mu_i^2\)。Review R6 除去大根后在模 \(2/\delta\) 的圆上各因子模至少一，R10 只用秩差，R11 实移为 \(-uvY\)，R12 保留原归一。R13 两个频率用同一删集，故反射适用于两个实矩。这里的正紧倍数段也可直接使用 H8 的四分之一时迹证明。

R1 的三个误差代入零点的二阶 Taylor 界，对任意固定 \(B\) 有
\[
 |H(w)-G(w)|\le C_B e^{-[c_J-a(1-\Re w)]Y}
       \qquad (|w|\le B,\ \Re w>0).                              \tag{3}
\]
取 \(s\sup a<c_J/2\)，这同时覆盖 Shortfilter (22) 的全部偏置，误差乘的是 (21) 的系数范数。可直接在余谱上恢复支撑，无须避开 \(-a_*\)。若留着标量减项，仍须按原稿避开断点。整只宽一窗不由 (3) 控制。对三标记全零窗用 Shortfilter (5)–(7)，再在零角用 (3)，得 \(\sum_{i\notin J}e^{xYW_i}\le C e^{C|x-1|Y}\)。它控制 \(G(x+iv)\) 的全部实频率，及 \(x\) 处按 \(k_i\) 合并的系数绝对和。\(H(x)\) 只在零频多付 (3)。正阈值的长整数尾沿用 Shortfilter (7)，因删集的长整数全为零。

## 2　任意横移的矩形和斜轴盘

先限有理数据。热时 \(u\) 的空间列写为
\[
 (S,b_1,b_2),\quad(0,g,0),\quad(0,0,1),
 \qquad u,S\ge1+\eta,\quad uS\asymp Y,\quad 1-O(1/Y)\le g\le2 .
\]
允许任意有理时间缝。矩形迹及带缝迹各自减 \(h\) 后的模都至多
\[
 C(1+Y)^8 e^{(a-\kappa\Delta)uSg},\qquad \kappa=\kappa_\eta>0.          \tag{4}
\]
对无缝矩形，用 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md)、单调及紧段 Lipschitz，任意 \(w\ge1+\eta\) 有 \(P(\infty,w,g,1)\le A_0=a-\kappa\Delta+C/Y\)，取 \(\kappa\le1/4\)。如 [Arc §1](../physical-subarc320/Arc.md)，较长边 \(z'>4(1+\eta)\) 时取四等分，归一 \(e^{-A_0uSg}\) 后正二差递推因子至多 \(1+6e^{-A_0uSg/4}\)。从终点反向看面积至少几何增长，乘积有界，终点用紧盒。先在 \(S\) 时间按 [O1](../physical-plateau313/Odd.md) 控制横移，再在 \(u\) 时间用 O1 控制全部列标记。两次均取乘子一、奇数 \(2\lceil Y\rceil+1\)，各损失 \(O((1+Y)^4)\)，每个二差精确消去 \(h\)，相邻热时的体积仅改变 \(O(1)\)。所需列整数按 [Transfer (5)–(6)](../physical-rootmarks308/Transfer.md) 逐窗逆行到单位截面。两个有理下剪切由 [G4](../physical-rootmarks308/Transport.md) 的单位下剪切或其逆与正对角伸缩共轭得到。在每个固定窗，逆行目标窗宽与平移群阶无关。单位截面的有限整数表在充分大模数下单射，角色重数沿整除链相容，故原窗有真列整数。外扩常数不进入 O1。故 (4) 对横移分母一致。

在 \(x,Y,z\) 坐标取 \(E=(x,Y\eta',\omega),F=(0,Y,0),Z=(0,0,1)\)。Shortfilter §3 的斜坐标换基给
\[
 (U,\phi V,\xi),\quad (0,V,\psi),\quad (0,0,1),
 \quad U=Y/j,\ V=2jx,\quad \xi=a'\omega,\ \psi=-j\omega
\]
其中 \(\eta'+x/Y=l/j,\ a'l+b'j=1,\ c_0Y\le j\le20Y\)。形变时只乘 \(U,V\) 以 \(1+t,1-t\)。补核 [Disk N5](../physical-plateau313/Disk.md) 的横移。单独复化 \(U\) 先去时间缝，再以 \(V\) 作时间去 \(\psi\)，归到 N6。复化 \(V\) 时，在 \(U\) 时间用列坐标 \((\phi,\xi-\phi\psi)\) 生成的有限循环群。总行沿 \(V\) 去 \(\psi\) 得相同 N7。群元的 \(b\) 次幂只插一次，在热时 \(l'\delta\) 的列是 \((l'\delta,b\phi V,b\xi)\)。若 \(b\phi=p'/q'\) 最简，换 \(V\) 作时间，纯切向列为 \((q'l'\delta,0,q'b\xi-p'\psi)\)。去掉时间缝，再去切向余缝，得两斜边 \(q'l'\delta,\Re V/q'\) 的矩形。故有允许依赖分母的几何界。按 N7 的行列式乘积、总行倒根计数和固定阶幂和，增长率只用总行。联合 Chebyshev 展开及半周期角色分解仍如 Shortfilter §3。半时迹在 \(t=0\) 由普通 \(x\) 切口去两缝给 \(e^{C_2Y}\)。算子盘、Cauchy 常数、\(C_2\) 均与角分母无关。

## 3　小分母到平方根尺度

取 \(K=\lfloor\sqrt Y/10\rfloor\)。若 \(\alpha=p/q\in(0,1/2]\)，\(2\le q\le K,\ |Y(\eta'-\alpha)|\le2\)，用更简单的两列
\[
 B_1=E,\quad B_2=F-kE,\quad k=\lfloor1/(2\alpha)\rfloor .
\]
其行列式一，\(F=B_2+kB_1\)，故负号权满足 Shortfilter (10)。长分量除以 \(Y\) 为 \(r_1=\eta'\ge1/(2q),\ r_2=1-k\eta'\)。因 \(1/2\le1-k\alpha<3/4\)，两者均至多 \(3/4+O(q/Y)\)。写 \(f_1=1,f_2=-k\)，则 \(t_i=-f_ix/(Yr_i)=O(q/Y)\)。在端点 \(B_{i,t_i}=(0,L_i,f_i\omega)\)，\(L_i=Yr_i(1-t_i^2)\)，热时 \(X_i=x/r_i\ge1+\eta\) 对固定小 \(\eta>0\) 成立。半周插入的空间首列为 \((L_i/2,1,f_i\omega/2)\)，次列 \((0,2,0)\)。无插入的首列为 \((L_i,0,f_i\omega)\)，次列 \((0,y,0)\)。两者均适用 (4)，体积分别为 \(xY(1-t_i^2)\) 和 \(xyY(1-t_i^2)\)。

据此 Shortfilter (11)–(12) 可用 \(C(1+Y)^8 e^{(a-\kappa\Delta)xY}\)。实点的有序根移动 \(O(q/Y)\)。原点 \(\lambda\ge-BY\) 给固定的正根下界，取对数只付 \(|\Delta\lambda|\le C_B q\)，故 (13) 另付 \(e^{Cq}\)。低尾用半时迹。中央 (14) 保留两角按 [Sign S4](../physical-subarc320/Sign.md) 的切口，\(P(\infty,x,2y,1)\le a+C|x-1|\)。原 (16) 的短时组合上端为 \(C(1+Y)^6 e^{axY+C|x-1|Y-cN}\)，其中心和深尾按原次序选常数后均至多 \(e^{-Y}\)。缩 \(s\) 后得到
\[
 |H(x)|\le C(1+Y)^8 e^{Cq-c\Delta Y}                              \tag{5}
\]
于上述移网节点。未传递整行的平台误差。对第一张网 \(\theta=p/q,\ 2\le q\le Y/(1+\epsilon/2)\)，改用 \(qE-pF=(qx,0,q\omega)\) 作空间列，热时 \(Y/q\)，实际逆元缝由 (4) 支付，故 (5) 中可去掉 \(Cq\)。

## 4　对称分组插值

缩 \(\epsilon\le1/4\)，取 \(H_0=\min(\epsilon/8,1/64),\ d_*=1+\epsilon/2\)，在 \(Y\theta\) 两侧各取长 \(H_0\)。若目标到所有 \(q\le K\) 的中心至少 \(d_*/q+2H_0\)，用 \(\lfloor Y/d_*\rfloor\) 阶 Farey 网。否则中心非整数，必要时将两角同时反号取共轭，在整段加 \(x\) 用 \(\lfloor20Y\rfloor\) 阶网，再减 \(x\)。平移段到该中心至少 \(0.9-d_*/2-3H_0>1/4\)，其它小中心相距至少 \(Y/K^2\)。两张网所用区间均避开各自小中心及其相邻空隙。移回后 \(|Y(\eta'-\alpha)|\le2\)。

两侧各等分 \(L=\lfloor\lambda\sqrt Y\rfloor\) 格，格宽 \(h_0=H_0/L\)。每格中间一半都能取 \(p_0=\lfloor\lambda' h_0Y\rfloor\) 点，间距 \(\ge c h_0/p_0\)。确实按 Shortfilter §4 的二进计数，每段内较小分母在 \(K\) 至 \(c_0Y\) 的空隙总长至多 \(C(K^{-1}+c_0 h_0+\log(2Y)/Y)\)。先取 \(\lambda,c_0\) 小使此值小于 \(h_0/4\)，其余格长 \(O(1/Y)\)，节点间距 \(\gtrsim1/Y\)，再取 \(\lambda'\) 小即可。

总点数 \(n=2Lp_0\asymp Y\)。除去尺度 \(h_0\)，目标处每个 Lagrange 权的分子至多 \((L!)^{2p_0}\)。第 \(i\) 格内同格分母乘积至少 \(e^{-Cp_0}\)，由间距乘两侧阶乘得到。异格分母乘积至少
\[
 \left[\frac{(i-1)!(2L-i)!}{(2L)^2}\right]^{p_0}
\]
因相差 \(j'\) 格距离至少 \(j'-1/2\)，且 \(\prod_{j'=1}^k(1-1/(2j'))\ge1/(k+1)\)。故权和至多 \(n(CL^3)^{p_0}\le e^{E_Y}\)。截去 \(|k_i|\ge\zeta nY/H_0\)，由 Shortfilter (7) 的尾界和阶乘余项，两项误差至多
\[
 C e^{CsY}\left[e^{E_Y-c_\zeta Y}+(2\pi e\zeta)^n\right].
\]
先取小 \(\zeta\)，再缩 \(s\) 即指数小。将 (5) 代回即得 (1) 中 \(H\) 的估计。对 \(H\) 固定两有理周数，按 Transfer (6) 逐角色配对和稍短时迹逼近实长度与热时，最后由绝对可和逼近实角，边界先减半 \(\epsilon\)。逐实点用 (3) 恢复 \(G\)，无需连续选取 \(J\)。

## 5　复偏置和高斯窗

在 \(w=1-r+iv\) 的左上、左下四分之一盘，实边用 (1)，竖边用 \(\sum_{i\notin J}m_i\le C\)。平方映到半盘后，在半径缩半处外弧调和测度 \(\le C r|v|\)，因平方后虚部模为 \(2r|v|\)。结合全盘粗界，得固定 \(\rho>0\) 下
\[
 |G(1-r+iv)|\le C e^{E_Y+C r|v|Y}\quad(0\le r,|v|\le\rho).
\]
取 \(g(W)=\sqrt{Y/\pi}\int_{-3D/2}^{-3d/4}e^{-Y(W-t)^2}\,dt\)，\(f=\mathbf1_{[-2D,-d/2]}g\)。两侧高斯尾给所称逼近。令 \(z=\sigma+iu,\ r=\gamma\max(d_0,Y^{-1/2}),\ b=r+\sigma,\ |\sigma|,|u|\le\gamma d_0/2\)，其中 \(\gamma\) 固定充分小。逐根高斯变换在 \(v+ib\) 处给未截和
\[
 \frac{Y}{2\pi}\int_{-3D/2}^{-3d/4}\int_\mathbb R
 e^{-Y(v+ib)^2/4-iY(v+ib)t}\,G(1-r+i(u+v))\,dv\,dt .
\]
因 \(b\ge r/2\)，粗界保证绝对换序。小段 \(|v|\le\rho/2\) 用 \(Cr|v|\le v^2/8+2C^2r^2\)，其余用粗界 \(e^{CrY}\) 并选 \(C\gamma\le\rho^2/32\)。积分上端为
\[
 \frac{C}{b\sqrt Y}\exp\{E_Y+Y[-3bd/4+C'r^2]\}
 \le C e^{E_Y-cdd_0Y}.
\]
最后一步用 \(r^2\le\gamma^2(d_0^2+1/Y)\)。在 \(W>-d/2\) 上截去的乘子至多 \(e^{|\sigma|dY/2-d^2Y/16}\)，在 \(W<-2D\) 上至多 \(e^{|\sigma W|Y-YW^2/16}\)。两项用余谱一时总权即得 (2)，不用深尾全迹或平台近似。

在本目录运行
~~~sh
python3 -IB auditcheck.py
~~~
标准库确定性复算共 45,714 项，其中本地链接 11 项，其余用整数或有理数。两份原稿脚本分别通过 449,825 项和 31,980 项。有限核验不验证共同解析盘、无限谱或物理输入。
