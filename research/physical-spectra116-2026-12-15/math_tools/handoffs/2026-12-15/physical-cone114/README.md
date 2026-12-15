# 第 114 轮　两方向逐根比较、双长轴的幂界与硬隙检验

全篇沿用 [#110 K42、K49](../physical-cone110/README.md)、[#113 T1 的有限形变式](../physical-stress113/README.md) 的同一张带平移剩余表 \(G\)。要求 \(X_nJ_n=O(1),\ b_n\to0\)，保留原群、原历史、全部 Gauss 谱及共同四体积减法。先在每个有限物理前缀按原次序加细、扩盒，沿 \(u_n=2^n u_0\) 取完剩余聚点，以下才在该表上作各次极限。除明确调用 W17 的无严格初值分支外，不要求无严格初值。没有从 Wilson 原格另证这些接口。

记 \(x,Y,Z\) 为三根空间长度，\(t\) 为热时间。先送 \(x\to\infty\) 得 [D16–D17](../../2026-12-14/physical-double109/THRESHOLD.md) 的 \(\omega_{(k,l)}(Y,Z)\)。再送 \(Y\to\infty\) 得 [S15](../physical-scale113/README.md) 的二维质量平方测度 \(\nu_Z\)。两次的空间体积因子分别是 \(x^2,Y^2\)。采用
\[
 D=8\omega_{(0,0)}(Y,Z)\{0\},\qquad
 b_Z(t)=B_G(t,Z)-t^2 C_G(Z),\qquad
 J^\alpha(t,Y)=A^\alpha_G(t,Y,Z)-(tY)^2C_G(Z).
\]
\(D\) 在每张剩余表上由 [R22](../physical-rigid113/README.md) 与 \(Y,Z\) 无关。原迹二阶谱在零能量的原子是 \(2A_G\)，与 \(D\) 分开。

## 结论

**原费用的显式下端。** 在本文的实表和 [W17](../../2026-12-14/physical-winding108/SIX.md) 接口下，若无严格初值，则原 \((4,8,32)\) 空间的
\[
  \liminf_n X_nJ_n\ge \tfrac12(1-e^{-31\pi/32})^2\,512^{-13/12}>1/2000 .
\]
见 §10.4 的 (V42)–(V43)。因此在开头的全尾条件下，任一子列给出不超过 \(1/2000+o(1)\) 的上端就足够启动严格初值路线，尚缺真实运行的这一上端。

**两只普通盒的检验。** 在本文的费用和实表接口下，若无严格初值，§10.3 的 (V40) 要求每张剩余表在每个固定 \(T>0\) 上都有
\[
  G(T/2;2T,T,T)-G(T;T,T,T)\ge 1/206158430208.
\]
两项四体积相同。若在同一原历史上、先完成所需物理极限后，某个固定 \(T\) 的这份差沿层列的下极限严格小于右端，便足以排除无严格初值。本文尚未验证实际运行满足该检验。该判据只用 §10.3 所列的伸长、换轴、整数重数与 W17，不依赖 E1 和 C21。

* **有限形变的后果。** 在第一个长轴取完后，扣去第二个平面动量平方所得的余量窗为 \(\delta>0\)。§1 证明 (V1) 的单调性。可以固定三个整数的整除数据，也可对纵整数取平均。比较过程中换基保持同余，端点可带原子。
* **第二个长轴的增长下界。** \(a^{-1/4}\nu_Z[0,a]\) 在 \(a>0\) 非减。特别存在有限非负数
\[
 \kappa_Z=\lim_{a\downarrow0}\frac{\nu_Z[0,a]}{a^{1/4}},\qquad
 t^{7/2} b_Z(t)\ \downarrow\ L_Z=\frac{21}{2}\pi^{3/2}\kappa_Z .
\]
这把 [S4、R22](../physical-scale113/README.md) 的 \(o_Z(t^{-3})\) 加强到 \(O_Z(t^{-7/2})\)。若 \(L_Z>0\)，还确定所有固定横向整数在该阶的质量分布。见 §§2–4。
* **单长轴接入。** §§1–5 自身不排除 \(D>0\)。§6 另用 [E1](../physical-energy114/README.md) 和 [C21](../physical-cusp114/README.md) 给出的单长轴支撑下端，证明 \(\kappa_Z=0\) 且某个 \(\varepsilon>0\) 使 \(b_Z(t)=O_{G,Z}(t^{-7/2-\varepsilon})\)。固定的第三边下，所有非零横整数的窄窗也多得一个正幂。§7 给出保留 (V2) 与 (V5)、违反模不变性的反向对照。
* **双长轴硬隙的两个检验。** §§8、10 的 (V24)、(V36) 只需在一个有限形状上检验非零动量的热和，(V36) 只用一根轴的平均平移亏量。§9 的 (V30)、(V35) 则以一对固定旁观长度上的高横向整数读回 \(\nu_Z\) 的低端，对全部纵同余类同时有效。还未证明这些充分条件在实际表上成立，未证明双长轴无条件有硬隙或指定相的正质量间隙。

## 1　保留整除数据的两方向比较

固定 \(Z>0,\ h=(k,l)\in\mathbb Z^2\)，以及任一整数 \(m_0\)。记 \(K=(2\pi k)^2\)，\(p=2\pi k/Y\)。令
\[
 F(Y,\delta)=\rho(Y,Z)[0,p^2+\delta],\qquad \delta>0 .
\]
\(\rho\) 可取 [LA1、LA4](../physical-lightaudit112/README.md) 的 \(\Omega_{h,m_0}\)，也可取 \(\omega_h\) 或 \(\sum_l\omega_{(k,l)}\)。当 \(h=0,m_0=0\) 时，\(\Omega_{0,0}\) 表示每个固定除数最终都整除的极限，只用实际纵整数非零的列逼近。窗内仍含第三方向动量平方。

**单调性。** 任给 \(c>0\)，置
\[
 Y(u)=c\frac{\sqrt u}{(u+K)^2},\qquad
 \delta(u)=\frac{u}{Y(u)^2}=\frac{(u+K)^4}{c^2}.
\]
有
\[
 \boxed{\qquad
 u\ \longmapsto\
 \frac{F(Y(u),\delta(u))}{Y(u)\,\delta(u)^{1/4}}
                  \quad\text{在 }u>0\text{ 非减}.\qquad}           \tag{V1}
\]
当 \(k=0\)，对任意 \(r\ge1\)，特别得到
\[
 F(rY,r^{-8/3}\delta)\le r^{1/3}F(Y,\delta).
\]
当 \(k\ne0\)，路径上的 \(Y\) 在 \(u=K/3\) 处改变伸缩方向。不能在整条路上假设 \(Y\) 单调。

### 1.1　先在有限平面形变上比较两端

对 \(q>0\) 取 \(P=(q,p)^{\mathsf T}\)，\(E=\sqrt{|P|^2+\delta}\)。任取两个平面单位向量 \(v,n\)，令
\[
 H=I-\epsilon v n^{\mathsf T},\qquad
 f=|He_2|,\quad g=\det H/f,\qquad
 \cosh d=1+\frac{\epsilon^2}{2(1-\epsilon v\cdot n)} .
\]
只用充分小的 \(\epsilon\ge0\)。把 \(He_2\) 转向正竖轴，记转动为 \(O\)，写
\[
 OH=\begin{pmatrix} g&0\\ j&f\end{pmatrix},\qquad
 P_* = H^{-\mathsf T}P,\qquad
 OP_*=(q',p')^{\mathsf T}
       =\big((q-jp/f)/g,\ p/f\big)^{\mathsf T}.
\]
定义
\[
 E_* = P_*\cdot n+e^{-d}(E-P\cdot n),\qquad
 \delta_*=E_*^2-|P_*|^2 .
\]
当 \(\epsilon\) 充分小时 \(q',E_*,\delta_*>0\)。有闭窗不等式
\[
 \boxed{\qquad F(fY,\delta_*)\le\frac{E}{gE_*} F(Y,\delta).\qquad} \tag{V2}
\]

证明先取 \(\rho=\Omega_{h,m_0}\)。令实际纵整数 \(m=m_0+N!\)，\(x=2\pi m/q\)，只用 \(m>0\) 的尾列。原两列为 \(x e_1,Y e_2\)。由 T1 的有限形变式，变形后同一 \((m,k,l)\) 内第 \(i\) 根的能量至少为
\[
 P_*\cdot n+e^{-d}(E_i-P\cdot n).
\]
这里 \(P_*\cdot n\) 在转动前计算。转动后把第一列减去 \(a\) 倍第二列，取 \(a\) 为距 \(jx/(fY)\) 最近的整数。新列为 \((gx,w)^{\mathsf T},(0,fY)^{\mathsf T}\)，其中 \(|w|\le fY/2\)。新纵整数为 \(m-ak\)，且
\[
 2\pi(m-ak)/(gx)=q'+O(1/x).
\]
每个 \(d_0\mid(k,l)\) 都整除 \(k\)，故新旧纵整数在这些模数上完全同余。若 \(k=l=0\)，纵整数根本未变。把余缝 \(w\) 撤掉，T1 的两符号相加给能量倍率 \(\exp(\pm 2\operatorname{arsinh}(|w|/(2gx)))=1+O(1/x)\)，此时固定的是短列 \(fY\)。这些比较在每个有限格基上完成，允许 \(a\) 随 \(x\) 改变。

在任一端，纵长 \(z\)、纵动量趋于 \(q_0\) 时，能量上端 \(B>0\) 的极限计数除以 \(4\pi z\) 为
\(B\Omega_{h,m_0}[0,B^2-q_0^2]\)，先在连续点使用。这由 LA1 的热变换直接得到，积分时须包括曲线权与连续段。终端先取 \(E_*+\eta\) 的连续端点，\(\eta>0\)。所有入选编号在原端的上端至多 \(E+e^d\eta+o(1)\)，再从上方取连续端点。先送 \(N\to\infty\)，再从上方收紧两端，由右连续性得 (V2)。终端除数中的 \(gx\) 给出 \(g\)。

在 \(m_0\) 上作长区间平均即给 \(\omega_h\) 的结论。非零 \(h\) 用有限除数，零行用 \(\sum_d d^{-4}|c_d(m_0)|\le\sum_d d^{-3}\) 及固定闭窗上的共同上端，\(c_d\) 是 Ramanujan 和。再按 \(l\) 相加。这里未将带符号的除数和直接作用于单侧不等式。

还要用到 \(F\) 的上半连续性。对 \(\omega_h\) 见 [S5](../physical-scale113/README.md)。对 \(\Omega_{h,m_0}\) 可用同一列 \(m=m_0+N!\) 及 [K7](../physical-cone110/README.md)。若横长从 \(Y\) 改成 \(Y'\)，记 \(r=\max(Y'/Y,Y/Y')\)，以 \(E_\mathrm{old}\le rE_\mathrm{new}\) 计数，固定纵动量 \(q>0\) 得
\[
 F(Y',a-p'^2)
 \le r\,\rho(Y,Z)[0,r^2a+(r^2-1)q^2],\qquad p'=2\pi k/Y'.
\]
端点同样从上方收紧。\(a\to p^2+\delta,\ Y'\to Y\) 给所需的上半连续性。对 \(l\) 求和时 K42 使有界窗在局部只涉及有限个 \(l\)。

### 1.2　选择两条接近纵向的不同方向

对 (V2) 的几何量在 \(\epsilon=0+\) 求导，记导数为点号，得到
\[
 \begin{aligned}
 \dot{\log f}&=-v_2 n_2,& \dot{\log g}&=-v_1 n_1,\\
 \dot E_*&=-E+(v+n)\cdot P,&
 \dot\delta_*&=-2(E-v\cdot P)(E-n\cdot P),\\
 \left(\log\frac E{gE_*}\right)^{\!\cdot}
   &=1+v_1 n_1-(v+n)\cdot P/E .
 \end{aligned}                                                     \tag{V3}
\]
例如 \(\dot P_*=n(v\cdot P)\)，这一步在转动前取欧氏范数。只求几何量的导数，谱根与累积量均未求导。

给定实数 \(s_+,s_-\)，令 \(v_2=s_+/q,\ n_2=s_-/q\)，第一分量都取正，送 \(q\to\infty\)。将 (V3) 中对数横长、窗宽及对数乘子的导数都乘 \(q^2\)，极限依次为
\[
 -s_+s_-,\qquad
 -\tfrac12\big(\delta+(s_+-p)^2\big)\big(\delta+(s_--p)^2\big),
 \qquad p^2+\delta-p(s_++s_-).
\]
这是因为 \(q(E-v\cdot P)\to(\delta+(s_+-p)^2)/2\)。取
\(s_\pm=p\pm\sqrt{3\delta}\)，所得比较路径及对数乘子速度为
\[
 \frac{d\log Y}{d\tau}=3\delta-p^2,\qquad
 \frac{d\delta}{d\tau}=-8\delta^2,\qquad
 \frac{dL}{d\tau}=\delta-p^2
      =\frac{d}{d\tau}\log(Y\delta^{1/4}).                         \tag{V4}
\]
于是 \(u=Y^2\delta\) 满足 \(du/d\tau=-2\delta(u+K)\)，且 \(Y(u+K)^2/\sqrt u\) 恒定。

**通过有限比较得到整段结论。** 在正紧的 \(u\) 段上，从大 \(u\) 走到小 \(u\) 所需时间有限。取该段在 \((\log Y,\delta)\) 中的一小块紧邻域，仍离开 \(\delta=0\)。每一步在当前点重选 \(s_\pm\)。固定大 \(q\)，令 \(\epsilon=q^2 h\)，(V2) 的位置映射及对数乘子为恒等映射加 \(h\) 倍 (V3) 的相应放大速度及 \(O_q(h^2)\)，位置映射的余项也有同阶一阶导数界。可先使 \(q\to\infty\)，对每个 \(q\) 取足够细的等分，使实际一步为恒等映射加 \(h\) 倍 (V4) 再加一致的 \(o(h)\)，位置部分在一阶导数下亦然。每一步是在已经成立的 (V2) 上选参数。

从所要的**终点**反求每一步的起点。位置映射在紧邻域内是恒等映射加一个 Lipschitz 常数 \(O(h)\) 的位移，故可在内侧由压缩迭代求逆。逆步为反向 Euler 步加 \(o(h)\)。误差每次至多放大 \(1+Ch\) 再增加 \(o(h)\)，全段累计 \(o(1)\)，所以各点始终在该邻域内，实际起点趋于指定起点。乘起 (V2)，左侧是指定终点的闭窗，右侧用起点的上半连续性，对数乘子趋于 (V4) 的积分，即得 (V1)。若只让终点趋于目标点，可能从下方漏掉目标窗上的原子。

## 2　第二个长轴也可精确到单个整数

为使 (V1) 能接回 S15，需要先识别固定 \(k\) 的极限。置
\[
 \omega_k^\Sigma(Y,Z)=\sum_l\omega_{(k,l)}(Y,Z),\quad
 g(t,a)=\frac8{t^2}\Phi(t\sqrt a),\quad
 \Phi(s)=\int_0^\infty z\,e^{-z-s^2/(4z)}\,dz .
\]
\(S_d\) 将 \(a\) 推到 \(d^2a\)，\(c_d(k)=\sum_{a\bmod d,\ (a,d)=1}e^{2\pi i ak/d}\)，含 \(c_1(k)=1\)。由 [L7](../physical-light112/MEASURE.md) 及 [S10 之前的模不变式](../physical-scale113/README.md)，
\[
 \widehat J_k(t,Y)=\mathbf1_{k=0}t^2 b_Z(Y)+\int g(t,a)d\omega_k^\Sigma(Y,Z)(a)
\]
是 \(J^\alpha\) 的第 \(k\) 个 Fourier 系数。\(J^\alpha\) 在固定面积 \(tY\) 上以 \(\alpha+i t/Y\) 为变量模不变。

固定 \(Z>0\)，令 \(Y\to\infty\)。允许 \(k=k(Y)\) 使 \(2\pi k/Y\to p_*\) 有限，各固定整除事件稳定，记 \(c_d^*=\lim c_d(k)\)。把 \(\omega_k^\Sigma\) 的变量减去 \((2\pi k/Y)^2\)，则局部弱收敛
\[
 \boxed{\quad
 \frac1Y\big(a\mapsto a-(2\pi k/Y)^2\big)_*\omega_k^\Sigma(Y,Z)
       \ \longrightarrow\
 \rho_* = 2\pi\sum_{d\ge1}\frac{c_d^*}{d^5}S_d\nu_Z .
 \quad}                                                           \tag{V5}
\]
尤其每个固定 \(k\) 的右端 \(\rho_k\) 非负。按 \(k=1,\ldots,M\) 平均然后送 \(M\to\infty\) 得 \(2\pi\nu_Z\)。式中 \(d^{-5}\) 只有在恢复第二个长轴的单个整数后才出现。

### 2.1　对任意实角先控制短周期以外的部分

固定 \(t>0\)，令 \(r\) 是由 \((t,\alpha Y),(0,Y)\) 生成的二维格子的最短非零长度，\(U=tY/r\)。当 \(Y\) 足够大时
\[
 t\le r\le C\sqrt{tY},\qquad
 |\{\alpha\in\mathbb R/\mathbb Z:r\le b\}|\lesssim b^2/(tY).
\]
第一条上端按抽屉原理。第二条在 \(b<\sqrt{tY}\) 时只需对 \(1\le d\le b/t\) 用 \(\|d\alpha\|\le b/Y\) 求并，更大的 \(b\) 用全圆上端。将最短周期转为空间边，时间变为 \(U\)，余缝保留在实角中。

所需上端用 [S1、S6–S8、S15](../physical-scale113/README.md) 即够。\(r\ge t\) 时 \(b_Z(r)\lesssim_{t,Z} r^{-3}\)，\(U\gtrsim r\) 时 \(d(U,r,Z)\lesssim_{t,Z} r/U^2\)。后者先以 S8 在时间 \(c r\) 得 \(d(cr,r,Z)\lesssim r^{-1}\)，再用 \(U^2d(U,r,Z)\) 非增。故
\[
 |J^\alpha(t,Y)|\le U^2 b_Z(r)+d(U,r,Z)
                 \lesssim (tY)^2 r^{-5},\qquad
 \frac1Y\int_{r\ge H}|J^\alpha(t,Y)|d\alpha\lesssim H^{-3}.         \tag{V6}
\]
第二式用 \(r\) 的二进段。共同项 \((tY)^2 C_G(Z)\) 在每次换基中精确抵消。

### 2.2　逐有理中心取限

取最简 \(a/d\) 及 \(\alpha=a/d+v/Y\)，\(v\) 在固定紧段。把 \(d(t,\alpha Y)-a(0,Y)\) 转为空间轴，得空间长 \(dR\)，时间 \(tY/(dR)\)，\(R=\sqrt{t^2+v^2}\)。余缝部分由上段同一非零标记热权支付，故
\[
 Y^{-2}J^{a/d+v/Y}(t,Y)
              \longrightarrow \frac{t^2}{d^2R^2}b_Z(dR).
\]
当 \(r<H\) 时必落入 \(d\le H/t,\ |v|\le H\) 的某个中心盒。固定这些盒，充分大 \(Y\) 时它们互不相交。用 (V6) 处理盒外，再送 \(H\to\infty\)。每个盒中的相位为 \(e^{-2\pi i ka/d}e^{-2\pi i k v/Y}\)，而 \(d\alpha=dv/Y\)。各盒主项绝对可和，因为 \(t^2 b_Z(dR)/(d^2R^2)\lesssim d^{-5}R^{-5}\)。因此
\[
 \lim_{Y\to\infty}\frac{\widehat J_k(t,Y)}{Y}
 =\sum_{d\ge1}c_d^*
       \int_{\mathbb R}e^{-ip_* v}\frac{t^2}{d^2R^2}b_Z(dR)\,dv .
\]
按 [S15 上方的二维谱式](../physical-scale113/README.md)，
\(t^2 b_Z(dR)/R^2\) 是二维动量热读数，时间 \(dt\)，位移 \((0,dv)\)。在 \(v\) 上 Fourier 反演读第二个动量 \(p_*/d\)，得到因子 \(2\pi/d\)。第一动量由 \(q\) 换为 \(dq\) 所对应的新变量，能量和 \(1/(dt)\) 同除以 \(d\)，再付 \(d^{-2}\)。合计
\[
 \int_{\mathbb R}e^{-ip_* v}\frac{t^2}{d^2R^2}b_Z(dR)\,dv
       =\frac{2\pi}{d^5}\int g(t,p_*^2+d^2a)\,d\nu_Z(a).
\]
这里反演的变换可积，动量密度连续，由 S15 的稍短时间支配。零行额外项 \(t^2 b_Z(Y)/Y\to0\)。

### 2.3　去掉热权

\(g(t,a)\) 严格正，且 \(g(t,a)\le e^{-t\sqrt a/2}g(t/2,a)\)，后者可直接从 L7 的第一种积分表示读出。故热变换上端控制紧窗和远尾。任一提取的局部弱极限与 (V5) 右侧在每个 \(t>0\) 下有相同热变换，后者的总变差可用 \(\sum d^{-4}S_d\nu_Z\) 的常数倍支配。说明唯一性时先把 \(p_*^2\) 加回。若两份测度之差为 \(\sigma\)，则热变换唯一性和 [D22](../../2026-12-14/physical-double109/THRESHOLD.md) 给
\(\int_{[0,z]}(z-a)^{1/2}d\sigma(a)=0\)，\(z>0\)。对 \(z\) 再作 Laplace 变换，乘子为 \(\Gamma(3/2)s^{-3/2}\)，所以 \(\sigma=0\)。这证明 (V5)。最后对固定 \(k\) 的极限平均，\(d>1\) 的 Ramanujan 和平均为零。先截固定 \(d\)，再由局部全变差的可和上端去尾。

## 3　双长轴的四分之一次幂

对固定 \(k\)，把 (V1) 的 \(F\) 取为 \(\omega_k^\Sigma\) 的相应累积量。固定 \(0<a_1<a_2\)，在同一条路径上选 \(\delta(u_i)=a_i\)，即
\[
 u_i=c^{1/2}a_i^{1/4}-K,\qquad Y_i=\sqrt{u_i/a_i}.
\]
送 \(c\to\infty\)，两端 \(Y_i\to\infty\)。由 (V5) 在 \(\rho_k\) 的连续端点得
\[
 \frac{\rho_k[0,a_1]}{a_1^{1/4}}
 \le\frac{\rho_k[0,a_2]}{a_2^{1/4}} .
\]
再从上方取连续点补回所有端点。对 \(k\) 平均后得到
\[
 \boxed{\qquad a^{-1/4}\nu_Z[0,a]\quad(a>0)\quad\text{非减}.\qquad} \tag{V7}
\]
特别小窗有 \(\nu_Z[0,a]\le a^{1/4}\nu_Z[0,1]\) 于 \(0<a\le1\)，且 \(\nu_Z\{0\}=0\)。本结论也可在非零横动量下以 T13 交叉检验。对固定 \(p_*>0\) 在 (V5) 取所有 \(d\mid k\) 事件趋于预定的固定整数的整除数据，使 T13 在极限上成立。此时对每个 \(a>0\)，\(g_{p_*}(a+p_*^2)\) 的对数斜率乘 \(a\) 为 \(s(1-s)\)，其中 \(s=\sqrt{a/(a+p_*^2)}\)，选 \(p_*^2=3a\) 恰为 \(1/4\)。这里的主证不对随 \(p_*\) 改变的不可微点取导。

令 \(h(v)=(v^2+3v+3)e^{-v}\)，则 \(-h'(v)=v(v+1)e^{-v}\)。按 S15 用非负积分交换，
\[
 t^{7/2}b_Z(t)=4\pi\int_0^\infty v^{3/2}(v+1)e^{-v}
       \frac{\nu_Z[0,(v/t)^2]}{(v/t)^{1/2}}\,dv
   \ \downarrow\ 4\pi[\Gamma(7/2)+\Gamma(5/2)]\kappa_Z
   =L_Z .                                                         \tag{V8}
\]
支配可用任一固定较小正时间上的积分。因 (V7) 允许正质量点上的跳跃，本式只涉及累积量。

给出供下一节使用的统一界。记 \(F_Z(t)=t^2 b_Z(t),\ D_Z(t)=d(t,t,Z)\)。按 [#108 (14)](../../2026-12-14/physical-cusp108/README.md)，
\[
 D_Z(2t)\le F_Z(t)+2^{-4}D_Z(t).
\]
\(F_Z(t)\lesssim_Z t^{-3/2}\) 于 \(t\ge1\)，故二进迭代给 \(D_Z(t)\lesssim_Z t^{-3/2}\)。固定 \(t,Y>0\)，由 \(s^2d(s,RY,Z)\) 非增可控制 \(t\ge Y\) 的情形，\(t<Y\) 时用换轴
\[
 d(Rt,RY,Z)=(RY)^2 b_Z(Rt)-(Rt)^2 b_Z(RY)+d(RY,Rt,Z).
\]
因此
\[
 d(Rt,RY,Z)=O_{t,Y,Z}(R^{-3/2}).                                  \tag{V9}
\]
常数在 \(t,Y\) 的任意正紧盒可统一。注意此处先把 \(x\) 放开，没要求 \(x\) 和 \(R\) 同时增长。

## 4　固定横向整数的完整临界极限

写 \(s=11/4\)，\(w_k=\sum_{d\ge1}c_d(k)d^{-11/2}\)。展开 Ramanujan 和，再按除数求和可得
\[
 w_k=\frac{\sigma_{-9/2}(k)}{\zeta(11/2)},\qquad
 \sigma_{-\beta}(k)=\sum_{j\mid k}j^{-\beta},\quad
 \sigma_{-\beta}(0)=\zeta(\beta)\quad(\beta>1).
\]
这里只对正除数求和。对每个固定 \(Y,Z,t>0,\ k\in\mathbb Z,\ a\ge0\)，置 \(p=2\pi k/Y\)，则
\[
 \boxed{\begin{aligned}
 \lim_{R\to\infty}R^{-1/2}\omega_{(k,0)}(RY,Z)[0,(p^2+a)/R^2]
             &=2\pi Y\kappa_Z\,w_k\,a^{1/4},\\
 \lim_{R\to\infty}R^{3/2} J^\alpha(Rt,RY)
             &= L_Z (tY)^{-3/4}\mathcal E_{11/4}(\alpha+i t/Y),\\
 \mathcal E_s(\tau)&=(\Im\tau)^s
      +\sum_{d\ge1}\sum_{(b,d)=1}\frac{(\Im\tau)^s}{|d\tau-b|^{2s}} .
 \end{aligned}}                                                    \tag{V10}
\]
第二行收敛对全部实角一致。\(l\ne0\) 的行在首行这样的窗内最终为空。

### 4.1　先用 (V1) 给出临界上端

考虑 \(R\to\infty\) 时的目标点 \(Y_1=RY,\ \delta_1=a/R^2\)，\(a>0\)。此时 \(u_1=Y^2 a\) 固定，取
\[
 c=(u_1+K)^2/\sqrt{\delta_1}\to\infty.
\]
在同一路径上另选 \(\delta_2=b>0\) 固定，\(u_2=\sqrt c\,b^{1/4}-K\to\infty\)，\(Y_2=\sqrt{u_2/b}\to\infty\)。由 (V1) 和 (V5)，
\[
 \limsup \frac{F(Y_1,\delta_1)}{Y_1\delta_1^{1/4}}
 \le b^{-1/4}\rho_k[0,b].
\]
对 \(b\downarrow0\) 用 (V7) 和绝对收敛的除数和，右侧趋于 \(2\pi\kappa_Z w_k\)。这先证明 (V10) 首行的上端。对 \(a=0\) 用任意较大的正上端再缩小。不能把这一上端直接读成等式。

### 4.2　模不变性补齐所有下端

记 \(M(t,Y,\alpha)=L_Z(tY)^{-3/4}\mathcal E_s(\alpha+i t/Y)\)。对固定面积它模不变，级数在内紧集绝对一致收敛，因为对原始整数对只按整体符号取一次。其首项是 \(L_Z t^2 Y^{-7/2}\)。余项可逐项写成
\[
 L_Z t^2 Y^2
   \sum_{d\ge1}\sum_{(b,d)=1}
             [d^2t^2+Y^2(d\alpha-b)^2]^{-11/4}.
\]
按 \(b\bmod d\) 分组，在角上展平，令 \(v=Y(\alpha-b/d)\)。与 §2.2 的 Fourier 反演完全相同，只把 \(b_Z(T)\) 取为 \(L_Z T^{-7/2}\)，即对应累积量 \(\kappa_Z a^{1/4}\)。因此
\[
 \widehat M_k=\mathbf1_{k=0} L_Z t^2Y^{-7/2}
            +2\pi Y\kappa_Z w_k
                        \int_0^\infty g(t,p^2+a)\,d(a^{1/4}).
\]
正测度 \(R^{-1/2}S_R\omega_k^\Sigma(RY,Z)\) 的 \(g(t,\cdot)\) 积分恰为 \(R^{3/2}\) 乘原热权。按 (V9)，所有行在任一正时间上的这些积分之和一致有界。半时间支付远尾，K42 又给 \(|k|\) 上的一致指数尾。取任一列再提取各行局部弱极限，§4.1 的闭窗上端在开窗上先传到极限，再从上方缩窗。累积量上端可积分任意非负递减且趋零的光滑核，特别可积 \(g(t,\cdot)\)。配上 (V8) 可得
\[
 \limsup_{R\to\infty} R^{3/2}\widehat J_k(Rt,RY)
                  \le\widehat M_k(t,Y).
\]

令 \(D_R(\tau)=M(t,Y,\alpha)-R^{3/2}J^\alpha(Rt,RY)\)，其中固定 \(tY\)。\(D_R\) 对每个 \(R\) 均模不变。固定 \(y=t/Y\)，所有负 Fourier 系数的绝对值之和趋零，由刚证的逐项上端及一致尾界即得。因此
\[
 \limsup_R |D_R(\alpha+i y)|\le\limsup_R D_R(i y)
                          =\limsup_R D_R(i/y).
\]
在 \(i/y\) 处普通读数的非零标记部分非负，单留首项即给
\[
 \limsup_R D_R(i/y)
  \le L_Z(tY)^{-3/4}[\mathcal E_s(i/y)-y^{-s}]
  =O_{tY,Z}(y^{s-1})\qquad(y\downarrow0).
\]
余项上端可直接对每个 \(d\) 以最大项加积分估计。任给 \(\tau\)，用底行为 \((n,1)\) 的换基，其新虚部趋零。在每个固定新形状先取 \(R\) 上极限，再送 \(n\to\infty\)。这给 \(D_R(\tau)\to0\)。绝对值的上端只依赖固定的 \(y\) 和 \(D_R(iy)\) 及负系数之和，故对角一致。由 §2.3 的唯一性，各行的极限测度都已被确定。目标测度在包括阈值的所有窗端无原子，得 (V10)。

还可逐一保留纵整数的除数条件。对任一整数 \(m_0\) 有
\[
 \boxed{\quad
 \lim_{R\to\infty}
 \frac{\Omega_{(k,0),m_0}(RY,Z)[0,(p^2+a)/R^2]}{R^{1/2}}
   =\frac{2\pi Y\kappa_Z}{\zeta(11/2)}
          \sigma_{-7/2}(\gcd(k,m_0))\,a^{1/4} .
 \quad}                                                           \tag{V11}
\]
确实在 LA1 的推前中每个 \(d\mid k\) 给额外 \(d^{-1/2}\)，最后用
\[
 \sum_{d\mid k}c_d(m_0)d^{-9/2}\sigma_{-9/2}(k/d)
     =\sum_{j\mid(k,m_0)}j^{-7/2}.
\]
将 \(c_d(m_0)=\sum_{j\mid(d,m_0)}j\mu(d/j)\) 代入，余下的 Möbius 和消去全部非一项。\(k=0\) 时 (V9) 给固定有界窗上的统一上端，乘 \(|c_d(m_0)|d^{-4}\) 后可和。以上仍先在一张表上沿 \(x\) 取限，不把 (V11) 当成固定整数在两根空间边共同增长时的公式。

## 5　有限旁观边的阈值上端

### 5.1　任意非零横整数和任意纵同余类

固定 \(Z>0\)。令 \(p=2\pi k/Y\)。有两个对 \(Y>0\) 和 \(k\ne0\) 一致的上端，第二个还对 \(m_0\in\mathbb Z\) 一致。下式的 \(o_Z(1)\) 在 \(\delta\downarrow0\) 下使用。
\[
 \boxed{\begin{aligned}
 \frac{\omega_{(k,0)}(Y,Z)[0,p^2+\delta]}{Y\delta^{1/4}}
 &\le 2\pi\kappa_Z w_k+o_Z(1),\\
 \frac{\Omega_{(k,0),m_0}(Y,Z)[0,p^2+\delta]}{Y\delta^{1/4}}
 &\le\frac{2\pi\kappa_Z}{\zeta(11/2)}
          \sigma_{-7/2}(\gcd(k,m_0))+o_Z(1).
 \end{aligned}}                                                    \tag{V12}
\]
当 \(\kappa_Z>0\) 时，依 (V10)–(V11) 这两个一致上端的系数对每个固定的整数数据都不能再缩小。若 \(\kappa_Z=0\)，两式仍给一致小量。

先证第二式。任取 \(\delta\to0\)，允许 \(Y,k,m_0\) 随之改变。提取子列，使每个固定整除事件及任一固定模数下的余类均稳定。对同一列的每个起点，(V1) 给出通向固定正余量 \(b<(2\pi/Z)^2\) 的比较。该处横长和参数为
\[
 u_2=(K+Y^2\delta)(b/\delta)^{1/4}-K,\qquad Y_2=\sqrt{u_2/b}.
\]
由于 \(k\ne0\)，有 \(Y_2\to\infty,\ |k|/Y_2\to0\)，无论原来的 \(Y\) 多小或多大。因 \(b<(2\pi/Z)^2\)，在 \(k/d\) 处看宽度 \(b/d^2\) 时可把第三整数零行换为第三整数总和。故
\[
 \limsup\frac{F(Y,\delta)}{Y\delta^{1/4}}
 \le \limsup\frac{\Omega_{(k,0),m_0}(Y_2,Z)
                [0,(2\pi k/Y_2)^2+b]}{Y_2 b^{1/4}} .
\]
令 \(b\) 避开所有 \(d^2e^2\) 倍的 \(\nu_Z\) 原子位置，其中 \(d,e\) 为任意正整数。在右端先截 LA1 的除数，再用 (V5) 于每个固定 \(d\mid k\)，此时 \(k/d\) 的固定整除事件也稳定。尾部在 \(1/Y_2\) 的归一化下统一受控，因为 \(2\pi |k/d|/Y_2\le 2\pi |k|/Y_2\to0\)，(V6) 的绝对积分上端适用于所有 \(k/d\)，固定闭窗可用一个正热权支付。因此可以先对右端取极限，再对 \(b\downarrow0\) 使用 (V7)。具体右端的极限为
\[
 2\pi\lim_{\rm 列}\sum_{d\mid k}\frac{c_d(m_0)}{d^4}
      \sum_{e\ge1}\frac{c_e(k/d)}{e^5}
         \frac{\nu_Z[0,b/(de)^2]}{b^{1/4}} .
\]
最后一个分数至多为 \(C_Z(de)^{-1/2}\) 于 \(b\le1\)，所以送 \(b\downarrow0\) 后用 (V11) 的除数恒等式即得第二式。只在已取到真正极限后才重组有符号系数。第一式可直接按 §4.1 用移动 \(k\) 作 (V5)，或在第二式对 \(m_0\bmod|k|\) 平均。

### 5.2　任一固定的非零旁观格矢

取 \(h=(k,l)\ne0\)，\(g=\gcd(k,l)>0\)。令
\[
 v=(-l/g,k/g)^{\mathsf T},\quad
 B=\operatorname{diag}(Y,Z),\quad L=|Bv|,\quad b=YZ/L,\quad
 P=2\pi g/b=|2\pi B^{-1}h|.
\]
对每个固定 \(Y,Z,h\) 有
\[
 \boxed{\begin{aligned}
 \limsup_{\delta\downarrow0}
       \frac{\omega_h(Y,Z)[0,P^2+\delta]}{\delta^{1/4}}
      &\le 2\pi b\kappa_L w_g,\\
 \limsup_{\delta\downarrow0}\sup_{m_0}
 \left[
       \frac{\Omega_{h,m_0}(Y,Z)[0,P^2+\delta]}{\delta^{1/4}}
       -\frac{2\pi b\kappa_L}{\zeta(11/2)}
                   \sigma_{-7/2}(\gcd(g,m_0))
 \right]&\le0 .
 \end{aligned}}                                                    \tag{V13}
\]
这里把 \(\kappa_Z\) 的参数换为实际正交周期 \(L\)。不需保留原格子倾斜分母的代价。

以 \(v\) 为第一基列，取 \(h\cdot v_1=g\) 的补列，旋转反射得到平面列 \((L,0),(u,b)\)，新标记 \((0,g)\)。按 T1 的整换基相容性，这次保留第三方向 \(x\) 上的实际纵整数 \(m\)。与无缝列 \((L,0),(0,rb)\) 比较，\(r\ge1\) 固定，置
\[
 \cosh d_r=1+\frac{(r-1)^2+(u/b)^2}{2r},\qquad
 E=\sqrt{P^2+\delta},\qquad
 E'=P/r+e^{d_r}(E-P),\qquad \delta'=E'^2-(P/r)^2 .
\]
原端 \(E_i\le E\) 蕴含新端 \(E_i'\le E'\)。先取纵整数 \(m=m_0+N!\)，令 \(x\to\infty\) 快到 \(m/x\to0\)，如 \(x=m^2\)。沿此列使用 LA1，两端都从上方以连续窗逼近，得到
\[
 E\Omega_{h,m_0}(Y,Z)[0,P^2+\delta]
     \le E'\Omega_{(g,0),m_0}(rb,L)[0,(P/r)^2+\delta'] .
\]
端点取法是先令原端变为稍大的连续上端，再按同一 T1 确定新端并继续从上方逼近。\(x\) 在两端相同。对固定 \(r\)，有 \(E'/E\to1/r,\ \delta'/\delta\to e^{d_r}/r\)。按 (V12) 取上极限，额外代价为 \((e^{d_r}/r)^{1/4}\)，再送 \(r\to\infty\) 此代价趋一。对 \(m_0\bmod g\) 平均给第一式。此处在每个固定 \(r\) 先取完 \(x\) 与窄窗极限。

由 [L31](../physical-light112/TRAJECTORY.md)，(V13) 也给有限纵长、高纵动量的逐一上端。设 \(m\to\infty,\ x_m/m\to0\)，按精确标记 \((m,h)\) 计
\[
 N_m(\delta)=\#\{i:0\le E_i(x_m)^2-(2\pi m/x_m)^2-P^2\le\delta\}.
\]
则
\[
 \limsup_{\delta\downarrow0}\limsup_{m\to\infty}
 \left[
 \frac{N_m(\delta)}{(2\pi m)\delta^{1/4}}
 -\frac{8\pi^2 b\kappa_L}{\zeta(11/2)}
                       \sigma_{-7/2}(\gcd(g,m))
 \right]\le0 .                                                     \tag{V14}
\]
只需固定 \(\delta>0\) 后按 \(m\bmod g\) 分有限类，取 \(S=2\pi m,\ u=1\) 作 L31。未对任意给定的 \(\delta_m\downarrow0\) 断言相同相对误差。

## 6　接入同轮的单长轴支撑下端

本节新增输入，与 §§1–5 的独立条件分开。采用 [同轮平方谱 E1](../physical-energy114/README.md) 对 \(D\) 的排除及 [同轮 C1、C15–C21](../physical-cusp114/README.md) 的单长轴推论，或直接假定在这张表的某一对固定 \(Y,Z>0\) 有
\[
                 \sum_h\omega_h(Y,Z)[0,\eta^2)=0
                          \qquad\text{某个 }\eta>0.                \tag{V15}
\]
本节只需这一支撑条件。对上面两份同轮稿按其结论调用，未在此另证 E1。

由 S5 及 (V15)，\(R\ge1,\ 0<a<\eta^2\) 时
\[
 0\le\omega_{(0,0)}(RY,Z)[0,a/R^2]
        \le R\,\omega_{(0,0)}(Y,Z)[0,a]=0.
\]
与 (V10) 首行的 \(k=0\) 比较，因 \(w_0>0,\ Y>0\)，立得
\[
                  \boxed{\quad \kappa_Z=L_Z=0.\quad}              \tag{V16}
\]
若对所有旁观边使用 E1 与 C21，则 (V16) 对所有 \(Z>0\) 成立。(V10)–(V14) 的右侧主系数全部消失。这里从未在原有限空间的零标记上假设整数低窗一致有限，也没有把 (V15) 的 \(\eta\) 当作沿 \(RY\) 不变的常数。

### 6.1　从系数消失再得到严格的幂次改进

在 (V15) 下，对该固定 \(Z\) 还存在 \(\varepsilon>0\) 使
\[
 \boxed{\qquad
 b_Z(t)=O(t^{-7/2-\varepsilon}),\qquad
 \nu_Z[0,a]=O(a^{1/4+\varepsilon/2}),\qquad
 d(Rt,RY,Z)=O_{t,Y,Z}(R^{-3/2-\varepsilon}) .
 \qquad}                                                         \tag{V17}
\]
时间、长度趋于无穷，质量平方趋零。这里 \(\varepsilon\) 允许依赖该表和固定旁观边。第二式由 S15 在 \(t=a^{-1/2}\) 只留小窗得到，第三式在缩小 \(\varepsilon\) 至 \(<1\) 后由 (V9) 的递推得到。只证第一式。

记 \(L(t)=t^{7/2}b_Z(t)\)，\(Q(t)=t^{3/2}D_Z(t)\)。若 \(L\) 在一处为零，则 S15 给 \(\nu_Z=0\)，结论已明。以下 \(L>0\)，且由 (V8) 非增。反设每个 \(\varepsilon>0\) 都有 \(t^\varepsilon L(t)\) 在 \(t\ge1\) 无界。令 \(j\ge2,\ \epsilon_j=j^{-2}\)，取 \(P_j\ge e^{4j}\) 使
\[
 s^{\epsilon_j}L(s)\le P_j^{\epsilon_j}L(P_j)
                         \quad(1\le s\le P_j).
\]
可在扩大的有界段上取最大值。置
\[
 r_j=P_j e^{-2j},\qquad S_j=e^j,\qquad R_j=r_j S_j,\qquad
 \ell_j=L(P_j).
\]
于是对每个固定 \(t>0\)，
\(L(r_jt)/\ell_j\to1,\ L(R_jt)/\ell_j\to1\)，理由是两比值均介于 1 与 \((P_j/(r_j t))^{\epsilon_j}\) 之间，充分大 \(j\) 时成立。又
\[
 Q(2s)\le 2^{3/2}L(s)+2^{-5/2} Q(s)
\]
给
\[
 L(s)+Q(s)\le C\ell_j \max(1,(P_j/s)^{\epsilon_j})\qquad(s\ge1).
                                                                    \tag{V18}
\]
确实 \(L\) 在 \(s>P_j\) 只会减小，\(Q\) 的逐步迭代费用是公比至多 \(2^{-5/2+\epsilon_j}\) 的几何和，末段 \(s\in[1,2]\) 可由 \(L(2)>0\) 及这段的有界性支付。

**在较早尺度复用 (V5)。** 定义
\[
 \begin{aligned}
 b_j(t)&=r_j^{7/2}b_Z(r_jt)/\ell_j,&
 J_j^\alpha(t,Y)&=r_j^{3/2}J^\alpha(r_jt,r_jY)/\ell_j,\\
 \nu_j&=r_j^{1/2}S_{r_j}\nu_Z/\ell_j,&
 \omega_{j,k}(Y)&=r_j^{-1/2}S_{r_j}\omega_k^\Sigma(r_jY,Z)/\ell_j .
 \end{aligned}
\]
\(J_j\) 的首项仍为 \(t^2 b_j(Y)\)，其余 Fourier 系数仍由 \(g(t,\cdot)\) 作用于 \(\omega_{j,k}\) 给出。\(b_j(t)\to t^{-7/2}\)，且
\[
        \nu_j[0,a]\to \kappa_* a^{1/4},\qquad
                    \kappa_*=\frac{2}{21\pi^{3/2}}. 
\]
为核对后一式，S15 中 \(r_j^{1/2}S_{r_j}\nu_Z/\ell_j\) 的热读数恰为 \(b_j\)。正核控制紧窗，半时间控制远尾。唯一性可沿 S15 上方的二维能量测度取普通热变换。累积量在能量 \(E>0\) 处为 \(2\pi E\int(E^2-a)_+d\nu(a)\)，先除以 \(2\pi E\)，再将 \(E^2\) 的函数在负轴延零，求两次分布导数便能恢复测度，包括原点。候选累积量的常数由 (V8) 校准。

对任意固定 \(k\) 及任意 \(Y_j\to\infty\)，(V5) 在上述归一化下成立，即
\[
 \frac1{Y_j}\omega_{j,k}(Y_j)
        [0,(2\pi k/Y_j)^2+a]
       \ \longrightarrow\ 2\pi\kappa_* w_k\,a^{1/4}\qquad(a>0). \tag{V19}
\]
这里不能只说先对每个 \(j\) 用 (V5)。以下给出共同尾界。固定热时间 \(t>0\)，(V18) 对所有 \(s\ge t\) 使 \(b_j(s)\le C_t s^{-7/2}\) 且 \(r_j^{3/2}D_Z(r_js)/\ell_j\le C_t s^{-3/2}\)。在 §2.1 的最短形状 \(U\gtrsim r\ge t\) 处，(V9) 的同一实换轴和时间单调性给
\[
 \frac{r_j^{3/2}}{\ell_j}d(r_jU,r_jr,Z)\le C_t r^{1/2}/U^2,
 \qquad |J_j^\alpha(t,Y_j)|\le C_t (tY_j)^2 r^{-11/2}.
\]
若 \(U<r\)，只需二者同阶及固定更小的时间下端。故 (V6) 的尾费至多 \(C_t H^{-7/2}\)，与 \(j\) 无关。在每个固定中心盒中，主项由 \(b_j(dR)\to(dR)^{-7/2}\) 及支配收敛给出，余缝部分由刚证的 \(U^{-2}\) 上端支付。§2.2–2.3 随即给 (V19)。这一步只对已取完第一个长轴的测度作归一化，并未重取物理层。

**在较晚尺度补齐上、下端。** 归一化后的 \(\omega_{j,k}\) 仍满足 (V1)，因为 \(Y,\delta\) 同时换为 \(r_jY,\delta/r_j^2\) 时 \(u\) 不变，两个端点的比值只乘同一常数。在 §4.1 取目标 \(S_jY,\ a/S_j^2\)，另端取固定 \(b>0\)，于是另端 \(Y_2\to\infty\)，正可用 (V19)。这给
\[
 \limsup_j \frac{R_j^{-1/2}}{\ell_j}
   \omega_k^\Sigma(R_jY,Z)[0,(p^2+a)/R_j^2]
       \le 2\pi Y\kappa_* w_k a^{1/4}.
\]
再对 \(R_j^{3/2}J^\alpha(R_jt,R_jY)/\ell_j\) 用 §4.2。首项趋于 \(t^2Y^{-7/2}\)，(V18) 确保每个固定形状均有半时间热和上端，故 §4.2 的负系数尾界和模不变论证逐字适用，得到上一显示式的等号极限。现在固定 (V15) 那一对 \(Y,Z\)，取 \(k=0,\ 0<a<\eta^2\)。左侧由 S5 恒为零，右侧严格正，矛盾。这证明 (V17)。

### 6.2　把改进的幂一致传到横向非零行

在 (V15) 下取 (V17) 中的 \(\varepsilon\)，令 \(\beta=1/4+\varepsilon/2\)。则在所有 \(Y>0,\ k\ne0,\ m_0\in\mathbb Z,\ 0<\delta\le\delta_0(Z)\) 上有
\[
 \boxed{\quad
 \omega_{(k,0)}(Y,Z)[0,p^2+\delta]
       +\Omega_{(k,0),m_0}(Y,Z)[0,p^2+\delta]
                 \ \lesssim_Z\ Y\delta^\beta .
 \quad}                                                           \tag{V20}
\]
对 \(k=0\) 时的两项，只须限制 \(Y\ge Y_{\min}>0\)，常数再依赖该下端。这里和下文所有常数也可依赖该表。关键是允许 \(k\) 很大且 \(Y\) 很小。

先令 \(T\ge1,\ Y_2\ge T\)。在 (V6) 的证明中以 (V17) 代原上端，最短长度 \(r\ge T\)，所得上端为
\[
 |J^\alpha(T,Y_2)|\lesssim_Z(TY_2)^2r^{-11/2-\varepsilon},
 \qquad
 \int_0^1 |J^\alpha(T,Y_2)|d\alpha
       \lesssim_Z Y_2 T^{-5/2-\varepsilon}.
\]
在 \(Y_2=T\) 及长度相近的情形允许最短向量为纯空间列，换形与估计仍成立。每个真实 Fourier 系数均非负。由 \(g(T,a)\gtrsim_C T^{-2}\) 于 \(a\le C/T^2\)，故任给固定 \(C>0\)，
\[
  \sup_{k}\omega_k^\Sigma(Y_2,Z)[0,C/T^2]
                  \lesssim_{C,Z}Y_2 T^{-1/2-\varepsilon}.
\]
同一上端适用于 \(\Omega_{(k,0),m_0}\)，因为 \(|c_d(m_0)|\le d\)，推前只会缩小所需窗，对 \(\sum d^{-3}\) 求和即可。

回到 \(Y,\delta\)，取 \(T=\delta^{-1/2}\)。在 (V1) 路径上选另一端 \(\delta_2=16\delta\)。则
\[
 u_2=K+2Y^2\delta,\qquad
 Y_2^2=u_2/(16\delta),\qquad
 (2\pi k/Y_2)^2+\delta_2\le32\delta .
\]
\(k\ne0\) 使 \(Y_2\ge(\pi/2)T\)，故刚证的上端可以应用。再乘 (V1) 中的 \(Y\delta^{1/4}/(Y_2\delta_2^{1/4})\) 得 (V20)。这里改变纵长不是必要步骤，第一个长轴的极限已经取完。

当 \(k=0,\ Y\ge Y_{\min}\)，S5 和 (V15) 给出常数 \(\eta_0>0\)，使 \(Y^2\delta<\eta_0^2\) 时目标窗为空，含 LA1 中每个推前项。其余情形 \(Y\ge\eta_0 T\)，在上面的热估计取 \(T'=\min(1,\eta_0)T\) 即够。若 \(\delta_0\) 需要再缩小以保证 \(T'\ge1\)，可改动依赖 \(Y_{\min}\) 的常数覆盖余下有界段。

同样的 (V13) 换基和 (V14) 单侧比较把指数 \(\beta\) 传到每个固定 \(Y,Z,h\ne0\)，在相应 \(L\) 上使用 (V15) 并允许常数依赖形状。具体有
\[
 \sup_{m_0}\Omega_{h,m_0}(Y,Z)[0,P^2+\delta]\lesssim_{Y,Z,h}\delta^\beta,
 \qquad
 \limsup_{m\to\infty}N_m(\delta)/m\lesssim_{Y,Z,h}\delta^\beta .
\]
此处的 \(\beta\) 取自实际正交周期 \(L\) 的 (V17)。只要原先的 \(d\) 和 \(b_Z\) 同时有 (V17) 的更高次幂版，上述传递还可使用相应更高指数。

### 6.3　用单行读回双长轴支撑

定义 \(a_Z=\inf\operatorname{supp}\nu_Z\) 和
\[
 a_0(Y)=\inf\operatorname{supp}\omega_{(0,0)}(Y,Z),
\]
空测度的下端取 \(+\infty\)。有
\[
 a_Z=0\quad\Longrightarrow\quad
                 a_0(Y)\to0\quad (Y\to\infty).                     \tag{V21}
\]
这里是全极限。事实上取任意 \(0<a<(2\pi/Z)^2\)，由 (V5) 的 \(k=0\) 行及开窗下端，
\[
 \liminf_{Y\to\infty}Y^{-1}\omega_{(0,0)}(Y,Z)[0,a)
   \ge 2\pi\sum_{d\ge1}\frac{\varphi(d)}{d^5}\nu_Z[0,a/d^2)
   \ge 2\pi\nu_Z[0,a).
\]
即使第一批长度上该行为空，右端严格正时最终亦不可能为空。特别只需在某一列 \(Y_j\to\infty\) 上给零旁观行统一的正支撑下端，就能排除 \(a_Z=0\)。目前 (V15) 经 S5 只保证常数乘 \(Y^{-2}\) 的支撑下端。这不足以单独满足上述检验。

## 7　反向对照：最优形变比较本身不迫使双长轴有硬隙

这里给一族**只在质量测度层**的反向对照，保留 (V2) 的全部有限方向和 (V5) 的算术系数。它有 (V15)，但 \(\nu_Z\) 在每个正小窗都有质量。最后指出它违反的模不变式。这个例子不能充当原实表或物理反例。

固定 \(Z\)，第三整数非零的行置空。取
\[
 \nu_Z[0,a]=\sqrt a,\qquad
 F_k^{\rm prim}(Y,\delta)=\frac{2\pi Y}{\zeta(6)}
            \big(\delta-\mathbf1_{k=0}/Y^2\big)_+^{1/2}.
\]
这里 \(p=2\pi k/Y\)，与 §1 一样先从窗端扣去 \(p^2\)。按 LA4 构造
\[
 \begin{aligned}
 \Omega_{(k,0),m}[0,p^2+\delta]
   &=\frac{2\pi Y}{\zeta(6)}
       \sum_{d\mid(k,m)}d^{-4}
               \big(\delta-\mathbf1_{k=0}d^2/Y^2\big)_+^{1/2},\\
 \omega_{(k,0)}[0,p^2+\delta]
   &=\frac{2\pi Y}{\zeta(6)}
       \sum_{d\mid k}d^{-5}
               \big(\delta-\mathbf1_{k=0}d^2/Y^2\big)_+^{1/2}.
 \end{aligned}                                                     \tag{V22}
\]
每个 \(Y\) 的总支撑在 \([Y^{-2},\infty)\)，且 S5 成立。纵整数平均与每个模数的算术重组均按 LA4 成立。\(Y\to\infty\) 时除以 \(Y\)，第二式与
\(2\pi\sigma_{-5}(k)\sqrt\delta/\zeta(6)\) 之差趋零，对移动 \(k\) 也成立，因为只在 \(k=0\) 才有截断。这个值正是 (V5) 的
\(2\pi\sum c_d(k)d^{-5}\nu_Z[0,\delta/d^2]\)。S15 在此给 \(b_Z(t)=32\pi/t^4\)。沿 (V1) 的路径，除去常数后每个被加项的比值为
\(\delta(u)^{1/4}(1-\mathbf1_{k=0}d^2/u)_+^{1/2}\)，确实非减。

### 7.1　保留所有有限比较

逐项证明 (V2)。把 \(H=I-\epsilon v n^{\mathsf T}\) 连到恒等矩阵，固定 \(n^\perp\) 上的向量。令 \(H_s n\) 在以 \(n\) 为竖直方向的上半平面内，从 \(n\) 到 \(Hn\) 走单位双曲速度的测地线，\(0\le s\le d\)。由 [T1 §3](../physical-stress113/README.md) 的半圆或竖线参数化，路长恰为 (V2) 的 \(d\)，且
\[
 \dot H_s H_s^{-1}=-v_s n^{\mathsf T},\qquad |v_s|=1.
\]
具体 \(v_s=-(H_s n)'/(n\cdot H_s n)\)。置
\[
 P_s=H_s^{-\mathsf T}P,\quad f_s=|H_s e_2|,\quad
 u_s=H_s e_2/f_s,\quad E_s=P_s\cdot n+e^{-s}(E-P\cdot n).
\]
原式 (V22) 中每个除数对应一个常数 \(c\ge0\)，\(k\ne0\) 时 \(c=0\)，\(k=0\) 时 \(c\) 为该除数平方除以 \(Y^2\)，并有 \(P_s\cdot u_s=0\)。要证在 \(E_s>0,\ A_s=E_s^2-|P_s|^2-c/f_s^2>0\) 上
\[
                     (\det H_s)E_s\sqrt{A_s}
                         \quad\text{非增}.
\]
这正把 (V2) 中的 \(f_s\) 与 \(g_s\) 合并为行列式。

令 \(r=P_s/E_s,\ z=c/(f_s E_s)^2\)，暂略去 \(v_s,u_s\) 的下标。由 \(\dot P_s=n(v\cdot P_s)\) 及 \(\dot{\log f_s}=-(v\cdot u)(n\cdot u)\)，上式的负对数导数乘 \(1-|r|^2-z\) 等于
\[
 \begin{aligned}
 &(1-|r|^2-z)\,[1+v\cdot n-(v+n)\cdot r]\\
 &\qquad +(1-v\cdot r)(1-n\cdot r)+z(v\cdot u)(n\cdot u).
 \end{aligned}                                                     \tag{V23}
\]
这是 \(z\) 的仿射式。取 \(r=(\rho,0)\)，\(M=1-\rho^2\)。在 \(z=0\) 时 (V23) 等于
\[
 (1+M)(1-\rho n_1)+v\cdot(n_1-(1+M)\rho,M n_2).
\]
常数项为正，其平方减去向量模平方为
\(M[(1+M)(1-\rho n_1)^2+M^2]\ge0\)。
有正 \(z\) 时 \(u\) 垂直于 \(r\)，可取为第二方向。在另一端 \(z=M\)，用
\(1-\rho v_1\ge\sqrt M\,|v_2|\) 与同一 \(n\) 界，仍得非负。故所需单调性成立。若终点贡献为正，则包含终点的正区间不可能从一个零贡献点开始，因而可以一直比较到起点。各项求和给 (V2)。

### 7.2　完整模变换能识别这个例子

若将 (V22) 中的两个阈值截断都改成零，按 §4.2 的同一展平积分，这次取 \(s=3,\ b_Z(t)=32\pi/t^4\)，得到的 \(J\) 正好为
\(32\pi(tY)^{-1}\mathcal E_3(\alpha+i t/Y)\)。恢复截断只减少 \(k=0\) 的系数。差在固定面积下只依赖 \(y=t/Y\)，对每个有限 \(y\) 严格正，在 \(y\to\infty\) 时至多为未截断模型的零行热项 \(O_{tY}(y^{-2})\)，故不恒定。一个只依赖 \(y\) 的模不变函数必须为常数，因为 \(y\) 经反演可以到达任一 \(0<v\le1/y\)。所以 (V22) 不满足完整的 (V10) 上游模变换。

这说明即使保留最优的两方向有限形变和全部单整数的长轴主项，也不能只用支撑和路径单调性把 \(Y^{-2}\) 的零行下端提高为统一常数。要从这些路线继续到双长轴硬隙，还须额外使用完整换轴或原有限谱的信息。

## 8　绕开长轴密度的单尺度硬隙判据

本节改在原剩余表 \(G\) 的**有限**空间比较，单独使用 [K7、K42、K49](../physical-cone110/README.md)、[实倍率弦公式 (67)](../../2026-12-14/physical-cusp108/REAL.md) 及 [同轮 C16–C17](../physical-cusp114/README.md) 的实轴证明。无需先假设 \(D=0\) 或 (V15)。写
\[
 \mathsf M(t;x,Y,Z)=\sum_{\mathbf m_i\ne0}e^{-tE_i(x,Y,Z)} .
\]
这里计入**所有非零三维标记**。当某根正在伸长的边上整数为零、另一边上整数非零时，也要计入。下面的初始检验只在一张有限形状的实表上使用。不涉及原格有限 \(n\) 的大量平凡零标记。

### 8.1　判据和反面

固定 \(Z>0,\ T\ge Z,\ 0<h\le1/4\)，令
\[
 m_0=\mathsf M(e^{-4h}T;T,T,Z),\qquad
 A_h=2^{-58}h^{12}.
\]
则
\[
 \boxed{\quad
 0<m_0<A_h
 \quad\Longrightarrow\quad
 E_i(x,Y,Z)\ge c=\frac{\log(A_h/m_0)}{4T}
       \quad(x,Y\ge T,\ \mathbf m_i\ne0),\qquad
 \nu_Z[0,c^2)=0 .
 \quad}                                                           \tag{V24}
\]
若 \(m_0=0\)，所有非零标记由 K7 处处为空，\(\nu_Z=0\)。例如在 \(h=1/4\) 上充分阈值是 \(2^{-82}\)，常数只取便于验算的整数幂。因而若 \(\nu_Z\) 支撑触零，每个 \(T\ge Z\) 都有
\[
                  \mathsf M(e^{-4h}T;T,T,Z)\ge 2^{-58}h^{12}
                             \qquad(0<h\le1/4).                   \tag{V25}
\]
与 (V21) 相比，这里没有先送一根轴到无穷，也无权重 \(x^{-2}\)。小于阈值是充分条件，本文未证明实际表上存在这样的 \(T\)。

### 8.2　一次伸长保住全部非零三维标记

下式中 \(Y_1,Y_2\le2T\)，改变第一根空间边，另两根省略。对任意 \(1\le r\le2,\ 0<u\le1/2,\ \lambda=e^{-u}\) 有
\[
 \boxed{\quad
 \mathsf M(\lambda T;rT)\le
                   2^{10}u^{-3}\mathsf M(\lambda^2T;T).
 \quad}                                                           \tag{V26}
\]
\(r=1\) 可直接使用时间单调性。以下 \(r>1\)，置 \(s=\lambda rT\)，记
\(\mathcal D(a,b)=G(a;b)-G(\sqrt{ab};\sqrt{ab})\)，在该式中两根旁观边相同。由 (67)，
\[
 \begin{split}
 0\le G(s/r;rT)-G(s;T)
    &\le\mathcal D(\lambda T,rT),\\
 G(s/r;rT)-G(s;T)
    &\ge s\int_0^\infty(e^{-s v}-e^{-rT v})N(v)\,dv .
 \end{split}                                                      \tag{V27}
\]
第一式用 \(\mathcal D(s,T)\ge0\)，第二式用 \(s<rT\) 及非负斜率。弦覆盖 \(N\) 在 (67) 中由全正根给出，非零三维标记的配对弦均可保留，见 [M3 的分拆](../physical-modular113/POSITIVE.md)。具体在任一正紧窗，原有序根的相对计数差可按标记分开，各标记 K7 保序配对给同号覆盖。非零标记在有限能窗只有有限个，扣除后全零标记覆盖仍非负。端点之外再以正积分放宽窗。

取一条保留的弦 \([E_i(rT)/r,E_i(T)]\)。K42 与三根空间边均不超过 \(2T\) 给 \(E_i(rT)\ge\pi/T\)。因此在该弦上
\[
 (rT-s)v\ge \pi(1-\lambda),\qquad
 s\int_{E_i(rT)/r}^{E_i(T)}e^{-sv}\,dv
       = e^{-\lambda T E_i(rT)}-e^{-sE_i(T)} .
\]
相加并使用 (V27) 得
\[
 \mathsf M(\lambda T;rT)
      \le\mathsf M(s;T)
           +\frac{\mathcal D(\lambda T,rT)}{1-e^{-\pi(1-\lambda)}} . \tag{V28}
\]
这正是跨两根空间边迭代所需的一步。只对第一根边的平移作角平均会漏掉第一标记为零的项。

为上控同面积差，令 \(R=r/\lambda<4,\ N_0=\lceil(\log R)/u\rceil\)，
\(a=R^{1/(2N_0)}\)。则 \(N_0\le2/u,\ a^2\le1/\lambda\)。在
\(z_j=\lambda T a^j,\ L_j=rT/a^j,\ 0\le j<N_0\) 上有
\(a^2 z_j\le L_j\le R z_j\)。按 C16–C17，
\[
 \begin{split}
 G(L_j;z_j)-G(L_j/a;a z_j)
   &\le\frac{L_j(L_j-a z_j)}{a^2z_j(a^2 z_j-a z_j)}
                \mathcal D(z_j,a^2 z_j),\\
 \mathcal D(z_j,a^2 z_j)&\le 2\mathsf M(z_j;a^2 z_j).
 \end{split}
\]
第一条来自 (67) 的凹性，第二条只需加纵移 \(z_j\sqrt{a^2-1}\) 再换轴至方形，方形的余缝读数不超过无缝值。系数至多
\(R(R-1)/(a-1)\le 2N_0R^2\le32N_0\)。
沿同一非零标记配回纵长 \(T\)，若 \(a^2 z_j\ge T\)，则 \(z_j E_i(a^2 z_j)\ge T E_i(T)/a^2\)。若 \(a^2 z_j\le T\)，则该指数至少为 \(a^2 z_j^2 E_i(T)/T\)。两种都不小于 \(\lambda^2 T E_i(T)\)。相加恰在同面积方形结束，得到
\[
              \mathcal D(\lambda T,rT)
                   \le64N_0^2 \mathsf M(\lambda^2 T;T).
\]
当 \(0<u\le1/2\)，\(1-e^{-\pi(1-\lambda)}\ge1-\lambda\ge u/2\)。代入 (V28)，用 \(s\ge\lambda^2T\)，系数至多 \(1+512u^{-3}\le 2^{10}u^{-3}\)。这证明 (V26)。

### 8.3　两根边同步迭代，最后允许其中一根继续伸长

取 \(T_j=2^j T,\ h_j=4^{-j}h\)。先从两根边均为 \(T_j\) 的形状出发。在第一根边用 (V26) 取 \(r=2,\ u=2h_j\)，第二根边再用 \(r=2,\ u=h_j\)。每次旁观边均不长于 \(2T_j\)。原热时间 \(e^{-4h_j}T_j\)，中间为 \(e^{-2h_j}T_j\)，终点为 \(e^{-h_j}T_j\)，总费用至多
\[
                        C_j=2^{17}h_j^{-6}.
\]
现在**只延长热时间**到 \(2e^{-h_j}T_j=e^{-4h_{j+1}}T_{j+1}\)。按每个真实整数副本展开，热时间加倍使新和不超过原和的平方。若只伸一根边、另一根不超过 \(T_j\)，不用的一步直接按时间单调性处理。于是沿任意先同步、后只伸长一根边的二进路径，记起步热时间上的全非零热和为 \(m_j\)，则
\[
 m_{j+1}\le(C_j m_j)^2,\qquad
 \sum_{j\ge0}2^{-j}\log C_j
    =58\log2+12\log(1/h)=-\log A_h .
\]
第二式用 \(\log_2 C_j=17+6\log_2(1/h)+12j\)。因此
\[
              m_j\le (m_0/A_h)^{2^j}.
\]
任一副本的权不超过 \(m_j\)，故在所有 \(x=2^iT,\ Y=2^jT\) 的形状，能量至少为 \(T^{-1}\log(A_h/m_0)\)。先走 \(\min(i,j)\) 次同步步，再伸长较大的边即可。一般 \(x,Y\ge T\) 从各自下邻的二进点按 K7 配对，总倍率损失至多 4，得到 (V24) 第一项。

再依次将 \(x,Y\) 送到无穷。对 \(t\ge1\)，先在有限形状用
\(\mathsf M(t)\le e^{-c(t-1)}\mathsf M(1)\)，除以 \(x^2\) 后用 [#108 (10)](../../2026-12-14/physical-cusp108/README.md) 得到 \(d(t,Y,Z)\) 的同一估计。再除以 \(Y^2\) 送 \(Y\to\infty\) 得 \(b_Z(t)\le e^{-c(t-1)}b_Z(1)\)。若某个 \(a<c^2\) 满足 \(\nu_Z[0,a]>0\)，S15 在该窗的正下端至少为 \(12\pi t^{-3}e^{-t\sqrt a}\nu_Z[0,a]\)，矛盾。

### 8.4　直接在时间等于两根边时检验

若 \(\nu_Z\) 支撑触零，还可推出
\[
 \boxed{\quad
       \mathsf M(T;T,T,Z)\gtrsim_{G,Z}(1+\log T)^{-12}
                                  \quad(T\ge\max(1,Z)).
 \quad}                                                           \tag{V29}
\]
由 K7 同时缩小时间与第一根边，及 #108 (10)，
\(\mathsf M(T/2;T,T,Z)\le\mathsf M(1/2;1,T,Z)\lesssim_{G,Z}T^2\)。
在 (V25) 中取 \(h=[16(1+\log T)]^{-1}\)，令 \(a=2(1-e^{-4h})\le8h\)。由 Hölder，
\[
 2^{-58}h^{12}\le\mathsf M(e^{-4h}T;T,T,Z)
     \le\mathsf M(T;T,T,Z)^{1-a}\,(C_{G,Z}T^2)^a.
\]
\(a\le1/2\)，且 \(a\log T,\ a|\log h|\) 有界，得到 (V29)。反过来，若沿某一列 \((1+\log T)^{12}\mathsf M(T;T,T,Z)\to0\)，就可启动 (V24)。这一步仍是有限空间热和的充分判据。

## 9　固定旁观形状也能读回双长轴硬隙

这里不再要求增长的热时间上有 (V24) 的小量。固定一对 \(Y,Z>0\)，先作 \(x\to\infty\) 的单长轴测度，再令横整数 \(k\to+\infty\)。仍用 \(p_k=2\pi k/Y\)。置
\[
 F_k(a)=Y^{-1}\omega_k^\Sigma(Y,Z)[0,p_k^2+a],\qquad
 R_k(a)=2\pi\sum_{d\ge1}\frac{c_d(k)}{d^5}\nu_Z[0,a/d^2].
\]
对任意固定 \(0<c<C\) 及 \(a>0\) 满足所有 \(\nu_Z\{a/d^2\}=0\)，有
\[
 \boxed{\begin{aligned}
 \lim_{k\to\infty}[F_k(a)-R_k(a)]_+ &=0,\\
 \lim_{N\to\infty}N^{-1}\!\!\sum_{cN\le k\le CN}
                          |F_k(a)-R_k(a)|&=0 .
 \end{aligned}}                                                    \tag{V30}
\]
第一式也适用于任意 \(a>0\)。这里 \(Y\) 保持固定，与 (V5) 中 \(k/Y\) 有界的条件不同。§9.4 给出等价的硬隙检验。以下只需 (V1)、(V5) 和既有单轴公式，不依赖 E1。

### 9.1　用两方向比较作单个整数的上端

固定 \(b>a>0\)。对 (V1) 的另一端取
\[
 Y_2^2=\frac{(K+Y^2 a)(b/a)^{1/4}-K}{b},\qquad K=(2\pi k)^2.
\]
于是 \(Y_2\asymp k\)，且 \(2\pi k/Y_2\) 趋于有限值。沿任一固定整除事件稳定的列，(V1) 和 (V5) 给
\[
 \limsup F_k(a)\le (a/b)^{1/4}\rho_*[0,b].
\]
再令 \(b\downarrow a\) 得首式，因为在这样的列上每个固定 \(R_k(a)\) 的极限都是 \(\rho_*[0,a]\)。这也给出对任意有限个窗端的共同单侧估计。

还需一个全轴共同上端。对 \(k\ge1,\ a>0\)，有
\[
                     F_k(a)\lesssim_Z 1+a^{3/2}.                 \tag{V31}
\]
说明大窗情形。重复 §6.2 的 \(b=16a\) 选择，\(T=a^{-1/2}\)，仍有 \(Y_2\ge(\pi/2)T\)。当 \(T\le1\) 时，在 (V6) 的最短长度 \(r\) 上，\(r\le1\) 的部分用 \(b_Z(r)\lesssim_Z r^{-6}\) 及
\(d(U,r,Z)\lesssim_Z r^{-2}U^{-2}\) 于 \(U\gtrsim r\)。两式来自 [#108 (8) 附近的层移及逐轴二次界](../../2026-12-14/physical-cusp108/README.md)。具体把长度同除以与 \(r\) 同阶的二进数，\(B_G\) 先付 \(r^{-4}\)，\(A_G\) 先付 \(r^{-2}\)，再沿 \(Z/r\) 至多付二次。对 \(d(U,r,Z)\) 先取 \(U=c_0 r\)，再用 \(U^2 d\) 非增。于是整个角圈上
\[
 |J^\alpha(T,Y_2)|\lesssim_Z(TY_2)^2(r^{-8}+r^{-5}),\qquad
 \int |J^\alpha(T,Y_2)|d\alpha\lesssim_Z Y_2 T^{-5}.
\]
故 \(F_k\) 在另一端除以相应的 \(Y_2\) 后至多取 \(O_Z(T^{-3})\)。由 (V1) 得 (V31) 于 \(a\ge1\)。其余用单调性。模型量 \(R_k(a)\) 也有同一上端，由 S15、小时间 \(b_Z(T)\) 的上端及 \(|c_d(k)|\le d\) 得到。

### 9.2　先固定第一个长轴的极限，再取助推极限

令 \(s\ge1,\ \gamma_s=(s+s^{-1})/2,\ \ell_s=(s-s^{-1})/2\)。记
\[
 \mathcal B_s(t,Y)
     =\sum_{k>0} e^{\ell_s t p_k}\int g(\gamma_s t,a)\,
                                          d\omega_k^\Sigma(Y,Z)(a).
\]
这是 [K58](../physical-cone110/SHELL.md) 中以 \(Y\) 作被平移轴的正纵部分，在**另一根轴 \(x\)** 除以 \(x^2\) 后取完 \(x\to\infty\) 的读数。每次先固定 \(s,t,Y\)。K42 给
\(\gamma_s E-\ell_s p_k\ge E/s\)，用 D16 的半时间去尾即可。因此 K58 在这次取限后仍成立。除 \(J^\alpha\) 中的首项外，\(k=0\) 和逆向频率在大热时间上均有界。共同项正好抵消。故
\[
 \lim_{s\to\infty}s^{-2}[\mathcal B_s(t,Y)-\mathcal B_s(Y,t)]
                  =\tfrac14[Y^2 b_Z(t)-t^2 b_Z(Y)].               \tag{V32}
\]

以下给两侧共同的上端。令 \(S=sY,\ u=2\pi k/S\)，则 \(p_k=su\)。由 L7 的第一种积分，
\[
 H_s(u,a):=s^{-1}e^{\ell_s t p_k}g(\gamma_s t,p_k^2+a)
       \longrightarrow
 H(u,a)=4\sqrt{\pi/t}\,u^{3/2} e^{-tu-ta/(4u)}
                        \quad(u>0,\ a\ge0).                       \tag{V33}
\]
确实在纵动量 \(q\) 的积分中令 \(w=q^2+a,\ E=\sqrt{s^2u^2+w}\)，指数为
\(t[u+\gamma_s w/(E+su)]\)，乘子为 \(2(E+1/(\gamma_s t))/s\)。极限的高斯积分给 (V33)。收敛对 \(u>0\) 及 \(a\ge0\) 的内紧盒一致。还有
\[
 u+\gamma_s(E-su)\ge u+\frac{w}{4u+2\sqrt w}
                       \ge c_0(u+|q|+\sqrt a)
\]
对某个绝对 \(c_0>0\) 成立，乘子至多为 \(C_t(1+u+|q|+\sqrt a)\)。这和 (V31) 支付大窗、大 \(u\) 及 \(u\downarrow0\) 的尾。具体每行的 \(H_s\) 积分至多 \(C_{t,Z}e^{-c_t u}\)，最后按 \(S^{-1}\sum_{k>0}\) 求和即可。

以 \(dF_k\) 表示按窗宽的正测度，则
\[
 \frac{\mathcal B_s(t,Y)}{S^2}
                       =\frac1S\sum_{k>0}\int H_s(u,a)dF_k(a).
\]
在每个正紧的 \(u\) 段，用 §9.1 沿任意子列再提取 \(u\) 和全部固定整除事件的极限。实际测度的每个极限在累积量上受 \(\rho_*\) 控制，所以对 \(a\) 递减的 \(H\) 的积分也有此上端。由子列反证，此处超出对应 \(dR_k\) 积分的正部一致为 \(o(1)\)。模型测度在长区间平均只留下 \(d=1\)，即 \(2\pi\nu_Z\)。先截固定 \(d\) 按余类作 Riemann 和，再由 (V31) 的同一绝对和界放开。因此
\[
 \limsup_{s\to\infty}\frac{\mathcal B_s(t,Y)}{s^2Y^2}
        \le \int_0^\infty du\int H(u,a)d\nu_Z(a)=b_Z(t)/4.
\]
最后一个积分由
\[
 4\sqrt{\pi/t}\int_0^\infty u^{3/2} e^{-tu-ta/(4u)}du
   =\pi t^{-3}\big[(t\sqrt a)^2+3t\sqrt a+3\big]e^{-t\sqrt a}
\]
及 S15 得到。该等式可对
\(\int_0^\infty u^{-1/2}e^{-bu-c/u}du=\sqrt{\pi/b}\,e^{-2\sqrt{bc}}\)
按 \(b\) 微分两次，再代 \(b=t,c=ta/4\)。初式可把 \(u=v^2\) 后配平方，对 \(\sqrt b\,v-\sqrt c/v\) 换元并用奇偶性。

反向先由 (V32) 取得下端
\(b_Z(t)/4-t^2 b_Z(Y)/(4Y^2)\)。为消去末项，沿用 [L2–L4](../physical-light112/LIGHT.md) 的同号差。固定 \(S\ge Y'>Y\)，在有限 \(x\) 的 \(k>0\) 标记内把热指数改成
\[
            t\left[\frac{2\pi k}{S}+\frac{S}{2Y}(E_i-p_k)\right] .
\]
沿 \(Y\mapsto Y'\)，K52 使括号非增，所以两端的热和差除以 \(t\) 非负非增。除以 \(x^2 S^2\) 后先送 \(x\to\infty\)，每个固定 \(S\) 上都可用正热尾，故同号性保持。原指数比该指数只多 \(tY(E_i-p_k)/(2S)\)，相对误差至多为 \(Y^2/S^2\)。由上面已证的半时间上端，改动后归一热和之差是 \(o(1)\)，另一端也同理。故对于 \(0<z<t\)，
\[
 0\le\limsup_{S\to\infty}
   \frac{\mathcal B_{S/Y'}(t,Y')-\mathcal B_{S/Y}(t,Y)}{S^2}
       \le \frac{t}{z}
       \left[\frac{b_Z(z)}4-\frac{b_Z(z)}4+
                         \frac{z^2 b_Z(Y)}{4Y^2}\right].
\]
下极限也非负。先送 \(z\downarrow0\)，再在下端中送 \(Y'\to\infty\)，得
\[
 \lim_{s\to\infty}\frac{\mathcal B_s(t,Y)}{s^2Y^2}
                                      =b_Z(t)/4 .                 \tag{V34}
\]
没有把初始 \(x\) 和 \(s\) 联合放大。

### 9.3　从饱和恢复累积量

(V34) 等于模型总和的极限。上面的正部已一致为 \(o(1)\)，尾部一致可舍，故在每个正紧 \(u\) 段
\[
 \frac1S\sum_{k}\left|\int H(u,a)d(F_k-R_k)(a)\right|\to0 .
\]
若 (V30) 第二式失败，因 (V31) 可取一列比例区间内的整数，使上式中的单个积分差趋零，而目标窗端的累积量差离零。再提取 \(u\)、整除事件和 \(dF_k\) 的局部弱极限。实际极限累积量处处不大于 \(\rho_*\) 的累积量。然而 \(H\) 关于 \(a\) 严格递减，\(-\partial_a H\) 处处正，两份积分相同就强迫两个右连续累积量处处相同。在目标连续点上矛盾，证得 (V30)。

### 9.4　全部纵整数共同的硬隙检验

固定 \(0<a<(2\pi/Z)^2\) 且 \(\nu_Z\{a/d^2\}=0\) 对每个 \(d\ge1\) 成立。令 \(\mu\) 为 Möbius 函数，
\[
 \nu_Z^{\rm prim}=\sum_{d\ge1}\mu(d)d^{-5}S_d\nu_Z,\qquad
 \mathcal R_{k,m}(a)=2\pi\sum_{j\mid(k,m)}j^{-3}
                                      \nu_Z^{\rm prim}[0,a/j^2].
\]
有
\[
 \boxed{\quad
 \frac1N\sum_{cN\le k\le CN}\sup_{m\in\mathbb Z}
 \left|\frac{\Omega_{(k,0),m}(Y,Z)[0,p_k^2+a]}{Y}
               -\mathcal R_{k,m}(a)\right|\longrightarrow0 .
 \quad}                                                           \tag{V35}
\]
事实上 LA1 给 \(\sum_{d\mid k}c_d(m)d^{-4} F_{k/d}(a/d^2)\)，因为窗内第三整数只能为零。每个固定 \(d\) 的误差平均由 (V30) 消去，统一尾由 \(\sum d^{-3}\) 和 (V31) 支付。代入 \(R_{k/d}\)，合并时使用
\[
 \sum_{d\mid(n,k)}d\,c_d(m)c_{n/d}(k/d)
                    =\sum_{j\mid(n,k,m)}j^2\mu(n/j).
\]
左边展开第二个 Ramanujan 和，把 \(j\) 取为 \(d\) 与其除数指标的积，剩下 \(\sum_{d\mid j}c_d(m)=j\mathbf1_{j\mid m}\)，得到右边。这给出 (V35)。虽该式也能从模型测度的正性取得正号，下面只需非负累积量下端
\[
 \nu_Z^{\rm prim}[0,b]\ge
 \Big(1-\sum_{d\ge2}d^{-5}\Big)\nu_Z[0,b]\qquad (b\ge0).
\]

于是 \(a_Z=0\) 时，任给 \(a>0\)，先在其内选取满足上面条件的较小正窗，就有某个 \(c_a>0\) 使
\[
 \inf_{m\in\mathbb Z}
     \Omega_{(k,0),m}(Y,Z)[0,p_k^2+a]\ge c_a Y
\]
对每个固定正比例区间中除 \(o(N)\) 外的全部 \(k\) 成立。反之，若 \(a_Z>0\)，则在某个固定小正窗上
\[
     \sup_{m\in\mathbb Z}\Omega_{(k,0),m}(Y,Z)[0,p_k^2+a]/Y
                           \longrightarrow0\qquad(k\to\infty).
\]
后者对每个固定 \(d\) 用 (V30) 的逐点上端，尾部仍用 (V31)。特别，只要在**一个固定的** \(Y,Z,a>0\) 上找到正比例的横整数，使每个横整数至少有一类纵整数的该窗质量任意小，即可排除双长轴触零。这里的正比例是沿某列 \(N\to\infty\) 在 \([cN,CN]\) 中占比有统一正下端。这个判据涉及第一根长轴的 \(\Omega\)，没有偷换为有限 \(x\) 上单个高动量格点的等号。

## 10　合并另一种单次伸长，阈值可用四次幂

利用 [同轮 X1–X3](../physical-extend114/README.md) 的单次伸长估计与 (V24) 的迭代，有下列加强。令
\[
 H_\rho(T)=\mathsf M(\rho T;T,T,Z),\qquad
 H_\rho^{(1)}(T)=\sum_{m_i\ne0}e^{-\rho T E_i(T,T,Z)} ,
\]
第二个和只要求第一根空间边上的整数非零，另两标记不作限制。对每个 \(1/2\le\rho<1,\ T>0\)，有
\[
 \boxed{\quad H_\rho^{(1)}(T)<2^{-118}(1-\rho)^4
          \quad\Longrightarrow\quad
          \inf\operatorname{supp}\nu_Z>0.\quad}                   \tag{V36}
\]
这里可不要求 \(T\ge Z\)。常数也可使用下文的未放宽值。特别若触零，则在 \(T\ge1\) 有
\[
                   H_1^{(1)}(T)\gtrsim_{G,Z}(1+\log T)^{-4}.      \tag{V37}
\]

**只计两根活动边的非平凡标记。** 写 \(\mathsf M_\parallel\) 计入 \((m_i,k_i)\ne(0,0)\) 的全部根。若改变 \(x,Y\) 中任一边，则相应的非零纵标记和不超过该和。在 (V27) 保留这些弦，(V28) 的 \(E_i(rT)\ge\pi/T\) 只须两根活动边不长于 \(2T\)，与第三边 \(Z\) 大小无关。C17 的角差只用当前被伸长方向的非零标记。因此 (V26)–(V24) 全部适用于 \(\mathsf M_\parallel\)，无需 \(T\ge Z\)。在 (V24) 最后一段，去掉的非零标记满足 \(m_i=k_i=0\)，它们除以 \(x^2\) 后没有热质量。由 D16–D17 的总极限在纵动量零点无质量，先取包含零的闭带再缩带即可。故所得 \(d\) 与 \(b_Z\) 没变。在 \(x=Y=T\) 上由两轴交换，
\(\mathsf M_\parallel(\rho T;T,T,Z)\le2 H_\rho^{(1)}(T)\)。

**仅在第一步用 X3。** 核对 X1 在这个子和上的使用。将 (67) 的原空间边取 \(t\)，倍率 \(r=X/t\ge1\)，热时间 \(2X\)，有
\[
 \mathcal D(t,2X)\ge G(2X;t)-G(2t;X)
       \ge\sum_{\parallel}\big[f(t E_i(X))-f(X E_i(t))\big],
 \qquad f(w)=2e^{-w}-e^{-2w}.
\]
第二式按 (V27) 的同一分拆保留部分弦。\(e^{-w}\le f(w)\le2e^{-w}\)，故 X1 第一行对 \(\mathsf M_\parallel\) 成立。第二行的伸长求和只用 C16–C17 和 K7，仍适用于该和。按 X3 以 \(\rho^{1/3}\) 作两次比较，得
\[
  \mathsf M_\parallel(T;2T,2T,Z)
      \le 2^{23}(1-\rho)^{-4}\mathsf M_\parallel(\rho T;T,T,Z)
      \le 2^{24}(1-\rho)^{-4} H_\rho^{(1)}(T).
\]
在 \(2T\) 上用 (V24)，此时取 \(h_*=(\log 2)/4>1/8\)，相应热时间正好为 \(T\)，且 \(A_{h_*}>2^{-94}\)。所以 (V36) 的左端足以启动迭代。起始温度的损失只付这一次，后续每一步都使用与 \(\rho\) 无关的 \(h_*\) 及其几何递减值。最后取 \(\rho=1-[4(1+\log T)]^{-1}\)，如 §8.4 用 \(H_{1/2}^{(1)}(T)=O_{G,Z}(T^2)\) 及 Hölder，得 (V37)。

第一根边的平移热亏量在整圈的平均值就是 \(H_\rho^{(1)}(T)\)，因为所有非零整数的角色平均为零。因而 (V36) 可以只在同一组有限长度和一个角变量上检验。尚未给出某个确定 \(T\) 满足该条件的原场证书。

### 10.1　立方上的同一检验直接排除无严格初值

现在三条边都伸长，记
\[
 K_\rho^{\rm ax}(T)
    =\sum_{m_i\ne0}e^{-\rho T E_i(T,T,T)},\qquad
       \tfrac12\le\rho<1 .
\]
这次另采用 [#108 W17](../../2026-12-14/physical-winding108/SIX.md) 的无严格初值推论，仍在本文开头的费用和首指数条件下。**若无严格初值，则每张剩余表和每个 \(T>0\) 都必须满足**
\[
                  \boxed{\qquad
                 K_\rho^{\rm ax}(T)\ge 2^{-209}(1-\rho)^6 .
                 \qquad}                                         \tag{V38}
\]
这是对单个轴平移亏量的显式下端，常数未求最优。若某张表在一个固定形状违反 (V38)，可在所引上游条件下使用[原严格初值到指定支撑相的接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。此处没有把剩余表的最小能量直接等同于相内的能隙。

先给直接激活阈值。若 \(0<h\le1/8\)，某个 \(T_0>0\) 有
\[
        \mathsf M(e^{-8h}T_0;T_0,T_0,T_0)<2^{-96}h^{18},
\]
则 (V26) 可按 §8.3 对三根空间边使用。取 \(h_j=h/8^j\)，在尺度 \(T_j=2^jT_0\) 用 \(u=4h_j,2h_j,h_j\) 各一次，边长在该步加倍或保持，尚未达到终点的边当前均为 \(T_j\)，其余边不超过 \(2T_j\)。若某根早已停止伸长、长度小于 \(T_j\)，其步骤只延长热时间，费用为一。总费用至多 \(2^{21}h_j^{-9}\)，热时间再加倍恰到下一步。加权总成本为
\(\sum_{j\ge0}2^{-j}[21+9\log_2(1/h)+27j]=96+18\log_2(1/h)\)。
所以对全部三边均不小于 \(T_0\) 的形状，所有非零三维标记有统一正能量下端，任意形状由二进点配回至多付 8 倍。按 §8.3 的同一顺序依次放开三根空间边，得到 \(C_G(t)\le e^{-c(t-1)}C_G(1)\) 于 \(t\ge1\) 且某个 \(c>0\)。最后一次取限用
\(b_Z(t)/Z^2\to C_G(t)\)，其中 \(t^2C_G(Z)/Z^2\to0\)。
这与无严格初值下 W17 的 \(C_G(t)\gtrsim t^{-6}\) 矛盾。

现在只在初始一步用 X1 三次，取 \(\sigma=\rho^{1/6}\)。对边长 \(2T\) 依次换为 \(T,\sigma T,\sigma^2T\)，热时间从 \(T\) 换为 \(\sigma^3T\)。再按 K7 把较短两边配回 \(T\)，热时间降到 \(\sigma^6T\)。故
\[
 \mathsf M(T;2T,2T,2T)
 \le 34^3 (1-\sigma)^{-6}2^6 \sigma^{-6}
                   \mathsf M(\rho T;T,T,T)
 \le 2^{41}(1-\rho)^{-6}K_\rho^{\rm ax}(T).
\]
这里 \(1-\sigma\ge(1-\rho)/6\)，\(\sigma^{-6}\le2\)，最后用立方三轴对称性。若 (V38) 失效，上式左侧小于 \(2^{-168}\)。在 \(T_0=2T,\ h=(\log 2)/8>1/16\) 即可使用上段的直接阈值。

### 10.2　有限角和固定时间的检验

(V36)、(V38) 中的单轴非零标记热和记为 \(K_{\rm ax}\)。令 \(\tau=\rho T\)，省略相应固定空间，\(G^\theta\) 为沿第一轴的实平移。对任意整数 \(q\ge2\)，置
\[
 \begin{aligned}
 D_q&=\frac1q\sum_{a=0}^{q-1}[G(\tau)-G^{a/q}(\tau)],\\
 Q&=G(\tau/2)-2G(3\tau/4)+G(\tau),\\
 U_q&=D_q+\frac{e^{-\pi\rho q}}{(1-e^{-\pi\rho q/2})^2}Q .
 \end{aligned}
\]
则
\[
               D_q\le K_{\rm ax}\le U_q,\qquad
                 \lim_{q\to\infty}U_q=K_{\rm ax}.                 \tag{V39}
\]
\(D_q\) 恰好保留第一整数不被 \(q\) 整除的根。遗漏的非零整数有 \(\tau E_i\ge2\pi\rho q\)，其在 \(Q\) 中的贡献为 \(e^{-\tau E_i/2}(1-e^{-\tau E_i/4})^2\)，其余二阶谱贡献非负。这给 (V39)。若用一个固定 \(q\) 的 \(U_q\) 严格低于相应阈值即可通过。反之若严格低于阈值的是 \(K_{\rm ax}\)，则必有某个有限 \(q\) 也通过。仅用一个余类亏量作上端会漏掉其余行。

每个 \(U_q\) 都只用有限实形状，三点差和角差消去同一层常数。可在原历史按固定参数取完各物理前缀，再按共同层列取聚点，不需把 \(q\) 与原层号一起送到无穷。若验证的是固定 \(q,\rho,T\) 的原层列下极限严格小于 (V38) 右端，则沿实现该下极限的子列再取共同剩余聚点即可。在原层读 \(Q\) 须使用共同四体积减法下的原迹，不能擅自让各时长重新归零。单独一个有限层的数值不等同于上述下极限。

### 10.3　半时间的加强：两只无缝盒给出更大阈值

在 \(\rho=1/2\) 时可以省去角读数，常数也可大幅提高。定义固定四体积的差
\[
 \Delta_G(T,Z)=G(T/2;2T,T,Z)-G(T;T,T,Z).
\]
下式第一行不需要预设无严格初值。第二行与 (V38) 同样使用无严格初值下的 W17。
\[
 \boxed{\begin{aligned}
 &\Delta_G(T,Z)<\tfrac12\,512^{-8/3}
                   \quad\Longrightarrow\quad \inf\operatorname{supp}\nu_Z>0,
                        &&T,Z>0,\\
 &\text{无严格初值}\quad\Longrightarrow\quad
       \Delta_G(T,T)\ge \frac1{3\cdot512^4}
                         =\frac1{206158430208},&&T>0 .
 \end{aligned}}                                                    \tag{V40}
\]
特别在立方上，若按同一原历史及共同减法取的上述两只盒之差沿原层列的下极限严格小于 \(1/206158430208\)，就能排除无严格初值。这里仍以本文开头的费用、首指数及实表条件为前提。这个充分条件没有要求先确定某个具体 \(D\) 值。

**第一步，只伸长一根边。** 另两边任意固定。记 \(M\) 为全非零标记热和，或固定一对活动边中至少一项非零的热和，要求正在伸长的边属于活动边。下面只需
\[
                  M(t;8t)\le 512\,M(t;2t)\qquad(t>0).            \tag{V41}
\]
取 \(X=8t\)，直接在 §10 开头 X1 的弦下端使用热时间 \(2X\)。每条弦的贡献为
\[
  2X\int_{E_i(X)/(X/t)}^{E_i(t)}
      (e^{-Xv}-e^{-2Xv})\,dv=f_2(w)-f_2(B),\quad
 w=t E_i(X),\quad B=X E_i(t),\quad f_2(w)=2e^{-w}-e^{-2w}.
\]
热时间若改为 \(\sigma X\)，相应原函数是 \(\sigma e^{-w}-e^{-\sigma w}\)，不能遗漏其在零点的因子 \(\sigma-1\)。这里固定 \(\sigma=2\)。由 \(e^{-w}\le f_2(w)\le2e^{-w}\)，且 K7 给 \(X E_i(t)\ge t E_i(2t)\)，得到
\[
                 M(t;8t)\le2M(t;2t)+\mathcal D(t,16t).
\]
对最后的差用四次 C16。取 \(a=\sqrt2\)，\(z_j=a^j t,\ L_j=16t/a^j\)，\(j=0,1,2,3\)。四步的比值 \(R_j=L_j/z_j\) 依次为 \(16,8,4,2\)，都不小于 \(a^2\)。每次的近方形上端是 \(2 M(z_j;2z_j)\le2 M(t;2t)\)，同缩时间与被伸长边即可。第四步后达到同面积方形。故 (V41) 的系数最多为
\[
 2+\frac{2}{4-2\sqrt2}\sum_{j=0}^3 R_j(R_j-\sqrt2)<512.
\]
用 \(1414/1000<\sqrt2<1415/1000\) 分别控制分子与分母即可有理核对。

**第二步，按四倍数迭代。** 初始 \(d=2\) 或 \(3\) 根活动边均为 \(T\)，时间为 \(T/2\)。每一步在仍需伸长的边上从 \(T_j=4^j T\) 变到 \(4T_j\)，已停下的边保持原长。(V41) 允许任意旁观长度，总系数至多 \(512^d\)。再将时间延长四倍，正整数重数给
\[
 m_{j+1}\le (512^d m_j)^4,\qquad
 m_j\le (512^{4d/3}m_0)^{4^j},
\]
其中 \(m_j\) 为对应活动标记热和。最后一式用 \(\sum_{j\ge0}4^{-j}=4/3\)。所以 \(m_0<512^{-4d/3}\) 就给统一正能量下端。沿四进点先走到最小目标边长，再逐个停止已到达的边，普通长度按 K7 至多损失 \(4^d\)。\(d=2\) 得 \(\nu_Z\) 的硬隙，\(d=3\) 则如 §10.1 与 W17 矛盾。

**第三步，用两只无缝盒控制起始热和。** 令 \(t=T/2,\ X=T\)，在 X1 弦下端只留第一标记 \(m_i\ne0\)。仍记 \(w=tE_i(X), B=X E_i(t)\)。由 K42、K52 分别得
\[
 w\ge\pi|m_i|,\qquad B-w\ge 2\pi|m_i|(X/t-t/X)=3\pi|m_i| .
\]
故 \(f_2(w)-f_2(B)\ge (1-2e^{-3\pi})e^{-w}+(1-e^{-\pi})e^{-w}\ge e^{-w}\)。另一方面 (67) 给出的总差正是
\(G(2X;t)-G(2t;X)=\Delta_G(T,Z)\)，因为第二项为同面积方形。于是 \(\Delta_G\) 上控单轴非零标记热和，活动标记初始总和由对称性至多为 \(d\Delta_G\)。合并即得 (V40)。没有将全零标记读成非负热和，也未在未减的原格上假定 K7 成立。

### 10.4　回到原来的 \(X_nJ_n\)，一个显式常数

(V41) 还可从长宽不同的起点出发。给定任意 \(S=(s_1,s_2,s_3)>0\)，\(0<t\le\min_i s_i/2\)。仍在无严格初值及 W17 的条件下，
\[
 \boxed{\qquad
 \mathsf M(t;S)\ge 512^{-\frac{8t}{3}\sum_{i=1}^3s_i^{-1}} .
 \qquad}                                                         \tag{V42}
\]
为证此式，取任意目标 \(S'=(4^{j_i}s_i)_{i=1}^3\)，各 \(j_i\) 为非负整数。把三列时长
\[
             \frac{s_i}2\,4^j,\qquad i=1,2,3,\quad 0\le j<j_i
\]
合并按非减顺序使用，相等者任意排序。到相应时长时把第 \(i\) 根空间边放大四倍，恰可用 (V41)，因为当前该边长正好等于两倍时长，其余边长任意。两步之间只增加热时间。设当前时长为 \(v\)，记 \(L=-\log\mathsf M(v)/v\)。单纯增加热时间使 \(L\) 非减，由正整数副本和幂和比较即得。每一步空间放大使 \(L\) 至多减少 \((\log512)/v\)。因此全部步骤的总损失至多
\[
            (\log512)\sum_i \frac{2}{s_i}\sum_{j\ge0}4^{-j}
             =\frac{8\log512}{3}\sum_i s_i^{-1}.
\]
若 (V42) 不成立，所有这些目标形状的 \(L\) 就有同一个严格正下端。每个非零标记副本能量至少为 \(L\)。任意更大实边长按 K7 配回只失去 \(4^3\) 的倍率。空和时同样得到所有非零标记为空。与 §10.1 相同，这和 W17 矛盾。这里没有要求三根边按相同速度增长。

取 \(t=1,\ S=S_*=(4,8,32)\)，上式指数为 \(-13/12\)。按 [#107](../../2026-12-14/physical-mark107/README.md) 无严格初值下的 \(h_n\to\infty\)，在同一聚点子列上记
\(Z_n(v;S_*)=h_n+G(v;S_*)+o(1)\)，只用 \(v=1,2,33/2,32\)。由于 \(K_n\) 与 \(Z_n\) 的对数差是同一空间上关于 \(v\) 的一次项，
\[
 X_n=\frac{Z_n(1)^2}{Z_n(2)}\sim h_n,\qquad
 X_nJ_n\longrightarrow
    \tfrac12[G(1)+G(32)-2G(33/2)] .
\]
该二阶差中的其余谱贡献均非负。对非零三维标记，K42 给 \(E_i\ge\pi/16\)，其单位副本贡献为 \(\tfrac12 e^{-E_i}(1-e^{-31E_i/2})^2\)。取实现下极限的子列再取共同聚点，得到
\[
 \boxed{\quad
 \text{无严格初值}\quad\Longrightarrow\quad
 \liminf_{n\to\infty} X_nJ_n
    \ge \tfrac12(1-e^{-31\pi/32})^2\,512^{-13/12}
    >\frac1{2000}.
 \quad}                                                           \tag{V43}
\]
最后用 \(512^{1/12}<17/10,\ e^{31\pi/32}>16\) 即足够。故在开头的全尾 \(X_nJ_n=O(1), b_n\to0\) 及上游输入下，哪怕只在某列有 \(X_nJ_n\le1/2000+o(1)\)，亦已足以排除无严格初值，再按所引原相接口接出共同正隙。此处没有证明原运行达到这个上端。

## 11　复算

从项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-cone114/check.py
~~~

脚本只用标准库及内置样本，不写文件。复算包括 (V2) 的投影和整圈换基、(V3)–(V4) 的一阶量、(V5) 与 (V10) 的积分归一、(V11) 与 (V35) 的除数重组、(V18) 的几何费用、(V23) 两端及中间值、(V24)–(V28) 的单次伸长常数和迭代总成本、(V33)–(V34) 的高斯积分、(V36)–(V39) 的角筛与系数，以及 (V40)–(V41) 的四次实倍率比较、四倍迭代常数及 (V42)–(V43) 的排序与原费用下端。整数与有理数部分精确，三角函数和数值积分只作回归。实表、无限极限、全纯延拓、谱分拆及原历史输入依赖正文和所引推导。

本版复算通过 23,253 组，数值积分最大归一化偏差为 \(6.21\times10^{-12}\)。另检验了 (V41) 弦积分在一般倍率下的零点系数，避免把倍率 \(17/16\) 所对应的 \(1/16\) 当成一。
