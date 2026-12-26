# 第 186 轮狄拉克　用真实联合倾斜同时检验一次交换和可预测长度

2026-12-17。式号 DPL。接 [原式 (29)、(54)–(60)](../physical-stride168/INPUT.md)、[DMO6–13、19、57–58](../physical-mode182/README.md)、[DTX26–39、51–57](../physical-twist183/README.md)、[DAC31、65–66、93–96](../physical-action184/README.md)、[DMM1–6、78、107、113–126](../physical-moment185/README.md) 和 [第 185 轮主稿](../physical-veil185/README.md)。本处研究作用交换，未把中性壳的交比换成作用交比。

## 短报告

给同一对原切片补三只真半圈，作用份额记 \(B_1,B_2,B_3\)。\(Z=(2B_1,2B_2),Y=2B_3\)。任意两份的平均归一作用是原 \(x=\beta S/L^2\)。原号数 \(M=X+O(1)\)，给 \(x\) 猜号的平方亏损 \(Q\)。取两根交换第三份的共同质量 \({\cal H}_k\)，也可只用一根，把 \((Z,Y)\) 与保留 \(Z\) 且另按任一概率密度抽 \(Y\) 的表取共同部分。

**只用一块固定大小的联合频窗即可作一项充分检验。** 取原和 \(x=B_1+B_2\) 及补半 \(Y\)，给两数分别加独立密度 \(g_\nu(v)=[3\nu/(8\pi)]\operatorname{sinc}^4(\nu v/4)\) 的噪声。令联合密度为 \(D\)，两边缘为 \(A_0,d\)。DPL54–56 给
\[
 \boxed{\quad
 \mathcal I_\nu=\iint\frac{D A_0 d}{D+A_0(d+M^{-1})}\,dzdy\ \ge a>0
 \quad\Longrightarrow\quad Q\ge c_a e^{-C_a/\nu^2}.
 \quad}
\]
只需 \(E e^{isx+itY}\) 在 \([-\nu,\nu]^2\) 的值，联合倾斜用同一对原切片的真分母。固定 \(\nu\) 时不另加重叠和矩前件。DPL50–53 证明在所查的表上，积分有固定正下端等价于交换共同部分中有固定质量可在平均 \(O(M)\) 长度内报中。DPL59 可把其它轴的读数放在同一根上。DPL63–66 证明每只复半圈核取前 \(M\) 个奇异方向，单频绝对误差已趋零。若要反演整张表，固定方窗每只核可取秩 \(M L^{o(1)}\)。没有证明 \(\mathcal I_\nu\) 沿真实 Wilson 历史有正下端。

**可以测量第三份在共同部分上还有多少可预测性。** 只给 \(Z\)，任意报一张可测实数集合 \(E_Z\)，按原 \(Z\) 平均 Lebesgue 长度 \(R\)。集合可以有任意多块，位置可以相差任意远。在交换的共同部分中，第三份落进它的**未归一质量** \(h\) 满足
\[
 \boxed{\quad Q\ \ge\
 \frac{c\,[h-kp_{\max}]_+^4}{1+k^2 R/M},\qquad
 p_{\max}\le 5/(4M).\quad}
\]
固定 \(k\) 时只要在这个共同部分上有固定正质量可用平均总长 \(O(M)\) 报中，就给 \(Q\) 固定下端。无须估作用矩、分位数、密度上下比或先选一个中心。还可换成一只按表密度直接算的有界积分 DPL23。DPL24–27 可让预测者看其余五个数，同时预测两根，或者只检验一张短段差的加法表。DPL28–32 给不相连频带上的联合 Fourier 检验，允许随频率选择其余实数的相位。

**已有结论的强弱。** 把三数只留下第一、第三份，立刻有 \({\cal H}_k\le {\cal H}_k(J^{\rm half})\)。因此固定 \(k\)、固定正重叠、\(Q\to0\) 时，\(|\Delta|\) 已经有 \(c M/Q\) 的正概率下端，直接由 DMO57 和 DTX52 得出。只需这个尺度时不必走 DMM115 的 \(\sqrt{m\log(1/Q)}\)。本轮新增的是**同一份共同部分上的密度和任意可测的预测**。在舍去 \(kp_{\max}+O(\sqrt Q)\) 质量后，同时有边缘 \(L^{3/2}\) 和给保留数后的 \(L^{4/3}\) 估计。对较粗的信息，允许只把号缩至一张短名单。DPL67–68 把 DMM116 的量级改为 \(Q\gtrsim(1+R/M)^{-1}\)，此处仍需交换重叠下端。DPL69–70 对原三半给带权的负阶矩，单独处理了未削减的坏质量。

**四向反查。** 第 8 节把 DMM118–125 的一轴障碍放到同一只四维周期格。四轴正步、同一可加作用和实裸倾斜、齐次局部参考权、四向实际短时迹，甚至把同一原根的四个方向各留两半、将四个补半一起交换，仍允许重叠有正下端且 \(Q_{\rm model}\asymp 1/M\)。此构造有额外离散场及随格增长的局部编码权。它不满足原 Wilson 面结构。未从原作用无条件推出上述任一正读数，也未控制七批的剩余相关或取得物理质量隙。

## 1　真圆、真票与归一

沿 [DY1–8、35–36、103](../physical-energy180/README.md)、[B1、11–12](../physical-bands140/README.md) 与 DMM1–5 的普通 S1 无界支。指定相、完整 Gauss 热迹、首根一份、全部动量、通量和整数重数、原短时热尾、共同四体积减法均保留。先给有限物理前缀、几何、精度和所需整步，在充分晚的参考外盒用同一相容充分细格，再扩外盒，最后增长物理层。用 \(u_j=2^ju_0\)，首根归零的热表 \(K_j\) 在空间 \(u_j(4,8,32)\)，工作方盒满足
\[
 \begin{gathered}
 X=K_j(1)^2/K_j(2)\to\infty,\quad
 X[K_j(1)K_j(3)/K_j(2)^2-1]=O(1),\\
 La_{\rm lat}=16u_j,\quad 8\mid L,\quad V=L^4,\quad L\ge X^4,\qquad
 \beta\to\infty,\qquad\beta=O(\log L).
 \end{gathered}\tag{DPL1}
\]
正边独立底为单位四元数概率 Haar，反向取逆，\(\Re\) 是基本半迹，每张正向面一次。原律 \(d\rho\propto e^{-\beta S}dU\)，\(S=\sum_p(1-\Re U_p)\)。每步 \(Y_t\) 用跨时面整份、两端空间面各半，均乘 \(\beta/L^2\)。给 \(W=(Z_{-L/4},Z_{L/4})\) 两张完整切向片。反射逐点固定它们。独立按真桥补半，均反射回第一半读对称原号 \(A_i\)，就在 \(\pm L/8\) 两片读。各份 \(B_i\) 用同一分母的半圈份额。写
\[
 \begin{gathered}
 U_i=2B_i,\quad Y=U_3,\quad Z=(U_1,U_2),\quad
 (U_i+U_j)/2\ \stackrel{\cal L}=\ x=\beta S/L^2=\sum_tY_t,\quad
 (U_i-U_j)/2\ \stackrel{\cal L}=\ \Delta\qquad (i\ne j),\\
 p_a=\Pr(A_i=a),\quad 3/(4M)\le p_a\le p_{\max}\le5/(4M),\quad
 M=X+O(1),\qquad \sum_a(Mp_a-1)^2=O(1),\\
 \delta=\Pr(l(x)\ne A)\le Q=1-E\|E[e_A\mid x]\|^2\le2\delta,\qquad
 0\le T=\log(1/Q)\le C(1+V/M^2).
 \end{gathered}\tag{DPL2}
\]
这里 \(l\) 是后验众数，同票取小，空处可测补值。 \(\Delta\) 为两半对 \(x\) 的贡献之差。每一对 \((U_i,U_j)\) 连同本侧号都是真圆两半的边缘。按 \(W\) 私下再投一票 \(J\)，律为 \({\cal L}(A_i\mid W)\)，与别的资料给 \(W\) 后独立。故对每对
\[
 \Pr(J\ne A_i)\le2\delta,\qquad
 \Pr\{J\ne l((U_i+U_j)/2)\}\le3\delta,\qquad \Pr(J=a)=p_a.
 \tag{DPL3}
\]
首式用两份真号以同一真和比较。\(J\) 只在证明里用。

原单根投影给外部和六钉内积，整色记 \(Q_i\)。沿 DY7
\[
 K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0,\qquad
 C_h(n)=\langle e_A,K^n e_A\rangle-\|E[e_A\mid x]\|_2^2,\quad
 0\le Q-C_h(n)\le C(1-\Gamma_n).
 \tag{DPL4}
\]
下标 \(h\) 仍指硬号。原式 (29) 始终用最初两份原场，预定中央整色内每对同名边分别保两份六钉内积之和，原序减换序。\(m_A\) 是辅助 \(e^{-v{\cal D}_\rho^*{\cal D}}\) 平稳首末异号率首次到 \(1/4\) 的正整数，\({\cal D}=\beta^{-1/2}\nabla\)。下文若取得 \(Q\) 固定下端，另需 \(C_h(m_A)=o(1)\) 才据此给固定下降。额外桥和交换只定义概率积分。

## 2　单位置共同部分只需一根上的两个支配

写 \(F={\cal L}(Z,Y),\ P={\cal L}(Z),\ \mu={\cal L}(Y)\)。令 \(\times\) 只换两根的 \(Y\)，\(k\ge1\)。取小者为有限测度，始终不归一，
\[
 \Xi=F^{\otimes2}\wedge k(F^{\otimes2})^\times,\qquad
 {\cal H}_k=\|\Xi\|,\qquad
 \zeta=\operatorname{pr}_{Z,Y}\Xi\le F\wedge k(P\otimes\mu).
 \tag{DPL5}
\]
两根可交换，两个真投影相同。投影后第二个支配来自另根的独立第三份。把 \(Z\) 只留 \(U_1\) 并用 DMO19 的单调性，得短报告中的两半比较。固定 \(k\) 时 \({\cal H}_1\ge{\cal H}_k/k\)。在那条比较里 \(B-B'=2\Delta\)。

以下证明只用
\[
              0\le\zeta\le F,\qquad
              \zeta(dz,dy)\le kP(dz)q(y)dy,\quad q\ge0,\quad \int q=1 .
 \tag{DPL6}
\]
可以直接用右边和 \(F\) 取小者，或另选 \(q\)，甚至取上确界。\(Y\) 有密度，给其余边后留严格内部一根时间边，六钉非零几乎处处即可。允许其他可测 \(Z\)，含同根的短段、异轴报告，要求 \((J,Y)\) 仍有 DPL2–3 规定的真票边缘。若 \(Z\) 自己泄露了 \(Y\)，DPL6 的共同部分可能为零。给 \(Z\) 取名单 \({\cal L}(Z)\) 时下文以花体表示候选集合，并记
\[
 \epsilon=\Pr(J\notin{\cal L}(Z)),\quad
 r_a=P\{a\in{\cal L}(Z)\},\quad
 u=\epsilon+\sum_{a:r_a>r}p_a\qquad(r>0).
 \tag{DPL7}
\]
若平均名单长 \(n\)，末项至多 \(n p_{\max}/r\)。单猜时有更好的口径。将猜号与真先验作最大耦合，给猜号按这个条件核随机改一次，另用私种子，先验恰为 \(p\)，改动概率至多 \(\epsilon\)。对 DPL6 两边都补相同种子，投回时不增加下文的凸积分。可取
\[
     r=p_{\max},\qquad u=2\epsilon\le6\delta
              \quad\text{当原猜号为 } l((U_1+U_2)/2).
 \tag{DPL8}
\]
也可以只留 \(Z=(U_1+U_2)/2\)，一根的表只有两实数。

## 3　从对角到给定其余数的密度

### 3.1　真实倾斜只用在对角上

记 \(\mu_W={\cal L}(Y\mid W)\)，\(\lambda_W={\cal L}((U_1+U_2)/2\mid W)\)。DMO8–13 在这里给
\[
 m_W(y)dy\le\mu_W,\qquad E[1-\textstyle\int m_W]\le b=Ce^{-cV},\qquad
             \lambda_W(dy)\ge c\,m_W(y)^2dy .
 \tag{DPL9}
\]
具体地，在内侧取 \(\gtrsim V\) 根互不共面的时间边，避开切口。给外部后 \(Y\) 是常数加 \(2/\sqrt V\) 倍独立和，每根密度正比于 \(e^{-w}\sqrt{w(2a-w)}\)，\(a=\beta|\text{六钉}|\)。有固定比例 \(a\ge3\beta\) 的外部之外只付 \(Ce^{-cV}\)。在离条件均值 \(c_0\sqrt V\) 内按目标点 \(y\) 倾斜，倾斜后均值附近一单位密度有统一上下端。两处 \(y\pm v, |v|\le1\) 的倾斜因子相消，故未倾斜密度的两点乘积下控 \(c\) 倍中点密度平方。对外部混合先用 Cauchy，再对 \(v\) 积分。只在右侧的 \(m_W\) 扣去坏外部和远尾。这里的 \(2\) 与 DPL2 的 \(Y\) 一致。由 DPL2 最终 \(b\le Q\)。

给 \(\zeta\) 在真侧按 \((Z,Y)\) 补 \(J\)，投出 \((J,Y)\)。删掉不在名单或 \(r_a>r\) 的号，代价至多 \(u\)。余下每号密度至多 \(kr q(y)\)，因为在 \(Z\) 上必须入名单。再删 \(a=l(y)\) 的部分只付 \(kr\)，这一步对所有号合计。与次密度 \(E[\mathbf1_{J=a}m_W(y)]\) 取小者，损失至多 \(b\)。于是存在可测的 \(0\le w_a(y)\le1\)，在 \(a=l(y)\) 时为零，使
\[
 \begin{gathered}
 m(y)=w_J(y)m_W(y),\quad \alpha=\int m\le1,\qquad
 a_j(y)=E[\mathbf1_{J=j}m(y)]\le kr q(y),\qquad
 a(y)=\sum_j a_j(y)\le d\zeta_Y/dy,\\
 \|\zeta\|-\int a\le u+kr+b,\qquad
              E\int m^2\le C\Pr(l(x)\ne J)\le C\delta .
 \end{gathered}\tag{DPL10}
\]
\(w_j\) 是最后保留密度与相应真票次密度之比，分母零处取零。末式先按 \(W,J\) 用 DPL9，再用 DPL3。以下期望都在隐藏的 \((W,J)\) 上作，\(\alpha=0\) 时凡含其分母者均取零。

### 3.2　用质量的平方根归一两条臂

在两只半圈数 \(v,y\) 上记 \(d(v,y)=l((v+y)/2)\)，置
\[
 \begin{aligned}
 K_j(v,y)&=E\!\left[\frac{\mathbf1_{J=j}m(v)m(y)}{\sqrt\alpha}\right],
 &K_*(v,y)&=K_{d(v,y)}(v,y),&D(y)&=\int K_*(v,y)dv .
 \end{aligned}\tag{DPL11}
\]
\(K_j\) 是非负秩一核的正混合。此处的 \(K_*\) 是逐点选一个号。固定 \(v,y\)，以 \(\mathbf1_{J=j}m(v)\) 作 Cauchy 的权，有
\[
 K_j(v,y)^2\le kr q(v)\,
 E\!\left[\frac{\mathbf1_{J=j}m(v)m(y)^2}{\alpha}\right].
 \tag{DPL12}
\]
先除以 \(q(v)\)，零处核也零。积分 \(v\) 正好消去 \(\alpha\)。用 \(K_*^2\le\sum K_j^2\)，得
\[
 \boxed{\qquad \int D(y)^2dy\le
   \iint\frac{K_*(v,y)^2}{q(v)}dvdy\le C kr\delta .\qquad}
 \tag{DPL13}
\]
在给 \(W,J\) 后写
\[
 g(y)=\frac1\alpha\int m(v)\mathbf1_{d(v,y)=J}\,dv,\quad
 c_1(y)=E[m(y)g(y)],\quad
 c_2(y)=E[m(y)g(y)/\alpha] .
 \tag{DPL14}
\]
于是 \(D(y)=E[m(y)g(y)\sqrt\alpha]\)，且 \(\int c_2\le1\)。两份均保留但读错的条件质量 \(e=\alpha\int m(y)(1-g(y))dy\le\alpha^2\)，由真边缘 \(Ee\le3\delta\)。故
\[
 \int(a-c_1)=E[e/\alpha]\le\sqrt{3\delta},\qquad
 c_1^3\le D^2c_2,\qquad
             \left(\int c_1^{3/2}\right)^2\le C kr\delta .
 \tag{DPL15}
\]
中式是对 \(mg\sqrt\alpha\) 和 \(mg/\alpha\) 用幂次 \(2/3,1/3\) 的 Hölder，末式再用一次 Cauchy。若直接把两臂除以 \(\alpha\)，DPL12 的积分会留下 \(1/\alpha\)，无法由原对角支付。

### 3.3　同一份削减后的测度

按 \(c_1/(d\zeta_Y/dy)\) 只在 \(Y\) 上削减 \(\zeta\)，得 \(R_z(y)P(dz)dy\)，\(\bar R(y)=\int R_z(y)dP(z)=c_1(y)\)。若 DPL8 中有私种子，现可积掉。DPL6 给 \(R_z\le kq\)，故
\[
 \int R_z(y)^{4/3}dP(z)dy\le k^{1/3}\int q^{1/3}c_1
           \le k^{1/3}\left(\int c_1^{3/2}\right)^{2/3}.
 \tag{DPL16}
\]
合计得第一项主结论，通用于 DPL6 的每一份共同部分，
\[
 \boxed{\begin{gathered}
 0\le R_z(y)P(dz)dy\le\zeta,\qquad
 \|\zeta\|-\iint R_z\,dPdy\le e_0=u+kr+b+\sqrt{3\delta},\\
 \left(\int\bar R^{3/2}\right)^2\le C kr\delta,\qquad
 \left(\iint R_z^{4/3}\,dPdy\right)^3\le C k^2 r\delta .
 \end{gathered}}\tag{DPL17}
\]
这是相对于**原** \(P\) 的密度。没有逐 \(z\) 归一化，也不主张给极罕见的 \(z\) 后仍有一致上端。不同 \(q\) 不必共用同一削减。对一个固定的 \(\zeta,q\)，以下所有集合与频率都共用这一份。

## 4　直接读同一张表

对任意可测 \(0\le w(z,y)\le1\) 及 \(0\le v(y)\le1\)，写 \(\zeta[w]=\int w\,d\zeta\)。DPL17 的 Hölder 形式为
\[
 \boxed{\begin{aligned}
 (\zeta[w]-e_0)_+^4&\le C k^2 r\delta\iint w^4\,dPdy,\\
 (\zeta[v]-e_0)_+^3&\le C kr\delta\int v^3dy .
 \end{aligned}}\tag{DPL18}
\]
在 DPL8 有 \(e_0\le kp_{\max}+C\sqrt Q\)。取 \(w=\mathbf1_{y\in E_z}\)，\(R=\int |E_z|dP\)。并列边缘用固定集合 \(S\)，有
\[
 \boxed{\begin{aligned}
 Q&\ge c\frac{[\zeta\{Y\in E_Z\}-kp_{\max}]_+^4}{1+k^2 R/M},\\
 Q&\ge c\frac{[\zeta_Y(S)-kp_{\max}]_+^3}{1+k|S|/M}.
 \end{aligned}}\tag{DPL19}
\]
两式均只读未归一质量。长度指实数 Lebesgue 长度。\(E_z\) 可以依赖整张已知表，\(Y-g(Z)\) 的任何碎片集都可使用。几段彼此远离不多收费。若给名单平均长 \(n\)，\(k\) 固定，所查质量超出 \(\epsilon\) 留固定余量，取 \(r=C_0 n/M\) 使 DPL7 删号代价小于余量一半。只要 \(n=o(M)\)，DPL19 第一行相应给 \(Q\gtrsim (1+nR/M)^{-1}\)。这允许留下无界个候选号，也允许固定正失配，只在真实票上付一次失配。

令 \(f_z\) 为 \(F\) 相对 \(P(dz)dy\) 的密度。DPL2 的三半表有此密度。以下有奇异部分的附加实验只取绝对连续部分。给任一密度预测 \(s_z(y)\)，\(\int s_z\le1\)，取
\[
 w(z,y)=\min(1,M s_z(y)),\quad
 \iint w^4 dPdy\le M.
 \tag{DPL20}
\]
特别取 \(s_z=f_z\)，或按其它报告拟合的一只核。若想用两根原交换权，记 \(\chi=d\Xi/dF^{\otimes2}\)。于是
\[
 \zeta[w]=E_{F^{\otimes2}}\chi\,\min(1,M s_Z(Y)),\qquad
 \chi=\min(1,k/D_{3,3})
 \tag{DPL21}
\]
在 DAC93 的原交比分母约定下成立。只用一根时，连交比都可以省去。写
\[
 H^\circ_k(q)=\int\!\!\int \min(f_z(y),kq(y))dP(z)dy
        \ge {\cal H}_k\quad\text{当 } q=d\mu/dy .
 \tag{DPL22}
\]
此时用 DPL6 最大的一份，得到
\[
 \boxed{\quad
 Q\ge\frac c{1+k^2}
 \left[\sup_{q,s}\iint
 \min(f_z(y),kq(y))\min(1,M s_z(y))dP(z)dy-kp_{\max}\right]_+^4 .
 \quad}\tag{DPL23}
\]
上确界只为表达可以任选。一个指定的 \(q,s\) 已经够用。还可直接令 \(s_z=f_z,q=d\mu/dy\)，保留一只确定的有界积分。DPL23 不用原号、解码器或额外的矩。它要求表上有足够的共同质量，并且这部分有可预测的长度，未证明真实表达到门槛。

## 5　两根共用的预测与多短臂

### 5.1　允许看其余五个数

把 \(E_z=\{y:f_z(y)>s\}\) 放入 DPL18，有 \(R\le1/s\)。在 DPL5 的两根中，取 \(G_s\) 表示两根各自在**真配对**下都满足 \(f_Z(Y)\le s\)。因此
\[
 \Xi(G_s^c)\le 2e_0+C(k^2r\delta/s)^{1/4},\qquad
 \mathbf1_{G_s}\Xi\le
 s^2 P(dz)P(dz')dy\,dy' .
 \tag{DPL24}
\]
只去一根时右端可用 \(sP(dz)dy\,F(dz',dy')\)，左端只付一根。给 \(Z\) 和对侧全部三数预测 \(Y\)，集合的平均长度为 \(R_1\)，用底 \(P\otimes F\)。给两根各自的 \(Z,Z'\) 预测 \((Y,Y')\)，平均面积为 \(R_2\)，用底 \(P\otimes P\)。两次报中的共同质量分别为 \(h_1,h_2\)。取 \(s\) 使两项同阶，
\[
 (h_1-e_0)_+^5\le C k^2r\delta R_1,\qquad
 (h_2-2e_0)_+^9\le C (k^2 r\delta)^2 R_2 .
 \tag{DPL25}
\]
零面积用 \(s\to\infty\)。特别是固定 \(k\)、固定正共同质量、DPL8 的口径下，沿 \(Q\to0\) 报中固定未归一质量至少分别需要 \(c M/Q\) 的平均长度、\(c M^2/Q^2\) 的平均面积。并未在两根上给定不同的第二根或换一个不同的位置。

### 5.2　把编码的大小与编码的多少分开

沿同一根的 \((U_3,U_1)\) 拼一只原圆。半圈任选 \(n\le L/2\) 段，\(L/2=nb_0+r_0,\ 0\le r_0<n\)，取 \(n-r_0\) 段长 \(b_0\)，其余长 \(b_0+1\)。令 \(D_i\) 为各段与对径段的原作用**份额**之差。两半用相同顺序的格步，各段在接缝仍各付半张空间面。于是
\[
            Y=U_1+2\sum_{i=1}^n D_i .
 \tag{DPL26}
\]
测定 \(Z\) 后给一个可能的和集 \(A_Z\)，或给任意实数 \(g_1(Z),\dots,g_d(Z)\)，允许很大。设每段能在 \(h_i\) 误差内表示为 \(\sum_{j=1}^d n_{ij}g_j(Z)\)，整数系数绝对值至多 \(b_1\)。允许联合选取这些系数。设此事在真表上失配概率至多 \(e\)。则
\[
 \begin{gathered}
 R\le 4\sum_i h_i\,(2nb_1+1)^d,\qquad
 Q\ge c\frac{[{\cal H}_k-e-kp_{\max}]_+^4}{1+k^2R/M}.
 \end{gathered}\tag{DPL27}
\]
第一式按每维的总系数计区间，只数可能的和，重叠还可再扣。确切用法是以这个上端代入第二式。若直接给和集，则用 \(R=2\int |A_Z|dP\)，\(e=\Pr(\sum_iD_i\notin A_Z)\)。若每段入同一张 \(d\) 个中心、误差 \(h\) 的表，计各中心次数即可改用 \(4nh\binom{n+d-1}{d-1}\)。所有式子只需在原三半上取失配概率，因为 \(\Xi\le F^{\otimes2}\)。固定中心的段表可只查一根原圆。即便分散的大跳让所有正阶矩发散，只要它们的和能按上述总长覆盖，仍有检验。若用 DMM3 的 \(m\) 种段位，须按原 \(m-1\) 个标准段和实际末段使用 DPL26，不能把余数抹掉。

## 6　不相连的频带

用 \(\widehat f(t)=\int e^{ity} f(y)dy\)。DPL17 的 \(R_z\) 仍是同一份。把 \(\zeta\) 相对 \(P(dz)dy\) 的密度记作 \(s_z^0(y)\)，定义
\[
 \mathcal A_\zeta(t)=\int |\widehat{s_z^0}(t)|dP(z),\qquad
 \mathcal A_F(t)=\int |\widehat f_z(t)|dP(z).
 \tag{DPL28}
\]
任意给 \(t\)，这等于在 \(Z\) 上可选任意单位复相位后的最大模。由三角和质量损失，
\[
 \Big[\mathcal A_F(t)-1+\|\zeta\|-e_0\Big]_+
 \le [\mathcal A_\zeta(t)-e_0]_+
 \le \int |\widehat R_z(t)|dP(z).
 \tag{DPL29}
\]
由 Plancherel 及卷积不等式
\(\int|\widehat R_z|^4=2\pi\|R_z*R_z\|_2^2\le2\pi(\int R_z^{4/3})^3\)。
后一项可在卷积内对 \(R_z(v)R_z(y-v)\) 拆出 \((R_z(v)R_z(y-v))^{2/3}\)、\(R_z(v)^{1/3}\)、\(R_z(y-v)^{1/3}\)，用 \(2,4,4\) 三指数再对 \(y\) 积分得到。对 \(z\) 用积分三角及 Jensen，
\[
 \boxed{\qquad
  \int_{\mathbb R}[\mathcal A_\zeta(t)-e_0]_+^4dt
     \le C k^2 r\delta .
 \qquad}\tag{DPL30}
\]
也可以查任意族 \(g_t(Z)\) 的联合相位 \(|E e^{itY+ig_t(Z)}|\)，它至多是 DPL29 左端截断前的 \(\mathcal A_F(t)\)。可查全频带、若干小窗或某个预给频率集。对真三半 \(Z=(U_1,U_2)\)，给端片时每半的特征函数为 \(a_W(t)=\widehat\mu_W(t)\)。有
\[
 \begin{aligned}
 E e^{itY+isU_1+ivU_2}&=E[a_W(t)a_W(s)a_W(v)],\\
 \mathcal A_F(t)&\ge \sup_{s,v\in\mathbb R}|E e^{itY+isU_1+ivU_2}|
       \ge E|a_W(t)|^2=\Phi(2t)\\
 &=\frac{\|T_{\rm W}(\beta(1-2it/L^2))^{L/2}\|_{\rm HS}^2}{Z_{\rm W}} .
 \end{aligned}\tag{DPL31}
\]
最后一行指 \(\Phi(2t)\)，用 \(s=-t,v=0\) 和 DAC31 的真实未归一一步。两端空间面各半。三因子期望仍须按 \(W\) 的**原两半**边缘求，不能改成三个独立端点的迹。用 \(s=t,v=0\) 则包括 \(|Ee^{2itx}|\)。例如固定 \(k\)，\({\cal H}_k\ge h_0>0\)，若 \(Q\) 足够小，DPL8 有 \(e_0\le h_0/2\)，故
\[
 \boxed{\quad
  M\int_{\mathbb R}[\Phi(2t)-1+h_0/2]_+^4dt\le C k^2 Q .
 \quad}\tag{DPL32}
\]
可以把 \(\Phi(2t)\) 换成 DPL31 上确界，或者直接把方括号换成 \([\mathcal A_\zeta(t)-h_0/2]_+\)。每个宽度都很小的共振窗仍要合计。若该左端有固定正下端即得 \(Q\) 正下端。只知零频处为一还不够。此检验不要求 \(\Delta\) 的 Mellin 矩存在一致上端。

## 7　固定格箱表与反向矩接口

### 7.1　先给原切片补三份，再统一分箱

取宽 \(h>0\) 的同一行半开箱，逐份读 \(U_i\) 所在箱及中点。以 \(dy\) 表每箱质量 \(h\) 的计数底，\(P\) 仍是实际保留数的概率。令 \(l_h(w)\) 为 \([w-h,w+h]\) 上 \(l\) 按长度的众数。若 \(|w-x|\le h/2\)，但 \(l_h(w)\ne A\)，在 \([x-2h,x+2h]\) 至少四分之一长度读错。于是所有中点平均的实际错误至多
\[
   \delta_h=\min\{1,4\sup_{|v|\le 2h}\Pr(l(x+v)\ne A)\}.
 \tag{DPL33}
\]
\(w\) 可随原场选择，包括把 \(x\) 自己取中点。DPL9 在箱 \(I\) 上有 \(\lambda_W(I)\ge (c/h)(\int_I m_W)^2\)。故在 DPL10 取 \(m_W^\#(I)=h^{-1}\int_I m_W\)，删掉 \(j=l_h(\operatorname{mid} I)\) 的箱，DPL11 取两个中点的平均再用 \(l_h\)。包含 \(J\) 的误差至多 \(2\delta+\delta_h\)。DPL17–27 的积分式仍成立，右端所有错误可统一上代为 \(Q+\delta_h\)，长度按所报箱数乘 \(h\)。DPL26 本身是精确值的恒等式，若只给箱，预测集合须计入所有可能相交箱的长度。上述做法直接分析箱表，未把箱后增大的共同质量反用到连续表。

从 DAC65 的原时间边网保留未倾斜密度 \(p\)，记中心为 \(m_0\)。沿 DMO9–11 令 \(K\) 为中心对数矩母函数。在 \(|w-m_0|\le c_0\sqrt V\) 中，选择 \(K'(\theta)=w-m_0\)，\(K''\) 有统一正下端，故 \(|\theta|\le C|w-m_0|\)。倾斜均值处密度在 \([c,C]\)，于是
\[
 \begin{gathered}
 I(w)=\theta(w-m_0)-K(\theta),\qquad I'(w)=\theta,\qquad
 c e^{-I(w)}\le p(w)\le C e^{-I(w)},\\
 \sup_{|w-m_0|\le R,\ |v|\le 2h}\frac{p(w)}{p(w+v)}
   \le C e^{C h(R+h)}\qquad (R+2h\le c_0\sqrt V).
 \end{gathered}\tag{DPL34}
\]
外部坏集和远尾付 \(Ce^{-cV}+Ce^{-cR^2}\)，原号已由其余边给定。取 \(R=C_0\sqrt{1+T}\) 使尾不超 \(CQ\)。DPL2 保证中心范围足够。得到
\[
 \delta_h\le C Q\exp[C h(\sqrt{1+T}+h)],\quad
 h\le c_1\sqrt{1+T}.
 \tag{DPL35}
\]
故 \(h\lesssim (1+T)^{-1/2}\) 时不损失 \(Q\) 的一次幂。\(h\) 固定时也可用 \(C_{h,\epsilon}Q^{1-\epsilon}\) 对任意固定 \(0<\epsilon<1\)。实际分箱不必知道 \(T\)，可先定 \(h\) 再用后一式。若用 Haar 代表点求格上箱表，可沿 DTX36–38 在给实际 \(W\) 后补三份，单表 TV 误差至多 \(7d_0\) 加任一份到箱界不超过 \(2r_0\) 的代表概率，因 \(U_i=2B_i\)。两根共同质量在给定箱事件上至多再乘 \(2(1+k)\)。这里不以固定数值积分代替所需的极限。

### 7.2　原短段的两边比较

固定单位置下端时，沿 \(Q\to0\) 取 \(s=c_* M/Q\)，\(c_*\) 足够小。DPL19 在 \(E_Z=U_1+[-2s,2s]\) 上给 \(\Pr_\rho(|\Delta|>s)\ge c\)。用 DMM3 的 \(m\asymp(\log X)^{4/3}\)，\(N=\lfloor m/2\rfloor\)，\(D_i\) 为首 \(N\) 个标准段与对径段份额之差，\(\psi_s(y)=\min(1,y^2/s^2)\)。DMM113 的同一 \(b(s)\) 两方向及 DMM78 给
\[
 \boxed{\begin{gathered}
 b(s)=E\min(1,\textstyle\sum_{i<N}\psi_s(D_i))\ge c,\qquad
 \inf_{(a_j)} E\psi_s(x-a_A)\ge c,\\
 \inf_{(a_j)}\Pr(|x-a_A|>c's)\ge c',\qquad
 \operatorname{rank}\mathbf1_{(0,Cm^2 Q^2/(M^2 L^2)]}(D_{\rm ang})\ge c m^4 .
 \end{gathered}}\tag{DPL36}
\]
末项对 \(D_{\rm ang}=\sum_e(I-Q_e)\) 和七批 \(I-K\) 分别成立，保留 DMM78 的同一批局部读数。分位式只用 \(\psi_s\le a^2+\mathbf1_{|y|>as}\)。DPL36 的量级也能由 DTX52 合并 DMM113、78 得到。\(m\) 是分段数，和七批实际时刻 \(m_A\) 无关。上述正窗未证明原号在 \(m_A\) 的相关已经小。

## 8　四个方向同时重接的反向模型

### 8.1　一只局部参考权，四个真实的正步

这是对 DMM118–125 的扩展，用来检验换轴和联合重接。构造中没有 Wilson 的纯规群面结构。令
\[
 \begin{gathered}
 M=2^d,\quad F_0=\mathbb F_{2^d},\quad G=F_0^2\simeq\mathbb F_2^{2d},\quad
 V_j=\{(a,ja):a\in F_0\},\quad
 L=8\cdot2^{d^3+8d},\quad V=L^4,\quad\beta=\log L,\\
 \gamma=e^{-V^2},\quad r=M/L,\quad p=M/L^3,\quad
 H=M^8,\quad D=M^{16},\quad [b]=\sum_{i=0}^{2d-1}D^i b_i .
 \end{gathered}\tag{DPL37}
\]
\([b]\) 用普通整数；以下异或专用 \(\oplus\)。四维格点 \(n\) 各放一个标签 \(j_n\in F_0\) 和四个 \(G\) 值 \(y_{n,\mu}\)。每个正向 \(\mu\) 键中间另放一个 \(G\) 值 \(w\)。标定点各键相乘的权为
\[
 \begin{aligned}
 J(j_n,j_{n+e_\mu})\, C(y_{n,\mu},w)C(w,y_{n+e_\mu,\mu}),\qquad
 &J=(1-\gamma)I+\gamma\Pi_{F_0},\\
 \pi=(1-p)\delta_0+p\,\mathrm{Unif}(G),\qquad
 &C=(1-r)I+r\,\sqrt\pi\sqrt\pi^{\,T}.
 \end{aligned}\tag{DPL38}
\]
\(\Pi\) 是均匀平均。各方向的 \(y\) 场在标定点是独立闭线，\(C\) 与每步概率 \(r\) 按 \(\pi\) 重选的矩阵对角相似。\(p\) 小是为了让所有方向的普通低位次数都可被填充。

给标签后每点各自独立取三类标记，激活指示与标签及闭线独立，三类和各点在给标签后相互独立。

* 以概率 \(2M/V\) 取 \(V_{j_n}\) 中均匀的 \(\xi\)，否则为零。
* 以概率 \(2\log3/V\) 置 \(a=1\) 并在 \(G\) 中均匀取 \(\eta\)，否则 \(a=0,\eta=0\)。
* 以概率 \(2M/V\) 取整数向量 \(R\)，各位独立均匀于 \(0,\ldots,H-1\)，否则为零。

每点再独立取一只 Haar 四元数 \(g_n\)，按 \(e^{-\beta(1-\Re g_n)}\) 加权。对键的两小步以及点上的读数，定义
\[
 \begin{aligned}
 U(y,w)&=M[y\oplus w],\\
 N_n&=M\{[\xi+\eta+2R]+D^{2d}a+D^{2d+1}a\,\operatorname{index}(j_n)\},\\
 x_*&=\sum_{\rm 小步}U+\sum_n N_n+L^{-2}\sum_n\beta(1-\Re g_n),
       \qquad S_*=L^2x_*/\beta .
 \end{aligned}\tag{DPL39}
\]
第二行的加法是普通整数。\(\operatorname{index}\) 在 \(0,\ldots,M-1\) 中一一编号。固定标定点，把标定权乘 \(e^{\beta S_*}\) 作参考权，实裸参数 \(s\) 统一乘 \(e^{-s S_*}\)。这是真实可加作用，参考权随格选定，裸倾斜时冻结。局部系数与隐藏空间都可随格变大。各方向占有同一地位，反射交换一键的两小步。沿任一轴切格，片含点变量和切向键中间变量。跨片小步用
\[
 C_s(y,w)=C(y,w)\exp[-(s-\beta)L^2 U(y,w)/\beta] .
 \tag{DPL40}
\]
积掉跨片中间态给 \(C_s C_s^T\)。跨片标签用 \(J\)，无跨片关系的自由变量用全一核。张积后由片内实权的平方根作对角合同，得到逐点正、谱非负的一步。零参考权的禁取标记从状态支撑中去除。片内点项和切向键项各端一半，跨片键整份，正好给 DPL39。复延拓始终用转置。不同方向的局部倾斜也可以在同一份有限权上取联合矩，不主张任意不均匀或复倾斜后的传递仍半正定。

### 8.2　短时热迹和原总数

任一轴热长 \(tL\) 为整步，\(c_0(\log M)^{-1/3}\le t\le2\)。标定点积分所有独立点标记后，标签传递是片内 \(J\) 权平方根乘 \(J^{\otimes L^3}\) 再乘相同平方根。首根在 \([(1-\gamma)^{4L^3},1]\)，下端用常标签片的矩阵元。全圆常标签贡献至少 \(M(1-\gamma)^{4tV}\)，所有非常标签合计至多 \(M^{tV}\gamma\)。三组横向闭线只给每片标量及秩一核。沿热轴方向有 \(L^3\) 条独立线。去首根后
\[
 K_*(t)=\big[M+O(MV\gamma+M^{2V}\gamma)\big]
 \big[1+(M^2-1)(1-r)^{2tL}\big]^{L^3}
       =M+o(M^{-b_0})\qquad(b_0>0\text{ 固定}).
 \tag{DPL41}
\]
这里 \(\log L=O(d^3)\)，所以指数尾压过 \(L^3\) 和每个固定幂。对固定正倍的长方盒只改体积和线数，结论相同。时间上端二也可换成任意固定常数 \(C_0\)，将极小误差里的 \(M^{2V}\) 换成 \(M^{C_0 V}\) 即可。首根单重，三个实际热迹、短时和四向换轴均满足相应数值要求。两片号在点标签全相同时报告该标签，其余情形取两片出现过的最小编号。误配比任意逆幂小，先验到均匀律之差同样小。

任一小步的两端不同时，其闭线概率至多
\[
 \frac{\sum_{y\ne w}C(y,w)C^{2L-1}(w,y)}
      {\operatorname{Tr}C^{2L}}
 \le r(1-\sum\pi_y^2)\le2rp .
 \tag{DPL42}
\]
全格变动小步的期望至多 \(16Vrp=16 M^2\)。三类点激活的总期望为 \(O(M)\)。用 Markov，在 \(O(M^{-2})\) 例外外每类次数均小于 \(M^4\)，故编码中各位总和小于 \(D\)。Haar 项扣均值后方差有界，因单只 \(\beta(1-\Re g)\) 密度正比于 \(e^{-v}\sqrt{v(2\beta-v)}\)，二阶矩一致有界。总数扣 Haar 均值取最近 \(M\) 倍，出错 \(O(M^{-2})\)。常标签时只要有一次 \(a=1\)，最高两位相除得号。若没有，低位各模二，闭线端态异或全部消掉。只要有一次 \(\xi\) 激活即在 \(V_j\) 上均匀，除零点外由斜率定号。因此 \(Q_{\rm model}\le C/M\)。

反向，在无 \(a\) 且至少一次 \(\xi\) 激活时，低位计数为 \(b+2\sum R\)，除填充外 \(b_i\le 3M^4\) 在上述好事件上成立。只移动第一次激活的 \(R\)，把 \(b\) 换成 \(b\bmod2\)，对联合律的 TV 代价至多 \(C d M^4/H\)，没有填充的概率至多 \(e^{-2M}\)。在这份比较律中，余数全零的概率恰为 \(1/M\)。此时普通整数的所有位和 Haar 噪声均与常标签独立。无 \(a\) 的概率趋 \(1/9\)，总 TV 代价 \(o(M^{-1})\)，所以
\[
                      c/M\le Q_{\rm model}\le C/M .
 \tag{DPL43}
\]
这是关于原实数后验的判断，未把各位作为额外观测交给解码器。

### 8.3　同一原根四方向的补半

取四轴各自 \(0,L/2\) 的片。每轴保留原根两半，另给**该轴自己的两片**独立补一半。四次补半给原根后条件独立，不给异轴额外切片。保留八个数为 \(Z_*\)，四个补半为 \(Y_*\)。在两根上只交换整个 \(Y_*\)。每个方向的原两半之和为同一个 \(x_*\)。以下处理这种约束，未把四对原半圈独立化。

边界层点激活和切向小步变动的总期望为 \(O((M+M^2)/L)\)，包括有限次补半，用 DPL42 与各只真实边缘。可以在 \(o(1)\) TV 代价内不计边界上这些读数。补半 Haar 的两侧半片之和扣条件外均值后方差为 \(O(1/L)\)，这里的均值指未给片时边界 Haar 的常数均值。可在补半中换成该常数，原两半仍然保留。确实每只补半严格内部有 \(\gtrsim V\) 只独立 Haar 项，按 DTX32–33 的均匀分量法，和的 TV 平移模至多 \(C|v|+Ce^{-cV}\)。与另一份共用同一只边界噪声时先给全部边界再用这个上端。四次合计 \(O(L^{-1/2})+o(1)\)。非常标签场和各半计数超过 \(M^4\) 的事件也只付 \(o(1)\)。

对轴 \(\mu\)，沿该轴的每条线在两个端片的联合权为 \(C^L(y,z)^2/\operatorname{Tr}C^{2L}\)。由
\(C^L=\sqrt\pi\sqrt\pi^T+(1-r)^L(I-\sqrt\pi\sqrt\pi^T)\)，每条线到 \(\pi\otimes\pi\) 的 TV 至多 \(C M^2e^{-M}\)。所有 \(4L^3\) 条线合计 \(o(1)\)。记 \(b_\mu\) 是两张端片全部纵向 \(y\) 的异或。在这个近似中，
\[
 {\rm TV}({\cal L}(b_1,b_2,b_3,b_4),\mathrm{Unif}(G)^{\otimes4})
          \le 4(1-p)^{2L^3}+o(1)=o(1).
 \tag{DPL44}
\]
每轴只要有一次均匀成分即可。\(b_\mu\) 是该轴每个半圈中小步异或总和，横向闭线全部消掉。四个量来自四套独立场。这里还没有声称给八个保留数后它们独立。

按各轴正半、负半把原根严格内部的点分成十六块，正半指示向量为 \(v\in\{0,1\}^4\)。把八个保留数等价地写成总数和四个正半数。点标记对这五个数的系数列是 \((1,v)^T\)。特别取
\[
                v=0,e_1,e_2,e_3,e_4 .
 \tag{DPL45}
\]
五列行列式一。各块都有一次 \(R\) 激活的概率趋一。对低位的五个普通整数计数，仍写成未填充的 \(b\) 加偶填充，\(b\) 此处是五行数组。要把五行全部换成各自的模二余数，只需对上述五块各自第一次激活的 \(R\) 平移。五列的整数逆把每位所需的平移限制在 \(C M^4\)。补半用各自一次填充独立做同样的事。给其余变量后，九批填充均匀量的联合 TV 损失至多
\[
                       C d M^4/H=o(1).
 \tag{DPL46}
\]
系数对应总数和正半数，负半数由相减恢复，所以保存了真实的四个和相等。计数好事件只依激活及小步变动次数，未用填充的值。边界层与标签的例外也可以先在全概率空间上换读法再以并集支付。

现在要求 DPL45 五块各有一次 \(a=1\)，而四只补半严格内部各无 \(a\)。其概率趋向
\[
                   p_*=(1-3^{-1/8})^5\,3^{-4}>0 .
 \tag{DPL47}
\]
五块各占 \(1/16+O(1/L)\)，每只补半占 \(1/2+O(1/L)\)，激活独立。给激活指标，五个保留低位余数因 DPL45 模二仍可逆而为独立均匀向量。它们抹去了保留数中对四个 \(b_\mu\) 的依赖。四只补半余数是各自 \(b_\mu\) 加入自己的 \(\xi\) 异或和。由 DPL44，积掉独立均匀的四个端片异或后，余数联合均匀且与常标签及保留记录独立。这里可以先在比较律中把全部小步变动**次数**从读数中消掉，再撤去对次数的好事件，才用 DPL44 的无条件比较。保留的高两位允许泄露号，补半的高两位均为零。填充和 Haar 剩余项按上述处理后，保留与补半各用本侧独立的量。因此在 DPL47 上的次律到一份质量趋 \(p_*\) 的乘积次律的 TV 趋零。

常数可以提高。DPL46 移动偶填充仍用指定的五块，激活 \(a\) 的块只须在 \(\mathbb F_2^4\) 仿射张成全空间。此时可按激活指标选满秩的五列，模二逆保证保留的五个余数独立均匀。给指标后，补半的比较律与原根上哪些块激活无关，所以将不同激活事件相加仍得到同一补半因子的乘积次律。若恰有 \(m_0\ge5\) 块激活，不能张成的子集均落在唯一一张仿射超平面内。共有 \(2(2^4-1)=30\) 张，每张八点，两张不同的交至多四点。令 \(q_*=3^{-1/8}\)，可将 DPL47 的 \(p_*\) 增至
\[
   p_{\rm span}=3^{-4}\sum_{m_0=5}^{16}
     \left[\binom{16}{m_0}-30\binom{8}{m_0}\right]
     (1-q_*)^{m_0}q_*^{16-m_0}.
\]
超过八点时第二项为零。两根同取这份次律，交叉不变。单轴时只需正负两半各有 \(a\)，各自一次填充即足。补半无 \(a\)，故
\[
 \boxed{\qquad
 \liminf {\cal H}_{1,\rm vector}\ge p_{\rm span}^2\ge p_*^2,\qquad
 \liminf {\cal H}_{1,\rm single}\ge[(2/3)^2/3]^2=16/729 .
 \qquad}\tag{DPL48}
\]
前者的 \(p_{\rm span}^2\) 约为 \(1.462\times10^{-7}\)，后者由 DTX29 还有相等上端。四轴模型说明，轴对称、正步、端片真桥与统一实倾斜本身不能把单位置或该向量重叠转成固定 \(Q\)。一步的局部非零信号能极大，隐藏群、参考权随格变动，不具原 [U5](../physical-uniform147/README.md) 的统一单面代价或纯积 Haar 基本面权。DPL41 是逐格热迹检验，不给跨层相容的 Wilson 连续极限或原七批对照。

## 9　热宽、换轴和紫外边界

沿 [DZ73–74](../physical-thermal181/README.md)、DMM126 的对照。

* 紧致 \(U(1)\) 的全部同向边同加角 \(\theta\)，各面、所有半圈及短段作用不变，该向绕圈乘 \(e^{iL\theta}\)。这些作用读数不能恢复平坦角。去纵向和谐和的自由 Maxwell 有 \(3n_c(V-1)\) 个实平方，\(n_c=1,3\)，故 \(\operatorname{Var}x=3n_c(V-1)/(2V)\)。有界紫外比热仍容许无质量。保留紧圆整数电磁通量时三色 \(\varrho^{-3}\) 的三迹比 \(64/27\)，未沿普通 S1。
* 纵长 \(x_b\)、横宽 \(Y_b,Z_b\) 下，一色、三色 Maxwell 的首模与二次辅助根满足
\[
 a_{\rm lat} E=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x_b),\qquad
 x_b E\to2\pi,\qquad
 \lambda_{\rm aux}^{(2)}=8\sin^2(\pi a_{\rm lat}/x_b).
 \tag{DPL49}
\]
  每只定形物理盒先加细。固定 \(Z_b\) 令 \(x_b=Y_b\to\infty\)，有 \(Y_bE\to2\pi\)。固定 \(Y_b,Z_b\) 再令 \(x_b\to\infty\)，则 \(Y_bE\to0\)。仅加长传递时间，固定空间 \(x_b\) 时仍有 \(E\to2\pi/x_b\)。三色只改变重数。
* 固定形状共形表 \(1+3e^{-t/2}\) 三迹差 \(3e^{-1/2}(1-e^{-1/2})^2>0\)，热秩可有界，物理能仍可随盒长倒数消失。Banks–Zaks 两圈形式项 \(2-40z\) 的零点 \(1/20\) 不判相。\(\mathcal N=4\) 热自旋反周期结构随换轴搬运，超迹不能用作 DPL3 的正概率，积掉物质后也没有给出 DPL9 的 Wilson 真桥。三维 Ising 解禁闭比较固定热宽 \(Z_c=1/T_c\)，只增其余三向，故 \(Z_c/u_j\to0\)。固定裸 \(N_\tau\) 先加细则 \(N_\tau a_{\rm lat}\to0\)，两者都不同于四向同比放大。
* \(\beta\asymp\log L\) 时 \(4\sin^2(\pi/L)\ll1/\beta\)。裸 \(1/\beta\) 乘 \(a_{\rm lat}^{-2}\) 不给物理正质量。归一正弦余弦对在最低频和 \(k=\pi/2\) 的逐点平方和同为 \(2/V\)，后者二次辅助根为四。DPL36 只给角向辅助谱窗上端。原式 (58) 的 \(d\chi\)、有序色括号和混合项均保留，未给逐项符号。

## 10　只查原作用联合倾斜的一块方窗

下面把两份输入并成一个确定的数。不须先估单位置重叠，也不须给任何矩。与 DPL32 不同，不要求任何频率上的模接近一。这里只用两个实数，保留数是原总作用，另一个是补半作用。先给一般判据，再用原 Wilson 正步表示。

### 10.1　一份表同时承担两项费用

任意表的保留数律为 \(P\)，末数给保留数后的密度为 \(f_z(y)\)，边缘密度 \(d(y)=\int f_z(y)dP(z)\)，均归一。记
\[
 \begin{gathered}
  j(z,y)=\frac{f_z(y)d(y)}{f_z(y)+d(y)+M^{-1}},\qquad
  \mathcal I=\iint j(z,y)dP(z)dy,\\
  j=\min(f_z,d)\,w_0,\qquad
  w_0=\frac{\max(f_z,d)}{f_z+d+M^{-1}}\le1,\qquad
  \iint w_0\,dPdy\le 2M .
 \end{gathered}\tag{DPL50}
\]
后一式只用 \(w_0\le M(f_z+d)\)。\(\mathcal I\in[0,1/2]\)，由 \(4f_zd\le(f_z+d)^2\)。在 DPL8 的真三半表或只保留其原和的表上，直接用 DPL18、\(k=1\) 给
\[
              Q\ge c[\mathcal I-p_{\max}]_+^4 .
 \tag{DPL51}
\]
在同一张表上，若 DPL6 有任意 \(q\) 和共同次密度 \(a\le\min(f_z,kq)\)，\(0\le w\le1\)，令 \(h=\int aw\,dPdy\)，\(R=\int w\,dPdy\)，则
\[
 \boxed{\quad h^3\le k(1+h+R/M)\mathcal I,\qquad
     h^2\le(k+h+kR/M)\mathcal I\quad(q=d).\quad}
 \tag{DPL52}
\]
第一式在 \(aw>0\) 处用 Hölder，三个因子取立方根前为
\[
 j,\qquad aw\,kq/d,\qquad w^2a^2 d/(kqj).
\]
第二项先对 \(P\) 积分再对 \(y\) 积分，至多 \(k\)。第三项由 \(a\le f_z,kq\) 至多 \(w^2(a+d+M^{-1})\)。零处按零补，\(d=0\) 时 \(a=0\) 几乎处处。若 \(q=d\)，直接用 Cauchy，\(w^2a^2/j\le w^2(ka+a+k/M)\)。这也说明固定 \(k\) 的一次预测，只要在 \(O(M)\) 平均长度内有正质量，就无须再优化 DPL23 的两只密度。

还有两根的逆向。按 \(P\otimes d(y)dy\) 独立抽两行两列，共得四格。置 \(b=f_z/(f_z+d+M^{-1})\)，故 \(E b=\mathcal I\)。\(b\le1,f_z/d,M f_z\)，只在 \(d>0\) 上使用。以 \(\tau=\mathcal I/2>0\) 截出 \(b_\tau=b\mathbf1_{b\ge\tau}\)，则
\[
 \boxed{\quad
 \Xi_{1}\{f_{Z_i}(Y_j)\ge\tau/M\ \ (i,j=1,2)\}
 \ \ge E\prod_{i,j=1}^{2} b_\tau(Z_i,Y_j)
 \ \ge (E b_\tau)^4\ge\tau^4 .\quad}
 \tag{DPL53}
\]
第一项 \(\Xi_1\) 是两根原律与交换末数后的律取小。乘积同时不超过正配对与交叉配对的密度比。中间一步先给两行，把两列积掉得到平方，Jensen 后再给一列把两行积掉，再用 Jensen。每行预报集合 \(\{f_z\ge\tau/M\}\) 长至多 \(M/\tau\)。因此在**所用的同一张表上**，\(\liminf\mathcal I>0\) 等价于固定 \(k\)、平均长度 \(O(M)\) 的正共同命中质量。甚至可令 \(k=1\) 同时命中四格。把 \(Z\) 从两份实数改为它们的和，会改变交换实验。给和后对 \(f\) 作条件平均，由 \(f\mapsto fd/(f+d+M^{-1})\) 凹，\(\mathcal I\) 只增。反方向没有沿用 DTX29。

### 10.2　用两只原裸参数和同一对端片

令 \(B_t(W)\) 是未去首根、未加常数的原半圈核，
\[
 \begin{aligned}
  B_t(W)&=\left[T_{\rm W}\big(\beta(1-2it/L^2)\big)^{L/2}\right]
                       (Z_{-L/4},Z_{L/4}),\\
  \Psi(s,t)&=E\exp\{is(U_1+U_2)/2+itU_3\}
  =\frac1{Z_{\rm W}}\int \frac{B_{s/2}(W)^2 B_t(W)}{B_0(W)}\,dW .
 \end{aligned}\tag{DPL54}
\]
\(dW\) 为两张片的概率 Haar 底。标定点 \(B_0>0\)，原两端权为 \(B_0^2/Z_{\rm W}\)，每只补半的相位条件均值为 \(B_t/B_0\)。因此须有一个 \(B_0\) 分母。\(\Psi(s,0)=Z_{\rm W}(\beta(1-is/L^2))/Z_{\rm W}\)，这里 \(Z_{\rm W}\) 不带实参指原裸点。没有取模平方，也没有在新裸点造热表。

给 \(\nu>0\)，取 DMM96 的概率密度 \(g(v)=c\,\operatorname{sinc}^4(v/4)\)，其中 \(\operatorname{sinc} u=\sin(u)/u\)，\(g_\nu(v)=\nu g(\nu v)\)。在两只报告上分别加互相独立且与原场独立的 \(N_0,N_1\sim g_\nu\)。记联合密度 \(D\)，边缘密度 \(A_0,d\)。则
\[
 \begin{aligned}
 (z,y)&=((U_1+U_2)/2+N_0, U_3+N_1),\\
 D(z,y)&=\frac1{(2\pi)^2}\int_{[-\nu,\nu]^2}
   e^{-isz-ity}\Psi(s,t)\widehat g(s/\nu)\widehat g(t/\nu)\,dsdt,\\
 \mathcal I_\nu&=\iint\frac{D(z,y)A_0(z)d(y)}
               {D(z,y)+A_0(z)(d(y)+M^{-1})}\,dzdy .
 \end{aligned}\tag{DPL55}
\]
零分母取零。四重均匀卷积给 \(\operatorname{supp}\widehat g\subset[-1,1]\)。这就是 DPL50 对 \(f_z=D/A_0\) 的值。仅须该方窗上真实的 DPL54，亦可直接对一根三半作此二元积分。

### 10.3　允许方窗收缩

对充分晚的格，所有 \(\nu>0\) 有
\[
 \boxed{\begin{gathered}
  [\mathcal I_\nu-p_{\max}]_+^4
  \le C\left[e^{-cT}+(1+\nu\sqrt{1+T})^{-3}\right],\\
  \mathcal I_\nu\ge a>0\quad\Longrightarrow\quad
     Q\ge c_a\exp(-C_a/\nu^2).
 \end{gathered}}\tag{DPL56}
\]
因而任一固定方窗有固定正质量就给 \(Q\) 固定正下端。不同宽度只作同格比较，\(a\) 要在读数前先定。

证明时不能把平滑后增大的重叠反放回原两根。给 \(W\) 后，DPL9 以 \(m_W*g_\nu\) 代 \(m_W\)，以 \(\lambda_W*g_\nu\) 代 \(\lambda_W\)，仍由 Jensen 成立且坏质量未变。DPL10 删掉的号为 \(l(y)\)，DPL11 用另一份独立加噪声的半数 \(v\)，按 \(l((y+v)/2)\) 解码。DPL8 先猜 \(l(z)\)。所用平移分别是 \(N_0\) 或两只独立噪声的平均。按 DPL34–35 的原时间边证明，任何固定的 \(|v|\le c_0\sqrt{1+T}\)，取 \(c_0\) 足够小，有
\[
          \Pr\{l(x+v)\ne A\}\le C e^{-cT}.
\]
噪声超出该范围的概率至多 \(C(1+\nu\sqrt{1+T})^{-3}\)。故 DPL10–18 所有错率都由 DPL56 右端支付，仍可在 DPL8 用私种子恢复准确先验。这里 \(\lambda_W*g_\nu\) 与两份加噪声后再平均的律可以不同，前者只付对角，后者只付两臂误配。取 DPL50 的 \(w_0\) 即得第一行。第二行先扣 \(p_{\max}=o(1)\)，再解出 \(T\le C_a(1+\nu^{-2})\)。

这个判据也覆盖前述真表上的固定正命中质量。设 \(k\) 固定、\(R\le C_0 M\)，原 \(Z=(U_1,U_2)\) 的 DPL6 上 \(\zeta[w]\ge a>0\)。令 \(\pi(y)=\int w(z,y)dP(z)\)。在 \(\pi<a/(2k)\) 至多付 \(a/2\)，故
\[
 S=\{\pi\ge a/(2k)\},\quad |S|\le2kR/a,\qquad \zeta_Y(S)\ge a/2.
 \tag{DPL57}
\]
由 DTX32–33 的均匀分量证明用于半圈 \(Y\)，可删 \(Ce^{-cV}\) 质量得到总变差导数范数有统一上端的边缘密度 \(d_0\)。只须在半圈内部保留 \(\gtrsim V\) 根，缩放多一倍。单位半开箱 \(I\) 上 \(\sum_I\operatorname{ess\,sup}_I d_0\le\int d_0+\|d_0'\|_{\rm TV}\le C\)。于是所有 \(|I\cap S|<\eta\) 的箱内的 \(S\) 共付 \(C\eta+Ce^{-cV}\)，取固定小 \(\eta\) 即可保留至少 \(a/4\)。其余至多 \(|S|/\eta\) 个箱各向两侧扩一。将 DPL6 两边按取和与加独立噪声推前，两重支配都保留，\(q\) 换成 \(q*g_\nu\)。只要 \(\nu\ge\nu_0>0\)，噪声绝对值至多一有固定正概率，故扩后的集合仍有正命中质量。DPL52 给 \(\liminf\mathcal I_\nu>0\)。这里只证明从细报告到方窗的方向，未由加噪声表反推未加噪声表的重叠。

### 10.4　有限精度与四向联合

对任意两张归一联合密度，DPL55 末行的值相差至多
\[
   \|D-D'\|_1+\|A_0-A'_0\|_1+\|d-d'\|_1\le 3\|D-D'\|_1 .
 \tag{DPL58}
\]
确实将被积函数看成 \(D,A_0,d\) 三个非负量的函数，分别改变一项的 Lipschitz 常数为 \(1,d,A_0\)。零处用连续延拓。原 \(x,Y\in[0,12\beta L^2]\)，故可限 \([-B,12\beta L^2+B]^2\)，外部损失至多 \(C(1+\nu B)^{-3}\)。方窗上 \(\Psi\) 一致误差 \(e\) 给反演密度误差 \(C\nu^2e\)。再计频率求积的密度误差，乘盒面积，截负部归一至多另付两倍。固定格可用 \(|\nabla\Psi|\le24\beta L^2\) 和显式 \(\widehat g\) 作求积包围。这里没有保证沿物理层所需的精度一致。

还可在同一原根加任意有限组真实读数 \(R_1,\ldots,R_b\)，例如其它方向的原段和或给各自两片后独立补半的作用数。给保留向量每个坐标各加独立 \(g_\nu\) 噪声，末数仍是 \(Y+N_1\)。在 DPL55 中只把第一坐标扩为 \(b+1\) 维，所需联合特征函数为
\[
 E_\rho\left[
   e^{isx+i\sum_{i\in I}s_i R_i}\,
   \frac{B_{t}(W)}{B_0(W)}
   \prod_{j\notin I}\frac{B^{(j)}_{s_j}(W_j)}{B^{(j)}_0(W_j)}
 \right].
 \tag{DPL59}
\]
\(I\) 是原场上直接读的坐标集，其余各自为按 DPL2 的两倍份额补半。所有切片均来自**同一原根**，乘积只用于各自独立补出的半圈。原段和同时标相位时，每张面用各读数分给它的系数之和。DPL56 的证明不变，因为猜号只需原和加噪声，DPL10 对 \((J,Y)\) 只用原边缘。增加这些报告会使 DPL50 的数不增。DPL48 说明仅有跨方向交换正下端仍不够。尚未由原 Wilson 面权证明 DPL55 的固定正下端。

## 11　联合倾斜中每只真半核的秩

DPL54 的端片分母可以非常小。以下给一个对所有实频率一致的逼近，使用原步和原短时热尾。各频率的奇异向量可以不同。此处的秩说的是两张完整切向片之间的算子。

### 11.1　秩恰取号数也足以使单频误差趋零

照 DY3 写 \(U=e^{c/L}T_{\rm W}(\beta)/\xi_0\)，其中 \(\xi_0\) 是原步首根，\(c=\log[K_{\rm box}(1)/K_{\rm box}(2)]\) 有界，\(X_c=\operatorname{Tr}U^L=X+O(1)\)。将 \(T_{\rm W}\) 的裸参数换为 DPL54 的复值，标量仍在原点取。一般地，令 \(B\) 为 \(L/2\) 步的乘积，每步在原实核的积分中可插入任意模至多一的可测因子，因子只读该步的两片和跨片时间边。复裸位移给其中一类因子。特别有
\[
   B/\sqrt{X_c}=B_t/\sqrt{Z_{\rm W}}
     \quad\text{在 DPL54 的齐次相位下},\qquad
   |B|\le U^{L/2}\quad\text{逐核元}.
 \tag{DPL60}
\]
对 \(B\) 取降序奇异值 \(s_i(B)\)，从一开始。取固定充分小 \(\kappa_0>0\)，令 \(n=\lfloor\kappa_0(\log X)^{1/3}\rfloor\)，将半圈分为 \(n\) 段，整数步长 \(b_i\) 相差至多一。记相应相位核为 \(C_i\)。用 B1、DMM6 的**实际整步**短时上端，最终
\[
 \|C_i\|_{\rm HS}^2\le\operatorname{Tr}U^{2b_i}
      \le M+C X^{1/32}=:D_* .
 \tag{DPL61}
\]
确实 \(2b_i/L\ge (2\kappa_0)^{-1}(\log X)^{-1/3}\)，可令 B1 的指数余量足够小。没有要求分段整除，亦未对相位核取非整数次幂。

对任意正整数 \(j\)，在 \(j\) 重反对称张量空间上相乘，算子范数至多各自范数之积。一只紧算子的这个范数是前 \(j\) 只奇异值之积，由奇异分解的两组正交系各取 \(j\) 元楔，楔基上直接对角得到，秩不足时为零。于是
\[
 s_j(B)^{2j}\le\prod_{l\le j}s_l(B)^2
   \le\prod_{i=1}^n\prod_{l\le j}s_l(C_i)^2
   \le (D_*/j)^{nj}.
 \tag{DPL62}
\]
末步对每段用算术几何均值。令 \(B^{[r]}\) 只取前 \(r\) 项。以 \(j^{-n}\) 的积分上界求和，因 \((D_*/M)^n=1+o(1)\)，得
\[
 \boxed{\qquad
 \frac{\|B-B^{[r]}\|_{\rm HS}^2}{X_c}
   \le \frac{D_*^n r^{1-n}}{(n-1)X_c}
   \le\frac Cn\left(\frac Mr\right)^{n-1}
   \qquad(r\ge M).
 \qquad}\tag{DPL63}
\]
在 \(r=M\) 时二范误差为 \(O((\log X)^{-1/6})\)，在 \(r\ge(1+\eta)M\) 时为 \(O_\eta(e^{-c_\eta(\log X)^{1/3}})\)。这是**对每只实际复相位核另取奇异分解**的结果，不保证固定用原实谱 \(P_0\) 的压缩有效。也没有用 \(n\) 代替 DMM3 的 \(m\)。

### 11.2　不付最小端片密度

在 DPL54 分别取 \(A=B_{s/2}/\sqrt{Z_{\rm W}}, C=B_t/\sqrt{Z_{\rm W}}, W_0=B_0/\sqrt{Z_{\rm W}}\)。\(W_0\) 的二范等于一。对这三只核或它们的任意近似，逐点用
\[
   N=\max(|A|,|C|,|W_0|),\qquad
   \mathfrak b(A,C,W_0)=A^2 C/N
        \quad(N=0\text{ 时取零}).
 \tag{DPL64}
\]
在真核上 \(N=W_0\)，\(\int\mathfrak b=\Psi(s,t)\)。近似核记撇号。令 \(e=\max(|A-A'|,|C-C'|,|W_0-W_0'|)\)，\(E=\|e\|_2\)。则
\[
 \boxed{\begin{gathered}
 |\mathfrak b-\mathfrak b'|\le4\max(N,N')e,\qquad
 |\Psi(s,t)-\int\mathfrak b'|\le4(1+E)E .
 \end{gathered}}\tag{DPL65}
\]
先取较大分母，裂开三个分子因子各付 \(\max(N,N')e\)，再用较小分母那一侧的分子模至多为其分母立方，及 \(|N-N'|\le e\) 付第四项。零处同样成立。末式用 \(\max(N,N')\le W_0+e\)。这也使实际数值误差只按二范相加。

DPL63 在任一固定的联合读数 \(\Psi(s,t)\) 上均可用 \(r=M\) 取极限。若要连 DPL55 的积分一起还原，须付盒面积。举例固定 \(\nu>0\)，取 DPL58 后的 \(B=L\)，逐个频率点三只核均取
\[
          r=\left\lceil M L^{12/(n-1)}\right\rceil
             =M L^{o(1)} .
 \tag{DPL66}
\]
这样 DPL65 的误差为 \(O(L^{-6})\)，乘 \(O((1+\beta)^2 L^4)\) 仍趋零。可先按真积分及其已知导数界选有限频率网，再在网点分别代入逼近值，不用对奇异向量求导或作联合可测选择。得到 \(o(1)\) 绝对误差的 \(\mathcal I_\nu\)。这里的秩界没算出所需奇异向量，没给格上 Haar 积分的多项式算法，也没从一张热谱推出 \(\mathcal I_\nu>c\)。有限精度需要按 DPL58 单独核验。

## 12　正阶、负阶和不截断时的例外

### 12.1　原短段差的正阶

先取固定 \(k\)，只假设原单位置 \(\mathcal H_k\ge h_*>0\)。DPL36 的逆向可明确写成以下形式。存在 \(c,\epsilon_*>0\)，在充分晚的格上，任何确定 \(R>0\) 只要满足
\[
 \min\left\{
   \Pr(|\Delta|>R),\quad\inf_{(a_j)}\Pr(|x-a_A|>R),\quad b(R)
 \right\}\le\epsilon_*
 \quad\Longrightarrow\quad
                 Q\ge\frac c{1+R/M}.
 \tag{DPL67}
\]
确实，小 \(Q\) 时 DPL36 的三个下端在 \(R\le c' M/Q\) 同时成立，用各自的单调性即可。所用常数可由 DPL19 和 DMM113 一致选取。故对任何固定 \(0<\alpha\le2\)
\[
 \boxed{\quad Q\ge
   \frac{c_\alpha}{1+M^{-1}(m E_\rho|D|^\alpha)^{1/\alpha}}
  \qquad(D=D_b(z_0)\text{ 是 DMM3 的一个标准段差}).\quad}
 \tag{DPL68}
\]
这是因为 \(b(R)\le N E_\rho|D|^\alpha/R^\alpha\)。这里 \(b=\lfloor L/(2m)\rfloor\)，\(z_0=-L/4\)，每半圈有 \(m-1\) 个标准段和含实际余数的末段。取使该上端等于 \(\epsilon_*\) 的 \(R\)，零矩取极限。允许单段矩的 \(\alpha\) 次根增至 \(O(M/m^{1/\alpha})\)。这一项改进了 DMM93、116 的充分尺度，来源已经包含在 DMO57、DTX52、DMM113 的组合中。DPL67–68 仍须付一次重叠。DPL55–56 是无需单列该前件的另一条路。

### 12.2　共同部分上的负阶

设 \(g(Z)\) 为任一可测实数，\(D_g=|Y-g(Z)|\)。在 DPL8 的三半表或只保留原和的表上，设 \(\zeta\) 满足 DPL6。令 \(d\sigma=R_z(y)dP(z)dy\) 为 DPL17 的同一份削减。对 \(0<\theta<1/4\) 和 \(s>0\)，
\[
 \boxed{\begin{aligned}
 \sup_g\int D_g^{-\theta}d\sigma
   &\le C_\theta (k^2Q/M)^\theta,\\
 \sup_g\int\min\{1,(s/D_g)^\theta\}\,d\zeta
   &\le k p_{\max}+C\sqrt Q+C_\theta (k^2sQ/M)^\theta .
 \end{aligned}}\tag{DPL69}
\]
第一式用 \(\sigma\{D_g<t\}\le\min(1,C(k^2Qt/M)^{1/4})\)，乘 \(\theta t^{-1-\theta}\) 在正轴积分，两支交点处分开。第二式只坏质量付一。相反地，\(\theta>1/4\) 时第二式末项可改为 \(C_\theta(k^2sQ/M)^{1/4}\)，直接用 DPL18，因 \(\int_{\mathbb R}\min(1,(s/|v|)^{4\theta})dv=8\theta s/(4\theta-1)\)。端点 \(\theta=1/4\) 令 \(v_0=k^2sQ/M<1\)，仅在 \(D_g\le s/v_0\) 上用 DPL18，外部按总质量付 \(v_0^{1/4}\)，得末项 \(C[v_0(1+\log(1/v_0))]^{1/4}\)。\(v_0\ge1\) 时只用总质量。取 \(g=U_1\)，原边缘 \(D_g=2|\Delta|\)，积分仍带指定的共同权。

若要对**未削减**的 \(\zeta\) 积负幂，须补查极小距离。原三半表有
\[
 \boxed{\begin{gathered}
    \int\|f_z\|_\infty dP(z)\le C,\qquad
    \sup_g\int D_g^{-\theta}d\zeta
       \le C_\theta\big[(k^2Q/M)^\theta+
                      (k p_{\max}+\sqrt Q)^{1-\theta}\big]
       \qquad(0<\theta<1/4).
 \end{gathered}}\tag{DPL70}
\]
这里不许给额外的、泄露第三份内部边的报告。只留原和仍成立。确实用 DPL9 的第三份内侧时间边网，把其余边记 \(W_*\)，包含 \(W\)。在好外部，DMO10–11 的未倾斜 Fourier 绝对积分给全轴条件密度上端 \(C\)。在坏外部只用一根固定网边，其参数 \(a=\beta|\text{六钉}|\) 的单根密度上端为 \(C(1+a^{-1})\)，小 \(a\) 时把变量除以 \(a\)，大 \(a\) 时分母取固定区间。故缩放后条件密度上端为 \(C\sqrt V(1+a^{-1})\)。要付这一项，在该份的原整圆边缘内另给除一根对面平行边外的全部边。该边只进入六钉中的一个三边积，条件密度相对概率 Haar 至多 \(e^{12\beta}\)。三球与任意半径 \(t/\beta\) 弦球之交的 Haar 体积至多 \(C(t/\beta)^3\)，取交中一点为中心加倍半径即可。因此
\[
  \Pr(a<t)\le C e^{12\beta}(t/\beta)^3\quad(0<t\le1),\qquad
                  E a^{-2}\le C e^{12\beta}.
\]
与坏外部 \(Ce^{-cV}\) 以 Cauchy 合用，\(\sqrt V e^{6\beta-cV/2}=o(1)\)。给 \(W\) 后第三份与另两份独立，按 \(W_*\) 再按 \(Z\) 混合只使密度上端的平均不增。这证首式。于是 \((\zeta-\sigma)\{D_g<t\}\le\min(e_0,Ct)\)，同样的实轴积分给 \(C_\theta e_0^{1-\theta}\)。结合 DPL69 得末式。这里若把未削减积分也乘 \(M^\theta\)，第二项未必趋零。单取负阶矩的有限性不给 \(Q\) 固定下端。

## 13　复算、可用范围与待核查项

在项目根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-pulse186/check.py --lean
~~~

[确定性程序](check.py) 只读同目录稿件和项目已有 Lean 4.32.0 的 Mathlib 编译库，依赖 Python 3、NumPy 和 elan。用原 [DMM 复算](../physical-moment185/check.py) 的格场表示、核验口径和只读加载方式。本轮的切片、报告、标记、核及频率均在脚本中给定。没有下载、持久输出、数据采样或新生产链。

| 位置 | 独立检查内容 |
| --- | --- |
| DPL1–9、26、33–35 | 一只 \(8^4\) 的确定 \(SU(2)\) 格场，逐面半迹、四轴的 32 个反射、固定切向片、六钉线性系数、8,704 组整步分段、90 个单边相反倾斜密度比。 |
| DPL10–32 | 108 份有限共同测度，核查真侧补票、先验恢复、选择后的两臂平方和、分母消去、密度幂、405 个预测、162 个截点。用补零离散 Fourier 变换复核卷积的四次范数。 |
| DPL37–48 | \(M=2,4,8,16,32\) 的 37,448 个有限域点对、普通整数进位、闭线异或、32 只实参数正步、96 组五块与四补半的联合填充、16,384 个二元输出及全部 65,536 个激活子集的模二秩。检验为有限因子恒等式及概率估计，未构建整只增长格。 |
| DPL49 | 紧致 \(U(1)\) 四向平移、自由 Maxwell 秩与两种长宽限序、整数通量、共形行列式、形式两圈零点、热自旋、固定临界宽及裸格高低频。 |
| DPL50–59 | 3,060 组有理数比较，含零行列和四格同时命中。按有限核逐步求带标记路径的系数，与直接计算的复相位核幂比较 100 个双倾斜参数及 1,188 个独立卷积和方窗反演点。 |
| DPL60–66 | 非交换复矩阵乘积的 264 个奇异值尾界、156 组用所有相应阶子式构成的外幂和 312 项端片分母稳定性检验，含零秩近似。 |
| DPL67–70 | 96 组正幂截断、90 个负阶 Mellin 层积分及临界指数的对数费用。 |

[Lean 稿](Audit.lean) 用警告作错误，逐条核对 103 条定理的公理依赖，仅许 \(\texttt{propext}\)、\(\texttt{Classical.choice}\)、\(\texttt{Quot.sound}\)。其中 \(\texttt{holderThree}\)、\(\texttt{holderFour}\) 用有限和 Cauchy 证明三、四次幂比较，\(\texttt{armIntegral}\)、\(\texttt{massInterpolation}\)、\(\texttt{kernelToPrediction}\) 给分母消去、两臂插值及条件长度的合并。\(\texttt{rectangularMean}\) 给 DPL53 所用有限双重 Jensen。DPL58、63、65 只检验其中的代数费用。连续核分解、物理前件、频率反演、外幂的算子论和极限仍由正文或所引前作承担。

最关键的未付量是 DPL55 在指定相、同一历史上的正下端。只证明固定方窗上的联合相位不全消失还不够，零频本来就为一。DPL65 的二范误差也不能不乘盒面积就拿去代替整张表的一范误差。若用 DPL67 则仍缺同一根实验的交换与分位数。即使得到 \(Q\) 正下端，DPL4 还要支付 \(C_h(m_A)\)。本文未排除极慢支或全零标记堆积，也未证单尺度 32 或物理质量隙。
