# 第二十七轮　用面内电转移分开整条 x 线的时间谱

四维各向同性纯 SU(2) Wilson，固定有限 \(\beta\ge2\)。先在普通偶空间盒上取时间真空，再让三个空间周期都趋于无穷。以下结论适用于任一这样的局域聚点。以 [第十九轮的普通轴、斜反射和联合锥](../mirror-state/README.md) 为输入。电面在有限偶圆上计算，最后只传递原场局部二点与一个有界接触常数。没有新增抽链。

## 1　同一面差，每个时刻的 x 模板都可以不同

在时零、\(x=y=z=0\) 取 yz 面半迹 B，选
\[
 F=B-1\quad\text{或}\quad F=B-1+(T_{12}(B)-1)/44 .
\]
以 \(F^\circ=F-E[F\mid\mathcal I]\) 表示逐相中心化，\(\mathcal I\) 为平移不变域。令 P 为归一时间转移，U 为 x 平移。对任意有限复系数表 \(a=(a_{jx})\)，\(0\le j\le d,\ x\in\mathbb Z\)，置
\[
 G a=\sum_{j,x}a_{jx}P^j U^x F^\circ,\qquad |a|^2=\sum_{j,x}|a_{jx}|^2 .
\]
第 2、3 节给出磁面常数 \(N,\gamma,\rho\) 和电面常数 M。记
\[
 J=\gamma\rho/2,\qquad K=N+40\beta^2M^2,\qquad \kappa=J/K,\qquad
 L_d=\frac{J\kappa^{d+2}}
 {4^{d+3}\binom{d+3+\lfloor d/2\rfloor}{\lfloor d/2\rfloor}^{\,2}} .
\]
则有
\[
 \boxed{\quad
 \frac{L_d^4}{N^3\beta^2}|a|^2
 \ \le\ \|(1-P)^{1/2}Ga\|^2
 \ \le\ \|Ga\|^2
 \ \le\ \frac{\pi N}{\beta^2}|a|^2 .\quad}                         \tag{1}
\]
下端按时间长度至多指数衰减，与 x 位置个数、间距无关。时间空档直接补零。对[上一轮同一面差](../diagonal-table/WILSON.md) \(v=(U-U^{-1})F\)，任取系数 b，将 \(a_{jx}=b_{j,x-1}-b_{j,x+1}\) 代入即可，逐相常数精确消失。时间损失相对原分母的份额至少 \(L_d^4/(\pi N^4)\)。绝对下端乘的是空间差后的 \(|a|^2\)，不能换成 \(|b|^2\)。固定一张有限 x 表时，原时间真空充分大周期盒上可保留一半相对下端。未给起效大小，未将整条无限线的结论直接移给任意有限盒的全部 Fourier 模。

第 5 节给出同一 x 动量上的单片试词及旧半墙成本。第 6 节给出各 x 动量上时间谱的共同宽度与窄窗外权重。第 7 节通过二格电传播，将 (1) 的指数底和谱宽下端改为对所有 \(\beta\ge2\) 一致的正数。这里所称动量是 x 一维，另外两个空间方向不作定动量投影。

## 2　磁面预算和 x 线上端

用[上一轮第 2、3 节](seed26-explore.md)的私边方差及径向延拓。基本面取 \(\gamma=1/36,\ N=319/4\)。十二次取
\[
 \gamma=1/15246,\quad
 N=12(47/11)^2+(2\cdot222^{12})^2
       \sum_{k=2}^{48}\frac{16^k(48)_k^2}{k!\,2^{k-2}},
 \qquad (48)_k=48!/(48-k)! .
\]
两种均取 \(\rho=\gamma/(N-\gamma)\)。在 \(2\le\beta\le3\)，十二次的 \(\gamma\) 还可改为 \((1/6-3/44)^2\)，因为给定其余边后标准差的扰动至多 \(1/44\)。本稿没有用上轮只对某些系数方向成立的较小 N。

先令 \(F_b=\sum_x b_xU^x F\)。其时间正谱记 \(\mu_b(ds),\,0\le s\le1\)。在 \(t=0,1\) 的所有所选面按 \(t+x\) 奇偶分别挑一根 y 边、z 边。各读数的四边互不相交，任一作用面至多触及一根所选边。给定其余边后同时使用单边方差，得
\[
 \int(1-s)d\mu_b\ge\gamma |b|^2/\beta^2,\qquad
 \int(s^{-1}-s)d\mu_b\le N|b|^2/\beta^2,\qquad
 \int s(1-s)d\mu_b\ge\gamma\rho |b|^2/\beta^2 .                    \tag{2}
\]
第二式是[磁键反射的逆一步](seed26-explore.md)式 (6) 及其后的单调极限。正阶导数的支撑互异，故按系数平方相加。末式在 \((1-s)d\mu_b\) 上比较调和平均与算术平均。第一、二式都不计 \(s=1\) 权。这里没有动量分箱或谱的连续性假设。

**允许二维时间与 x 过滤。** 写 \(U_t\) 为原概率空间的时间平移，\(u(\tau)=2-2\cos\tau\)。沿 t 的原 Fourier 律为 Poisson 混合，核为
\[
 \mathcal P_s(\tau)=\frac{1-s^2}{1+s^2-2s\cos\tau},\qquad
 u(\tau)\mathcal P_s(\tau)\le s^{-1}-s.
\]
端点 \(s=1\) 按原子处理。用 (2) 于每个 \(\tau\) 的 x 模板，或先在有限 x 表上极化成矩阵测度后积分，得
\[
 W=(1-U_t)\sum_{j,x}a_{jx} U_t^j U^x F,\qquad
                     \|W\|_{\rm raw}^2\le N |a|^2/\beta^2 .        \tag{3}
\]

**中心化后单一 x 动量的上端。** 将 (2) 第二式改用全空间任意平移的 yz 面组合，右侧改成 \(2N\)。的确每个非空有序导数张量索引至少含一根指定边，包含它的同向 yz 面至多两张。按该索引 Cauchy 再求和。故单面在时间乘子与三空间动量 \((s,\xi)\) 上的联合正谱，乘 \(s^{-1}-s\) 后投到 \(\xi\) 上，受 \(2N/\beta^2\) 倍归一 Haar 支配。可先对三角多项式模平方验证再稠密逼近。逆矩排除 \(s=0\) 的质量。\(s=1\) 部分由[零能表示](../mirror-state/SPECTRUM.md)逐相扣除。

设 \(r=\max(|\xi_y|,|\xi_z|)/\pi\)，\(E=-\log s\)。联合锥给 \(E\ge2\operatorname{arsinh}r\)，因而 \(s^{-1}-s\ge4r\sqrt{1+r^2}\)。在 \(r=0,\ s<1\) 处无遗漏质量，由已加权的绝对连续性可知。积分两个未定动量，r 的 Haar 密度为 \(2r\)，所以每个 \(m\ge0\) 有
\[
 0\le \langle F_b^\circ,P^m F_b^\circ\rangle
 \le \frac{N|b|^2}{\beta^2}\int_0^{\operatorname{arsinh}1} e^{-2m v}dv
 \le \frac{N|b|^2}{\beta^2(m+1)}.                                  \tag{4}
\]
最后一步对 \(m=0\) 用 \(\operatorname{arsinh}1<1\)，其余用 \(1/(2m)\)。对不同时间系数逐对以 \(P^{i+j}\) 正性作 Cauchy，余下矩阵 \(1/(i+j+1)\) 的范数至多 \(\pi\)。用权 \((j+1/2)^{-1/2}\) 作 Schur 检验即可，凸函数 \(x^{-1/2}/(i+1/2+x)\) 的中点和不超过其从零到无穷的积分 \(\pi/\sqrt{i+1/2}\)。这证明 (1) 最后一项。

## 3　沿 y 传播，消掉未知符号的接触项

固定 z 起点，在 \((t,x)\) 整个平面布置 yz 面 F。令 \(C_n(a)\) 表示使用同一平面系数 a 的原词与其 y 平移 n 格后的配对，\(C_0\) 为原概率平方。先在普通大偶圆上沿 y 作转移，保持其余三方向有限，\(L\) 为 y 周期。这里 F 是一次电步上的插入。沿用[电面谱展开](seed16-explore.md)第 2、3 节，以下给出十二次所需扩展。

一步算子为 \(T=mK\Pi m\)，其中 m 为磁权平方根，K 是逐边电核的乘积，\(\Pi\) 为片上规变投影。z 边 e 上的电面插入 F 将本征值 \(b_l=2I_{l+1}(\beta)/\beta\) 改成 \(F(\partial_\beta)b_l\)，其中 F 按上面的单变量多项式解释。令 \(D_e\) 在第 l 次球谐上取比值 \(F(\partial_\beta)b_l/b_l\)，\(E_e=m^{-1}D_e m\)。带源转移为 \(B_e=T E_e=E_e^*T\)。与 e 无关的磁因子消去。

**一个足够的电费用。** 基本面 \(B-1\) 可取 \(M=7e^{4\beta}\)，由[基本面的一阶导数界](seed16-explore.md)加恒等算子得到。十二次可取
\[
 M=e^{4\beta}(3+3^{12}/44)
           \prod_{i=0}^5 [1+2(2i+5\beta)^2+3(2i+5\beta)] .
\]
对两种取法均有
\[
 \max(\|E_e T^{L/2}\|_{\rm HS},\|E_e^*T^{L/2}\|_{\rm HS})
                \le M\sqrt{\operatorname{Tr}T^L} .                 \tag{5}
\]
确实，\(b_l\) 是正常数乘 \(\beta^l\int_{-1}^1 e^{\beta v}(1-v^2)^{l+1/2}dv\)，逐次求导得 \(|b_l^{(j)}|/b_l\le(1+l/\beta)^j\)。\(T_{12}\) 系数绝对和至多 \(3^{12}\)。故 D 的乘子模至多 \((3+3^{12}/44)(l+1)^{12}\)。后一个因子是 \((1-\Delta_{S^3})^6\) 的本征值。保留含 e 的至多四个磁面半权 \(m_e\)，其正负一次幂均至多 \(e^{2\beta}\)。对 \(m_e^{\pm1}T^{L/2}(X,Y)\) 左端 e，在积掉中间片与规变键前，依赖是正混合的 \(e^{hv}\)，\(0\le h\le5\beta\)，v 为某个单位方向上的球坐标。一次 \(1-\Delta\) 作用于 \(e^{hv}Q(v)\) 后，多项式变成
\[
 Q-(1-v^2)(Q''+2hQ'+h^2Q)+3v(Q'+hQ).
\]
原次数至多 \(2i\) 时，系数绝对和增幅受第 i 个括号控制。先逐点对正混合估计这六次作用，再作球面二范数的乘子比较并积掉其余边，得 (5)。这一算子估计没有将 D 当成逐点正算子。

在 T 的物理本征基，记本征值 \(s_i>0\)，\(B_a=\sum a_eB_e\)。实系数下写
\[
 C_n^*(a)=\frac{\sum_{i,k}s_i^{L-n-1}s_k^{n-1}|(B_a)_{ik}|^2}
                    {\operatorname{Tr}T^L},\qquad -1\le n\le L-1 .
\]
这是 \(s_k/s_i\) 的正矩，允许比值大于一。实对称型再复化。\(1\le n<L\) 时恰为 \(C_n\)。同 y 步上两根不同电边的双插入核就是 \(T E_e E_f\)，故 \(C_0^*=C_0-\mathfrak n |a|^2\)，接触数 \(\mathfrak n\) 由平移不变性与位置无关。对角用 (5) 得 \(|\mathfrak n|\le\|F\|_\infty^2+M^2\)。又
\[
 C_{-1}^*-C_1^*=\operatorname{Tr}(T^L[E_a^*,E_a])/\operatorname{Tr}T^L
                    \le10M^2 |a|^2 .
\]
此式先按实系数使用。不同 z 边不共磁面时交换子为零，同向可能的条目只有自身及 x、t 两方向各两个邻居，每项用 (5) 至多 \(2M^2\)。光滑核与有限阶乘子保证上述迹可用加权 Hilbert–Schmidt 内积计算。由 \(C_1\le C_0\)，对任意 \(r\ge0,\ n\ge1,\ n<L\)，有
\[
 C_n\ \succeq\ (n+1)r^n (C_0-\mathfrak n I)
                - n r^{n+1}(C_0+10M^2 I),\qquad C_0-\mathfrak n I\succeq0 .
                                                                    \tag{6}
\]
因为 \(x^{n+1}\) 在 r 的切线位于函数下方，除以 \(x>0\) 后积分即可。

先取时间真空，再取空间扩盒聚点。允许沿同一列再取子列使有界 \(\mathfrak n\) 收敛。对每个固定平面有限模板及 n，(6) 只用真实有限配对，故原样传递；可数稠密模板和有理 r 即足够。以下只用该子列的接触数，不用它唯一。

**消去接触数。** 固定任意 x 模板 b，沿 t 作 Fourier 变换，\(C_0\) 对应 \(\mu_b\) 的 Poisson 混合，离开零频率时连续。由 (6) 的正性，\(\mathfrak n |b|^2\) 至多是此密度在 \(\tau=\pi\) 的值。另一方面
\[
 \mathcal P_s(\tau)-\mathcal P_s(\pi)
   =\frac{2s(1-s)(1+\cos\tau)}{(1+s)(1+s^2-2s\cos\tau)}
   \ge \tfrac14 s(1-s)(1+\cos\tau).
\]
乘 \(u(\tau)\) 后零频原子消失。由 (2) 与 (3)，以归一 Haar 表示，得到平面 Fourier 型
\[
 u(\tau)(C_0-\mathfrak n I)\succeq\beta^{-2} J\sin^2\tau\,I,\qquad
 u(\tau)(C_0+10M^2 I)\preceq\beta^{-2} K I .
\]
可先在任意有限 x 表上取可数稠密 b，使同一满测集上的矩阵序对所有 b 成立。对 (6) 先固定有理 r 再逐点取上确界，最优选择 \(r=\kappa\sin^2\tau\)。因此
\[
 \boxed{\quad u(\tau) C_n \succeq
       \beta^{-2}J\kappa^n \sin^{2n+2}\tau\, I,\qquad n\ge1 .\quad}   \tag{7}
\]
这是沿面内 y 分开 n 格的真实原场配对，保留全部 x 模板。可等价地读作测度下界。事实上 \(0\preceq C_n\preceq C_0\)，由虚拟正矩及真实 Cauchy 给出，乘 u 后有界。只用原场 \(C_0\) 的单调性却省去虚拟矩正性，会失去 \(\pi\) 基线。

## 4　改用 t,y 斜墙，保留每一个 x 位置

取 (3) 的 W，令 \(n=d+2\)，\(V=\tau_y^{-n}W\)。W 的 \((t,y)\) 支架在 \([0,d+1]\times[0,1]\)，V 在 \([0,d+1]\times[-n,1-n]\)。它们分别位于 \(t+y\ge0\) 和 \(t+y\le0\)。所用斜反射为 \(\Theta(t,y)=(-y,-t)\)，x、z 不动。令 \(a_x(z)=\sum_j a_{jx}z^j\)。由 (7)，
\[
 \langle W,V\rangle_{\rm raw}\ge
 \frac{J\kappa^n}{4^{n+1}\beta^2}
 \sum_x |(1-z^2)^{n+1}a_x(z)|_2^2
 \ge \frac{L_d}{\beta^2}|a|^2 .                                   \tag{8}
\]
第一步是 Parseval 和 \(|1-e^{2i\tau}|^2=4\sin^2\tau\)。第二步将 \((1-z^2)^{-n-1}\) 截至 d 次，正系数和为 \(\binom{n+1+\lfloor d/2\rfloor}{\lfloor d/2\rfloor}\)，卷积后只保留前 d 次。适用于含任意复根的时间多项式，也适用于各位置完全不同的多项式。

记 \(Y=X_0\) 为完整时零片。W 位于闭正时间臂，\(\Theta W\) 是 \(t=-1,0\) 间电面的平移组合。给定 Y 后两臂独立，\(E[W\mid Y]=(1-P)Ga\)。斜 Cauchy 与普通 Cauchy 依次给
\[
 |\langle W,V\rangle|^2\le
 \langle W,\Theta W\rangle\,\langle V,\Theta V\rangle
 \le \langle W,\Theta W\rangle\,\|W\|_{\rm raw}^2
 \le \|(1-P)Ga\|\,\|W\|_{\rm raw}^3 .
\]
结合 (3)、(8) 和 \(0\le1-P\le I\) 即得 (1)。这里没有把 yz 面认为在 t,y 交换下不变，正是反射后变成过一个时间键的 tz 面，仍可在时零作条件化。

## 5　能实际列出的同动量试词

定义时零片上的一个预测
\[
 D=E[F(B_{tz}(t=-1,x=0,y=0,z=0))\mid Y],
 \qquad h_a=(1-P)\sum_{j,x}a_{jx} U^x
                  (\tau_y^{-j}-\tau_y^{-j-1})D .
\]
这里 \(F(B_{tz})\) 表示在该半迹上使用原多项式。反向取向不改半迹。此表只移动 x、y，且有原作用的一步条件积分。由第 4 节，
\[
 \langle Ga,h_a\rangle=\langle W,\Theta W\rangle
 \ge \frac{L_d^2}{N\beta^2}|a|^2,\qquad
 \|h_a\|\le\sqrt N\,|a|/\beta .
\]
因此设 \(r_d=L_d^2/(\sqrt\pi N^2)\)，在每方向按同一系数抄写后，投影平方至少 \(r_d^2\|Ga\|^2\)。在 x 奇表上使用[旧半墙校正](../diagonal-table/WILSON.md) \(Z_m\)，至少保留 \((r_d-2^{-m-1})_+^2/2\) 的份额。这里奇性指关于选定墙的整个系数模板，任意带 x 位移的 v 表未必全奇。校正前的 D 和 PD 已涉及真实整片条件积分，不能报作有限支撑裸面。时间损失与单片捕获分别成立，不能相加。

**少一次 P 的版本。** 用 \(W'=\sum a_{jx} U_t^j U^x F^\circ\)，位移 n 改成 \(d+1\)，直接测试 \(h'_a=\sum a_{jx}U^x\tau_y^{-j}D^\circ\)。逐相减去的不变部分可在每张完整墙上条件化，也可限制每行 x 系数和为零来彻底避开此项。由 (4) 及三角，\(\|W'\|_{\rm raw}^2\le(d+1)N |a|^2/\beta^2\)。因 \(u\le4\)，(7) 的右边除四仍下控 \(C_n\)。令
\[
 L'_d=\frac{J\kappa^{d+1}}
 {4^{d+3}\binom{d+2+\lfloor d/2\rfloor}{\lfloor d/2\rfloor}^{\,2}} .
\]
同一斜 Cauchy 给 \(\langle Ga,h'_a\rangle\ge (L'_d)^2|a|^2/[(d+1)N\beta^2]\)，且 \(\|h'_a\|^2\le(d+1)N |a|^2/\beta^2\)。于是 \(r'_d=(L'_d)^2/[\sqrt\pi(d+1)^{3/2}N^2]\) 可用于相同的捕获和奇表校正式。这种输入每个 x 动量只需 D 的 \(d+1\) 个 y 位移。原始配对可用时间臂上的真实 yz 面和负侧一步 tz 面，试词成本可用相对时间墙的两个真实镜像 tz 面；没有要求从少数局部链接精确计算 D。

## 6　每个 x 动量的时间谱宽度和反向检验

对 \(F^\circ\) 的 \(\langle F^\circ,P^m U^x F^\circ\rangle\)，先固定 m 再在 x 求 Fourier 级数。x 传递正性给每一项的模至多 \(\langle F^\circ,U^xF^\circ\rangle\)，在 x 反射空间对相同 x 距离用时间切向酉平移的 Cauchy 即得。这个上端非负且总和至多 \(N/\beta^2\)，用 (4) 的 \(m=0\) 和归一连续整数段系数作 Fejér 平均即可。因此每一阶矩都有连续版。对任意固定动量 p，在 x 取对应归一截断平面波，其时间正谱在 \([0,1]\) 上的矩收敛到这套连续值，得唯一正测度 \(\mu_p\)。这里定义的是**无限态中**的连续版本，包含 \(p=0,\pi\)。

由 (1) 对所有 \(p\) 和所有 d 次以内多项式 q 有
\[
 \beta^2\int (1-s)|q(s)|^2\,d\mu_p\ge (L_d^4/N^3)|q|_2^2,
 \qquad \beta^2\mu_p([0,1])\le N .                                  \tag{9}
\]
对 \([0,1]\) 内任意长度 \(w>0\) 的闭区间 I，取在 I 上等幅的 d 次首一 Chebyshev 多项式，\(d\ge1\)。在 I 内模至多 \(2(w/4)^d\)，在整个单位区间模至多一，因为根都在 I 内。故
\[
 \boxed{\quad
 \beta^2\int_{I^c}(1-s)\,d\mu_p
    \ge L_d^4/N^3-4N(w/4)^{2d},\qquad
 \operatorname{diam}\operatorname{supp}((1-s)\mu_p)\ge4(\kappa/27)^2 .
 \quad}                                                            \tag{10}
\]
后一式用 \(\binom{r+m}m(2/3)^r(1/3)^m\le1\)，\(r=d+3,\ m=\lfloor d/2\rfloor\)，得到 \(L_d\ge(J\kappa^2/729)(\kappa/27)^d\)。任何严格更窄的 I 最终都有正的窗外权。更一般地，支撑集上任意首一 d 次多项式的上确界至少 \(L_d^2/N^2\)，故以首一 Chebyshev 常数定义的容量至少 \((\kappa/27)^2\)。这不排除稠密原子，也不保证某个区间有绝对连续密度。

同一 \(v=(U-U^{-1})F\) 的动量谱乘 \(4\sin^2 p\)，在 \(p\ne0,\pi\) 保留相同支撑和相对估计。在两个零点整个 v 纤维恰为零。特别，真实 Wilson 态本身就否定以未经空间差分的系数范数给 v 的全线正下端。取长度 R 的归一同号连续段，其两格差平方恰为 \(4/R\)（\(R\ge2\)），(4) 直接给原等时平方至多 \(4N/(\beta^2R)\)。

另一条反查用四维最近邻自由实格场，同样只看时零 F 的 x 平移。若用点场并固定全部三个空间动量，每个动量只有一个能量，二列时间表立刻退化。保留另外两维未投影，时间乘子却是 \(e^{-2\operatorname{arsinh}(\sqrt{\sum u_i}/2)}\) 的连续正混合。零质量时支撑触到一，同时未定的另外两维产生非零宽度。因此从单动量宽度到质量下端仍缺动力学，也不能把 x 纤维的结果移作三动量纤维。

## 7　先转回两格配对，再放大格步数，得到全耦合共同指数底

第 3 节的电费用 M 随 \(\beta\) 增长极快。[裸面交换子的指数障碍](seed17-explore.md)说明即使基本面也不宜直接估计它的大耦合极限。这里借用[第十七轮的 Casimir 面](../casimir-plane/README.md)，只转移一个固定的二格估计。下面的小写 b 是正数，不再代表 x 模板。设
\[
 Y_1=\beta(1-B),\qquad C=\beta(1-B^2)-3B,\qquad h=2+3/\beta,\quad
 C+3=hY_1-Y_1^2/\beta .
\]
取 \(\ell=1\) 或 \(47/11\)，分别对应基本面、十二次面，置 \(H=-h\beta F/\ell\)。

### 7.1　磁面误差在乘 \(u(\tau)\) 后小到 \(O(\beta^{-1})\)

令 \(\mathcal D(A)^2=\sum_{j\ge1}E\|\nabla^j A\|^2/(j!\beta^j)\)，使用确定的一套四元数多项式延拓。常数平移在此半范数中消失。\(Y_1\) 取基本面的优化径向延拓，故 \(\mathcal D(Y_1)\le\sqrt{319/4}\)。对 \(Y_1^k,\ 2\le k\le12\)，可另取
\[
 \widehat Y=\beta[1-B+\tfrac12\sum_e(|u_e|^2-1)],\qquad
 A=3\,(24)!\,80^{12}3^{72},\qquad \mathcal D(\widehat Y^k)\le A .
\]
确实在单位边上，零到四阶张量范数除以 \(\beta^{j/2}\) 后至多 \(40(1+Y_1)\)。一阶平方为 \(8Y_1\)，二至四阶平方分别为 \(64,384/\beta,1536/\beta^2\)，见[径向计数](../face-polynomial/WILSON.md)。乘积第 j 阶有至多 \(k^j\) 个有序分配，故平方预算至多
\[
 40^{2k} e^{k^2} E(1+Y_1)^{2k}
 \le 40^{2k}3^{k^2}\,6\,(2k)!\,4^k\le A^2.
\]
使用了同一原面 \(E e^{Y_1/2}\le 2^{3/2}\)。各幂的延拓相加即可，无须把一阶的延拓也用于高次幂。\(T_{12}(1-z)\) 的线性项为 \(-144z\)，系数绝对和至多 \(6^{12}\)，故
\[
 \mathcal D(C)\le h\sqrt{319/4}+A/\beta,\qquad
 \mathcal D(H-C-3)\le4\cdot6^{12} A/\beta .                          \tag{11}
\]
由 (2) 第二式与 (3)，任意单面多项式误差的 \(\mathcal D\) 上端同时控制其 \((1-P)^{1/2}\) 范数和乘 \(\sqrt{u(\tau)}\) 的原 Fourier 范数，二者均按 x 系数二范数计费。

### 7.2　电预算也与耦合无关

在 \(\beta\ge6A\) 时，对面 C 采用**未再乘 \(\beta\)** 的预算。由 \(h\ge2\)、(2) 对 \(Y_1\) 的私边下端及 (11)，\((1-P)^{1/2}\) 范数下端为 \(2/6-A/\beta\ge1/6\)。磁逆费用至多 \(N_C=1024\)，故取
\[
 \gamma_C=1/36,\quad \rho_C=\gamma_C/(N_C-\gamma_C),\quad
 J_C=\gamma_C\rho_C/2 .
\]
沿 y 作电插入时，\(\Delta e^{\beta v}/\beta=C(v)e^{\beta v}\)，所以 \(D_e=\Delta_{S^3}/\beta\)。这次在 (5) 可取 \(M_C=140\)，无需任何指数磁权费用。具体地，先在 \(m_e^{\pm1}T^{L/2}\) 的未积正核上作用，乘回外层 \(m_e^{\mp1}\) 后恢复原正核。被微分的 e 依赖为 \(e^{\beta H_0\cdot u}\)，\(H_0\) 为至多五根单位补路之和，来自四张完整磁面或零张磁面及一张电面。微分产生
\[
 \beta |(H_0)_\perp|^2-3H_0\cdot u,\qquad
 \left|\beta |(H_0)_\perp|^2-3H_0\cdot u\right|
 \le15+10\sum_{i\le5}\beta(1-B_i).
\]
因为 \(|(H_0)_\perp|^2\le5\sum_i(1-B_i^2)\)。先固定两端对原臂条件积分用 Jensen，再以另一臂乘回并积分，得到真实偶圆的二范数。每个亏量的二范数至多 \(5/2\)，故上界为 \(15+10\cdot5\cdot5/2=140\)。此处乘回了全部磁权，一次只对一个端点微分。

### 7.3　在固定频带内只比较二格

写 \(C_n[A]\) 为第 3 节用面 A 得到的 y 配对。令
\[
 \kappa_C=\frac{J_C}{N_C+40M_C^2},\quad
 b=\frac{J_C\kappa_C^2}{6^6},\quad
 R=\frac{b}{4\cdot1089},\qquad
 \beta_0=6A+8\cdot6^{12}A/b .
\]
沿用 (7) 的证明，对 C 使用上面的未缩放预算，去掉右侧 \(\beta^{-2}\)。在 \(\mathcal E=\{|\sin\tau|\ge1/6\}\) 有 \(u C_2[C]\succeq b I\)。当 \(\beta\ge\beta_0\)，(11) 给 \(\mathcal D(H-C-3)\le b/2\le\sqrt b/2\)。沿 y 的二格配对对任何同向电面组合都是正型，且不超过原等层平方，常数项被 u 消去。故先在支撑于 \(\mathcal E\) 的 Fourier 模板上作平方根三角，再取逐点版本，得到
\[
   u C_2[H]\succeq(b/4)I,\qquad
   0\preceq u C_1[H]\preceq u C_0[H]\preceq1089 I .
\]
末项由 \(\mathcal D(H)\le32+1/2\) 得到。对任何固定系数方向，\(C_1,C_2,\ldots\) 是非负矩，保留同向边的电步，\(C_1\) 起步。可从第 3 节的有限正矩用二阶 Hankel 子式传到极限，也可在 y 反射商直接用 \(C_j=\langle [H],S_y^{j-1}[H]\rangle\)。沿 t 作 Fourier 后同样成立，先用有理系数和正型极化取同一满测集。对数凸性得 \(u C_n[H]\succeq (b/4)R^{n-2} I\) 于此带，\(n\ge2\)。由于 \(H=-h\beta F/\ell\)，
\[
 \boxed{\quad u C_n[F]\succeq \beta^{-2}(b/49) R^{n-2} I
              \quad\text{于 }\mathcal E,\ n\ge2,\ \beta\ge\beta_0 .\quad} \tag{12}
\]
此外 \(\mathcal D(\beta F)\le(47/22)(32+1/2)<70\)，故原 F 在 (1)、(3)、(4) 可用 \(N=4900\)。先把二格估计转回原 F，后续任意长传播均用 F 自己的矩。若对 n 格直接用 (11) 作加法误差，不能得到 (12)。

### 7.4　保留任意时间相消

由 (8) 的逆卷积计数取 \(r=d+1\)，d 次以内的任意多项式 p 满足
\[
 \int_\mathcal E |p(e^{i\tau})|^2\frac{d\tau}{2\pi}
 \ge \int \sin^{2r}\tau\,|p(e^{i\tau})|^2\frac{d\tau}{2\pi}
        -36^{-r}|p|_2^2
 \ge \left(\frac1{9\cdot27^d}-36^{-d-1}\right)|p|_2^2
 \ge \frac{|p|_2^2}{12\cdot27^d}.
\]
故 \(\beta\ge\beta_0\) 时，在 (1)、第 5 节含 \(1-P\) 的试词及 (9) 中可统一改用
\[
                 N=4900,\qquad \widetilde L_d=\frac b{588}(R/27)^d.
\]
式 (10) 的直径下端相应为 \(4(R/27)^2\)。若用少一次 P 的试词，在 \(d\ge1\) 取 \(n=d+1\) 及 \(u\le4\)，相应 \(L'_d\) 可用 \(b R^{d-1}/(2352\cdot27^d)\)。在 \(d=0\) 直接取 \(n=2\) 仍可行。

在 \(2\le\beta\le\beta_0\) 取第 2 节的原 \(N,\gamma,\rho\) 和第 3 节 \(M(\beta_0)\)，以 \(\beta_0\) 代入 K 得 \(\kappa_0>0\)。式 (1) 的共同选择为
\[
 N_{\rm all}=\max(N,4900),\qquad
 L_{d,\rm all}=\min(J\kappa_0^2/729,b/588)
                \left(\frac{\min(\kappa_0,R)}{27}\right)^d .
\]
相应直径至少 \(4(\min(\kappa_0,R)/27)^2\)。这个紧区间的数值极差，建议保留符号表达。对各个固定 \(\beta\) 先在指定聚点证明，常数才对这些态取共同下端。没有核定随耦合无界而同步扩盒的速率。即使正谱宽度在格步单位保持，时间最晚位置 \(d\) 在固定物理缓冲下仍会增长，且谱的慢端仍可任意靠近一。这里没有得到共同物理质量下端。

## 复算

从项目根运行，Python 标准库，无写入。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed27-explore.py

程序逐项核对私边、导数重叠、交换子邻域、斜反射支架、切线、Poisson 基线、逆卷积与谱宽常数。有限正矩和自由场作对照。没有用数值程序代替无限格反射、时间真空极限或 Wilson 统计证书。
