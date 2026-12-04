# 有限周期的单时距修正与空间块

这里的 \(h=L^{-3/2}\sum_x g_x\) 采用 \(g_x=(B_{xz,x}-B_{yz,x})/\sqrt2\)。前一张统计表的 \(M=\sqrt2h\)，平方配对差一个二。所有 \(W_n\) 先在同一有限空间盒取时间真空。第 33 轮的 \((81\beta^2)^{-1}\le G=W_0-W_2\le104/\beta^2\) 作为原作用输入。[固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9847eeec883abb91df9c788ab34459161e2be420/research/shear-shift-2026-12-04/math_tools/handoffs/2026-12-04/lag33-physics/README.md)

**单时距与体积因子。** 令 \(k a\to b>0,\ n a\to\tau>0,\ R=W_0/G\)。在 \(h\) 的归一谱上对 \(x^2\) 作 Jensen，\(R(1-1/R)^{n/2}\le W_n/G\le R\)。若某子列 \(R\ge\epsilon k\)，则该子列 \(W_n/(kG)\) 的下极限至少为 \(\epsilon e^{-\tau/(2b\epsilon)}\)。结合 \(kW_k/G\le C_k=\sum_{i<k}W_i/G\le kR\)，复出 \(C_k=o(k^2)\) 等价于 \(\beta^2 aW_n\to0\)。若用局域单点的比较，\(V=L^3,\ La\to d>0\) 时修正的系数为 \(aV\sim d^3/a^2\)。以 \(o_d(a^2)\) 上控 \(\beta^2[w_{n,L}-w_{n,\infty}]_+\) 充分。每个固定 \(d\) 先细化再扩盒可逐次使用零极限。对随 \(a\) 增长的 \(d\) 须重新控制乘积。相对旧投影还须同一目标的正分母与前窗损失比。

**用一块或一个平移子群测周期费。** 对 \(m\) 个互异位置 \(B\)，取 \(g_B=m^{-1/2}\sum_{x\in B}g_x\)。时距 \(n\) 的二次型记 \(w_{B,L}=\|P^{n/2}g_B\Omega\|^2\)。零动量投影 \(E_0g_B\Omega=\sqrt{m/V}\,h\Omega\)，给 \(W_n\le (V/m)w_{B,L}\)。无限格同一 \(B\) 的正时距配对为 \(w_{B,\infty}\)。对局域矩用三角，对任意平方和为一的空间系数另用无限格的逆矩并注意正谱矩随 \(n\) 递减，得
\[
\frac{W_n}{kG}\ \le\ \frac{81V}{mk}\left[
 \min\left(\frac{150 C_2 m}{\lfloor n/2\rfloor^4},\frac{100 C_2}{n+1}\right)
 + \beta^2 [w_{B,L}-w_{B,\infty}]_+\right],\qquad C_2=994555 .
\]
常数用 \(W=2,\ \|g\|^2\le25/(4\beta^2)\)。无限格比较态须属于被引用逆矩的反射正态。有限环仅用普通时间正性和空间平移。固定物理盒内，取占固定体积分数的块，新增的充分目标为 \(\beta^2[w_{B,L}-w_{B,\infty}]_+=o_d(1/a)\)。它测量的是相干块和所有异点交叉。单点的 \(o_d(a^2)\) 不能更换单位后照抄。整个估计沿联动扩盒仍需上式右端趋零。[无限格逆矩与局域四次尾](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/mirror-state/ODD.md)

令 \(S\) 是有限空间平移群的一个子群，\(b=P^{n/2}g_B\Omega\)，\(E_S\) 为其平均。可扣掉的平方恰为
\[
 \|E_S b\|^2=\|b\|^2-\frac1{2|S|}\sum_{z\in S}\|(1-U_z)b\|^2,\qquad
 W_n\le(V/m)\|E_S b\|^2.
\]
若块的 \(S\) 平移平铺全盒，第二式取等。普通 \(N\) 层时间圆还给一项直接的单侧读法。置 \(\bar g=|S|^{-1}\sum U_z g_B U_z^{-1}\)，以真空零点归一 \(Z_N=\operatorname{Tr}P^N\)。对 \(0<n<N\)，热迹按本征对展开包含从真空出发的一整行，故
\[
 W_n\le (V/m)\, Z_N\langle\bar g(0)\bar g(n)\rangle_N .
\]
同一盒 \(u\le Z_{2N}/Z_N^2\) 可用 \(Z_N\le1/u\)，或用已验 \(S_b=\operatorname{Tr}P^b-1<1\) 得 \(Z_N\le1+S_b^{\lfloor N/b\rfloor}\)（\(N\ge b\)）。一对平移的带符号配对可沿子群均匀抽取，须保留全和的原归一和链内协方差。随意挑几项按其数量平均扣除，未必给上端。长圆小盒的纯度不能沿细化直接沿用。

**小 \(o\) 的边界。** 取各位置的独立持久自旋，时间本征值 \(1/2\)，以及全部位置共用的一个自旋，时间本征值 \(1-a\)。单点源为两者之和，系数分别 \(1/\beta\)、\(1/(\beta\sqrt{Va})\)。为读剪切，可把每个自旋实现为置换三色的正链，取其中一个中心化标准分量。有限盒和无限格局域参考的差恰为 \((1-a)^n/(\beta^2Va)\)。于是 \(\beta^2G=3/4+2-a\) 满足上述两面常数，固定 \(a\) 扩盒时全部固定支架与时距的局域修正消失。但在 \(La\to d,\ na\to\tau\) 时，\(\beta^2 aW_n\to e^{-\tau}\)，局域修正正好为 \(a^2e^{-\tau}/d^3\) 量级。该模型有共同空间变量。它检验由局部收敛或大 \(O\) 推静止源消失的推理。四维 Wilson 能否排除这种集中仍是原作用问题。[有理有限群复算](periodic.py)

**接同一旧前缀。** 设旧信息 \(A\subset J\subset Y\)，\(Y\) 为两端完整截面，选六边释放集 \(E\)，使 \(A\subset\mathcal F_{\setminus E}\)。取原环 \(G\)，余项 \(d=G-\mathbb E[G\mid\mathcal F_{\setminus E}]\)。可用的带词 \(g=\mathbb E[d\mid J]\) 满足 \(\mathbb E[g\mid A]=0\)，故主控的旧成本上端可取 \(H=0\)。给 \(J\) 独立抽两份完整条件轨迹 \(X,X'\)。若 \(\mathbb E[O\mid Y]=m\)，则
\[
 \langle m,g\rangle=\mathbb E[\overline{O(X)}\,d(X')],\qquad
 \langle g_i,g_j\rangle=\mathbb E[\overline{d_i(X)}\,d_j(X')].
\]
沿多个支架同时用时，保留所有 \(i,j\)。全源分母仍为同一 \(D=\|m\|^2\)。取分离源时，同一轨迹上 \(\mathbb E[\bar O\,d]=0\) 可严格发生。公平二点 \(X,Z\) 相关 \(1/2\)，取 \(O=Z,\ G=X,\ J=\sigma(X),\ A\) 平凡，作为条件外部的 \(\sigma(Z)\)。同臂配对为零，条件分臂读数恰为 \(3/8\)。现有外链时间矩没有存这项按 \(J\) 分臂的数据。此处的零成本是实用的测量设计，尚未支付 Wilson 的真实响应。[冻结前缀门槛](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9847eeec883abb91df9c788ab34459161e2be420/research/shear-shift-2026-12-04/math_tools/handoffs/2026-12-04/shear-shift/PREFIX.md)
