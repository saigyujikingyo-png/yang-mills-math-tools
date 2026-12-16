# 第 157 轮　局部条件投影在扩散尺度上的检验

2026-12-16。式号 DF。沿用第 156 轮 [RT1–RT24](math_tools/handoffs/2026-12-15/physical-return156/README.md) 的条件与限序。本稿把一次局部比较的代价和可以检验的时间长度分开。关键是 §2 的算子不等式，证明只用有限和与谱定理。物理应用是条件推导。

## 1　可反驳的结论

设 \(u=u_n\)，\(t=16u\)，固定底网室长 \(D=4/d_{v'}\)，记 \(X=X_n\) 为原全 Gauss 表的碰撞有效数，\(\epsilon=b^{\rm cub}_{n+3}+1/X\)。在原普通 \(S1\) 无界分支上，仍用基本 \(SU(2)\) 各向同性单面作用和同一原历史。所有几何、RG 层、步数及其它试验参数在每个有限物理前缀上先固定，取充分晚的同史外盒、再取充分细的原格，经共同提取后送 \(n\) 增长。沿 RT24 的小首根偏差 \(c_n\to0\) 分支时，取 \(n+2\) 作本页层号，届时 \(t=64u_n\)，\(\epsilon\le C(c_n+X_n^{-1})\)。

在第 \(m\) 层的全部正边上，用 RT16–19 构造的同一正局部试验律 \(q=Q_t^{\rm loc}\)。令 \(\mathcal H\) 为这些边的积 Haar 空间。用粗场点规变及四轴 \(D\) 整平移的共同不变空间 \(\mathcal H_0\)。\(P_A\) 表示在 \(A\) 内取 \(q\) 条件密度平方根的正交投影，固定 \(A^c\)，与 [QO17](math_tools/handoffs/2026-12-15/physical-quotient155/README.md) 相同。定义
\[
 H_D=\sum_{i\text{ 为 }D\text{ 室}}(1-P_i),\qquad
 H_e=\sum_{e\text{ 为 }m\text{ 层正边}}(1-P_{\{e\}}).
\]
每处速率一。记 \(x=b_m+\log u\)，\(\delta_m=1/d_m\) 为第 \(m\) 层格距。另保留 [IN3](math_tools/handoffs/2026-12-15/physical-interface151/README.md) 的 \(\lambda_m=1/d_{\lfloor m/2\rfloor}\) 作墙尺度，两者不能互换。以下各和在 \(\mathcal H_0\) 上约化。令
\[
       a_D=(D/u)^2,\qquad
       a_e=x^{420}(\delta_m/u)^2.                               \tag{DF1}
\]
存在同一个子空间 \(V\subset\mathcal H_0\)，维数 \(r\ge X-O(\sqrt X)\)，正交基 \((v_i)\)，使两组同时满足
\[
 \boxed{\quad {1\over X}\sum_{i\le r}
     \left\langle v_i,{H_\bullet\over H_\bullet+a_\bullet}v_i
                 \right\rangle \le C\epsilon .\quad}                \tag{DF2}
\]
还可以同时控制下文列出的其它局部投影和。在 \(\epsilon\to0\) 时，两算子的谱投影都满足
\[
 \operatorname{rank}{\bf1}_{[0,\eta a_\bullet]}(H_\bullet|_{\mathcal H_0})
       \ge X-O(\sqrt X)-C X\epsilon(1+1/\eta),\qquad \eta>0 .      \tag{DF3}
\]
对 \(H_D\)，RT23 的宽度可以乘上 \((D/u)^2\)。对 \(H_e\) 不用算每边全条件 KL 之和。\(x^{420}\) 来自 RT16 读取半径及重叠数，不代表真实弛豫时间的幂。沿 IN2，\(\delta_m x^A\to0\) 对任意固定 \(A\) 成立。取 \(\eta\gg\epsilon\) 且 \(\eta\to0\)，下端为 \((1-o(1))X\)。在 \(\epsilon=O(1)\) 但不趋零时，DF2 的右端可以大于一，不能单凭此式作上述推论。§5–7 另用正路径处理这支。

## 2　正局部项的加权平方

先作与 Wilson 无关的有限几何引理。设 \(z\) 遍历一张有限周期网格 \(\Lambda\)，每个局部项 \(h_i\ge0\) 为有界自伴算子，中心 \(x_i\in\Lambda\)，\(H=\sum h_i\)。取实非负权 \(\psi\)，\(\sum_\Lambda\psi^2=1\)，\(s=\sum_\Lambda\psi\)。对每个 \(z\) 设有正交投影 \(P_z\) 满足
\[
 P_z h_i=0\quad\text{当}\quad \psi(x_i-z)>0 .
\]
此处及本节的 \(P_z\) 指**大盒**投影。对所有可能不交换的不同项连无向边，允许多连，记 \(i\sim j\)。设 \(h_i\le w_i I\)。
定义
\[
 d_{ij}=1-\sum_z\psi(x_i-z)\psi(x_j-z)
       =\tfrac12\|\tau_{x_i-x_j}\psi-\psi\|_2^2,\qquad
 \sigma=\max_i \sum_{j\sim i}w_j d_{ij}.
\]
则对 \(a\ge\sigma,\ a>0\)，
\[
             \boxed{\quad {H\over H+a}\preceq
                       {1\over s^2}\sum_z (1-P_z).\quad}           \tag{DF4}
\]
当 \(\sigma=0\)，令 \(a\downarrow0\) 得支撑投影。不同大盒的投影不必相互交换。

证明。令 \(G_z=\sum_i\psi(x_i-z)h_i\)。任意 \(g\) 满足
\[
 \sum_z\|G_zg\|^2
  =\|Hg\|^2-2\sum_{i<j}d_{ij}\Re\langle h_i g,h_j g\rangle
  \le \|Hg\|^2+\sigma\langle g,Hg\rangle .                        \tag{DF5}
\]
其中交换的两正项乘积仍正，故其贡献可弃。不交换的项用
\(2|\langle h_i g,h_j g\rangle|\le
 w_j\langle g,h_i g\rangle+w_i\langle g,h_j g\rangle\)，来自 \(h_i^2\le w_i h_i\)。取任意 \(v\)，有
\[
 s^2|\langle v,Hg\rangle|^2
 =\left|\sum_z\langle(1-P_z)v,G_z g\rangle\right|^2
 \le\sum_z\|(1-P_z)v\|^2\cdot\langle g,H(H+a)g\rangle .
\]
取 \(g=(H+a)^{-1}v\)，若公因子为零则平凡，余情形除去一次就得到 DF4。整个论证不要求 \(v\) 是 \(H\) 的本征向量，不付最小正谱的倒数。

### 2.1　一个显式权表

在四维边长 \(n_0>2k+2\) 的周期网格上取边长 \(k\) 的半开立方，在每轴上用
\[
 \psi_1(l)=\sqrt{2/(k+1)}\sin\bigl(\pi(l+1)/(k+1)\bigr),
         \qquad 0\le l<k,
\]
其余取零，\(\psi=\psi_1^{\otimes4}\)。一维一步重叠为 \(\cos(\pi/(k+1))\)，由三对角递推和两端零值给出。用 \(\sum\psi_1\ge1/\|\psi_1\|_\infty\) 及沿最短整数路径的三角不等式，
\[
             s^2\ge(k+1)^4/16,\qquad
             d_{ij}\le {\pi^2 |x_i-x_j|_1^2\over2(k+1)^2}.        \tag{DF6}
\]
也允许把每个位置先映到某个细分网格坐标，再插值选权。重要的是总权一致、平方和一致，且相邻权的**平方**差小。全取平顶硬窗通常只有 \(1/k\) 的损失。

## 3　只需同一批真大盒

在本节，所有 \(\mathcal H\) 向量按积 Haar 积分。设
\[
      U=\big\lfloor u/(10^7D)\big\rfloor D .
\]
只取 \(n\) 足够大使 \(U\ge 100D\)。任一边长 \(\le 4U\) 的平移立方 \(J\)，取起点在其中的第 \(m\) 层正边。记全部粗边的真实推前密度为 \(p\)。存在由 \(M=X+O(1)\) 列组成的同一个矩阵 \(\Psi:\mathbb R^M\to\mathcal H_0\)，使
\[
 \begin{split}
 \|\Psi^*\Psi-I_M/M\|_1&\le C X^{-1/2},\\
 \sup_J\|(1-P_J)\Psi\|_{\rm HS}^2&\le C\epsilon .                 \tag{DF7}
 \end{split}
\]
第一式为迹范数。核对条件按以下次序。

* 取 [SF16](math_tools/handoffs/2026-12-15/physical-surface154/README.md) 的最后一档覆盖 \(8U\)，只需该档权重至少 \(1/2\)，用 [QO §2](math_tools/handoffs/2026-12-15/physical-quotient155/README.md) 连续墙表的 \(f\)。点规变平均及 \(D\) 网平移平均照旧做。每个 \(J\) 所撤的墙表坐标可由一只该档盒覆盖，撤去其余非墙粗边后，留下的资料仍含这些未撤墙表坐标。于是
\[
        E_p\|f-E_p[f\mid T_{J^c}]\|^2\le C/X .
\]
并有 \(0\le f,\ \|f\|_2\le1\) 逐点成立，\(E\|f-e_A\|^2\le C/X\)。取 \(\Psi=\sqrt p f\)，按 [B11](math_tools/handoffs/2026-12-15/physical-bands140/README.md) 及 QO20 前的秩一分解得第一式。
* \(J\) 可以从任意粗格点开始。扩到一只以 \(D\) 网点为角、边长 \(6U\) 的 \(J'\)，不要求 \(6U\) 整除周期。RT19 使用参考外盒两端避开转头、相隔 \(24U\) 的位置，仍有至少 \(c(R/U)^4\) 个，RT20 取宽 \(6U\) 外领。因 \(\mathfrak e_0\le u^{-4}\lambda_m^{1-o(1)},\ \lambda_m=d_{\lfloor m/2\rfloor}^{-1}\)，
\[
 E_p D(p_{J'|J'^c}\Vert q_{J'|J'^c})\le
 C(U/u)^4\epsilon+C U^3\mathfrak e_0\le C\epsilon .              \tag{DF8}
\]
缩到 \(J\) 给定全余的条件 KL 时，在 \(J'\) 的条件律中先揭 \(J'\setminus J\) 并用链式即可。没有按每条细边分别支付 DF8。
* 令 \(h=E_p[f\mid T_{J^c}]\)。向量 \(\sqrt{p_{J^c}q_{J|J^c}}\,h\) 落在 \(P_J\) 的像内。其与 \(\sqrt p f\) 的距离以真方差平方根加 DF8 的平方根控制，由 \(\|h\|\le1\) 和 \(\int(\sqrt p-\sqrt q)^2\le D(p\Vert q)\) 得第二式。该论证对 \(q\) 的所有局部条件分布使用**同一**模板，毋须任何目标盒的全配分比。

对 \(V\) 取 \(\Psi\) 的左奇异向量中平方奇异值 \(\ge1/(2M)\) 的张成。则 \(r=\dim V\ge M-C\sqrt X\)。对任意正算子 \(B\)，有 \(\operatorname{Tr}(\Pi_V B)\le 2M\operatorname{Tr}(\Psi^* B\Psi)\)。

## 4　从大盒到真正要检验的尺度

\(P_J\) 按 \(\sqrt q\) 酉回 \(L^2(q)\) 后就是给外部的条件期望。故 \(I\subset J\) 时 \((1-P_I)P_J=0\)。若两个不交的 \(I,I'\) 之间没有共同的局部势，两个 \(P\) 交换。这两个事实都要使用共同作用。只要求两张局部更新表各自归一不够。

先在 \(D\) 网用 DF6，\(k=U/D\)，以各室左下角为中心。大盒取相应 \(k^4\) 个室的并。由 RT16，局部势的作用径 \(O(x^{70}\delta_m)=o(D)\)，每室只须和相邻室连边，故 \(\sigma\le C (D/U)^2\)。再看所有单边，在第 \(m\) 层网用 \(k=Ud_m\)，中心取各正边起点，同一点四个方向都列。令 \(R_0=C_0 x^{70}\) 覆盖局部势格径。每个位置至多 \(C R_0^4\) 个可能不交换的邻居，其格距至多 \(C R_0\)，故
\[
                     \sigma\le C R_0^6(\delta_m/U)^2 .           \tag{DF9}
\]
先按 DF4 做全空间二次型，最后才压到 \(\mathcal H_0\)。两次使用中 \(|\Lambda|/s^2\le C(t/U)^4=O(1)\)，其中常数可大。以 DF7 求和得到 DF2，使用了 \(z/(z+a)\le\max(1,C)z/(z+Ca)\)。对投影到 \(H_\bullet>\eta a_\bullet\) 的分量，函数值至少 \(\eta/(1+\eta)\)。由 \(V\) 上的迹给出 DF3。这一方法不要求所有局部 \(P_I\) 分别保持零动量。

**单边可合并。** 若在 \(m\) 层坐标上按边长 \(l\) 个格步的室整齐铺满，\(1\le l\) 且 \(l\delta_m=o(u)\)，则同一 \(V\) 上可以把 DF1 的参数改成
\[
           a(l)= (l\delta_m/u)^2\,[1+R_0/l]^6 .                 \tag{DF10}
\]
在室网取 \(k=\lfloor U/(l\delta_m)\rfloor\) 重作 DF9 即得。取商时只对保网平移的子群约化，若要保持原来的 \(\mathcal H_0\)，用压缩并另作说明。DF4 先给的是压缩**有理函数**，不能把它换成压缩后的同一有理函数。本例若室网不被 \(D\) 平移保持，以下有两种安全做法。

1. 仅对 \(D\) 平移与该室网的共同平移子群取商。\(V\) 仍在其中。
2. 对所有平移的整室更新和取平均，得到保持 \(\mathcal H_0\) 的算子。用坐标为粗格点的大网 \(k=Ud_m\)，每个平移室权为 \(l^{-4}\)。大盒须额外添 \(l\) 步以包住室，仍在 DF7 范围。每个中心邻居权和至多 \(C(1+R_0/l)^4\)，距 \(O(l+R_0)\)，由 DF4 仍得 DF10。此版本不要求整除周期。取 \(l=\lceil R_0\rceil\) 可把单边的 \(x^{420}\) 换成 \(O(x^{140})\)，代价是更新半径与作用径同量级。

## 5　有界压强时怎样保住原标签

本节用同轮 [LS5–24](math_tools/handoffs/2026-12-15/physical-cost157/README.md) 的纸面估计。下一节给出**非负且支撑两两不交**的低能函数，逐个保留与原标签的重叠。它们是低 Rayleigh 商的试函数，不声称频谱支撑本身在硬窗内。先说明从 LS 要取出的量。

记
\[
 H=H_D/a_D+H_e/a_e,\qquad H_0=H|_{\mathcal H_0}.
\]
全空间上 \(H\) 有界正自伴，\(\exp(-t'H)\) 保正。事实上按 \(\sqrt q\) 变换后它是各局部 \(q\) 热浴按自身速率的连续时间转移。全空间先作这一步，再限制不变向量。取 \(f\) 为 [OV9](math_tools/handoffs/2026-12-15/physical-overlap157/README.md) 的真两墙预测平均，令
\[
 I=\arg\max_j f_j,\qquad u_j=\sqrt p\,{\bf1}_{I=j},\quad
 U=(u_j)_{j\le M},\quad \Phi=(\sqrt p\,{\bf1}_{h=j})_{j\le M}.
\]
同票取最小序号，\(h\) 为 LS8 中只用时间 \(\pm4u\) 的两墙所得号。\(I\) 是整个粗场的取商不变量，\(h\) 不必取商。OV8–9 给
\[
 \Pr_p(I\ne h)+\Pr(I\ne A)\le C/X,\quad
 p_j:=\|u_j\|^2\le C/M,\qquad \|U-\Phi\|_{\rm HS}^2\le C/X .       \tag{DF11}
\]
这里 \(A\) 仍是真原号，涉及它时按真联合律计算。与 \(\Psi\) 的定义分开。\(I\) 可以在下列所有固定参数间保持不变。

**由一次大盒 KL 得到有界热时间的对角和。** 对任意足够小的固定二幂 \(\tau>0\)，用 LS5–7 在宽度 \(4\tau L\) 上产生的 \(\Psi_\tau\)，\(L=16u/D\)。有
\(\|U-\Psi_\tau\|_{\rm HS}^2\le C/X\)。令 \(E_\omega\) 为 \(H_0\) 的 \([0,\omega]\) 谱投影，在其余空间延零。LS24 给
\[
 \begin{split}
 \tfrac12 W&\preceq 2\Psi_\tau^*E_\omega\Psi_\tau+R,\qquad
 \operatorname{Tr}R\le C[X^{-1}+\epsilon\tau+(\omega\tau^2)^{-1}],\\
 W&=\operatorname{diag}(w_j),\qquad
 0\le w_j\le\pi_j=\Pr(h=j),\quad
 \sum_j\pi_j\log(\pi_j/w_j)\le C\epsilon .
 \end{split}                                                      \tag{DF12}
\]
LS21 将整条走廊的误差压到相交小盒之和，未让联合走廊的真 KL 代替这些量。下文只需取迹。由 Jensen，\(\operatorname{Tr}W\ge\exp(-C\epsilon)\)。先取 \(\tau\) 固定足够小，再取 \(\omega\) 固定足够大，最后 \(X\) 充分大。得到
\[
                  \sum_j\|E_\omega u_j\|^2\ge c_0>0.             \tag{DF13}
\]
常数可依赖于 \(\sup\epsilon\)，不要求它小。注意若只知道 \(\operatorname{rank} E_\omega\ge cX\)，没有 DF12 或其它重叠资料，就得不到 DF13。令 \(F=\exp(-H/\omega)\)，则
\[
 v_j=Fu_j\ge0,\qquad
 \sum_j\langle u_j,v_j\rangle\ge e^{-1}c_0=:c,\qquad
 \sum_j\langle v_j,Hv_j\rangle\le\omega/(2e).                    \tag{DF14}
\]
最后一项用 \(\sum\|u_j\|^2=1\) 及谱函数取最大值。即使 LS 采用了带符号多项式，此处也已经换回真实非负核。

## 6　正投影后选一批不相交的标签

下面的选择只用 DF14、\(p_j\le C/M\) 和 \(F\) 收缩。独立以概率 \(\theta=c/4\) 保留每个标号，得集合 \(S\)。对保留者取
\[
        b_j=\left(v_j-\max_{i\in S,\ i\ne j}v_i\right)_+ ,
        \qquad j\in S,                                          \tag{DF15}
\]
空最大值为零。其余项取零。逐点至多一项为正。因 \(\sum_{ij}\langle u_i,v_j\rangle=\langle\sqrt p,F\sqrt p\rangle\le1\)，
\[
 E_S\sum_j\langle u_j,b_j\rangle\ge\theta c-\theta^2\ge c^2/8 .
                                                                    \tag{DF16}
\]
存在一份预先固定的选择达到此值。这里一定要先在非负函数上相减，硬谱投影未必保正。

从向量 \(v\) 到 \(b\) 的映射在非负正交象限上是正一次齐次、常数 \(\sqrt2\) 的 Lipschitz 映射。沿任一线段分成有限段，在每段仅有一个非零坐标，为最大的两个坐标之差或最大坐标自身。因此在 \(L^2(q)\) 中对每个条件热浴取同一外部下两独立样本，由齐次性和平方差公式得
\[
                 \sum_j\langle b_j,H b_j\rangle
                           \le 2\sum_j\langle v_j,Hv_j\rangle .  \tag{DF17}
\]
这一步对任意保正可逆 Markov 跳跃生成元及其真基态变换适用，不要求所有更新交换。

按 DF16，\(\langle u_j,b_j\rangle\le\|u_j\|\|v_j\|\le p_j\le C/M\)。丢去重叠小于 \(c^2/(32M)\) 者，再丢去能量大于 \(C_1/M\) 者，取 \(C_1\) 足够大，仍有 \(c_1M\) 项。余项满足 \(c_2/\sqrt M\le\|b_j\|\le C_2/\sqrt M\)。按 DF11 还可剔除与原标签不一致的 \(p\) 质量超过小常数除以 \(M\) 的号，至多剔除常数个。令 \(w_j^+=b_j/\|b_j\|\)，得到
\[
 \boxed{\begin{gathered}
 w_j^+\ge0,\quad \|w_j^+\|=1,\quad w_j^+w_i^+=0\ (j\ne i),\quad
 w_j^+\in\mathcal H_0,\quad \langle w_j^+,H w_j^+\rangle\le C_3,\\
 \langle w_j^+,\sqrt p\,{\bf1}_{I=j}\rangle\ge c_3/\sqrt M,\qquad
 \Pr_p(\{w_j^+>0\},I=j,A=j)\ge c_4/M .
 \end{gathered}}                                                 \tag{DF18}
\]
末项用 Cauchy 和前述剔除，概率按含原号 \(A\) 的真实联合律。每个标签在目标真律下都要命中，不能以试验律中的任意稀有陷阱来顶替。未要求 \(p/q\) 在这些集合上一致有界。

**保留同一子空间。** 令 \(B\) 为这些正交列上的压缩矩阵。非对角项 \(\le0\)，因不交且局部 \(P_i\) 保正。任意实向量 \(y\) 满足 \(y^*B y\le 2\sum_jB_{jj}y_j^2-|y|^*B|y|\)，故 \(\|B\|\le2C_3\)。这是跨度上的能量界，避免对每个标签再付一次秩。若整室最多更新 \(k_D\) 次、单边最多 \(k_e\) 次，预置任意次序和任意位置的 \(\Pi\)，QO19 给出该子空间上范数平方损失至多
\[
                        8C_3(k_D a_D+k_e a_e).                   \tag{DF19}
\]
上式用同一 \(q\)。未说有条件接受、按场自选的重扫也满足它。对更多标签的计数可另用 LS3–4 和 OV2，DF18 的逐号支撑和重叠只保证常数比例。

### 6.1　一个可直接作反证的上端

取 \(t'>0\)，给 \(H\) 作基态变换，得保 \(q\) 的真 Markov 半群 \(K_{t'}\)。在不变事件 \(B\) 上写 \(\rho(B)=\|{\bf1}_B K_{t'}{\bf1}_B\|_{2\to2}\)。由于 \(x\mapsto e^{-t'x}\) 凸，DF18 强制至少 \(c_1M\) 个不交不变事件 \(B_j\)，满足
\[
             p(B_j,I=j)\ge c_4/M,\qquad
             \rho(B_j)\ge \exp(-C_3 t') .                        \tag{DF20}
\]
甚至可以用在整个时间区间内不许离开 \(B_j\) 的杀死过程代替末时刻才读一次的压缩。取有界生成元压缩到 \(B_j\) 后指数化，跳跃展开给出该过程。Rayleigh 商不变，再用 Jensen。条件中一个量用 \(p\)，另一个用 \(q\)，不可对调。以下是独立于读取标签方法的必要条件。若对每个固定 \(c'>0\) 及固定 \(t'>0\)，不交不变事件中同时满足 \(p(B)\ge c'/X,\ \rho(B)\ge c'\) 的个数为 \(o(X)\)，就排除所用 S1 无界分支。这条上端目前未证。

## 7　另一种证明　用指数等待时间长出重抽区域

以下给出一条独立的正算子路线，直接构造 DF18 的试函数。它不调用 LS13 以后的局部多项式、谱截取或有限速度定理。所有随机只定义有限个正投影的凸组合，可以全部积分。此法允许只控制输入上的**一次**条件费用。

### 7.1　增长引理

用 \(i\) 编号不交的基本格室，有限图把所有共同受某个局部势影响的格室连边。对任一室集 \(B\) 用 \(P_B\) 表示其并上的条件投影，\(h_i=1-P_{\{i\}}\)。这里只需三个性质。

* \(P_\varnothing=I\)，\(B\subset C\) 时 \(P_BP_C=P_C\)。
* \(i\) 不在 \(B\) 且没有邻居在 \(B\) 时，\(h_i\) 与 \(P_B\) 交换。
* 每个 \(P_B\) 是正交投影。对原应用它还保正。

从确定的 \(B_0\) 起，把尚未加入且至少有一个邻居已加入的格室称为外边界 \(\partial B\)。每室一旦成为外边界，就启动独立的单位率指数时钟，响时加入，永不删除。取 \(b>0\)，令
\[
 R={1\over b}\int_0^b E P_{B_s}\,ds,\qquad
 a_i(v)=\|h_i v\|,\qquad
 D(v)=\|P_{B_0}v\|^2-E\|P_{B_b}v\|^2 .
\]
则 \(0\preceq R\preceq I\)，\(R\) 是正投影的平均，通常不再是投影。逐坐标有
\[
 \boxed{\quad a_i(Rv)\le{\bf1}_{i\notin B_0}a_i(v)+e_i,\qquad
                   \sum_i e_i^2\le D(v)/b^2 .\quad}             \tag{DF21}
\]
可取 \(e_i=0\) 对 \(i\in B_0\)。向量可以有辅助列，按平方和计。

对 \(i\in B_s\) 项为零，远处的项由交换及压缩得 \(a_i(v)\)。仅余外边界项，其平方至多
\[
 {1\over b^2}\left(\int_0^b\Pr(i\in\partial B_s)\,ds\right)
 \int_0^b E\,{\bf1}_{i\in\partial B_s}\|h_iP_{B_s}v\|^2\,ds .
\]
第一因子括号内是该室在边界上的平均停留时长，也等于它在此期间加入的概率，故至多一。由于 \(P_{B+i}\) 的像在 \(P_{\{i\}}\) 的像中，
\[
 \|h_iP_Bv\|^2\le\|(P_B-P_{B+i})v\|^2
                 =\|P_Bv\|^2-\|P_{B+i}v\|^2 .
\]
按加入速率求和后恰为 \(-\partial_s E\|P_{B_s}v\|^2\)。积分即 DF21。**同一层中的许多室可能一起需要更新。** 只沿确定的距离层比较相邻两个大投影，会把同一份亏损按层内室数重复计算。这里每个跳步只增加一室。

若图度至多 \(\Delta\)，增长越出初始集的 \(k\) 步邻域须存在一条长度至少 \(k\) 的逐次加入路径。回溯到最后一个初始点，取其后最先的 \(k\) 步。给定简单路径，所用 \(k\) 个独立等待时间之和不超过 \(b\) 的概率至多 \(b^k/k!\)。由并集界
\[
       \Pr(B_b\not\subset{\rm N}_k(B_0))
       \le |B_0|(e\Delta b/k)^k .                              \tag{DF22}
\]
不需要硬截断这些路径，DF21 中的 \(R\) 保持原样。

### 7.2　先保留读号的墙，再处理墙上的有限种颜色

先只看 \(H_D\) 的基本室图，\(L=16u/D\)。与 LS5 一样，取 \(K=2^{-40}L\) 个室为边长的大立方，分界含时间 \(\pm4u\)，每侧留最外一排室，其余的并为 \(A_0\)，余下为走廊 \(S_0\)。\(K\) 及以下二幂分割均对充分大的 \(n\) 取整。令 \(V_0=P_{A_0}U\)，\(U\) 如 DF11。给 \(S_0\) 后 \(q\) 在各大立方的内部条件独立，真律未作此假设。由 LS9–11 或直接在条件熵链中增加其余内盒的已知资料，
\[
 \langle U,V_0\rangle_{\rm HS}
      =\|V_0\|_{\rm HS}^2
      \ge \exp(-C\epsilon)-C/\sqrt X .                           \tag{DF23}
\]
这里先用 \(\Phi\) 的每行标号在 \(S_0\) 可读，给 \(S_0\) 的亲和度平方至少为条件 KL 的负指数，最后再用 DF11。这个下端可以很小但与 \(u\) 无关。

固定小二幂比例 \(\tau>0\)，令 \(k=\tau L\le K/16\)，把碰到 \(S_0\) 的 \(k\) 立方按格点编号模八分成 \(g=8^4\) 色。碰到的立方共有 \(\le C\tau^{-3}\) 个。每色以本色所选立方的并为初始集，构造独立的 DF21 算子 \(R_j\)。取基本图的边为相邻（含对角）室，度 \(\Delta\le80\)，取 \(b=k/(4e\Delta)\)。在 DF22 的例外之外，增长只触及本色各立方向外扩 \(k\) 个室的邻域，同色扩盒互不接触。对任一 \(s\le b\)，条件投影的亏损由各扩盒的亏损之和控制。原因是给外面后 \(q\) 在它们内部为乘积，故全部扩盒给出的投影就是可交换的乘积，再用投影包含。RT19–20 及 OV10 给
\[
 \begin{split}
  \sum_{j=1}^g E\|(1-P_{B_b^{(j)}})U\|_{\rm HS}^2
      &\le C[\tau\epsilon+\tau^{-3}/X + L^4\,4^{-k}],\\
  \sum_{j=1}^g\|(1-R_j)U\|_{\rm HS}^2
      &\le C[\tau\epsilon+\tau^{-3}/X + L^4\,4^{-k}].              \tag{DF24}
 \end{split}
\]
也可不用 OV10。一个扩盒边长至多 \(3k\)，用错开该盒的两墙预测 \(I\)，按 OV8–9 错率 \(O(1/X)\)，再用 QO18 与 LS5 给每扩盒 \(C[(k/L)^4\epsilon+1/X]\)。大盒总 KL 未按增长的步数反复使用。式中的 \(L\) 与第 156 轮长圆参数无关。

依序令 \(V_j=R_j V_{j-1}\)。所有步骤收缩且保正，\(V_g\) 的各列非负。把 \(R\) 向左移到 \(U\)，由 DF24 及 \(\|V_j\|_{\rm HS}\le1\)，
\[
 \langle U,V_g\rangle_{\rm HS}
 \ge e^{-C\epsilon}-C\{X^{-1/2}+
                 [\tau\epsilon+\tau^{-3}/X+L^4\,4^{-k}]^{1/2}\}. \tag{DF25}
\]
固定足够小的 \(\tau\) 后令 \(X\to\infty\)，保住固定正量。对 \(i\in A_0\) 起始 \(a_i(V_0)=0\)，其余 \(i\) 至少有一次在 \(B_0^{(j)}\) 内，因而 DF21 的初始项最终全部被清零。按 \(i\) 作欧氏三角，
\[
       \left(\sum_i a_i(V_g)^2\right)^{1/2}\le g/b .
\]
最后乘 \(\Pi\)。它保正、固定 \(U\) 且与 \(H_D\) 交换。故
\[
 \boxed{\quad V=\Pi V_g,\quad
       \langle U,V\rangle_{\rm HS}\ge c,\quad
       \operatorname{Tr}(V^*H_D V)\le C(D/u)^2,\quad
       \Big\|\sum_j V_{\cdot j}\Big\|\le1 .\quad}                  \tag{DF26}
\]
最后一项来自 \(U\) 各列和为 \(\sqrt p\)。每列范数也没有增加。用 DF26 的列作 DF15–18，便得到对 \(H_D/a_D\) 的独立正核证明。矩阵 \(U\) 到 \(V\) 的变换**不依赖列号，且无符号相消**。内部任一步可以是整片许多坐标的精确条件重抽，并未证明这些步在生产尺寸上的计算效率。

### 7.3　单边与同时覆盖的版本

若只想用单边，改用边长在 \([2R_0,4R_0]\) 之间的第 \(m\) 层格室作基本单元。在每个 \(D\) 室内沿四轴各自等分，余数按预置顺序摊入，分法在每个 \(D\) 室重复。基本图仍只连触面、触棱或触角的室。沿用前节 \(K,k\) 所指的物理大盒和小盒，DF22 中的 \(k\) 步改为 \(\lfloor kDd_m/(8R_0)\rfloor\)，以使可达距离不超 \(kD\)。例外项相应改为 \(C(ud_m/R_0)^4\) 乘一个随 \(kDd_m/R_0\) 指数衰减的量。置 \(H_c\) 为这些基本单元的亏投影之和，得
\[
  \operatorname{Tr} V^*H_c V\le C(R_0/(ud_m))^2,\qquad
                     H_e\preceq C R_0^4 H_c .                    \tag{DF27}
\]
后一式只用了同一基本单元内每根边的亏投影均不超过整单元投影。DF27 对单边给出 DF1 的同一幂。两个正核构造可以不同。若要**同一批**不交方向同时给两种尺度的界，使用 DF12–18。不能把分别存在的两个子空间取交后假定还剩同阶维数。

## 8　其它检验、边界与复算

* [LS](math_tools/handoffs/2026-12-15/physical-cost157/README.md) 证明同一 \(H_D/a_D+H_e/a_e\) 的前 \(M\) 根截断对数平均有界。因而固定大窗中至少有 \(cX\) 个方向，窗宽任意慢地放大时至少有 \((1-o(1))X\) 个。这也给一次往返重复任意固定倍扩散时长时的 \(cX\) 返回下端。
* [OV](math_tools/handoffs/2026-12-15/physical-overlap157/README.md) 保留全部粗格平移，用 DF4 处理窄走廊。OV1–3、23–33 允许预置的错位和混合尺寸。OV4–7 核对 RT5–20，给对齐胞一个独立的熵证明。DF8 中已将 \(\lambda_m\) 和 \(\delta_m\) 分开。
* [ND](math_tools/handoffs/2026-12-15/physical-needle157/README.md) 独立处理低温端。用真实局部平衡试验和几何停止，ND25g 将热秩与曲率两项合成同一物理层的一个概率 \(1/[1+X_n(e^{2J_n}-1)]\)。ND25h 的两个极限性质仍需证明。不能由单层实测或 DF18 代付。

**本轮排除的捷径。** 在 RT 的条件内，若试图用仅仅 \(\epsilon=O(1)\) 的每扫 KL 允许所有原号在远小于扩散时间的局部相容重抽下消失，LS、OV 和 DF26 已不允许。DF18 还排除只用 \(p\) 下总质量趋零的罕见集合，来承载全部必要慢方向。没有证明在真实作用中这样的慢集合不存在，没有使辅助更新的近零能级等于原 Gauss 热根。DF20 中不能用一个未校正的普通抽样均值直接代算子范数。

**物理对照。** DF4、DF21 和 DF15–17 是一般算子结论。紧致 \(U(1)\) 的绕向与三色 Maxwell 的纵向非零模不由这些结论排掉。\(E=2\pi/x_{\rm long}\) 在 \(x_{\rm long}=Y\) 时给 \(YE=2\pi\)，固定 \(Y\) 先送 \(x_{\rm long}\to\infty\) 则给零。RT16 的单连通修补在相应群上也须另查。四维 Banks–Zaks 和热边界 \(\mathcal N=4\) 共形长波，及 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界慢化，均可能让局部更新的回程偏大。未对它们使用统一快混合或刚度下降假设。这里未证原单尺度 32 的初值、低温费用、原 Wilson 正隙或任一指定相的无条件回传。

**复算。** 运行 [check.py](math_tools/handoffs/2026-12-15/physical-diffusion157/check.py)，需要 NumPy 和 SciPy。非交换局部投影 27 组、平顶与正弦窗 4 档，另有 36 组增长律、18 组两阶段合成、576 个标号子集、79 组杀死过程比较。有限状态增长的终分布与占用由上三角分块矩阵指数独立给出，逐矩阵检查 DF21 及误差平方和。故意加入非局部耦合后 6 组远处交换全失效。均为有限矩阵浮点复核，非原格生产及形式化证明。各独立稿另有复算入口。

沿 项目阶段登记 和各页所链原稿，2026-12-16 的来源命令输出 SHA256 为 `8ef6f2b47f424888138599ad787554ddbdbd003974e5d598310d104d12291bd6`，无新增外部输入。原冻结库和七份快照未变。
