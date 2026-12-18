# 第 162 轮　同长短圆的单片与八段试验、单圆变分上端及原 Wilson 近邻配对下界

2026-12-17，式号 TD。四维基本表示 \(SU(2)\)，单面 Wilson，概率 Haar。接 [SM40–49](../physical-seam161/README.md)、[B3、B11](../physical-bands140/README.md)、[DX6、DX33–40](../physical-defect159/README.md)。以下把实际作用的结果和仍须验证的上端分开。

* **八段同号。** 每只普通短圆取四张等距空间片，给每一对相邻片报一个号。两圆八段都报同一个号时，只留每只圆的第一、第三片，抹掉具体号，检验交换两张第三片是否改变这份子概率律。三项代价加上一道分母下端，在原表上**等价**于全尾 \(X_nJ_n=O(1)\)。三项代价合计趋零，在所列上游前提下等价于全尾 \(X_nJ_n=O(1),\, b_n\to0\)。另给不必每项趋零的首根上端，以及同表标记分支的单尺度 \(32\) 充分条件。见 TD1–21。
* **可以免去所有完整条件重抽。** 已有两只普通短圆独立平衡起点时，固定一份报号函数，TD25–33 给出有界的单次上界估计量。除此起点只用原边、局部权比、单边抽取和有限次整扫。给出加性误差和扫数的显式上界。最坏扫数仍指数大。对只在证明中使用的各窗独立平衡版本，TD34 给出在高热秩时本条未经变换的分段路所需窗数的同阶下界。
* **原 Wilson 作用上的削枝。** TD35–49b 证明，任一固定 \(0<\alpha<1/8\)，交换片与相隔 \(1\le r\le\beta^\alpha\) 格的片，各自只读规不变磁场，已足以用指数小的误率认出配对。故若有符号分部漏掉其中任一层，哪怕系数读遍全场也消不掉该信号。在未分段的正反混合律上，即使任意选边和任意长程读场，只要每步改动的试验区数够少，仍要指数多步。对任意保留四片的耦合，包括 TD25 的变权路，还得到每一侧每一层都须改掉正比例磁场读数的必要条件。此处保留了**任意**报号后的筛选。
* **直接处理 SM41。** TD54–62 将 \(\Xi\) 有界等价地改成**单片**报号的三项试验加分母下端。对这条路，筛选只看两张已保留的左片，中间扫连报号都不用算，完整条件重抽也已消去。原四维上沿 L1 的整套前提，\(\Xi_n^*\to0\) 与全尾 \(X_nJ_n=O(1),\,b_n\to0\) 等价。[R20–23](../physical-rate118/README.md) 的变体给出严格逐点正的全正时半群，热费用及八段版三项代价全趋零，\(\Xi\) 却发散，见 TD50–53。这是单截面对照，缺四维换轴。
* **一只普通圆加一份已知辅助表。** TD67–73 直接读有限秩试投影与原对径根密度的内积，给全尾热费用的等价判据。TD74–76 同时给实际有限格标记热和及最大根的精确变分式，两式共用同一首根分母。TD77–82 可用确定变换消去全部内窗。预给高秩良好试投影后达到 \(1/m\) 的加性精度只需 \(O(m)\) 份普通起点。构造试投影与变换的费用另计，显式的全维保障仍很昂贵。
* **单尺度 \(32\) 的必要改动。** TD83–89 在原作用下排除任意辅助表配一条始终漏掉某近邻层的路。对 TD74 的平移上端，若每条正路都在至少一层少改动，哪怕最优试核也给 \(L_{\rm var}\ge1-o(1)\)，过不了 \(1/2\) 门槛。这限制的是一类证明方法。本文没有证明原历史的全尾上端、有限纵长门槛或共同正隙。

## 1　原限、共同分母与读法

保留 [原表和逐相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)、[第 107 轮 §1](../../2026-12-14/physical-mark107/README.md) 和 [SM §1](../physical-seam161/README.md) 的同一历史。\(u_n=2^nu_0\)。固定有限物理前缀、形状、整步及所需精度，在充分晚的同史参考外盒上按原轨道加细，再扩参考外盒作共同提取，记 \({\rm orig}\)。最后才送物理层 \(n\) 增长。辅助函数和有限运算可随实际格选择。原格用 \(4\mid k\) 步逼近 \(u_n\)，空间 \((4k,8k,32k)\)，空间格点数 \(V=1024k^3\)，\(\beta\asymp\log k\)。不改裸点、全部 Gauss 空间、电扇区、整数平移及重数。每当换轴，都恢复同一全无限四体积减法。单尺度 \(32\) 仅在 §4.2 指定的另一组形状及限序下使用。

原一步 \(T\) 对称正半定，含点规平均和两端各半磁权。\(Z_j=\operatorname{Tr}T^j\)。令 \(p_l=(\lambda_l(T)/\lambda_1(T))^k\)，\(p_1=1,\ K(t)=\sum_l p_l^t\)。取报号数 \(m\ge1\)。定义
\[
 \begin{aligned}
 X&=K(1)^2/K(2),\qquad J=\tfrac12\log[K(1)K(32)]-\log K(33/2),\\
 U&=(m/Z_k)^{1/4}T^{k/4},\qquad B=U^2,\qquad \operatorname{Tr}B^2=m,\\
 w_l&=m p_l/K(1),\qquad q=\operatorname{Tr}B^4/m=m/X,\\
 c&=\log[K(1)/K(2)]=\log\frac{\|B\|_{\rm op}^2}{q},\qquad
 V_0=\frac{\|B^3-qB\|_2^2}{q^3}.
 \end{aligned}                                                     \tag{TD1}
\]
核二范指 Hilbert–Schmidt 范数，算子幂均指复合。\(\{w_l\}\) 是 \(B^2\) 的谱，故 \(V_0\) 正好是 [SM42](../physical-seam161/README.md) 的费用，\(B/\sqrt m\) 是对径片联合密度的逐点平方根。两根相除始终用这只圆和这一个 \(q\)。

每只普通圆依次取 \((x,y,z,t)\) 四张片，时刻为 \(0,k/4,k/2,3k/4\)。取一个对称、可测、两片分别规不变的函数 \(a(x,y)\in\{1,\ldots,m\}\)，四段报号 \(a_1,\dots,a_4\) 来自四对循环相邻片。令
\[
 \begin{gathered}
 E_i=\{a_1=\cdots=a_4=i\},\qquad q_i=m\Pr(E_i),\quad q_*=\max_i q_i,\\
 \delta=m-\sum_i q_i,\qquad A=\sum_i(q_i-1)^2,\\
 n_{ij}=m\Pr(a_1=a_2=i,\ a_3=a_4=j)\quad(i\ne j),\\
 \eta=\sum_{i\ne j}n_{ij},\qquad
 \zeta=m\Pr(a_1\ne a_2,\ a_3\ne a_4).
 \end{gathered}                                                     \tag{TD2}
\]
\(\eta+\zeta\le\delta\)。两只普通圆独立，记整场联合概率为 \(\mu\)，令
\[
 e=\sum_i{\bf1}_{E_i}^{(1)}{\bf1}_{E_i}^{(2)},\qquad
 z_0=E_\mu e=m^{-2}\sum_iq_i^2=\frac{m-2\delta+A}{m^2}.
\]
在四张片 \({\cal B}=(x_1,z_1,x_2,z_2)\) 上取 \(e\mu\) 的边缘 \(P\)，\(S\) 只交换 \(z_1,z_2\)。用同一字母表示对整场的交换，未列的边原地不动。记 \(P'=S_*P\)，此处保留的是面向计算的**子概率**。定义
\[
 \begin{aligned}
 D&=z_0-\int\sqrt{PP'}=\tfrac12\int(\sqrt P-\sqrt{P'})^2,\qquad
 W=m(z_0-D),\\
 {\cal E}&=\delta+A+m^2D,\qquad
 {\cal C}={\cal E}+\frac1W .
 \end{aligned}                                                      \tag{TD3}
\]
用任一共同支配测度，\(W=0\) 时最后一项为无穷。\(e\) 只给一位，不提供具体号。若在两圆八段同号时再除以 \(z_0\)，则 \(D/z_0\) 才是归一试验的亏量。TD3 不需要这次除法。

记 \(C_n^\circ=\limsup_{\rm orig}\inf_{m,a}{\cal C}\)，\(E_n^\circ=\limsup_{\rm orig}\inf_{m,a}{\cal E}\)。上下端都在**同一有限格**先选一份 \(m,a\)，后作所列整笔计算。则
\[
 \boxed{\begin{aligned}
 \sup_{n\gg1} C_n^\circ<\infty
    &\ \Longleftrightarrow\ X_nJ_n=O(1),\\
 E_n^\circ\longrightarrow0
    &\ \Longleftrightarrow\ X_nJ_n=O(1),\quad b_n\longrightarrow0 .
 \end{aligned}}                                                      \tag{TD4}
\]
\(b_n=u_n^4P_{\rm press}(\infty,u_n,u_n,u_n)\) 为单位立方首指数。第一行反向用 B11 所列的原热表和真实短步输入。第二行反向另用 [L1](../physical-scaling115/CLOSE.md) 所列全部上游条件。由该页及原相接口，第二行任一侧也给严格有限初值和 \(\inf_\xi\Delta_\xi>0\)。只用正向时，任意一组满足上端的试验均够。各个 \(n\) 可以用不同号，不能按不同的费用项各自挑号。

## 2　为什么能抹掉号

将四分之一核按号遮住，
\[
 H_i(x,y)=U(x,y){\bf1}_{a(x,y)=i},\quad J_i=H_i^2,\quad
 C=\sum_iJ_i,\quad R=B-C=\sum_{i\ne j}H_i H_j .
\]
\(H_i\) 自伴，未用其半正定性。\(J_i\) 半正定，以上核均逐点非负，\(R\) 也自伴。直接沿四段积分，
\[
 \|J_i\|_2^2=q_i,\quad \operatorname{Tr}J_iJ_j=n_{ij}\ (i\ne j),\quad
 \|R\|_2^2=\zeta,\quad
 2\langle C,R\rangle=\delta-\eta-\zeta .
                                                                    \tag{TD5}
\]
在 \(E_i\) 上保留 \((x,z)\)，所得密度为 \(J_i(x,z)^2/m\)，这里平方逐点。于是
\[
 m^2 P=\sum_i [J_i(x_1,z_1)J_i(x_2,z_2)]^2,\qquad
 m^2\!\int\sqrt{PP'}\ \in\
 \left[\sum_i\operatorname{Tr}J_i^4,\,
        \sum_{i,j}\operatorname{Tr}J_iJ_jJ_iJ_j\right].             \tag{TD6}
\]
下端用两个非负向量的内积不超过模的积，上端把模各换成一范。四条边沿交换后的循环相乘。上端又不超过 \(\operatorname{Tr}B^4\)，因为展开 \(B=C+R\) 后保留的只是有标号的一部分非负项，未重复。对 \(i\ne j\)，
\[
 \operatorname{Tr}J_iJ_jJ_iJ_j
 =\operatorname{Tr}(J_i^{1/2}J_jJ_i^{1/2})^2\le n_{ij}^2 .
\]
特别
\[
 \boxed{\quad W\le q,\qquad
 m^2 D\le D_\Sigma:=\sum_i(q_i^2-\operatorname{Tr}J_i^4)
 \le m^2D+\sum_{i\ne j}n_{ij}^2\le m^2D+q_*\eta .\quad}           \tag{TD7}
\]
若给出具体号并逐号比较，恰得 \(D_\Sigma/m^2\)。TD7 控制擦号带来的损失，未将不同号的真条件律提前合并成一条桥。

### 2.1　统一的谱费用上端

记 \(N_{ii}=0,\ N_{ij}=\sqrt{n_{ij}}\ (i\ne j)\)。可先取 \(s=\sqrt\zeta\)，也可用 §4.1 较小的 \(s\)。令
\[
 L=\lambda_{\max}\!\left[\operatorname{diag}(\sqrt{q_i})+N\right]+s
 \le \sqrt{q_*}+\sqrt\eta+s,\qquad
 G=[J_i^{1/2}J_j^{1/2}]_{ij},\qquad G_0=\bigoplus_iJ_i .
\]
\(G\) 是行算子 \((J_1^{1/2},\ldots,J_m^{1/2})\) 的 Gram 算子，非零谱与 \(C\) 一致。各非对角块的二范为 \(N_{ij}\)，故 \(\|G-G_0\|_2^2=\eta\)，对直和向量按各分量的模作二次型比较，得
\[
 \|B\|_{\rm op}\le L,\qquad
 0\le c\le \log(L^2/W).                                          \tag{TD8}
\]
这里 \(s\) 是 \(\|R\|_{\rm op}\) 的任一上端，以下二范仍用 \(\sqrt\zeta\)。

对 \(J_i\) 的根 \(\theta\)，有 \(0\le\theta^2\le q_i\)。把 \(\theta^2-1\) 分为 \(\theta^2-q_i\) 与 \(q_i-1\)，对 \(\theta^2(\theta^2-1)^2\) 求和得
\[
 \|G_0^3-G_0\|_2^2\le 2q_*(A+D_\Sigma).
\]
在范数 \(\le L\) 的算子上，多项式 \(Y^3-Y\) 的二范差至多 \((1+3L^2)\) 倍原差。由 \(G_0\) 到 \(G\)，再用 \(G\) 与 \(C\) 的共同非零谱，由 \(C\) 到 \(B\)，得到
\[
 \boxed{\quad
 V_0 \le
 \frac{\left[\sqrt{2q_*(A+D_\Sigma)}
       +(1+3L^2)(\sqrt\eta+\sqrt\zeta)\right]^2}{W^3}.
 \quad}                                                           \tag{TD9}
\]
最后用了 \(\min_v\|B^3-vB\|_2^2=\|B^3-qB\|_2^2\)。依 [SM48](../physical-seam161/README.md)，
\[
 2XJ\le(31/2)^2(1+\sqrt{V_0})^{29}V_0 .                          \tag{TD10}
\]
具体地，按 \(w_l/m\) 取概率，\(Y=w_l/q\) 均值一，方差 \(V_0/X\)。只留一份最大值给 \(Y_{\max}(Y_{\max}-1)^2\le V_0\)。于是对 \(Y^{31/2}\) 用导数上端和 \(E Y^{31/2}\ge1\)，由其相对方差等于 \(e^{2J}-1\) 即得。TD7–10 在有限格成立，不依赖普通 S1。

若 \({\cal C}=O(1)\)，有 \(q_*\le1+\sqrt A\)，于是 \(V_0=O(1)\)。还可以回收号数的**加性精度**
\[
                  q=1+O(1/m),\qquad X=m+O(1).                    \tag{TD11}
\]
确实 \(\operatorname{Tr}G_0^4=\sum_i q_i^2-D_\Sigma=m+O(1)\)。在 \(G_0\) 加非对角块时四次迹的一次项为零，其余各项取两份差的二范，得 \(\operatorname{Tr}C^4=m+O(1)\)。在 \(C\) 加 \(R\) 时一次项中 \(\langle C^3,R\rangle=\langle C,R\rangle+\langle C^3-C,R\rangle=O(1)\)，第二项用 TD9 前两步。故 \(\operatorname{Tr}B^4=m+O(1)\)。用 \(q\ge W\) 得 TD11 第二式。若没有 \(W\) 的下端，取 \(m=1\) 恒号，则 \({\cal E}=1-1/X\le1\)，任何高热秩都会被放过。

若只要求 \({\cal E}\to0\)，由 \(W=1+(A-2\delta-m^2D)/m\) 得 \(W\to1\)，同时 \(L\le1+o(1)\)。TD8 给 \(c\to0\)。一般地取
\[
 {\cal U}_n=\limsup_{\rm orig}\log(L^2/W)
\]
用与 TD9 同一批试验。若全尾 \(\limsup_{\rm orig}{\cal C}\) 一致有界且 \({\cal U}_n\to0\)，由 \(0\le 2J\le\log[K(1)/K(32)]\le31c\) 和 [SM24–25 所引的换轴、逐根与压强估计](../../2026-12-14/physical-affinex103/FLAT.md)，在充分晚各层有
\[
             X_nJ_n=O(1),\qquad b_{n+5}\le C{\cal U}_n\to0 .       \tag{TD12}
\]
这里先在同一张实表上得 \(a_n(4,8,32)=O(1)\)，再用相应的小量上端。没有用一条高秩列替代整个后尾。

## 3　必要方向与有限秩的恢复

假定全尾 \(X_nJ_n=O(1)\)。这给普通 S1。具体地沿 TD10 的记号取 \(p=31/2,\ M=EY^p\)，插值 \(EY^p\le(EY^{2p})^{(p-1)/(2p-1)}\) 给 \(1\le M\le e^{2(p-1)J}\)。由 \(|z-1|\le|z^p-1|\) 于 \(z\ge0\)，取 \(z=Y/M^{1/p}\)，得 \(V_0=X\operatorname{Var}Y\le X M^{2/p}(e^{2J}-1)=O(1)\)。沿 \(X_n\to\infty\) 的列用 [B1–3、B11 及 §5.1 首两式](../physical-bands140/README.md)。号函数正是四分之一圆的两端函数。\(m=X+O(1)\)，且
\[
 \Pr\{\text{四号不齐}\}=O(1/X),\qquad
 \sum_i(m\Pr(a_1=i)-1)^2=O(1).
\]
将 \(a_1=i\) 收到 \(E_i\)，各项损失乘 \(m\) 后的一范为 \(\delta=O(1)\)。故 \(A=O(1)\)。B1 的四分之一核与本页 \(U\) 只差倍率 \((m/X)^{1/4}=1+O(1/X)\)，改动后的 Hilbert–Schmidt 平方误差仍有界。由该节的好号秩一投影 \(P_i\)，坏号取零，有
\[
 \sum_i\|H_i-P_i\|_2^2=O(1),\qquad \sum_i\|J_i-P_i\|_2^2=O(1).       \tag{TD13}
\]
后式用 \(\|H_i\|_{\rm op}\le\|U\|_{\rm op}=O(1)\)。由 \(q_i-\|J_i\|_{\rm op}^2\le\|J_i-P_i\|_2^2\) 得 \(D_\Sigma\le2q_*\sum_i\|J_i-P_i\|_2^2=O(1)\)。于是 \(W=1+O(1/m)\)。若 \(X_n\) 沿列有界，直接用 \(m=1\) 恒号，\(W=1/X\)。若 TD4 首行反向失败，沿失败列再分这两种即矛盾。这里使用 B11 的存在性，未要求实现它的迭代算法或提供后验采样器。

再假定 \(b_n\to0\)，按 L1 得某个固定整数 \(h\ge1\) 使 \(K_n(t)\to h\) 于各固定 \(t>0\)。仅需 \(t=1/2,1\)。由
\(\sum_l(\sqrt{p_l}-p_l)=o(1)\)，在 \(p_l\le1/2\) 的部分 \(\sum\sqrt{p_l}=o(1)\)，其余最终有 \(h\) 份且趋一。取 \(m=h\)，\(U\) 到秩 \(h\) 谱投影 \(P_0\) 的二范为 \(o(1)\)。此处及下文的趋零均按先后限。

**固定秩投影的正性。** 取 \(P_0\) 的实正交基写成向量 \(f(x)\)，令 \(u=f/|f|\) 并用 \(|f(x)|^2dx\) 推到单位球面得 \(\nu\)。零行任填。则
\[
 \int uu^T\,d\nu=I_h,\qquad
 \iint(u\cdot v)_-^2\,d\nu(u)d\nu(v)\le\|U-P_0\|_2^2=o(1).
\]
质量固定，任一弱聚点的支撑中两点内积非负。对聚点仍记 \(\nu\)，置 \(b(u)=\int u\cdot v\,d\nu(v)\ge\int (u\cdot v)^2\,d\nu(v)=1\)。展开即得
\[
 \tfrac12\iint(u\cdot v)b(u)b(v)
     |u/b(u)-v/b(v)|^2\,d\nu(u)d\nu(v)=h-h=0 .                     \tag{TD14}
\]
故不同支撑点正交，必为一组正交基且各质量一。沿该子列按最近基向量分 \(h\) 类 \(C_i\)，有
\(g_i=|f|{\bf1}_{C_i}/\||f|{\bf1}_{C_i}\|_2\)，\(P_0\) 到 \(\sum_i g_i\otimes g_i\) 的二范趋零。确实把单位向量换成所属基向量的加权平方误差趋零，各类质量趋一。各函数可取规不变，因非零谱都在 Gauss 空间。两端同类时报该类，否则任意对称处理。由遮罩收缩，\(H_i\to g_i\otimes g_i\) 于二范，\(h\) 固定，故每个 \(q_i\to1,\ D_\Sigma\to0\)，\({\cal E}\to0\)。任一失败子列都可如此再提取，故 TD4 得证。在此处可用与每个有限前缀对应的最优误差上确界取慢对角，不需跨格识别任何向量。

## 4　首根和单尺度 \(32\)

### 4.1　允许错号不消失

令 \(F=\{a_1\ne a_2,\ a_3\ne a_4\}\)。在 \(F\) 留 \((x,z)\)，密度是 \(R(x,z)^2/m\)。两只独立短圆均在 \(F\) 时，保留 \({\cal B}\) 的子概率律记为 \(P_F\)。于是
\[
 \|R\|_{\rm op}^4\le\operatorname{Tr}R^4
     =m^2\!\int\sqrt{P_F(S_*P_F)}
     \ \le m^2 E_\mu[{\bf1}_{F}^{(1)}{\bf1}_{F}^{(2)} f({\cal B})] .
                                                                    \tag{TD15}
\]
末端任取正函数 \(f\) 满足 \(f(f\circ S)=1\)，对称平均后用算术几何平均。故 TD8 的 \(s\) 可取右端的四次根，特别 \(f=1\) 给 \(\sqrt\zeta\)。取有限分箱后对配对格用质量比的平方根可得分箱亲和度上端，零格取逼近。这里任一预给函数都给上端，和 TD3 所需的另一侧估计方向相反。\(N\) 可保留全矩阵，也可用 \(\|N\|_{\rm op}\le\|N\|_2=\sqrt\eta\)。若 \({\cal C}=O(1)\)，\(m\to\infty\) 的那一段只须
\[
       (q_*-1)_++\|N\|_{\rm op}+s\to0                              \tag{TD16}
\]
便有 \(c\to0\)。允许固定量的 \(\eta,\zeta\) 分散到不同方向。要用 TD12，所有其余层仍须检查同一上端，包括 \(m\) 有界的层。

单个固定物理层也可用 [W5](../physical-weak116/README.md) 原有的两行。写 \(p=\|B\|_{\rm op}^2/m\)，则 \(A_{\rm th}=K(1)=1/p,\ D_{\rm th}=K(1)-K(2)=(p-q/m)/p^2\)，
\[
 A_{\rm th}^j D_{\rm th}
    \le m^{j+1}(L^2-W)/W^{j+2}\qquad (j=8,2).                    \tag{TD17}
\]
右侧原上极限若分别不超过 \(2^{-53}\) 或 \(2^{-69}\)，沿 W5 相应整套输入已足够。此处和以下纵标记检验是两条不同的门槛。

### 4.2　标记和首根同除，热重数不乘进最大根

对目标空间取纵轴整格平移群，对参考空间取三轴整格平移群，\(\Pi\) 为群平均的正交补。额外要求每个号函数在所选群同时平移两片时不变，于是 \(J_i\) 与 \(\Pi\) 对易。若 \(q_i>0\)，\(J_i\) 的最高根可在不变子空间中取到。对最高单位向量先取绝对值，因核非负 Rayleigh 商不减，再作群平均，非负非零的向量不会被消掉。置
\[
 d_i=q_i^2-\operatorname{Tr}J_i^4,\qquad
 u_i=\begin{cases}\min(q_i,d_i/q_i),&q_i>0,\\0,&q_i=0.\end{cases}
\]
只须 \(u_i\) 的上端。可在 TD3 将 \(e\) 换成单号 \(i\) 的事件，此时 \(m^2D=d_i\)。也可统一使用 TD7 右端上界代替每个 \(d_i\)。有
\[
 \operatorname{Tr}\Pi J_i^2
 \le q_i-\|J_i\|_{\rm op}^2\le u_i,\qquad
 \sum_i u_i\le 2D_\Sigma+2A .                                    \tag{TD18}
\]
第一行末步由 \(\operatorname{Tr}J_i^4\le\|J_i\|_{\rm op}^2 q_i\)。最后将 \(q_i<1/2\) 的号按 \(q_i\le2(1-q_i)^2\) 付，余者按 \(2d_i\) 付。

令 \(Q=\|T\Pi\|/\|T\|\)，
\[
 \boxed{\begin{aligned}
 \operatorname{Tr}\Pi(T/\|T\|)^k
   &\le\frac{(\sqrt{\sum_i u_i+\eta}+\sqrt\zeta)^2}{W}
         =:M_{\rm test},\\
 Q^k&\le
 \frac{\big(\lambda_{\max}[\operatorname{diag}(\sqrt{u_i})+N]+s\big)^2}{W}
         =:L_{\rm test}.
 \end{aligned}}                                                     \tag{TD19}
\]
两式真分母均为 \(\|B\|_{\rm op}^2\ge q\ge W\)。第一式按 \(\|B\Pi\|_2\le\|C\Pi\|_2+\sqrt\zeta\)，交叉项 \(\operatorname{Tr}\Pi J_iJ_j=\|\Pi J_i^{1/2}J_j^{1/2}\|_2^2\le n_{ij}\)。第二式将 TD8 的块比较压到 \(\Pi\) 上。第一式需总和，第二式只需最大谱值。例如 \(m\) 个彼此不交的块，若每块各有同样大小的次根平方，第二式没有额外的 \(m\) 倍。没有把第一式改成只留某个标记。

严格沿 [FI34–35](../physical-field129/README.md)、[TW32–33](../physical-twist151/README.md) 的同表标记分支、参考热和及有限纵长比较的全部前提。取
\[
 Z>0,\quad Y\ge7Z,\quad \rho=100/121,\quad a_*=2^{-256}(1-\rho)^{32},
 \quad t_0=Y\log 2/32 .
\]
两个空间各取 \(4\mid k,\ k a_{\rm tab}\to t_0\)，都读两只同长圆。参考盒 \((Y/6,Y/6,Z)\) 先给有限 \(F>0\) 使
\[
     \liminf_{\rm 同表}\liminf_{\rm orig} M_{\rm test}\le F .
                                                                    \tag{TD20}
\]
因 \(t_0<\rho Y/6\)，保留任意有限个固定标记副本再穷尽，TD20 支付参考热和。选整数 \(j\ge0,\ j+1>31\log(F/a_*)\)，固定有限 \(x\ge4\cdot6^jY\)。目标盒 \((x,Y,Z)\) 上有
\[
 \boxed{\quad
 \limsup_{\rm 同表}\limsup_{\rm orig}L_{\rm test}\le\tfrac12
 \ \Longrightarrow\ Y e_*(x,Y,Z)\ge32,\qquad
 m_G(Z)\ge\frac{\min(c_*,32\log2)}{6^jY}>0 .
 \quad}                                                            \tag{TD21}
\]
确实 \(Q^k\le L_{\rm test}\) 给每一份非零纵标记根同一个上端，按其时间指数开对数即得。这里 \(m_G,c_*\) 的对象及常数与 FI35 相同，不含全零动量支。TD19–21 既不先验要求 S1，也没有证明这两只盒的任何未测上端。

## 5　配对亏量的两种无完整条件重抽上端

以下在固定有限格。原格所有原边积 Haar 为底。只交换两圆时刻 \(k/2\) 的空间边，\({\cal S}\) 为两圆无量纲 Wilson 作用之和，含 \(\beta\)。令
\[
 \lambda=e^{-{\cal S}\circ S+{\cal S}},\quad
 h=e+\epsilon,\quad h'=h\circ S,\quad 0<\epsilon\le1,\quad
 a_0=E_\mu h=z_0+\epsilon .
\]
\(\lambda\) 只涉及交换片两侧的四组电面，两份磁权在和中原样抵消。记 \(P_\epsilon\) 为 \(h\mu\) 在 \({\cal B}\) 的边缘，\(P_\epsilon'=S_*P_\epsilon\)。以小正 \(\epsilon\) 保留同号外的所有场，不在不连通的筛选集里作分部。写
\[
 {\cal T}_\epsilon=\tfrac12\int
       \frac{(P_\epsilon-P_\epsilon')^2}{P_\epsilon+P_\epsilon'},
 \qquad
 \boxed{\quad D\le(\sqrt{{\cal T}_\epsilon}+\sqrt{2\epsilon})^2,
       \qquad {\cal T}_\epsilon\le2(D+\epsilon).\quad}            \tag{TD22}
\]
因为两份根密度的距离平方的一半在该三角判别量的 \(1/2\) 到 1 倍之间。各加质量 \(\epsilon\) 的改变在根密度二范至多 \(\sqrt\epsilon\)，且加完后的亲和度不减。还可用 \({\cal T}_0\le z_0-(z_0-D)^2/z_0\)，由 Cauchy 即得。\(m=1\) 恒号时 \({\cal T}_\epsilon=(1+\epsilon){\cal T}_0\)，故在有界 \(X\) 处小 \(\epsilon\) 仍保有正的分母下端。

### 5.1　逐边分部，先带符号相加

未保留的原边统记 \(H\)，含时间键。令 \(v\) 是这些边上的向量场，系数可读包括 \({\cal B}\) 在内的所有变量。在左不变正交基里写
\[
 D_v=\operatorname{div}_H v-\langle\nabla_H{\cal S},v\rangle,
 \quad g_v=\frac{h+D_v-\lambda(h'+D_v\circ S)}{h+\lambda h'},
 \quad {\cal J}(v)=E_\mu[h\,g_v^2].
\]
不对报号函数求导。每一根的 \(\nabla{\cal S}\) 只须六张真面。对光滑向量场有
\[
          \boxed{\quad \inf_v{\cal J}(v)={\cal T}_\epsilon .\quad}  \tag{TD23}
\]
确实 \(g_v\circ S=-g_v\)。把其平方的底律对称化为
\(\bar\nu=(h+\lambda h')\mu/2\)，质量 \(a_0\)。分部后 \(g_v\) 给定 \({\cal B}\) 的条件期望为 \((P_\epsilon-P_\epsilon')/(P_\epsilon+P_\epsilon')\)，投影平方给下端。为证等号，在 \(L^2(\bar\nu)\) 取反对称子空间。正交于全部 \(g_v-g_0\) 的反对称函数 \(f\) 满足
\(\int fD_v\,d\mu=0\)。密度光滑严格正，可将任一光滑向量场除以此密度，得到所有隐边方向弱导数为零。对每根作三球平移平均或平滑，知 \(f\) 只读 \({\cal B}\)。反向由分部立即成立。闭包正交补给 TD23。这个完备性论证与 [BA31 后](../physical-balance155/README.md) 的分部同源，当前给上端的是**任一** \(v\) 的残差。分母中两项按同一坐标读，不能把两臂分别归一再加。

一种离散读法取 \(\nu=\bar\nu/a_0\)，\(g=g_0\)，在固定 \({\cal B}\) 下令 \(K\) 是 \(\nu\) 的逐隐边随机扫描热浴算子。每个有限格密度有正上下端，完整一遍的固定更新序列有 Haar 小化，故
\[
 a_0\|K^l g\|_{L^2(\nu)}^2\downarrow {\cal T}_\epsilon .          \tag{TD24}
\]
\(K\) 与 \(S\) 对易，左侧可在 \(\mu\) 起点用权 \(h\) 和同一起点两条独立扫的末值乘积读。只要求有限 \(l\) 时也可用其它保持 \(\nu\) 且保留 \({\cal B}\) 的核给上端，未必有极限等号。§7 将证明这类固定混合律的短扫遇到原场障碍。

### 5.2　用中间改权代替固定混合律

在每只圆将交换片前后两个时间层的电面各列入 \({\cal D}\)，共 \(12V\) 面。令 \(E=\sum_{{\cal D}}(1-\Re\operatorname{tr}U_p/2)\)，\({\cal S}_0={\cal S}-\beta E={\cal S}_0\circ S\)。下面只以未归一密度比行走。两端可共同除以原两圆配分，实际不计算它。沿路固定 \({\cal B}\)，其余原边可全动。取五段连续路
\[
 \begin{array}{cl}
 1,2 &h\exp(-{\cal S}_0-bE),\qquad
             b:\ \beta\to1\ \text{按}\ \log b,\quad 1\to0\ \text{按}\ b,\\
 3 &h^{1-t}(h')^t\exp(-{\cal S}_0),\qquad t:\ 0\to1,\\
 4,5 &\text{前两段倒序并复合 } S .
 \end{array}                                                        \tag{TD25}
\]
取 \(\beta\ge2\)，每段等分 \(N_0\) 步，总数 \(N_*=5N_0\)。第 \(j\) 个节点的密度记为 \(\rho_j\)，从零编号。在第 \(j\) 个内点作任一对隐边条件律可逆的核 \(K_j\)，令 \(K_{N_*-j}=S K_j S\)。正路从 \(h\mu\) 出发，反路从 \(S_*(h\mu)\) 出发并逆行。完整联合路律 \(F_+,F_-\) 质量都为 \(a_0\)，反路倒序记录。设 \(\omega_j\) 是第 \(j\) 次内部更新后全场，\(\omega_0\) 是原场。则
\[
 U_*=\prod_{j=1}^{N_*}\frac{\rho_j(\omega_{j-1})}{\rho_{j-1}(\omega_{j-1})}
   =\frac{dF_-}{dF_+},\qquad
 {\cal J}_*=
 E_{\mu,\,{\rm 正扫}}\!\left[h(\omega_0)\tanh^2(\tfrac12\log U_*)\right]
 \ \ge\ {\cal T}_\epsilon .                                        \tag{TD26}
\]
对每个内点用详细平衡，条件归一分母相同，连乘望远镜即得。反路等于正路作 \(S\) 并倒序，故最后的平方在两路的平均及正路下期望相同。它是路律的三角判别量，限制到 \({\cal B}\) 后由条件期望收缩得到不等式。读数在 \([0,1+\epsilon]\)，起点取普通 \(\mu\) 再乘 \(h\)。中间只需算相邻权比。任何有限扫都给方向正确的上端，即使没有混合。

### 5.3　误差预算只按端片的真实权平均

先在证明中将每个 \(K_j\) 换成给定 \({\cal B}\) 后独立平衡，所得量记为 \({\cal J}_{\rm ind}\)。在一组固定端片上写 \(a=P_\epsilon,\ b'=P_\epsilon'\)，给定端片后的正反路概率密度写 \(f,g'\)。两条路仍须用各自的端片质量。由条件方差，
\[
 \begin{split}
 {\cal J}_{\rm ind}-{\cal T}_\epsilon
  &=\int_{\cal B}\frac{2a^2(b')^2}{(a+b')^2}
        \int\frac{(f-g')^2}{af+b'g'}\\
  &\le 4\int_{\cal B}\frac{ab'}{a+b'}(1-\mathcal A(f,g')),
 \qquad \mathcal A(f,g')=\int\sqrt{fg'} .
 \end{split}                                                       \tag{TD27}
\]
用 \((\sqrt f+\sqrt{g'})^2\le(af+b'g')(1/a+1/b')\)。当内窗独立时，条件亲和度是逐步亲和度之积，亏量不超过各步亏量和。长 \(T_0\) 的一段上，按 [DX34](../physical-defect159/README.md) 的根密度导数与 Cauchy，这个和至多 \(T_0\int I/(8N_0)\)，其中 \(I\) 为条件归一得分方差。

记第一侧在固定端片上对隐边积分的对数为 \(L_b\)，除以原两圆配分使 \(L_\beta=\log a\)。在强段
\[
 \int_1^\beta\!\operatorname{Var}_b(b E)\,d\log b
  =L_1-L_\beta+E_1 E-\beta E_\beta E\le L_1-L_\beta+24V .
\]
在 \(b\in[0,1]\) 上 \(\int\operatorname{Var}_b E\,db\le24V\)。中段对数得分的极差至多 \(2\ell\)，\(\ell=\log((1+\epsilon)/\epsilon)\)，对数配分的导数总增量给 \(\int I\le2\ell\)。第一侧用 \(ab'/(a+b')\le a\)，另一侧用 \(\le b'\)。由 [DX6](../physical-defect159/README.md) 对 \(12V\) 张普通电面和 Jensen，
\[
 \int a(L_1-L_\beta)
 \le a_0\log\frac{\int\exp(L_1)}{a_0}
 \le a_0[18V\log\beta+\ell].
                                                                    \tag{TD28}
\]
没有把固定端片当作已满足 DX6。合起来可取
\[
 0\le {\cal J}_{\rm ind}-{\cal T}_\epsilon
 \le \frac{a_0}{N_0}
 \left[(18V\log\beta+\ell+24V)\log\beta+24V+\ell\right].
                                                                    \tag{TD29}
\]

### 5.4　把独立内窗也撤去

下面是一个慢但显式的选择，对每个有限格和每组端片都适用。设隐边数为 \(d\)，固定端片后的内窗律为 \(\pi\)。各根的真条件密度相对 Haar 介于 \(D_0^{-1},D_0\)，其中
\[
                    D_0=e^{12\beta+\ell}.
\]
因为一根边涉及六张面，改接后仍各出现一次，筛选因子在 \([\epsilon,1+\epsilon]\)。给隐边选定按时间逐层的次序，层内任排。记单遍顺序热浴为 \(P_0\)，随机等概率选一根的热浴为 \(P_1\)。由以下比较有
\[
 \operatorname{gap}(P_1)\ \ge\
       d^{-2}\exp(-C_1\beta V-2\ell)D_0^{-2}=:\kappa .
                                                                    \tag{TD30}
\]
可取 \(C_1=1000\)。证法如下。两份独立 \(\pi\) 的场沿次序逐根交换值，每次同时保留互补场。任一中途，只有跨前缀与后缀的面能改变两场总权。这样的面至多在当前层和前后一层及时间回绕位置，固定住的端片不增层数。两份圆每个时间层起点共至多 \(12V\) 张正面，每张两份对数权和的振幅至多 \(4\beta\)，故原两场相对交换后两场的密度比至多 \(\exp(C_1\beta V+2\ell)\)。这一步允许报号函数读遍四张片。在交换后的独立积律下，用互补场的一根替换主场同一根，相对该根热浴的密度比至多 \(D_0^2\)。将 \(2\operatorname{Var}_\pi f\) 写成两份差平方，路径上 Cauchy 付 \(d\)，再由单边求和变成随机扫描付 \(d\)，即得 TD30。

按从左到右的核顺序取 \(K_j=P_0 P_1^l P_0^*\)，另一半用 \(S\) 的共轭。在自对称节点两种次序可等权混合。沿隐边的 \(S\) 为恒等。第一遍扫出的密度相对 Haar 至多 \(D_0^d\)，平衡密度至少 \(D_0^{-d}\)，后者由逐根给前缀的条件密度下端相乘得到。\(P_1\) 是投影的平均，正半定，故
\[
 \sup_{\cal B}\sup_{\rm 起场}
       {\rm TV}(K_j(\text{起场},\cdot),\pi)
       \le D_0^d e^{-\kappa l}.
                                                                    \tag{TD31}
\]
顺次替换每次更新，正路归一律的 TV 至多 \(N_*D_0^d e^{-\kappa l}\)。反路同样。两种算法使用的是同一个算式 TD26 中的相邻密度比，故只比正路上 \([0,1]\) 值的平方即可。给 \(\tau>0\)，令 \(B_0\) 为 TD29 的方括号，取
\[
 N_0\ge\max(1,2a_0 B_0/\tau),\qquad
 l\ge\kappa^{-1}\left[d\log D_0+\log_+(2a_0N_*/\tau)\right]
                                                                    \tag{TD32}
\]
再向上取整，就有
\[
 \boxed{\quad {\cal T}_\epsilon\le{\cal J}_*
          \le{\cal T}_\epsilon+\tau,\qquad
 D\le\widehat D:=(\sqrt{{\cal J}_*}+\sqrt{2\epsilon})^2 .\quad}    \tag{TD33}
\]
\(a_0\) 未知时可换成 \(1+\epsilon\)，或任何已证上端。每个单边步骤可用 Haar 提议，按涉及该边的六面权及报号因子除以上端接受，平均至多 \(D_0\) 次。没有完整条件抽取调用。该构造的慢项是 TD30，不声称在生产格可行。若只需要正确方向，任意更短的可逆扫均可，不必满足 TD32。

对于 TD4，可以直接将 \(D\) 换为 TD33 的 \(\widehat D\)，\(W\) 同时改用 \(m(z_0-\widehat D)\)，非正时将该试验的 \({\cal C}\) 置为无穷。允许有限的 \(\epsilon,\tau,N_0,l\) 也参加下确界。高秩时取 \(\epsilon,\tau=O(m^{-2})\) 即够。低秩时用 TD22 后恒号的估计。要让 \({\cal E}\) 趋零则取 \(\epsilon,\tau=o(m^{-2})\)。没有用有限样本的点值冒充 \({\cal J}_*\)。诸如 TD19 所需的单号估计可独立套用 TD33。

### 5.5　窗数与普通平衡起点分开计

在 \(m\asymp X\to\infty,\ \delta+A+m^2D=O(1)\) 的试验中，\(a_0\asymp1/m\)。取 \(\epsilon,\tau\asymp m^{-2}\)。先固定物理层和 \(m\) 再加细，TD32 可取 \(N_*=O(mV\log^2\beta)\)。对 TD25 **未变换的独立内窗乘积版本**，要 \({\cal J}_{\rm ind}=O(m^{-2})\)，只算第一段的窗数 \(N_1\)，也有
\[
                        N_1\ \gtrsim\ mV\log^2\beta .               \tag{TD34}
\]
这里只对从 \(\beta\) 降到 1 的原坐标单调清单证明，允许非等距。先按 \(a\) 的质量归一取典型端片。由 TD28 证明中的指数矩，除 \(a\) 质量比例 \(\le e^{-V\log\beta}\) 的端片外，\(L_1-L_\beta\le19V\log\beta+\ell\)。对这样的端片，在 \(\sqrt\beta\le b\le\beta\) 上
\[
 E_b E\le (L_1-L_\beta)/(b-1)=o(V).
\]
在四层电面各取偶子格的时间键，它们给其余边后相互独立，报号不读它们。每根的条件密度比于 \(\exp(b\,d_g\cdot g)\)，合力 \(d_g\) 来自六个单位四元数。合力长小于三时六张面价之和至少三，因而这样的键的条件期望数为 \(o(V)\)。其余键的 \(b\,d_g\cdot g\) 条件方差一致有正下端。确实令 \(y=b|d_g|\)，按三球一坐标密度 \(2\sqrt{1-z^2}/\pi\)，\(y(1-z)\) 的前两矩趋向形状 \(3/2\)、率一的 Gamma 矩。全方差给 \(L_b''\ge cV/b^2\)。按 [DX37–38](../physical-defect159/README.md) 的凸性，条件乘积亲和度至多
\[
 \exp[-cVN_1\log\cosh(\log\beta/(4N_1))].
\]
跨过 \(\sqrt\beta\) 的一步可将其低端抬至 \(\sqrt\beta\)，凸弦差只减不增。由 TD22，\(\int\sqrt{ab'}\ge a_0-O(m^{-2})\)。去掉非典型端片由 Cauchy 至多再损失 \(a_0 e^{-V\log\beta/2}\)。完整路径的亲和度为 \(\int\sqrt{ab'}\,\mathcal A(f,g')\)。要使全路的三角判别量为 \(O(m^{-2})\)，上述指数的绝对值至多 \(C/m\)。用 \(\log\cosh x\gtrsim\min(x,x^2)\) 即得 TD34。此下端未用于一般相关扫。

**只计独立普通圆。** 给定报号函数、窗口和扫数，不再按同一数据选号。设要判定的量处于 \(q_*=O(1),\ {\cal E}=O(1),\ {\cal J}_*=O(m^{-2})\) 的区域。可将 TD26 的 \(h\) 在**起点权**换成 \(e\) 并在期望上端加 \(\epsilon\)，内窗和权比不动。取 \(n\) 个独立普通圆，每对同号合格起点才跑一条独立正路，输出平方，余对给零。对称化两圆次序。记单对均值 \(b_0\) 及所有无序对的平均 \(\bar b\)，则
\[
 \operatorname{Var}\bar b
 \le\frac{2 b_0}{n(n-1)}+\frac{4q_* b_0}{mn}.
\]
无公共起点的两对独立。有一个公共起点时，给该起点后的条件均值不超过 \(q_*/m\)。于是 \(n\asymp m\) 即可把标准差压至 \(O(m^{-2})\)，期望跑 \(O(m)\) 条正路。单圆 \(\delta,\eta,\zeta\) 的常数精度也只需 \(O(m)\) 份。若 \(A\) 也未知，用碰撞频率估 \(z_0\)。单对的条件均值 \(\psi\) 在 \(E_i\) 上为 \(q_i/m\)，其余为零，故 \(E(\psi-1/m)^2\le(q_* A+\delta)/m^3\)。同样计重叠对，\(m^2\bar z_0\) 的方差至多
\[
       \frac{2m^4 z_0}{n(n-1)}+\frac{4m(q_* A+\delta)}n .
\]
取 \(n\asymp m^{3/2}\) 给 \(A=m^2z_0-m+2\delta\) 常数加性精度。可单独用前 \(O(m)\) 个起点算路。以上常数可依预给的误差和上端，未将学出证书、估计整个矩阵 \(N\)、核验分母余量或证明全尾量词的费用并入。

## 6　原作用的短距结论，只读两张片内各自的磁场

本节不假设 S1、低温、报号、全格混合或指定相。只用普通四维 \(SU(2)\) Wilson 原格、\(\beta\asymp\log k\)、[DX6 的定面集矩](../physical-defect159/README.md)，并给出所用的局部分部估计。时间原点暂移到将交换的片。下面的磁场试量只在一张片内搬运，不读取任何时间键。

**命题。** 任取 \(0<\alpha<1/8\)，固定 \(0<\nu<1\) 使 \(\alpha(4+\nu)<1/2\)。对所有充分细的原格和任一整数 \(1\le r\le\beta^\alpha\)，置 \(s=\max(r,s_0)\)，其中 \(s_0\) 为足够大的固定正整数，取
\[
      R_s=\lceil s^{1+\nu}\rceil,\qquad
      N_s\asymp V/R_s^3 .                                        \tag{TD35}
\]
存在 \(N_s\) 组互不相碰的局部读数 \(F_b\in[-4,4]\)，只读两圆时刻 \(0,r\) 的空间边，分别对每张片的点规变不变，交换两张零片使每项翻号。对某些只依 \(\alpha,\nu\) 的常数 \(c_0,c_1>0\) 有
\[
 \boxed{\qquad
   \mu\!\left\{\sum_b F_b\le c_0N_s\right\}\le C e^{-c_1N_s}.
 \qquad}                                                         \tag{TD36}
\]
固定 \(r\) 可取 \(N_s\asymp_r V\)。这给短距配对的正确率下端。它在普通原格成立，不能将 \(r\) 改成正物理距离。

### 6.1　消去远场平移不变分量的磁场试量

在无限单位格上取时轴 \(0\)、空间轴 \(1,2,3\)。令 \(\tau_j\) 为第 \(j\) 轴单位平移。选择固定整数 \(p\) 使 \(p\nu/2\ge3\)。用一维帽函数和三维有限差分
\[
 b_s(j)=(1-|j|/s)_+,\qquad
 c_s(\mathbf j)=2^{-p}s^{-1}(1-\tau_3^s)^p\prod_{i=1}^3 b_s(j_i).
                                                                    \tag{TD37}
\]
在每个指定时间层取 \(12\) 方向磁面 \(U_f\)，起点相对空间中心坐标为 \(\mathbf j\)。用同片固定坐标次序的直折线 \(P_f\) 从中心走到该起点，定义三维实向量
\[
 Z_t=\sum_{\mathbf j} c_s(\mathbf j)
             \sqrt\beta\,\operatorname{Ad}(P_f)\Im U_f,\qquad
 \phi_t=\frac{\sin|Z_t|}{|Z_t|}\quad(\phi_t=1\text{ 于零点}).
\]
\(\phi_t\) 是在单位球面上对 \(\cos(u\cdot Z_t)\) 作概率平均。两圆各取一份，中心 \(b\) 的试量为
\[
       F_b=(\phi_0^{(1)}-\phi_0^{(2)})
                        (\phi_r^{(1)}-\phi_r^{(2)}).              \tag{TD38}
\]
所有系数实且固定。对两片间的协方差作证明时才把第二份颜色再沿同一根时间直路搬回零层。两份的模不变。

以下给出固定中心的**条件**特征函数估计。取边长 \(C_pR_s\) 的四维盒，容下上述路径和下面的截断，外层有三格以上余量。只在内边变分，条件于盒外和边界，记条件期望为 \(E_*\)。令
\[
 A_b=1+\max_{f\ {\rm 盒内含余量}}\beta(1-\Re U_f),\qquad a_b=E_* A_b .
\]
这里 \(\Re,\Im\) 为四元数实、虚部。两份场时可在两盒一起取最大。取任一 \(|u|,|v|\le1\)，写 \(\xi=u\cdot Z_0+v\cdot Z_r\)，第二项已搬到公共根。作为三色二形式的确定系数记为 \(c\)，即在两层的 \(12\) 面分别放 \(u c_s,v c_s\)。令 \(\mathcal P=d_1d_1^*\Delta^{-1}\) 为无限格二形式上的 curl 投影，\(d_j\) 是正差外微分，\(\Delta=d_1d_1^*+d_2^*d_2\) 为各分量正格 Laplace，零频值任填。则
\[
 \left|E_*\exp(i\xi)-\exp[-\langle c,\mathcal P c\rangle/2]\right|
 \le C_p\left[s^{-1}\sqrt{a_b}
                  +\frac{s^3 R_s}{\sqrt\beta}\,a_b\right] .
                                                                    \tag{TD39}
\]
右端允许坏边界有大值。这里不用无条件高斯矩的结论替代对边界的估计。

### 6.2　有限支撑的格分解

置 \(Q=I-\Delta/16\)，为半留步、每个正负方向 \(1/16\) 的四维随机步。对格点单位质量 \(\delta_0\)，
\[
 \|(1-\tau_j)Q^l\delta_0\|_1\le C(l+1)^{-1/2},\qquad
 \|(1-\tau_3^s)^p Q^l\delta_0\|_1
   \le C_p\min(1,(s/\sqrt{l+1})^p).                             \tag{TD40}
\]
第一式可先选每次的轴，再按该轴作概率 \(1/2\) 停、各 \(1/4\) 前后的步。给定轴数后各坐标独立，一维 \(n\) 步律是 \(2n\) 次公平二项减 \(n\)，一阶差一范为两倍中心质量。轴次数是均值 \(l/4\) 的二项，低于一半均值的概率指数小。第二式把 \(l\) 分成 \(p\) 份，对每份作一条长 \(s\) 的望远镜差，再用卷积一范。多给一份可同时作一次单位差。

取 \(M=\lceil s^{2+\nu}\rceil,\ L_M=16^{-1}\sum_{l=0}^{M-1} Q^l\)，暂取 \(\tilde a=d_1^*L_M c,\ \tilde b=d_2 L_M c\)。因 \(\|c\|_1\le C_ps^2,\ \|c\|_\infty\le C_p/s\)，TD40 给
\[
 \begin{aligned}
 \|Q^M c\|_1&\le C_p s^{-1},\\
 \|\tilde a\|_1+\|\tilde b\|_1&\le C_p s^3,\qquad
 \|\tilde a\|_\infty+\|\tilde b\|_\infty\le C_p .
 \end{aligned}                                                     \tag{TD41}
\]
后两项用去掉 \(p\) 阶差的原模板一范或上确界，乘
\(\sum_{l\ge0}(l+1)^{-1/2}\min(1,(s/\sqrt{l+1})^p)\le C_p s\)。
将 \(\tilde a,\tilde b\) 截到距两份模板支撑 \(R_s\) 格内，得到 \(a,b'\)。一范损失至多 \(C_p M s^2\exp(-cR_s^2/M)\)，用每个坐标的有界独立增量指数矩和四轴求并。它小于任意固定负幂，常数依 \(\nu,p\)。因而
\[
 \|c-d_1a-d_2^*b'\|_1\le C_p/s,\qquad
 |\langle c,d_1a\rangle-\langle c,\mathcal Pc\rangle|\le C_p/s^2 .
                                                                    \tag{TD42}
\]
第二项用 \(d_1\tilde a=\mathcal P(I-Q^M)c\)，\(0\preceq\mathcal P Q^M\preceq Q^M\)，以及 \(\langle c,Q^M c\rangle\le\|c\|_\infty\|Q^Mc\|_1\)。\(Q\) 的频率在 \([0,1]\)，这里只在无限格上作确定系数的 Fourier 运算。

### 6.3　同一组条件原边上的分部

把变分支撑内所有面用**同一坐标次序，时间在先**的路搬到公共根。记 \(G_f=\sqrt\beta\operatorname{Ad}(P_f)\Im U_f\)，则 \(\xi=\langle c,G\rangle\)。每个相邻顶点的两条坐标路加一根边的闭合，可用 \(C_pR_s\) 张面填充。只须将该边逐次越过后来各向的直段，每跨一步一张面，逆向步同样成立。这一点用的是邻点，任意两条长路比较可能要面积平方。由于三球弦距左右乘不变，邻点换路的旋转误差至多 \(C_pR_s\sqrt{A_b/\beta}\)。每个 \(G_f\) 长至多 \(\sqrt{2A_b}\)。在每个单位立方，将六面用立方边运到一角，以相反取向消去内部路，乘积为一。取一次虚部展开，二次以上余项以固定常数乘 \(A_b/\beta\) 控制，再换到公共路，故
\[
                     \|d_2G\|_\infty\le C_p R_s A_b/\sqrt\beta .
                                                                    \tag{TD43}
\]
这里只在 \(b'\) 和所用余量内取范数。非交换乘积在换路前保留，误差估计不要求各面逐点小于某个阈值。

在隐边 \(e\) 的起点用左乘速度 \(\operatorname{Ad}(P_e^{-1})a_e/\sqrt\beta\)，其余边速度零，记导数为 \(\mathcal V\)。此处只称对条件盒外隐藏的边为隐边，**两张片在本证明中也可动**。取向使正边出现的线性项带正号。逐项有
\[
 \begin{aligned}
 |\operatorname{div}\mathcal V|&\le C_p R_s\|a\|_1/\sqrt\beta,\\
 |\mathcal V{\cal S}-\langle d_1a,G\rangle|
       &\le C_p R_s\|a\|_1 A_b/\sqrt\beta,\\
 |\mathcal V\xi-\langle c,d_1a\rangle|
       &\le C_p R_s\|c\|_1\|a\|_\infty\sqrt{A_b/\beta}.
 \end{aligned}                                                      \tag{TD44}
\]
为核对第二式，将受动边循面转至首位，\(-\partial_\lambda\Re(e^{\lambda v}U)|_0=v\cdot\Im U\)。逆边先取逆的微分，带负号并多一次沿该边的搬运。相邻换路误差乘 \(\sqrt{2A_b}\)，每边至多六次。第三式中受动面取虚部导数，保留单位群元上的微分，余项按 \(|1-U_f|\) 支付。运路自身的导数至多为 \(C_pR_s\|a\|_\infty/\sqrt\beta\)，再乘 \(|G_f|\)。散度只对该边的系数求导，路长给第一行。这里没有对场依赖的运输方向假定散度为零。

由 TD41–44 得
\[
 |\xi-\mathcal V{\cal S}|+|\operatorname{div}\mathcal V|
  +|\mathcal V\xi-\langle c,\mathcal Pc\rangle|
 \le C_p[s^{-1}\sqrt{A_b}+s^3 R_s A_b/\sqrt\beta].
\]
第一项先用 \(c=d_1a+d_2^*b'+{\rm 余项}\)，把 \(d_2\) 移到 \(G\) 后才估。令 \(\Phi(t)=E_*e^{it\xi}\)。在盒内紧群 Haar 下分部，\(E_*[(\mathcal V{\cal S}-\operatorname{div}\mathcal V)e^{it\xi}]=it E_*[(\mathcal V\xi)e^{it\xi}]\)。于是 \(\Phi'(t)+t\langle c,\mathcal Pc\rangle\Phi(t)\) 于 \(0\le t\le1\) 的模至多为 TD39 右端。初值一，正系数的积分因子不放大误差，证 TD39。

### 6.4　协方差和指数尾

定义 \(h_j=4\sin^2(q_j/2),\ d=h_1+h_2+h_3,\ \kappa=\operatorname{arcosh}(1+d/2)\)。由投影的 \(12,12\) 频率 \((h_1+h_2)/(d+h_0)\)，先积时间频率，得
\[
 \begin{aligned}
 \langle c,\mathcal Pc\rangle
 &=\sigma_s^2(|u|^2+|v|^2)+2\rho_{s,r}\,u\cdot v,\\
 \rho_{s,r}
 &=\int_{[-\pi,\pi]^3} |\widehat c_s(\mathbf q)|^2
     \frac{h_1+h_2}{\sqrt{d(d+4)}}e^{-r\kappa}
                                    \frac{d^3\mathbf q}{(2\pi)^3},\\
        0<c_p&\le \rho_{s,r}\le \rho_{s,0}=\sigma_s^2\le C_p .
 \end{aligned}                                                       \tag{TD45}
\]
时间积分可直接解 \((d+2)g_r-g_{r-1}-g_{r+1}={\bf1}_{r=0}\) 的有界偶解。帽函数的变换为 \(\sin^2(s q/2)/(s\sin^2(q/2))\)，故 \(|\widehat c_s|\le C_p s^2\prod_j(1+s|q_j|)^{-2}\)。乘子至多 \(C|\mathbf q|\)，换元 \(s\mathbf q\) 后可积。下端只取各 \(q_j\in[1/s,2/s]\)，帽函数、差因子和指数均有相应正下端，\(|\widehat c_s|\ge c_ps^2\)，乘子至少 \(c/s\)。这一步要求 \(r\le s\)。

两球面平均给高斯参考下的单点均值 \(\exp(-\sigma_s^2/2)\) 和两点协方差
\[
      \gamma_{s,r}
       =e^{-\sigma_s^2}\left(\frac{\sinh\rho_{s,r}}{\rho_{s,r}}-1\right)
         \ge \gamma_*>0 .                                         \tag{TD46}
\]
因为独立均匀单位向量的内积在 \([-1,1]\) 均匀。实际两圆在给定各盒外后仍独立，所以 \(E_* F_b\) 与 \(2\gamma_{s,r}\) 相差至多 TD39 右端的常数倍。

在空间按间隔 \(C'_p R_s\) 铺 \(N_s\) 个中心，时间都覆盖 \(0,r\)，跨周期处留足余量。两份各自条件于这些盒外，盒内原边独立，不存在同时接触两盒内边的面。对两份盒合取 \(A_b\)。用 DX6、对最大值求和及凸性，
\[
 E\exp(\tfrac12\sum_b a_b)
 \le E\exp(\tfrac12\sum_b A_b)
 \le (C_p R_s^4)^{N_s}.                                           \tag{TD47}
\]
确实每个最大值择一张面，共至多 \((C_pR_s^4)^{N_s}\) 种，定面集互异，DX6 再付固定次幂。于是除概率 \(Ce^{-cN_s}\) 外，\(\sum a_b/N_s\le C_p'\log(2+s)\)。此处只按真实的盒外平均，没有对每一份边界宣称小场。故所有中心的条件均值误差的平均至多
\[
 C_p''\left[s^{-1}\sqrt{\log(2+s)}
             +s^{4+\nu}\log(2+s)/\sqrt\beta\right] .
\]
先取 \(s_0\) 足够大，再取 \(\beta\) 足够大，使其小于 \(\gamma_*/2\)。对条件独立的 \([-4,4]\) 试量用指数矩，条件和低于 \(\gamma_* N_s\) 的概率至多 \(e^{-cN_s}\)。例如中心化对数矩母函数的二阶导数至多 \(16\)，积分两次即得。TD36 证毕。该证明给沿 \(r\) 的一致常数，选有限多项时也可取并。

## 7　哪些配对方法会被短距信号卡住

回到两圆交换第三片的原坐标。令 \(I_r\) 是 TD38 在离交换片 \(r\) 格的两张片上用到的空间边，并把 TD36 的平均通过光滑奇函数截成 \(\chi\)，取值在 \([-1,1]\)，平均达到 \(c_0\) 时起恒为一，低于 \(-c_0\) 时恒为负一。则 \(\chi\circ S=-\chi\)。在 TD23 的隐边中，\(\chi\) 只依赖 \(I_r\)。导数只在 TD36 的小概率区出现。对每张片一根边，直接微分 TD37–38 的有限路及球面平均，导数至多 \(C_p\sqrt\beta\,s^2\)，每个中心读至多 \(C_ps^3\) 根边。故
\[
 E_\mu(1-\chi)\le C e^{-cN_s},\qquad
 E_\mu|\nabla_H\chi|^2
   \le C_p\beta s^7 N_s^{-1}e^{-cN_s}\le C e^{-c'N_s}.
\]
末步用 \(\beta\asymp\log k\) 和 TD35。对任意报号和任意正 \(\epsilon\le1\)，按反对称性及分部，
\[
 \begin{aligned}
 \int \chi g_v\,d\bar\nu
 &=E_\mu[\chi(h+D_v)]\\
 &\ge a_0-C e^{-cN_s}(1+\|v_{I_r}\|_{L^2(\mu)}),\\
 \boxed{\quad
 {\cal J}(v)\ge\frac1{a_0}
    [a_0-C e^{-cN_s}(1+\|v_{I_r}\|_{L^2(\mu)})]_+^2 .\quad}
 \end{aligned}                                                       \tag{TD48}
\]
常数 \(c>0\) 已缩小。Cauchy 用的是 \(\bar\nu\) 的质量 \(a_0\)。若某个 \(I_r\) 未被触及，则无论系数多大、读取多远，都几乎没有下降。即便触及，要求减去固定比例的 \(a_0\)，也须在**每个**这样的 \(I_r\) 上付指数大的速度二范，前提是 \(a_0\) 没有一同指数小。对每层固定 \(m\)、有正余量的 TD3 试验，这一前提自动满足。沿高秩试验 \(a_0\asymp m^{-1}\)，所需的是 \(O(m^{-2})\)，差了一个 \(m\)。这对原坐标的 TD23 有效，未把 TD48 套到先积分后再分部的另一种参数路径。

另取 \(K\) 为任意保持 \(\nu\) 的隐边更新，不要求可逆或预定位置。固定一个 \(r\)，假定每步至多改变 \(c_0N_s/8\) 个中心的读数，可以按整场选择，别处不限制。令 \(\chi_0\) 为 TD36 和的符号。因每个中心最多改八，两端都在平均绝对值 \(>c_0\) 的集合时不能翻号。定号为零的细节只在坏集内。两侧加权密度都至多原密度或交换密度的两倍，故在 \(\nu\) 下坏集概率 \(\le C e^{-cN_s}/a_0\)。在平稳路上把初末两次符号相比较，用
\(\int\chi_0 g\,d\bar\nu=E_\mu h\chi_0\ge a_0-C e^{-cN_s}\)，得
\[
          a_0\|K^l g\|_{L^2(\nu)}^2
         \ge\frac1{a_0}[a_0-C(l+1)e^{-cN_s}]_+^2 .                \tag{TD49}
\]
具体地，左边先按初始符号作 Cauchy，下端内积是 \(E[\chi_0(\omega_0)g(\omega_l)]\)，再用末次符号替换，付整段坏集概率的两倍。固定 \(r\) 时，逐边扫或任何每步只改 \(o(V)\) 根边的固定混合律演化不能在 \(\exp(o(V))\) 步内降下这份代价。保留一条更宽的带、对内场联合小幅改动、先对整片换规等情形，要按实际改变的 TD38 分量数检验。TD38 只读各片内规不变量，沿点规轨道的任何重排本身不改变它。

### 7.1　任意耦合都要改动哪些量

还可以只检查路的两端。令 \(\Gamma\) 为两份全场 \(\omega,\widetilde\omega\) 间的任意非负测度，要求四张保留片 \({\cal B}\) 逐点相同，第一、第二边缘分别被 \(h\mu,S_*(h\mu)\) 支配。这里每份全场本身都含两圆。允许只配上一部分质量，也允许 \(h=e\)。令
\[
 R_*=\lfloor\beta^\alpha\rfloor,\qquad
 N_{\min}=\min_{1\le r\le R_*}N_{\max(r,s_0)}.
\]
对每个 \(1\le |r|\le R_*\)，每个空间格点 \(\mathbf x\) 都按 TD37 取以它为中心的读数 \(\phi_{r,\mathbf x}^{(i)}\)，模板尺度 \(s=\max(|r|,s_0)\)，相对交换片定时间原点。记 \(\Delta\phi=\phi(\widetilde\omega)-\phi(\omega)\)。定义事件 \({\cal H}\) 为以下条件**同时**成立，
\[
 \boxed{\qquad
    \sum_{\mathbf x}\sum_{i=1}^2|\Delta\phi_{r,\mathbf x}^{(i)}|
       \ge c_0 V \qquad(1\le|r|\le R_*).
    \qquad}                                                        \tag{TD49a}
\]
则 \(\Gamma({\cal H}^c)\le C e^{-cN_{\min}}\)。证明时将 TD36 的中心组逐次平移到 \(V\) 个位置，向负时间一侧用原律的时间反射不变性。对全部位置和两侧所有 \(r\) 取并，付 \(2VR_*=e^{o(N_{\min})}\)。除指数小的质量外，第一份的每组和均至少为 \(c_0N_s\)，第二份的相应和均至多为 \(-c_0N_s\)，这里用到 \(h\le2\) 和 \(F_b\circ S=-F_b\)。两份的零层相同，故单项差的模至多为两倍相应 \(\sum_i|\Delta\phi_r^{(i)}|\)。累加所有平移，每个中心恰出现 \(N_s\) 次，消去即得 TD49a。于是每个这样的时间层至少 \(c_0 V/4\) 个读数改变了 \(c_0/4\) 以上，每个读数的空间支撑在 \(C_ps\) 半径内，至少 \(c_p V/s^3\) 根空间边发生变化。第一条计数用单个变化不超过二，第二条按每根边至多被 \(C_ps^3\) 个读数使用。此条件不能靠纯换规满足。

对 TD26 的整条带权正路，其首末两份全场也定义了事件 \({\cal H}\)。将 \(F_+,F_-\) 取逐点小者，再只看首末全场，所得测度满足上面 \(\Gamma\) 的条件。它的质量由 Cauchy 至少为
\(a_0-\frac12\int|dF_+-dF_-|\ge a_0-\sqrt{a_0{\cal J}_*}\)。所以
\[
 \boxed{\quad
 \frac{F_+({\cal H})}{a_0}\ge
      1-\sqrt{{\cal J}_*/a_0}-C e^{-cN_{\min}}/a_0 .
 \quad}                                                            \tag{TD49b}
\]
特别在 \(a_0\asymp m^{-1},\ {\cal J}_*=O(m^{-2})\) 时，先按原限加细，再送 \(m\) 沿高秩层增长，正路归一质量中至少 \(1-O(m^{-1/2})\) 需同时改掉两侧每一层这些读数。只要有一层仍原封不动，TD49b 就把 \({\cal J}_*\) 推回几乎 \(a_0\)。结论也适用于可逆全局换元组成的路，只要两端律、保留片和路判别量满足同样条件。

这些下端没有否定 TD26。后者的时间中段确实改变了电面权和筛选权，TD36 的普通圆平衡估计不能沿用到那里。也没有由 TD48–49b 推出原普通单圆热浴全局混合时间下界，或断言获得 TD3 上端必花指数代价。

## 8　单截面反查与物理对照

### 8.1　为什么不勉强上控 SM41 里的 \(\Xi\)

在 [R20–23](../physical-rate118/README.md) 的完全图上把上层耦合也送零。令 \(N\) 为顶点数，\(F\) 是边对顶点的无向关联矩阵除以 \(\sqrt{N-1}\)，\(d=(\log N)^{4/3},\ a=1/\log N\)。取实对称生成元
\[
        L_N=\begin{pmatrix}-a I&\sqrt{ad}\,F^*\\
                       \sqrt{ad}\,F&-d I\end{pmatrix},
      \qquad T=e^{L_N/k}.                                         \tag{TD50}
\]
所有正时长的核严格逐点正，因为加上足够大的标量后矩阵非负且图连通。\(F^*F\) 的两根为 \(2,\ b=1-1/(N-1)\)，重数分别为一和 \(N-1\)。各奇异平面上的上根 \(\lambda_z\) 满足
\((a+\lambda_z)(d+\lambda_z)=ad z\)，\(z=2,b\)。因此 \(\lambda_2=a+O(a^2/d),\ \lambda_b=O(a/N)\)，其余根至多 \(-d\)。对每个固定 \(t>0\)，高能尾 \(O(N^2 e^{-td})\) 小于任意固定负幂。于是 \(X=N+o(1),\ c\to0,\ V_0=O(a^2)+o(1)\)。

取 \(m=N\)。记 \(e_i\) 为顶点基，\(t_b=\sqrt{ad}/(d+\lambda_b)\)，
\[
 v_i=(e_i,t_b F e_i)/\sqrt{1+t_b^2},\qquad P_i=v_i v_i^* .
\]
\(v_i\) 间的非对角内积均为 \(t_b^2/[(1+t_b^2)(N-1)]\)，故其 Gram 矩阵到单位阵的二范为 \(o(1)\)。还有
\[
   \|U-\sum_iP_i\|_2=o(1),\qquad
   \sum_i\|H_i-P_i\|_2^2=o(1).                                    \tag{TD51}
\]
第一式在 \(b\) 平面上两者有相同的上方向，系数差 \(O(a/N+t_b^2/N)\)，在单个常数平面上两者都趋向顶点常数方向的秩一投影，其余用热尾。这里 \((N/\operatorname{Tr} e^{L_N})^{1/4}=1+O(a/N)\)。第二式取如下对称报号。每个状态的候选号为自身顶点或边的两个端点，两状态取共同候选中最小的一个，空时任报一。两号同时可能只在同一条边与自身配对时出现，所有这些格上的平方损失合计 \(O(t_b^4)\)。先对 \(\sum P_i\) 作遮罩再用第一式即可。

由 TD51 得 \(A=o(1),\ D_\Sigma=o(1)\)。还须控制一阶总损失。写 \(f(Y)=\operatorname{Tr}(Y^4-2Y^2)\)。在投影处一阶项为零，对所有 \(H_i\) 展开后得 \(\sum_i f(H_i)=-N+o(1)\)。另一方面 TD50 的各根直接给 \(f(U)=-N+o(1)\)，因为在一附近 \(y^4-2y^2+1=(y^2-1)^2\)。遮罩互斥使 \(\sum_i\operatorname{Tr}H_i^2=\operatorname{Tr}U^2\)，故
\[
                    \delta=o(1),\qquad {\cal E}=o(1).              \tag{TD52}
\]

反看 SM40。令 \(M=e^{L_N}\)，其 \(\pi_x=M_{xx}/\operatorname{Tr}M\)，\(G(x,y)=M_{xy}^2/(M_{xx}M_{yy})\)。对一条边 \(e\) 及其顶点 \(i\)，
\[
 M_{ii}\sim1,\qquad M_{ee}\sim 2a/(Nd),\qquad
 M_{ie}\sim\sqrt{a/(Nd)} .
\]
确实 \(b\) 平面在上根的块分别为 \(I,t_bF,t_b^2FF^*\) 乘 \(e^{\lambda_b}/(1+b t_b^2)\)，先投去顶点常数方向。补回常数平面时将系数换为 \(z=2\) 对应值。在关联格的交叉项和边的对角项中，\(F\) 和 \(FF^*\) 来自常数方向的比例分别为 \(2/N,2/N\)，其余高根按算子范数 \(e^{-d}\) 付。于是 \(G(i,e)\to1/2\)，两向共 \(2N(N-1)\) 个关联对，得
\[
 \boxed{\quad
 \Xi\ge X^2 E_{\pi\otimes\pi}[G(1-G)]
       \ge (1+o(1))\,Na/d\longrightarrow\infty .
 \quad}                                                            \tag{TD53}
\]
表明即使全部正时严格正，单片的条件亲和度费用也可多收无界量。TD4 用到的四维换轴和 L1 不在这个变体中。

### 8.2　两道不能删的门槛

* 单号 \(m=1\) 对 \(N\) 份相同静态权给 \(D=1-1/N,\ W=1/N\)，说明 TD4 只查有界时须有 \(W\) 下端。即使端片核严格正也可逐个 \(N\) 作小正扰动。
* 一份静态 \(p_1=1\)，另有 \(m-1\) 份固定 \(p=z\in(0,1)\)，报各自的精确静态号。此时 \(\delta=\eta=\zeta=D=0,\ A=O_z(1)\)，而 \(q_*\to1/z,\ c\to-\log z\)，有界热费用不能直接把首根抹去。两例都是单截面对照。

### 8.3　四维物理限序

* **紧 \(U(1)\) 的 Maxwell 支及三色自由 Maxwell。** 在保留非零纵模的分支，取一对相反纵波数、一个横极化的自由振子。\(E=2\pi/x,\ w=t_{\rm ph}E\)，几何级数给
  \[
  K(t)=(1-e^{-tw})^{-2},\quad X=\coth^2(w/2),\quad
  c=2\log(1+e^{-w}),\quad
  J=\log\frac{(1-e^{-33w/2})^2}{(1-e^{-w})(1-e^{-32w})}.
  \]
  方盒 \(x=Y,\ t_{\rm ph}=Y/2\)（也可取 \(Z=Y\)）时 \(YE=2\pi,\ w=\pi,\ J\simeq0.04417544\)，\(c>0\)。固定 \(Y,Z,t_{\rm ph}\) 再先送 \(x\to\infty\)，\(YE\to0,\ X\sim4/w^2,\ c\to2\log2,\ J\to\log(33^2/128)\)。若固定 \(Y,Z\) 改以 \(t_{\rm ph}=x/4\)，\(YE\) 仍趋零，\(w=\pi/2\) 固定，\(J\simeq0.23304185\)，\(c>0\)。在 TD21 的物理时长 \(t_0\) 上，纵标记最大根比至少 \(e^{-2\pi t_0/x}>1/2\) 于 \(x\ge Y\)，不能通过 TD21。单色有两份横极化，三色有六份，独立因子 \(K,X\) 相乘，\(c,J\) 相加。紧群的平坦角、通量和零模另计。这些比较没有将 Abelian 色自由度代入 TD38 的三球平均。
* **四维共形窗。** 对 Banks–Zaks 或热边界 \(\mathcal N=4\) 的条件对照，若零模处理相容且同比放大有固定有限无量纲热表，含真空及正能根，则严格对数凸性给 \(J>0\)，又 \(c>0\)。固定形状上可以有界却不满足 TD12。未假定含物质积分具备本页的正 Wilson 核和单面矩。
* **三维 Ising 型解禁闭临界。** 固定物理短轴 \(Z=Z_c=1/T_c\) 时同比放大其余三轴，若保有非平凡的临界热表，不能由短距磁场试验推出冷端消失。固定 \(Y,Z_c\) 先伸长 \(x\) 可见有限横宽的隙。两者都区别于四轴同比放大。若在 FI35 要求的同表分支实有 \(m_G(Z_c)=0\)，则 TD20 与 TD21 前提不能一起成立。未将对照临界点判成有质量。

## 9　直接回答 SM40–49，单片报号的版本


本节的号只看一张空间片，即使两张片可以一起读取，也禁止用另一张片来选这个号。先在固定有限格上证明。结果只须核正性、片空间紧及连续性，不用换轴。

在单片律 \(\pi\) 上按 SM40 写
\[
 F(x,z)=\frac{B(x,z)}{\sqrt{m\pi(x)\pi(z)}},\quad
 W_0=F^2,\quad G(x,y)=W_0(x,y)^2,\quad
 H=\int G\,d\pi^{\otimes2}=1/X,\quad \ell(x)=\int G(x,y)d\pi(y).
\]
其中 \(F^2\) 是在 \(\pi\) 上复合，\(G\) 是逐点平方。\(F\) 正半定、逐点非负，\(\int F(x,z)^2d\pi(z)=1\)。下文 \(E\) 对一或两份独立 \(\pi\) 取期望，\(D_0^{\rm SM}=E G(1-G),\ S_2=E(\ell-H)^2\)，故 \(\Xi=D_0^{\rm SM}/H^2+S_2/H^3\)。另有
\[
            \ell(x)=\langle F(x,\cdot), W_0 F(x,\cdot)\rangle
                 \le\|W_0\|_{\rm op}.
\]
取规不变单片号 \(a(x)\) 共 \(m\) 类。定义
\[
 \begin{aligned}
 p_i&=\Pr_\pi(a=i),\quad p_*=\max_i p_i,\quad C=\sum_i p_i^2,
       \quad \Lambda(x,y)={\bf1}_{a(x)=a(y)},\\
 A_1&=\sum_i(mp_i-1)^2,\qquad
 \delta_1=m\Pr_{\rm 普通同一圆}\{a(x)\ne a(z)\},\\
 D_1&=E\Lambda(1-G),\qquad W_1=m(C-D_1),\\
 {\cal E}_1&=A_1+\delta_1+m^2D_1,\qquad
 {\cal C}_1={\cal E}_1+1/W_1 .
 \end{aligned}                                                      \tag{TD54}
\]
\(x,z\) 仍是同一只短圆的对径两片。**读取 \(D_1\) 时只在两只圆的左片同号后比较交换右片的子概率律。** 因为给定左片 \(x,y\) 后的配对亲和度正是 \(G(x,y)\)，TD3 中事件换成 \(e=\Lambda(x_1,x_2)\) 就得到 TD54 的 \(D_1\)，并且 \(z_0=C\)。无需在给定的一对 \(x,y\) 上重复读数去作乘积。

### 9.1　从三项统计量上控 \(\Xi\)

令
\[
 \begin{aligned}
 L_1&=(\sqrt{p_*}+\sqrt{\delta_1/m})^2,\qquad
 B_1=D_1+4L_1\delta_1/m,\qquad
 B_2=\sum_i p_i(p_i-C)^2 .
 \end{aligned}
\]
保留 \(F\) 在各同号块的部分为 \(F_d\)。因每行二范一，每块二范至多 \(\sqrt{p_i}\)，其余部分二范平方恰为 \(\delta_1/m\)。因此
\[
 \begin{aligned}
 &C-D_1\le H\le\|W_0\|_{\rm op}\le L_1,\qquad
 E(1-\Lambda)G\le\|F^2-F_d^2\|_2^2\le4L_1\delta_1/m,\\
 &D_0^{\rm SM}\le E|\Lambda-G|\le B_1,\qquad
 S_2^{1/2}\le\sqrt{B_2}+\sqrt{L_1 B_1}.
 \end{aligned}                                                     \tag{TD55}
\]
最后一式用 \(\ell(x),p_{a(x)}\in[0,L_1]\)，所以 \(E|\ell-p_{a(x)}|^2\le L_1 E|\Lambda-G|\)，再投去常数。得到真上端
\[
 \boxed{\quad
 \Xi\le\frac{B_1}{(C-D_1)^2}
        +\frac{(\sqrt{B_2}+\sqrt{L_1 B_1})^2}{(C-D_1)^3},
 \qquad 0\le c\le\log\frac{L_1}{C-D_1} .
 \quad}                                                            \tag{TD56}
\]
这里是**同一份** \(C-D_1\) 支付两根。由 \(mp_*\le1+\sqrt{A_1}\)，\(mC=1+A_1/m\)，\(B_2\le p_* A_1/m^2\)，知 \({\cal C}_1\le K\) 时 \(\Xi\le C_K{\cal E}_1\)。当 \({\cal E}_1\to0\)，\(W_1\to1\)，故 \(\Xi\to0\)。允许上端 \(D_1\) 替换所有右边的 \(D_1\)，分母失去正性时作无穷。

### 9.2　带积分误差的硬分组

反过来固定 \(K<\infty\)，假设 \(\Xi\le K\)。由 SM47 或 TD10 之前的最大值界结合 SM47，
\(\|W_0\|_{\rm op}\le(1+\sqrt{27K+7K^{3/2}})H\)。下文常数可以依 \(K\)。先构造一个划分满足
\[
               E|\Lambda-G|\le 210\, D_0^{\rm SM}.                \tag{TD57}
\]
写 \(f_x=F(x,\cdot)\) 为单位向量。把 \(x\) 映到 \(f_x\otimes f_x\)，其 Hilbert–Schmidt 距离除以 \(\sqrt2\) 正好是
\(d(x,y)=\sqrt{1-G(x,y)}\)。这是伪度量，且像紧，因原格片空间紧，核连续、单片密度严格正。半径取 \(r=1/4\)。在未分组的片集 \(E\) 中按 \(\pi\) 条件分布选一个中心 \(z\)，将 \(E\) 内距它至多 \(r\) 的点收成一组，然后在剩余部分重做。中心两两距离 \(>r\)，故有限步后剩余零质量。每个球规不变，零质量剩余可按同一规则任意并入。

在当前 \(E\times E\) 上，只对至少一端进入新球的有序对结账。两端都入球时，\(G\ge1-4r^2\)，误差 \(1-G\) 至多 \((1-4r^2)^{-1}G(1-G)\)。只一端入球且 \(d(x,y)\ge r/2\) 时，误差 \(G\) 至多 \(4r^{-2}G(1-G)\)。剩下一种取 \(x\) 在球内，\(y\) 在球外，\(d(x,y)<r/2\)，于是
\[
        r/2< d(z,x)\le r,\qquad
        G(z,x)(1-G(z,x))\ge(1-r^2)r^2/4 .
\]
若改选 \(y\) 为中心，\((z,x)\) 正是本轮结账的有序对。对 \(z,x,y\) 用相同的 \(\pi|_E\) 积分，除以 \(\pi(E)\) 只付一次。以 \(G(x,y)\le1\)，加上另一种分离次序，这部分期望误差至多为本轮 \(G(1-G)\) 期望账的 \(8/[(1-r^2)r^2]\) 倍。三项之和小于 \(210\)。各轮结账的有序对互斥，且穷尽几乎全部，取期望后存在一个确定的划分满足 TD57。此处的随机选中心只证存在，不要求从普通圆预先知道 \(G\)。

### 9.3　从分组恢复同一圆的对径错号率

设 \(\varepsilon=E|\Lambda-G|\le C_K\Xi H^2\)。每一类有
\(p_i^2\le\varepsilon+p_i\sup\ell\)，故 \(p_*\le C_K H\)。由 TD55 末步的同一估计，反向比较得
\[
           \sum_i p_i(p_i-H)^2
             \le 2 S_2+2\max(p_*,\sup\ell)\varepsilon
             \le C_K\Xi H^3 .                                      \tag{TD58}
\]
质量小于 \(H/2\) 的类合计不超过 \(C_K\Xi H\)。先假定 \(\Xi H\) 充分小，使至少有一个大类。将所有小类并入一大类。改变 \(\Lambda\) 的双点质量至多为小类总质量乘大类原质量的两倍再加小类总质量的平方，仍为 \(O_K(\Xi H^2)\)。于是 TD58 仍以新常数成立，且 \(p_i\ge H/2\)。记新类数 \(m\)。有
\[
 \begin{aligned}
 &C=H+O_K(\Xi H^2),\qquad \sum_i(p_i-H)^2\le C_K\Xi H^2,\\
 &m=X+O_K(\Xi),\qquad A_1=O_K(\Xi),\qquad
 m^2D_1=O_K(\Xi),\qquad W_1=1+O_K(\Xi H).
 \end{aligned}                                                      \tag{TD59}
\]
类数用 \(\sum_i(p_i-H)^2=C-2H+mH^2\)，再用 \(mH\le2\) 和 \(\sum_i(p_i-1/m)^2\le\sum_i(p_i-H)^2\)。若 \(\Xi H\) 未达到所需小量，直接取 \(m=1\)，有 \(W_1=H\gtrsim_K1,\ {\cal E}_1=1-H\le C_K\Xi\)。

余下是同一圆的对径错号率。现在也把 \(\Lambda\) 看作在 \(\pi\) 上的算子，非零根为 \(p_i\)，对应各类归一化示性函数。设 \(P\) 是这些函数的张成空间上的正交投影，\(Q=\Lambda^{1/2}\) 是算子正平方根。因 \(W_0=\sqrt G\) 逐点成立，
\[
 \begin{aligned}
 \|W_0-\Lambda\|_2^2&\le\varepsilon,\qquad
   \|(F-Q)Q\|_2^2\le \|F(F-Q)+(F-Q)Q\|_2^2=\|W_0-\Lambda\|_2^2,\\
 \|(F-Q)(I-P)\|_2^2
   &=\operatorname{Tr}[(I-P)W_0]
     =\sum_i p_i^{-1}\int_{\{a(x)=a(y)=i\}}(1-W_0)\,d\pi(x)d\pi(y)
     \le 2\varepsilon/H .
 \end{aligned}                                                      \tag{TD60}
\]
第一行交叉项 \(\operatorname{Tr}[(F-Q)F(F-Q)Q]\ge0\)，用到 \(F\) 的算子正性。\(Q^2\succeq(H/2)P\)，而 \(Q\) 只在同号块内有核。因此
\[
       \delta_1/m\le\|F-Q\|_2^2\le 4\varepsilon/H
                                  =O_K(\Xi H).
\]
这里的 \(\varepsilon\) 取合并小类后的误差。合起来在任意有限格都有
\[
 \boxed{\quad
 \Xi\le K\ \Longrightarrow\
     \exists\,m,a:\quad |m-X|+{\cal E}_1\le C_K\Xi,\quad W_1\ge c_K>0 .
 \quad}                                                            \tag{TD61}
\]
该估计和 TD56 解释单片与八段试验的差别。TD50 的边态在两个候选号之间各占显著权，一张片自己就选号会增加费用。

### 9.4　消去完整条件重抽，回到全尾

在 TD25–33 令 \(h=\Lambda(x_1,x_2)\)，把端片限制在此公共支撑上。此处 \(h=h'=1\) 于支撑，\(a_0=C\)。不再加 \(\epsilon\)。中段不动，所有内窗的逐隐边抽取**都不含报号函数**。TD28–29 中第一侧将 \(\ell\) 换为 \(\log(1/C)\le\log m\)，因为 \(\int \exp(L_1)\le\beta^{18V}\)。中段的 \(\ell\) 可取零，TD30–31 也取 \(\ell=0\)。照 TD32 取有限扫，TD33 在本节变为
\[
              D_1\le{\cal J}_*\le {\cal T}_0+\tau\le2D_1+\tau .
\]
TD34 同样适用于这条独立内窗路。普通圆先报各自左片的号，异号时直接给零。TD26 此处只产出 \([0,1]\) 值。对有界 \(\Xi\)，高秩的充分条件可用 \(\tau=O(m^{-2})\)。\(m\) 有界且需要分母余量时，\({\cal T}_0\le C-(C-D_1)^2/C\) 保留正余量。故下列判据在允许有限参数参加下确界并将 \(D_1\) 全部改用 \({\cal J}_*\) 时仍成立。在趋零一行取 \(\tau=o(m^{-2})\)。

记 \(\Xi_n^*=\limsup_{\rm orig}\Xi\)，\(E_{1,n}^\circ,C_{1,n}^\circ\) 按 TD4 前的原限次序将费用换成 TD54。则
\[
 \boxed{\begin{aligned}
 \sup_{n\gg1} C_{1,n}^\circ<\infty
       &\ \Longleftrightarrow\ \sup_{n\gg1}\Xi_n^*<\infty ,\\
 E_{1,n}^\circ\to0
       &\ \Longleftrightarrow\ \Xi_n^*\to0
        \ \Longleftrightarrow\ X_n J_n=O(1),\ b_n\to0 .
 \end{aligned}}                                                     \tag{TD62}
\]
只有最后的等价使用原限四维上下游。向右由 TD56 或 SM45、SM47–49 再用 TD12 的换轴输入。向左按 L1 和 TD14，在固定 \(m=h\) 时 \(B\) 到 \(\sum_i g_i\otimes g_i\) 的二范趋零。取 TD14 的**单片**类作号。普通对径联合密度 \(B(x,z)^2/m\) 因根密度二范收敛而在一范趋近理想分块律，故 \(p_i\to1/h,\ \delta_1\to0\)。又 \(H\to1/h\)，故 TD55 的 \(E(1-\Lambda)G\to0\)，再用 \(D_1=C-H+E(1-\Lambda)G\to0\) 即得。没有在有界 \(\Xi\) 一行宣称单截面的 \(XJ\) 反推，也没有从 TD62 推出实际 \(\Xi_n^*\) 已经趋零。


## 10　保留亲和度本身，及单尺度标记的另一读法

### 10.1　把 TD33 的判别量换回 Hellinger

在 TD26 的所有条件下，令
\[
 {\cal A}_*=E_{\mu,\,{\rm 正扫}}
       [h(\omega_0)\operatorname{sech}(\tfrac12\log U_*)],
 \qquad {\cal D}_*=a_0-{\cal A}_* .
\]
对每个内窗不要求独立平衡。路径的反射与倒序给
\[
 {\cal A}_*=\int\sqrt{dF_+dF_-}\le
  \int_{\cal B}\sqrt{P_\epsilon P_\epsilon'},\qquad
 D_\epsilon:=a_0-\int\sqrt{P_\epsilon P_\epsilon'}
       \le{\cal D}_*\le{\cal J}_* .
                                                                    \tag{TD63}
\]
确实 \(\operatorname{sech}(\log u/2)=2\sqrt u/(1+u)\)。两路都取平均后密度分母被消去，且 \(1-\operatorname{sech} v\le \tanh^2v\)。可以在被积式中同时乘任一满足 \(s\circ S=s\) 的保留片函数 \(s\)，得到带 \(s\) 的亲和度等式。若 \(s\) 有正有负，不可直接把第一式的不等号带过去。

独立内窗时，额外亏量为 \(\int\sqrt{ab'}(1-\mathcal A(f,g'))\)。要保留 TD29 的阶，有一个便宜的改动。令 \(a_1=\int \exp(L_1)\)，\(v=\int\sqrt{ab'}\le a_0\)，沿 TD28 的记号，
\[
 \begin{aligned}
 \int\sqrt{ab'}\,e^{(L_1-L_\beta)/2}
      &\le \sqrt{a_1 a_0},\\
 \int\sqrt{ab'}(L_1-L_\beta)
      &\le v\log(a_1a_0/v^2)
       \le a_0[\log(a_1/a_0)+2/e_{\rm nat}].
 \end{aligned}                                                      \tag{TD64}
\]
第一步 Cauchy，第二步 Jensen，最后用 \(a_1\ge a_0\) 及 \(\max_{0\le t\le1}(-t\log t)=1/e_{\rm nat}\)，\(e_{\rm nat}=\exp(1)\)。另一侧同样。故将 TD29 方括号中的第一份 \(\ell\) 加一，仍有该上端，分子改为 \({\cal D}_{\rm ind}-D_\epsilon\)。独立内窗只是证明中间量，沿 TD31–32 对取值在 \([0,1]\) 的 \(1-\operatorname{sech}\) 用同样的 TV 控制。于是
\[
      D_\epsilon\le{\cal D}_*\le D_\epsilon+\tau,\qquad
      D\le(\sqrt{{\cal D}_*}+\sqrt{2\epsilon})^2 .                 \tag{TD65}
\]
TD54 的支持在保留片上时取 \(\epsilon=0\)，从而把上端压到任意预给的加性余量。TD34 的下端同样成立。这里没有把路径正反权开根后的无界比值作为样本。

### 10.2　先用同号亲和度上控标记热迹

仍在 §9 的单片表示，取 TD19 的平移群，并要求每个单片号在该群下不变。设 \(P_{ij}=\Pr_{\rm 普通同一圆}(a(x)=i,a(z)=j)\)，\(d_{ij}=E[{\bf1}_{a(x)=i,a(y)=j}(1-G(x,y))]\)。后者用 TD63–65 在两只圆的左片分别为 \(i,j\) 时读。取任一对称上端 \(\widehat d_{ij}\le p_i p_j\)，可直接用 \(p_i p_j\) 代未测项。只留 \(p_i>0\) 的类，写
\[
 D_{ij}=\frac{p_i p_j-\widehat d_{ij}}{\sqrt{p_i p_j}},\qquad
 d_*=\lambda_{\max}(D),\qquad
 t_i=\widehat d_{ii}/p_i,\qquad C_{ij}=\sqrt{\min(P_{ij},t_i,t_j)} .
\]
用各类归一示性函数压缩 \(W_0\)，所得矩阵逐元不小于 \(D\)，因为 \(W_0\ge G\) 逐点。令 \(e_i\) 为这些归一示性函数，\(I_i\) 为类示性的乘法。再用 \(e_i\) 不带标记，
\[
 \|W_0\|_{\rm op}\ge d_*,\qquad
 \| I_i\Pi F\|_2^2=\operatorname{Tr}I_i\Pi W_0
     \le p_i-\langle e_i,W_0 e_i\rangle\le t_i .
\]
因 \(F\) 与 \(\Pi\) 对易，\(\|I_i\Pi F\Pi I_j\|_2\le C_{ij}\)。按各类的二范和及块算子比较，得
\[
 \boxed{\qquad
 \operatorname{Tr}\Pi(T/\|T\|)^k\le\frac{\sum_i t_i}{d_*},\qquad
 Q^k\le\frac{\lambda_{\max}(C)^2}{d_*}.
 \qquad}                                                          \tag{TD66}
\]
分母零时按无穷。两式可直接代 TD20–21。第一式只测对角的 \(d_{ii}\) 也有用，其他全给平凡上端，不必查普通圆对径错号率。第二式可取与第一式的较小值。对 \(m\) 个完全不交的等权块，每块有相同的标记占比时，按块作第二式能省热重数。

## 11　只用一只普通圆起点的变分上端

本节给直接触及原核的另一条路。辅助变量是一对按**预先写下的有限表**自行生成的片，不需另一只平衡圆。主结果 TD71–76 只用有界统计量。代价转移到选择试函数、改权路及其扫数上。以下 \(A=B/\sqrt m=T^{k/2}/\sqrt{Z_k}\) 是在普通空间片 Haar 上的算子，核非负且正半定，\(\|A\|_2=1\)。与 §9 的 \(F\) 酉等价。普通圆对径片联合密度恰为 \(A(x,z)^2\)。

### 11.1　测一个有限秩试核与原核的内积

取原片 Haar 下实对称正半定的台阶核 \(R\)，二范一。台阶来自一张有限可测划分，格子 Haar 质量和格内取样办法已知。可取四元数球坐标的概率等分积格，任意有限精分均可。\(R\) 不必逐点非负，也不必在 Gauss 空间，原 \(A\) 始终保留完整点规平均。在实际计算中，有限矩阵元是台阶值乘两端格子质量的几何平均。取已知概率密度及有界函数
\[
      w(X)=\tfrac12(1+R(X)^2),\qquad
      b(X)=R(X)/\sqrt{w(X)},\qquad |b|\le\sqrt2,\qquad X=(x,z).
                                                                    \tag{TD67}
\]
在 TD67–70 及后文引用这条路时，成对出现的 \(X,Y\) 指保留变量。谱估计中的 \(X\) 仍是热秩。先取一只普通圆，再独立取 \(Y=(x',z')\) 服从 \(w\)。令 \(S\) 交换 \(X,Y\)，在主圆内换掉这两张空间片，时间键及其他原边留在原位。二者都在保留变量里，正反路的保留片密度是 \(A(X)^2w(Y)\) 和 \(w(X)A(Y)^2\)。因此
\[
 \int b(X)b(Y)\sqrt{A(X)^2 w(Y)w(X) A(Y)^2}\,dX\,dY
       =\langle A,R\rangle_2^2 .
                                                                    \tag{TD68}
\]
符号靠 \(b(X)b(Y)\) 保留。开根时 \(\langle A,R\rangle_2\ge0\) 用的是两个算子的正性。不对一般带号的矩阵任意开根。

令 \(\rho_0=\exp(-{\cal S})w(Y)\)，\({\cal S}\) 只含一只普通圆。用 \(N\) 个等分的邻接步、\(N-1\) 个内窗，在 \(t=j/N\) 取
\(\rho_t=\rho_0^{1-t}(\rho_0\circ S)^t\)。沿 TD26 在内窗只改隐藏边。给定 \(X,Y\)，\(w\) 及所有保留片内纯磁权都是常数。只有接触这两片的 \(12V\) 张电面在两套片值间按 \(1-t,t\) 分权。每根隐边的总权振幅仍至多 \(12\beta\)。未归一相邻对数权比用真实场，包括片内磁权和 \(w\)。记 \(U_*\) 为本路的反正权比，读
\[
          B_R=E_{\rm 正路}
          [b(X)b(Y)\operatorname{sech}(\tfrac12\log U_*)].
\]
沿全路用 TD63，带号后有
\[
 \boxed{\qquad
      |B_R-\langle A,R\rangle_2^2|\le2\tau,\qquad
      B_{|R|}\le \langle A,|R|\rangle_2^2
           \le B_{|R|}+2\tau .
 \qquad}                                                          \tag{TD69}
\]
这里 \(|R|\) 指核逐点取模。第二式使用相同的权路，仅对 \(b\) 取模。两式含 \(\tau\) 的一侧用下述扫数，第二式左侧对任意有限可逆扫都成立。可将有符号下端换成
\(E[(b(X)b(Y))_+\operatorname{sech}(\tfrac12\log U_*)-(b(X)b(Y))_-]\)，这个较小下端同样无需扫数保证，因为保留片亲和度密度不超过两份密度的算术平均。

给出所需的统一预算。对每一份 \(X,Y\)，对数得分在隐边上的极差至多 \(48\beta V\)，因为两套 \(12V\) 张电面各自价在 \([0,24V]\) 内。条件配分的对数二阶导数为得分方差 \(I\)，所以 \(\int_0^1 I\,dt\le48\beta V\)。条件逐步亲和度亏量的和至多 \(6\beta V/N\)。独立内窗时全路与保留片亲和度之差至多该数。正反路各自边缘到保留片后，亲和度密度差逐点非负，故乘任一有符号保留函数只需付该函数的上确界。用 TD30–31 的实际整扫加随机扫，令 \(d\) 是一只圆的隐边数，\(D_0=e^{12\beta}\)，\(\kappa=d^{-2}e^{-1000\beta V}D_0^{-2}\)。取
\[
 N\ge\max(1,12\beta V/\tau),\qquad
 l\ge\kappa^{-1}\left[d\log D_0+\log_+(2N/\tau)\right].             \tag{TD70}
\]
前缀交换的跨界面数不增，TD30 对此凸组合也成立。把不带号的 \(\operatorname{sech}\) 的正路均值与独立内窗比较，取值在 \([0,1]\)，额外损失至多 \(ND_0^d e^{-\kappa l}\le\tau/2\)。故实际路径的**非负密度差**总质量至多 \(\tau\)，证 TD69。非负试核的均值满足 \(0\le B_R\le1\)。TD67 的提议使每次样本模至多二，与台阶中最高的峰值无关。

### 11.2　一份秩 \(m\) 投影和一个分母

取任一有限台阶正交投影 \(P\) 秩为 \(m\ge1\)，置 \(R=P/\sqrt m\)。取 \(a\in[0,1]\) 为 \(\langle A,R\rangle_2\) 的已证下端。可用 TD69 的 \(a=\sqrt{[B_R-2\tau]_+}\)，也可以直接用任意有限扫作
\[
  a=\left[1-\tfrac12
   \big(\sqrt{2(1-\sqrt{B_{|R|}})}+2\|R_-\|_2\big)^2\right]_+ .
\]
后式由 \(\|A-R\|_2\le\|A-|R|\|_2+2\|R_-\|_2\) 得，\(R_-=\max(-R,0)\) 逐点取。令 \(d=\sqrt{2m(1-a)}\)，则
\[
 \begin{aligned}
 \|\sqrt m A-P\|_2&\le d,\qquad
  \|\sqrt m A\|_{\rm op}\le 1+d,\qquad
  q=m/X\ge a^4,
 \end{aligned}
\]
\[
 \boxed{\quad V_0\le
 \frac{[1+3(1+d)^2]^2d^2}{a^{12}},\qquad
 c\le\log\frac{(1+d)^2}{a^4}.\quad}                                \tag{TD71}
\]
\(a=0\) 时涉及除法的上端作无穷。\(q\) 的下端可在 \(P\) 的正交基上直接验证。\(B=\sqrt m A\) 在这 \(m\) 个向量的对角均值至少为 \(a\)，两次 Jensen 给 \(\operatorname{Tr}B^4\ge ma^4\)。分子比较 \(B^3-B\) 与 \(P^3-P=0\)，用 TD9 的最小化。两根仍同除。还可将 TD17 的 \(L,W\) 换为 \(1+d,a^4\)。

这条充分上端在有界性及趋零上都没有额外折损。用 \(y_i=X\lambda_i(A^2)\)，则 \(\sum y_i=\sum y_i^2=X\)，\(V_0=\sum y_i(y_i-1)^2\)。取 \(P_0\) 为 \(y_i\ge1/2\) 的谱投影，秩 \(m\) 非零。逐根算得
\[
 \begin{aligned}
 \|\sqrt X A-P_0\|_2^2&\le 4V_0,\qquad
 |m-X|\le8V_0,\qquad
 \|\sqrt m A-P_0\|_2^2\le16V_0,\\
 \langle A,P_0/\sqrt m\rangle_2&\ge\sqrt{m/(2X)}
                                     \ge(2+16V_0)^{-1/2} .
 \end{aligned}                                                      \tag{TD72}
\]
首式按低端 \(y_i\le4y_i(y_i-1)^2\) 和高端 \((\sqrt{y_i}-1)^2\le2y_i(y_i-1)^2\)。第二式把 \(m-X\) 写成高端的 \(\sum (y_i-1)^2\) 加低端的 \(\sum(y_i^2-2y_i)\)。第三式由范数差控制 \(|\sqrt m-\sqrt X|\)。在任一固定格上，用有限积划分的台阶函数逼近 \(P_0\) 的有限个基向量，再按 Gram 矩阵正交化，可使 TD72 的内积损失任意小。紧群上连续函数可作一致逼近，基向量也可先按二范逼近，非零根本身已有连续版本。再取 \(\tau\) 足够小及 TD70 的有限扫。

记 \(v\) 为所有这些有限试验中 \(d^2+1/a\) 的下确界，\(w\) 为 \(d^2\) 的下确界，分别按每次试验的同一份 \(a\) 计。于是
\[
 \boxed{\begin{aligned}
   \sup_{n\gg1}\limsup_{\rm orig}v<\infty
     &\ \Longleftrightarrow\ X_n J_n=O(1),\\
   \limsup_{\rm orig}w\to0
     &\ \Longleftrightarrow\ V_{0,n}\to0
      \ \Longleftrightarrow\ X_nJ_n=O(1),\ b_n\to0 .
 \end{aligned}}                                                     \tag{TD73}
\]
第一行只用 TD10、§3 开头的插值与 TD71–72，连 B11 的短时条件也不需要。第二行末项仍用 TD12 及 L1。\(V_{0,n}\) 按热迹的同史原限取值。第一行里绝不能按最优的 \(d\) 和另一个试验的 \(1/a\) 分别相加。这里的存在性没有给出合适的试投影，尤其没有从原作用证明所需内积达到 \(1-O(1/m)\)。


### 11.3　标记最大根，保留每份热重数的同一分母

取 TD19 的平移群 \({\cal G}\) 及 \(\Pi\)。在一只普通圆上附一份独立均匀平移 \(g\)，保留 \((x,z,g)\)。作对合
\[
       S(x,z,g)=(gx,z,g^{-1}).
\]
用 TD69 的对数直线和 TD70 的预算，此处只有 \(6V\) 张电面，单片磁权也不动。定义
\[
 \Gamma=\operatorname{Tr}\Pi A^2,\qquad
 \widehat\Gamma=1-E_{\rm 正路}\operatorname{sech}(\tfrac12\log U_*).
\]
则
\[
       \Gamma\le\widehat\Gamma\le\Gamma+\tau .                    \tag{TD74}
\]
确实保留片的亲和度是
\(|{\cal G}|^{-1}\sum_g\int A(x,z) A(gx,z)\,dx\,dz=\operatorname{Tr}(I-\Pi)A^2\)。
左不等式对任意可逆扫成立，右式用所列有限预算。在单片号不变时，还可按 \(a(x)=i,a(z)=j\) 细分，分项未归一的亏量恰为
\(\|I_i\Pi F\Pi I_j\|_2^2\)。这是因为 \(I_i,I_j\) 都与群平均对易，而 \(F\) 也对易。这样 TD66 的 \(C_{ij}^2\) 及 \(t_i\) 还可用逐格的上端及行和压低。

另取一个非负台阶函数 \(f\) 满足 \(\|f\|_2=1\)，用 TD69 的 \(R=f\otimes f\) 取
\[
        \underline\lambda=B_{f\otimes f}
           \le\langle f,A f\rangle^2\le\|A\|_{\rm op}^2 .
\]
这是两根的共同下分母。再取任一台阶正半定核 \(R=\Pi R\Pi,\ \|R\|_2=1\)，用 TD69 取内积下端 \(a_R\)。任意实数 \(t\ge0\) 均有
\[
 \|\Pi A-tR\|_2^2\le\widehat\Gamma+t^2-2ta_R ,
\]
因为 \(\Pi A\) 是正半定的全标记部分，\(\langle\Pi A,R\rangle_2=\langle A,R\rangle_2\)。得另一组原上端
\[
 \boxed{\begin{aligned}
  \operatorname{Tr}\Pi(T/\|T\|)^k&\le\widehat\Gamma/\underline\lambda
                =:M_{\rm var},\\
  Q^k&\le\frac{(t\|R\|_{\rm op}
         +\sqrt{\widehat\Gamma+t^2-2ta_R})^2}{\underline\lambda}
                =:L_{\rm var}.
 \end{aligned}}                                                     \tag{TD75}
\]
分母失去严格正性时作无穷。允许 \(t=0\) 不试 \(R\)。后一式可保留若干标记方向的重数，不将其总和当成最大根。例如若 \(h\) 个等大方向构成全部标记部分，可用归一化投影把标记分子从 \(\Gamma\) 降至 \(\Gamma/h\)。更一般地令 \(s=\|R\|_{\rm op}\)，若 \(a_R\le s\sqrt{\widehat\Gamma}\)，最优根式上端为 \(\sqrt{\widehat\Gamma}\)。否则对 \(t\) 求极小得
\(s a_R+\sqrt{(1-s^2)(\widehat\Gamma-a_R^2)}\)，由对 \(t\) 的一阶导数或平方配齐可核。

**对两个实际有限格量任意精确。** 在给定有限格上可取
\[
 \boxed{\qquad
       \inf M_{\rm var}=\operatorname{Tr}\Pi(T/\|T\|)^k,\qquad
       \inf L_{\rm var}=Q^k ,
 \qquad}                                                          \tag{TD76}
\]
两项可在同一组有限试验、同一个 \(\underline\lambda\) 下同时逼近。沿各边同样的台阶划分加细，投到片上台阶空间的 \(P_j\) 与平移群对易，且强趋恒等。取 \(f\) 逼近一份非负首向量，\(\tau\downarrow0\)。若 \(\Gamma>0\)，取 \(R\) 为 \(P_j\Pi A\Pi P_j\) 除以其二范。该压缩仍正半定且在 \(\Pi\) 中，按二范趋近原标记算子后再归一，故 \(a_R\to\sqrt{\Gamma}\)。取 \(t\to\sqrt{\Gamma}\) 即得。若 \(\Gamma=0\) 取 \(t=0\)。证明中的首向量和压缩只用于验证下确界，试验本身用预给的有限实矩阵。可改用稠密的有理向量及经归一的 Gram 矩阵，先用有限平移平均的正交补作两侧压缩。每次选择有限，误差可以依格趋零，不牵涉在取原限之后复原一个本不存在的格上核。

沿 TD20–21 的整套同表前提，把参考和目标门槛里的 \(M_{\rm test},L_{\rm test}\) 分别换成 \(M_{\rm var},L_{\rm var}\) 也够。TD76 将有限格的**完整**标记热和及纵向非零标记最大根改成普通圆、已知辅助表及有界权比函数的变分读数。它没有在极限交换标记穷尽与原格上确界，也没有断言纵向门槛的逆命题。§8.3 的各项物理对照同样适用。若取低温后尾，仍须另用 TD73 等含全尾量词的条件。


## 12　不作任何内窗抽取的版本

### 12.1　可逆变换也给上端

在 TD54、TD68、TD74 的任一路上，令 \(z\) 统记保留变量，\(S\) 为相应的保测对合，\(u\) 为全部隐藏边。在 TD54 只取两左片同号的部分。起点律 \(d\nu=\rho(z,u)dz\,du\) 质量 \(a_0\)，保留边缘密度 \(a(z)\)，条件概率密度 \(p_z\)。\(du\) 是隐边概率 Haar。对每个 \(z\) 预给从隐边到同一单位方体的几乎处处可逆、双向保持零测集的映射 \(C_z\)，已知密度变换因子 \(j_z\)，即 \(dv=j_z(u)du,\ v=C_z u\)。允许按有限分块，分块边界取零测。作
\[
 \begin{aligned}
    u'&=C_{Sz}^{-1}C_z u,\qquad
    L(z,u)=(Sz,u'),\\
    r_L&=\frac{\rho(Sz,u')\,j_z(u)}{\rho(z,u)\,j_{Sz}(u')},\qquad
    A_L=\operatorname{sech}(\tfrac12\log r_L) .
 \end{aligned}                                                      \tag{TD77}
\]
\(L\) 是对合，按 \(z\) 分层换元即可，不对 \(z\) 求导。共用的配分数消去。对每个 \(s(z)=s(Sz)\) 都有
\[
 \boxed{\quad
 E_\nu[s(z) A_L]=\int s(z)\sqrt{a(z)a(Sz)}
       \,\mathcal A\big((C_z)_*p_z,(C_{Sz})_*p_{Sz}\big)\,dz .
 \quad}                                                            \tag{TD78}
\]
这里 \(E_\nu\) 对子概率直接积分。证明先在 \(\nu,L_*\nu\) 上对称化，再取 \(v=C_z u\) 为共同积分变量。于是 \(s\ge0\) 时给保留片亲和度的下端。\(s\) 有符号时仍有
\(E_\nu[s_+ A_L-s_-]\le\int s\sqrt{a(a\circ S)}\)。负部用两密度的算术平均。在所有计算中只需一次正向原场，一次给定的可逆变换和两处实际权。不需要运行任何马氏链，也不在两臂各作一次归一反推。TD49a 适用于按相同保留片坐标读回的 \((z,u),(z,u')\)，因为两端公共部分仍是相应的次耦合。

下述有限选择说明这不损失任意精度。把每根隐边的三球坐标按各角宽至多 \(\eta/3\) 分区。各块弦直径至多 \(\eta\)，Haar 质量已知。径角、极角、方位角的一维密度依次为 \(2\sin^2\theta/\pi,\ \sin\phi/2,\ 1/(2\pi)\)，各自分布函数把块送到直角小方盒。隐边数 \(d\) 时用积格，在每块 \(B\) 取一代表元 \(u_B\)，固定保留变量，令
\[
 \widetilde p_z(u)=
     \frac{\exp[-{\cal S}(z,u_B)]}
          {\sum_D |D|\exp[-{\cal S}(z,u_D)]}\quad(u\in B).
\]
这里 \(|D|\) 是积 Haar 质量，只列普通作用。\(w,\Lambda\) 及平移标记的先验在给定保留片后均是常数。按任一固定次序将各块的概率排成单位区间的相邻段，第一方体坐标按所属段等比重标，其余坐标各自铺满单位区间。所得 \(C_z\) 是逐块可逆的，\(j_z=\widetilde p_z\)。原始实现可按块累计，无须储存整张密度表。

一根隐边至多在六张面出现，单面的实部改变不超过该边的弦距，故同块作用振幅至多 \(\omega=6\beta d\eta\)。于是 \(p_z/\widetilde p_z\) 在 \(e^{-2\omega},e^{2\omega}\) 之间。每一路在共同方体上的根密度到一的二范至多 \(e^\omega-1\)。由 TD78，
\[
 \boxed{\quad
 0\le\int\sqrt{a(z)a(Sz)}\,dz - E_\nu A_L
       \le 2a_0(e^\omega-1)^2 .
 \quad}                                                            \tag{TD79}
\]
给 \(0<\tau\le1\)，取 \(\omega\le\log(1+\sqrt{\tau/2})\)，上端至多 \(\tau\)。保留片上的差密度逐点非负，再乘有符号试函数只付上确界。因此 TD69、TD74 和 TD75–76 可以直接改用这条路。代价是每组保留变量最坏需遍历 \([C(1+\beta d/\sqrt\tau)]^{3d}\) 个块，在大格上完全可能比 TD70 更慢。TD77 本身允许直接用低费用的预给变换，TD79 的网格只用于保证能达到目标。此法省去内窗和条件抽样，保证精度的构造仍要作全维条件积分。

TD25 若有依赖隐边的任意可测报号，可在加 \(\epsilon>0\) 后将 \(h\) 也用有正下端的台阶函数近似。TD77 里的权比仍按真实 \(h\) 算。固定有限格上用积格台阶在一范逼近 \(h\)，并截到 \([\epsilon,1+\epsilon]\)。由于真实起点密度相对积 Haar 有上下正界，近似的归一条件密度到真实条件密度按 \(z\) 平均的一范趋零。具体地，先比较未归一密度，再比较其沿 \(u\) 的积分，按真实边缘质量加权只需付两倍原一范差。引入 \(\sqrt{a(a\circ S)}\) 时边缘比有有限格上界。根密度二范平方至多一范差，故 TD78 的额外亏量仍可任意小。对一般可测报号没有给出表宽的统一模，显式预算可用 §5。

### 12.2　带符号的投影只需线性份普通起点

这里仅计**预给**的投影和变换。将 TD67 中的 \(w\) 换为
\[
  w_\sigma=(R^2+\sigma)/(1+\sigma),\qquad
  b_\sigma=R/\sqrt{w_\sigma},\qquad 0<\sigma\le1 .
\]
右侧的平方逐点。令 \(s=b_\sigma(X)b_\sigma(Y)\)，取 \(A_{\rm path}\) 为 TD69 的 \(\operatorname{sech}\) 或 TD77 的 \(A_L\)。单次读
\[
             Y_R=s_+ A_{\rm path}-s_-,\qquad |Y_R|\le1+\sigma .
\]
任何有限路或给定变换都满足 \(E Y_R\le\langle A,R\rangle_2^2\)，无需知道混合时间。若无符号路径的额外亏量至多 \(\tau\)，还有
\[
 0\le \langle A,R\rangle_2^2-E Y_R
    \le(1+\sigma)\,[\tau+2\|A-R\|_2^2+\sigma].                   \tag{TD80}
\]
确实 TD68 的带号版本先付 \((1+\sigma)\tau\)。剩余至多 \(E s_-\)。普通圆落入 \(R<0\) 的概率至多 \(\|A-R\|_2^2\)，辅助片落入该域的概率至多 \(\|R_-\|_2^2+\sigma\)，两者取并即可。

TD72 的高秩良好投影满足 \(\|A-R\|_2^2=O(1/m)\)。取 \(\sigma=\tau=1/m\)，则
\[
 E Y_R\ge1-O(1/m),\qquad
 \operatorname{Var}Y_R\le (1+\sigma)^2-(E Y_R)^2=O(1/m).
                                                                    \tag{TD81}
\]
因此在这一区域 \(O(m)\) 份独立普通圆和各自独立辅助样本就给均方根误差 \(O(1/m)\)。还可不用未知的方差常数。对 \(Z=1+\sigma-Y_R\in[0,B]\)，\(B=2(1+\sigma)\)，记 \(n\) 份的均值 \(\bar Z\)。对任意 \(0<\delta<1\)，以至少 \(1-\delta\) 的概率
\[
                 EZ\le2\bar Z+\frac{8 B\log(1/\delta)}{n}.         \tag{TD82}
\]
由凸性 \(E e^{-Z/B}\le1-(1-e^{-1}) EZ/B\)，所以 \(\Pr(\bar Z\le EZ/2)\le e^{-n EZ/(8B)}\)，即得。可将 TD82 的右端从 \(1+\sigma\) 中减去，截到 \([0,1]\) 后开根，给 TD71 的置信下端。这里 \(e\) 是自然常数。试函数须在验证样本以外选定，有限置信界不能单独证明无限层结论。TD81 的线性份数未计算学习整个 \(P\)、生成已知辅助对、大规模变换或穷尽物理层的代价。


## 13　回到原作用，单圆的两种新试验各有什么硬限制

固定 TD35 的 \(\alpha,\nu\)，沿同一有限形状的原格加细。TD35–47 对 TD20–21 的两个**固定**空间盒和时长 \(t_0\) 也成立。证明只用各轴格长均和 \(k\) 同阶，\(\beta\asymp\log k\)，真实普通单面作用及 DX6；此时 \(V\) 换成该盒实际空间格点数。下述常数可依各固定形状。两种试验按各自的 \(S\) 行走，都留住各自的保留变量。

### 13.1　任意辅助片分布都要搬动大量原磁场

先在 TD67 中允许**任何独立的**辅助片对概率律 \(w\)，不要求由某个 \(R\) 给出。记原场连同辅助片的起点律为 \(\nu_+\)，\(\nu_-=S_*\nu_+\)。设 \(\Gamma_c\) 是两份全场的非负次耦合，边缘分别被 \(\nu_+,\nu_-\) 支配，保留片 \(X,Y\) 相同。只算主圆上的磁场。以任一张主圆保留片为相对时间零，在主圆上用 §7.1 的各中心读数。则有常数 \(b,c>0\)，除 \(\Gamma_c\) 质量至多 \(C e^{-cN_{\min}}\) 外，**两张保留片两侧的每一层**都有
\[
      \sum_{\mathbf x}|\Delta\phi_{r,\mathbf x}|\ge b V,
                      \qquad 1\le |r|\le R_* .                     \tag{TD83}
\]
常数与 \(w\) 无关。这里在次耦合的两端分别读主圆隐藏边。

**证法。** 先固定一个正向间隔及 TD35 的一组 \(N_s\) 个中心。任选其中至少 \(N_s/2\) 个，并将相应隐藏层磁场读数按宽 \(\lambda\) 的区间量化，各区间原点任意，\(\lambda<c_0/8\)。写 \(z\) 为这组量化结果，\(p(X,z)\) 为只在一只普通主圆上取的联合密度，可就 \(X\) 取共同支配测度。令
\[
                  K(X,z)=\sqrt{p(X,z)} .
\]
两只独立主圆交换 \(X\) 后，在这个边缘的亲和度恰为 \(\operatorname{Tr}(KK^*)^2\)。虽然这次把两张保留片都换了，TD38 使用的其中一张必翻转配对号。TD36 的证明对所选子组仍成立，量化只使每项误差至多 \(4\lambda\)。故按量化后的和式正负分成两集，各有一侧质量指数小，两次 Cauchy 给
\[
     \operatorname{Tr}(KK^*)^2\le C e^{-cN_s},\qquad
     \int\!\sqrt{p(X,z)w(Y)p(Y,z)w(X)}
       =\langle\sqrt w,KK^*\sqrt w\rangle
       \le\sqrt{\operatorname{Tr}(KK^*)^2}.
                                                                    \tag{TD84}
\]
第二式对 \(X,Y,z\) 全部积分。若 \(w\) 未给密度，就对 \(w\) 加主圆片边缘的和取密度。归一后 \(\|\sqrt w\|_2=1\)。于是无论用何辅助对，次耦合中这组量化隐读数完全相等的质量至多 \(C e^{-c'N_s}\)。因为在相等集上投影后所得共同质量不超过两边缘密度的逐点最小者。

先固定所有量化的偏移。若至多 \(\eta N_s\) 个中心的量化读数不等，枚举去掉的中心集合，所需次数至多 \(\exp[N_s(-\eta\log\eta-(1-\eta)\log(1-\eta))]\)，可由二项展开得。取 \(\eta>0\) 足够小，仍有指数界。再独立均匀地移动每个量化区间的原点一个区间宽度。给定两个读数，不同格的概率至多为两者的差的绝对值除以 \(\lambda\)。若原始读数差绝对值总和不超过 \(\eta\lambda N_s/2\)，至少一半偏移选择会使不等数不超过 \(\eta N_s\)。积分后同样排除此事件，质量至多 \(C e^{-cN_s}\)。最后按 §7.1 平移中心组、两向时间取并，并在两张主圆保留片各做一次，证 TD83。

于是 TD67–70 的带符号判别，即使试核已经精确，若每条正路都留有某个上述时间层只改变少量磁场，就不可能成功。记 \({\cal A}_{\rm path}\) 为正反路亲和度，\(\gamma=\int\min(dF_+,dF_-)\)。投影到同一保留片的首末两份全场得一份次耦合。若 \({\cal H}\) 为 TD83 同时成立，Cauchy 给
\[
 \begin{aligned}
 {\cal A}_{\rm path}^2&\le\gamma(2-\gamma),\qquad
 \gamma\le F_+({\cal H})+C e^{-cN_{\min}},\\
 F_+({\cal H})&\ge 1-\sqrt{1-{\cal A}_{\rm path}^2}-C e^{-cN_{\min}}.
 \end{aligned}                                                      \tag{TD85}
\]
TD77 的确定变换也一样，第二份全场取 \((z,u')\)。若 \(F_+({\cal H})=0\)，则 \({\cal A}_{\rm path}\) 指数小，TD69 两种观测的均值模均至多 \(2{\cal A}_{\rm path}\)。若要 TD81 中 \(\sigma=1/m,\ E Y_R\ge1-O(1/m)\)，由 \(E Y_R\le(1+\sigma){\cal A}_{\rm path}\) 得几乎每条正路都要在所有这些层作相应改动。这个结论在精确试核下仍成立，与寻找标签的代价无关。

固定正反混合律的慢扫也有同一下端。取最优二分事件 \(D=\{d\nu_+\ge d\nu_-\}\)，平稳律 \((\nu_++\nu_-)/2\) 在 \(D,D^c\) 上分别被 \(\nu_+,\nu_-\) 支配。若保持平稳律及保留片的更新每一步必有一层达不到 TD83，则任一步由 \(D\) 转到 \(D^c\) 的平稳质量至多 \(C e^{-cN_{\min}}\)，直接对该次转移限制到这件事使用 TD83。逆向流量相同。初始二分的错误也由 TD84 指数控制。按 TD49 的符号比较，仍需指数多步才能减去固定比例。这一处没有假定 \(w\) 自身有局部结构。

### 13.2　平移标记上端为何会在一附近停住

现在专看 TD74。记 \(D_g\) 是平移 \(g\) 在空间周期格上的最大坐标距离，\(R_{\max}=\lceil\max(R_*,s_0)^{1+\nu}\rceil\)。对 \(D_g>C_p R_{\max}\)，在原圆上固定一个 \(r\) 和 \(s\)，令
\[
       m_s=\exp(-\sigma_s^2/2),\qquad
       T_b=(\phi_{0,b}-m_s)(\phi_{r,b}-m_s).
\]
第一片是被平移的保留片。在空间选 \(N\asymp V/R_s^3\) 个中心，使 \(b\) 和 \(b+g\) 处的两批四维盒都互不相交。可每选一个中心就去掉以它和它的正负 \(g\) 平移为中心、半径 \(C_p' R_s\) 的区域。每步去掉至多 \(C_p''R_s^3\) 个格点。平移的取向按 \(g\) 或 \(g^{-1}\) 选择，均可如此选。对原始配对，TD39、TD45–47 给各中心条件均值平均至少 \(3\gamma_*/4\)，除概率 \(C e^{-cN}\) 外成立。若只将第零片平移 \(g\)，则两因子分属不同盒，给盒外后独立，各自均值的误差仍由 TD39 控制。因每项有界，乘积的条件均值平均绝对值至多 \(\gamma_*/4\)，同样只除指数小集。这里可再增大固定 \(s_0\) 和起始 \(\beta\)。再对条件独立的组求指数矩，得
\[
 \Pr_{\rm 原}\{\sum T_b\le 5\gamma_*N/8\}
 +\Pr_{\rm 只移零片}\{\sum T_b\ge 3\gamma_*N/8\}
               \le C e^{-cN}.                                    \tag{TD86}
\]
第二项只在读数中移零片。两份律下都使用普通原圆的盒外估计，没有向改接后的未知边界索取独立性。

在保留 \(x,z,g\) 的任一次耦合上，两端的第零片相同。除指数小的公共质量外，TD86 迫使 \(\sum_b |\Delta\phi_{r,b}|\ge\gamma_* N/8\)。照 TD49a 对所有平移、两侧的 \(r\) 求并，得到 TD83 在被平移这张片两侧的版本，常数改小。记这一事件为 \({\cal H}_g\)。因此对任何保留这些片的平移试验，若每条正路必有一个上述时间层的总变化小于 \(bV\)，即 \(F_+({\cal H}_g\mid g)=0\) 于所有远平移，则由 TD85 对给定 \(g\) 的两条路，
\[
 \boxed{\quad
 1-\widehat\Gamma\le
 \frac{|\{g:D_g\le C_p R_{\max}\}|}{|{\cal G}|}
      +C e^{-cN_{\min}}=:\epsilon_k\longrightarrow0 .
 \quad}                                                            \tag{TD87}
\]
近移项对目标纵向群是 \(O(R_{\max}/k)\)，对参考三轴群是 \(O((R_{\max}/k)^3)\)。这里分组后用的是两路条件亲和度，最后再对均匀 \(g\) 求和。正路单边的 \(\operatorname{sech}\) 期望无须在每个 \(g\) 上都单独等于该条件亲和度。

**实际的单尺度削枝。** 即便有最优的 \(R,t,f\)，仍有
\[
 \begin{aligned}
 L_{\rm var}
   &\ge\frac{\widehat\Gamma-\Gamma}{\|A\|_{\rm op}^2}
    \ge\frac{1-\Gamma-\epsilon_k}{\|A\|_{\rm op}^2}\\
   &\ge 1-K_{\rm 该盒}(1)\epsilon_k .
 \end{aligned}                                                      \tag{TD88}
\]
第一行因为 TD75 的残差根号内至少为 \(\widehat\Gamma-\Gamma\)，第二行用不带标记的首向量，\(1-\Gamma\ge\|A\|_{\rm op}^2=1/K_{\rm 该盒}(1)\)。此处 \(K_{\rm 该盒}(1)\) 是 \(k\) 步时间本身的归零热和。对 TD21 的每个固定正物理时长及固定有限空间测量，原限有正时间热和有限上端，故这样的路径给 \(L_{\rm var}\ge1-o(1)\)，绝达不到 \(1/2\)。例如把全部工作放在时间键、完全不改紧邻层的空间规不变量，或只在厚度小于 \(\beta^\alpha-1\) 的两侧带内对任意多原边作联合变换，均落在被排除范围内。每步只改一部分而整个路径终点已覆盖所有层时，不能用这一结论代替对路径整体的检查。

TD83–88 是对上端做法的原作用限制，没有推出纵标记最大根接近一。它们不禁止足够深的改权路、全局运输或其他上端方法。即使把 \(\alpha\) 取到接近 \(1/8\)，这里控制的物理距离仍趋零。


把 TD87 中“每条路”的假设放宽，还得到必要的正路比例。记
\(p_{\rm move}=F_+\{D_g>C_pR_{\max},\ {\cal H}_g\}\)。
对每个远平移用 TD85，再按 \(g\) 用 Cauchy，缩小 \(\epsilon_k\) 中的正指数常数、增大倍数后有
\(1-\widehat\Gamma\le\epsilon_k+\sqrt{2p_{\rm move}}\)。写 \(\lambda=\|A\|_{\rm op}^2\)。若 \(L_{\rm var}\le\ell\) 且 \(0\le\ell<1\)，TD88 的第一步给
\(1-\widehat\Gamma\ge1-\Gamma-\ell\lambda\ge (1-\ell)\lambda\)。故
\[
 \boxed{\quad
 p_{\rm move}\ge \tfrac12
       \big[(1-\ell)/K_{\rm 该盒}(1)-\epsilon_k\big]_+^2 .
 \quad}                                                            \tag{TD89}
\]
若固定正时间热迹在本张表有上端 \(K_*\)，则 \(L_{\rm var}\le1/2+o(1)\) 迫使 \(\liminf p_{\rm move}\ge1/(8K_*^2)\)。所有这些比例只在给定有限物理盒加细时取限。若还要改变同表分支或纵长，未承诺 \(K_*\) 沿它们一致。


## 14　离线复算及结论边界

项目根目录运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-thread162/check.py
~~~

只用 Python 3 和 NumPy，固定输入、单线程，不写缓存，无外部取数。脚本从自身位置核对 91 个式号及 12 个不同的本地相对引文。主要检查如下。

* 90 组正核、静态表及带交换标记的分块核。逐项枚举圆、遮罩、抹号和分母，其中 40 份常规表有严格的抹号损失。117 组单片划分另逐次检查 TD57 的中心选择不等式、TD60 的算子平方根和 TD56 的两项同除，60 组同时多类且误差非零。
* 二态、每圆四步、两只圆。对 16 种保留片和 16 种隐坐标，按独立内窗和有限逐根扫两种方式，逐项累计 \(2\cdot16^6=33\,554\,432\) 份有向路。核对路径正反权比、带号条件投影、TD27 和 TD63–65。三角判别量按保留片、独立内窗、有限扫依次约为 \(0.00070386272,\ 0.094816885,\ 0.094985401\)。窗数刻意取小，检验方向和符号。
* 周期格上 14,406 个二形式分量检查 \(d,d^*\)、Hodge 分解和 37 步余项。确定的非交换单位四元数配置另作任意逐点换规并对原作用、搬运磁面作中心差分，检查 TD43–44 的符号及余差随尺度的变化。八组空间 Fourier 网格及时间周期和检查 TD45–46。没有把有限网格的正数当作统一的概率下端。
* 完全图小例直接对角化，较大例用两种奇异平面的二阶矩阵及正交补复算。取 \(N=10^{32}\) 时，\(V_0\simeq0.0001892284\)，关联对的 \(G\simeq0.5\)，TD53 下端约 \(4.393142\cdot10^{27}\)，与 \(Na/d\) 之比约 \(0.9999121\)。
* 36 组带三阶平移的正核，核对 TD66、TD69、TD71、TD74–81 的标记、试投影、带权辅助片和可逆分块映射。将每个离散隐值增广为一个小区间，再按两组累积分布的**区间交叠长度**作共同坐标积分。12 组用正确分块比例，24 组偏离正确比例且有严格额外亏量。另用 48 组小表检查 TD84 的两次亲和度、TD85 的公共质量界和 TD88–89 的代数方向。
* 加入一个有限群的周期格。取 \(Q_8=\{\pm1,\pm i,\pm j,\pm k\}\)，纵向两点成环，每点一条横向自环。树规后两根纵边为 \(1,U\)，横边为 \(V_0,V_1\)。按同时共轭取 176 个规轨道，规轨道质量记为 \(p_a\)。平移把 \((U,V_0,V_1)\) 送到 \((U,V_1,UV_0U^{-1})\) 所在的轨道。磁面价为 \(M_a=2-\Re(V_1V_0^{-1})-\Re(UV_0U^{-1}V_1^{-1})\)。若 \(s,t\) 为边的起点终点，矩阵取
  \[
   T_{ab}=\sqrt{p_ap_b}\,e^{-\beta(M_a+M_b)/2}
       \frac1{64}\sum_{g_0,g_1\in Q_8}
       \prod_{e}\exp\{-\beta[1-\Re(a_e g_{t(e)} b_e^{-1}g_{s(e)}^{-1})]\}.
  \]
  令 \(g\) 为非平凡平移，\(T^g_{ab}=T_{ga,b}\)。时间四步，保留对径片后的非平凡平移亲和度为 \(\langle A,A^g\rangle_2\)，直接平移且不动另两张片的亲和度为 \(\|(\sqrt{T\circ T^g})T\|_2^2/Z_4\)，其中 \(\circ\) 和外面的平方根均逐点。再和恒等平移等权平均。三组 \(\beta=0.5,1.4,3.2\) 均检查了全标记重数、首根及 \(Q^4\)。在 \(1.4\) 时，\(\Gamma\simeq0.00011525459\)，不动另两张片的上端约 \(0.0040613305\)，\(Q^4\simeq0.0001016731\)。有限群上的这次换接已先积去时间键，不能代替连续群原场的路径估计。

**仍缺的原上端。** 对 TD54 或 TD71，需要沿同史原限证明一整条后尾上的好报号或好试投影确实存在。有限路可在每格逼近目标，若要实际估算还需压低成本。对单尺度 TD75，需要在实际参考盒和由它选出的有限纵长目标盒上控制共同下分母和标记残差。TD35–49b、TD83–89 说明若尝试用局部消去来完成这两件事，沿时间至少要处理哪些层。当前还没有从原四维作用证明相应的长距离估计，也未由有限格复算推出指定相共同正隙。

