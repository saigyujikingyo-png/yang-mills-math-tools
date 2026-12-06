# mirror-axis 固定版独立审阅

固定提交：90ed7a23426118a26f30f19294134fd08e909d19。时间：2026-12-03，19:11 UTC 发行。
上游 mirror-state 固定提交：c4e6da85b88489c665ac2520fbe6a6a4f96969c5。

本次完整阅读本包 README、AUDIT、JUMP、WIDTH、ODD、ADJACENT，另读上游 ordinary-axis（corner-team/seed19-sources）、DIAGONAL、SPECTRUM、ODD、INNOVATION 和 README。运行 width.py 与 odd.py 的小规模几何、标量、有理模型复算，均通过。没有运行生产链，没有写远端。

## 一、对“全空间成功的影子”的直接判断

**有，而且范围可以精确说清：本轮的部分估计已经直接在同一份无限格 Wilson Gibbs 态上成立，并把整个旧半空间作为预测者；另有任意平方可和空间系数的估计，其常数不随求和盒体积增加。** 它们不是仅在4³、6³两盒上的统计现象。

但这些结论所排除的是某些空间预测和低能权重过大的行为，并未排除谱一直延伸到零。原稿本身给出真实无质量格高斯场对照，其固定两列也能被有限中央空间盒高精度预测。因此，把“全空间常数/全旧半空间”与“全谱正质量”分开计数，是准确评价本轮进展的关键。

以下是按研究稿证明所声明的定理范围。我们已核查关键推理结构与标量预算，尚未对所有无限维条件律、反演和极限步骤完成独立学术级认证；Lean 同样只覆盖有限标量部分。

## 二、量词清单

|结论|态与空间范围|源和时间|实际得到什么|没有得到什么|
|---|---|---|---|---|
|指定态反射、普通轴 Markov 与正转移|固定有限β，同一任意全平移不变无限格 Wilson DLR 态|一般局域原边词；斜墙需辅助高斯|原态本身的普通轴和斜向反射结构；零能空间为平移不变域|细化时不同格距、不同热圆与无限格态的误差比较|
|四维谱密度与逆矩|真正无限格；各固定β|宽W交换奇局域词g；空间系数任意ℓ²|2160W⁴密度上端，7146W⁴空间求和逆矩上端|空间零动量单一纤维的任意赋值；正谱隙|
|整个旧半空间预测|真正无限格；旧域可含该侧全部空间和时间|宽W交换奇局域词，分隔n≥20|预测平方≤99(W/n)⁴原平方|包围新词的多个半空间简单相加；有限热圆直接沿用|
|两列共同逼近|任意上述无限格态；或足够大普通空间周期真空；或足够大偶时间圆|v=sgn(Pxz−Pyz)，仅第1、2格时间；全部复系数同时|显式宽度W的中央多项式字典逼近最弱时间组合|Ward剪切源；任意晚阶；固定物理h下a→0|
|紧邻旧半空间的新信息份额|真正无限格，旧信息仅在同一中央片|相同两列、相同真实Gram分母|新盒取回>.9998D|一次时间传播收缩因子；每个空间层都提供共同正下端|

注意字母碰撞：本包的
\[
s=\max(1,\beta/3)
\]
只是耦合常数的预算尺度，**不是此前 buffered-face 的缓冲格数 \(\tau/a\)**。

核心来源：[README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/README.md)、[AUDIT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/AUDIT.md)、[上游 README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/mirror-state/README.md)。

## 三、JUMP 的实质：确实控制两列最弱组合，而非逐列正数

固定
\[
v=\operatorname{sgn}(P_{xz}-P_{yz}),\qquad
Y=a v_1+b v_2,\qquad |a|^2+|b|^2=1 .
\]
无限时间的目标为 \(m=aPv+bP^2v\)。有限圆必须用
\(m=E[Y\mid X_0,X_{N/2}]\)，不能删掉对径端片。研究稿得到
\[
D=\|m\|^2\ge 2^{-330000s}.
\]

它并非从两条对角范数下界直接推出矩阵下界。主要结构为：

1. 高斯中间墙允许对空间多项式g构造有限级数的反热试词
   \[
   L_g=(e^{-\Delta/(2\beta)}g)(G/\sqrt\beta-A_0).
   \]
   精确条件积分把它还原为另一侧的g，不对未知真空波函数作逐点除法。
2. \(|a|\) 很小时，用第一列范数与二步配对控制第二列，再逆三角。
3. \(|a|\) 不小时，取
   \[
   g=T_n(u)T_{n-1}(w)-T_{n-1}(u)T_n(w),\quad
   n=\lceil1024s\rceil.
   \]
   两条不共面的私有边分别只读取u、w；第一列的符号源在角变量上有真跳跃，第二列在这两条第一片边上没有该跳跃。
4. 同一角权下的复移线得到第一列配对至少 \(2^{-70s}\)，第二列至多 \(2^{-200s}\)。因此两列不能在此测试上完全抵消。
5. 反热二矩上端 \(2^{163940s}\) 和配对下端合起来付出最终极小的Gram下界。

我复查了 Chebyshev 三角恒等式、两私有边不共面、同一归一化角权、反热单项式 Hermite 二矩预算及最终指数相乘。未见直接数值矛盾。最需要进一步专家核查的是角度移线中条件化与积分顺序，以及它对任意指定态的上游整墙依赖。

这个源的符号跳跃被明确用于证明有限时间表不退化。不能不经重新证明就换成原Ward应力张量。

来源：[JUMP](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/JUMP.md)。

## 四、WIDTH 的实质：熵的边界费用被转成显式预测宽度

令
\[
L=2^{\lceil50000000s\rceil},\qquad W=2L.
\]
中央盒 \([-L,L]^3\) 内每条边次数至多 \(L^8\) 的规范不变、x/y交换奇多项式，构成有限字典 \(\mathcal G_W\)。文稿给出
\[
\|m-\Pi_{\mathcal G_W}m\|\le2^{-40000s}\sqrt D
\]
对全部复系数同时成立。

证明链不是单纯再用紧性，而是：

- 用真实三片边缘在有限截面逐段串联，得到辅助律ν。它保留每段三片边缘，**不预设ν已经是原DLR律**。
- 相对于自由端参考，真实律与ν均付边界阶相对熵。216色不交窗口把总熵摊到一个局部接缝，得到
  \[
  \min_c d_c<2^{20}s/L.
  \]
- 用完整内部磁面作为加权投影参考，使外场仍为线性函数。最高片先有限次数投影，再有限维反演一个时间电核。
- 两次反演的函数上端依次增长到 \(2^{2361252s}\)、\(2^{24406158s}\)。这是真实的逆问题放大费用。
- Pinsker将局部缝缺陷乘上这一放大因子。取 \(\log_2 L=50000000s\) 足以让总差仍很小。
- 最后用正多项式球面核将中央条件均值近似为有限多项式，并以 **同一** JUMP Gram 分母归一。

有限圆对应式(6)的等号之所以成立，是反射目标保留两张端片。原场在圆上仅给中央片条件化一般不足。最后的有限中央预测词虽不读对径片，误差与双端目标比较。

### 巨大宽度的含义

在β=2.299188、2.510363，两者均s=1，得到
\[
W=2^{50000001}.
\]
它是一个可以逐项核算的**充分上界**，不是最小必要宽度，也不是实际构造出的可测表。其价值是将“存在某个有限W”升级为“给出显式依赖和完整反演账本”。数值上没有执行可行性。

随β→∞，该充分宽度至少按所给公式指数增大；更关键的是固定物理时距的两列会从1、2格变成增长的格步数，届时反演次数、空间支架和Gram分母全部要重算。当前证明没有给一个固定物理宽度。

来源：[WIDTH](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/WIDTH.md)。

## 五、ODD 的实质：全空间解析界，但保持零质量的可能

### 5.1 全频和空间求和

对交换x,y变号的局域g，在斜法向条件谱上，足够晚的Fourier系数 \(c_j\le0\)。Poisson正则化的非负性给
\[
\sum_{j\ge w}|c_j|\le(2w-1)/2,
\]
进而条件密度上端 \(4w-2\)，并保留
\(E|\sin(wq/2)|^3\ge1/(2\sqrt2)\)。

再与普通轴的条件密度界组合，保留折叠双覆盖，得到
\[
f_4\le2160W^4,\qquad f_3\le767W^3.
\]
时间正负两尾与时间偶/奇分解给
\[
\sum_{j\ge0}\langle[g_b],P^j[g_b]\rangle
 \le7146W^4\|g\|_{\rm raw}^2\sum_x|b_x|^2 .
\]

这里可以取任意大的有限空间盒、按体积平方根归一的系数表，也可以经闭性取任意ℓ²表。右侧不带空间盒体积。**这是一项真实的空间体积一致估计。** 它控制一个逆矩，不把正能谱支持从0附近挖空。

### 5.2 99(W/n)^4从哪里来

在每个切向动量p，完整四维密度给一个ℓ²多项式矩上界。不是只用粗逆矩，而是测试随p选择的几何列
\[
a_j=\sqrt{1-b^2}\,b^j,\qquad
b=\min(e^{-h(p)},\sqrt{n/(n+1)}).
\]
由正谱区间上的最大值，得到
\[
\int\lambda^{2n}d\nu_p
 \le2160W^4\max_{E\ge h(p)}(1-e^{-2E})e^{-2nE}.
\]
联合三动量格锥给 \(h(p)\le r\) 的Haar体积至多 \(r^3/50\)，把上式积分得到
\[
\|\Pi_A g\|^2\le99(W/n)^4\|g\|_{\rm raw}^2,\qquad n\ge20.
\]

因此旧域A即使读取该侧全部空间和时间，也不能无限精确地预测一个远处、宽度固定的交换奇词。这是比固定有限预测词族更强的上端。

n与W的比值有具体意义：n=10W时上端.0099；n=64W时上端99/16777216，约 \(5.90\times10^{-6}\)。距离不随W扩大时，上界可以平凡到大于1。

来源：[ODD](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/ODD.md)。

## 六、ADJACENT：>.9998不是时间收缩率

旧域限制在同一中央片A⊂X0时，塔式性质给
\[
\Pi_A m=\Pi_A Y.
\]
直接对原始两时间词Y使用宽度2的ODD估计，比先对巨大字典词g估计更省：
\[
\frac{\|\Pi_A m\|^2}{D}
\le\frac{3168}{n^4D}.
\]
因 \(D\ge2^{-330000s}\)，取
\[
n_0=2^{\lceil82500s\rceil+6}
\]
即可使此项小于.000189。与WIDTH误差合并，包含中央盒的新域J满足
\[
\|(\Pi_J-\Pi_A)m\|^2>.9998D.
\]

当n=L+1，整个旧半空间可贴到中央盒左侧，没有额外空带。但源到该旧半空间仍隔着约L的巨大距离；“紧邻”描述的是旧域与新盒边界，不表示近距离旧信息也已失去预测力。

逐层分解有 \(\sum_i B_i\succeq .9998I_2\)。二维PSD代数保证至多两处前缀增量共同给
\[
\sum_{i\in\{j,k\}}\|Q_i m\|^2\ge .4999\,\|m\|^2/K,\qquad K=L+n.
\]
这个下界随K缩小。每个Qi都使用完整此前前缀，不等于只读两张裸层；位置允许依赖实际Gram矩阵，但必须对同一表全部系数同时有效。原稿对此量词区分正确。

来源：[ADJACENT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/ADJACENT.md)。

## 七、无质量对照为什么仍通过

四维无质量最近邻自由场取空间差分
\[
v=\phi(e_x)-\phi(e_y).
\]
中央片动量测度为
\[
d\mu(p)=\frac{|e^{ip_x}-e^{ip_y}|^2}{2\sinh E(p)}
                  \frac{dp}{(2\pi)^3},\quad
E(p)=2\operatorname{arsinh}\frac{\sqrt{\sum_i2(1-\cos p_i)}}2.
\]
E(p)在p→0时趋零，所以仍无隙。空间差分抑制低动量权重，却不消除任意小正能量。

对固定两列λ、λ²，两个不交动量盒给Gram最小值下端
\(1/214990848\)。把这两个时间乘子用空间格Laplacian的有限次数多项式逼近：
- 次数1536、盒宽3074即可使最坏相对平方误差<.01；
- 次数4864、盒宽9730即可使最坏相对范数误差<.01。

这是一份具体、保留全部两列组合的对照，而非只说“有限数据有局限”。固定有限时间表的空间预测成功本来就与无质量兼容。时间一起向晚处移动时，低能动量越来越重要，必须控制所需W怎样增长。

来源：[ODD 第4节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/ODD.md)。

## 八、从本轮工具到时间动力学的一条可直接接上的条件式

下面是本审阅独立整理的标准投影推论，不声称新Wilson动力学定理。

在同一无限格态与同一交换奇源上，令 \(m_N=P^Nv\)。假设在第N阶，有中央、交换奇、宽 \(W_N\) 的有限词空间，其正交投影 \(g_N\) 满足
\[
\|m_N-g_N\|\le\epsilon\|m_N\|,\qquad \|g_N\|\le\|m_N\|.
\]
这里必须明确使用**时间**半空间，不把任意旧空间半侧投影等同于时间转移。令
\[
\mathcal A_r=\sigma(\text{原场中完全位于 }t\le-r\text{ 的链接}),\qquad r\in\mathbb N .
\]
它含整张时间片 \(X_{-r}\)。普通轴整墙Markov定理给定 \(X_{-r}\) 后使两臂条件独立，故对中央片的规范不变词 \(g_N(X_0)\)，
\[
E[g_N(X_0)\mid\mathcal A_r]
 =E[g_N(X_0)\mid X_{-r}]
 =(P^r g_N)(X_{-r}).
\]
最后一步来自原单片Markov算子的定义，且平稳性给相同的二范数。空间x/y交换奇性与此时间轴对易，ODD的假设仍保留。于是
\[
\|P^r g_N\|^2
=\|\Pi_{\mathcal A_r}g_N\|^2
\le99(W_N/r)^4\|g_N\|^2,\qquad r\ge20.
\]
这一步只在当前真正无限格、全时间平稳态中调用；有限偶圆存在另一绕行臂，不能直接照搬。

再用P为收缩，得到
\[
\boxed{
\frac{\|P^{N+r}v\|}{\|P^Nv\|}
\le\epsilon+\sqrt{99}(W_N/r)^2,\qquad r\ge20.
}
\]

证明只有三步：
\[
\|P^r m_N\|
\le\|P^r(m_N-g_N)\|+\|P^r g_N\|
\le\epsilon\|m_N\|+\sqrt{99}(W_N/r)^2\|g_N\|.
\]
若用的g并非正交投影，应将最后项另付 \(\|g_N\|/\|m_N\|\)，不能省掉原始成本。

选整数 \(r=\lceil10W_N\rceil\)、ε≤.1便得到一个小于.2的时间范数收缩。于是最有信息量的新任务是：**在晚态上，获得固定误差需要多宽W_N，以及这个宽度在物理细化中如何换算。**

### 8.1 固定宽度只需无界子列

若无界子列 \(N_\ell\to\infty\) 上 \(W_{N_\ell}\le W_*\)，固定
\[
r_0=\lceil cW_*\rceil\ge20,\qquad q=\epsilon+\sqrt{99}/c^2<1
\]
即可使该子列的范数比至多q。对v的正谱测度，设 \(\rho=\sup\operatorname{supp}\nu_v\subset[0,1]\)，则
\[
\frac{\|P^{N+r_0}v\|}{\|P^Nv\|}\longrightarrow\rho^{r_0}.
\]
因此 \(\rho^{r_0}\le q\)，该源的格质量下界为
\[
\Delta_{\rm lat}\ge-\log(q)/r_0>0.
\]
这不要求每个晚阶都通过，但要求同一个固定r0、同一源和同一态。

### 8.2 增长宽度的递推需要所有大阶或一个受控推进序列

假设对**每个**整数 \(N\ge N_0\) 都有上述逼近，且
\[
W_N\le C(1+N)^\alpha,\qquad 0\le\alpha\le1.
\]
取c使 \(q=\epsilon+\sqrt{99}/c^2<1\)，并使cC≥20，令
\[
r_N=\lceil cC(1+N)^\alpha\rceil,\qquad
N_{j+1}=N_j+r_{N_j}.
\]
同一源满足 \(\|m_{N_j}\|\le q^j\|m_{N_0}\|\)。记 \(A=cC+1\)。

当 \(0\le\alpha<1\)，函数 \((1+N)^{1-\alpha}\) 的凹性给
\[
(1+N_{j+1})^{1-\alpha}-(1+N_j)^{1-\alpha}
\le(1-\alpha)A.
\]
对 \(N_j\le N<N_{j+1}\)，P收缩使 \(\|m_N\|\le\|m_{N_j}\|\)，故
\[
\|m_N\|\le q^{-1}\|m_{N_0}\|
\exp\!\left[
-\frac{|\log q|}{(1-\alpha)A}
\big((1+N)^{1-\alpha}-(1+N_0)^{1-\alpha}\big)
\right].
\]
α=0为指数界；0<α<1仅给伸展指数上端。这类上端与谱隙为零兼容。

当α=1，有
\[
1+N_{j+1}\le(1+A)(1+N_j),
\]
同理只得到
\[
\|m_N\|\le q^{-1}\|m_{N_0}\|
\left(\frac{1+N}{1+N_0}\right)^{-|\log q|/\log(1+A)}.
\]
若只有一个稀疏且不受控的晚阶子列，不能直接推出这些全时间伸展指数或幂律结论。

当前WIDTH只处理第1、2格固定表，完全没有给上述无界阶条件。固定有限时间指标集存在一个W，与所有晚阶共用一个W，是不同的量词。

连续匹配时一步P对应时间a，所得物理下界为
\[
\Delta_{\rm phys}\ge-\log(q)/(a r_0).
\]
因此需要同一匹配源、相同真空提取、q统一低于1，并控制物理延迟 \(a r_0\)；并非要求格步r0在a→0时保持常数。当前巨大W公式没有提供这项物理尺度控制。

这使“下一步逼出动力学”有了一项明确可测、可证、可反驳的对象：晚态的相对空间逼近宽度，而不是继续单独提高固定两列的99.98%份额。

即使最终在该符号源上闭合，连接到连续Ward剪切及全谱覆盖仍需另付。

## 九、仍需严肃外部核验的证明节点

1. 普通轴时间规后有限边指数核的单射性如何从共同条带边缘恢复全部条件律。
2. 有限截面交替/同向串联的内部极限与相对熵下端，是否确实推出无限拼接律的DLR。
3. 先得提升DLR、再恢复独立高斯条件机制的顺序；不能提前假定。
4. 周期消除依赖键正性，随后把斜镜移入原带；不能只由局部拆面或极端性推全墙独立。
5. JUMP的复杂角积分与WIDTH两层反演对态、空间边界的统一性。
6. ODD的满测动量集合、双覆盖及物理谱与原场谱的换接。

本次在这些步骤中检查了论证的输入输出及关键计费，没有把标量脚本通过当作无限维证明自动通过。

## 十、复算记录和固定来源

width.py通过：patch 7/44/135，完整立方边12/144/540，216色；反热二矩指数163940、Gram指数328314；两层反演输出指数2361252、24406158；局部缝费用指数−593830。

odd.py通过：2160/767/7146/99常数；5292项有理几何列核验；无质量误差分数
48977602560/5580787292161 < .01，
9795520512/112036974930125 < .0001。

本轮来源：
- [README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/README.md)
- [AUDIT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/AUDIT.md)
- [JUMP](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/JUMP.md)
- [WIDTH](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/WIDTH.md)
- [ODD](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/ODD.md)
- [ADJACENT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/ADJACENT.md)

关键上游：
- [普通轴完整证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/corner-team/seed19-sources.md)
- [指定态斜镜证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/mirror-state/DIAGONAL.md)
- [联合谱与零能域](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/mirror-state/SPECTRUM.md)
- [固定时间表共同响应](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/mirror-state/INNOVATION.md)

