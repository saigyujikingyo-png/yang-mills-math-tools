# 一次横向位移、空间反射与局部预测的下端

接[有限角布局和条件揭示](seed10-explore.md)式 (2)–(8)。本稿给出三个可分开检验的结论。

* **普通圆即可读。** 空间反射给局域探针平移族的统一上界。用同一张普通 Wilson 圆读源与片上试探量的交叉项，可直接下控位移损失，见 (5)。无需另外复制条件臂。
* **尾端可留空。** 对原逐层预测分配及协变的部分分配，用一个固定物理位移 R 和中心带内的正下端即可。公式 (11) 不用带外二阶矩，保留全部分配时恢复 \(\Delta\ge1/(4L)\) 的锐常数。
* **有限角的横向二阶矩可还原。** 在原两极限后、\(T=o(q\log T)\) 时，有限 q 角读数的热倾斜满足 \(T E P_1^2\to\Delta\)，见 (13)。任意固定的有限距离表仍可被两套谱底不同的正自由场精确匹配。

所有下端还要在同一实际提取的晚时序列上保留。旧档只作有限格的代数校验，未获得这个动力学输入。

## 1　同一个有限格上的对象

时间偶周期，正负半圆交界两片的全部切向边记作 \(\zeta\)。正侧有限源向量 F 含上游的 \(\sqrt{w_{j,q}}\)、平面零角平均和垂向差，\(m=E[F\mid\zeta]\)。以下也适用于任意平方可积的正侧有限源。写 \(U_j\) 为第一空间轴平移 j 格，M 为这一轴的格数，a 为格距。时间反射使两臂给定 \(\zeta\) 后条件独立，从而
\[
 D=\|m\|^2,\qquad C_k=\langle m,U_km\rangle,\qquad
 D-\operatorname{Re}C_k=\tfrac12\|(I-U_k)m\|^2 .                    \tag{1}
\]
D 及 \(C_k\) 均为相应反射配对。星号和时间反射的标签依上游约定，文中内积对第一项共轭。\(D>0\) 时令 \(x=ka,\ h=x/\sqrt T,\ \mathcal L_k=2(1-\operatorname{Re}C_k/D)/h^2\)。按固定 q 先细化、再扩盒，最后取 \(x\to R\) 的上游序列 \(T_q=R\cot(2\pi/q)\)，有 \(\mathcal L_k\to\Delta\)。这一步只使用[上游式 (3)](seed10-explore.md)及其原格顺序。以下有限格的不等式不假定有隙。

## 2　用空间反射把一批局域探针合在一起

取整数宽度 b，先设 \(M=bn\)，n 偶且至少 4。取 \(\zeta\) 上任意有限组规范不变局域函数 g，第一轴支撑在一个宽 b 的闭格带内，只含带内边及两壁切向边。要求关于带中央的空间镜像为偶，取镜像时按原取向变换链接。可先取实函数讨论，复线性组合用伴随配对。带内允许同时读两张时间片。定义
\[
 g_j=U_jg,\qquad h_j=g_{j+b}-g_j,\qquad
 V_j=\operatorname{span}\{h_{j,\alpha}\}_\alpha,\qquad
 \Pi_j=\text{到 }V_j\text{ 的正交投影}.
\]
对向量源逐分量取同一投影。则在两片的真实 \(L^2\) 空间中
\[
 \boxed{\ \sum_{j=0}^{M-1}\Pi_j\ \preceq\ \kappa I,\qquad
 \kappa=b\,\frac{2n}{n-2}.\ }                                      \tag{2}
\]
若只取一个偏移类 \(j=r\bmod b\)，去掉前面的 b。若 g 只用单个横截面上的切向边，任意 n 的单个偏移类可用 2。当 \(b\nmid M\) 或粗层数为奇数时，可按全部细格位置取 \(\kappa=8b-2\)（\(M\ge4b\)），不额外挑选原格子列。

### 2.1　为什么可在空间轴上使用正转移

将第一空间轴当作转移方向，实际另三轴和全部周期不动。[Lüscher 原文命题 1](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)给出规范转移的正性。在纯 Wilson 情形可直接重做。[OpenAI 数学原稿的有限体积节，第 12–50 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex#L12-L50)用正张量幂展开夹在两个半片磁权之间，并在换轴后保留全迹。此处把单个 \(e^{\beta u\cdot v}\) 在各横截面链接上作同样的展开。沿转移方向的竖链积分是正交的站点规范平均，和电核、横截面磁权都对易。夹乘正磁权后给正、自伴的规范转移。将 b 步合成 S，仍有 \(S\succeq0\)。没对两张时间片的边缘另设局域作用。

对任意一个探针线性组合，记插入整带后的转移为 B。关于带中心的反射使共轭插入对应 \(B^*\)。两个相隔 r 个粗步的探针，\(1\le r<n\)，在四维原圆上的 Gram 系数为
\[
 K_r=\frac{\operatorname{Tr}(B^*S^{r-1}BS^{n-r-1})}
             {\operatorname{Tr}S^n}
     =\int_{[0,1]}(\lambda^{r-1}+\lambda^{n-r-1})\,d\nu(\lambda).
                                                                    \tag{3}
\]
在实本征基中 B 为复对称矩阵，反射也可直接给 \(K_r=K_{n-r}\)。对 S 的两个本征值按大小配对，较大者的 \(n-2\) 次幂、矩阵元模平方及全迹分母收入正测度，\(\lambda\) 为两者之比。重合的 \(K_0=E|g|^2\) 保持原值，相邻带共用的切向壁只计一次。闭带的两壁磁权各取一半。有限格的有界探针显然适用，一般平方可积探针可按反射偶截断后过极限。

### 2.2　对重合项留一个非负余量

设 \(\widehat K(\theta)=\sum_{r=0}^{n-1} K_r e^{ir\theta}\)，\(\theta=2\pi l/n\)。其在 \(\pi\) 处的值非负。将 (3) 在 \(\theta,\pi\) 两档相减，再乘 \(2(1-\cos\theta)\)，得到粗步差的 Gram 符号 \(\widehat H\) 及对角项
\[
 \begin{split}
 \widehat H(\theta)&=2(1-\cos\theta)\widehat K(\pi)
 +4\sin^2\theta\int
 \frac{(1-\lambda^n)(1-\lambda)}
 {(1+\lambda)(1-2\lambda\cos\theta+\lambda^2)}\,d\nu,\\
 H_0&=2\widehat K(\pi)+2\int
 \frac{(1-\lambda)(1-\lambda^{n-2})}{1+\lambda}\,d\nu .
 \end{split}                                                       \tag{4}
\]
零频为零，端点按连续极限。第一式中的分母二次项等于
\(\sin^2\theta+(\lambda-\cos\theta)^2\)，且
\(1-\lambda^n\le n(1-\lambda^{n-2})/(n-2)\)。故
\(\widehat H(\theta)\le2n H_0/(n-2)\)。对每个系数向量重复即为矩阵正序。把单层 H 的零方向剔除并对单层字典正交归一，空间 Fourier 分解即给单个偏移类的合成算子范数平方上界，其伴随给投影和界。b 个偏移类相加得到 (2)。

单横截面时 (3) 可延伸到重合点，幂变成 r 和 \(n-r\)。凸性给 \(H_r=2K_r-K_{r-1}-K_{r+1}\le0\) 对全部 \(r\ne0\) 成立。行和为零，绝对行和至多 \(2H_0\)。不整除时直接用细格的一步空间转移。在 \(b\le j\le M-b\) 有以 \(j-b,M-b-j\) 为幂的 (3)。故 \(2K_j-K_{j-b}-K_{j+b}\le0\) 在 \(2b\le j\le M-2b\) 成立。剩下至多 \(4b-1\) 项各自不超过 \(H_0\)，绝对行和至多 \(2(4b-1)H_0\)。两处绝对行和论证均先对单个线性组合做，再对每一 Fourier 档取矩阵正序。

**反向校验。** 厚带不能直接套用常数 2。八层二态圆取转移 \(S(s,s')=(1+\lambda ss')/2\)，\(\lambda=\cos(\pi/4)\)，\(g_j=s_j+s_{j+1}\)，故 \(h_j=s_{j+2}-s_j\)。由
\(E s_0s_j=(\lambda^j+\lambda^{8-j})/(1+\lambda^8)\)，有
\(\widehat H(\pi/4)/H_0=2(1-\lambda^8)/(1-\lambda^6)=15/7>2\)。
在 (4) 的点态上界中，余量由 \((\lambda-\cos\theta)^2\) 控制。选支撑在它的接触点并消掉 \(\pi\) 档即可构造上述测试。这是把[Claude 公开模自举稿第 2.2 节式 (2.5) 后的正权接触条件](https://hexagonmath.org/pdf/2611.00174v1#page=9)用于本问题的步骤。它检验直接套用 2 的失败，并未声称 \(2n/(n-2)\) 是每个有限 n 的最佳值。

### 2.3　不用条件复制的直接下端

任取片上试探向量 \(v_j\in V_j\)（逐分量），可只读若干 j。由 (2) 和平方配方，
\[
 \boxed{\quad 2(D-\operatorname{Re}C_k)\ \ge\
 \frac1{\kappa}\sum_j E\!\left[
 2\operatorname{Re}\langle (I-U_k)F,v_j\rangle-\|v_j\|^2\right].\quad} \tag{5}
\]
因 \(v_j\) 只读 \(\zeta\)，可把 m 直接换回 F。只取单个位置时也可直接用 \(\kappa=1\)。取全位置得另一种协变分配
\[
 p_j=\|\Pi_jm\|^2/(\kappa D),\qquad
 \ell_j=\frac{[E(2\operatorname{Re}\langle F,v_j\rangle-\|v_j\|^2)]_+}
                   {\kappa D}\le p_j .
\]
该分配可采用随 q 和格距变化的整组字典。要用下节的平移等变性，应保留全部位置对应的投影，允许只估少数 \(\ell_j\)。单个粗偏移类仅对整粗步平移等变。这里证明的是探针的局域支撑，完整的 \(m\) 和逐层预测增量通常依赖远处片值。

## 3　一次位移能推出的二阶矩及有界试验

设 \(E_j\succeq0,\ \sum E_j\preceq I,\ U_k E_j U_k^*=E_{j+k}\)，记
\(p_j=\langle m,E_j m\rangle/D,\ \omega=\sum p_j\)。上游的逐层揭示满足这些条件。每一项是嵌套条件投影之差对所有起点的平均，和为 \(I-P_\varnothing\)。使用几何热浴的版本时，和为 \(Q_\zeta-Q_\varnothing\preceq I\)。保留一部分热浴方差也可以，但保留规则要随位置平移。若只取得若干位置的下端，可让完整分配保留在证明中。式 (2) 给出的 \(E_j=\Pi_j/\kappa\) 也适用。

把剩余的 \(I-\sum E_j\) 作为不随位置移动的一个结果，对每个正算子用 Cauchy，得到
\[
 c=\frac{|C_k|}{D}\le
 1-\omega+\sum_j\sqrt{p_jp_{j-k}},\qquad
 \mathcal L_k\ge\frac1{h^2}\sum_j(\sqrt{p_j}-\sqrt{p_{j-k}})^2.       \tag{6}
\]
右端是位置结果的平方根差。以下各式均可先在有限圆周上使用，避免假设有极限密度。

### 3.1　只读一个频率

取 \(\omega>0,\ \gamma=2\pi l/M\)，设
\[
 B_\gamma=\left|\sum_j e^{i\gamma j}p_j\right|/\omega,\qquad
 A_k=\sum_j\sqrt{p_jp_{j-k}}/\omega .
\]
对单位向量 \(z_j=\sqrt{p_j/\omega}\)，令 S 移 k 格，V 乘 \(e^{i\gamma j}\)。两者满足 Weyl 交换关系。对 \(SV\) 和 \(VS\) 的期望分别减去两个期望的乘积，余项由 Cauchy 至多
\(\sqrt{(1-A_k^2)(1-B_\gamma^2)}\)。代入交换关系，得到
\[
 (1-A_k^2)(1-B_\gamma^2)\ge
       A_k^2 B_\gamma^2\sin^2(k\gamma/2).
\]
故
\[
 \mathcal L_k\ge \frac{2\omega}{h^2}
 \left(1-\sqrt{\frac{1-B_\gamma^2}
 {1-B_\gamma^2+B_\gamma^2\sin^2(k\gamma/2)}}\right).                  \tag{7}
\]
分母为零时只给零下端。可对照[Massar 与 Spindel 定理 1](https://arxiv.org/pdf/0710.0723#page=4)的两酉方差框架，上式直接从两项协方差推得。

取 \(\gamma/a\sim s/\sqrt T\)，箱子增大时可取最近的允许频率。若沿同一晚时子列 \(\omega\to w>0\) 且 \(\liminf B_\gamma\ge\eta\in(0,1)\)，则
\[
               \Delta\ge\frac{w s^2\eta^2}{4(1-\eta^2)}.             \tag{8}
\]
以任意圆周中心为零点，记 \(y_j\) 为最短有符号物理距离除以 \(\sqrt T\)。若 \(\limsup\sum p_j y_j^2\le L\)，
\(B_\gamma\ge 1-(\gamma\sqrt T/a)^2\sum p_j y_j^2/(2\omega)\)。
送 \(s\downarrow0\) 得 \(\Delta\ge w^2/(4L)\)。全质量且位置极限密度为
\(\sqrt{2m_0/\pi}e^{-2m_0y^2}\) 时 \(L=1/(4m_0)\)，恰还原 \(m_0\)。这与上游的自由场高斯对照一致。

### 3.2　有界试函数与未知尾部

对任意实周期函数 \(f_j\) 令
\(\delta_h f_j=(f_{j+k}-f_j)/h\)。在 (6) 中对
\(h\sum p_j\delta_h f_j=\sum f_j(p_{j-k}-p_j)\) 分解平方差，再用
\((\sqrt p+\sqrt q)^2\le2(p+q)\)，得到
\[
 4\mathcal L_k\ge
 \frac{(\sum p_j\delta_h f_j)^2}{\sum p_j(f_j^2+f_{j+k}^2)/2}
 \ge\sum_j p_j\left(2\delta_h f_j-\tfrac12(f_j^2+f_{j+k}^2)\right).   \tag{9}
\]
零分母项取零。对紧支撑 \(C^1\) 函数，若有缩放测度的局部弱极限 \(\nu\)，则
\(4\Delta\ge\sup_f\int(2f'-f^2)d\nu\)。任何非零有限 \(\nu\) 都使右端严格正。否则将 f 乘任意小的正负实数，得分布导数为零，只能是常数倍的 Lebesgue 测度，有限性又迫使其为零。未假设逃向无穷的质量为零。

可直接用近端下界而不估任何尾矩。写 \(J=Ma/(2\sqrt T)>B>0,\ e=B/(J-B)\)，设
\[
 \chi(y)=\operatorname{sgn}(y)\min\{|y|,e(J-|y|)\},\quad |y|\le J
\]
后周期延拓。它在 \([-B,B]\) 等于 y，所有正向差商至少为 \(-e\)。令 \(\chi_j=\chi(y_j)\)，在 (9) 取 \(f=t\chi,\ t\ge0\)。下列两个权对每个位置均非负，
\[
 a_j=\delta_h\chi_j+e,\qquad b_j=B^2-(\chi_j^2+\chi_{j+k}^2)/2.
\]
于是对于任意 \(0\le\ell_j\le p_j\)，
\[
 4\mathcal L_k\ge
 2t\big(\sum a_j\ell_j-e\big)
 -t^2\big(B^2-\sum b_j\ell_j\big).                                    \tag{10}
\]
取最好的 t。若只保留 \(|y_j|\le B-h\) 的下端，记
\(m_B=\sum\ell_j,\ G_B=\sum(B^2-y_j^2)\ell_j\)（其余位置置零）。
先按原次序使 \(J\to\infty\)，再取晚时 \(h\to0\)。在保留的内带上 \(\delta_h\chi=1,\ b_j=B^2-y_j^2+O(Bh)\)。对固定 B，
\[
 \boxed{\qquad \Delta\ \ge\
   \limsup \frac{m_B^2}{4(B^2-G_B)} .\qquad}                         \tag{11}
\]
零分母的退化情形直接使用固定 t 的 (10)。上极限指依序取格、盒、晚时的上极限，分子分母用同一批参数。若分配完整、有二阶矩且全部下端可取等，随后 \(B\to\infty\) 恢复 (8) 后的二阶矩界。若尾端有少量任意远的权，(11) 仍可直接用。

## 4　固定 R 的读数与真正的横向动量二阶矩

在这一节先完成原两极限。设上游固定源高度为 \(b_0=3\)，\(d\mu_q(E,p)\) 为有限角源的能量与第一动量联合谱，质量至多 1，支撑满足 \(|p|\le E\)。这里的质量指测度总量。记
\[
 C_q(t,x)=\int e^{-(t-2b_0)E+ipx}d\mu_q,\qquad D_q(T)=C_q(T,0).
\]
用归一的 \(e^{-(T-2b_0)E}d\mu_q\) 表示 \(E_T\)。取复角
\(G(z)=C_q(T\cos z,T\sin z)\)。对 \(|\operatorname{Re}z|\le\pi/q\) 令
\[
 \rho=\log\frac{T\cos(\pi/q)}{4b_0}>0,\qquad r=e^{-q\rho}.
\]
当 \(|\operatorname{Im}z|\le\rho\)，
\(\operatorname{Re}(T\cos z)-|\operatorname{Im}(T\sin z)|
=T\cos(\operatorname{Re}z)e^{-|\operatorname{Im}z|}\ge4b_0\)。
有严格缓冲，谱锥给解析性和 \(|G|\le1\)，并可稍微越过左右边。两簇及其标签都在 \(2\pi/q\) 旋转下不变，所以实角在左右边重叠处给出相同值。解析唯一性将这些小矩形按 \(2\pi/q\) 周期粘成整个条带。并未把复角当作原格上的旋转。

条带内 Fourier 系数第 l 档至多 \(r^{|l|}\)，频率为 lq。在零角求两次导数，
\[
 G''(0)=T D_q(T)\big(E_T E-T E_Tp^2\big),\qquad
 \left|T E_Tp^2-E_T E\right|
 \le\frac{2q^2 r(1+r)}{T D_q(T)(1-r)^3}.                             \tag{12}
\]
这也给已知分母时的有限角误差上端。由上游零角表在每个固定近底能窗有一致正权，\(D_q(T)\ge c_\epsilon e^{-(\Delta+\epsilon)(T-2b_0)}\)，且 \(E_TE\to\Delta\)。因此
\[
                T\to\infty,\quad T=o(q\log T)
        \quad\Longrightarrow\quad T E_T p^2\longrightarrow\Delta.   \tag{13}
\]
固定 R 所选 \(T=R\cot(2\pi/q)\) 满足该条件。对 \(T\asymp q^2\) 而 \(\Delta>0\)，仅靠上述分母下端无法令 (12) 的误差趋零，此时仍可用原有限位移式。常规空间二阶矩相关长度是另一种量，见 [Caselle 与 Nada 式 (2)–(6)](https://arxiv.org/pdf/1707.02164#page=4)。本稿的 (11) 是片上概率位置的截断矩，(13) 是晚时联合谱的动量矩。

**有限个角或距离不能给无模型的正下端。** 四维自由标量在正距离 s 的协方差去掉共同常数后为
\(K_m(s)=mK_1(ms)/s,\ K_0(s)=s^{-2}\)，也可由
\(\frac14\int_0^\infty u^{-2}e^{-m^2u-s^2/(4u)}du\) 得到。给定任何有限正距离表 \(s_i\)，向量
\(v(m)=(1,K_m(s_1),\ldots,K_m(s_N))\) 在零右连续。正 m 对应的向量张成有限维闭空间，故
\(v(0)=\sum c_j v(m_j)\) 对某些 \(m_j>0\) 成立。把负系数移到等式另一边后得到两套同总权的正谱测度，一套含无质量原子，另一套有正隙。用独立自由场乘上各自权重的平方根再相加，得到两个高斯场。把有限角、垂差及所有指定分离点的距离一并收入 \(s_i\)，这些二点读数和由其 Wick 配对的分离点矩都相同。两套场均有反射正性。这个对照禁止由固定表做无前提外推，不妨碍 (13) 的无界序列。

[Campanino、Ioffe 与 Velenik 的原文假设 (1.2)](https://arxiv.org/pdf/math/0610100)已经要求有限体积接线连通概率的指数衰减。[D’Alimonte 与 Manolescu 的近临界定理 1.1](https://arxiv.org/pdf/2510.13648#page=4)将二维随机簇的估计做到 \(1\le q<4,\ p<p_c,\ n\ge\xi_p\)，使用相关长度作为粗尺度。此处没有引入这两种连通律、已知相关长度或更新过程。仅有欧氏协变和谱锥仍允许上述无质量对照。

## 5　单侧置信下端与复算

用反射另一侧读数与正侧做实配对，记单行结果为 \(D^\circ\)，使 \(E D^\circ=D\)。它可带符号。源和源权重对所有行固定，若另用数据估计源权重，须控制它与目标权重的误差。固定一个待检阈值 \(r_0\ge0\)，在每个新圆读入前定好局部试探向量、位置、带宽和系数。若真值 \(\mathcal L_k\le r_0\)，由 (5) 得
\[
 Z^\circ=\frac1\kappa\sum_j
 \big[2\operatorname{Re}\langle(I-U_k)F,v_j\rangle-\|v_j\|^2\big]
              -h^2r_0D^\circ,\qquad E Z^\circ\le0 .                \tag{14}
\]
同样可直接检验截断下端。用 (10) 的 \(a_j,b_j\) 和任意预选的 \(t\ge0\)，取
\[
 Z^\circ=\frac1\kappa\sum_j(2ta_j+t^2b_j)
 \big[2\operatorname{Re}\langle F,v_j\rangle-\|v_j\|^2\big]
             -(4r_0+2te+t^2B^2)D^\circ .                           \tag{15}
\]
在同一零假设下也有 \(E Z^\circ\le0\)。权重非负，所以可直接保留带符号的线性读数或只测所选内带。不能把每次观测先取正部。

若第 i 行给定此前记录的条件均值仍满足零假设下的上界 0，并有预先知道的 \(Z_i^\circ\ge-A_i,\ A_i>0\)，可用
\[
      W_n=\prod_{i=1}^n(1+\lambda_i Z_i^\circ/A_i),
                    \qquad 0\le\lambda_i\le1 .                      \tag{16}
\]
\(\lambda_i\) 可用过去记录调整。由非负超鞅的首次越界不等式，真零假设下任一时刻达到 \(1/\alpha\) 的概率至多 \(\alpha\)，见 [Waudby-Smith 与 Ramdas，第 4 节式 (23)](https://arxiv.org/pdf/2010.09686#page=13)。例如已知 \(\|F\|,\|F_-\|\le F_*,\ \|v_j\|\le V_j^*\) 时，(14) 可用
\(A_i=\kappa^{-1}\sum_j(4F_* V_j^*+(V_j^*)^2)+h^2r_0F_*^2\)。
若只知每行条件均值上界 \(\epsilon_i\ge0\)，改为
\((Z_i^\circ-\epsilon_i)/(A_i+\epsilon_i)\)。多阈值可预先分配总错误概率。上述推断只针对每个固定格的 \(\mathcal L_k\)，过极限另需统一的误差与序列控制。

单个普通圆足以形成一行。新圆独立精确抽样是充分条件，同一圆的全部平移可作为一行内部的平均。仅有每步平稳性不能保证 (16)。令每次符号边际均为正负等概，\(\lambda_i=1/2,\ A_i=1,\ \alpha=.05\)。独立时前 40 步越过 20 的精确概率为 .03593523。若所有步重复同一次符号，正号时第 8 步越过，概率为 .5。把同一热浴链的构型当作独立重复会缺少关键条件。

### 5.1　可解与反向对照

[程序](seed11-sources.py)只依赖 NumPy、SciPy 和 mpmath。二态圆直接枚举全部状态。八层厚带例如上，(5) 下界除以 \(2D\) 后给 .09492838，同一源的真损失为 .18754053。另分别检验可整除的 12 层和不能整除的 11 层。对四维标量自由场取正距离 \(1,2,3,4,6\)，正质量为 \((1,2,3,4,6,9)/4\)。两套正混合的最低质量分别为 \(1/4\) 和 0，后者无质量权 .02272421936。65 位计算的匹配残差小于 \(9\cdot10^{-67}\)。存在性由第 4 节的闭空间论证保证，浮点结果只作示例。

另一项检验取 \(p_j\propto e^{-2y_j^2}\)，位移一格，\(y_j=j/\sqrt T\)。外移版本把两份各 5% 的概率平移至 \(y=\pm(8+\sqrt T)\)。宽包版本取 \(e^{-2y_j^2/T}\)。各例令 \(m_j=\sqrt{p_j}\)，所以 (6) 首式取等号。下表为 \(T=1024,\ B=2\)，(10) 只保留 \(|y_j|\le B-h\)。末列是未经截断的二阶矩表达式，只有在极限中才作下界。

|位置分配|实际 \(\mathcal L_k\)|(7) 最低非零频率|(10) 内带下界|\(1/(4\sum p_j y_j^2)\)|
|---|---:|---:|---:|---:|
|高斯|.9997559|.9991344|.9980233|1|
|外移 10%|.9997559|.0016049|.3222097|.0015601|
|宽包|.0009766|.0008488|.0004234|.0009766|

程序还用有限角的四维无质量协方差检验 (12) 的周期性和二次导数界。所有数值为可重算的浮点校验。

### 5.2　第 265 阶段的原场读数

按[原归档说明](../parabolic-slab/WILSON.md)读取 \(12^3\times6,\ \beta=2.299188\) 的八链各两帧。按链号和抽取序号拼接的 SHA-256 为
9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4。
取 \(g=(U_y-I)\operatorname{ReTr}U_{yz}/2\)，\(h_0=(U_x-I)g\) 在第零片，\(F_\pm=g\) 在 \(\pm1\) 片。g 对 x 空间反射为偶，厚度为零。取 \(k=1,\ v_0=-h_0/64\)，两侧作为正臂的读数取平均，全部时空平移在每帧内平均。

|量|样本均值|八个链均值的描述性标准误|
|---|---:|---:|
|\(D^\circ\)|−.0004269144|.0005964004|
|\(\|h_0\|^2\)|.3538292153|.0016628110|
|\(\operatorname{Re}\langle h_0,(I-U_x)F\rangle\)|−.0093850775|.0009856232|
|(14) 中单个位置的第一项，取 \(\kappa=1\)|.0002068996|.0000305906|

样本平移 Gram 峰值与对角项之比为 1.919552。各链第一帧逐站点随机规范变换后的读数最大变化不到 \(2\cdot10^{-16}\)。本项是归档后的描述性试验，未用 (16) 赋予置信度。D 点估计为负，绝不能用来归一。该短时裸面也未实现随 q 变化的稠密零角源。实际晚时的归一正下端仍待证明。
