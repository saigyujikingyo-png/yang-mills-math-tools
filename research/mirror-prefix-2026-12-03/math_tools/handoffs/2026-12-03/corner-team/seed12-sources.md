# 有限圆去远片、局域弱极限与稀有插入

接[原圆事件](../strip-gram/EVENT.md)和[预定位移](../strip-gram/ONE_SHIFT.md)。以同一条普通 Wilson 圆为准，记 \(X=X_0,\ Y=X_{P/2}\)，\(F=(F_i)\) 已含权重平方根和实虚标签，\(m=E[F\mid X,Y]\)，\(D=E\|m\|^2>0\)。记 \(U\) 为一格指定物理平移 R，\(k=\lfloor s\sqrt T/R\rfloor,\ s>0\)。下文 V 是 \(m_i^2/D\) 与 \(U^k m_i^2/D\) 的带标签总变差。

**结果。** 去远片有两个不同的充分条件。只要远片额外给出的预测在这一个位移下趋于不变，正隙时额外预测本身便趋零，见 (3)。另可用半周期热纯度的负对数 \(o(P)\) 和短带条件均值的尾界，见 (7)–(9)。后一条的尾界不能由正时间间隔的任意阶矩自动支付。第 5 节给出逐格严格正的转移反例。原四维格族上两个充分条件都还有独立输入。

## 1　只需控制遗漏预测的一个位移

令 \(\mathcal A\subset\sigma(X,Y)\) 是随 U 保持的子信息，可取整张 X，也可选由全部位置的局域词生成的信息。记 \(\Pi=E[\cdot\mid\mathcal A]\)，\(u=\Pi m,\ z=(I-\Pi)m\)，
\[
 \rho=\|z\|_2/\sqrt D,\qquad
 e=\|(I-U^k)z\|_2/\sqrt D,\qquad c_j=\langle m,U^jm\rangle/D .
\]
若只准使用 \(\mathcal A\) 的事件，最优值 \(V_{\mathcal A}\) 用 \(\Pi(m_i^2)\) 代替 \(m_i^2\)。这里通常 \(\Pi(m_i^2)\ne u_i^2\)。由两次三角不等式和 Cauchy，
\[
 0\le V-V_{\mathcal A}
 \le D^{-1}\sum_i E|m_i^2-\Pi(m_i^2)|
 \le \rho\sqrt{4-3\rho^2}+\rho^2 .                                  \tag{1}
\]
确实 \(E\|m+u\|^2=4D-3\|z\|^2\)，而
\(\sum E[\Pi(m_i^2)-u_i^2]=\|z\|^2\)。

投影与 U 对易。设 \(B_K=K^{-1}\sum_{j<K}U^{jk}\)，则
\(\|B_Kz\|\le\|B_Km\|\)，且每个差 \(z-U^{jk}z\) 可按 j 步望远镜。因此
\[
 \boxed{\quad
 \rho\le
 \left[\frac1{K^2}\sum_{|j|<K}(K-|j|)c_{jk}\right]^{1/2}
 +\frac{K-1}{2}e .\quad}                                               \tag{2}
\]
每个固定 K 按原顺序先细化与扩盒、再沿晚时序列取极限。由[位置 Gram 极限 (7)](../strip-gram/LIMIT.md)，根号内趋向
\(K^{-2}\sum_{|j|<K}(K-|j|)e^{-\Delta s^2j^2/2}\)。当 \(\Delta>0\)，它至多
\(K^{-1}(1+\sqrt{2\pi/\Delta}/s)\)。最后再增大 K，得到
\[
 \boxed{\quad e\longrightarrow0\ \Longrightarrow\
       V-V_{\mathcal A}\longrightarrow0
       \quad\text{无论 }\Delta\text{ 是否为零。}\quad}                  \tag{3}
\]
正隙时先得 \(\rho\to0\)，再用 (1)。零隙时直接用 \(0\le V_{\mathcal A}\le V\to0\)，不推出 \(\rho\to0\)。所以在 (3) 的条件下，只读 \(\mathcal A\) 的最优事件仍有上游的正隙等价。若只证一条子列上的条件，结论只限于该子列。

**怎样支付 e。** 任意 \(\mathcal A\) 上的试探向量 h 都给出原圆线性上界
\[
 D e^2\le 2D(1-c_k)-E\!\left[
 2\langle (I-U^k)F,h\rangle-\|h\|^2\right].                         \tag{4}
\]
用 \(m-U^k m\) 对 \(\mathcal A\) 作正交投影即得。只须预测位移差。它的条件均值取等号。若 \(\mathcal A\) 只是一块固定窗口且移动后窗口不同，投影未必对易，不能沿用 (2)。

### 有效秩的替代条件

对 j 从 0 到 \(K-1\)，把 \(U^{jk}m/\sqrt D\) 组成 K 列，Gram 记作 G。逐列作 \(\Pi,I-\Pi\) 后对应 Gram 为 H、Q。于是 \(G=H+Q\)，两者半正定，\(\operatorname{tr}Q=K\rho^2\)。写 \(b_\tau=\#\{\lambda(Q)>\tau\}\)。有
\[
          \rho^2\le \tau+\frac{\sqrt{b_\tau\operatorname{tr}G^2}}{K}.
                                                                         \tag{5}
\]
这是把[Claude 的公开论文引理 3.2 及其后第 6 页的秩迹论证](https://assets.claude.com/95c246936988e43127bc6b2ceb7077c1dad2d68e.pdf#page=5)应用到两个正压缩。保留 Q 的大特征值后用 Cauchy，余下迹至多 \(K\tau\)，且 \(\operatorname{tr}G^2\ge\operatorname{tr}Q^2\)。同法还得
\((\operatorname{tr}H)^2/\operatorname{rank}H+(\operatorname{tr}Q)^2/\operatorname{rank}Q\le\operatorname{tr}G^2\)，零项略去。原论文中不定号部分的惯性估计在这里不需要。

正隙时固定 K 的极限满足
\(\operatorname{tr}G^2/K\le1+\sqrt{\pi/\Delta}/s\)。故只要对每个 \(\tau>0\)，按上述极限后 \(b_\tau/K\to0\)，便能去掉这份遗漏信息。也可对任意 \(h_j\in\mathcal A\) 取误差列
\(U^{jk}m-h_j\) 的归一 Gram，它等于 Q 加一项正矩阵，上控 Q，可由原圆的反射配对、源与试探量的交叉项及试探量自身 Gram 读出。反过来，若要让平均预测份额 \(\operatorname{tr}H/K\ge\eta>0\)，共用的线性字典维数至少为 \(\eta^2K^2/\operatorname{tr}G^2\)。这是对线性预测空间的要求，不限制任意非线性事件的个数。

## 2　第一片与两个近壁之间的真实桥

此节用同一空间、同一裸参数下的 \(S^v\)，时间以同一格步或相应物理时间计，核为 \(K_v\)，\(Z(v)=\operatorname{Tr}S^v\)，顶本征值的 v 步幂记作 \(\lambda_0^v\)。设 \(P=2L,\ 0<t<L\)，F 的支撑在 \([0,t]\) 且可与两端均留正缓冲。记 \(Z_t=X_t\)，\(g(x,z)=E[F\mid X=x,Z_t=z]\)。给定两近壁，内部与其余场独立，故
\(m=E[g(X,Z_t)\mid X,Y]\)。这里使用的是有限格原作用的分隔性质。正半圆上的竖链归相应开带，壁上磁面只计一次。

取 \(d_v(x)=K_v(x,x)\)，定义
\[
 a(x,z)=\frac{K_{P-t}(x,z)}{\sqrt{d_P(x)d_{P-2t}(z)}},\quad
 w_x(z)=K_t(x,z)\sqrt{\frac{d_{P-2t}(z)}{d_P(x)}},\quad
 W(x)=\int w_x(z)\,dz .
\]
\(a\in[0,1]\) 是 \(K_L(x,\cdot)\) 与 \(K_{L-t}(z,\cdot)\) 两个归一行的内积，且 \(\int w_x a=1\)，故 \(W\ge1\)。\(X\) 边缘为 \(d_P/Z(P)\)。将 m 乘 \(K_L(x,y)/\sqrt{d_P(x)}\) 后，给定 X 的空间等距进入按 Haar 积分的 y 空间。投影到 X 的函数即逐行投到归一的 \(K_L(x,\cdot)\) 上。对任意向量试探 \(g_0(x,z)\)，其残差行范数至多
\[
 \int w_x(z)\|g_0(x,z)\|\sqrt{1-a(x,z)^2}\,dz
 \le \|g_0\|_\infty\sqrt{W(x)^2-1}.                                 \tag{6}
\]
末步在 \(w_x/W\) 下用凹性。由算子范数，
\[
 0\le\Omega=E_X W^2-1
 =\frac{\|S^t\sqrt{d_{P-2t}}\|_2^2}{Z(P)}-1
 \le\chi=\frac{\lambda_0^{2t}Z(P-2t)}{Z(P)}-1.                        \tag{7}
\]
这与[同组的独立复算](seed12-proof.py)中两种桥的读法可互校，左端保留了行归一改进。式中没有给真空波函数另加采样权重。

取 \(g_B=g\min(1,B/\|g\|)\)，零点取零。对 \(\mathcal A=\sigma(X)\)，由 (6) 及两次条件投影的收缩，
\[
 \boxed{\quad \sqrt D\,\rho\le B\sqrt\Omega+
       \left(E_{\mu_P}(\|g\|-B)_+^2\right)^{1/2},\qquad
 d\mu_P=\frac{K_t(x,z)K_{P-t}(z,x)}{Z(P)}\,dx\,dz .\quad}             \tag{8}
\]
可把第二项换成任一有界 \(g_0\) 的原反射误差
\(\big(\sum_i E[\Theta(F_i-g_{0,i})(F_i-g_{0,i})]\big)^{1/2}\)，同时 \(B=\|g_0\|_\infty\)。对 \(e\) 应用同一论证，把 F 换成平移差即可。若在近壁内独立重抽两条短臂，能测平方均值误差。若只用普通圆，则可直接测最后这一反射误差。近壁联合律仍为真实的 \(\mu_P\)。

[OpenAI 二维 O(4) 原文的全迹量，第 31–50 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex#L31-L50)在本问题只需次线性控制。写 \(p(P/2)=2\log Z(P/2)-\log Z(P)\)。若 \(4t\le P\)，由 \(\log Z\) 凸性以及 \(\lambda_0^P\le Z(P)\)，
\[
          0\le\chi\le\exp\{(2t/P)p(P/2)\}-1.                          \tag{9}
\]
先固定 q，因而 t 固定。若在上游顺序下 \(p(P/2)=o(P)\)，且 \(\|g\|^2\) 在真实近壁律下一致可积，D 有正极限，则先固定 B 过原两极限，再送 B 到无穷，得到 \(\rho\to0\)。无须热纯度趋一。这个条件允许每个固定 q 选不同缓冲和截断。对依赖格距的裸 F，直接把 B 取成发散的场界会丢掉这个结论。

## 3　有限片到局域弱极限的可测缺额

固定 q 和源的有限个标签。把近片上可数个有界规范不变观测及其整数平移编成
\(A_n\in\mathcal K=[-1,1]^{\mathbb N}\)。每个固定坐标只读有界物理区域，平移由坐标重排 \(\tau\) 实现。可用有理系数的连续柱函数作字典。下标 n 表示沿原两层极限抽取的序列，不能把 q 一起送入弱极限。设 \(D_n\to D_*>0\) 且有限。考虑三套测度
\[
 \pi_n=\operatorname{Law}(A_n),\qquad
 l_{i,n}(f)=E[F_i f(A_n)],\qquad
 M_{ij,n}(f)=E[(\Theta F_i)F_j f(A_n)] .
\]
因 \(A_n\) 只看近片，后两项是 \(m_i\) 与 \(m_i m_j\) 对应的测度。矩阵测度 \(M_n\) 半正定且总迹为 \(D_n\)，\(l_{i,n}\) 总变差至多 \(\sqrt{D_n}\)。紧立方上可共同弱抽取 \(\pi,l_i,M_{ij}\)。这一步即便裸源二阶矩不统一有界也成立。若不同子列给不同答案，后续结论分别随所取子列。

Cauchy 给 \(l_i(f)=\int f g_i\,d\pi\)，其中 \(g_i\in L^2(\pi)\)。在有限格对
\(f(A_n)(v\cdot m-b(A_n))^2\) 取平均，先令 \(f\ge0,b\) 为连续柱函数，再在极限取 b 逼近 \(v\cdot g\)，得到
\[
 \boxed{\quad S=M-gg^\top\pi\succeq0,\qquad
 \delta=\operatorname{tr}S(\mathcal K)=D_*-\int\|g\|^2\,d\pi .\quad} \tag{10}
\]
对任意固定连续局域预测向量 h 有
\[
 \lim_n E\|m-h(A_n)\|^2
       =\delta+\int\|h-g\|^2\,d\pi,\qquad
 \delta=\inf_h\left(D_*-2\sum l_i(h_i)+\int\|h\|^2d\pi\right).        \tag{11}
\]
所以 \(\delta=0\) 时，在固定 q 的原极限上，一组有限近片观测即可将两片预测逼近到任意精度。预测 h 选定后，按 \(h_i^2-(\tau^kh_i)^2\) 的符号投票，若 \(r=\|m-h\|_2/\sqrt{D_n}\)，最优事件损失至多 \(2r(2+r)\)，见[事件拟合余量](../strip-gram/EVENT.md)。要只用连续事件，可将符号判别在差值 \([0,\epsilon]\) 内线性插值，按预测平方计算时每个标签的未归一损失至多 \(\epsilon\)。这说明 \(\delta=0\) 足以让固定局域试验逐步逼近全部两片事件。无须先断言极限场有时间零点的全局 Markov 性。

**不要求缺额为零的下端。** 令 \(\mathcal D_k\) 是同一平移在密度或测度上的作用。固定连续柱事件在极限中的最优值是
\[
 V_{\rm cyl}=\frac1{2D_*}\sum_i
              \|M_{ii}-\mathcal D_k M_{ii}\|_{\rm var}.
\]
这里 \(\|\cdot\|_{\rm var}\) 表示有符号测度的全变差范数。等式用紧空间正则性、连续柱函数一致稠密及截断到 \([0,1]\)。原格最优值的下极限至少是该量。将 \(S_{ii}\) 对 \(\pi\) 分成绝对连续和奇异两部分。平移保持 \(\pi\)，所以奇异部分的差仍与绝对连续部分互异。得
\[
 V_{\rm cyl}\ge
 \frac1{2D_*}\sum_i\int |g_i^2-\mathcal D_k g_i^2|\,d\pi
 -\frac1{D_*}\sum_i S_{ii}^{\rm ac}(\mathcal K).                     \tag{12}
\]
无需把奇异缺额也扣掉。若 \(M\) 只知有限字典的积分，直接测原仿射事件行仍是充分条件，不能宣称已经达到这里的上确界。

### 相选择的额外一项

若另有同一支撑相测度 \(\nu\) 下的联合分解
\((\pi,l,M)=\int(\pi_\xi,l_\xi,M_\xi)d\nu(\xi)\)，且每相满足 (10)，令
\(g_\xi=dl_\xi/d\pi_\xi,\ \delta_\xi=\operatorname{tr}S_\xi(\mathcal K)\)。
在联合律 \(\nu(d\xi)\pi_\xi(dA)\) 下 \(g(A)=E[g_\xi(A)\mid A]\)，故
\[
 \delta=\int\delta_\xi\,d\nu+
        \sum_i E\,\operatorname{Var}(g_{i,\xi}(A)\mid A).             \tag{13}
\]
若相标签是近片坐标的可测函数，或给定近片后的各相预测相同，末项为零。只给每相的 \(\delta_\xi=0\) 还不够。例如等概率两相 \(\xi=\pm1\) 看到同一均匀符号 A，\(g_\xi(A)=\xi A\) 且 \(M_\xi=\pi_\xi\)，混合后 \(g=0,\ \delta=1\)。原场的分离点矩按相分解，不自动给所有新加入近片坐标下的上述联合分解。对未验证这项的坐标，只使用 (10)–(12) 的原混合量。

### 弱极限对照

令 \(J\) 在 \(0,\ldots,2n-1\) 均匀，近片是圆周坐标 \(A_n=J/(2n)\)，两臂均取确定读数 \(F_\pm=\sqrt{1+0.8(-1)^J}\)。有限 n 时给定近片两臂独立。平移一细步，最优事件总变差恒为 0.8。弱极限中 \(\pi\) 均匀，
\(g=(\sqrt{1.8}+\sqrt{0.2})/2,\ M=\pi,\ \delta=0.2\)。任一固定连续试验的平移差趋零。极限中给定 A，两个臂仍共享同一个没有被 A 记录的符号，故不再条件独立。这里一细步的作用也趋于恒等，仅用于核查弱极限与事件优化的换序。

[Barbie 与 Gupta 的定理 4.5](https://arxiv.org/pdf/1402.6364#page=9)用比普通弱收敛更强的条件律收敛使条件乘积连续。[Bartl 等关于连续时间预测过程的第 2.2 节](https://arxiv.org/pdf/2501.14135#page=9)同样明确保留预测层次。上面的 (10)–(11) 只需手头有限源在一次预测上的平方误差，没把更强拓扑当作既有结论。

## 4　哪些外部假设不能跳过

* [Kessler 1985 年原文，第 877–878 页](https://ems.press/content/serial-article-files/42283)构造极端 Gibbs 态不满足全局 Markov 性的例子，明确指出相互作用不平移不变。它限定从极端性直接演绎全局分隔的论证，不能充当平移不变 Wilson 的反例。[Zegarliński 的正向定理](https://doi.org/10.1016/0047-259X%2887%2990104-7)使用吸引型规范及 FKG 极值态，这里没有这种序结构。
* [Kim、Yang 与 Lee 2026 年 11 月的预印本，定理 2](https://arxiv.org/pdf/2611.26626#page=7)对有限局部维数的量子自旋高温 Gibbs 态给条件互信息的指数衰减。须满足原文的温度与相互作用强度阈值。并不能据此给连续群原链及低温长圆付费。[Rebeschini 与 van Handel](https://arxiv.org/abs/1401.6450)还展示了无限维观测中无条件遍历性与条件稳定性的差别。本文用 (6) 的角度和 (10) 的缺额分别核对有限格与弱极限。
* 上轮[空间转移估计](seed11-sources.md)可用于 (4) 中的近片局域字典，扩大试验时保留厚带的有限层修正。只由空间反射得到平移 Gram 上界，不能反向保证局域字典达到 \(m-U^k m\) 的全部平方范数。下节的例子只具时间转移正性和空间平移对称，未赋予额外空间反射正性。

## 5　有缓冲的分离矩仍可能漏掉稀有片状态

这里构造单个显式有限转移族。它说明若只输入严格正的时间转移、时间相隔正距离的各阶读数有界、(9) 中的热量和所需高斯位移 Gram，仍不能推出去远片。例子不是四维规范作用，不假定同时刻不同空间点的全部矩有界，也不具备完整欧氏旋转重构。下文的参数 \(m_0\) 只表示这组源所见的谱底。

### 5.1　逐格严格正的核和对角插入

取奇素数 n，\(x\in\mathbb Z/n\)，\(p=2\pi j/n\)，\(j=-(n-1)/2,\ldots,(n-1)/2\)。每个 \((x,p)\) 有一个二态符号和一个五态片变量。另设一个二态辅助空间，嵌入五态的矩阵为
\[
 Q_a=(1+3a^2)^{-1/2}
 \begin{pmatrix}1&0\\0&1\\a&0\\0&a\\a&a\end{pmatrix},
 \qquad A=I_{n^2}\otimes Q_a\otimes I_2,\qquad G=A^*A.
\]
这里 \(0<a<1\) 为时间格距。取 \(E_p=\sqrt{m_0^2+p^2},\ m_0>0\)，
\(C_p(u)_{\sigma,\sigma'}=(1+\sigma\sigma'e^{-uE_p})/2,\ \sigma=\pm1\)。
在辅助空间取全常量单位向量的投影 J，令
\[
 K=(1-a^2)\bigoplus_{x,p}(I_2\otimes C_p(a))+a^2J,
 \qquad S_a=AKA^*.
\]
K 和 G 对易、半正定、范数为 1，且保留同一常量向量。因此 \(S_a\succeq0\)，顶本征值 1，每个矩阵元严格正。此处说严格正指核值，算子在补空间可有零本征值。轴平移 \(U:x\mapsto x+1\) 和另一轴的符号翻转都保持核。二态辅助空间仅用于写出矩阵乘法，原随机变量仍是五态、符号、x 和 p。

记 \(c=\cos(px),\ d=\sin(px)\)。在五态上依次取
\[
 F=\sigma(1+3a^2)a^{-2}(0,0,c-d,-c-d,d).
\]
它是另一轴翻转对 \(-F/2\) 的一阶差。对角插入的关键恒等式是
\[
 A^*\operatorname{diag}(F)A
  =\bigoplus_{x,p}
     \underbrace{\begin{pmatrix}c&d\\ d&-c\end{pmatrix}}_{B(x,p)}
       \otimes\operatorname{diag}(1,-1),\qquad B^2=I.               \tag{14}
\]
故每个分离时间层插入压缩后范数为 1。任意 r 个时间不同的插入，迹可写成 r 个此类压缩与 \(K^lG^{l-1}\) 的交替乘积，l 是各正整数间隔。其归一绝对值至多 \(4n^2/\operatorname{Tr}S_a^{P/a}\)。固定 n、P 先细化后此上界至多 2。相同时间的裸量没有这个结论。

### 5.2　为何两片能分而一片不能

在普通 P 圆上令 F 位于 \(t=T/2\)，\(0<T<P\)。含源的半弧核为
\[
 \mathcal V=S_a^{t/a}\operatorname{diag}(F)S_a^{(P/2-t)/a}.
\]
两片的带权概率正比于逐点 \(\mathcal V(X,Y)^2\)，分母是 \(\|\mathcal V\|_{\rm HS}^2\)。原 \(D=\|\mathcal V\|_{\rm HS}^2/\operatorname{Tr}S_a^{P/a}\)。所以可以在取极限前直接算两片及单片总变差。不需要在极限对趋零的核行作除法。

在固定物理圆上取允许的 \(a\downarrow0\)。有
\(S_a^l=A K^lG^{l-1}A^*\)，在 \(la=u>0\) 固定时 \(G^{l-1}\to I\)，\(K^l\to\bigoplus(I_2\otimes C_p(u))\)。A 只留下前两个普通状态。由 (14)，\(\mathcal V\) 变成分块矩阵
\[
       B(x,p)\otimes C_p(t)\operatorname{diag}(1,-1)C_p(P/2-t).
\]
符号部分的范数平方为
\(w_p=e^{-TE_p}+e^{-(P-T)E_p}\)，两个物理符号的行平方和相同。B 的每个行平方和又恒为一。故只看 X 的全部事件给 **\(V_X=0\)**。若同时看两片，两个辅助态的归一联合表为 \(B_{ij}^2/2\)，位移 k 后总变差为
\(|\cos^2(px)-\cos^2(p(x+k))|=|\sin(kp)\sin(2px+kp)|\)。平均 x 后，因 n 为奇素数，得到
\[
 \begin{split}
 D&=\frac{\sum_p w_p}{\sum_p(1+e^{-PE_p})},\qquad
 c_k=\frac{\sum_p w_p\cos(kp)}{\sum_p w_p},\\
 V&=\left(n^{-1}\sum_p|\sin p|\right)
          \frac{\sum_p w_p|\sin(kp)|}{\sum_p w_p}.                    \tag{15}
 \end{split}
\]
\(p=0\) 的贡献由 \(\sin(kp)=0\) 自动排除。按 (1) 的记号，\(\Pi\) 取整张 X。将 \(\mathcal V\) 逐行投到普通半弧核，给出
\[
 1-\rho^2=
 \frac{\sum_p a_p(e^{-tE_p}+e^{-(P-t)E_p})^2/(1+e^{-PE_p})}
      {\sum_p w_p},\qquad
 a_0=1,\quad a_p=1/2\ (p\ne0).
\]
故扩盒后 \(\rho^2\to1/2\)。消失的无源非对角路径仍可在带源的反射平方读数里占正份额。

### 5.3　热量很小和位移 Gram 正确可以同时成立

细化后的配分函数为
\(Z(P)=2n\sum_p(1+e^{-PE_p})\)。令空间与时间同阶扩大，例如取 \(P=2n\) 并使 n 沿奇素数增大。固定近壁时间 \(u\ge t\)，
\[
 p(P/2)=\log(2n^2)+O(e^{-Pm_0/2}),\qquad
 0\le Z(P-2u)/Z(P)-1\le e^{-(P-2u)m_0}.
\]
尽管两种热量都满足 (9) 的要求，(8) 中的尾代价不能一致消失。取 \(u=2t\)，F 与两壁均有正缓冲。由 (8) 和 \(\rho^2\to1/2\)，对任意固定 B，细化及扩盒后
\(\liminf E_{\mu_P}(\|g\|-B)_+^2\ge D_*/2\)。这里 \(D_*\) 是固定 T 下的正极限。正时间间隔的任意阶矩不能替代这个尾条件。

扩盒后 p 的权重正比于 \(\exp(-TE_p)\,dp\)，区间为 \([-\pi,\pi]\)。用
\(E_p-m_0=p^2/(E_p+m_0)\) 和支配收敛，在 \(T\to\infty\) 时 \(\sqrt T p\) 收敛到 \(Z\sim N(0,m_0)\)，二阶矩也收敛。令 \(k=\lfloor s\sqrt T\rfloor\)，
\[
 c_k\to e^{-m_0s^2/2},\qquad
 T(1-c_1)\to m_0/2,\qquad
 V\to (2/\pi)E|\sin(sZ)|>0,\qquad V_X=0 .                           \tag{16}
\]
在扩盒后的平移 Gram 中，遗漏部分是总 Gram 的一半。可由
\(E_x\sin(px)\sin(p(x+k))=\cos(kp)/2\)（\(p\ne0\)）及长返弧上的符号常量投影得到。故 (3)、(5) 需要的新条件在这里确实都失效。例子有静态低能标签和稀有插入，未证明原 Wilson 场会出现它们。

## 6　独立复算

[同名程序](seed12-sources.py)使用 NumPy 和 SciPy。54 组随机正转移核核对了 (6)–(9)，并在五态例子里逐项检查 (14)、翻转差、核正性、短带剪裁和四层分离读数。取 \(m_0=1,\ n=5,\ P=8,\ t=1,\ k=1\) 得

|时间格距|D|两片总变差|单片总变差|\(\rho^2\)|
|---|---:|---:|---:|---:|
|1/32|.04463139|.23268340|.04409273|.20022247|
|1/512|.04547944|.22275613|.00278821|.20543003|
|1/8192|.04548600|.22195949|.00017430|.20545116|
|细化极限|.04548624|.22190565|0|.20545129|

扩盒后 \(s=1,\ T=4096\) 的 \(c_k,V,T(1-c_1)\) 为 .60643812、.36870922、.50015257，(16) 的极限为 .60653066、.36870039、.5。另核对了第 3 节的细步奇偶例，五次多项式最小平方误差在 \(n=2048\) 为 .19999975，接近 .2。以上为浮点检验，极限由正文解析计算。没有将这些构造数据充作生产格测量。
