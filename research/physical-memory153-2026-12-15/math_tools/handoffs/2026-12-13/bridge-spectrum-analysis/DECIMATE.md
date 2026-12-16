# 原热漏权如何控制不对易的多尺度压缩

目标是把所有层的代价读在**同一张未经压缩的热圆**上。各层可以换投影，不用证明单链热浴快速混合。给出闭合热迹和开臂两个估计。程序见 [decimate.py](decimate.py)。

## 1. 复时间的圆盘

设 \(T\ge0\) 为非零有界正自伴转移，\(Z=\operatorname{Tr}T^N<\infty,\ N>0,\ \rho=T^N/Z\)。取任意正收缩 \(0\le P_i\le I\)，不要求互相对易。令 \(\Re z_i\ge0,\ \sum z_i=N\)，并设
\[
 a=\frac1Z\operatorname{Tr}(T^{z_1}P_1\cdots T^{z_k}P_k),
 \qquad \epsilon=\sum_i\operatorname{Tr}\rho(I-P_i).
\]
在可逆有限维情形允许整个闭单纯形。实时间允许零谱并取 \(T^0=I\)。有
\[
              |(1+\epsilon)a-1|\le\epsilon,\qquad
              \Re a\ge\frac{1-\epsilon}{1+\epsilon}.             \tag{D1}
\]

先看某个 \(\Re z_j=N\) 的顶点。循环移动并将所有虚时间酉移到末端。各 \(P_i\) 变为酉共轭的正收缩，酉都保持 \(\rho\)，末端乘积为恒等。按实际作用次序记新收缩为 \(Q_i\)。在 \(\rho\) 的单位纯化 \(v\) 上，\(v_0=v,\ v_i=Q_i v_{i-1}\)，有 \(a=\langle v,v_k\rangle\)。从
\[
 |1-a|^2
 \le\sum_i\langle v,(I-Q_i)v\rangle
       \sum_i\langle v_{i-1},(I-Q_i)v_{i-1}\rangle
 \le\epsilon(1-\|v_k\|^2)\le\epsilon(1-|a|^2)
\]
配方即得圆盘。第二步用 \(I-Q_i\le I-Q_i^2\)。这个估计借鉴[量子并合界的短证](https://arxiv.org/abs/2103.07827)的望远镜求和。

再固定虚部与其它实部，任取两个正实部，把它们的和 \(d\) 按 \(z,d-z\) 在 \(0\le\Re z\le d\) 内移动。对 \((1+\epsilon)a-1\) 用三线定理，边界少一个正实部，虚部之和仍零。Schatten Hölder 给 \(|a|\le1\)，故条带有界。归纳回到所有布局。这一步把穿插的实时间变成边界上的酉共轭。参照[多矩阵插值](https://arxiv.org/abs/1604.03023)的技术背景。

存在零谱和零时段时，先有限维把 \(T\) 换为 \(T+\eta I\)，对**实**时间让 \(\eta\downarrow0\)，再按 \(T\) 的谱基压到增长的有限维空间，包含核的一组完备基。对每个正时段 \(r\)，\(T^r\) 的截断在 \(S_{N/r}\) 收敛。其它有界因子及其伴随强收敛，在有限秩近似后用 Hölder 传递，故原等式的各项收敛。不能把中间的零时间一律换成支撑投影。复时间无核时同理。有限格的真实 Wilson 转移取物理空间上的正转移即可。

因子 2 在小费用下不可普遍改为 1。令 \(T=\operatorname{diag}(1,\tau)\)，\(N=1\)，\(k\) 个一维投影交替取与首轴夹 \(\pm\theta\) 的直线，所有时间先集中于一处，再令 \(\tau\downarrow0\)。此时
\(a\to\cos^2\theta\cos^{k-1}(2\theta)\)，\(\epsilon\to k\sin^2\theta\)。
取 \(\theta\downarrow0\) 后 \((1-a)/\epsilon\to2-1/k\)。用连续性也能令全部实时间严格正。

## 2. 开臂的统一误差

在 \(\sum z_i=N/2\) 的开臂上置任意正收缩，允许在两端插入，乘积记 \(A\)，每次出现都计入 \(\epsilon\)。实传播有
\[
     \|A-T^{N/2}\|_{\rm HS}^2\le Z\epsilon,\qquad
     \|A^*A-T^N\|_1\le 2Z\sqrt\epsilon .                           \tag{D2}
\]
对复时间先在有限可逆矩阵证明。顶点上只有一个因子含实时间。让全部虚部逐次越过其它因子，因虚部之和为零，得到一批共轭正收缩在 \(T^{N/2}\) 的两边作乘法。把 \(v=T^{N/2}/\sqrt Z\) 看为 Hilbert–Schmidt 单位向量，左乘、右乘均为此空间的正收缩 \(Q_i\)，且 \(\langle v,(I-Q_i)v\rangle=\operatorname{Tr}\rho(I-P_i)\)。用
\[
 \|v-Q_i w\|^2\le
 \|(I-Q_i)^{1/2}v\|^2+\|Q_i^{1/2}(v-w)\|^2
 \le \langle v,(I-Q_i)v\rangle+\|v-w\|^2 ,
\]
第一步因行算子 \(((I-Q_i)^{1/2},Q_i^{1/2})\) 为余等距。沿两边的乘法依次使用该式。再对每个 Hilbert–Schmidt 单位测试的配对用三线定理。有限秩极限同上。最后由 \(\|A\|_2\le\sqrt Z\) 及拆差得迹范数界。故给定有界端点插入，按原热圆归一的绝对误差有同一预算。传播源范数趋零时，相对误差仍要单独控制。

## 3. 二进排程和完整热概率列

取 \(J\) 层，\(\Pi_0\le\ldots\le\Pi_J\) 为正交投影。定义
\[
 C_J=\Pi_J T^{N/2^J}\Pi_J,\qquad C_j=\Pi_j C_{j+1}^2\Pi_j.
\]
展开热迹后，同一时点的嵌套投影只保留最小者。时刻零为 \(\Pi_0\)，分母首次为 \(2^j\) 的点恰有 \(2^{j-1}\) 个。写
\[
 e_j=\operatorname{Tr}\rho(I-\Pi_j),\quad
 \epsilon=e_0+\sum_{j=1}^{J}2^{j-1}e_j,\quad
 b=[(1-\epsilon)/(1+\epsilon)]_+ .
\]
由 (D1) 及逐层极小极大原理，补零后的有序本征值逐项满足
\[
 \lambda_i(C_0)\le\lambda_i(T^N),\qquad
 b Z\le \operatorname{Tr} C_0\le Z .
\]
每次平方只用同一正算子的谱函数，绝不作 \(0\le A\le B\Rightarrow A^2\le B^2\) 的错误推断。若 \(b>0\)，以帽号表示压缩后自行归一化的量，得到
\[
 \operatorname{TV}(p,\hat p)\le1-b,\qquad
 p_{\rm th}=\sum_i p_i^2\ge b^2\sum_i\hat p_i^2,\qquad
 K=1/p_1\le\frac{\operatorname{Tr}C_0}{b\|C_0\|}.                 \tag{D3}
\]
这里 TV 用半一范数，\(p_i=\lambda_i(T^N)/Z\)。
不嵌套时可将前面的空间并入后面，或者对实际单词逐次计费。

若 \(e_j\le (\varepsilon/2)4^{-j}\)，则 \(\epsilon\le (3/4-2^{-J}/4)\varepsilon\)，格步数的增加不再直接放大误差。要接[第 89 轮同表线性条件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13/math_tools/handoffs/2026-12-13/physical-seed89/UNBOUNDED.md)，一列长宽比 \(m\to\infty\) 上有
\(\operatorname{Tr} C_0/\|C_0\|\le C b m\)
即足够。必须在该轮同一物理表上控制 \(b\) 和压缩后最大根，沿指定次序传回。

## 4. 哪些自由度确实可由厚带预测

沿用 [BRIDGE](BRIDGE.md) 的 \(X,C,Y,D,H,Q_X,Q_C\)，令
\(e=\sqrt\delta+\sqrt{2\log(Z_{s-4h}/Z_s)}\)。
记 \(b_i\) 为逐元根核 \(\sqrt{P_{CD}}\) 的奇异值，\(\psi_i\) 为**左**奇异向量。粗带基的前 \(r\) 个函数可在原片上变为
\[
 u_i(x)=\sqrt{P_X(x)}\ E\!\left[
      \psi_i(C)/\sqrt{P_C(C)}\,\middle|\,X=x\right] .              \tag{D4}
\]
使用同一参考测度，取 \(P_C\) 零集上商为零。令 \(\Pi\) 投至这些 \(u_i\) 的闭包。若原物理空间只保留规范不变函数，可先作正交规范平均，原热列误差只减。则
\[
 \sqrt{\operatorname{Tr}\rho(I-\Pi)}
 \le\sqrt{\sum_{i>r} b_i^2}+e
 \le\sqrt{\sum_{i>r} p_i}+2e .                                   \tag{D5}
\]
证明是在两端把 \(X\) 的函数乘 \(\sqrt{P_{C|X}}\) 等距嵌入联合空间。相应的 \(C\) 嵌入用 \(\sqrt{P_{X|C}}\)。两者的交叉压缩恰为 (D4)。把 \(\sqrt{Q_C}\) 截到前 \(r\) 项，在联合空间逼近 \(\sqrt{Q_X}\)，误差由三角不等式控制。再压回 \(X,Y\) 后原核为正半步 \(T^{N/2}/\sqrt Z\)，左剩余的 Hilbert–Schmidt 范数平方就是原漏权。最后一次比较用奇异值的二范数扰动。新词的秩可能下降，投影可用 Gram 伪逆。

固定物理 \(T_{\rm box},s>0\) 时，若第 84 轮 (Q1) 成立，每个固定 \(\alpha\in(0,1)\) 有 \(M_\alpha=\sup\sum_i p_i^\alpha<\infty\)。非整数长度可把 \(\alpha s\) 向下取整后用正谱单调。于是
\[
           \sum_{i>r}p_i\le M_\alpha^{1/\alpha} r^{-(1-\alpha)/\alpha}.
\]
按谱排序可选择满足上述四分之一排程的维数 \(r_j=2^{o(j)}\)，因为任意固定正指数均可通过先取足够小的固定 \(\alpha\) 实现。对每个固定有限深度，先选所需带层使 (D5) 中 \(e\) 足够小，再让原格充分细。**不**据此宣称统一可算的细格层数、词库或跨物理体积成本。最深层若无可用粗带，谱投影只是存在性基准。

## 5. 两种核验

[finite.py](finite.py) 取单空间顶点、三条环、自带时间规平均的 \(\mathbb Z_2,Q_8\) 四维 Wilson 小模型。三环在共同共轭下分别有 8、176 个轨道，保留全部扇区。先用四条边枚举单步闭迹，再对每个耦合用 16 个格时距、五层、由精确谱加同一随机转动的嵌套空间核对 (D3)。在 \(Q_8\) 上 \(\beta=2.299188,2.510363\) 得到下端约 .72549、.56551，对应直接纯度约 .76688、.61506。这些是浮点诊断，选基使用真谱，不能充作 SU(2) 或连续极限输入。

另有 270 个复时间圆盘与开臂、36 张不对易表、128 层有理计数和一个带零谱的反例。两态斜线例在 128 次的亏量除以漏权和约为 1.99218。即使每个单项极小也不能按经典事件的系数一结算。
