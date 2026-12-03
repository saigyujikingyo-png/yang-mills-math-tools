# 从不变子空间的构造到同一有限盒的全阶高斯试词

## 文献核对和移植边界

[Anthropic 的 12 月 2 日论文](https://hexagonmath.org/2612.00240v1)给出复 \(\ell^2\) 上只有平凡闭不变子空间的有界算子。[论文第 5 页](https://hexagonmath.org/pdf/2612.00240v1#page=5)记载内部 Claude 研究模型在 11 月 5 日通过综述接触 [OpenAI 的超不变子空间构造](https://github.com/openai/math/tree/main/preprints/Backward-intertwiners-and-a-transitive-commutant-September-27-2026)，11 月 14 日形成证明，研究人员核读并参与改稿。对一个算子不变和对其全部交换子不变有不同量词。旧块间的对易投影会给新目标留下不变空间。新构造用小扰动耦合块，并保留分块近似操作能力。

我核对了 [Statement](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/Statement.lean)、[Solution](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/Solution.lean)、[构造](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/Minimal/Construction.lean)、[取极限的差别](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/DEVIATIONS.md)和[该版任务日志](https://github.com/anthropics/formal-math/actions/runs/46938503872/job/143666838606)。日志取到 6bb031d7，两个主要定理只列标准三公理，nanoda 与 Lean 默认内核都接受。纸面采用延拓后范数极限，形式化可走零延拓后强极限。这里只读了公开构建，未本地重编该工程。公开材料无法还原模型内部注意力或全部尝试。

可学的步骤是先测见证敏感度，再让所有后续误差受原余量控制。不能把非正规幂零块装进正自伴转移。对角例 \(T_j e_k=\min(1-1/(k+1),1-2^{-j})e_k\) 的每个旧坐标最终完全固定，相邻算子范数误差可求和，极限非真空谱仍趋于 1。给所有层同一个下端才是本项目的要求。

配套评阅给出了端片分组、有限幂的传递和共同余量预算。我重算了随附的有理数示例。下文独立实现可用于原转移的加强，不公开附件内容。

## 1　保留符号的跨层误差

设 J 是等距嵌入，两层转移 T、S 是收缩，\(D=TJ-JS\)。固定多项式 \(p(z)=\sum a_kz^k\)，令
\[
 q_i(S)v=\sum_{k>i}a_k S^{k-1-i}v,\qquad
 p(T)Jv-Jp(S)v=\sum_{i=0}^{\deg p-1} T^iD q_i(S)v .
\]
这从逐项伸缩相消得到。若可获得这些向量的联合 Gram，误差平方就是所有项的带符号和。只知同层的 D 配对时，用 \(\sum_i\|Dq_i(S)v\|\)；只知各幂缺陷时再用绝对值和。两次放宽都有可能丢失主项。[有理对照](buffer.json)中第一次绝对值预算为 \(5/8\)，合并同幂后为 \(3/8\)，完整误差只有 \(1/16\)。

应用于投影波时直接用 \(p(x)=x^{4n}-a_n(1-x^4)\) 及 \(xp(x)\)。若另一格的投影系数为 \(\tilde a_n\)，另付 \(|\tilde a_n-a_n|\|(1-T^4)Jv\|\) 或其在另一格的对应量，取决于先变哪一侧。设目标向量误差为 e，单位范数试词的响应误差至多 e。响应下端取正部，分母范数上端加 e 后再平方。系数、成本、源匹配和观测协议也须各自传递。实际不同格之间的 J 与联合配对仍待构造。

## 2　一个字典覆盖同一盒内所有晚阶

使用[主控正半步](../../../../scalar/shear_gaussian_innovation.md)的同一开臂和不变真空。\(M=3L^3,\ D_0=4M\)。把空间片 X 运输到 Y 的坐标，取
\(G=\sqrt\beta(X+Y)+N\)，N 为标准高斯。记 \(m(G)=E[f(X)\mid G]\)。在这个耦合下 X、Y 给定 G 后独立同律，所以
\[
 \mathcal I(f)=E\operatorname{Var}(m(G)\mid Y).
\]
若 A 是某个有限分箱字典的函数，则
\[
 \mathcal I(f)-(2J_A-C_A)=E\operatorname{Var}(m(G)-A(G)\mid Y)
 \le E|m(G)-A(G)|^2.                                                     \tag{1}
\]
这里 \(J_A,C_A\) 均用三片读出，定义见[读数](BUFFER.md)。

把 \([-R,R]^{D_0}\) 分成边长至多 w 的矩形，箱外关掉。每箱用其总体均值 \(A_b=E[f(X)\mid G\in b]\)。同一箱内任意两点 \(g,g'\) 对 X 的后验似然比最大值除最小值至多
\(\exp(2\sqrt{\beta M D_0}\,w)\)，因为 \(|X|=\sqrt M\)。若一个非负似然比均值为 1、最大最小之比至多 r，则其方差至多 \((r-1)^2/(4r)\)。对两点后验的差用 Cauchy，可得
\[
 |m(g')-m(g)|^2\le \sinh^2(\sqrt{\beta M D_0}\,w)\operatorname{Var}(f\mid g).
\]
先在箱内平均 \(g'\)，再积 g。箱外用条件 Jensen 及给定 X、Y 后的高斯尾。因各坐标平移至多 \(2\sqrt\beta\)，得到适用于任意 \(L^2\) 波的统一算子误差
\[
 \boxed{\quad \mathcal I(f)-\sup_{A}(2J_A-C_A)\le
 [\sinh^2(\sqrt{\beta M D_0}\,w)+2D_0e^{-(R-2\sqrt\beta)^2/2}]\|f\|^2 .\quad} \tag{2}
\]
要求 \(R>2\sqrt\beta\)。给定箱子后的计算只依赖一维正态分布函数之差的乘积。系数 \(A_b=E[Fp_b]/E p_b\) 用同源臂 F 可定义，未调用基态的数值。给定真空时的原框允许坐标试词。若要逐项规范不变，可对每个箱指示函数做共同空间规范群平均，响应不变，成本按 Jensen 不增。先在共同框计算有符号轴差，保留完整协方差。没有对不同箱分别挑选物理源。

两盒 \(L=4,6,\ \beta=2.299188\) 共用 \(R=12,\ w=1/(20000M)\)。大括号小于 \(3\,10^{-8}\)，只用 \(2\sqrt\beta<4\)、\(\sqrt{\beta M D_0}\,w<1/6000\) 和 \(e>2.7\) 即可。由[全阶估计](PHYSICAL.md)得

| 同一字典内的最优总体量除以 \(N_n\) | \(4^3\) | \(6^3\) |
|---|---:|---:|
| \(f=z_n\)，保留 \(s/9-3\,10^{-8}\) | \(>8.38\,10^{-7}\) | \(>4.66\,10^{-7}\) |
| \(f=Pz_n\)，保留 \(s(.1\sqrt s-3\,10^{-8})\) | \(>2.18\,10^{-9}\) | \(>9.43\,10^{-10}\) |

第二行先按 \(\|Pz_n\|^2\) 控制相对误差，再用平滑下端。直接从 \(s^{3/2}/10\) 扣 \(3\,10^{-8}\) 会失去正号。两行均沿用原 8,192 帧的工作输入，适用于每个 n，包含 \(Pz_2\)。字典固定，系数随波变化。没有逐项测得分箱响应。箱数可高达 \((480000M)^{4M}\)，因此这是有限覆盖定理，不能当作可穷举的实验方案。它也没有提供跨空间体积、固定物理 h 的共同常数。

## 3　可承受的下一项实验

对同一组三片，在 Y 上先冻结一个可测分组，例如去迹剪切梯度的范数区间。每格共用同一组嵌套阈值，保留同帧方向和全部交叉。若条件零均值成立，按分组的未归一响应和成本记为 \(b_i,D_i\)。最大证书为 \(\sum_i b_i^*D_i^\dagger b_i\)，比固定系数的增益恰是
\[
 \sum_i(c_i-c)^*D_i(c_i-c),\quad D_i c_i=b_i,\quad (\sum D_i)c=\sum b_i.
\]
这是逐格完成平方。奇异 Gram 只在响应位于像空间时使用。区分新旧词时，先去旧词的投影，再比较剩余方向。付费验收可跳过病态逆矩阵，直接用独立训练冻结的 \(c_i\) 检验
\(\sum_i(2\Re c_i^* b_i-c_i^*D_i c_i)-\kappa N_n\) 的联合下端。不能读取被刷新变量选组。对逐列响应，分组也只能读合法前缀。三片与整列是两条不同的实验，不合并同一份时间损失。
