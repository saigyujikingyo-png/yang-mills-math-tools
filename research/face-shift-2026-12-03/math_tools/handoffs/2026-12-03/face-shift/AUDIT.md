# 第十二轮复核和来源

## 有符号端片核

核读 [face-polynomial 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/31ca3d103d8a97232888e97b64dfeac0018cfe71/research/face-polynomial-2026-12-03/math_tools/handoffs/2026-12-03/face-polynomial/README.md)，BAND 的 Git blob 为 `d156444e3fbbded9996e2f115d2148dcb6b2c587`。[固定包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/31ca3d103d8a97232888e97b64dfeac0018cfe71/research/face-polynomial-2026-12-03/wilson-face-polynomial-2026-12-03.zip) SHA256 `6c177ca9f95520e411c175e83357f0c01c02563381ad8819becd2f7efb078788`。134 项独立下载、与原输入比对、解包重跑。另在完整工作区用原 16 份 \(12^3\times6\) 场核过八条链的双标签直接展开和分离写法。独立包不含这批二进制大场，离线采用上游的汇总表及合成试验。

[原 BAND](../face-polynomial/BAND.md) (4)–(8) 的关键检查如下。

1. 对第一张和第二张片的变量分别作实轴旋转与虚移。实旋转在积分算子两端只改变 Haar 坐标。每根端边属于该臂一张时间面、四张半权磁面。磁面有 j 条被移边时，取逆边需要对原实线性四元数共轭作复线性延拓。偶数个虚因子加上所有 cosh 的实部增量由 \(\cosh(jy)-1\) 支付。积分内部的时间键不改变逐核绝对值上端。外端两步不带源，带符号的中间核绝不逐项取绝对值。
2. 若单步核满足 \(|K|\le c S\)，偶次 Schatten 迹的 N 个核逐个取模，给 \(\|K\|_{S_N}\le cZ_0^{1/N}\)。中段在 \(S^{r(1-z)}A_i S^{t(1-z)}\) 上插值，左端 Hilbert–Schmidt，右端四范数。其虚幂仅作用于支撑空间。也可先在单调谱截断上证明，再用 Schatten 范数收敛。补余幂的倒指数之和为 \(z/4-2/N\)，故总倒指数
\((1-z)/2+z/4+z/4-2/N=1/2-2/N\)。取 \(z=\max(1/r,1/t)\) 正好够扣两个端步。所有分量平方先求和再用 Hölder，只有一份 B。若 \(r=1\) 或 \(t=1\) 就须付整个 \(M_4/D\)。
3. 对独立轴平均得到 \(h_j=\sum_{m=-j,-j+2,\ldots,j}e^{2my}/(j+1)\)，最高权 j 的值随 j 增大。所有高频边同时要求 \(j>J\) 才能相乘；原随机场边不独立。完整压缩收缩可张量单位算子，最高权 \(j_1+j_2\) 嵌入两表示的张量积，左右各自的矩阵系数向量点态单位。固定有高频的边后，每边再生核损失至多 \(L=\sum_{j=0}^{2J}(j+1)^2\)。只在规范不变向量上验收不能照搬这一步。
4. 两侧分解为恰好超阶的边集 I、K。真空高频估计在每个集合上对全部标签先求平方和。交叉项的费用按并集 \(I\cup K\) 收 L，再按重数 \( |I|+|K| \) 收 u。每边四种选择给 \(1+L(2u+u^2)\)，扣除全低项。上端把压缩测试延零后用原归一向量的迹距离，下端需要原收缩和其投影两次误差。这里没有把上游的误差改成新密度表的误差。
5. 局域插入和端片间的正缓冲、同周期真实四次矩、D 的逐 q 正极限是 \(B\to1\) 的额外要求。若贴着切口或拟合源随格剧烈增长，(4) 的有限格表仍需实测 B。若源本身须先近似，另付原反射范数的相对误差。

[移缝的两个插入及同圆归一](SEAM.md) 用有限实矩阵及联合频率交叉核验。上游 \(a,b,c\) 是 \(v,Lv,R^{-1}v\) 的三个配对，余弦表示中 \(R^{-1}\) 是右乘 U。用远臂 \(t\) 的热位移上端时 \(N/t\ge2\)，所以 \(|1-U|/2\) 的高次谱矩可由二次矩上控，且 \(M_4/D\) 不能提前删去。缝本身的归一比和一个裸词的 D 都没有被旧同长亲和度上端支付。

[裸磁面](../face-polynomial/WILSON.md) 的四根私有边可以选成不共作用面。原反向一步先留同边二阶径向成本 \(8\lambda^2\)，再按不同边求和。经四面总成本和 \(\beta^2W_0\ge1/9\) 给 \(W_1/W_0\ge1/2881\)。两个相邻端的读数应使用真实热圆插入。对 \(n>N/4\) 利用另一片先作时间平移和反射。无参照双列只需用 \(I-U^2\) 再做上述四面比较，二倍位移为恒等的情形必须剔除。有限步下端不推出物理长时下端。

## 检索和适用范围

2026 年 12 月 3 日重新读取项目 `python3 -B math_tools/tool.py feeds`。GitHub、INSPIRE、arXiv 仍在同一 48 小时刷新周期，输出 SHA256 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。定向原文复查如下。

* [Giusti、Meyer 的移位边界动量生成函数](https://arxiv.org/abs/1110.3136)第 3 节，以及[有限体积 Ward 讨论](https://arxiv.org/abs/1211.6669)。保留对普通热迹的归一。这里另考虑有源臂分别穿缝的矩阵元，用显式 \(U^{r+1} B U^{-r}\) 与两端 Fourier 联合律交叉复核。有限周期以外的热力学极限没有直接引入。
* [Draper 与 Gupta，Impact of Irrep Truncations on Quantum Simulations of QCD](https://arxiv.org/abs/2610.23681)。以 Euclidean 采样及弱耦合微扰研究 SU(3) 基态单边表示的相对概率。可借用的检查是把每个不可约表示与全体被遗漏的权重分开。研究对象与这里含符号的 SU(2) 两片密度不同。故独立用字符测试逐权检查，并用多边容斥检验累积误差。
* [Ciavarella 等，Truncation uncertainties for accurate quantum simulations of lattice gauge theories](https://arxiv.org/abs/2508.00061)。在电基上处理截断及局域读数的误差。这里用端片实际可见边集合 E 控制读数，条件依赖由复移与内部积分处理。原文中的实时间泄漏估计不作本项目的欧氏源上端。
* [Ólafsson、Schlichtkrull 的紧对称空间 Fourier 研究](https://arxiv.org/abs/0804.3759)给解析延拓与 Fourier 数据的背景。其小支架条件不能作为这里全片密度的前提。[DENSITY](DENSITY.md) 在 SU(2) 上直接用类角、字符和移线证明，保留全部端片。
* OpenAI 和 Anthropic 的同期官方数学工作沿用[同日核读清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a54643851b108677f809567df444fd941c776803/research/cycle-entropy-2026-12-03/math_tools/handoffs/2026-12-03/cycle-entropy/SOURCES.md)。本轮将搜索有理尺规与认证最终数值分离，同时做错归一、旁观态和复角符号检查。未使用未公开模型内部记录。

[22 条 Lean 声明](FaceShift.lean) 限于标量恒等式和不等式。多边延拓、反射正传递、复插值及物理极限属于纸面推导。全部样本读数为回溯检查。
