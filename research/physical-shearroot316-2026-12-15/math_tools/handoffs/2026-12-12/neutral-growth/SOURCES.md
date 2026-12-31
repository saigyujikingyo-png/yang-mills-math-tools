# 证据、先例与复算范围

采用[十月固定公开源](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)作为指定 Wilson 族的定义。群、裸作用及先细化再取物理体积子列的逐条引用见[原件核验](../charge-pressure56/SOURCES.md)。这里不裁定存在性工程的外部审定状态。最终目标仍按[Jaffe–Witten 第 6 页](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)区分不同紧单群，未要求跨群有相同的隙值。

| 原始材料 | 本次使用 | 不能由该材料直接推出的部分 |
|---|---|---|
| [Baez，自旋网络](https://arxiv.org/abs/gr-qc/9411007) | 以边不可约表示及顶点不变张量标记规范子空间 | 总荷截断下的增长、空间等型比例及每个态的能量 |
| [中性截荷秩补记](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c2b7746345e99e6b9be0c6959f3d7b92ffff7e5e/research/neutral-charge-rank-2026-12-12/README.md)与工具侧给出的四个重数 | 核对 \(2V-2\) 个二元自由度及 \(15,9,6,5\) | 自由轨道投影、所有群的幂次及热权 |
| [Lecouvey–Lesigne–Peigné](https://arxiv.org/abs/1010.2341) | 对照张量分量与 Weyl 室随机游走的联系 | 这里直接用张量特征标、Casimir 跳跃二矩、Poisson 化和正次解，不要求给定表示为极小权 |
| [Knapp 定理 5.110](https://www.math.stonybrook.edu/~aknapp/download/Beyond2-clickable.pdf#page=353)、[Vogan 权分解](https://math.mit.edu/~dav/757repweights.pdf#page=2)、[MIT 第 26 讲](https://ocw.mit.edu/courses/18-745-lie-groups-and-lie-algebras-i-fall-2020/mit18_745_f20_lec26.pdf)、[Pham 定理 10.20](https://math.uchicago.edu/~may/REU2023/REUPapers/Pham.pdf#page=25) | 最高权参数、Weyl 字符公式和积分公式 | 式中的群依赖常数、六次积分界及标记频率由本稿选择 |
| [Giusti–Meyer](https://arxiv.org/abs/1011.2727)、[Della Morte–Giusti](https://link.springer.com/article/10.1007/JHEP05%282011%29056) | 对照平移边界、按量子数分离的热迹 | 本文逐项处理原磁半权与动能截断，没有借用抽样收敛速度 |
| [格点 Yang–Mills 自由能](https://link.springer.com/article/10.1007/s10955-026-03649-4) | 核对弱耦合自由能研究对象，另见[分块稿来源](../charge-pressure56/SOURCES.md) | 此处需要在改变时间周期时保留误差并消去真空值 |

本轮另比对项目公开来源清单。未将未公开模型的会话或无原件的结论作为引理。选出的做法是先给原核的局部显式替换，再在保留交叉项的整表上验证，再构造低能加态检验外推。它不把原核的空间投影与热谱投影混为一项。

## 本目录的离线检验

运行本目录的 check.py。仅使用 Python 3 标准库。

* 递推六价重数，比较两档耦合的截断，并用大整数验证完整中性表和零动量剪切块的四个下端。枚举四格和六格全部 \(3072,10368\) 个空间变换后的十二边无向表。
* 对基本表示 \(SU(2)\) 核对 513 个标签的跳跃一、二矩和可逆性。对 33 个次数上限，逐 Fourier 模核对 \(t=6j+3\) 的消去，并检出降一阶就会留下的模。
* 在交换两张圆的有限 Fourier 例上保留非对易。单圆电半核 \(e_l=(1+s l^2)^{-1}\)，磁半权是 \((2+\cos x)/3\) 的正交压缩，\(b=e M^2 e\)。取 \(P_0=(I+\mathrm{swap})/2\)，标记为移频 \(p\)，单圆 \(t=e^{-1}p e P_{\le1}\)，双圆 \(T=(t\otimes I-I\otimes t)P_0\)。12 例均以分数核对 \(\operatorname{Tr}T^* B T B^{n-1}\) 的下端与 Schatten 上端，保留交换项全部交叉。这里 \(B=b\otimes b\)。该例检验矩阵运算，未当作四维规范场。
* 对 999 组有理内缩参数同时检查两个能量尾的指数为负。极限论证和一般群估计的依据是正文中的不等式。
