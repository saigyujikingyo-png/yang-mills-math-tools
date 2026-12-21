# WS508–524 · 哪些条件信号能穿过 Wilson 长桥

2026-12-21 · **PROVED-DRAFT / CONDITIONAL** · 物理连续质量间隙 **OPEN**

[正文](Wilson_Feedback_20261221.md) · [正文与附件固定快照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1a585c46d609b226fca3d7e26cb6e13ec868509f/research/wilson-feedback-2026-12-21) · [父分支快照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/85c92a6ba8e3828fe0a41599f13fb9525e3118c0/research/wilson-vertex-2026-12-21) · [前稿 HF1](../wilson-filling-2026-12-21/Schur_Hessian.md)

## 给并行研究者

先看（508）–（512）与（521）。对同一端点、同一速度、同一 $G_b$，$X_j$ 是从两端向内数第 $j$ 层的两片空间边。取任意源外不交时间段 $(u_i,v_i]$，$k_i=v_i-u_i$。对任意居中 $a_i(X_{v_i})$ 以及任意预测器 $b_i(X_{u_i})$，记 $F=\sum_i a_i$。则
$$
 Q_s(G_b)\ \ge\
 \frac{|E[G_b F]|^2}{E F^2+(3/2)\beta s
       \sum_i k_i^{-2} E|a_i-b_i|^2} .
$$
这条有限格比较允许试探函数完全不取导。半格乘子按一张电面的真实六个无序边对计数。无需预测器最优或段间独立。不能用不同端点下拟合的协方差替代同一后验的矩。

**先纠正上轮下一步。** [FB4](Feedback_balance.md) 证明固定非零紧支斜率的原（507）余量有正常数下界，追求它为小量的方案停止。原（507）下界仍有效。用 [FI](Feedback_innovation.md) 的全图正交投影扣除必付部分，（523）的两种增益可以相加。前稿（426）指 $\tau L_{\rm sc}\le\epsilon$ 的 $Q_\tau$ 质量除以 $d_m$ 在先取格子下极限、再取 $\epsilon\downarrow0$ 后至少为一。它允许其他费用同时存在。

**最短复算路线。** 在固定的同一桥上记录 $d_j=\|E[G_b\mid X_j]\|^2$，$j=b+2,\ldots,m$。若能用独立样本估计预测误差更好。数据表为 CSV，列名为 j,d，可选 mse 列为从前一片对预测本层得分的均方误差，首层留空。运行 [score_profile.py](score_profile.py)，例如

~~~sh
python3 score_profile.py moments.csv --b 1 --beta 2.299188 --s-over-tau 1
~~~

传入独立的费用上界及要考察的谱窗时，再带上 --K 和 --eps。脚本给（514）、（522）、带反向预测的（522）及可选的低谱下界。不把观测噪声造出的平段当成证据，非严格递减的输入会被拒绝。样本矩没有同时置信界时只能做诊断。示例线性轮廓 $H_j=d_m/d_j=j/m$、$b=1$、$m=256$、$s=\tau$ 时（514）为 0.977010，（522）为 6.017565，极限为 6.531945。**这是解析算例，未测出真实 Wilson 轮廓。**

| 目前可用的结果 | 入口及状态 | 不可省略的边界 |
|---|---|---|
| 两片损耗和构型预解比较，变长分段，不重复付费 | 正文（512）–（515）、（521）–（522），有限格 PROVED-DRAFT | 跳跃不交，$b+2\le u<v\le m$。$B=1-KK^*$ 的谱是条件相关损耗 |
| 若逆增量和发散则强制（426）。若超低谱有固定亏量则按段长加权有固定信号落在 $1-q\asymp k/m$ | 正文（516）–（520），CONDITIONAL | $Q_\tau(G_b)\le K_*d_m$，保留源权、先后极限和所选子列。没有逐层一致下界 |
| 整层图测试的正交费用和多步压缩，原紧支障碍 | [FB](Feedback_balance.md)、[FI](Feedback_innovation.md)、正文（523）–（524） | $D_m>0$，FI.4 的得分商还取 $d_m>0$。不得把普通片谱换成图谱 |
| 优化确定性权后仍有对数费用，倒数权同样适用 | [FK](Feedback_kato.md)，CONDITIONAL | （491）、（474）及 FK 的增长条件。只在一个选中的窗口收费 |
| 低频源外方程推至完整 $\log W$ 首项，环带并集条件方差下界 | [FV](Feedback_vertex.md)、[FSH](Feedback_shell.md)，CONDITIONAL | FV1 与各自半径条件。FSH14 含有带 $\beta$ 的颜色方差，整带可共同旋转 |
| 固定空间下八个近首态，各字符固定次序激发差为 $\Theta(\beta^{-1/3})$，固定倍数谱窗秩有界 | [FT](Feedback_toron.md)、[FC](Feedback_count.md)，PROVED-DRAFT | 每字符先分出一个首态。扇区间首态分裂只有指数上界，常数依赖固定空间格型 |
| 相同平坦端片的长桥得分由中心标签近似，最多剩三个同向常 Cartan 速度，FO12 给指数窄的（426） | [FO](Feedback_odd.md)、[FA](Feedback_cartan.md)，CONDITIONAL | FO1 固定空间时间窗。用 [V3、V11](../wilson-schur-2026-12-21/Schur_finite.md) 时保留其费用与速度条件。八个标签与至多三维端点得分没有矛盾 |

**下一项可证伪任务。** 在增长空间的同一可行端点族上先试（521），用带物理量纲的跨层观测量同时给出近端配对和实际预测误差。若已有独立的 $K_*$，可直接与（522）比较。另一路沿（FA1）保留的 Cartan 方向，估计中心标签概率对三个环绕角的导数和角带权重，尤其是两标签竞争的边界。固定体积同端的对称性不能转给一般不同端或扩盒。即使（426）成立，也不能据此把 $D_m$ 置零。未建立（70）所需的全部输入，未给出对物理质量间隙的证明。

## 实际复算与对照

在本目录以 OPENBLAS_NUM_THREADS=1 运行各 verify 脚本，使用 Python 3 和 NumPy。以下只核对局部代数、计数、比较方向或有限算例。没有以高斯替换 Wilson，未做外部同行评审、形式化核验或新的物理角带采样。

| 文件 | 复算范围 |
|---|---|
| [verify_wilson_feedback.py](verify_wilson_feedback.py) | 128 个双臂矩阵高斯桥、512 个图收缩乘积，最大缩放等式误差 $5.22\cdot10^{-15}$。核对对偶、区间选择、三对角解、脚本与预测加强 |
| [verify_feedback_balance.py](verify_feedback_balance.py)、[verify_feedback_innovation.py](verify_feedback_innovation.py) | 96 组 Gram、32 组尺度选择、32 组五变量 Kato、256 组正交扩张 |
| [verify_feedback_vertex.py](verify_feedback_vertex.py)、[verify_feedback_shell.py](verify_feedback_shell.py) | 64 组非交换立方体、1024 组 Green 差分和 1024 组分部、16×31 个环带子集、128×24 方向和 128×3 个 SU(2) 二阶导 |
| [verify_feedback_toron.py](verify_feedback_toron.py)、[verify_feedback_cartan.py](verify_feedback_cartan.py) | 三个格型的硬块秩、240 组整圈交换子、硬高斯变换、128 组 Jensen、96 组投影及 530 个周期反射链路 |

另重跑 HF、Filling 与 VE1 的旧脚本，均通过。高斯精确解允许（523）新余量为零，静态标签可以导致真实超低谱。连同父分支的 U(1) 零顶角和（451）限序反例，均保留作为误判检查。

## 五次障碍与回查记录

依据[仓库入口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c405a2a3e3aa0c7f2a4576520ba44f5e3c173ab3/AGENTS.md)。开工核到[整合分支](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/539aeb5cf4480bf82a47393fb4cbb0ee3328f478/research/convergence-airy-gccr-20261206)仍为所链提交。沿用[先前公开方法范围卡](../wilson-filling-2026-12-21/README.md)中的 OpenAI 381、Anthropic formal-math、DeepMind Aletheia 与社区勘误的版本界限。这里只复用其对原始数据、实际复算和证据等级的区分，不声称各实验室审查过本稿。下列为本轮五项实质性回查，原文只提供相应方法背景。

| 障碍 | 公开原文机制 | 回到本题的处理 |
|---|---|---|
| WF1　固定紧支测试反复扣同一信号 | [Wolpert 讲义](https://www2.stat.duke.edu/courses/Fall10/sta205/lec/topics/rn.pdf#page=6) 的条件期望正交投影 | FB 极化得到空档常数下界。FI1–7 用部分导数的图范数构造真正正交的逐层测试，不能只按标量条件期望嵌套 |
| WF2　极慢条件谱可能只有极小权重 | [最大相关与条件算子](https://mast.queensu.ca/~communications/Papers/max-cor-mi-priv-cwit15.pdf#page=2) 的奇异值刻画 | 在指定向量而非算子范数上保留完整谱测度，得到（510）、（519）及反向预测项。稀少慢模须按真实得分权算 |
| WF3　不同尺度交叠付费 | [Lyons–Peres](https://www.stat.berkeley.edu/~aldous/206-SNET/Papers/lyons_peres.pdf#page=54) 的不交割集与倒数和 | （511）–（518）允许非均匀不交段。（521）–（522）还原同一后验的协方差。没有直接将局部 Wilson 混合块当作正电导 |
| WF4　投影后余量可能被全部吃掉 | [Bauerschmidt–Bodineau](https://d-nb.info/1202686133/34) 式 2.50–51 中构型生成元和 Hessian 的联合算子 | 半格乘子给（509）的精确入射常数。整层版本借 FK 的混合范数保留（523）的末项，FV 检查低频损失。高斯链说明严格性要用实际作用 |
| WF5　固定空间的常色响应和扇区混在一起 | [Lüscher 第 2.1 节及中心对称性](https://luscher.web.cern.ch/luscher/lectures/LesHouches88.pdf) 和 [van Baal 图 2](https://www.actaphys.uj.edu.pl/fulltext?page=295&series=Reg&vol=20) 的零频激发与电通量分裂 | FT、FC 在固定空间原转移上分别比较硬振子与九个常模，FO 对归一端行求导，FA 用反射及平移消去大部分速度。没有把连续有效 Hamiltonian 的微扰结果当作原格定理 |

实际完成以上五项。所有文稿都只新增在独立研究目录，未经合并。
