# 两次第一阶全同、第二阶异号的正转移对照

围绕 \(4^3\times224,\beta=2.299188\) 冻结目标，把母体的前三个时间矩与已有两词的整个传播空间共同固定。所得两个有限正转移模型在原三批外链的十二维整链工作椭球里，分别通过原有的三个独立单目标区间，也通过已用的短圆纯度下端。第二阶原行恰为相反的两个有理数。它们检验在原有精度下能从这些统计量推断什么。各向同性 Wilson 作用和同一真实三片条件积分仍提供独立信息。[第一批固定样本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/propagated-inner-arms-2026-12-03) · [第二批冻结及验收](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f91af355842c94eec07e84aeda52b12cea201a1b/research/propagated-inner-arms-2026-12-03/scalar/shear_column_wall.md) · [含真实场刷新概率的原作用下界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a7a1d9a86a3611207297e8a62792cb82b496a189/research/propagated-inner-arms-2026-12-03/scalar/shear_column_field.md)

## 从同帧十二列能补回多少

取 \(U=(M,R)\)、\(j=(1,1)^\top/64\)、\(J=j^\top U\)，令 \(a_s=\langle U,P^s v\rangle\)、\(G_s=\langle U,P^s U^\top\rangle\)、\(W_s=\langle v,P^s v\rangle\)。一格步 \(k=2\) 的十二列为 \((a_3,a_4,G_2,G_3,W_3,W_4)\)，每个实对称二阶矩阵用三个坐标。记
\[
 S=N_2(J)-W_4/16,\quad y=P(Pv-J),\quad
 b=a_3-a_4-(G_2-G_3)j=\langle P U,(1-P)y\rangle .
\]
\(\tfrac12\|(1-P)y\|^2\) 的投影下端为 \(\tfrac12 b^\top G_2^+ b\)。在新 128 链上其代入点估约 \(4.84687\,10^{-7}\)。直接从保存的浮点数作为精确二进制有理数重算，在 \((S,b_1,b_2)\) 的回溯三维工作椭球内，点 \((-10^{-6},0,0)\) 的距离平方为 4.68786，整链临界值 9.01577。允许的热修正可取零。下文还给真正正谱的全十二坐标对照。[三行检查](../math_tools/handoffs/2026-12-03/column-wall-confirm/k2-square.json) · [第二阶原验收](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1c471bc2db2ff18cc074525ccd362c1e2f3ff85e/research/common-k2-2026-12-03/README.md) · [工具侧同帧遗漏投影](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5750cd7fb403181df3f6fa12585f7299511a95ce/research/common-k2-2026-12-03/math_tools/handoffs/2026-12-03/common-k2/ADDBACK.md)

## 共同的时间矩与不同的第四矩

取单真空和十个不同传递本征值 \((1,3,5,8,12,18,26,40,56,67)/100\)，各重数六。每个本征空间可容纳三个立方剪切双重态。每个方向在该能级给三向量 \((M_i,R_i,v_i)\) 的同一实对称正定三阶 Gram 矩阵。固定的有理文件列其次序为 \((MM,MR,RR,Mv,Rv,vv)\)。逐阶正主子式严格为正便给出向量。所有观测按这些矩阵的相应条目乘 \(x_i^s\) 再求和。[完整有理分解](../math_tools/handoffs/2026-12-03/column-wall-confirm/k2-atoms.json)

两个模型在每个能级共用前五个条目。只有最后一项不同。其中心配置满足 \(S=0\) 和 \(b=0\)。在五个节点 \(x_i\in\{.01,.03,.08,.26,.67\}\) 令 \(c_i=1/\prod_{j\ne i}(x_i-x_j)\)，其他点令 \(c_i=0\)，乘积只在这五个点上取。对最后一项分别加减 \(3c_i/10^7\)。由四阶差商，\(\sum c_i x_i^k=0\) 对 \(0\le k\le3\) 成立，\(\sum c_i x_i^4=1\)。这给出以下精确性质。

- \(M,R\) 的所有有符号时间配对及它们与 \(v\) 的所有时间配对逐阶相等，\(W_0,W_1,W_2,W_3\) 也逐项相等。两批第一阶的十二个母体值完全相同。在第二阶，十二项中仅 \(W_4\) 相差 \(6\,10^{-7}\)。
- 原两条第一阶行在两模型上分别约为 \(-4.20659106\,10^{-5},\ +4.96780166\,10^{-6}\)。第二阶 \(S\) 则分别等于 \(-3/160000000\) 和 \(+3/160000000\)。两种情形都严格 \(b=0\)，允许 \(PM,PR\) 全体线性组合仍从上述导数平方投影取不到正下端。
- 共同普通热迹为 \(Z_n=1+6\sum_i x_i^n\)，所以 \(Z_8-1=.305735330\)、\(Z_{16}/Z_8^2=.592662777\)、\(Z_{48}/Z_{24}^2=.999186181\)。两个模型都有正源隙，完整源的物理损失能满足 \(W_4-W_5\ge .33W_4\)。仅凭冻结投影行即可漏掉该损失。

每个模型也能用满足严格正概率的平稳可逆有限链实现。取 61 点均匀分布，在逐次分开一个原子的嵌套分割上作条件期望 \(E_j\)，使其秩为 \(j\)。将全部本征值按降序写成 \(\lambda_1=1,\ldots,\lambda_{61}\)，\(\lambda_{62}=0\)，设 \(P=\sum_{j=1}^{61}(\lambda_j-\lambda_{j+1}) E_j\)。这个对称随机矩阵的每个入口至少为 \((1-.67)/61\)，相邻分割子空间之差给规定的谱。同一 \(P\) 上可固定 \(M,R\)，改变 \(v\) 在每个能级的第三个方向的取向与长度，得到上面的一对。任一去真空源也可表示为一阶时间差，因为 \(I-P\) 在零均值子空间可逆。

若还要求同一中央向量 \(v\) 也固定，可取上述两个扰动幅度的 \(1/128\)，第二阶号仍相反。记 \(K\) 为全部传播空间词张成的子空间。每层在 \(K\) 中的源投影相同，余方向的平方长度为 \(s_i\pm\epsilon t_i\)，其中 \(|t_i|<s_i\)、\(\sum t_i=0\)、\(\epsilon=1/128\)。在 \(K^\perp\) 的非真空部分将两个等长余向量在它们的平面内旋转到一起（第二剪切分量可作相同旋转），在其余部分和真空上取恒等。由平方根相减，\(\|Q-I\|\le\epsilon/\sqrt{1-\epsilon}\)。相应 \(P\) 与 \(Q^\top P Q\) 在 \(K\) 上相同。在非真空空间先减去谱区间中心 \((.67+.01)/2\)，得传递扰动范数至多 \((.67-.01)\epsilon/\sqrt{1-\epsilon}< (1-.67)/61\)。因此两条链在同一状态空间中均逐项严格为正，使用同一组中央输入也给异号。此变体固定的是边界波函数，对应一阶差的原始前像可随核变化。

## 工作范围与复算

对三批保存的原帧分别计算 32、128、128 个外链均值，按十二列求精确有理协方差。各批使用整链均值独立、近似多元正态的 Hotelling 工作模型；各自取双向总风险 .035，真空修正仍取原 .015 事件。此处是回溯的完整矩形数据的椭球检验。它与三次预置的一维主区间分别解释。三档距离平方依次为 16.58938、24.86239，末档为 23.12260 或 23.14379。程序在每批将距离向上取整，以有理二项和检验 Hotelling 尾概率严格大于 .035。两个候选也逐条进入此前单独报告的三个一维工作区间。检验对象为真空矩与已给的纯度下端；共同热谱不代表同一 Wilson 格点作用。最近的 \(h=4a\) 整列确认档使用 8e742267，本反例没有使用那批数据。[所有统计量、纯度和严格符号](../math_tools/handoffs/2026-12-03/column-wall-confirm/k2-joint-report.json) · [同源整列确认发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/z2-column-wall-2026-12-03)

~~~sh
python3 -B -m scalar.shear_column_k2_square
python3 -B -m scalar.shear_k2_joint_control
~~~
