# 第 89 轮　用共同标记和整数热谱压缩质量间隙所需的检验

本轮沿用[十月 Wilson 构造的固定源码](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)、[实形状表](math_tools/handoffs/2026-12-12/physical-axis84/README.md)及[各支撑相的计数传递](math_tools/handoffs/2026-12-12/physical-cooling85/RANK.md)。固定同一群和历史，先在每只原盒上细化，再取扩盒极限。辅助矩形、平移和中心缝使用该次细化的同一裸作用。沿用第 84–88 轮逐条列出的纸面输入，包括在正时间取到热表所需的上端。本轮没有独立形式化这些输入，也没有测到或证明原大耦合参数轨迹通过下列动力学门槛。

## 1　最短的充分条件

在任一相容第二层实表，对物理边长 \(T\) 的立方空间和时间 \(s=T/m\)，写 \(K=\mathscr Z(s;T,T,T)\) 为**普通真空归一热迹**，含 Gauss 投影、全部可读的中心扇区和所有重数。

| 一份足够的输入 | 对每个指定支撑相 \(\xi\) 的结论 |
|---|---|
| \(m\ge2^{22}K\) | [LINEAR (1)](math_tools/handoffs/2026-12-13/physical-seed89/LINEAR.md) 给 \(\Delta_\xi\ge 3/(2^{19}s)\) |
| 任意固定有限 \(C\)，有一列 \(m\to\infty,\ K\le Cm\) | [UNBOUNDED (62)](math_tools/handoffs/2026-12-13/physical-seed89/UNBOUNDED.md) 给共同正隙。只须其中一项达到 \(m_*(C)\)，这个一般门槛未数值化 |
| \(b(x)=u^4P(\infty,u,u,u),\ u=u_0e^x\)，最终 \(b(x)\le3/(4x)\) | [ENDPOINT (89)](math_tools/handoffs/2026-12-13/physical-seed89/ENDPOINT.md) 给共同正隙，允许额外的可积正部 |

也可用普通纯度的倒数上控 \(K\)。第一、二行以全热迹计费，不把它的对数填到表中。每个群的输入可以不同，给定群的各支撑相使用同一个指数。支撑相、有限格扇区和低热根是三种不同的指标。

第二行的证明保留三个普通空间方向的**联合整数动量**。在时长 \(Y/q\) 沿 \(Y\) 换轴，两个横向余类作 Fourier 反演得到[方向热权 (5)](math_tools/handoffs/2026-12-13/physical-seed89/LINEAR.md)。一个低能态就强迫整条有限域直线有质量。[PLANES](math_tools/handoffs/2026-12-13/physical-seed89/PLANES.md) 与 [WINDOW](math_tools/handoffs/2026-12-13/physical-seed89/WINDOW.md) 控制随盒改变的方向和单个例外，最后由[原相回传 (52)](math_tools/handoffs/2026-12-13/physical-scale88/CUBIC.md) 走回逐相计数。

本目录给一条较强的中间结论。[RADIAL](math_tools/handoffs/2026-12-13/physical-elimination89/RADIAL.md) 固定原空间格，选普通时间为实平移的偶函数，使斜缝比例恒定。两次实向热谱延拓和条件对称高斯混合，给归一热测度极限的动量指数矩。[DILATE (52)–(54)](math_tools/handoffs/2026-12-13/physical-elimination89/DILATE.md) 将大角等式恢复到全部实角。含余类的整份三维测度在换轴后按 \((a^2,a,a)\) 膨胀。一个零坐标迫使另外两个坐标也为零。再用有限方向和素数直线，得到任一固定 \(A\) 下，沿 \(K\le Cm\) 的列，终将有
\[
                  E_i\le A/s \quad\Longrightarrow\quad
                              \mathbf n_i=0 .
\]
另见[同轮独立核验](math_tools/handoffs/2026-12-13/physical-seed89/AUDIT.md)。它本身不控制低能零动量态的数目。

## 2　可独立复用的消元和谱计数

以下各谱结论假定第 88 轮 [PLATEAU (66)](math_tools/handoffs/2026-12-13/physical-scale88/PLATEAU.md) 的低温输入。纯有限群代数和多项式检验可以在未知动力学时运行。

1. [FOURIER (3)](math_tools/handoffs/2026-12-13/physical-elimination89/FOURIER.md) 求出从三个方向的缺项反推第四方向的精确核。它只涉及覆盖中心和交替配对。[WEIGHT (7)](math_tools/handoffs/2026-12-13/physical-elimination89/WEIGHT.md) 给统一的九根界及依赖中心的精确最小障碍。[PRICE](math_tools/handoffs/2026-12-13/physical-elimination89/PRICE.md) 解四个方向全非负时的最优线性常数。[DETECTOR](math_tools/handoffs/2026-12-13/physical-elimination89/DETECTOR.md) 给一个局域离散模型，区分标签障碍与真实 Wilson 热谱。
2. 在核检验通过时，[AREA (11)](math_tools/handoffs/2026-12-13/physical-elimination89/AREA.md) 给**整个不相容三元组**的线性能量下端，容许三个分量各自在某些低根出现。[PAIRING](math_tools/handoffs/2026-12-13/physical-elimination89/PAIRING.md) 以累计重数配对谱段，[TAIL](math_tools/handoffs/2026-12-13/physical-elimination89/TAIL.md)、[BAND](math_tools/handoffs/2026-12-13/physical-elimination89/BAND.md)、[LEADING](math_tools/handoffs/2026-12-13/physical-elimination89/LEADING.md) 分别分析第一处非平台能量、卷积及热压。
3. 即使核检验不通过，[INTEGER (30)](math_tools/handoffs/2026-12-13/physical-elimination89/INTEGER.md) 仍给每个固定通量块的首个非平台极限 \(m_*\)，若它有限，任意固定上端内从 \(m_*\) 开始的能级间隔至多 \(O(\log R/R)\)。真实重数在下取整时起作用。代数外推到零长度只作用于插值多项式。
4. [SMOOTH](math_tools/handoffs/2026-12-13/physical-elimination89/SMOOTH.md) 对每个固定光滑紧支能窗重建三个空间长度的分布系数。[VOLUME (41)–(44)](math_tools/handoffs/2026-12-13/physical-elimination89/VOLUME.md) 用相互矛盾的两套阶乘增长消去所有不等次数项。留下 \(l\delta_0+\sum_{j\ge1}V^jD_j\)，\(V\) 是空间体积，在有界能窗只需有限项，测试余量比任意固定负幂小。每个严格位于 \(m_*\) 之上的固定开区间至少有 \(cV\) 个编号。这个精度声明限于光滑测试。
5. [RATES (45)](math_tools/handoffs/2026-12-13/physical-elimination89/RATES.md) 对普通表给 \(\gamma=\lim -\log e_P(t)/t\in[m_*/2,m_*]\) 及 \(\inf\operatorname{supp}D_{2j}=2j\gamma\)。普通平台单重时 \(\gamma=m_*\)。没有把热阈值与指定相中某个局域源实际可见的谱顶等同。

## 3　回到实际作用

* [跨盒轨道](math_tools/handoffs/2026-12-13/physical-real89/README.md) 对固定的一份调参历史跟踪真实裸参数和热表。比较试验的[逐点推前证明](math_tools/handoffs/2026-12-13/physical-real89/FLIGHT.md) 单列。热表的唯一性不蕴含真空相唯一。
* [错开的十六份反射](math_tools/handoffs/2026-12-13/physical-crossing89/README.md) 处理有伸展支撑的环词。粗环直段的输入费用仍需另证。
* [AFFINITY](math_tools/handoffs/2026-12-13/physical-elimination89/AFFINITY.md) 和 [MATCHING](math_tools/handoffs/2026-12-13/physical-elimination89/MATCHING.md) 独核分析侧第 88 轮的两份来稿。普通 \(SU(2)\) 双缝四副本的混合导数积分为 \(4\log(1/P_{\rm th})\)。在给定其余链接后，取垂直于两外力的公共平面，以角度的条件中位数生成有界且双边居中的函数。每一漏读匹配的逐场费用超过 \(1/81\)。\(12^3\) 盒的固定图至少要触及 11,287,296 对。可用两项乘积做完整交叉消元，余场仍待处理。此下端只约束这类证书。原热纯度没有由此得到反证。

## 4　复算和开放项

从项目根或同一结构的离线包运行

```sh
cd math_tools/handoffs/2026-12-13
for folder in physical-elimination89 physical-seed89 physical-real89 physical-crossing89
do
  python3 -B "$folder/check.py"
done
```

[OPENAI](math_tools/handoffs/2026-12-13/physical-elimination89/OPENAI.md) 记录本轮取材的公开手稿及如何落实到工具。可选的系数搜索依赖 SciPy，已有见证的整数核验只用标准库。各入口核有限代数、构形、源码指纹或对照，不把一般极限论证算成机器证明。没有新生产链，没有将旧固定盒区间拼接成本轮的热迹输入。

当前最直接的缺口是同一历史的低温热预算。可以尝试在增长的长宽比上压低 \(K/m\)，或直接压低第三行的一维压力。另一项可证伪任务是以正核全表检验扩展斜缝是否允许从超线性的 \(K\) 仍推出相同的动量排除。不同的扇区与测量事件要分开计费。
