# 来源、逐层适用条件和复算边界

## 指定构造

原群、物理场、轨迹、周期和提取均指 [OpenAI-YM-20261028 的固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。本轮所用的低动量读数、热浴张量、Schatten 补长和粗格轨迹信息均为新增纸面推导。(685)–(838) 不属于该提交中已有的形式证明。

本轮用本地保留的该提交源码重验 [uv53 入口](../uv53/check.py) 的 65 处引用、60 个完整文件 SHA-256，[many54 入口](../many54/check.py) 的五个源码文件，以及 [bulk-two62 核对表](../bulk-two62/verify.py) 的 32 个源码范围、26 个 Git 对象。各核对表可能重叠，不将文件数直接相加。可按下列命令把最后的目录替换成相同提交的本地源码树。这里无需重新编译 Lean，也未把文件校验当成其余部分的形式验证。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/uv53/check.py --source-root /path/to/OpenAI-YM-20261028
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/many54/check.py --source-root /path/to/OpenAI-YM-20261028
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/bulk-two62/verify.py --source-root /path/to/OpenAI-YM-20261028

实际使用的接口如下。

* [Scale.lean 28–117](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L117) 给出嵌套格距、原物理周期是四的倍数、\(1/a_j\) 与 \(a_j/a\) 都为整数。它允许 (701)、(760)、(766) 的有限 Fourier 运算。全原格上始终保留原空间与原时间键。原作用及表示按 [Wilson/Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L32-L102) 和 [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L108-L119) 的归一。每根原边的 Lie 速度按该表示的实 Hilbert–Schmidt 范数计算，面中混合两边导数在 (804) 使用相同归一。
* [Block.lean 49–150](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L49-L150) 给出站点与键标签、预测、末噪声、积分密度及其归一。[History.lean 213–243](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L213-L243) 给出实际历史带宽和推送关系。由 (686) 的统一密度和 (731) 的 Taylor 尾，只需给定固定图、固定粗层。任意增大层号时没有把 \(A_j\) 当成共同常数。
* [KernelLocal.lean 119–160](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L160) 的单步依赖包含标签质量。该处的乘法要求读取顶点集不交。[Iterate.lean 92–126](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Iterate.lean#L92-L126) 的推送对偶、逐层支撑、实际嵌套格上的取向和平移，与 [Many.lean 43–55](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Many.lean#L43-L55) 的逐步乘法共同使用。相邻观测不自动满足乘法。第一张稀疏行在每一层的完整扩张窗分离，(767) 才使用给定原输入后的独立性。第二张完整粗表允许重叠。预测 (783) 只用先前位在给定原输入下的联合局域性。
* [uv53 §2–5](../uv53/README.md) 的源清单和正文给出原位移的真假词逼近、严格分离布局的局部 Lipschitz 界、固定粗图上的有限字典及逐相稠密接口。[seam-order §2](../seam-order/NECESSITY.md) 给出低正窗探针、混合支撑及去掉可数动量平面的论证。这里的空间轴差在逐相正能谱上仍有正权，时间差消去原真空。只在两个固定短镜距选择真实代理及精度。由原有限圆的反射对数凸性得到较远配对，没有单独要求微观条件轨迹收敛。

## 新推导与先前工具

* [第 66 轮 KINETIC (668)–(673)](../bulk-six66/KINETIC.md) 提供正更新的有限传播与 Chebyshev 方向下端。这里把更新改成仍只有一步时间传播的局部有限色扫，取四维有界动量权，分别处理完整片和局部扫。两者均用真实条件律。
* [many54 (3)–(9)](../many54/README.md) 提供单轴复平移和有重数的最近邻计数。[row-momentum (8)](../row-momentum/CROSSING.md) 给出不能整除时先略缩插入带的既有处理。新增 (693)–(695) 用正矩阵几何均值和外幂，将缩短的部分精确补到同一原周期。证明中给出所需幂单调性与有序前缀积比较，不要求插值幂核逐点非负。
* [第 66 轮 ORDER (637)](../bulk-six66/ORDER.md) 是 (805) 对偶的来源。本轮的跨组常数由实际几何、投影交换及原面混合 Hessian 独立计算，无需一般紧群上的三球反向比较。Gaussian 轨迹从 [该轮 GAUSSIAN (684)](../bulk-six66/GAUSSIAN.md) 的齐次完整片算子出发，保留所有动量和全部 Hermite 阶。
* [第 65 轮 DYNAMICS](../bulk-five65/DYNAMICS.md) 对两时压缩核与真多时链的区别在 (736) 再核对。本轮的真实外部标签都由输入原场直接经 Run 生成，不递推一个已边缘化的输出 Markov 核。
* [WEIGHT (812)](WEIGHT.md) 的预解式与 [HORIZONTAL (820)](HORIZONTAL.md) 的规范散度只用同一原群的条件投影与连续扩散。原格上的时间面 \(U Z V^* W^*\) 按 (804) 的同一混合导数取值。[WAVE](WAVE.md) 以实轴积分和余弦表示取极限，给出各原粗词的正权。[DIRECT](DIRECT.md) 的 (828) 用真实原盒的 Markov 性，(830) 只条件化外部 Poisson 日程。
* 其余工具为有限条件期望、Schatten Hölder、Chebyshev 多项式、谱定理、物理格上的有限 Fourier 变换、Jensen 与相对熵试函数。新一轮没有依赖新增外部动力学定理或实测拟合。未向外部发布或登记。

## 离线核验范围

在工程根执行

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/bulk-seven67/check.py

需要 Python 3 与 NumPy，不需联网、外部样本或 Lean 环境。[check.py](check.py) 核对 154 个公式号、链接、有限截断和正文中的若干幂次，并在同一进程运行以下独立计算。若单独移动本目录，相邻目录链接将不能就地解析，可用 \(\texttt{--standalone}\) 跳过跨目录链接核验，其余测试不变。

* [round_check.py](round_check.py) 对 432 组矩阵核验 (693) 的前缀乘积、(694) 及奇异情形，其中 336 组有非整补长。用 200 组复移位核验同一周期的混合带宽，再对小规模坐标表枚举孤立点和生成森林。
* [active_check.py](active_check.py) 对二态有限时间链枚举 114 份允许的条件日程，直接构造完整片热浴，比较两个投影的谱、二阶概率比、偶张量和 Fejér 权。另核对三组精细网格别名表、1678 个残移乘子和九组扭转轨迹积分。后者由未归一转移及短桥分别求导后再积分。
* [record_check.py](record_check.py) 在真实二态 Gibbs 圆上给一套独立的有限末端噪声，核对先前位、两端完全相同的预测函数、平移补报及错误的 Markov 组合。另精确枚举 36 组隐藏平移符号通道，复算有限传播逼近。它不把二态终端噪声冒充十月 Run 的实际预测。
* [free_check.py](free_check.py) 对 \(4^4\) 实 Gaussian 的全部偶片精度矩阵及十二组含平移的行列式作核验。再以两种求和独立计算固定盒连续迹与格步近似。固定人工时间除以 \(2a^2\) 后取整可能引入非单调误差，因此同时输出同一对齐时间的格距误差。最后在五个物理体积上复算 \(m=1/R\) 的高阶总和。
* [edge_check.py](edge_check.py) 对 \(4^4\) 的全部 1024 根正边逐面枚举跨组度数，另以 256 个有限状态检查单边投影的算子序、24 份非交换色扫、96 个 \(SU(2)\) 实际面价混合 Hessian。浮点极值 \(1+O(10^{-15})\) 与解析上端一相容。

* [wave_check.py](wave_check.py) 在四维格上枚举 1536 根原边的 1178880 个无序边对和 13824 个共面对，核对 (814) 的比较关系。以二态格的 256 个状态核对加权预解式，再以四个独立时钟的包含排除式核验覆盖日程。按真实 \(SU(2)\) 邻接和平移计算 768 个时间面的混合两边导数、逐顶点投影与 (820)，并对正负类时间面构型复算 (821) 逐场常数的饱和。
* [plaquette_check.py](plaquette_check.py) 对 \(2^4\) 个站点的 65536 份方片符号场枚举缺陷余类，核对零缺陷行数、每个余类的最近邻权上端和周期行镜像配对。这是 [PLAQUETTE](PLAQUETTE.md) 的局部模型对照，未调用十月构造的场分布。

这些计算只用于检查归一、符号、索引、误差和有限恒等式。连续极限、支撑相转移及全部不等式仍以正文的纸面证明为准。
