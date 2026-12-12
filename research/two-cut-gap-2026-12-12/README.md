# 第 52 轮　沿两排电面控制指定源的传播

本轮把[克雷质量隙问题](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)中的谱空窗，接到十月[存在性构造](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)的原热圆上。核心归约适用于构造的全部紧矩阵群。还缺沿该族共同的严格矩阵余量。另有基本表示 \(SU(2)\) 的格点正号和纯电时间连续模型的锐常数。

## 可直接采用的条件

1. [同源推导 (S1)–(S7)](math_tools/handoffs/2026-12-12/two-cut-gap/SOURCE.md) 给定一份末端读数，向内作条件预测。相邻两片预测的二范数平方之差，恰为四倍高斯微分成本加两笔非负余项。让原热圆的两端从 \(0,R/2-4\) 移到 \(-2,R/2-2\)，最终平方**等于**原反射矩 \(Q_4\)。所需输入是带边框的原场矩阵 (S4)，左上块取 \(4(\alpha Q_0+\eta I)\)，各层只需一次原场联合读数。若 \(\alpha<1\) 共同且规定误差消失，就给 \(\Delta\ge-\log(\alpha)/4\)。无需先定出整个空间切片的最慢模式。
2. [同一原格的有限次数](math_tools/handoffs/2026-12-12/two-cut-gap/GROUPS.md) 用归一化 Frobenius 内积消去表示维数对单边次数的影响。[独立稿 (3a)](math_tools/handoffs/2026-12-12/verify52/RESISTANCE.md) 还允许测试多项式每边至多 \(m\) 次，微分成本每边保留到 \(k=m-b\) 次。取 \(b\ge16\sqrt{m\beta}\)，单边误差为 \(\sqrt2\,2^{-b}\)。在原渐近标度上 \(m\) 取空间边数对数的平方量级可使 \(k/m\to1\)。这些约束形成有限矩阵，枚举规模仍可能极大。
3. [固定词、原场代理与逐相转接](math_tools/handoffs/2026-12-12/uv53/README.md) 固定小盒内每个词只需一列有正聚点的微小时移。两时距反射 Gram 的共同矩阵序排除所有支撑相的低正能，包含原先指定相。亦可用任意精度的有界代理，或固定粗层的真实 RG 推送。原报告中的 (21) 取时间差二，(S6a) 用四；两个选择的指数分母不同。[独立审计](math_tools/handoffs/2026-12-12/verify52/PROXY.md) 复核支架、系数与极限次序。
4. [整体方差法](math_tools/handoffs/2026-12-12/two-cut-gap/CUT.md) 在同样的两排电面估计全部不变多项式。若第 \(j\) 层常数为 \(\lambda_j\)，精确通过一次的最大相关上端为 \(1/(1+2\lambda_j)\)。允许放弃层，允许小概率误差。先固定物理体积细化，再沿指定列取体积极限。[双端固定的三片条件隙](math_tools/handoffs/2026-12-12/sources52/README.md) 给出另一种局部到全圆的推导和单片漏读反例。

## 哪些情形已有严格结论

* [四维各向同性强耦合](math_tools/handoffs/2026-12-12/ramanujan52/README.md) 在全部空间周期至少四格、每面权为正半迹指数、\(0<\beta\le1/2\) 时给完整同盒时间真空的格点隙至少 \(\operatorname{arcosh}(1+1/(4\sqrt{28}))>0.30\)。用四根活动边控制四维热浴隙，奇偶时层再传给原转移。所有电中心扇区保留。连续轨迹的耦合会离开此区间。
* [纯电与小块反例](math_tools/handoffs/2026-12-12/two-cut-gap/MODELS.md) 对固定空间格距、\(\beta_t=\tau/a,\beta_s=0\) 的时间细化给锐物理值 \(6/\tau\)。同一个高斯核和有限个局部环边缘允许有共享隐符号，不能据受限字典外推。
* [总荷两尾](math_tools/handoffs/2026-12-12/proof52/README.md) 在 \(\beta\ge2\)、空间偶边长至少四格时补上极低总荷尾；与[第 51 轮](math_tools/handoffs/2026-12-10/charge-window/WINDOW.md)合用，\(N\) 步转移的两尾去除误差至多 \(2N e^{-b/1200}\)，\(b\) 为一片空间边数。该区间的次谱比下端用于否证过低的首值锚点，中间总荷带仍待控制。[四边估计与总荷审计](math_tools/handoffs/2026-12-12/verify52/README.md)
* [逐项复算及其边界](math_tools/handoffs/2026-12-12/two-cut-gap/MEASURE.md) 含非对称二词的有理热圆、多环微分的原格编译和八条旧链的描述数字。复算不把单个试词的上界用于证明正隙。[第 265 阶段复核](math_tools/handoffs/2026-12-10/audit51/README.md) 的 24 根与 72 份库仍只给单弦工作上端为预算的 20.91 倍。该条未过线，本轮切口法没有使用它。

## 来源、反证与复算

本轮对照 [Chat PR #1 最近回件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)、[高斯强数据处理](https://arxiv.org/pdf/2406.03427#page=5) 和[公开数学成果筛查](math_tools/handoffs/2026-12-12/sources52/README.md)。原始文献、迁移前提及差别见各稿。共同误差预算或固定次数证书若出现严格反向量，只否决相应预算。未在真实四维连续族获得 \(\alpha<1\)。新增证明为数学推导及代码复核，没有声称形式化了全部结论。

解压版运行以下命令，Python 需 NumPy、SymPy 和各脚本已列依赖。

    OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py

项目内六个复算入口是本目录、proof52、ramanujan52、sources52、uv53、verify52 的 check.py，均在 math_tools/handoffs/2026-12-12 下。原存在性源码可另传给 uv53 的 --source-root，核对 65 处引用及 60 份 Lean 文件的哈希。离线包保留逐文件记录和 [原次核验输出](math_tools/handoffs/2026-12-12/uv53/verified.txt)，不附原外部 Lean 依赖库。
