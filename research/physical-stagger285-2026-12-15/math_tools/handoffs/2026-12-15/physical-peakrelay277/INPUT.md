# 第 277 轮输入与核验

2026-12-29，接[第 276 轮](../physical-clearance276/README.md)及其[公开版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/43a973cdfa6b37cee5a5204cc6c8585970d020d1/research/physical-clearance276-2026-12-15)。本轮转到普通 S1 可能的无界热秩支。前一轮的有界支结论不作本轮输入。假定[主稿 §1–2](README.md)列明的同史条件，实格单片另用 P277.6 所列短时和读数条件。本文的 \(L\) 是 \(\log X\)。[三类物理对照](REDTEAM.md)与主稿同读。没有生产测量或冻结库改动。没有排除真实 Wilson 上的全零堆积。

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`，需 Python 3、NumPy 及本机项目已有的 Lean 4.32 工具链和 mathlib 缓存。去掉 `--lean` 可仅用 Python。脚本不写磁盘。

* [有理数与峰时对照](relay_check.py) 复核 471744 条着色路径、384 项分割、144 项带符号谱幂、360 个逐点开根和五档解析重数表。两类分歧项分别有 294 和 360 个严格正值。
* [小圆开弧](check_open.py) 两组各 6561 条八步路径。[散布删除](check_erasure.py) 遍历 12288 条路径，核对两处强制的 18 项恒等式。
* [总体入口](check.py) 增加 1152 项三至五态谱比较，含零根、不同长间隔、核与乘法两种标签，最大双精度残差 \(1.2\cdot10^{-14}\)。按全部 \(2^{16}\) 条原路径整数加权，检查 D277.4–6 的 96 种有序对和中段补桥。固定小圆的整数距离计数共 2417990 个有效案例，采用比正文更紧的参数。另有 150 个给定刷新次数的有理圆间距分布，按均匀单纯形容积作容斥，检查前两阶阶乘矩。
* [Audit.lean](Audit.lean) 的 40 条声明按标准三公理白名单核对。包括计重、逐号余项、开弧首项、混合项、距离计数、解码阈值与二阶矩反查中的标量及有限和。未将连续算子、极限或 Wilson 动力学形式化。有限计算通过不能替代这些证明。

十一组登记来源同日扫描，核对 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 和[六支公开反馈](../physical-incidence258/INPUT.md)。本轮没有新外部定理作为证明输入。
