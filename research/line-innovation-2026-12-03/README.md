# 第十六轮工具卡　时间首项后移与空间带新增预测

**关键进展。** 同一真空波删去时间零项后，新增空间信息仍能测到。普通 \(6^3\times132\) 新 32 条外链，在预置名义 95% 工作事件上，\(PF_1,P^2F_1\) 两列任意组合的新增预测平方占比大于 \(1/1024\)。两个单项分别大于 \(1/2,1/16\)。这个门槛只在一个固定盒验收。交叉项有冷热差，原场和分层的配对差最大 2.62 个整链标准误，须独立再查平衡。

这里 \(F=(1-\tau_y^2)p_{yz}/2\)，下标 1 表示法向位置 x=1，P 为原时间真空归一转移。两张墙在 x=0,3。旧区在闭负侧，包含墙上的两把词。增加 x=1,2 的读数。真空和热圆分别用同一原反射分母。正号既不表示所有晚时源都能读出，也不允许迭代这组统计常数。

## 最值得继续使用的三条估计

1. **[任意宽空间带的镜像上端](math_tools/handoffs/2026-12-03/line-innovation/STRIP.md)**。普通偶圆上，宽 M 个间距的 x 带距两堵墙均至少 d。每个平面标签系数沿带求和为零时，镜像 Gram 至多为同侧 Gram 的 \(M/(4d+M)\)。覆盖同一 x 片内任意横向非线性词，不依赖耦合或源时间表。\(d=M\) 时若同源带内试词能解释总反射平方的 \(2/5\)，新增份额至少 \((\sqrt8-\sqrt3)^2/25\)。在原旋转稠密极限下，[式 (8)](math_tools/handoffs/2026-12-03/line-innovation/STRIP.md) 把该份额送回位移判据。**物理晚时的 \(2/5\) 尚未得到。**
2. **[共面双边的全时空下端](math_tools/handoffs/2026-12-03/line-innovation/PAIRS.md)**。对 \(\beta\ge2\) 的普通各向同性 SU(2) 偶盒，任意平行基本面表满足 \(\operatorname{Var}(\sum a_i\beta p_i)\ge(9/5600)\sum|a_i|^2\)。原片成本允许改变 y，时间位置也能一起用。六个取向取 \(3/11200\)。这是对原场线性组合的纸面推导。
3. **[早段失重后的限制](math_tools/handoffs/2026-12-03/line-innovation/ESCAPE.md)**。固定 β，令 \(\delta=\langle m,(1-P)m\rangle/\|m\|^2\)。整张 x,z 平面、y 两格步最长连续 w 个位置、过去 \(M+1\) 层的同面差线性试词，若 \((w+1)^2(M+1)\delta\to0\)，其可见份额一致趋零。实际新增预测总量仍可能为正。下一轮宜在同一物理时间缓冲上，检验空间零和的非线性带词，扣掉所有旧预测并保持总反射分母。

## 与主稿逐项对照

|项目|本次核查|适用范围|
|---|---|---|
|[谱窗与立方轨道](math_tools/handoffs/2026-12-03/line-innovation/ORBIT.md)|复现 .0122316566、.0122675879。用完整普通纯度与六重性后，同一两盒面差循环空间的 \([3/4,1]\) 真空权重均为零。|依赖原两盒各自旧纯度工作事件。热圆谱比仍含反向项。|
|[频率接触和余项](math_tools/handoffs/2026-12-03/line-innovation/FILTER.md)|原六字符与真实同边同时间接触通过。固定节点给出有符号漏项极值。原系数 \(\alpha=1\) 的充分偶周期可用 203097224、642825436。|只在原六字符口径比较，仍远超实测宽度。|
|[首段与扩表](math_tools/handoffs/2026-12-03/line-innovation/ESCAPE.md)|复核接触、逆半步、去首、系数差和任意长尾。新盒已付的两列允许再接绝对系数和至多一的七步后有符号尾，份额大于 1/12288。|需要保留给定两列前部，不能把整表自由后移。|
|[新独立样本](math_tools/handoffs/2026-12-03/line-innovation/DATA.md)|1792 帧、17920 个逐帧比较、100 个精确系数。新验收沿用六层普通纯度 .015，另付六尾 .035。|预置仅有[本机指纹](math_tools/handoffs/2026-12-03/line-innovation/frozen.sha256)。未分层矩阵没有通过。|
|[来源和验证](math_tools/handoffs/2026-12-03/line-innovation/AUDIT.md)|原 7168 帧和 28 个端点全部读取。上游八条和新增两条整链逐位重放。|Lean 只验证局部算术。没有新的旧梯模拟。|

## 复算

在解包根目录使用 Python 3、NumPy、SciPy、mpmath。复矩阵和种子重放还需 g++，Lean 使用包内指定版本。默认只读。临时编译不覆盖原始数据。逐位重放与生成环境的编译器及浮点实现有关。

~~~sh
d=math_tools/handoffs/2026-12-03/line-innovation
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --sample --jobs 3
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --replay --jobs 3
~~~

第二行重放上游八条和新增首尾两条，第三行重放上游八条和新增全部 32 条。[输入清单](math_tools/handoffs/2026-12-03/line-innovation/inputs.json)记录所选上游字节。范围外的原稿引用请从[原固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/02e66f4aab1845c6cc8a652315e453259ebc6f57/research/line-transfer-2026-12-03/math_tools/handoffs/2026-12-03/line-transfer/README.md)进入。
