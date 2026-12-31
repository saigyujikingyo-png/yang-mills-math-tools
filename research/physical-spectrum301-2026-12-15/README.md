# 第 301 轮　从闭圈峰头到原整臂的条件重抽

2026-12-30。接 [#300 的交换检验](math_tools/handoffs/2026-12-15/physical-slice300/README.md) 和 [#292 的峰头](math_tools/handoffs/2026-12-15/physical-profile292/README.md)。本轮给出全零动量近零根无界堆积在同一原格上必须通过的检验。核心是**只去掉几道短缝，就能用每条臂两个端点各自读出的有限状态，保住整批保留臂之间全部相对熵至加性小量**。假设下才有这项结论。尚未取得真 Wilson 的反向证据。

## 削去的分支

沿 [A277.1–15 的原史、量词和上升输入](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)。普通 S1 在空间 \((4,8,32)\) 上要求 \(X_j J_j=O(1)\)。保留四维基本表示 \(SU(2)\) Wilson 真实正整步传递、Gauss 全迹、整数重数、换轴、共同体积减法、时空平移、原提取的指定支撑相。每次只搬有限物理前缀到充分晚的外盒和该外盒充分细的整步原格，随后才升物理层。若仍能有 A277.4 的堆积，则每个充分大的固定整数 \(m\) 上都有任意晚的 [主峰](math_tools/handoffs/2026-12-15/physical-profile292/Traces.md)。以下 \(X\) 指该立方局部量，\(L=\log X\)，\(c=\log(K(1)/K(2))\sim 1/m\)，\(T\sim mL\)。细网步 \(a\)、分色和去号用 [SR4](math_tools/handoffs/2026-12-15/physical-relay290/Time.md)。令 \(P\) 是没有一个保留号贯穿所有小弧的真条件律，称为空号。峰头指首能归零后 \(w\le c/2\) 的部分，根数 \(R=O(m^2)\)。

1. **检验不需拟合态。** 在两道缝隔开的完整原臂上，任意联合识别器的命中 \(z\) 和真边缘积误报 \(d\) 满足
   \[
        z\le R\sqrt d+O_q(m e^{-c t_{\min}/2}+X^{-1/2+o(1)}).
   \]
   [长缝](math_tools/handoffs/2026-12-15/physical-spectrum301/Open.md)、[逐项审计](math_tools/handoffs/2026-12-15/physical-spectrum301/Gaps.md) 与 [有符号秩证明 SC13–21](math_tools/handoffs/2026-12-15/physical-spectrum301/Test.md) 对整臂原变量、真实时间键和每侧各自的任意后处理都成立。可用普通峰圆对径分数作归一加权，两边同时切换到该律的真边缘时，识别误差只在根号外付一次量级，见 [熵审计](math_tools/handoffs/2026-12-15/physical-spectrum301/Entropy.md)。若能跨批保持固定正命中、误报 \(o_m(m^{-4})\)，且覆盖所有候选的任意晚峰，就排除这条堆积支。独立误报不可换成另一形状或另一种训练分布。
2. **整臂重抽。** 固定 \(m\) 后再取子列，至多 \(s\le R\) 个状态。相同原片分割读两端，同一基底的时间核是小矩阵 \(D(t/T)\)。[SC5–12](math_tools/handoffs/2026-12-15/physical-spectrum301/Decode.md) 允许总长度趋零占比的多道缝，任意保留域内仍读全部原场。先取联合状态，再每条臂只给自己两端状态独立抽回，按真正条件边缘做，所损 KL 至多 \(k\eta\)，\(\eta\to0\)，见 [SC22–24](math_tools/handoffs/2026-12-15/physical-spectrum301/Local.md)。这排除在选后空号支上另藏固定量跨臂信息的机制。相同空间还可用同一分割处理罕见短圆，不能把普通峰圆的识别读数直接搬去。增长臂数取慢增对角列。没有给 \(m\) 同时增长的任意峰列统一有限的状态数。
3. **有界原读数。** [短距分数 SP1–6](math_tools/handoffs/2026-12-15/physical-spectrum301/Price.md) 给有限状态闭圈的迹指数。[占用时间反演 SP7–15](math_tools/handoffs/2026-12-15/physical-spectrum301/Inverse.md) 分离原子与连续部分，另有 [四组边界核对](math_tools/handoffs/2026-12-15/physical-spectrum301/Examples.md)。有限个同一短距分数可漏掉重数；[独立核查](math_tools/handoffs/2026-12-15/physical-spectrum301/Independent.md) 以真实对径片的多副本循环改配给出带重数的幂和。零间隙分解只用整步短时正性，禁止用抽象同谱振幅的带负短幂代替。
4. **根数增长。** [紧致部分 PH1–10](math_tools/handoffs/2026-12-15/physical-spectrum301/Compact.md) 将极限正权和游离尾部分开，[带插入的交叉检验和 A4](math_tools/handoffs/2026-12-15/physical-spectrum301/Probe.md) 给出二点负值上限。尾部对径正性不能延伸为全时间联合正性，非对径二点和三点都有显式负例。这里只能对整热谱或已证有正表示的部分直接操作概率。SC12 的乘积位例也排除了从一次热尾直接推全片非对径 TV 的步骤。

## 复算

在本目录执行

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean
```

[入口](math_tools/handoffs/2026-12-15/physical-spectrum301/check.py) 调 [first](math_tools/handoffs/2026-12-15/physical-spectrum301/first.py)、[recheck](math_tools/handoffs/2026-12-15/physical-spectrum301/recheck.py)、[gaps](math_tools/handoffs/2026-12-15/physical-spectrum301/gaps.py)、[compact](math_tools/handoffs/2026-12-15/physical-spectrum301/compact.py)、[probe](math_tools/handoffs/2026-12-15/physical-spectrum301/probe.py)、[signed](math_tools/handoffs/2026-12-15/physical-spectrum301/signed.py)、[entropy](math_tools/handoffs/2026-12-15/physical-spectrum301/entropy.py)、[local](math_tools/handoffs/2026-12-15/physical-spectrum301/local.py)。含有理环表、实数特征值与矩阵指数对照、有符号与奇异边缘、8192 条路径和 81 个多臂整表。去掉 `--lean` 可独立运行数值部分。[Lean 4.32](math_tools/handoffs/2026-12-15/physical-spectrum301/Audit.lean) 仅证 34 条标量、有限和及误差合成，不形式化原场、选峰或连续极限。使用上游现有 Mathlib 缓存，无需修改封箱库。

## 物理边界与来源

* 这里的正性和信息界同样适用于其他满足相同输入的正核，没有给紧致 \(U(1)\) 或三色自由 Maxwell 的排除输入。纵模 \(2\pi/x\) 在方盒 \(x=Y\) 的 \(Y E\) 等于 \(2\pi\)，固定 \(Y\) 再 \(x\to\infty\) 则为零。
* 没有排除四维 Banks–Zaks 或热边界 \(\mathcal N=4\) 共形窗口，也没有把固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界点当成统一有隙情形。没有补出 S1 的低温费用，未达到单尺度 32 的原场输入。
* 本轮核对项目源表及 [OpenAI 公开数学目录](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)。所列新推论由上述原史输入在文内推导，不使用外部未核的物理结论。没有新增生产链。
