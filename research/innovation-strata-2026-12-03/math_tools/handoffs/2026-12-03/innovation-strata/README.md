# 原 Wilson 高斯半步的电面截断和同源阈值

2026 年 12 月 3 日。研究卡 `wilson-innovation-strata`。普通 SU(2)，偶周期空间。第一项为固定有限空间时间真空的解析结论。统计输入与热圆探索分别列示。

**把大字典化成两个切口。** 取一整片时间面半迹的和乘 \(\beta\)，记为 t。令 \(q_D(t)\) 为 cosh 的偶次 Taylor 多项式除以 \(\cosh t\)。在单个时间切口读 \(A\)，在相邻两切口读单侧权平均 \(B\) 和两权乘积 \(C\)，外臂都接同一个 f。则
\[
 0\le\langle f,P(I-P)f\rangle-(A-2B+C)
 \le [1-q_D(3\beta L^3)]\,\|f\|^2 .
\]
[证明及取样合同](CUT.md)给出高斯投影、奇偶条件、任意阶有符号交叉和各偶点独立选次数的版本。统一误差针对所有同盒波。固定物理 \(h=4da\) 可按 \(4d/\|z\|^2\) 反求所需次数。

**同一投影态的两类结论。** [后验与分母](POSTERIOR.md)复核 prefix-force 的后验比和先扣误差的次序。用全支撑下切线，在原 8,192 帧名义工作条件下，\(4^3,6^3\) 的 \(Pz_n\) 原矩形字典最优值除以 \(N_n\) 分别大于 \(2.17849\cdot10^{-8},9.41282\cdot10^{-9}\)。同一电面行 D 取 584、1744 也达到该下端。限 \(\beta=2.299188,\ d=1\)，各 n 单独取波。

另在 6,144 帧旧确认链上[直接实测](MEASURE.md)，新增 1,044,480 项。只读中央 Y 的两组嵌套阈值对 \(Pz_2\) 的联合响应仍容许零。电面行在裸 M 上有明显信号，对原 \(Pz_2\) 仍跨零。按同帧 \(4(A-2B+C)-N_2/4\)，最低测试次数在 u 两端及中间 Bernstein 系数的逐项区间外包分别为 [−.001748,.000557]、[−.000490,.000439]。这批旧链不能分辨理论下端。没有合并两个事件，未取得扩盒、细化或指定相共同正余量。

## 复算

从 ZIP 根执行。三份报告和参考数据均已随包提供。Python 3、NumPy、SciPy，原环境 1.26.4、1.11.4。可选 Lean 4.36.0 和 Ubuntu GCC 13.3。浮点报告按原环境比对。`--fetch` 才访问两份固定公开上游，逐种子重建在临时目录编译。[采样程序](replay.py)的 `save` 供初次生成使用，校验无需该选项。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/innovation-strata
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --fetch --replay full --jobs 12
python3 -B "$p/rows.py" budget 6 2.299188 1 1/50000000
python3 -B "$p/rows.py" row 4 0 --kappa 1/4
~~~

`budget` 的输入依次为 L、\(\beta,d,\eta\)。返回全切口和逐星的充分偶次，使归一后的误差至多 \(\eta\)。`row` 取盒边和原档次数序号 0 至 4，后三个可选值依次为 .65 倍截断、统一精度截断、无截断。`--scale` 可改变试词倍数。区间未支付热修正和联合风险。

[严格常数](bounds.json) · [独立高斯积分](formula.json) · [原链报告](analysis.json) · [来源与勘误](SOURCES.md) · [工具卡](card.json) · [Lean 标量](Strata.lean)。Lean 仅覆盖列明的算术。正核分解、量词与采样假设由文稿给出。
