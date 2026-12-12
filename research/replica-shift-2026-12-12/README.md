# 原 Wilson 双份弱标记、磁带响应和矩形压力

本包给出三个可独立使用的研究结果。要检查第 60 轮斜环条件，先读 [PRESSURE](math_tools/handoffs/2026-12-12/replica-shift/PRESSURE.md) 和 [正核反例](math_tools/handoffs/2026-12-12/replica-shift/BRIDGE60.md)。要构造原作用的实际同源见证，先读 [BUFFER](math_tools/handoffs/2026-12-12/replica-shift/BUFFER.md)、[SMOOTH](math_tools/handoffs/2026-12-12/replica-shift/SMOOTH.md) 及 [标尺](math_tools/handoffs/2026-12-12/replica-shift/CALIBRATION.md)。文末列出复算。这里没有证明四维连续 Yang–Mills 质量间隙。

## 一张普通矩形可读的几何余项

固定同一裸格、完整 Gauss 热迹，\(R/a\) 为四的倍数，\(h=R/2\)。\(H_R(t)\) 是原立方的真空归一对数热迹减去 \(R\) 处值。沿用第 60 轮的 \(\Gamma\)，取 \(D=\log[{\cal Z}(h,2R,R,R)/{\cal Z}(R,R,R,R)]\)。在第一张普通矩形中，\(X,X'\) 是短轴相距 \(R/4\) 的对径整片。取 \(P,Q\) 分别读 \(X,X'\) 与长轴两对径整片的交面，则
\[
 0\le \Gamma\le D\le H_R(h)+\tfrac12\{I(X;X')-I(P;Q)\}.
\]
[式 (72)–(77)](math_tools/handoffs/2026-12-12/replica-shift/PRESSURE.md) 另有正扣除、增厚读数和同一原弧的相对熵上端。两读数可以在 \(z,w\) 平面，所有相关的两侧均隔开 \(R/4\)。[正矩阵对照](math_tools/handoffs/2026-12-12/replica-shift/BRIDGE60.md) 有 \(H_R(R/4)\to0\) 而 \(\Gamma/R\to(\log2)/2\)，只排除所列代数比较。实格的共同局部作用仍可施加更强限制。[CHECK60](math_tools/handoffs/2026-12-12/replica-shift/CHECK60.md) 复核两臂取向、真实端点和保长整数复制。几何与相对压力的两项真实增长率仍未知。

## 两类源与两种限序

1. [JOIN](math_tools/handoffs/2026-12-12/replica-shift/JOIN.md) 与 [AXIS](math_tools/handoffs/2026-12-12/replica-shift/AXIS.md) 处理紧耦合区间、固定局部模板。在共同的四维大格律中，对任意固定局部平移差发弱独立标记，给全部标记后的均值平方趋零。允许多相。用真实后验双份的相对平移，未预设混合速度。[DUAL](math_tools/handoffs/2026-12-12/replica-shift/DUAL.md) 给有限证书的条件。
2. [CURL](math_tools/handoffs/2026-12-12/replica-shift/CURL.md) 至 [MATCH](math_tools/handoffs/2026-12-12/replica-shift/MATCH.md) 处理增长模板和趋弱的裸耦合。以格步 \(l\to\infty,\beta\ge l^{20}\)，各偶周期至少 \(8l^7\)。选固定空间模板，按根路搬运 \(yz\) 曲率，加权和 \(A_j\) 取 (54) 的归一。对任意固定 \(k,\lambda>0\)，母词
\[
 U_p=e^{-\lambda|A_{-(p+1)l}|^2/2}-e^{-\lambda|A_{-pl}|^2/2},
 \qquad 1\le p\le k
\]
的真双端条件 Gram 有正下端。两端、补弧与完整有符号交叉见 [RETURN](math_tools/handoffs/2026-12-12/replica-shift/RETURN.md)、[BUFFER](math_tools/handoffs/2026-12-12/replica-shift/BUFFER.md)。[LIFT](math_tools/handoffs/2026-12-12/replica-shift/LIFT.md) 支付原路径的顺序费用。
3. 在 \(M\) 个空间位置，每个位置用实单位系数合成 \(U_p\) 再除以 \(\sqrt k\)，合成词记为 \(U_i\)。如各输出最多属于 \(b\) 个位置、标签 \(Y\) 不读辅助噪声，则 [SMOOTH (65)](math_tools/handoffs/2026-12-12/replica-shift/SMOOTH.md) 给
\[
 {1\over M}\sum_i E|E[U_i\mid Y]|^2
 \le C\{l^{-1}+\sqrt{b\,I(Y;\Omega)/M}\}.
\]
常数可依赖固定群、表、模板和 \(\lambda\)。标签是原端点读数时，前缀信息密度趋零给同源归一新增份额趋一。任意标签的结论是母词后验平方上端。紧连通矩阵群的单边输入见 [来源](math_tools/handoffs/2026-12-12/replica-shift/SOURCES.md)。基本 \(SU(2)\) 另证。
4. [CALIBRATION](math_tools/handoffs/2026-12-12/replica-shift/CALIBRATION.md) 给双时距整表的平方读数有理下端 .00110。小固定 \(\lambda\) 和分段二次模板还可把顺序费用下的见证推近 \(1/4\)。原裸格上 \(al\to0\)，无质量 Maxwell 极限同样允许这些读数。未以它们替代固定物理宽度上的长程估计。

## 工具入口

| 问题 | 推导 |
|---|---|
| 两种倾斜、反射分母和可见的时间组合 | [TILT](math_tools/handoffs/2026-12-12/replica-shift/TILT.md) · [AUDIT](math_tools/handoffs/2026-12-12/replica-shift/AUDIT.md) · [POSTERIOR](math_tools/handoffs/2026-12-12/replica-shift/POSTERIOR.md) · [SCALE](math_tools/handoffs/2026-12-12/replica-shift/SCALE.md) · [RADIAL](math_tools/handoffs/2026-12-12/replica-shift/RADIAL.md) |
| 条件标签与重叠空间词的真实联合费用 | [JS](math_tools/handoffs/2026-12-12/replica-shift/JS.md) · [ASSOCIATION](math_tools/handoffs/2026-12-12/replica-shift/ASSOCIATION.md) · [BLOCK](math_tools/handoffs/2026-12-12/replica-shift/BLOCK.md) · [FLOW](math_tools/handoffs/2026-12-12/replica-shift/FLOW.md) · [ARMS](math_tools/handoffs/2026-12-12/replica-shift/ARMS.md) |
| 全阶延拓、输出秩和反例 | [DEGREE](math_tools/handoffs/2026-12-12/replica-shift/DEGREE.md) · [EXTEND](math_tools/handoffs/2026-12-12/replica-shift/EXTEND.md) · [SQRT](math_tools/handoffs/2026-12-12/replica-shift/SQRT.md) · [COUNTER](math_tools/handoffs/2026-12-12/replica-shift/COUNTER.md) |
| 上游交叉核验 | [CHECK59](math_tools/handoffs/2026-12-12/replica-shift/CHECK59.md) · [CHECK60](math_tools/handoffs/2026-12-12/replica-shift/CHECK60.md) · [SOURCES](math_tools/handoffs/2026-12-12/replica-shift/SOURCES.md) |

## 复算

解压后在根目录执行

```bash
cd math_tools/handoffs/2026-12-12/replica-shift
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --lean
```

需要 Python 3、NumPy、SciPy、SymPy、mpmath 和固定的 Lean 工具链。去掉 `--lean` 可仅执行九个 Python 模块。`--json` 输出新报告。给定原文件目录，可另加 `--fields DIR` 逐一复核 16 个原场。ZIP 自带逐场散列和完整交叉矩，未重发原阵列。Lean 仅有 30 个有理或整数恒等式与比较，不包含正文的分析证明。所有期望及真实核未用新增统计链估计。
