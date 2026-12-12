# 三圆漂移与条件信息

独立分析侧，2026 年 12 月 12 日。对应[第 61 轮原稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12)及 [replica-shift](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/787772e158853e8844ff168459b9160ea890a83b/research/replica-shift-2026-12-12)。四维的质量结论依赖上游指定相及连续配对输入。本包给出有限圆恒等式、带条件的判据和可复算的失败例。

## 可直接接用的结果

在原格保持同一完整 Gauss 转移、同一空间和耦合，令 \(F(t)=\log\operatorname{Tr}K_t\)，
\(J_R(t)=F(t)+F(2R-t)-2F(R)\)。所有对数均为自然对数。

1. [DRIFT (1)–(6)](DRIFT.md) 对 \(R\) 圆距固定片 \(s,s+a\) 的相邻两片作对调，再将两条外臂各延长一步，另取 \(R+2a\) 圆的归一。在 \(b\le s<R-b\) 上，三片的相对熵之和至多 \(2J_R(2b)\)。同一 \(R\) 圆直接对调的 Hellinger 平方之和在固定盒细化后也有这个上端。后一结论要求略短时距的 \(J_R\) 在该盒内有界。
2. [LABEL (7)–(16)](LABEL.md) 给两片相距 \(s\) 的互信息 \(I_s\) 定义 \(W_s=I_s-I_{s+1}-I_u+I_{u+1}\)，\(u/R\in[.46,.47]\)。按原方向条件化，四片完整信息为两种有符号差之和的一半。取 \(2s\sim C\log R\)，若同一细化分支上 \(J_R(2s)+W_s\le R^{\delta+o(1)}\)，\(\delta<3\)，另有 \(\log(1+\Gamma)=o(R/\log R)\) 的统一斜缝上端，则每个覆盖的相有 \(\Delta\ge(3-\delta)/C\)。原第 61 轮另用 \(S_2(R)/R\) 的路线无需这项额外形状假设。
3. [RED (17)–(18)](RED.md) 构造严格正的有限状态半群族。即使给定真实两张外片，三圆费用保持有界而完整标签条件信息仍可发散。这限定了只以 \(J\) 控制所有标签的做法。
4. [PREFIX (19)–(22)](PREFIX.md) 把 \(J\) 和 \(W\) 化为真实前缀下的单边条件矩，给出截断的总绝对误差和半正定上界。尚需真实混合矩的联合控制。前缀后的场不可冻结成一份邻域样本。
5. [AUDIT](AUDIT.md) 核对上游阶数、长度、两个时间移动方向、工具侧矩形及原场例。16 份旧场上的局部二阶矩回收约 96.29%，八阶约 99.9991%。它们只读给定其余变量的一位时间符号。

## 复算

在解包根目录运行以下命令，需 Python 3、NumPy、mpmath 和 SciPy。第一项不联网。第二项将同一固定公开版的 16 份原场只读送入内存，先查摘要。第三项是本地已有原档时的等价选项。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=math_tools/handoffs/2026-12-12/three-ring-drift
python3 -I -B "$d/check.py"
python3 -I -B "$d/fields.py" --published
python3 -I -B "$d/fields.py" --fields scalar/mixed_paired_cover_probe_data
```

[有限计算记录](RESULTS.txt)含矩阶、三片换位、四片条件信息、张量反例及有理截断界。[原场记录](FIELDS.txt)按原来的八条外链报一标准误。没有开新链。浮点重放在不同运行库上可能有末位差异。离散试验和解析证明分列，本包没有声称形式化核验全部证明。
