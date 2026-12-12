# Wilson 多处删片、方向交换和有限报告

同一普通圆上有两条可独立复核的上界。第一条从两臂删除计数读三圆压力差。第二条从两个局部报告的相对顺序读同圆布局的可区分度。两者都可用同一个真实初态上独立发出的两条分支。各读数有各自的条件律和分母。本包没有得到四维连续质量间隙。

## 1　两个先试的量

**删片。** 两臂每臂预置 \(m\) 个不共步的两格块，中间删除数的先验在 \(k,m-k\) 上相同，两端各为 \(c>0\)。调到平均删除比例恰为一半，计数后验的反射协方差 \(v\) 满足
\[
   c^2\tanh(J/4)\le v\le \tfrac14\tanh(J/4),\qquad
   J=F(R)+F(R-2ma)-2F(R-ma).
\]
这里 \(F=\log Z\)，\(a\) 是格距。取 \(c=1/4\)，全部中间计数都可获得正概率。未到平衡时用 \(z=v+(Eu-1/2)^2\) 上控三圆差，不能只取 \(v\)。见 [COUNT](math_tools/handoffs/2026-12-12/count-sewing/COUNT.md)、[MATCH (33)–(35)](math_tools/handoffs/2026-12-12/count-sewing/MATCH.md)、[RETURN (36)–(38)](math_tools/handoffs/2026-12-12/count-sewing/RETURN.md)。[SLOPE](math_tools/handoffs/2026-12-12/count-sewing/SLOPE.md) 另给独立开关、积分及有限覆盖。

**方向。** 若真实前缀满足 [REPORT (39)](math_tools/handoffs/2026-12-12/count-sewing/REPORT.md)，允许报告往前多看 \(D\) 步。按几何概率选可公开层号。公平位预测的平方 \(T_Y\) 给原 Hellinger 平方
\[
     H_0^2\le 2\{q^n+(1-q^n)T_Y\}.
\]
全部先验时有更强的亲和度比较。取两份真圆各一份报告，随机排列。按该顺序的真条件更新，可无配分比地上控 \(T_Y\)，或下控报告的亲和度。见 [PAIRED (45)–(47)](math_tools/handoffs/2026-12-12/count-sewing/PAIRED.md)。共用与独立公开层号的开方次序不同。该检验需要真实条件方差预算；本包未独立证明 Wilson 物理族有此预算。

## 2　其余入口与适用范围

| 入口 | 产出 | 限制 |
| --- | --- | --- |
| [ANTIPODE](math_tools/handoffs/2026-12-12/count-sewing/ANTIPODE.md) | 同向两起端、三端与四端关系，真实对径片及反射纯度 | 补片使用整数半圈，不能删掉其真实权 |
| [COARSE](math_tools/handoffs/2026-12-12/count-sewing/COARSE.md)、[BRANCH](math_tools/handoffs/2026-12-12/count-sewing/BRANCH.md) | 无向片对的精确开链，有限扫上端、完整交叉及奇异成本 | 不可直接乘每一段的普通期望 |
| [SPINS](math_tools/handoffs/2026-12-12/count-sewing/SPINS.md) | 严格正有隙独立号的分段代价 | 对照只检验方案，未实现四维 Wilson 作用 |
| [INFORMATION](math_tools/handoffs/2026-12-12/count-sewing/INFORMATION.md) | 额外整片标签费拆成两段正条件信息，真实前缀计数 | 低秩投影只给下端，须另付余项 |
| [SHARP](math_tools/handoffs/2026-12-12/count-sewing/SHARP.md) | 同一格的四端上端，额外整数余宽保留小步平方 | 不能据此反推绝对压力 |
| [LAYER](math_tools/handoffs/2026-12-12/count-sewing/LAYER.md) | 逐边替换误差四色界及不等长两段的得分比较 | 仅控制中心化误差，长距分支需有固定盒余量 |
| [SOURCES](math_tools/handoffs/2026-12-12/count-sewing/SOURCES.md) | 固定输入、外部方法和证据范围 | 没有借用额外的质量假设 |

## 3　复算

在解压根目录或项目根目录运行。需要 Python 3、NumPy、SciPy、mpmath，另可按 [lean-toolchain](math_tools/handoffs/2026-12-12/count-sewing/lean-toolchain) 选择 Lean。无网络访问，不改原档。去掉最后的选项可只跑八个 Python 模块。

```sh
d=math_tools/handoffs/2026-12-12/count-sewing
OPENBLAS_NUM_THREADS=1 python3 -B "$d/verify.py" --lean
```

[report.json](math_tools/handoffs/2026-12-12/count-sewing/report.json) 保存本轮输出。用 `--json` 打印当前值。与上游原文件的比较另用 `python3 -B "$d/compare_notes.py" math_tools/handoffs/2026-12-12`，仅在已备齐 [upstream.json](math_tools/handoffs/2026-12-12/count-sewing/upstream.json) 所列的 17 个原件时运行。40 条 [Lean](math_tools/handoffs/2026-12-12/count-sewing/CountSewing.lean) 命题只核有理标量，未形式化条件期望、有限群积分及极限。

| 代码 | 复算结果 |
| --- | --- |
| [count.py](math_tools/handoffs/2026-12-12/count-sewing/count.py)、[match.py](math_tools/handoffs/2026-12-12/count-sewing/match.py) | 二维空间周期 \(2^2\) 的 \(\mathbb Z_2\) 含磁作用，8,388,608 个删片乘积项、62 份布局。1,024 组端片上 \(z=0.0016313871135\)，一次和两次整段返回上端 0.0017096874950、0.0016315111271。60 组平衡表另验。 |
| [branches.py](math_tools/handoffs/2026-12-12/count-sewing/branches.py) | 144 个条件背景中，漏掉交换后位置权的偏差最大 0.089985。72 组两步例按真实根计，四轮全刷新均方均值 0.0498272，对应真值均值 0.0487500。另 20 对固定 \(SU(2)\) 背景的 320 次积分只核球面与复矩阵约定。 |
| [circles.py](math_tools/handoffs/2026-12-12/count-sewing/circles.py)、[information.py](math_tools/handoffs/2026-12-12/count-sewing/information.py) | 80 个正核布局、3,360 个差分乘子和 64 组信息分解。一个三段例真实乘积 0.0256874，误乘边缘为 0.00548997。 |
| [spins.py](math_tools/handoffs/2026-12-12/count-sewing/spins.py) | 固定 \(R=28,V=512\) 的模型，1、2、4 等分的费用分别约 0.00001470、0.006428、0.93550。16、32 段的双精度原值比一多至多 \(4\times10^{-14}\)，按原值保留。 |
| [posterior.py](math_tools/handoffs/2026-12-12/count-sewing/posterior.py) | 2,184 个单调序列测试、80 份先验格和 1,920 份截断分支检验。忽略前瞻时一个公平号例的误差由 0.29125 漏算为 0.15125。 |
| [layer.py](math_tools/handoffs/2026-12-12/count-sewing/layer.py) | 480 个 \(SU(2)\) 条件背景，12 个一维空间圈的同截断积分，36 份转移模型的 348 个相邻步。另查 40,250 组不等长标量。 |

所有浮点程序均作对照。没有新开四维统计链，未使用旧热梯作验收。原连续问题仍须跨细化、扩盒和指定相，建立同一物理宽度下随时距指数降低的真实上端。
