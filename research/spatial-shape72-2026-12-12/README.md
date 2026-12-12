# 第 72 轮　Wilson 小盒的谱展开与基本面上的慢相关

**原作用、有限空间真转移。** 在 [第 71 轮](math_tools/handoffs/2026-12-12/spatial-well71/README.md) 低谱极限的基础上，用真 Gauss 投影和等权时空面，给出每个固定谱簇到任意固定阶的展开。基本 \(SU(2)\) 在立方盒的中心中性首隙有如下定量式，其中 \(a\) 为格距，\(\alpha=(4/\beta)^{1/3}\)。
\[
 La\Delta_{\rm n}=\alpha d_1+\alpha^2 d_2(L)
                          +O((1+L)^C\alpha^3),\qquad
 \begin{array}{rl}
  1.8977794156<&d_1<1.8977794260,\\
  -0.62854700<&\displaystyle\lim_{L\to\infty}d_2(L)<-0.62854623 .
 \end{array}
\]
\(d_2(L)<0\) 在每个 \(L\ge4\) 成立。首激发对应约化算子的五重张量态。两个立方表示在这两阶重合。只读取一枚基本方环也能检测这五条谱，权重的尺度和全时距结论见下表。

**限序。** 固定紧连通单 Lie 群、忠实酉表示和概率 Haar。令三个整数空间周期 \(L_i\ge4,\ L=\max L_i,\ V=\prod L_i,\ \kappa=(\beta V)^{-1/3}\)。主稿用 \(\beta\to\infty,\ L=\beta^{o(1)}\)，含固定格数。第 71 轮的首阶和绕圈读数仍可取 \(L\le\beta^{1/100}\)。沿 \(\beta\asymp\log(1/a)\) 物理盒趋零。这个展开没有证明指定物理真空在无限体积有质量间隙。

| 结果 | 证明与验算 |
|---|---|
| 每个中心等型内的原谱，在每个固定阶有相同的展开矩阵。重谱按整个空间计算 | [真实核与 Taylor 余项](math_tools/handoffs/2026-12-12/spatial-shape72/SERIES.md) 及 [两次消元 (12)](math_tools/handoffs/2026-12-12/spatial-shape72/REDUCE.md) |
| 二阶有效势 \(-C_{\rm Ad}\sum D_i|x_i|^2\)，包含电度量和快激发回返 | [主计算 (13)–(16)](math_tools/handoffs/2026-12-12/spatial-shape72/SECOND.md) 及 [商切片和逐动量核对](math_tools/handoffs/2026-12-12/small-coulomb72/README.md) |
| 最长轴 \(D_i/L_i>1/50\)，短轴可变号。轴和与热核两算法给出严格区间 | [形状与方向](math_tools/handoffs/2026-12-12/small-shape72/README.md) 及 [整数核验](math_tools/handoffs/2026-12-12/small-shape72/CERTIFICATE.md) |
| \(SU(2)\) 单位叉积模型 6.4 以下计重数恰为 \(1+5+1\) 个态。通群另有显式较粗下端 | [球面与径向计数](math_tools/handoffs/2026-12-12/small-numeric72/INDEX.md)、[整数波](math_tools/handoffs/2026-12-12/small-numeric72/MOMENTS.md) 和 [一般群](math_tools/handoffs/2026-12-12/small-numeric72/GENERAL.md) |
| 真基态和首张量态的半径平方差在 \((2.0878701308,2.0878726782)\) | [辅助方程 (17)–(19)](math_tools/handoffs/2026-12-12/spatial-shape72/RADIUS.md) 和 [Wilson 换算 (20)–(21)](math_tools/handoffs/2026-12-12/spatial-shape72/PHYSICAL.md) |
| 绕轴交换子的半迹去真空并归一，在首簇的平方权趋于 0.142 与 0.144 之间的常数 | [矩阵元及全时间比较](math_tools/handoffs/2026-12-12/small-numeric72/OVERLAP.md) |
| 一枚基本方环去真空并归一，在首簇的平方权最终大于 \(0.127\,\kappa^2/V^2\) | [原面 (22)–(26)](math_tools/handoffs/2026-12-12/spatial-shape72/PLAQUETTE.md)，含任意时距的两端估计 |
| 乘 \(V^2/\kappa^2\) 的基本面自相关在 \(n\ge2\lceil L(1+\log\beta)^2\rceil\) 上一致逼近慢相关 | [两端短传播 (27)–(29)](math_tools/handoffs/2026-12-12/spatial-shape72/TIME.md)，绝对误差 |

## 复算

项目根或解压根，Python 3 和 NumPy，正常断言模式。复算仅读取本地文件。

    python3 -B math_tools/handoffs/2026-12-12/spatial-shape72/check.py
    python3 -B math_tools/handoffs/2026-12-12/small-coulomb72/check.py
    python3 -B math_tools/handoffs/2026-12-12/small-numeric72/check.py
    python3 -B math_tools/handoffs/2026-12-12/small-shape72/check.py

发行 ZIP 根还可用 `python3 -B replay-all.py`。主脚本核 48 个有理矩阵展开、792 个 Mehler 导数及回返、128 组基本面的四元数系数、旋度和两种归一，再验整数波的带权误差。其余三份脚本各自验商面、约化算子的本征值计数和形状。严格数值区间只使用向外的整数或有理比较。浮点重放仅作交叉检查。证明中的无限维步骤仍是数学论证，本轮无新生产采样，未作全文形式化。

[来源、可推翻点和归一](math_tools/handoffs/2026-12-12/spatial-shape72/SOURCES.md)　·　[对照 rStation 的独立审计](math_tools/handoffs/2026-12-12/small-numeric72/AUDIT.md)　·　[第 71 轮固定公开版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/b3de947ae6129476862cee7b9d63b64a9a232535/research/spatial-well71-2026-12-12)
