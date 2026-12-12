# 第 61 轮的独立检查

适用范围为用户指定的十月原构造及第 61 轮 [INPUT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/INPUT.md) 明列的外部输入。没有在这里重新证明指定相的构造。

## 1　矩阶与半圈

[原 MIRROR (8)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/MIRROR.md) 中令 \(z=|1-e^{ipH}|^2\)，\(m_\alpha(b)=\sum_p z^\alpha\mu_b(p)\)。真实 \(x\) 带核反射后，各个频率的质点是**两个**能量指数相乘的非负和，\(b\) 增大时两个弧长反向改变，故 \(b\mapsto\mu_b(p)\) 对数凸，不能要求单调。对原格点 \(d=(1-\theta)w+\theta R/2,\ 0<\theta\le1\)，
\[
 m_k(d)\le m_0(w)^{1-\theta} m_{k/\theta}(R/2)^\theta
 \le m_n(R/2)^{k/n},\qquad n=\lceil k/\theta\rceil .
\]
第一步对 \(p\) 作 Hölder，第二步补 \(m_0(R/2)^{\theta-k/n}\le1\)。无需对频率测度取极限。若 \(nH\le r/16\)，差分所需实段周围的半径 \(r/12\) 仍包含在 \(r/6\) 内。\(r=R/1024,\ n\le2kR/d\) 给 \(24nH/r\le49152 kH/d\)。先固定 \(R\)，取收敛子列使整数 \(n\) 固定，随后才可把差分的各实点传到半圈极限。实轴两解析的局部延拓按各实格行列分别取正规族，重合处用同一稠密实读数识别。没有假定两个非格点的谱幂在有限格上相等。对 \(k=2\)，空间三维壳和的远项为 \(\sum_j O(2^{-j})\)。原稿的幂次在这些条件下成立。

## 2　长度、端片及长弧

[原 PRESSURE (19)–(23)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md) 的式 (19) 可用 \(g_b-g_{b+\ell}=e_\ell(b)+e_\ell(R-b-\ell)\) 检查。扣的是 \(D(p_b\Vert r_b)\) 与 \(D(p_{b+\ell}\Vert r_{R-b-\ell})\)。两次都用 \(p_b\) 会错。式 (20) 的长弧增量上端由 \(R\) 至 \(2R-2b-2\ell\) 的前置割线给出，代入 \(\ell=1,\ 2b+2\le R/2\) 即是 \(4[S(R)-S(2R)]/R\)。式 (22) 中负跃迁的绝对值在做完整 \(m\) 次差以后才有 \(O(R^{-2m-1})\) 上端。固定 \(K\) 后选 \(m\) 并在同一真实格上移动整词，才能在 \(K\log R\) 内压过正信号。

近片链沿 \(\sigma\) 由大到小，远片链沿 \(v\) 由大到小，两次只动一个端点。[第 60 轮 SHIFT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/dual-innovation60/SHIFT.md) 的反向三片取最小公共测度，不能用反向全测度直接代换条件二矩。远片求和的 \(O(R^{-1})\) 在取根之后，漂移的 \(O(R^{-1})\) 在取根之前。由 \(S(t)\le2R\mathcal B_R(t)\)，上述两笔都能由 \(\mathcal B_R\) 支付。低窗的平方信号为 \(e^{-2g_1s}\)，换成 \(t\) 时 \(2s-t\in[0,2]\)，消去 \((1+t)^{-3}\) 时还须严格内窗 \(g_1<g\)。检查范围内未发现使第 61 轮原条件结论失效的符号或常数错误。

## 3　工具侧的矩形

[replica-shift (72)–(77)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/787772e158853e8844ff168459b9160ea890a83b/research/replica-shift-2026-12-12/math_tools/handoffs/2026-12-12/replica-shift/PRESSURE.md) 中，长轴方向的四个字符按 \(1,-1,1,-1\) 组合确实只给 \(-1\) 等型。\(C_0-C_1+C_2-C_3=4p_2C_0\) 要保留 \(C_1=C_3\)，不能把 \(C_2\) 也当成 \(C_0\)。在同一短轴 \(R/2\)、长轴 \(2R\) 的矩形中，
\(I_X\ge S_R(R)+D+L,\ I_Y\le S_R(R)+2\mathcal H_R(R/2)-D\)。
相减给 (74)。取加厚读数时两条 \(y\) 缝同时缩到 \(R-2b\)，正好要付两份热迹差。仅给两位截面读数不足以断定整片余项为零。不能从抽象热迹关系推得本包 [LABEL (14)](LABEL.md)。

## 4　原场重算与适用边界

完整输入为[第 52 轮原档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data)，普通 \(SU(2)\) 的 \(12^3\times6,\ \beta=2.299188\)，8 链每链两张。先将单精度四元数按自身范数投回单位球。每片取四个既定几何点，释放一根 \(x\) 空间边，并只放开同起点时间边的一个中心符号。代表元就是原档的有向边；改用负代表会互换两个标签，最终信息不变。

空间边的五根私有钉合为 \(h\)，共同钉为 \(\pm\beta v\)，\(|v|=1\)。时间边五个私有面的已知作用符号系数为 \(E\)，不含共面。未读当前空间边时，正标签概率为
\[
      \pi_+=\operatorname{logistic}\big[2E+\log Z(h+\beta v)-\log Z(h-\beta v)\big],
 \qquad Z(w)=2I_1(|w|)/|w|.
\]
取 \(\theta=v\cdot x\)，两个条件律的密度相对半圆测度为
\[
 \frac{e^{(v\cdot h\pm\beta)\theta}}{Z(h\pm\beta v)}
 \frac{\sinh(\rho\sqrt{1-\theta^2})}{\rho\sqrt{1-\theta^2}},
 \quad \rho=|h-(v\cdot h)v| .
\]
由三球横截面直接积分。密度比只看 \(\theta\)。[fields.py](fields.py) 对两标签到真实混合律的 KL 加权，96 与 192 点第二类 Gauss–Chebyshev 及互换代表的最大差均小于 \(2\cdot10^{-14}\)。再用 [PREFIX (21)](PREFIX.md) 中的 \(h=0.36,K=75\)，只取一变量第一类 Chebyshev 词。这里给的是数值对照，未声称低次截断满足最坏余项。完整表见 [FIELDS.txt](FIELDS.txt)。

本例 384 个局部根，按原外链合并后的读数为 \(0.0002103640\pm0.0001379248\) nat，误差为一整链标准误。二阶、四阶、八阶的合计取回比例为 \(0.962932,0.997956,0.999991\)。它是给定几乎全部外部的单一局部条件信息。检验 \(J_R\) 时实际应在各自保留的前缀下再积分全部未读边，包括另一张片。本例不能代入 \(J\)、\(W\) 或低温质量结论。

## 5　外部对照

* [Cattiaux、Conforti、Gentil、Léonard](https://arxiv.org/pdf/2104.07708#page=5) 的时间反演公式为扩散过程提供相对熵参照。这里改用两个整数格普通圆，逐项核验两臂加步和同一 \(R\) 圆的换位差，不调用扩散极限假设。
* [Trefethen 与 Weideman，定理 5.1](https://doi.org/10.1137/130932132) 的实线梯形公式对应 (21) 的第一项。本稿给出逐频移动及剩余两项以保留所有常数。最小反检是把未知方向直接裁为一次，等量反号外场的混合与均匀先验有相同一阶矩，真实相对熵严格正。
* 2026 年 12 月 12 日的 GitHub、文献和模型方法筛查沿用本侧同日批次，本篇补核两份项目固定提交及上述原文。所用的逆向核验步骤有显式张量反例和固定真场的代表元换号，不从非公开模型过程作数学推断。
