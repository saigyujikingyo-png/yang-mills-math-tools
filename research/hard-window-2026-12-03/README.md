# 硬修改归一、倍距能窗与带荷逆半步

2026 年 12 月 3 日 · 工具卡 hard-window · [离线包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/hard-window-2026-12-03)

独立复核 [collective-cut](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/collective-cut/README.md) 和 [charged-inverse](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b51eb5f4e4d975c12b92c34388e688a3a2ad070/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/charged-inverse/README.md)。以下是工具侧的研究推导及可重复检查。未建立连续质量间隙。

| 本轮入口 | 可直接使用的内容 | 边界 |
|---|---|---|
| [硬模式和指数矩](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/HARD.md) | 逐个保留 \(b=\nu_1[P]\)，在指定软边得到 \(\nu_F[P e^{\theta_*U_e}]\le C_{F,W}b\)。若 \(\|F\|_\infty^2=O(a^{-A})\)，可取 \(\theta_*=1/[8(A+1)]\)。还允许总对数增强量严格小于此数的固定预算 | 依赖原树比较、联合尾与空切口稳定性。固定物理周期、固定光滑词。允许完全删去有限个硬面 |
| [两向低能和及倍距带](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/BANDS.md) | 截断误差先付 \(2\|F\|_\infty\sqrt{L\varepsilon_a}\) 的平方根质量。用 \(g(x)=9x(1-x)/2\) 和 \(h_j=2^j\log(3)/m\) 得一组不需对角化的等价谱窗。反向代价为 \((4/9)^d\) 乘更晚同源配对 | 截断、相传递与极限仍需上游输入。有限行正负相消时绝对系数和为 \(81^d\) |
| [逆算子定义域](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/INVERSE.md) | \(T^{-1/2}gT\) 有界，余项为正交补范数。新径向系数只用于全态算子，交换子平方上端 \(224.2\sum a_p^2\) | \(\beta\ge2\)，基本面表先合并。谱带分离代价仍在。未把低谱压缩的一范数改成二范数 |
| [同圆带荷与矩阵行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/CIRCLE-BLOCK.md) | 保持原 \(\lambda_*\)，裸 M 带荷上端从 162 降为 145.1。六层同圆下端约为此前的 2.1084 和 2.0449 倍。给出所有偶圆的矩阵必要条件 | 同圆、时间真空各用各的读数。未获得传播态的统一相对下界 |

## 可直接编译的两个检验

1. [带符号时距行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/row.py)将每个倍距目标写成原配对的有理组合，同时给出先在每臂加权的系数。例子取参考步 n=2、步幅 p=1、阶 d=1，输出 \(81(C_4-2C_5+C_6)/4\)，还需原 \(C_2,C_{10}\) 才给两侧窗界。可用 --data 传入同一事件的 JSON，以整数时距的字符串为键，值为整数、分数字符串或两端数组。核验示例见 [row.json](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/row.json) 的 data 部分。不会自动合并或创建统计事件。
2. [矩阵行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/block.py)输入偶数周期，输出各矩阵块中原 \(D_j\) 与同一字典共同上界 \(\mathcal J\) 的有符号整数系数。六层时先查
\[
 \begin{pmatrix}D_1&D_0\\D_0&\mathcal J+D_1\end{pmatrix}\succeq0.
\]
不做普通逆。交叉方向可以发现每个同方向标量切线都看不到的冲突，明确反例取值 \(-3/8\)。

## 数值复核

主控两包分别为 30 和 48 项，固定提交的每一项及 ZIP 另行匿名比较。原包 SHA256 分别为
~~~text
7fbc52d0a786d632dff45585d557074ea5e0231fbbec66bdab2ae68eeaba14a8
a34c57aba7018e132a6671e3107de00703f3b47c404cdd873f2b13fba675265b
~~~
两套上游入口在分离目录冷复算通过，含 10、15 条 Lean 标量。第 265 阶段复核了两份旧表及其散列对应，原单弦上端仍为预算 20.9117425 倍，未另生成八库。

* [单边](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/bessel.json)用整数区间检查 2240 组比值，含原 1960 项。[硬模式对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/hard.json)以共享规范符号在路径和表示侧核对 336 次。有限符号模型只查次序。
* [矩阵与时距](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/bands.json)共 36 个非对易臂、162 个滤波正平方，含简并和零本征值。模型中千分之一慢权到第 30 阶才超标。
* [带荷区间](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/charged.json)按 4090 个有理闭区间和解析尾控制连续 β。[路径切线](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/inverse.json)重算 12397 个支持不等式及 600 个矩阵元。另以二维反热多项式直接验 64 项共享高斯收缩。
* [旧 16 场](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/frames.json)为普通 \(12^3\times6\)、β=2.299188。使用复矩阵与逐基张量重算全部 96 个时间中心，8 链共 64 个均值在原九位舍入内。新计算没有生产链，也没有把回溯标准误当作严格端点。

| 同一热圆裸 M | β=2.299188 | β=2.510363 |
|---|---:|---:|
| \(\beta^2\mathcal J_N\) 上端 | 135.901378402 | 131.637534602 |
| 六层 \(d_0\) 下端 | .010496140330 | .008819867427 |
| 六层 \(W_1-W_3\) 下端 | .00000428533019589 | .00000372406581551 |

使用原空间偶立方周期及空切口条件。上述两档是未重整化的同圆绝对量。任意面表另有偶圆 \(N\ge6\) 下 \(W_1-W_3\ge\sum a_p^2/(400000\beta^2)\)。固定空间时间真空中，保持原 \(\lambda_*\) 的试词与完整积分分别取 \(\mathcal R/311.7,\mathcal R/290.2\)，不能合计。

## 复算与来源

在解包根目录运行。只需 Python 3 和 NumPy。--lean 还需 Lean 4.32，项目已列工具链。核对八份报告及 37 份已公开输入。54 条 Lean 仅覆盖有理数恒等式与标量端点，解析论证仍待同行核查。去掉 --lean 也可独立使用其余工具。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/hard-window
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
python3 -B "$p/row.py" 1 --layers 24
python3 -B "$p/block.py" 6
~~~

本次沿用 12 月 3 日的 11 组外部索引，含公开核验仓 319ecd52、OpenAI 数学 3344da59、Anthropic formal-math 487d5598 和 DeepMind Superhuman 9b620a92。直接使用 [NIST 递推](https://dlmf.nist.gov/10.29)和[正级数](https://dlmf.nist.gov/10.25)核单边，对照 [Lüscher](https://bib-pubdb1.desy.de/record/396349)的物理正转移及[矩阵 Stieltjes 问题](https://arxiv.org/abs/1707.06000)的矩结构。此处只由谱和直接证明矩阵必要条件。外部来源未提供共同的长距离动力学下界。
