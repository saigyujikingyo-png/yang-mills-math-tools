# 第 103 轮辅助核验　从第 102 轮级数判据到共同隙

**已形式化的是条件推理。** 在同一个原提取上，给定普通谱的 Gram 非负性、四轴压强估计以及谱尾和低窗的回传前提，[Lean 源码](VerifiedCore/Round102Interface.lean) 推出同一个有限严格初值和所有指定支撑相的共同下界。原 Wilson 轨道是否满足冷端判据仍未解决。

| 入口 | 给定的额外条件 |
| --- | --- |
| `series_gap` | \(\sum_{N\ge1}e^{-G_N}/(1+\log N)^{99/100}\) 发散 |
| `error_series_gap` | \(\sum_{N\ge1}(2\bar p_N)^{256/45}/(1+\log N)^{99/100}\) 发散，另有 `TestData` |
| `upper_series_gap` | 把首行的 \(G_N\) 换成 \((256/45)\sum_{n<N}B_n\)，其中 \(J_n\le B_n\) |
| `log_gap` | \(\exists c\,\exists N_0\,\forall N\ge N_0,\ G_N\le\log N+c\) |

这四条都返回 `Conclusion`。对某个固定 \(T_0>0,\ k\in\mathbb N,\ h=k+1\)，有 \(\mathcal D_k(T_0)<e^{-112h}\)，且 \(g=16h/T_0>0\)。对每个指定相 \(\xi\) 的每个正谱点 \(e\)，均有 \(e\ge g\)。级数发散按有限部分和无上界解释。前缀为 \(n=0,\ldots,N-1\)，级数从 \(N=1\) 起。

## 常数和严格扣减

按 [affine §3](../physical-affine102/README.md) 取同一空间 \((4,8,32)u_n\)，两圆时长是 \(u_n,32u_n\)。判错率用完整对径两片。`Row` 另取同一热轴在
\(1,2,4,8,17/2,16,33/2,24,32\)
的对数配分值作证明，全部按 \(u_n\) 计。`Row.compare` 直接从七条连续割线斜率不等式得到
\[
 \tfrac4{45}J\le A\le x=\tfrac{256}{45}J,\qquad
 x-A\ge \tfrac{10}{9}J_{1,16}+\tfrac{16}{45}J_{16,32}.
\]
这里 \(J=J_{1,32}\) 是中点弦差，\(A\) 用原四个曲率系数 \(1/45,43/35,29/15,8/3\)。`Row.sharp` 用折点在 2 和 16 的有理折线核实两端取等。

对 [thermtest §8](../physical-thermtest102/README.md) 的严格余量，这里直接用三个同空间热权开根归一向量的 Gram 矩阵。写 \(p=10/9,\ q=16/45\)。在向量系数 \((p,-r,q)\) 上取二次型，由 \(e^{-y}\ge1-y\) 导出
\[
 x-A \ge p+q-\frac{p^2+q^2+r^2+2pq e^{-J}}{2r}.
\]
`chord` 只取两个 \(r\)。取 \(22/15\) 得 \((80/297)(1-e^{-J})\)。取 \(6/5\) 且 \(x\ge20\) 时由 \(e^J\ge16\) 得 \(113/405>271/1000\)。对 \(0\le x\le c\)，切线估计给 \(x\le(256/45+c)(1-e^{-J})\)。分 \(c=1,10,20\) 覆盖小费用。在 \(d\le x,\ d\le27\) 时，`rebate` 由此证明
\[
 1000(x-A)\ \ge\ 10d+\min(x,1).
\]
**反向核查。** `hinge_no_gram` 证明 \(f(t)=(t-16)_+\) 满足割线条件、达到 \(A=x\)，却违反 Gram 非负性。只用轴向凸性不足以推出上述扣减。

## 从前缀长度到原分母

令 \(H_N=\sum A_n,\ G_N=\sum x_n\)。[affine PROOF (5)、(7)–(9)](../physical-affine102/PROOF.md) 留作以下输入。

* `Count` 在没有严格初值时给一个固定 \(C>0\)，所有 \(N\) 同时满足 \(N\le C(1+H_N)e^{H_N}\)。
* `Earlier` 给固定 \(q_0\ge0\)，每个 \(n\ge4\) 有 \(Q\le q_0+H_n,\ F/1000\le Q+495H_n,\ 2J_n\le 2^{17}F\)。这里可取 \(q_0=|Q_0|,\ Q=Q_{n-2},\ F=F_{n-2}\)。原势下界的前瞻两步恰到 \(n-1\)。

`jumps` 先从 `Count` 得到最终 \(q_0\le H_n\)，进而 \(x_n\le2\cdot10^{11}G_n\)。`ExpLog.exp27` 对指数切线下端做十次倍增，证明 \(e^{27}\ge200000000001\)。故 \(d=\Delta\log(1+G_n)\le\min(x_n,27)\)。这一步只对真实费用使用。替换为 \(B_n\) 在最后按级数单调性完成。

这里用分部求和代替分段估计。记
\[
 D_n=G_n-H_n-\tfrac1{100}\log(1+G_n),\quad b_n=e^{-D_n},\quad
 w_n=e^{-G_n}(1+G_n)^{-99/100},\quad s_n=\min(x_n,1).
\]
来自 `Count` 和扣减的三式为
\[
 nw_n\le C b_n,\quad w_n-w_{n+1}\le2s_nw_n,\quad
 s_n b_n\le2000(b_n-b_{n+1}).
\]
于是 `abel_step` 对 \(V_n=nw_n-4000 C b_n\) 证明 \(V_n+w_{n+1}\le V_{n+1}\)，同时 \(V_n\le0\)。从充分晚的固定位置起望远求和，得到 \(\sum w_n\) 的统一上端。`ExpLog.transfer` 最后证明对 \(n\ge1\)
\[
 \frac{e^{-G_n}}{(1+\log n)^{99/100}}
 \le 2w_n+2(1/n-1/(n+1)).
\]
分界是 \(G_n=2\log n\)。这样直接得到原级数的部分和上界，与发散矛盾。反方向，若最终 \(G_n\le\log n+c\)，`ExpLog.ell_step` 证明 \(\log(1+\log n)\) 的相邻差不超过原项的 \(e^c\) 倍，`ell_unbounded` 给出其无界性。此处不需要假设费用逐项趋零。

## 抽取与相的次序

用 \(r\) 编号所选原周期，用 \(i\) 编号该周期的细化。`Tail₂` 的量词是 \(\exists r_0\,\forall r\ge r_0\,\exists i_0\,\forall i\ge i_0\)。`Often₂` 的量词是 \(\forall r_0\,\exists r\ge r_0\,\forall i_0\,\exists i\ge i_0\)。两者在同一历史上必能相交。

* `TestData` 给固定每尺度亲和度的单侧收敛、每个固定 \(N\) 的有限格判别不等式 \(2p_{N,r,i}\le\prod_{n<N} a_{n,r,i}\)，以及任意 \(\epsilon>0\) 下 \(p_{N,r,i}\ge\bar p_N-\epsilon\) 的 `Often₂` 性质。`product_upper` 对固定前缀归纳，`test_upper` 得 \(2\bar p_N\le e^{-45G_N/256}\)。阈值可依赖 \(N,\epsilon\)。没有交换无界前缀和物理极限。
* [BRIDGE §3](../physical-roofaudit100/BRIDGE.md) 中 `Bridge.compact` 把固定严格初值传到充分晚的第一层表。`Seed.select` 针对每个足够大的 \(R_r\) 选 \(T_j=2^jT_0\)，使 \(2T_j\le R_r<4T_j\)。`Bridge.boots` 输入第一层的迹上端 \(h\) 和尾和上端 \(\exp[-(16\cdot2^j+6j+96)h]\)。对每个固定 \(a<g\)，`return_raw` 再由热迹单调、固定周期细化和第 \(k+1\) 根的热权下界，给出 \(S_R(R/2)\le\log h+1\) 且低于 \(a\) 的秩至多 \(k\) 的 `Tail₂` 性质。
* `Bridge.low` 输入原相低窗增长。如果指定相有谱点 \(0<e<a\)，对任意固定熵帽和秩帽，至少一个帽被突破具有 `Often₂` 性质。`return_phase` 若遇 \(0<e<g\)，取 \(a=(e+g)/2\)，与前项相交矛盾。初值、\(g\) 和秩帽都不依赖相。没有把单相正隙当成原盒控制。

## 形式化边界与复算

只用 Lean 4.32.0 的 `Std`。`ExpLog` 在抽象线性有序域上列出正指数、加法公式、保序、切线、正半轴对数互逆和阿基米德性质。没有在 Lean 内构造实数或证明实指数满足此接口。物理应用仍要证明所给表出自同一次提取，证明核与亲和度恒等式、同空间谱表示、四轴压强证书到 `Count` 和 `Earlier` 的整段推导、有限步放大、紧盒收敛、低窗增长。本卷也没有推出原盒低温上端或检验真实轨道的发散。

从项目根运行下式。需要已安装的 elan 工具链 `leanprover/lean4:v4.32.0` 和 Python 3 标准库。脚本在本目录运行 Lean，按错误处理警告，检查每条定理的公理输出，再用有理数复核常数，不生成 `.olean` 或改写记录。

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-bridgelean103/check.py --full
~~~

[实测记录](CHECKS.txt) 包含源码 SHA-256 与逐条 `#print axioms` 的输出。共 60 条定理，依赖并集为 `propext`、`Classical.choice`、`Quot.sound`。无新增公理、未完成证明或本机编译求值捷径。
