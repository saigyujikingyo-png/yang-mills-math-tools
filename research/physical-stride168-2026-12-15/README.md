# 第 168 轮　三路检验同一批两片可见标量

2026-12-17。原四维基本 \(SU(2)\) 单面 Wilson，同一普通 S1 无界支。按[原提取](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)和[共同定义 (29)、(54)–(60)](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)保留指定相、全 Gauss 迹与电通量、步数、重数和共同减法。先固定有限物理前缀及精度，再照原限序加细和扩盒，最后增长物理层。辅助扩散时间、确定性流时与物理传递时间分别计。**未证原反向下界或物理正隙。**

## 1　正失配分支多了什么必要条件

在 \(Z_*=XL^2\) 时刻测原硬号错位 \(p_*\)。[ST1–4](math_tools/handoffs/2026-12-15/physical-stride168/WINDOW.md) 从 SU21、29 复核 (54)–(60)。若 \(p_*\) 保持正下端，同时有如下三种约束。

1. [诺特路 N1–15](math_tools/handoffs/2026-12-15/physical-noether168/README.md) 的外邻延长与互换转置把逐场系数 \(9/8\) 提到 \(44/39\)。在 (58) 中先对嵌套硬窗积分，负的有序括号项至少要支付 \(122/39\) 乘活跃质量及硬窗系数 \(d_{ab}\)，同批 \(\Omega(X)\) 维同时成立。逐场有理证书含双面元复形，单一未滤窗没有这个推论。
2. [ST11–19](math_tools/handoffs/2026-12-15/physical-stride168/FILTER.md) 在同一固定正窗用 Cayley 有理函数。若只允许原配对 \(r=E^{-1}u,\ E=Z_*H_1\)，用 \(k=O_{a,b}(\log(2+\beta))\) 次同一预解式与固定标量，回收**系数一**。实际待测的是 \(Q_k=\sum_{j<k}d^j(-A_{4,j})\)。在 (56) 的公共大子空间上
   \[
       Q_k(z)\ge (122/39)\langle u_z,\chi u_z\rangle-o(1)|z|^2
                   \ge c|z|^2.
   \]
   两侧总平方和见 ST18。这个试验从不要求滤波保持可见性，不投掉乘子导数 \(A_{1b}\)，也不以逐项正性代替混合抵消。证出该矩阵对称部分在任意固定正阈值上的计数为 \(o(X)\) 即能排除此支。尚无这个上端。
3. [ST5–10](math_tools/handoffs/2026-12-15/physical-stride168/WINDOW.md) 先用边中点和时间分量，[EX31–44](math_tools/handoffs/2026-12-15/physical-einstein168/FACE.md) 再按真实四元数转色及时间边调整。全谱给
   \[
      X\sum_j p_j\|(1-\Pi_{\mathcal S})f_{e_j}\|^2
      \ \ge\ (7/240-o(1))[p_*-C/X]_+ .
   \]
   已有左侧 \(O(1)\)。若改到 \(o(1)\) 即可关正失配。距离矩把 Hessian 的平方尾限制在 \(O(\sqrt\beta)\) 格，却没有把梯度本身变成局部可测函数。[EX7–11](math_tools/handoffs/2026-12-15/physical-einstein168/SLICE.md) 另排除了固定条数、厚至 \(L^{1-\epsilon}\) 的二维坐标交片重建正窗。

## 2　极慢支与跨尺度检验

* [N16–26](math_tools/handoffs/2026-12-15/physical-noether168/LOOPS.md) 直接算圈环。拼接正负依相对定向，同边多次出现须另加自交裂变项。能删空的长链图上的任意联合读数，以及所有大矩形上的任意单圈函数的线性和，均不足以恢复真号。全片支持问题化为每边次数 \(O(1+\beta+\log L)\) 的有理 Gram 判据。未给该大矩阵的谱下端。
* [EX12–30](math_tools/handoffs/2026-12-15/physical-einstein168/README.md) 在缓冲盒低作用事件上控制原 Wilson 流切映射。先短时加热，再以波平均推进到 \(T=c\beta^{3/2}\) 的滤波尺度，后者只作谱乘子。真实热时间保留 \(c_t\beta^{3/2}/\log\beta\) 的任意预定幂次版本。仍须按 TC21 计特定动力学所需的总运动量。
* [D1–3a](math_tools/handoffs/2026-12-15/physical-dirac168/REPLICA.md) 对每个固定偶 \(L\ge8\)、有限 \(\beta>0\)，整色逐对保和双副本在反对称扇区扣完固定方向后仍有无限多维任意慢。小能壳使全扇区统一界失败。真实原号另有 \(1-\Gamma_m\le C/X+Cm/(XL^2)\)，另须有带原号权的反向估计。纯度递推保留端点费用。[D4–7](math_tools/handoffs/2026-12-15/physical-dirac168/FLOW.md) 的有理区间反查给出指定非整数幂方案在第二步第 19 维的负内积分。它只限制给定流程。

## 3　独立检查与实测

[狄拉克路实测表](math_tools/handoffs/2026-12-15/physical-dirac168/README.md) 在 \(6^4,8^4\) 两档各 16 条试验链，共 8192 个构形。只有 \(8^4\) 两片对齐。训练十维圈基的 \(L^2H_0\) 最小 Ritz 值均超过 79，故未读到 (55) 的真窗。保留局部替代乘子、验证链与完整分项，区分无窗精确逆和拟合逆。后者代回 (58) 会产生显著偏差。主控从种子独立重算矩表和分项表，逐值重合。没有用有限样本代替原谱。

[几何反例及物理反查](math_tools/handoffs/2026-12-15/physical-einstein168/CONTROL.md)、[圈环反查](math_tools/handoffs/2026-12-15/physical-noether168/CHECKS.md)、[实测边界](math_tools/handoffs/2026-12-15/physical-dirac168/METHODS.md)分别覆盖误用情形。紧 \(U(1)\) 和三色 Maxwell 没有 ST17 的有序李括号补偿，方盒 \(x=Y\) 下 \(YE=2\pi\) 的自由纵模在固定 \(Y\)、\(x\to\infty\) 给零。含物质的 Banks–Zaks 候选与热边界 \(\mathcal N=4\) 不满足原单面漂移及 Hessian 账本。这里没有排除外加临界热边 \(Z_c\) 上的 Ising 慢模。不能按裸格 \(1/\beta\) 的单项或自由高斯双模的展开来判正隙。

在本目录可执行

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB check.py --lean
python3 -IB ../physical-noether168/check.py
elan run leanprover/lean4:v4.32.0 lean -j2 -DwarningAsError=true ../physical-noether168/Audit.lean
python3 -IB ../physical-einstein168/check.py --lean
python3 -IB ../physical-dirac168/check.py --full --lean --jobs 6
~~~

默认四入口核归档与有限证书。全重放需 GCC/OpenMP。Lean 只核独立的有限代数，部分入口需已有 Mathlib 缓存。三个封箱库均只读。
