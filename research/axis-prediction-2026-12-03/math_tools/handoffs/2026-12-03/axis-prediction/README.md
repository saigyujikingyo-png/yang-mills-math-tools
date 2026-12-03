# 以空间预测消去普通两片的可预测振幅

2026 年 12 月 3 日。独立重放[主控 8ec3131d](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8ec3131da473eab6102e8339db4ae752ec783467/research/axis-orbit-2026-12-03/math_tools/handoffs/2026-12-03/axis-orbit/README.md)后，得到两种使用同一普通圆条件律的剩余量。**尚未上控真实改权前缀之和，没有物理质量间隙结论。**

## 核心公式

令 $p_x$ 是第二片给定第一片的条件密度，$h_x$ 是正试函数除以它在第二片平移轨道上的均值。$D=E_J(1-1/h)$，$r$ 是原热谱除最大态外的总权。置 $Z_x=\int p_x/h_x$。对所有群不变概率密度 $g$，亲和度 $A$ 满足
\[
 r-D=\inf_g E_\rho Z_x\left[1-
 A\left(\frac{p_x}{Z_x h_x},h_x g\right)^2\right].
\]
原两片在亲和度中正好约去相反的预测权。整片参考 $g$ 可用独立普通圆的边缘，或用该圆乘 $1/h$ 后的边缘。真正的群不变激发仍要付费。

|工程入口|正向衔接|怀疑侧重点|
|---|---|---|
|[单侧变分与取样合同](PREDICTION.md)|按一个固定参考片形成正条件前缀，直接上控 $r-D$|未知 $Z_x$ 的位置、未读链接全积分、参考不能逐 $x$ 自选|
|[两片有限维上界](ROOT.md)|沿原两个独立远片改权，利用轨道秩一矩阵控制归一费|不能漏掉两个总质量的差，预测误差每次只能花一遍|
|[角点与三重层](MULTIPLICITY.md)|增加偶数个中心翻转得到三重层，和按动量重数的有符号估计合用|粗单字符可能有八重，中心与平移可能看见同一态|
|[原链重放](MEASURE.md)|32 链逐字节复现。三重层和动量合计得分回溯均值 .00192720|16 对配链的新增行无预置置信承诺，未与旧 24 根合并|

四态反例中，完美预测群方向仍可漏掉 .3791 的不变激发。另一例新增扇区的真实热权为零，但两个得分之差恰为 $1/323$。审查时任选一个反例先跑，再检查 Wilson 的条件采样。

## 复算

在包根运行。需要 Python 3、NumPy、SciPy。Lean 按 `math_tools/lean/lean-toolchain`。重建原链另需 C++17，原 GCC 13.3.0 浮点环境。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/axis-prediction/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/axis-prediction/check.py --lean --replay --jobs 6
~~~

[上游散列](inputs.sha256)覆盖主控 ZIP 的 70 个文件，上游包 SHA256 为 `f3fee1ad107a2fd0c9a380e00eab9110079ff16df4514346769a9d5464b76812`。默认重算上游扩盒、[本轮有理与有限模型检查](audit.py)、[回溯汇总](response.py)和指定的 Lean 标量。完整重放从种子生成全部特征，核 32 个原始散列、12,288 行原片和 16 对新明细。核验临时编译文件置于系统临时目录。新增 16 条和原 12 条 Lean 只覆盖标量式。有限模型含浮点对照，扩盒系数另用外向区间，统计读数用双精度。

## 方法与来源

* [Giusti 与 Meyer](https://arxiv.org/abs/1011.2727)讨论热动量分布与位移边界。[Della Morte 与 Giusti](https://arxiv.org/abs/1012.2562)讨论格点 Yang–Mills 的对称分解。这里的输入保留 Gauss 投影，换轴仍用原普通全迹。主控 orbit-angle 的 12 月 3 日工作稿给出按粗动量类别的计重和有符号算子，本文重写证明并补入中心层及可留作归一费的系数。
* [Daskalakis 与 Pan](https://arxiv.org/abs/1612.03164)提供 Hellinger 次可加性的对照。本包用两片振幅和改权后的全条件概率逐项推导，允许有不同总质量。没有采用条件独立图近似。
* 核读 [OpenAI 二维 O(4) 有限体积源文件，3344da59](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex)。可迁移的是先控制真实全谱热权、再逐轴改几何。四维具体系数沿用[上游整数增长证明](../adaptive-seed/GROWTH.md)。[近期 SU(2) 预印本](https://arxiv.org/abs/2611.11534)将单个遗漏标签与体积一致的集体控制分开，本轮只作边界核查，没有采用其未验证结论。
