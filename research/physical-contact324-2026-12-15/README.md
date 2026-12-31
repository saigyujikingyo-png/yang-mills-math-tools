# 第 324 轮　两次放长后，实频率零点要求哪些重数

2026-12-31。普通 S1 无界支，原四维各向同性基本表示 SU(2) Wilson 史。取固定足够大的峰参数 \(m\)，末次下穿及短圆的偏置菜单按 [#302](math_tools/handoffs/2026-12-15/physical-peakturn302/Cone.md) 与 [#319](math_tools/handoffs/2026-12-15/physical-coldgap319/Selection.md) 的原限序。真实整数、整步换轴、完整 Gauss 迹和实际体积减法都保留。各层先固定所有有限几何、分母和误差，在同一历史上完成实表提取，最后升层。偏置无穷、倍长趋零均在层极限以后。

## 可以排除的分支

设 \(a=P(\infty,1,1,1)\to\alpha=1/m\)，\(p=P(\infty,\infty,\infty,1)\)。在 \(T(a-p)=O(1)\) 的接触支，\(r\) 为普通首簇中 \(T(a-\lambda_i)\) 有界的副本数。记 \(J\) 为普通热时斜率矩阵，\(J_\tau(u,v)\) 为 [#318](math_tools/handoffs/2026-12-15/physical-peaklaw318/Below.md) 沿长边 \(Y=\tau T\)、物理动量除以 \(\sqrt T\) 后的实频率读数，\(v\) 为热时偏置。

* [Contact C1–C9](math_tools/handoffs/2026-12-15/physical-contact324/Contact.md) 给三种形状的普通首簇及两次逐轴放长的迹下端。两旁观轴同升时，最高斜率 \(2\alpha\) 的重数 \(j\ge1\)。单轴至少 \(2j\) 份最高斜率和 \(j\) 份不大于 \(-3\alpha\) 的斜率。故 \(r\ge3j\)。这一步只需在各二维平面分别表示厄米铅笔。
* [Edge (1)–(5)](math_tools/handoffs/2026-12-15/physical-contact324/Edge.md) 给 \(j\le2\) 时的严格正下端，另有逐斜率检验。若有实零点，所有出现的单轴斜率重数均至少三，\(r\ge9\)。若还出现零斜率，则 \(r\ge14\)。任一非零旁观方向的最高斜率重数至多二也排零。一般 \(j\) 时，前 \(j\) 个倍长不能同时为零。
* [Classes K1–K3](math_tools/handoffs/2026-12-15/physical-contact324/Classes.md) 将局部检验强化到整条偏置线。按相差常数分组，每组必须至少有三个不同值，指数和及其倍长导数同步为零。只要一根未覆盖两次，就能用 K2 排除零点。若某个斜率恰有三份，零点的相位唯一、时间零点为二阶，全部这样的三元组必须共用这一对常差。
* [Offset O1](math_tools/handoffs/2026-12-15/physical-contact324/Offset.md) 给另一条冷端检验。[Sign](math_tools/handoffs/2026-12-15/physical-contact324/Sign.md) 重列 [#320](math_tools/handoffs/2026-12-15/physical-subarc320/Sign.md) 的旁观单轴正性以便核对。沿两条轴分别使用正 Laplace 测度，不能推出一张联合正测度。两次迹序也未识别本征向量。参阅 [Intro](math_tools/handoffs/2026-12-15/physical-contact324/Intro.md) 及 Edge 末节的两个有限例。

## 复算及适用范围

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py`，加 `--lean` 核对 Lean 4.32 的 36 个标量声明。三脚本依次查原几何与压强余项、谱序与 Newton 递推、常差覆盖和三元因子。三元相位的数值只作浮点校验，唯一性和导数按正文。未机器化谱极限和真实四维假设。沿用 2026-12-31 来源核对，本轮未新增外部前件。未取生产链或改动封箱资产。

这些结论用于 P1 冷端接触分支。实频率处处严格正也不自动排除额外的全零近零根；层极限正性尚未给出原场低温费用或 P2 门槛。紧致 U(1) 及三色 Maxwell 的纵模在 \(x=Y\) 给 \(Y(2\pi/x)=2\pi\)，固定 \(Y\) 送 \(x\to\infty\) 时趋零。此处不作两者间传递。谱重数条件没有给出区分 Banks–Zaks 或热边界 \(\mathcal N=4\) 所需的动力学，也没有排除有限盒三维 Ising 解禁闭 \(Z_c=1/T_c\)。仍需独立的真 Wilson 输入。
