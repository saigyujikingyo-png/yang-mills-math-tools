# 具有完整磁作用的 SU(2) 周期小格原矩证书

工具卡 gauss-return-pencil，第 50 轮工具侧复核，2026 年 12 月 12 日。目标是用实际相同的 Wilson 作用和 Gauss 空间检验未归一原矩铅笔的第二方向。以下数值是解析证明和向外舍入的有理界，未用统计样本。

|空间与耦合|原量|结果|
|---|---|---|
|三空间方向 $2^3$ 周期格，$\beta_t=\beta_s=1/8$|全部 24 张磁面，完整 Gauss 空间含八个中心扇区|$0.00093031<\lambda_1(G)/\lambda_0(G)<0.00165283$。深度 6 的原矩铅笔在第 50 轮阈值恰有一个严格正方向。|
|同格同耦合|电常数、一个单面迹和一条奇通量绕圈迹|逐项给 $M_0$ 至 $M_{13}$ 的全部 $3\times3$ 有符号区间。第二阶原返回的一个对角元严格大于 $9.35857\,10^{-8}$。|
|一站三自环周期格，三个交换子磁面，$\beta_t=\beta_s=2.299188,\ 2.510363$|首六层原矩铅笔的次顶比|上界分别为 $.999997959266,\ .999999425525$，均通过 $.999999711$。完整原转移次顶比的百万次幂分别小于 $.129876,\ .562749$。|

[第 50 轮公式复核](math_tools/handoffs/2026-12-12/gauss-return-pencil/PR-AUDIT.md)给奇次根式在零点的延拓、两端夹持的非交换返回，以及零范数方向的处理。百万步压缩谱误差不超过 $10^6/2239277042$。[首阶通量分类](math_tools/handoffs/2026-12-12/gauss-return-pencil/FLUX.md)证明第一激发分属三个单奇通量扇区、中性次顶比小于 .00001827836。[三维小盒证明](math_tools/handoffs/2026-12-12/gauss-return-pencil/CUBE.md)给实际全窗的超平面 $b^*Hx=0$。此行只用同一铅笔的原矩。显式的三列数表是全窗的子表，全窗惯性由同一余维一二次型证明。[一站三自环证明](math_tools/handoffs/2026-12-12/gauss-return-pencil/SITE.md)用真实磁权下的行比较，另对磁耦合漏回给出原二阶矩严格下界。[扩盒反例](math_tools/handoffs/2026-12-12/gauss-return-pencil/SCALE.md)测出这条超平面还要保留多少真空重叠。

原作用的投影取自 [ETD44-NVLB 的 LC1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4dc48c48f0556432196d27803807d191a3f3b745/research/convergence-airy-gccr-20261206/etd44-nongaussian-long-block-20261209/long_block_compression/LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md)。比较 [固定版长块证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/05f7570367b88c1f223c6f92cf195797f9e9fa14/research/least-response-2026-12-10/math_tools/handoffs/2026-12-10/least-response/PR.md) 与 [已有两个二维空间图的证书](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f55a59201a4e9e024a5693fa5759331a2e135d5d/research/charge-window-2026-12-10/math_tools/handoffs/2026-12-10/electric51/README.md)。小盒参数、磁项数和真空归一随几何记录。生产耦合的 $4^3,6^3$ 连通盒还缺全荷窗原矩的第二方向上界，以及沿细化、扩盒到指定相的共同物理余量。

从发行包根目录运行。Python 3.10 以上，需 SymPy。默认只读且逐字节核验 [report.json](math_tools/handoffs/2026-12-12/gauss-return-pencil/report.json)，追加 --lean 可复核 [17 条标量命题](math_tools/handoffs/2026-12-12/gauss-return-pencil/GaussReturn.lean)，版本见 [lean-toolchain](math_tools/handoffs/2026-12-12/gauss-return-pencil/lean-toolchain)。分析定理的证明在上列文稿。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/gauss-return-pencil/verify.py --lean
~~~

在含原第 50 轮文件的本机项目根可另加 --upstream .，复核原件散列及上游有理程序。--emit 仅将新生成的原矩表打印到标准输出。[外部来源及核对范围](math_tools/handoffs/2026-12-12/gauss-return-pencil/SOURCES.md)
