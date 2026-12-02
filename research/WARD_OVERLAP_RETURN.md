# 主控返回清单 · 2026-12-02

## 原 Wilson 行与接收位置

|工作项|已复核的结果|产物|
|---|---|---|
|固定静止时空对角差|冻结同一 \(t_0=b=s_0=\ell,n=1\)。三盒 6,144 张、36 链，117 行中 71 行有两条自由热弧，14 行有严格反号。每个合格行都保留有理热核、确定上端、无隙对照、失效原因及整链统计。|[独立报告](scalar/ward_overlap_attack/REPORT.md) · [逐行数据](scalar/ward_overlap_attack/rows.json) · [复算](scalar/ward_overlap_attack/attack.py)|
|原作用环方程|单一空间基点的八个测试各含 144 或 176 条有根方程。主控从读者及各时距系数重建目标，验过每个有理原始可行点、对偶余项及压缩文件散列。生产耦合下四个选定松弛问题的最优上端均为正。|[摘要](scalar/ward_overlap_attack/local_loops.json) · [完整八证书](scalar/ward_overlap_attack/local_loop_certificates.json.gz) · [复算](scalar/ward_overlap_attack/local_sd.py)|
|无界深度的正对照|固定空间周期 \(L\ge5\)，真空取无限时间。充分小的正各向同性 Wilson 耦合下，同一裸源在所有深度满足 \(R,\kappa\le10/3\)。显式区间随体积缩小。|[强耦合证明及有理尺规](scalar/rest_overlap_strong_box.md)|
|传到指定相所需的估计|固定物理源，Ward 逆矩使归一倍距序列可求和。充分晚的全局重叠预算可以增加调和数因子；两个独立端点方差行也可给曲率预算。|[长距判据与热圆反例](scalar/ward_overlap_tail.md) · [独立端点](scalar/rest_variance_endpoints.md)|

在周长 \(12\ell\) 处，\(K=64,z=1/16\) 的曲率行折叠为 \(C(2)/8+C(3)\)，对有非零热能差的读者严格为正。混合源的同一组时距上，三盒的整链均值联合工作椭球都包含原点；更密的尺规格点无法使该统计检验产生非正上端。裸源与 Ward 指定的有限格截面仍需匹配。各固定时距先在原家族细化、扩盒，之后才取空间投影极限及无界倍距。
