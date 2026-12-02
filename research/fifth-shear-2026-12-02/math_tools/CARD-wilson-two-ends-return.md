# 从两个不交谱段到单副本的首返检验

固定一个真空、一个物理时距 \(\ell>0\) 和同一非零剪切源。\(s_j\) 是它对 \(T^j=e^{-j\ell H}\) 的未归一矩。\(Q\) 投影到源循环空间中与初始方向正交的部分，\(D=QTQ\) 在这一部分作用。本卡检验一个候选动力学上界 \(D\le qI\)，其中 \(0\le q<1\)。

1. 若两个不交谱段有质量 \(w_1,w_2>0\)，转移本征值 \(x=e^{-\ell E}\) 在两段分别至少为 \(r_1,r_2\)，中心化的两段指标函数给 \(\|D\|\ge(w_2r_1+w_1r_2)/(w_1+w_2)\)。这个下端大于 \(q\) 就排除了该 \(q\)。两个相互嵌套的低能窗可能都读到同一个原子。[两段试函数及证明](../scalar/shear_spatial_two_ends.md)
2. 若手上只有原时间矩，令 \(G_{ij}=s_{i+j+1}-q s_{i+j}\)、\(v=(s_0,\ldots,s_d)^\mathsf{T}\)，对角标从 0 到 \(d\)。在 \(G\) 右侧和下方分别加边 \(v,v^\mathsf T\)，右下角填零。在任何一个次数，所得矩阵出现两个正特征值就严格排除这个 \(q\)。如果上一步严格排除 \(q\)，某个有限次数一定会出现第二个正特征值，因为可在这同一测度的 \(L^2\) 中用中心化多项式逼近试函数。该次数依赖测度和排除余量。[主控的单副本定理](../scalar/shear_renewal_single_copy.md)
3. 组合工具对一份有理矩表先检查 \(x\) 和 \(1-x\) 的正性，再用精确对称消元检查每个可用次数。内置两点谱的锐界是 \(263/300\)。取 \(q=17/20\) 时，一次多项式已排除它；取锐界时，四个次数都恰有一个正特征值。对于一般输入，有限次全部通过只给所测次数上的结果。要导出剪切隙，仍需在同一物理真空对所有次数建立共同的 \(q<1\)，并使用同源 Ward 余量。[直接调用](../scalar/shear_two_window_inertia.py) · [首返阈值](../scalar/shear_renewal_transfer.md)

在主包根目录解开补充文件，使用以下命令。输入示例的矩来自归一单原子 \(x=1/2\)。统计区间须先作整区间、同一真空的惯性论证，程序接受的是精确矩。

~~~sh
sha256sum --check SHA256SUMS-return
python3 -B -m scalar.shear_two_window_inertia
python3 -B -m scalar.shear_two_window_inertia --q 4/5 --moments 1 1/2 1/4 1/8
python3 -B -m scalar.shear_renewal_single_copy
python3 -B -m scalar.wilson_inertia_count --size 12
python3 -B math_tools/handoffs/2026-12-02/wilson-return-review/returns.py check
python3 -B math_tools/handoffs/2026-12-02/wilson-return-review/returns.py box
~~~

原固定 \(4^3\) 盒的联合统计工作事件给首返指数和在 \(z=6/5\) 的上端 \(0.10629269\)。它依赖整链区间及短圆纯度。从同档 24、48 层记录可逐字节重算。这项输入适于检验归一和符号，扩盒后的统一界仍待证明。[固定盒区间及假设](handoffs/2026-12-02/wilson-return-review/return-box.json)
