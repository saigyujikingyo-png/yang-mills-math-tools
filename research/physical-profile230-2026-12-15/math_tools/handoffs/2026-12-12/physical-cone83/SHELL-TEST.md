# 一个 Ward 壳的两个读法

设 \(T_{\mu\nu}^{(a)}\) 是[原标签](../physical-ward83/LABELS.md)的应力代表，\(n\) 个实测试 \(\chi_l\in C_c^\infty(\mathbb R^4)\) 线性无关。用前向单位格物理差商或中心物理差商，取 \(4n\) 个量
\[
 Z_{lb}=-a^4\sum_{x,\mu}(\nabla^a_\mu\chi_l)(x)\,T_{\mu b}^{(a)}(x).
                                                               \tag{10}
\]
卷绕前已将支撑放入同一物理盒。给定过渡带以外相隔固定正距的全部原端点、框架或其可测读数，仍有
\[
 \sup_z\Pr\{|Z-z|\le r\mid\mathrm{outside}\}
          \le C_{\epsilon,n}(1+r)^{4n}a^{8n-\epsilon}.              \tag{11}
\]
中心 \(z\) 可按给定资料自选。对 (10) 的每个分量也保留[单微块摆幅](../physical-ward83/CORRECTION.md)小于 \(Ca^\delta\) 的耦合修正，\(\delta>0\) 固定。

事实上，任取实系数 \(c_{lb}\)，写紧支向量场
\(\xi_b=\sum_l c_{lb}\chi_l\)。在四级张量中无迹部分为
\(\frac12(\partial_\mu\xi_b+\partial_b\xi_\mu)-\frac14\delta_{\mu b}\operatorname{div}\xi\) 与无迹应力的配对，整体负号不影响非零性。无迹应力的九个方向在[四级二次型](../physical-ward83/LABELS.md)中独立。可将任意测试矩阵正交对角化，以单一 \(ij\) 分量的二形式求值；若所有结果为零，则所有对角元两两之和为零。纯迹不可能抵消这些方向。无迹对称导数为零又给
\[
 0=\int |\mathrm{sym}\,\nabla\xi-\tfrac14 I\,\operatorname{div}\xi|^2
   =\tfrac12\int|\nabla\xi|^2+\tfrac14\int|\operatorname{div}\xi|^2 .
\]
这是一次分部积分。紧支给 \(\xi=0\)，故 \(c=0\)。于是连续系数下可直接用 [N2](../physical-ward83/NOISE.md)。用差商替换连续导数只在每个固定格步块改变 \(O_\zeta(a^{1-\zeta})\) 的摆幅，因非单位项满足 (L1)–(L2)，单位项归入中心。释放的块可全放在外部观测所不读的过渡带邻域。先在给定其余全部场时用 (A1)，再按所给外部信息平均，即得 (11)。

特别地，两个嵌套截断在一簇观测附近都等于一、在另一簇附近都等于零，且函数不同。在分离相关函数中，两道连续 Ward 壳实现同一个平移。它们的差在原概率上仍满足单个非零测试的小球衰减。此处不可把相同的分离矩阵元等同于同一普通随机变量。也不能据此排除反射 Hilbert 空间中的有界传播或质量隙。
