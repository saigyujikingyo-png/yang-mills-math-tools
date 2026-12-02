# 从完整 Wilson 边界估计第二个物理时间块的双臂损失

在空间边长均为 \(3/(4T_c)\)、时间周期均为 \(3/T_c\) 的两个四维 Wilson 格上，直接切换固定端面桥的平移标签。相对已通过第一步的双臂，第二步再次淘汰的份额，在同一个约 95% 工作事件上，粗格至少 **31.5496%**，细格至少 **1.7605%**。只用晚切口读出的两臂乘积，工作下端分别为 **31.4078%** 和 **1.4816%**。需要的输入是三个正总缝下的桥读数和转移正性。两格第一、第二切口分别在 \(3/(4T_c)\)、\(5/(4T_c)\)，第二切口两侧仍隔着 \(1/(2T_c)\) 的真实中段。[原正递推](mixed_odd_paired_blocks.md) · [物理标定](https://arxiv.org/abs/1612.07347) · [实验设计](paired_survival_orbit_design.md)

| 盒子和裸耦合 | 第一层双臂质量 \(\widetilde H_1/W\) | 第二层加权异号率 \(\bar\pi_1\) 下端 | 第二层相对留存率 \(\widetilde H_2/\widetilde H_1\) |
|---|---:|---:|---:|
| \(3^3\times12,\ \beta=2.299188\) | [0.2500, 0.36645] | 0.21033 | [0.2500, 0.68451] |
| \(6^3\times24,\ \beta=2.510363\) | [0.2500, 0.75381] | 0.011737 | [0.2500, 0.98240] |

表中小数按外向舍入给出。两个 0.25 下端来自逐臂 \(F_{j+1}\ge T^{k_j}F_j/2\)。在这两个盒上，另有依赖短圆纯度和移位配分的更强比较。本表测量了完整端面 Wilson 桥提供的独立约束，有限切换效率也进入界的宽度。[精确数字和全部分层](paired_survival_orbit_data/strata.json) · [同盒短圆比较](paired_survival_matched_bounds.md)

## 真正留存权下的双端界

两臂的初始平移滤子为 \(A_\pm=(I\pm U_x)^2(I\pm U_y)/8\)，保持原始的三个二值标签。令 \(S_b=T^b A_+,\ g_b=T^b A_-/S_b\)，\(b_1,b_2\) 是首个、第二个合并切口。按原正圆 \(\mu\) 固定参考片 \(z\) 与晚端 \(x\)，记 \(e=\mathbb E[g_{b_1}^2\mid x,z]\)，\(y=g_{b_2}^2\)，另一臂加撇。物理正桥使 \(g_{b_2}\) 等于早端预测的条件均值，因此 \(0\le y\le e\le1\)。\(M=\mathbb E_\mu(1+e)(1+e')=4\widetilde H_1/W\)，\(\Gamma_1\) 对 \(\mu\) 的密度为 \((1+e)(1+e')/M\)。该切口的真实异号率满足
\[
 2M\bar\pi_1=\mathbb E_\mu\left[(1+e')\left(1+e-\frac{4y}{1+e}\right)\right]
 \ \ge\ \mathbb E_\mu[(1-y)(1-y')].
\]
括号随 \(e\) 单调增加，在 \(e=y\) 时等于 \((1-y)^2/(1+y)\)。对左右对称的两个表达式作算术几何平均，余下因子是 \(\sqrt{(1+e)(1+e')/[(1+y)(1+y')]}\ge1\)。两个臂长、两端根及中段沿用原圆。早端也给 \(\bar\pi_1\ge\frac12[(1-\mathbb E_\mu ee')/M]^2\)。[早端比较的推导](mixed_paired_mirror_wilson.md)

## 有限次更新在平方界中的方向

在每条真实平衡臂冻结 \(z,x\) 两个完整空间端面。从原始均匀三位标签 \(h\) 出发，均匀提议一个相反奇偶的标签 \(j\)。固定参考片的每个候选平移分别用同一棵空间生成树作规范变换，相应旋转首层时间链接，保持 Haar 测度与作用。取 \(m\) 等份，在两个物理平移端面的作用间线性插值。各中间坐标作一次内部全链接热浴，等概率选择正序或逆序。前者与后者互为伴随，故混合后对该中间作用可逆。

写 \(\ell_0,\ell_1\) 为两端对数权。若第 \(i\) 条插值边开始时的内域为 \(\omega_i\)，整条提议的接受率为
\[
     a=\min\{1,\exp[m^{-1}\textstyle\sum_{i=0}^{m-1}(\ell_1-\ell_0)(\omega_i)]\}.
\]
反向路径按倒序访问同一组中间核。将各自详细平衡式相乘，路径概率的归一化常数相消，得到这个接受因子。端面之间保留原磁项及全部时间链接。每次提议再以二分之一概率保持原状，给定该次路径，输出签的条件均值就等于 \(\eta(h)(1-a)\)。[非平衡路径 Metropolis 校正](https://pmc.ncbi.nlm.nih.gov/articles/PMC3215031/) · [本次作用与扫描实现](paired_survival_orbit.cpp)

从同一个原根独立提议两条路径，记录 \(U=(1-a_1)(1-a_2)\) 及 \(d=1-U\)。设 \(K\) 为上述保律更新，则 \(\mathbb E[U\mid x,z]=\mathbb E[(K\eta)^2\mid x,z]\ge g_b(x,z)^2\)。由此 \(0\le d\le1\)，其条件均值下控真实的 \(1-g_b^2\)。给定完整端点后，原圆左右两臂各自独立，足以相乘相应的总体缺额。这个方向来自正确的平衡外根和有限 \(K\) 的平稳性，内部不需要混合到独立桥。

在每个原根以 \(d_E,d'_E\) 表示早端两臂、\(d_L,d'_L\) 表示晚端两臂的读数。保存三个非负量
\[
  A=d_Ld'_L,\qquad B=2(d_E+d'_E)-d_Ed'_E,\qquad C=d_E+d'_E-d_Ed'_E.
\]
在原正律上，\(\mathbb E A\le\mathbb E(1-y)(1-y')\)，\(M\le4-\mathbb E B\)，且 \(\mathbb E C\le1-\mathbb E ee'\)。由两端质量的 \(1-\widetilde H_2/\widetilde H_1\ge3\bar\pi_1/2\)，相对损失可用下式的较大者下控，
\[
 \frac{3\,\mathbb E A}{4(4-\mathbb E B)},\qquad
 \frac34\left(\frac{\mathbb E C}{4-\mathbb E B}\right)^2.
\]
前者直接使用晚切口两条原臂的同根乘积。后者使用已保留的第一层在同一圆上的两个早端。[正区间与分层优化程序](paired_survival_orbit.py)

## 三种总缝与数值精度

两端先验标签相互独立，两个位于同轴的标签有相同位移时计入各自的重数。在 64 对标签中，普通、轴移、面对角总缝各占 12、32、20 对。给定总缝类别，Wilson 作用配分相同的各方向用方格对称重排到一个规范方向。更新前将整个构型转回标签的原坐标，保证每侧核的生成树与扫描次序独立于另一侧标签。设轴移与对角移配分同普通配分的比值为 \(r_a,r_d\)，正性和酉平移给出 \(0<r_a,r_d\le1\)。原圆中的权重比例为 \(3:8r_a:5r_d\)。逐个线性分式在这两个未知量的正方形顶点达到极值。即使只保留普通总缝的已测缺额而将两类其他缺额都下估为零，粗、细格仍得到 **2.4489% 和 0.2938%** 的第二步损失下端。

每个格距、每个总缝八条独立链，冷热各半。粗格每链 96 根，细格每链 24 根，共 2,880 个全场根。两个切口、两边镜臂、每次两条提议，共 23,040 次分级切换。粗、细格分别作 256、1,024 次插值增量。独立调参种子与这 48 条生产链分开。粗格预热 512 或 1,024 扫，细格 320 或 640 扫，生产根间隔 12 扫。每个坐标取八条整链的均值标准误，再乘 \(t_7(1-0.05/18)\)，对两个格距、三类总缝及三个原坐标共同作下界。18 个坐标中最大冷热差约 2.01 个标准误，前后半段最大差约 1.97 个标准误。工作覆盖依赖外链平衡和 Student 近似。细格较宽的区间也反映弱于粗格的有限路径接受概率。由这两个固定空间和两个块的读数，还不能确定细化、扩盒以及增长块数下的统一下界。[全部原根读数](paired_survival_orbit_data/) · [温标匹配设计](mixed_paired_matched_data/design.md)

独立程序逐个读取归档的接受概率，用标量算术重建全部 18 项并用一维二分优化未知缝权，最终差在 \(4.5\times10^{-16}\) 内。另对 18 状态正转移直接枚举真实两次留存、64 对标签和同一有限切换证书，并对有三种隐状态的非平衡协议穷举反向路径。C++ 几何检查覆盖所有类的绕圈切口与端面、作用插值的单边条件和生成树规范不变性，最大差 \(5.3\times10^{-13}\)。普通缝最先用单缝版本生产，其冻结源码另行保存。三类生产使用相同物理更新，具体重放版本、四个首根及依赖指纹均已归档。[独立复算](paired_survival_orbit_data/independent.json) · [生产来源与重放](paired_survival_orbit_data/provenance.json)

~~~sh
g++ -O3 -march=native -std=c++17 scalar/paired_survival_orbit.cpp -o /tmp/ym-weighted-orbit-strata-20261202
/tmp/ym-weighted-orbit-strata-20261202 check
gzip -dc scalar/paired_survival_orbit_data/ordinary_source.cpp.gz > /tmp/ym-weighted-orbit-frozen-ordinary.cpp
g++ -O3 -march=native -std=c++17 -I scalar /tmp/ym-weighted-orbit-frozen-ordinary.cpp -o /tmp/ym-weighted-orbit-frozen-ordinary-check
python3 -B -m scalar.paired_survival_orbit run
python3 -B -m scalar.paired_survival_orbit analyze
python3 -B -m scalar.paired_survival_orbit combine
python3 -B -m scalar.paired_survival_orbit_check
~~~
