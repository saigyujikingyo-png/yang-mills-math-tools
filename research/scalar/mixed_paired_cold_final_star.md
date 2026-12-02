# 在真实 Wilson 自由端弧上补回第一个基本方环

在 \(12^3\) 周期空间、\(\beta=2.299188\) 的四维 \(SU(2)\) Wilson 格上，把短圆缝的 864 颗同色星全部打开，再补回相距 \((1,1,0)\) 的两颗星。第一颗星的跨缝电边组成树，精确保持纯度 1。第二颗星闭合一个基本方环。直接抽取真实开弧所得这个掩膜的纯度为
\[
 p_{\square}=0.9999968820\pm0.0000094154.
\]
约 95% 的工作区间与 \(p\le1\) 相交后为 **\([0.99997740,1]\)**。在所测格距和体积上，第一颗闭环造成的真实损失落在约 \(2.3\times10^{-5}\) 的分辨范围内。整张完好缝的纯度还取决于其余跨缝电边。[统计总表](mixed_paired_cold_final_star_data/results.json) · [同一几何的无孔普通热纯度测量](mixed_paired_cold_absolute.md) · [森林的 Gauss 投影](mixed_paired_seam_projection.md)

## 弧上采样的概率与补回方向

把每张六步周期圆的所有跨缝电面删除后，所得概率 \(\nu\) 含六张全权空间磁片 \(t=0,\ldots,5\) 及其间五层时间电面。两端的空间链接按完整 Gibbs 权积分，跨缝时间链接全为游离 Haar 变量。十二步圆在相距六步的两道缝全部切开后，所得概率为 \(\nu\otimes\nu\)。记未归一单弧配分为 \(O\)。计算采用 \(\exp(\beta\sum_p\operatorname{Tr}U_p/2)\) 约定，逐面恢复原 \(\exp[-\beta\sum_p(1-\operatorname{Tr}U_p/2)]\) 约定的方法见下文。[公开 Wilson 作用与乘积 Haar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L17-L74)

两颗对角同色星的 12 条空间边组成八条叶边及一条四边环。对给定开弧端面，每条叶端的缝上 Haar 时间链接积分给同一常数 \(z=2I_1(\beta)/\beta\)。将四边环作时间卷积并积分剩余的顶点共轭，得到端面之间的一圈核
\[
 z^{12}K(x,y),\qquad
 K(x,y)=\sum_{j\ge0}r_j^4\chi_j(x)\chi_j(y),\qquad
 r_j=I_{j+1}(\beta)/I_1(\beta).
\]
这里 \(x,y\) 是两个端面同一空间方格的 holonomy 半迹，\(j\) 是二倍自旋，\(\chi_j(x)=U_j(x)\) 为第二类 Chebyshev 多项式。每条环边的归一电卷积在第 \(j\) 个表示的乘子为 \(r_j\)，积分顶点保留环的类函数，因而四条边给幂 4。[单环 Haar 核的独立推导](one_loop_pinned.md)

在一条自由弧上记首末端为 \(X,Y\)，定义
\[
 B_{ij}=r_i^2r_j^2 E_\nu[\chi_i(X)\chi_j(Y)].
\]
普通弧的时间反射给 \(B=B^{\mathsf T}\)。在物理 Gauss 空间，端点积的双线性型由正转移的五次幂与端点磁乘子给出，故 \(B\) 半正定。对 \(\beta>0\) 归一电卷积在有限自旋上严格正，物理转移无核。常函数与基本角色线性独立，故其二阶主子式严格大于零。这也给出有限盒的 \(p_{\square}<1\)，其与 1 的距离须另行估计。[Lüscher 的 Wilson 转移正性原文](https://bib-pubdb1.desy.de/record/396349)

单短圆补回两星的比是 \(Z_6^{\square}/O=z^{12}E_\nu K(X,Y)=z^{12}\operatorname{Tr}B\)。长圆用两条独立弧，将首、末端交叉配对，
\[
 \frac{Z_{12}^{\square,\square}}{O^2}
 =z^{24}E_{\nu\otimes\nu}[K(Y_1,X_2)K(Y_2,X_1)]
 =z^{24}\operatorname{Tr}B^2,\qquad
 p_{\square}=\frac{\operatorname{Tr}B^2}{(\operatorname{Tr}B)^2}.
\]
这些期望全在已切开的弧上直接估计。在已经补回面的 Gibbs 律中求删除权，得到的才是反方向的配分比。一般 \(E_\nu(1/K)\ne1/E_\nu K\)。

## 实测配分、误差与对照

| 除去共同 Haar 因子后的量 | 估计 | 工作标准误 |
|:---|---:|---:|
| 一短圆 \(\operatorname{Tr}B\) | 1.0657666802 | 0.0000185819 |
| 两短圆 \((\operatorname{Tr}B)^2\) | 1.1358586163 | 0.0000396080 |
| 一长圆 \(\operatorname{Tr}B^2\) | 1.1358550748 | 0.0000365519 |
| 两短减一长 | 0.0000035416 | 0.0000106946 |
| 纯度损失 \(1-p_{\square}\) | 0.0000031180 | 0.0000094154 |
| \(\log p_{\square}\) | −0.0000031180 | 0.0000094154 |

在本裸耦合处 \(z=1.8234642402\)。参照已保留一颗森林星的几何，补第二颗星时，短圆配分乘数为 \(z^6\operatorname{Tr}B=39.1783\)，长圆两道切口共同的乘数为 \(z^{12}\operatorname{Tr}B^2=1534.935\)。按逐面亏量的 Wilson 作用，单缝每补六面再乘 \(e^{-6\beta}\)，上述量分别变为 \(3.99851\times10^{-5}\)、\(1.59880\times10^{-9}\)。两种约定给同一纯度。若从全切开而非森林出发，单短圆有十二张补面，长圆有二十四张。

预定取 24 条独立自由弧链。前 12 条预热 256 遍、后 12 条预热 512 遍，每批冷热各半。每链 192 个正式读数，间隔四遍完整热浴。每次保留全部 5184 个空间基本面的首末角色外积在空间的平均，总共 23,887,872 个配对读数。各空间平移、立方取向和链内时间片共享涨落。每条链矩阵先作时间反射对称化，两份独立弧的乘积只用不同链配对。独立平移两份开弧，允许两矩阵各自使用完整的空间平均；长短相减时沿用同一链估计。数值上以 \(2\sum_{i<j}(B_{ii}B_{jj}-B_{ij}^2)\) 计算未归一损失，再与逐项计算的 \((\operatorname{Tr}B)^2-\operatorname{Tr}B^2\) 对照。[冻结的测量和误差口径](mixed_paired_cold_final_star_data/design.md)

主标准误取整链删一和逐条链删一个 48 读数时块所得两者中较大者。对 \(1-p_{\square}\) 二者分别为 \(7.77,9.42\) 个 \(10^{-6}\)。乘 \(t_{23}\) 后原始有符号工作区间为 \([-16.36,22.60]\times10^{-6}\)。保留负的样本估计可避免接近物理边界时人为上推损失。各子样本中，两个预热批依次给 \((5.29\pm15.06),(0.94\pm11.31)\times10^{-6}\)，冷、热起点各给 \((13.83\pm12.47),(-7.59\pm14.11)\times10^{-6}\)。生产前、后半为 \((18.53\pm14.13),(-12.30\pm13.02)\times10^{-6}\)。这些有限链区间没有经过覆盖率认证。

只保留 \(j=0,1\) 并重新归一，损失为 \((2.94\pm9.13)\times10^{-6}\)，更高角色对这一估计的配对改变量为 \((0.177\pm0.408)\times10^{-6}\)。两端未加缝权的基本角色协方差为 \(0.000032\pm0.000098\)，端面平均空间基本面半迹为 \(0.5569192\pm0.0000719\)。实际分辨力来自用同一批开弧同时测量长短两种场连接。单独给表中长短配分相减按独立误差相加会失去这一精度。

## 截断与几何核验

正式结果保留 \(j\le5\)。代码以有理数正项级数界定 \(I_7(\beta)/I_1(\beta)\)，再用 \(I_{\ell+1}(\beta)/I_\ell(\beta)\le\beta/[2(\ell+1)]\) 对余项求和。得到
\[
 \epsilon=\sum_{j\ge6}(j+1)^2r_j^4<3.755\times 10^{-13}.
\]
由于 \(|\chi_j|\le j+1\)，正矩阵遗漏的对角迹 \(c\le\epsilon\)。写断前主块迹为 \(b\)，整个矩阵迹 \(b+c\ge B_{00}=1\)。正性给非对角块的 Hilbert–Schmidt 范数平方至多 \(bc\)。令 \(\eta=c/(b+c)\)，完整纯度介于 \((1-\eta)^2p_5\) 与 \((1-\eta)^2p_5+2\eta-\eta^2\) 之间，因此确定的纯度截断误差小于 \(2\epsilon<7.51\times10^{-13}\)。

数值另由一次类角电核 \(z^{-1}e^{\beta xy}\sinh(q)/q\) 复合四次作交叉检查，其中 \(q=\beta\sqrt{1-x^2}\sqrt{1-y^2}\)。用 42 点 Chebyshev 第二类求积对独立的 Haar 中间角积分，在预设六个端点角的 36 个配对上与截断角色和最大相差 \(3.77\times10^{-13}\)。实际开弧有 39,744 条动态链接和 57,024 张面。逐条链接更换的作用有限差与 staple 预言最大相差 \(2.67\times10^{-15}\)，逐面及端点读数的规范变换误差小于 \(1.12\times10^{-15}\)。[采样程序](mixed_paired_cold_final_star.cpp) · [高精度尾界及统计](mixed_paired_cold_final_star.py) · [原始数据指纹](mixed_paired_cold_final_star_data/sha256.json)

从仓库根目录复算可执行

```bash
g++ -O3 -march=native -std=c++17 scalar/mixed_paired_cold_final_star.cpp -o /tmp/ym_cold_final_star
/tmp/ym_cold_final_star check
OPENBLAS_NUM_THREADS=1 python3 scalar/mixed_paired_cold_final_star.py
```

从随机种子完整重放使用新的输出目录。六个单线程进程在本次运行中用时 24.1 秒。

```bash
export YM_COLD_FINAL_STAR_DIR=/tmp/ym_cold_final_star_replay
python3 scalar/mixed_paired_cold_final_star_run.py /tmp/ym_cold_final_star --workers 6
OPENBLAS_NUM_THREADS=1 python3 scalar/mixed_paired_cold_final_star.py
```
