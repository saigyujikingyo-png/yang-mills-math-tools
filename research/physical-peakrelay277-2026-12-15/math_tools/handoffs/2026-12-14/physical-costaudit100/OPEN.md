# 用开段替换补弧，分别保留两盖

沿 [NOTATION](../physical-seam100/NOTATION.md) 及
[SHORT](../physical-seam100/SHORT.md) 两个分支。
令 \(a=1/d_N\) 为格距，\(L=Rd_N,\ \delta=ab\)，
\(\mathcal N=(R/\delta)^3,\ P_b\) 为长圆两张完整原片 \(X,Y\) 的真律。
全程保留原普通 Gauss 迹。以下证明，对任意 \(L'_{JXY}\)，
\(d=D(L'_{XY}\Vert P_b)=O(\mathcal N)\)，
\[
 d+I'(X:Y\mid J)+\eta I'(J:X,Y)
 \ \ge\ (2E_\eta+\eta W_\eta)\mathcal N-o_\eta(\mathcal N),
 \qquad 0\le\eta\le1 .                                          \tag{C7}
\]
系数见 [GAUSSIAN](GAUSSIAN.md)。若 \(b\) 有界，改用同页末尾的格点积分。
给定 \(J\) 后仍允许两端相关。这里无需把原场在指数小事件上的盖片信息视为小量。

## 1　开段的熵延拓

取 [REPEAT §1](../physical-seam100/REPEAT.md) 的原格段长
\(s=2u d_N/d_j\)，复制次数 \(m=L/s\) 为偶数。选两原端在该段内，
短弧占 \(b\) 步，左右各留 \(q_-,q_+\) 步，\(s=q_-+b+q_+\)。
使两张外侧中间层读数及盖、壳和全部读锥都在段内。
两读数向短弧外各移 \(O(w)\) 中间步，保证各自的锥只读本侧外段及本端；
\(j=N\) 时直接读 \(X,Y\)。取段界在共同根格，原端可相对根格错位。
记 \(\mathsf T_s\) 为两端未积分的原路径权，含时间边且按原首根归一，
\(T_s\) 为其两端核，\(K_s=\operatorname{Tr}T_s\)。定义
\[
 g(z)=\sqrt{T_{L-s}(z,z)},\qquad C=\langle g,T_sg\rangle,\qquad
 dR=\frac{g(z_-)g(z_+)}{C}\,d\mathsf T_s .
\]
由对角 Cauchy 与收缩性，\(K_L\le C\le K_{L-s}\)，
\(P_b\le (C/K_L)R_{XY}\)。在 \(L'\) 的 \(X,Y\) 后接 \(R\) 的条件路径，得到段律
\(\sigma\)，不读 \(J\)。于是
\[
 D(\sigma\Vert R)\le d+\log(C/K_L).                              \tag{C8}
\]
重要的是，这时两条外路径在给定 \(X,Y\) 后**精确分别生成**。
例如左侧外端的核为 \(T_{q_-}(X,z)g(z)/(T_{q_-}g)(X)\)，
再按原桥补内部。短弧仍按原桥生成。

对一段上任意连续插入 \(e^f\)，记两端核 \(A_f\)。
按正反交替反射 \(m\) 段，记真圆为 \(P\)。有
\[
 \begin{aligned}
 E_R e^f&=\langle g,A_fg\rangle/C\\
 &\le \frac{K_{L-s}}C\big(\operatorname{Tr}(A_fA_f^*)^{m/2}\big)^{1/m}
 =\frac{K_{L-s}}C K_L^{1/m}
                (E_P e^{\sum_i f_i})^{1/m}.
 \end{aligned}
\]
这里 \(\operatorname{Tr}(A_fA_f^*)^{m/2}\) 表示先取算子幂再取迹。
用 REPEAT (42) 中平均段边缘的熵双对偶及二面体平均，得到
各段转回后边缘恰为 \(\sigma\) 的真圆改权 \(\widehat\nu\)，满足
\[
 \frac{D(\widehat\nu\Vert P)}{m}
 \le d+\log(K_{L-s}/K_L)+m^{-1}\log K_L=d+o(\mathcal N).         \tag{C9}
\]
最后两项在长格步分支由 [CUT (4)](../physical-seam100/CUT.md)
及 \(\log K_{L/2}=O(R^3)\) 控制。在短格步分支用 SHORT 所引
\(K_q\) 上界和迹单调性即可。这个估计也适用于固定有限个平行原圆，
取一次联合插入和张量积路径核，允许段律跨圆任意相关。
此时 (C9) 的 \(d\) 是对原多圆端片积的联合散度，两个热迹余项乘圆数。

## 2　可只用本侧读取的空间坐标

应用 [TILING (40)](../physical-seam100/TILING.md) 及
[REPEAT §§2–4](../physical-seam100/REPEAT.md) 到 (C9)。
只用铺格、成功盒条件高斯及其 (45)，无须其中 (33)、(34) 的收费。
均匀取段后转回初始方向，有如下连接。
给原段加原下推种子，保留两侧核心 \(A,B'\)，壳 \(W\) 和整段原路径。
壳含盖。再按该段及已生成记录的条件律补大盒标签 \(F\)。
段号可独立于全部本段记录和 \(J\) 抽取，各段边缘相同。
给 \(J\) 时所有补充均只经原两端，不直接使用 \(J\)。
成功盒读数给定 \(Z=(W,F,\text{段号})\) 后的条件律满足
\[
 E D(L'_{\rm read|Z}\Vert G_Z)\le d+o(\mathcal N).                \tag{C10}
\]
每侧读数取本侧非树空间坐标。参考保留仿射均值，协方差为 WALL 的两片压缩。
若 (45) 先写在标准坐标，在给 \(Z\) 后逐侧撤销居中与白化即可。
失败大盒所漏的 (C1) 理论和的期望为 \(o(\mathcal N)\)，
因为坏标签计数沿用 REPEAT (44)，且 \(0\le g_\eta\le 2c\)，
\(c(r)=\operatorname{atanh}r\)。同理适用于固定有限个原圆的联合读数。
全段下推种子只在必要锥内同时取值，允许壳读取与端片读取共用种子。

为减少 \(W\) 的条件信息，须把**坐标本身**的依赖分开。
每个内四盒壳树先纳入两观测时刻各自空间皮上的一棵连通树，
两树顶点不交，空间盒边界连通。补成整个厚壳树，再如 REPEAT 延至大盒。
各内点仍从左壁沿第一轴进入。固定一侧时刻，在本时刻的空间皮选一个锚点，
只用该皮树和本时刻的核心边，提取非树边对数，尺度为 \(\sqrt{\beta_j}\)。
相对整树坐标，此时刻所有非树边只差同一正交伴随旋转。
对数图外可任意赋值，实际只在成功盒保留。
故 (C10) 的高斯均值和协方差在每个时刻按此正交矩阵变换，
规范相关系数不变。读数在决定保留哪些盒之前已可逐侧计算。
这个安排允许两侧完全不同的实际标架。

## 3　只把跨过短弧的侧壁离散化

将壳分为 \(W_-,W_+,W_\times\)。两盖及观测时刻的全部空间皮边
放到本侧 \(W_\pm\)，各由相应外段和本侧种子生成。
其余侧壁全可放到 \(W_\times\)。因此在给 \(J\) 或未给 \(J\) 时都可使用
\[
 (A,W_-)\ \longleftarrow\ X\ \longleftrightarrow\ Y
                             \longrightarrow\ (B',W_+)
\]
的两侧独立核。横跨部分没有此要求。
用群距离网将 \(W_\times\) 每边以 \(B^{-2}\) 精度量化，记结果 \(\overline W_\times\)，
取 \(U=(F,\overline W_\times)\)。这里 \(B\) 为所选层参数，\(y=1+\log B\)。
紧矩阵群在此精度下单边只需 \(O(y)\) 自然对数单位。
按 WALL 的盒长，给段号后
\[
 H(U\mid\text{段号})\le O((n/H)^3)+O(V(l+1)T y/h)
                                     =o(\mathcal N).              \tag{C11}
\]
盖片从未逐边量化。令 \(\bar Z=(W_-,W_+,U,\text{段号})\)。

在 \(G_Z\) 的参数公式中将 \(W_\times\) 换成网代表，记为 \(G_{\bar Z}\)。
在实际成功盒上，每个壳树路只含 \(y^{O(1)}\) 个因子，
将任何一条树规边乘积改动至多 \(y^{O(1)}B^{-2}\)。
原树规壳边在单位元小图内，取对数再乘 \(\sqrt{\beta_j}\)
误差至多 \(y^{O(1)}B^{-3/2}\)。两侧伴随旋转的误差也至多
\(y^{O(1)}B^{-2}\)。仿射条件均值对这些实壳源为线性，
其范数、协方差及其逆范数至多 \(y^{O(1)}\)，由 WALL (14) 和树规的精度界。
实际读数和壳值的实坐标范数至多 \(y^{O(1)}M^{1/6}=B^{o(1)}\)；
协方差的行列式与旋转无关。
故在每个实际保留读数上
\[
 \left|\log(G_Z/G_{\bar Z})\right|_{\text{单胞}}\le B^{-3/2+o(1)} .
\]
这里变的是参考密度参数，实际观测坐标保持不动。无须对离散化后的壳重新判成败。
加总并对细条件取混合，由 KL 凸性
\[
 E D(L'_{\rm read|\bar Z}\Vert G_{\bar Z})\le d+o(\mathcal N).    \tag{C12}
\]

给定两侧壳后加有限标号 \(U\)，条件互信息至多增加 (C11)。
给定两侧壳本身的条件互信息由完整两侧互信息支配。
再给 \(\bar Z\) 逐侧变换、删掉失败者，得
\[
 \begin{aligned}
 I'({\rm read}_-:{\rm read}_+\mid J,\bar Z)
      &\le I'(X:Y\mid J)+o(\mathcal N),\\
 I'(J:{\rm read}_-,{\rm read}_+\mid\bar Z)
      &\le I'(J:X,Y).
 \end{aligned}
\]
第二式把 \(\bar Z\) 也加入右侧读数端后用数据处理。
将 (C1) 条件于每个 \(\bar Z\) 应用，参考均值可平移掉，分别白化后模态相关仍为
[MODES (16)](../physical-seam100/MODES.md) 或 SHORT 的相关根。
配合 (C12) 得到 (C7)。这个证明中 \(d\) 的系数恰为一。
原整场在任意改权下的盖片信息本身并无对应改进。

## 4　两种覆盖率的统一上界

令 \(k\) 为允许的乘积混合项数，若
\(\limsup \log k/\mathcal N\le \rho\)，则
\[
 \liminf\frac{-\log O_k(P_b)}{\mathcal N}
 \ \ge\ \liminf\frac{-\log \Lambda_k(P_b)}{\mathcal N}
 \ \ge\ \mathcal E_D(\rho).                                     \tag{C13}
\]
用 (C4)、\(I'(J:X,Y)\le\log k\) 和 (C7) 后取 (C5) 即可。
在 (C4) 可以先忽略 \(d/\mathcal N\) 足够大的候选，
因为目标右侧有固定上界。固定 \(b\) 换为格点积分版本。
\(\rho<c_D\) 时右侧严格正，给出总变差趋一的指数界。
