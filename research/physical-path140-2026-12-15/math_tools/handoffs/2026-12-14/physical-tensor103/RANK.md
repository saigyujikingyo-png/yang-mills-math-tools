# 每层的张量秩必须有多大

此处只讨论 [ANGLE (8)](ANGLE.md) 的**校正向量**，不把输入尺寸等同于热迹。先按 [CUT](CUT.md) 合报两缝全部坐标。这个顺序使 \(G_s=\sqrt s W+N\) 的整组导数有同一时钟。下端允许两份圆各用最优预测，因而是对共用预测证书的必要条件。

## 1　允许观测后自选子空间

固定一只 \(2b\) 圆和一批原边 \(H\)。将 \(\mathcal D v=L_H+L_{\rm out}\) 按**被微分的边**是否属于 \(H\) 拆开，系数都可读全场。设给 \(s,G_s\) 后，所有 \(L_H\) 的值在同一个输出子空间内，其正交投影为 \(P_s(G_s)\)，维数 \(k_s(G_s)\)。例如把这部分张量的输出坐标和其余指标展平，秩给一个许可维数。还允许更强的形式
\[
        L_H=\sum_{i=1}^{k_s(G_s)}
               u_i(s,G_s)\,v_i(s,G_s,X).
\]
\(u_i\) 是向量，\(v_i\) 是标量；\(u_i\) 不能读未在报告中出现的原变量。令 \(\Lambda=\log(1+\beta)\)，\(m\) 为报告实坐标数，可取 \(m=12d_\rho^2 V\)，基本 \(SU(2)\) 可取 \(24V\)。写
\[
 \mathcal E=\|W-E[W\mid G_s]+\mathcal D v\|_b^2,\qquad
 \mathcal K=\int_0^\beta E k_s(G_s)\frac{ds}{1+s}.
\]
有**自选子空间的必要条件**
\[
 \boxed{\quad
 2 I(H;G_\beta)\le \mathcal E+
       \sqrt{\{24 V+(24V+m)\Lambda\}\mathcal K}.
 \quad}                                                         \tag{22}
\]
在此和下一节，\(v\) 也可以用任何满足对应条件居中恒等式的零均值修正。若每步把新的自由标签交给 \(u_i\) 读取，就离开此结论的范围。

**证明。** 给 \(G_s,H\) 后，\(E[L_{\rm out}\mid G_s,H]=0\)。置
\[
 f_s=E[W\mid G_s,H]-E[W\mid G_s],\quad
 \Sigma_s=E[f_s f_s^T\mid G_s],\quad
 C_s=\operatorname{Cov}(W\mid G_s).
\]
则
\[
 \mathcal E\ge \int_0^\beta E|(I-P_s)f_s|^2ds
   = 2I(H;G_\beta)-\int_0^\beta E\operatorname{tr}(P_s\Sigma_s)\,ds .
\]
先取条件均值再投影即可，等式由 (18) 的单阶段形式。\(0\preceq\Sigma_s\preceq C_s\)，末项至多
\[
        \sqrt{\mathcal K\int_0^\beta
                         (1+s)E\operatorname{tr}C_s^2\,ds}.
\]
为验后一积分，取 [CUT §2](CUT.md) 的等价路径表示。对 \(m_s=E[W\mid G_s]\)，将分子分母的指数微分合并，得
\[
 dm_s=C_s(dY-m_s ds),\qquad
 -\frac{d}{ds}e(s)=E\operatorname{tr} C_s^2,\qquad
 e(s)=E|W-m_s|^2.
\]
因为 \(dY-m_s ds\) 在观测滤过内是鞅微分且二次变差为单位阵乘 \(ds\)，对 \(E|m_s|^2\) 用 Itô 公式即得。零估计和 \(G_s/\sqrt s\) 给
\(e(s)\le\min(24V,m/s)\le(24V+m)/(1+s)\)。对加权导数积分，丢掉非正末端即为 (22)。若把 \(e(s)\) 只按 \(24V\) 上控，得到的秩下端会多损失一个裸参数因子。

## 2　子空间事先固定时，整个空间平移群都收费

取 \(H\) 为某一张完整空间片。若 \(P_s\) 只按 \(s\) 选，\(k_s\le k\)，则
\[
      \boxed{\qquad
      \mathcal E\ \ge\
            2(1-k/(\kappa V))_+\,I(H;G_\beta),\qquad
       \kappa=1,\ \text{基本 }SU(2)\text{ 可取 }4 .
       \qquad}                                                   \tag{23}
\]
这是另一条下端，不要求优化子空间具有平移对称。

事实上，\(E[f_s f_s^T]\) 由两条缝上独立的顶点规变保持不变。定规后的每条缝两端用相同顶点规变，未钉时间边一起规变；报告噪声作同样的等距变换。\(H\) 是整片，条件期望等变。两缝不同，或同缝上两根不同正边，总有一个只碰其中一根的顶点。在该点平均，另一根不变，这一根的非常量部分被杀掉。原表示含平凡直和项时，先作正交分解，群元在该项恒定，交叉块恒零，故 \(f_s\) 在这些块本来就是零。空间周期至少四步排除了同一对顶点间的两根不同正边。于是协方差按每一条缝、每一根空间正边分块。空间平移使同方向的每块有 \(V\) 个等谱副本。四元数基本表示下，单边的两端可独立左、右乘单位四元数，在实单位球面上传递，故每块还是四维标量阵。最大本征值至多总迹除以 \(\kappa V\)。代入第 1 节的投影式即得。

对**任何一张**原空间片 \(H\)，都有
\[
                    I(H;G_\beta)\ge S(2b).                        \tag{24}
\]
只留第一条高斯缝 \(A\) 即够。令 \(\widetilde T=T/\|T\|\)，\(\widetilde R=R/\sqrt{\|T\|}\)，两弧为
\(U=\widetilde T^j\widetilde R,\ V'=\widetilde T^{2b-1-j}\widetilde R\)。二者算子范数都不超过一。联合密度为 \(UV'e^{-S(2b)}\)，乘法逐点。记两边缘为 \(p,q\)。用与质量至多一的 \(\sqrt{pq}U\) 的相对熵得
\(E\log(V'/\sqrt{pq})\ge S(2b)\)，互换再做一次，相加得 (24)。当 \(H\) 紧贴标记时，同片定规后的原边在报告中有共同规框，联合律未必就是独立规框平均后的点态核。此时先对 \(H\) 另作独立 Haar 规变，互信息只减，得到上述核乘积。一般也可一开始就这样做。因而 (23) 在远处的零能重数也收费。

## 3　接回原四维磁面

取第一条缝跨 \(X_0,X_1\)，另一条在对径处。\(H=X_r\)，\(1\le r<b\)，\(c=\lfloor b/2\rfloor\)，\(b\ge4\)。按 [COLLAR (19)](COLLAR.md) 的 \(d=1\)，有
\[
 I(H;G_\beta)\ge I(X_0;X_r)_{\rm orig}
           -\frac{2}{b-c}[S(c)-S(2b)] .                          \tag{25}
\]
严格说左边 \(H\) 在电缝定规以后读取。右边可先将每张片投到其规变轨道。原联合密度逐片规变不变，给轨道后两侧可独立用 Haar 补齐，所以互信息不变。给两个高斯中点 \(A,B\) 后 \(X_0\) 与 \(X_r\) 位于不同开弧，条件独立。因此 \(I(X_0;X_r\mid A)\le I(X_0;B\mid A)\)，后者由 (19) 上控。再用链式法则及数据处理即得 (25)。也可以只在右侧保留磁面测试的数据，而无须读完整规变轨道。

以下用独立分析稿 [MAGNETIC (M1)–(M4)](../../../../research/thermal-tensor-2026-12-13/magnetic/MAGNETIC.md) 与 [INFORMATION (I2)](../../../../research/thermal-tensor-2026-12-13/magnetic/INFORMATION.md) 的纸面下端，几何为同一普通偶格长方体。取任意固定 \(0<\epsilon<1/8\) 和
\(1\le r\le\beta^{1/8-\epsilon}\)，按固定物理盒先加细。该稿的 \(t=\lceil\beta^{\epsilon/4}\rceil\) 给 \(r^4 t^{11}=o(\sqrt\beta)\)，周期远大于 \(rt\)。有
\[
          I(X_0;X_r)_{\rm orig}\ge c_\epsilon V/r^3 .
\]
这是两片实际磁面上的结论。固定物理盒的热迹紧形状输入使 (25) 末项趋零。若另有[第 98 轮 LIMIT (33)](../../2026-12-13/physical-source98/LIMIT.md)的全套尺寸和上游前提，\(r\to\infty,\ r^{20}\log^9(2+\beta)=o(\beta)\)，右端的常数还可换为 \(\dim G\,\pi^2/720-o(1)\)。这些 \(r\) 是格步，不能外推到固定物理宽度。

要使 (15) 的上端小于一，必须有每只圆 \(\mathcal E=O(1)\)。这一点对任意 \(M\) 都成立，因为 (8) 的隐藏最优费用不依赖共同预测，(15) 中它的系数为 \(\sinh M/(2\pi P_M)\)，由 \(P_M\le Q_M\le(2/\pi)\sinh M\) 得统一正下端。在上述每张近片，(22)–(25) 因而要求
\[
 \begin{array}{ll}
   \text{事前固定的输出空间}& k\ge \kappa V-O_\epsilon(r^3),\\
   \text{可看全部报告的输出空间}&
     \displaystyle \frac1{\Lambda}\int_0^\beta
            E k_s(G_s)\frac{ds}{1+s}
               \ \ge\ c'_\epsilon\frac{V}{r^6\Lambda^2}.
 \end{array}                                                     \tag{26}
\]
对第二行使用 \(\beta\) 充分大。第一行亦适用于给定 \(s\) 独立于报告抽取子空间并用相同维数上端的情形。

还有一个不依赖秩分解的限制。若只允许在 \(X_r\) 中预定的 \(m_r\) 根边上微分，其余空间边作为 \(H'\) 冻结，\(m_r=o(V/r^3)\)，则取 [MAGNETIC](../../../../research/thermal-tensor-2026-12-13/magnetic/MAGNETIC.md) 的固定 \(\epsilon_0<1/8\)。每根边最多碰 \(C_{\epsilon_0}r^3\) 个测试位置，故 \(H'\) 仍保留 \(V-o(V)\) 个完好测试。只数完好处差距不超过 \(\tau\) 的位置是否超过 \(V/2\)，原配对下失败概率和独立配对下成功概率均至多 \(e^{-c V/r^3}\)。二元相对熵给 \(I(X_0;H')\ge c' V/r^3\)。沿 (25) 同一证明，\(I(H';G_\beta)\ge c'' V/r^3\)，而给 \(H'\) 后没有跨入 \(H'\) 的校正，(22) 中 \(k=0\)。这排除了只靠这样稀疏的微分边集通过 (15)。

**读法限制。** (26) 指从这一层微分产生的整个输出向量的秩。若同一局部公式平移到 \(V\) 个位置，各位置各有输出，这种共享参数本身就可产生 \(V\) 维，并未被排除。若把自由的原场数据放在输出侧，使 \(u_i\) 可以读取 \(H\) 或其他未报告真边，(22) 的投影不再合法。没有据此断言普遍的运算量或任意张量网络的宽度下端。

独立分析稿在 [55f89ae 的磁面卷](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic) 有固定版本，版本号取自工作区该卷的 RECEIPT。
