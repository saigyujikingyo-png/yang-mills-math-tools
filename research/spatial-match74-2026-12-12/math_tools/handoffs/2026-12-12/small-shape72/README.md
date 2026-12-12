# 第 72 轮　非零动量频率和的形状系数

取普通 Wilson 电归一和 [第 71 轮的三维频率](../small-flat71/TRANSFER.md)。固定紧连通简单群与忠实酉表示。\(L_i\ge4\) 为整数格步周期，\(V=\prod_i L_i,\ L=\max_iL_i\)。\(q_i\) 是第 \(i\) 轴每条边的常值对数。输入是 [AXIS (1049)](AXIS.md) 的协变标量迹，其中只扣除普通 \(p=0\) 的整个颜色块。

**单轴结论**见 [AXIS (1050)–(1056)](AXIS.md)。设 \(n=L_i,\ a=n/L_j,\ b=n/L_k\)，则
\[
 \begin{split}
  F_i(q_i)-F(0)&=-C_{\rm Ad}D_i |q_i|^2+O_G(L^3|q_i|^4),
            \qquad \|\operatorname{ad}q_i\|\le 2\pi/n,\\
  D_i/n&=\mathscr D(a,b)-\mathscr K(a,b)/n^2+
                               O((1+a^{-1})(1+b^{-1})/n^4).
 \end{split}
\]
\(C_{\rm Ad}|X|^2=-\operatorname{tr}_{\mathfrak g}(\operatorname{ad}X)^2\)。固定有限比例的主幂为 \(n\)。立方形状 \(\mathscr D(1,1)=0.1505233062938386\ldots\)，给常用 \(SU(2)\) 生成元下的 \(-0.301046612587677\ldots\)。在每一个有限格上，最长轴 \(D_i/n>1/50\)，两横轴均至少为自身两倍时 \(D_i/n<-1/500\)。所以即使只取 \(m,2m,2m\) 也有不同轴上相反的二次项。

## 证明及对照

* [AXIS](AXIS.md) 先在一根轴上乘完有限周期积，将非零横动量全部写成正的双曲函数积分。这个计算与 [同轮协变快模](../small-coulomb72/COVARIANT.md) 各自核对。真实非平坦背景的全部快能不在 (1049) 的定义内。
* [ASPECT (1057)–(1062)](ASPECT.md) 给严格正的 \(\mathscr K>\pi/12\)、形状零点的唯一性和两个极端比例渐近。相等横轴的分界在 \(0.53688964<n/L_j<0.53688967\)。[SIGNS (1063)–(1066)](SIGNS.md) 对所有有限格直接给长轴及两类短轴结论。
* [PERIODIC (1067)–(1072)](PERIODIC.md) 给三轴交换角的整个周期势。扣去零块尖点后在原点邻域有 \(C^4\) 误差 \(O_A(n^{-4})\) 的两项展开，形状在固定比例紧集内一致。
* [MULTI (1073)–(1076)](MULTI.md) 对非交换背景的标量迹分出交错词，其额外对数为 \(C_{\rm Ad}V\log L\sum_{i<j}|[q_i,q_j]|^2/(48\pi^2)\)。真实原磁 Hessian 和商度量会另有贡献，不能据此给真实耦合定号。
* [LUSCHER (1077)–(1083)](LUSCHER.md) 给 [Lüscher 1983 年式 (75a)](https://www.sciencedirect.com/science/article/pii/0550321383904364) 的解析等同，并核对 [van Baal 2000 年式 (11)](https://arxiv.org/pdf/hep-ph/0008206#page=11) 中 \(\gamma_1,\gamma_2,\gamma_3\) 的一圈部分。原文 (4d) 的末位有约 \(1.36\cdot10^{-9}\) 的数值差异，二次系数吻合。
* [CERTIFICATE (1084)–(1085)](CERTIFICATE.md) 用两套独立积分给严格区间。第一套为轴向求和后余下的二维横格和整线积分，第二套直接取三维热核及调和四次矩。

## 来源和复算

十月构造的原定义及固定快照见 [第 68 轮 SOURCE §1](../bulk-eight68/SOURCE.md)。群、Wilson 价格及 Fourier 重数沿用 [TRANSFER](../small-flat71/TRANSFER.md)、[SPECTRAL](../small-flat71/SPECTRAL.md)。外部论文归一及原公式位置见 [LUSCHER](LUSCHER.md)。这组推导只对原格的指定频率和，未宣称已经证明真空谱的次阶展开、物理格长细化的正质量隙或 Lean 形式化。

在本目录运行

    python3 -B certificate.py
    OPENBLAS_NUM_THREADS=1 python3 -B check.py

第一条只需 Python 标准库。第二条需 NumPy，包含第一条全部验证。独立复制时可加 --standalone，跳过邻接目录链接。加 --source-root 与十月提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的源码根，可核三份原文件 SHA-256。

[check.py](check.py) 核对 37 个连续公式号、括号、链接和全部严格区间。另对 24 个有向有限盒比较直接动量和与轴积分，对立方格首个格点修正、四阶系数、交错对数斜率以及两份非交换 \(SU(2)\) 表作浮点核验。非交换测试先保留真正的矩阵指数与本征值，再减两次和四次预测。第一份表的六阶系数较小，较大角上不要求相邻误差恰为四倍，第二份另验缩小步长后的斜率。这些浮点测试仅作有限公式的交叉检查。
