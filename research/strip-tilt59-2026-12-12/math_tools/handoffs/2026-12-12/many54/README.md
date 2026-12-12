# 随盒长增长的多位置 Gram 估计

在[十月固定版本][oct]的原 Wilson 律上，任取 \(1\le k\le R/1024\) 的二幂。在 \(k\) 个区域里各选一个位置，每个位置均在三维网格上取值。记单个网格点数为 \(M\)。本稿证明如下两个可以同时使用的不等式。若一份有界探针的反射读数 \(Q_s(Y)\ge q>0\)，则存在一张至少含 \(M^k/2\) 列的子表 \(\mathcal S\)，使
\[
 \frac1{M^k}\sum_{\mathbf x\in\mathcal S}Q_s(B_{\mathbf x})\ge q^k/2,\qquad
 \max_{\mathbf x\in\mathcal S}\frac1{M^k}
        \sum_{\mathbf y\in\mathcal S}|G_{\mathbf x\mathbf y}|
          \le \left(\frac{8192(2/q)^{1/3}k}{R}\right)^{3k}.             \tag{1}
\]
\(G\) 可取普通 Gram，或原时间圆上的任意一张固定反射 Gram。第二项若除以 \(N=|\mathcal S|\)，把 \(2/q\) 换成 \(4/q\) 即可。第一项改除以 \(N\) 时下界不减。常数均与截止、\(R,k\) 无关。结论可接[热迹及质量下界](../thermal-entropy/ENTROPY.md)的 (4)。本文不假设较短时间圆上的热迹界，也不证明该热迹的动力学上界。

## 1　探针和独立位置

用 \(a_0=1\) 的物理单位。原边长 \(R\in4\mathbb N\)，\(D=a^{-1}\in\mathbb N\)，细边格数 \(L=RD\)。这是[原日程][scale]的整除性质。取固定 \(h=a_J\le1/24\)，只需 \(a\) 已细到能精确对齐 \(h\)。取一个有界 Borel 规范不变函数 \(U\)，\(|U|\le1\)，读取的链接及端点在时间 \(0<u<w\) 和空间各轴 \((-1/4,1/4)\) 内。取
\[
 Y=\prod_{\alpha=1}^3\left(\frac{1-\tau_{h e_\alpha}}2\right)^6 U,\qquad
 Q_v(F,F')= E[(\Theta_t F)\,\tau_v F'],\qquad Q_v(F)=Q_v(F,F).
\]
\(w=2\) 可用，\(v\ge0\) 是对齐格步且 \(2w+v<R\)。\(\Theta_t\) 含复共轭。\(Y\) 的空间各轴半宽至多 \(1/2\)，且 \(|Y|\le1\)。六阶一直固定。\(U\) 可随 \(R,a\) 变化。可用[有界代理](../uv53/README.md)的时间差及微小时移组合，在空间做差前统一除以固定上端。平移和镜像都按[原配置][move]操作。

置
\[
 m=\lfloor R/(128k)\rfloor,\quad n=\lfloor R/128\rfloor,\quad
 W=8m,\quad M=mn^2 .
\]
初始网格为 \(8\{0,\ldots,m-1\}\times(8\{0,\ldots,n-1\})^2\)。其第一轴放在区间 \([0,W]\)。从
\[
 D_1=M^{-1}\sum_{x}(\Theta_tY_x)\tau_sY_x,\qquad
 D_{2r}=(\Theta_{1,r}D_r)D_r
\]
开始，沿第一轴把站点反射面放在当前区间右端外 \(W\)。区间长从 \(W\) 递推为 \(W_{2r}=2W_r+2W\)，即 \(W_r=(3r-2)W\)。任两区间副本的第一轴距离至少 \(2W\)，总跨度小于 \(3R/16\)。加上场支架的余量后仍可用每次反射的同一半圆。镜面均在整物理格点，反射后锚点仍在 \(8\mathbb Z\) 上。没有用 \(2k\mid L\)。

由[原律反射正性][rp]对 \(1,D_r\) 用 Cauchy–Schwarz，得 \(E D_{2r}\ge|E D_r|^2\)。时空反射对易。令 \(B_{\mathbf x}\) 为各区间里放 \(Y_x\) 或规定的镜像后的乘积，\(\mathcal I\) 为完整选择表。展开每次乘积时两个平均分别取遍，故
\[
  |\mathcal I|=M^k,\qquad
  M^{-k}\sum_{\mathbf x\in\mathcal I}Q_s(B_{\mathbf x})
              =E D_k\ge Q_s(Y)^k\ge q^k .                            \tag{2}
\]
独立性只指表上各位置的均匀抽取。下文对
\(G_{\mathbf x\mathbf y}=E[\overline B_{\mathbf x}B_{\mathbf y}]\)
或 \(G_{\mathbf x\mathbf y}=Q_v(B_{\mathbf x},B_{\mathbf y})\)
给出同样的逐项上界。

## 2　完整圆上的复平移估计

沿任一选定的空间轴作转移。记 \(\mathsf T\) 为按最大特征值归一的原转移，\(Z_R=\operatorname{Tr}\mathsf T^L\)。它在整个切片 Haar 空间上自伴非负，有连续非负核。这里直接用[原作用][law]和[固定表示的面价][price]。未作规范平均的单边时间核为
\[
 e^{-\beta}\exp\!\left(\frac{\beta}{d}
       \operatorname{ReTr}[\rho(x)\rho(y)^*]\right)
\]
其中 \(d\) 是表示维数。内层实迹为实化矩阵向量的 Gram 核，按指数级数和张量幂即得正定。各边核相乘后与切片规范变换对易。积分时间链接给规范投影，再将空间面权平方根乘在两侧，保持非负性。紧切片上的连续核为 Hilbert–Schmidt 核，所用整幂迹均有限。这个转移描述对四个方向都适用。

对于长恰为 \(2D\) 个格步的轴向带，把模长至多一的插入写成带核 \(A\)，两端空间面各用半权。逐路径积分得
\[
     |A(x,y)|\le\mathsf T^{2D}(x,y).
\]
关键是选择 **\(p=R/2\)**。它是偶整数，且 \(p(2D)=L\)。用带核及其伴随交替绕圆积分，
\[
     \|A\|_p^p=\operatorname{Tr}(A^*A)^{p/2}
                     \le \operatorname{Tr}\mathsf T^{L}=Z_R.          \tag{3}
\]
这里只对真格步的路径积分核用绝对值。带内可以同时含任意多份模长至多一的读数，允许它们支架重合，也允许包含轴向链接。若 \(z\) 为复物理长度、\(0<\operatorname{Re}z<R\)，正谱演算给
\[
    \|\mathsf T^{Dz}\|_{R/\operatorname{Re}z}
                        =Z_R^{\operatorname{Re}z/R}.
\]
在零特征空间上置零。不需要分数幂核保持逐点非负。

沿所选轴，把全部 \(2k\) 个锚点的不同投影位置按圆周次序记为 \(b_j\)。记相邻位置的正向距离为 \(d_j\)，包括绕圆的最后一段。所有 \(d_j\ge8\)。每个位置用中心在 \(b_j\)、物理宽为 2 的一条带，合并该处的全部因子。若仅有一个因子，暂去掉该因子在本轴的六阶差，其余轴的差均保留。记这些单占位置的集合为 \(J_1\)。每个带内函数的模仍至多一。令
\[
 z_j=0\ (j\notin J_1),\qquad
 g_j=d_j-2+z_{j+1}-z_j,\qquad
 \mathcal F(z)=Z_R^{-1}\operatorname{Tr}\prod_j
                         (A_j\mathsf T^{Dg_j}).                        \tag{4}
\]
指标按周期处理。若 \(z_j\) 是允许的实格步，(4) 正是把各单占带分别平移 \(z_j\) 以后的原矩。带核自身不变，改变的是两侧空弧。在全部 \(\operatorname{Re}g_j>0\) 的区域，(3) 与 [Schatten 范数的 Hölder 不等式](https://repo-archives.ihes.fr/FONDS_IHES/I_Prepublications/CONNES/1976-1984/M_82_53/M_82_53_web.pdf#page=11) 给
\[
      |\mathcal F(z)|\le1,\qquad
      \sum_j\left(\frac1p+\frac{\operatorname{Re}g_j}R\right)=1 .    \tag{5}
\]
全纯性可直接在谱上截掉小特征值。每个复幂在实部有正下界时按算子范数局部一致收敛。至少两条带时，固定的两个 Hilbert–Schmidt 带核保证乘积的迹局部一致收敛。只有一条带时没有单占位置，可直接用有界性。

在任一单占位置取 \(\delta_j=\min(d_{j-1},d_j)\)。实际六阶差的步长为 \(h\) 或 \(-h\)。以各自差分线段上的任意实点 \(u_j\) 为心，取闭复盘半径 \(\delta_j/4\)。因 \(|u_j|\le6h\le1/4\)，在整个乘积盘内
\[
      \operatorname{Re}g_j\ge d_j-2-1/2-d_j/2\ge3/2.
\]
每份归一六阶差是六阶导数在六个步长区间上的积分乘 \(2^{-6}\)，可先取绝对值处理方向。逐变量 Cauchy 估计和 (5) 给每个单占位置的因子
\[
       6!\,(2h/\delta_j)^6\le(1+\delta_j)^{-6}.
\]
这一步同时处理所有单占位置，混合导数只付 \((6!)^{|J_1|}\)。没有把能量基矩阵元逐项取绝对值。

对于按标签保留重数的第 \(i\) 个锚点，令 \(\delta_{\alpha i}\) 为其第 \(\alpha\) 轴坐标至另一个标签最近的圆周距离。同坐标重合时它为零。对于每个轴上面得到 \(|G|\le\prod_{i=1}^{2k}(1+\delta_{\alpha i})^{-6}\)，取三项几何平均即
\[
   \boxed{\quad |G_{\mathbf x\mathbf y}|\le
       \prod_{\alpha=1}^3\prod_{i=1}^{2k}(1+\delta_{\alpha i})^{-2} .\quad}  \tag{6}
\]
特别地，若只有第一轴位置变化，单用该轴已经得到
\(\prod_{i=1}^k(1+|x_{1i}-y_{1i}|)^{-12}\)。

## 3　完整表上的平均和删行

先在 \(\mathcal I^2\) 上独立均匀抽两列。式 (6) 右端按坐标分解。第一轴每个位置最近的另一个标签必在本区间，因此该轴的平均至多是
\[
 \left(\frac1{m^2}\sum_{x,y=0}^{m-1}
                       (1+8|x-y|)^{-4}\right)^k\le (3/m)^k .
\]
横向每轴有 \(2k\) 个独立均匀位置，网格大小为 \(n\ge k\)。把它们排成
\(0\le t_1\le\cdots\le t_{2k}<n\)，乘上至多 \((2k)!\) 种标签次序。该轴跨度小于 \(R/2\)，故最近邻都是线段上的相邻位置。令
\[
       u_i=(1+8(t_{i+1}-t_i))^{-2},\quad u_0=u_{2k}=0.
\]
每位的因子为 \(\max(u_{i-1},u_i)\)，上界为两者之和。展开至多 \(4^k\) 项，每项由每位选左缝或右缝得到。一条缝至多被两端选中，故每个非零项至少选到 \(k\) 条不同的缝。每项只保留其中任意 \(k\) 条各一次，余因子由一控制。

保留的 \(k\) 条边在 \(2k\) 个顶点的路径上组成 \(k\) 个连通分量，包括孤立顶点。每个分量的最左坐标按分量次序弱递增，合计至多 \(\binom{n+k-1}{k}\) 种选择。给定它们，放宽余下间距的取值范围至任意非负整数，每条保留缝至多给 \(\sum_{j\ge0}(1+8j)^{-2}\le2\)。这同时处理了相同坐标的大量重复。横向单轴平均因此至多
\[
      \frac{(2k)!\,4^k\,2^k}{n^{2k}}\binom{n+k-1}{k}
                          \le (32k/n)^k .                            \tag{7}
\]
最后用 \((2k)!/k!\le(2k)^k,\ n+k-1\le2n\)。由 \(m\ge R/(256k),\ n\ge R/256\)，有
\[
 \frac1{M^{2k}}\sum_{\mathbf x,\mathbf y\in\mathcal I}
      |G_{\mathbf x\mathbf y}|
        \le(3/m)^k(32k/n)^{2k}
        \le (8192k/R)^{3k}=:H_k .                                  \tag{8}
\]

对式 (6) 右端的实数矩阵删行。若一行除以 \(M^k\) 后的行和超过 \((2/q)^k H_k\)，同时删去对应行、列。由 (8) 删去比例至多 \((q/2)^k\le1/2\)。用同一张子表可同时控制普通 Gram 和所有允许的反射 Gram。每个 \(Q_s(B_{\mathbf x})\in[0,1]\)，所以 (2) 至多损失 \((q/2)^k\)，得到 (1)。对于 \(k=1\)，各轴的对应标签就是最近邻，固定一行直接在三个网格上求和便得 \((3/m)(3/n)^2\)，可以保留完整表。

反射 Gram 可直接用于计数。令 \(C_B\) 为时间带长 \(w\) 的插入核，方向取 \(Q_v(B,B')=Z_R^{-1}\operatorname{Tr}(\mathsf T^{D(R-2w-v)} C_B^*\mathsf T^{Dv} C_{B'})\)。令
\[
 V_{\mathbf x}= Z_R^{-1/2}\mathsf T^{Dv/2}C_{B_{\mathbf x}}
                             \mathsf T^{D(R-2w-v)/2}.
\]
于是 \(\langle V_{\mathbf x},V_{\mathbf y}\rangle_{\rm HS}=Q_v(B_{\mathbf x},B_{\mathbf y})\)，\(v=0\) 时左幂取恒等。由绝对行和与算子范数的关系，对任一 Hilbert–Schmidt 单位向量 \(F\) 都有
\[
 \frac1{|\mathcal S|}\sum_{\mathbf x\in\mathcal S}
    |\langle F,V_{\mathbf x}\rangle_{\rm HS}|^2
       \le \frac{\|G|_{\mathcal S}\|_{\rm op}}{|\mathcal S|}
       \le (8192(4/q)^{1/3} k/R)^{3k}.                             \tag{9}
\]
只要求 \(F\) 固定后对列求和。矩阵单位和任意其余的单位向量都满足此式。若想保留 \(M^k\) 作分母，可将删去的列补零。

## 4　计数边界与复算

**为什么不直接按三维位置逐对收费。** 每个横轴所见的最近邻可能属于别的盒。考察三个互相独立的 Rademacher 序列 \(A_i,B_j,C_r\)，令空间读数为 \(A_iB_jC_r\)。沿任一轴视为刷新该序列、另两序列保持的平稳链，轴向转移为条件期望投影，具有反射正性。在每轴作任意固定阶差后，场仍为三个单轴函数的乘积。若每轴有 \(n\) 个可取位置，任意 \(k\) 份乘积只由三个位置多重集决定。全部列的秩至多
\[
      \binom{n+k-1}{k}^3\le(2e n/k)^{3k}\qquad(k\le n).
\]
尤其可以任意置换第二轴标签而不改变乘积。这说明对于仅使用有界性和逐轴反射的证明，式 (8) 中 \(k^{3k}\) 这一数量级有实质来源。该模型没有十月原作用及其洛伦兹协变极限，不能据此给 Wilson 理论设上限。

**复算。** 在项目根运行
`python3 -B math_tools/handoffs/2026-12-12/many54/check.py`。只用 Python 标准库，不写文件。核验带核偶 Schatten 幂、按整格平移的多带迹、反射与普通 Gram 的不同归一、重复坐标计数、删行、双幂摆放及上述置换反例。另加 `--source-root /path/to/OpenAI-YM-20261028` 可核验本稿所引源码的完整文件 SHA-256。有限实例均不代替 (3)–(9) 的一般证明。本文是独立纸面推导，尚未在 Lean 中形式化。

[oct]: https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464
[scale]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L25-L117
[law]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L32-L102
[price]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L108-L119
[rp]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Certificate.lean#L13-L24
[move]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L70-L108
