# 双对称投影消去立即往返

取 \(4^3\) 空间上的基本表示 \(SU(2)\) Wilson 真转移，\(\beta\ge0\)。从 [第 64 轮 (32)](../spatial-record64/GRAPH.md) 的电核和磁测度 \(\pi\) 开始。这里从头按两维复基本表示写边指标。对非负整数 \(j\) 记
\[
 b_j=\frac{I_{j+1}(\beta)}{I_1(\beta)},\qquad t=b_1,\qquad
 k(g)=\frac{\exp(\beta\operatorname{Re}\operatorname{Tr}g/2)}{2I_1(\beta)/\beta}
           =\sum_{j\ge0}(j+1)b_j\chi_j(g).
\]
\(\chi_j=\operatorname{Tr}\operatorname{Sym}^j\) 的维数是 \(j+1\)。在 \(\beta=0\) 连续延拓，\(b_0=1\)。原边用 \(x_e,y_e\)，电层的时间边为顶点变量 \(s_i\)，积分
\[
                 D(x,y)=\int\prod_{e=(i,j)}k(s_i^* x_e s_j y_e^*)\prod_i ds_i .
\]
编号 \(n_e\) 表各边的不可约标签。与直接 Taylor 次数不同。记 \(D_0\) 为没有 \(n_e=1\) 的全部项，\(D_1\) 为其余项。首向量压缩会用到 \(D_0-1,D_1\) 的半正定性。

## 1　留下同一组有标号配对

令 \(J_{12}=-J_{21}=1,\ J_{11}=J_{22}=0\)。一份 \(s\) 或 \(\bar s\) 的行、列指标分别记作 \(a,b\)。在积中有 \(2m\) 份，按位置的类型 \(\epsilon=\pm\) 区分 \(s,\bar s\)，用
\(\Lambda_{++}=\Lambda_{--}=J,\ \Lambda_{+-}=\Lambda_{-+}=I\)，有
\[
 \int \prod_{\ell=1}^{2m} s^{\epsilon_\ell}_{a_\ell b_\ell}\,ds
       =\frac1{(m+1)!}\sum_{\mathcal P}
        \prod_{(i,j)\in\mathcal P}
           (\Lambda_{\epsilon_i\epsilon_j})_{a_i a_j}
           (\Lambda_{\epsilon_i\epsilon_j})_{b_i b_j}.              \tag{255}
\]
取 \(\epsilon=-\) 表示复共轭。每对的次序一致即可。奇数份为零。先取 \(s=\left(\begin{smallmatrix}z&-\bar w\\ w&\bar z\end{smallmatrix}\right)\)，四个实坐标均为方差 \(1/4\) 的独立中心高斯，二次矩为右侧相应乘积乘 \(1/2\)。高斯配对公式再除以径长的 \(2m\) 阶矩 \((m+1)!/2^m\)，得 Haar 上的 (255)。

对边 \(e=(i,j)\)，令 \(P_n\) 是 \((\mathbb C^2)^{\otimes n}\) 上的对称投影。其与每个 \(n\) 重张量幂对易。每个边因子里的特征标用
\[
 \operatorname{Tr}\Bigl[
     (s_i^*)^{\otimes n} P_n x_e^{\otimes n}
       s_j^{\otimes n} P_n (y_e^*)^{\otimes n}
                   \Bigr],\qquad
           P_n=\frac1{n!}\sum_{\sigma\in\mathfrak S_n}\sigma .      \tag{256}
\]
这是同一特征标，因为 \(P_n^2=P_n\)。但展开时两份排列独立。每个 \(s_i^*\) 的阵元是 \(\bar s_i\) 的转置阵元。一根裸指标线的四因子为
\(\bar s_{i,ab}(x_e)_{ac}s_{j,cd}\overline{(y_e)_{bd}}\)。
因此 (255) 的行指标只见 \(x_e\)，列指标只见 \(\bar y_e\)，两份排列分别作用在这两组指标上。可将第二份排列取逆以使两组的方向相同。

把所有半边线按边和 \(1,\ldots,n_e\) 编号，在每个顶点取 (255) 的一组配对。任何在同一条底边的两个半边线之间的配对都给零。事实上这两份同为 \(s\) 或同为 \(\bar s\)，对应的 \(J\) 在行指标上反对称，而该端的边算子因 \(P_n\) 对称。投影可穿过 \(x_e^{\otimes n}\)，所以此论证在任一端成立。这一步在取排列平均之后、取正上端之前使用。

以下仅剩不在同一条底边内部配对的图。给定配对和一组边排列 \(\sigma=(\sigma_e)\)，行指标沿若干闭链收缩，记所得实数为 \(A_\sigma(x)\)。一条闭链沿底边正向读 \(x_e\)，反向用
\(Jx_e^{\mathsf T}J^{-1}=x_e^{-1}\)。
入出相接时为单位指标，同入或同出时为 \(J\)。这后一种改变走向的次数为偶数，沿反向的一段把两端的 \(J\) 分别作 \(J,J^{-1}\)，只差一个全局符号。因此
\[
  A_\sigma(x)=\pm 2^{c_\sigma}F_\sigma(x),\qquad
  F_\sigma(x)=\prod_{\gamma}\tfrac12\operatorname{Tr}x_\gamma ,
                                                                    \tag{257}
\]
\(c_\sigma\) 是闭链数。符号依赖配对和排列，可以随 \(\sigma\) 改变。列指标给同一种收缩的复共轭。两份排列的平均故为
\(E_\sigma A_\sigma(x)\,\overline{E_\sigma A_\sigma(y)}\)，是半正定核。这说明按任意标签子集相加的核都半正定。

## 2　算子上端和闭链计数

记一张带有标号线和顶点配对的图为 \(a\)。此后不再另抽排列。按相同编号把底边两端接起来，所得各闭链在每一步都不会立即沿反向返回，包括首尾接合处。记总步数 \(N=\sum_e n_e\)，访问顶点 \(v\) 的次数 \(m_v=\frac12\sum_{e\ni v}n_e\)，访问过的不同顶点数 \(V_a\)，闭链数 \(c_a\)。对任意固定 \(\pi\)，有
\[
 \boxed{\quad
 0\preceq D_1\preceq
       \sum_{a:\,\exists n_e=1}
    4^{c_a}\prod_e[(n_e+1)b_{n_e}]
                \prod_v\frac1{(m_v+1)!}\,F_a\otimes F_a .
 \quad}                                                            \tag{258}
\]
取任一复测试函数，固定标签和配对，对 \(|E_\sigma\langle f,A_\sigma\rangle|^2\) 用 Cauchy，得到共用一个排列的平均模方。每一排列都可由重编号底边一端的半边线吸收为顶点配对的一个置换。因为所有顶点有标号配对均等权，且禁止底边内部的条件在置换下不变，求和后可令排列为恒等。再用 (257) 即得。此过程不要求带符号的 \(A_\sigma\) 逐点非负。它只在同一个行、列配对上作一次算子比较。

由相邻 Bessel 比 \(I_{j+1}(\beta)/I_j(\beta)\le\beta/(2j+2)\)，有
\[
   (n+1)b_n\le\frac{(2t)^n}{n!}
           \left(\frac{\beta}{4t}\right)^{n-1}\quad(n\ge1),\qquad
   \frac1{(m+1)!}\le 2^{-m}(2/3)^{m-1}\quad(m\ge1).
\]
每个被访问顶点至少碰两条不同底边，故有正标号的底边数至少为 \(V_a\)。又 \(\sum m_v=N,\ \beta/(4t)\ge1\)。于是 (258) 中的图权至多
\[
            w_a(t)\,\rho^{N-V_a},\qquad
            w_a(t)=\frac{4^{c_a}t^N}{\prod_e n_e!},\qquad
            \rho=\frac{\beta}{6t}.                                 \tag{259}
\]
本包取 \(t<1/5,\ \rho<1\)。在 \(0\le\beta\le b\)，\(t,\rho\) 各由右端控制。第一项是球面坐标指数倾斜的均值，导数为方差。第二项由 \(I_2(\beta)/(\beta I_1(\beta))\) 的正偶幂级数比递减得到，因两级数同次系数比为 \(1/[2(j+2)]\)。\(\beta=0\) 时 \(\rho=2/3\)。

对所有图包括空图求 \(w_a(t)\) 之和，先给每条有向底边 \(e\) 一个权 \(z_e=z_{\bar e}\)，令
\[
       B_{ef}=\mathbf1\{\operatorname{head}(e)=\operatorname{tail}(f),
                                \ f\ne\bar e\}\,z_f .
\]
在 \(w_a\) 中用 \(\prod_e z_e^{n_e}\) 代替 \(t^N\)，乘积仍按无向底边计，则
\[
   \sum_a w_a(z)
     =\exp\left(\sum_{j\ge1}\frac{2}{j}\operatorname{Tr}B^j\right)
     =\det(I-B)^{-2}.                                               \tag{260}
\]
对给定有标号图，把它的闭链排序，每条选一个开始位置及方向，长 \(j\) 的一条有 \(2j\) 种。反过来先取若干有序、定向且有起点的闭走，对每根底边的出现依次分配其 \(n_e\) 个不同标号，可有 \(n_e!\) 种，再连成相应配对。这是带标号下的双射。逐闭链以 \(4/(2j)\) 付费，指数级数的阶乘消去排序，逐底边除去 \(n_e!\)，即得第一等式。若闭走是短闭走的重复，标号仍区分每个起点。第二等式取对数展开，因最大行绝对和至多 \(5\max|z_e|<1\)。这也证明 (258) 的上端绝对可和。原特征标级数在任一固定有限格上绝对收敛，故可先对有限标签应用 (258)，再过极限。
