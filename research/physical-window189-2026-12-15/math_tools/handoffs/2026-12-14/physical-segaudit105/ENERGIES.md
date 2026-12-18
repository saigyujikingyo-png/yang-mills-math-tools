# 非连通群的固定能窗内怎样分组

采用 [COMPONENTS](COMPONENTS.md) §§1–2 的 \(G_1\)、(A2)、(A5)，以及 [SPLIT](../physical-segments105/SPLIT.md) 的 (31)。本页给出 (A1) 的另一条证明，同时处理任意固定有界能窗。分组是对**原普通谱的有序列**作存在性结论，不宣称每个组都由原格上的守恒荷选出。连通群的实际电通量投影以 SPLIT 为准。

设
\[
 P=G/G^\circ,\qquad P_0=\pi(F),\qquad \Gamma=P/P_0,\qquad
 \Gamma_f=\operatorname{im}(K_f\to\Gamma),\qquad
 \mathscr H_\circ=L^2(\mathfrak g^3)^{G^\circ}.
\]
其中 \(F=\ker\operatorname{Ad}\)，\(f\) 取全部中心类代表。有限群 \(\Gamma\) 在 \(\mathscr H_\circ\) 上按同时伴随的逆像作用。各复不可约表示 \(V_\alpha\) 的数为
\[
       d_{f\alpha}=\dim V_\alpha^{\Gamma_f},\qquad
       c_\alpha=\sum_f d_{f\alpha}.
\]
\({\cal H}\) 在 \(\mathscr H_\circ\) 上按该群分解为
\(\bigoplus_\alpha 1_{V_\alpha}\otimes H_\alpha\)，\(H_\alpha\) 作用在相应重数空间。矩阵稿 (M1) 的直和因而等价于 \(\bigoplus_\alpha H_\alpha^{\oplus c_\alpha}\)。

**固定能窗结论。** 用能量单位 \((c_G H)^{1/3}u\)。任取固定 \(L>0\)，不等于矩阵稿 \(\mathbf H-\lambda_0\) 的本征值。对每个 \(\alpha\) 和 \(H_\alpha-\lambda_0\) 在 \([0,L]\) 中的每个本征值，按重数逐份取下述数目。若 \(c_\alpha=0\)，忽略这项。对充分小的 \(u\)，物理普通谱在这个能窗内可恰好分成这些组，每组

* 含 \(c_\alpha\) 个能级，按原来的重数计。
* 组内直径为 \(O_\infty\)，整组极限为这一份矩阵本征值。

取平凡表示时 \(c_{\rm triv}=\nu\)，所有 \(G\) 不变的矩阵能级均给 \(\nu\) 份的组。基态简单且属于平凡表示，故包括 (A1)。若使用 [RATE](RATE.md) 的截点，任一这样的固定能窗内各组直径可取至多 \(\exp[-M^{1/25}]\)。常数和适用下限可以依赖该能窗。

## 1　从 \(P\) 改成 \(\Gamma\)

先证 (A5) 的 \(I_a(k)\) 只读 \(\bar a\in\Gamma\) 的共轭类。全体坐标同作常值规变即证共轭不变。作 (A5) 的树规后，所有不跨时间缝的边均在 \(G^\circ\)，因为本次取单位三元组。任取 \(w\in F\)，把所有正向时间缝边各自右乘 \(w\)。在每个读取盒内，这是缝前顶点取一、缝后取 \(w^{-1}\) 的点规变，其余边不改。无需 \(w\) 与缝边交换。全部局部项和面条件保持，各空间整圈也保持。故 \(I_a=I_{a\pi(w)}\)，并且
\(\bar I_{\bar a}=\sum_{b:\bar b=\bar a}I_b=|P_0|I_a\)。

在 (A5) 的扩充带核中将群改成 \(\Gamma\)，每一段的分支只取商像。记这个核为 \(T\)，群作用仍用左乘 \(U_b\)。核非负，(A2) 和原来的合计给
\[
 \|T^{m_0}\|_2\le C,\quad
 \operatorname{Tr}(T^k U_b)=|\Gamma|\bar I_b(k),\quad
 \mathscr I_f(k)=\operatorname{Tr}(T^k\Pi_{\Gamma_f}) .            \tag{E1}
\]
这里 \(m_0\) 是 \((c_G H)^{1/3}\) 向上取整的偶数。末式用 (A5) 的求和
\[
 \frac{|P|}{|P_f|}\sum_{a\in P_f} I_a
       =\frac{|\Gamma|}{|\Gamma_f|}\sum_{b\in\Gamma_f}\bar I_b .
\]
取 \(W=T^{m_0}=\bigoplus_\alpha 1_{V_\alpha}\otimes W_\alpha\)，取 \(X_f=R_f^{m_0}\)，其中 \(R_f=Q[1_{E_f}]\)。\(W\) 是两个 Hilbert–Schmidt 核的乘积再乘有界算子，故为迹类。各 \(X_f\) 非负自伴且算子范数至多一。\(L_H=\lceil\ell^2\rceil\)，由 (19) 和 (E1) 对 \(1\le j\le L_H\) 一致得
\[
  \operatorname{Tr} X_f^j=\sum_\alpha d_{f\alpha}
                   \operatorname{Tr} W_\alpha^j+O_\infty .          \tag{E2}
\]
此处 \(\operatorname{Tr}X_f\le K_N(m_0)\le C\)，
\(\|W_\alpha\|_2\le C\)。\(|\operatorname{Tr}W_\alpha|\le C\) 也成立，因为按有限群的字符正交性
\[
 \operatorname{Tr} W_\alpha^j
    =\sum_{b\in\Gamma}\overline{\chi_\alpha(b)}\,\bar I_b(jm_0)      \tag{E3}
\]
且 \(\sum_b\bar I_b(m_0)=\mathscr I_{\mathbf1}(m_0)\le C\)。

## 2　各表示的固定时长极限

下面只用于识别分组标号。若只求有 \(\nu\) 份的公共分组，可以略过本节，直接利用 \(d_{\mathbf1,\alpha}=\mathbf1_{\alpha=\mathrm{triv}}\) 及矩阵稿单位图的极限。

在矩阵稿 [SLICE (S1)、(S2)](../physical-matrixwell105/SLICE.md) 的单位图，时间整圈分支的商像为 \(k_0\cdots k_{T_{\rm lat}-1}\) 的商像，另有根规变给的共轭。此处 \(T_{\rm lat}\) 为时间格数。所有小指数均在 \(G^\circ\)，故 (E3) 的字符只读最后的 \(k\)，精确不受根规变影响。给定这个 \(k\)，[LIMIT §3](../physical-matrixwell105/LIMIT.md) 的上下界和桥积分仍成立。或先取每个商像的非负指示，在固定紧球上作同一逼近，球外用 (L1) 的统一上端，再作有限字符和。按 (23) 的真空归一和 (L3)，对每个固定 \(j\ge1\)，(E3) 的极限为
\[
 \begin{split}
  \int_G\overline{\chi_\alpha(\bar k)}
             \operatorname{Tr}(e^{-j({\cal H}-\lambda_0)}U_k)\,dk
   &=\frac1{|\Gamma|}\sum_{b\in\Gamma}\overline{\chi_\alpha(b)}
         \operatorname{Tr}_{\mathscr H_\circ}
                       (e^{-j({\cal H}-\lambda_0)}U_b)\\
   &=\operatorname{Tr}e^{-j(H_\alpha-\lambda_0)} .                  \tag{E4}
 \end{split}
\]
第一行 Haar 平均里，\(F\) 的伴随作用恒等，\(G^\circ\) 平均投到 \(\mathscr H_\circ\)。若端点公式把 \(k\) 换成逆，迹由实对称热核保持不变。这里的字符投影已除掉表示维数，所取的是重数空间的迹。只在固定 \(j\) 使用矩阵极限，不能直接将 (E4) 的误差记为 \(O_\infty\)。

## 3　用行列式分辨相近的根

可以只用有限秩矩阵处理非正规部分。对每个 \(H,N,\alpha\) 取 \(W_\alpha\) 的有限秩正交压缩 \(D_\alpha\)，使迹范数差不超过 \(e^{-\ell^4}\)。迹类的有限秩近似和强趋同的正交投影给这个选择。因 \(\|W_\alpha\|\le C\)，(E2) 中替换的总误差为 \(O_\infty\)，由 \(j C^{j-1} e^{-\ell^4}\) 直接估计。设
\[
 F_f(z)=\prod_i(1-z\lambda_i(X_f)),\qquad
 D_\alpha(z)=\det(I-zD_\alpha).
\]
第二式以自变量区分行列式与矩阵。对任意固定 \(R\)，有
\[
 \boxed{\displaystyle
    \sup_{|z|\le R}
     \left|F_f(z)-\prod_\alpha D_\alpha(z)^{d_{f\alpha}}\right|
           =O_\infty .}                                          \tag{E5}
\]
给出三步证明。

1. 压缩矩阵的特征值按模计平方和至多 \(\|D_\alpha\|_2^2\le C^2\)，由三角化即可。用 \(|1-w|\le\exp[-\Re w+|w|^2/2]\) 及 (E3) 的一次迹上端，\(|D_\alpha(z)|\le \exp(C|z|+C^2|z|^2/2)\)。\(F_f\) 的模至多 \(\exp(C|z|)\)。这些上端均与维数无关。
2. 取固定 \(r>0\) 足够小使 \(r\max(1,C)<1/2\)。在 \(|z|\le r\) 展开各对数。前 \(L_H\) 项按 (E2) 比较，余项由 \(|\operatorname{Tr} D_\alpha^j|\le C^j\) 对 \(j\ge2\) 及 \(\operatorname{Tr}X_f^j\le C\) 给 \(O(2^{-L_H})=O_\infty\)，所以小盘上成立。
3. 取 \(R>r\)。差函数的第 \(q\) 个 Taylor 系数由小盘上界至多为 \(O_\infty r^{-q}\)，由 \(2R\) 盘上界至多为 \(C_R(2R)^{-q}\)。对任意固定 \(a>0\)，按 \(q\le a\ell\) 与 \(q>a\ell\) 分别相加。第一段仍然是 \(O_\infty\)，第二段至多 \(2C_R 2^{-a\ell}\)。\(a\) 任取即得 (E5)。

同一证明用 (E4) 的逐项极限和小盘可和性，先在小盘，再在任意固定紧盘上得
\(D_\alpha(z)\to\prod_j(1-z e^{-\lambda_j(H_\alpha-\lambda_0)})\)。这一步只要趋零，在第三步可先取固定项数的 Taylor 截断、再令项数趋无穷。\(F_f\) 的矩阵极限也由 (E2) 或相应正谱矩得到。

## 4　零点计数与物理极限

取 \(R>e^L\) 使 \(\log R\) 与 \(L\) 之间没有所读矩阵谱，必要时先略缩小能窗外的间隔。只考虑 \(c_\alpha>0\) 的表示。对任意固定 \(b>0\)，在实轴上用半径 \(r_H\in[H^{-b},2H^{-b}]\) 的复圆盘盖住所有 \(F_f\) 位于 \([1,2R]\) 的根，选半径避免相切。这些根连重数计至多 \(C_R\) 个。对每个与 \([1,e^L]\) 相交的连通分量，其边界位于 \(|z|\le R\)，且距所有已盖根至少 \(r_H\)。由正谱乘积，
\[
            |F_f(z)|\ge c_R(r_H/(2R))^{C_R}
\]
在上述边界成立。余下的根对应 \(\lambda_i(X_f)<1/(2R)\)，用 \(\prod(1-|z|\lambda_i)\ge e^{-2R\sum_i\lambda_i}\)。因此 (E5) 与辐角原理给每个分量内的计重根数
\[
             N_f=\sum_\alpha d_{f\alpha} N_\alpha ,
\]
其中 \(N_\alpha\) 是 \(D_\alpha(z)\) 在该分量内的复根数。直径至多 \(4 C_R H^{-b}\)。按每个 \(\alpha\) 的每个根向不同 \(f\) 各取 \(d_{f\alpha}\) 份，就分出 \(c_\alpha\) 个一组的真正正谱热权。按 (E4) 的行列式极限在各孤立矩阵根周围取固定小圆，所需的各 \(N_\alpha\) 之和恰为对应重数。为排除漏计，可在该小圆上先对 \(F_f\) 和 \(D_\alpha\) 分别取极限。分量已用去的总数为 \(\sum_f N_f\)，与该圆内的极限总数相同，而各 \(c_\alpha>0\)，故没有任何这一类的根落在分量之外。

最后，原普通 \(Q^{m_0}\) 与 \(\bigoplus_f X_f\) 的降序特征值列相差 \(O_\infty\) 于 \(\ell^2\)。这只用 (31) 的块行和非零谱，以及 [FAR](../physical-matrixwell105/FAR.md) 在 \(2m_0\) 长度的未标记上端，无需中心作用传递地置换各类。故上述组也给出原谱的分组。在远离零的闭区间先取 \(N\) 的物理极限，再取负对数乘 \((c_GH)^{1/3}/m_0\)。能窗两端可用稍大的无边界谱点区间。所有候选组数及所涉编号有界，在与各孤立矩阵能量相应的区间内令最大组内直径最小，有限种划分能达到最小值。这个同一数对每个固定 \(b\) 都有 \(O_b(H^{-b})\) 上端，故可用一份 \(O_\infty\) 划分。先在有限格建立存在性再取原谱极限，只需从有限种分组中选常值子列。

若用 [RATE](RATE.md)，令 \(L_H=\lceil M^{1/24}\rceil\)，压缩迹范数误差取 \(e^{-L_H^2}\)。小盘的上端对每个 \(\xi<1/24\) 为 \(O(e^{-M^\xi})\)，在第 3 步对 \(1/25<\xi'<\xi<1/24\) 取 Taylor 项数 \(\lceil M^{\xi'}\rceil\)。因此 (E5) 对任意固定 \(\xi''<1/24\) 仍有 \(O(e^{-M^{\xi''}})\) 上端。取 \(1/25<\xi_1<\xi''\)，上述小圆半径改用 \(e^{-M^{\xi_1}}\) 至两倍此数，边界下端足够。固定常数乘子也能吸收到所报的 \(1/25\) 指数中。

## 5　一个非连通群的两种倍数

取 \(G=SU(3)\rtimes C_2\)，非平凡元作用为复共轭。可把 \(SU(3)\) 的标准表示实化，加上实线性复共轭，再复化为有限维酉表示。复共轭在中心作逆，因此是外自同构。\(F=Z(SU(3))=C_3\)，\(\Gamma=C_2\)。空间三元组共 \(27\) 个，按同时取逆有一个固定点和十三个二元轨道。平凡和符号两个表示的倍数为
\[
                     c_+=14,\qquad c_-=13 .
\]
奇子空间非零，例如 \(e^{-\|X\|^2}\operatorname{Im}\operatorname{Tr}X_1^3\) 在 \(SU(3)\) 下不变、在复共轭下变号。这个例子同时说明，最低簇的重数不能直接拿来当作所有激发能级的倍数。矩阵正负两类若恰好有同一能量，结论允许多组同时趋于它。分组的有限计数和行列式因子见 [check.py](check.py)。
