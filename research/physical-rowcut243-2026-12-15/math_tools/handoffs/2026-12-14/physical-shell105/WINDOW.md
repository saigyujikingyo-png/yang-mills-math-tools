# 固定能窗内按表示分组的平方根指数精度

本页加强 [ENERGIES](../physical-segaudit105/ENERGIES.md) 的固定能窗结论。记 \(P=G/G^\circ,\ F=\ker\operatorname{Ad},\ \Gamma=P/\pi(F)\)，\(\Gamma_f\) 为 \(P_f\) 在 \(\Gamma\) 的像。矩阵算子在 \(G^\circ\) 不变量上的分解为
\[
    {\cal H}|_{\mathscr H_\circ}=
         \bigoplus_{\alpha\in\widehat\Gamma} 1_{V_\alpha}\otimes H_\alpha ,
       \qquad
    d_{f\alpha}=\dim V_\alpha^{\Gamma_f},\qquad
    c_\alpha=\sum_f d_{f\alpha}.
\]
在缩放能量 \(u(c_G H)^{1/3} E\) 的任意固定窗 \([0,A]\) 内，假定 \(A>0\) 避开 [矩阵稿 (M1)](../physical-matrixwell105/README.md) 的 \(\mathbf H-\lambda_0\) 谱。对每个 \(c_\alpha>0\) 和 \(H_\alpha-\lambda_0\) 的窗内每个本征值，按重数逐份各有一组真实普通能级。每组有 \(c_\alpha\) 份，组内直径至多
\[
                              e^{-c_A\sqrt H}.                      \tag{W1}
\]
组的极限是对应的矩阵能量，所有组用尽真能窗的重数。这是有序谱的分组存在性结论，不指定一个真实守恒荷。归一和限序见 [RATE](RATE.md)。以下对正谱直接作多项式比较，不要求任何长时矩阵近似。

## 1　格上有一份共同的自伴核

以 [LIFT (B1)](LIFT.md) 的 \(\widehat R\) 和 [RATE (C3)](RATE.md) 的 \(k_*\) 为输入。令 \(m_0\) 同 RATE，取
\[
       X=Q^{m_0},\qquad
       Y=\bigoplus_f \widehat R^{m_0}\Pi_{P_f}.
\]
都是正半定收缩算子。两者的迹之和有共同常数上端。对 \(X\) 用 [TRANSFER (23)](../physical-segments105/TRANSFER.md)，对 \(Y\) 用 (B1) 和 \(\sum_f\mathrm{Tr}R_f^{m_0}\le\mathrm{Tr}Q^{m_0}\)。在
\(2k_*\le m_0 j\le H\) 的每个整数 \(j\) 上，
\[
              \left|\mathrm{Tr}X^j-\mathrm{Tr}Y^j\right|
                         \le e^{-c\sqrt H}.                        \tag{W2}
\]
这是 (C3)、(B1) 的直接相加，投影与核交换。将 \(\widehat R^{m_0}\) 按 \(P\) 左正则作用分解，写为
\[
          \bigoplus_{\alpha\in\widehat P}1_{V_\alpha}\otimes Y_\alpha .
\]
故 \(Y\) 的非零谱恰为每个 \(Y_\alpha\) 的谱重复 \(\sum_f\dim V_\alpha^{P_f}\) 次。关键是不同 \(f\) 用同一个核。因 \(\Pi_P\le\Pi_{P_f}\)，平凡表示的每个根在 \(Y\) 中至少有 \(\nu\) 份。只要这一份分组，(C4) 在 \(f=\mathbf1\) 的极限就已识别其矩阵能量，下面第 3–4 节可跳过。

## 2　只用一段较高次的正谱矩配对

这里给 (W2) 一个通用的有限窗推论。令 \(x_i,y_i\in[0,1]\) 为两组非零根，\(\sum_i(x_i+y_i)\le C\)。任取 \(0<\delta<1\)。以下构造在两个列间给出含尽所有 \(\ge\delta\) 的根的配对，允许额外加入少数较小根，配对距离至多 \(e^{-c_\delta\sqrt H}\)。

取整数 \(J>2C/\delta+1\)，两列合在一起的 \(\ge\delta/2\) 的根少于 \(J\)。取足够小的固定 \(\theta>0\)，使 \(\theta|\log\delta|<c/4\)，置 \(q=\lceil\theta\sqrt H\rceil\)。只用 \(j=q,\ldots,q+J\) 的 (W2)，它们满足所需时长。再取 \(a>0\) 使
\(2Ja<\min(c/4,\theta\log 2/4)\)。在这些根的排序后间隙中，正间隙少于 \(J\) 个。把 \([a,2a]\) 等分成 \(J\) 份，至少有一份 \([a_0,a_1]\) 满足没有间隙严格落在 \((e^{-a_1\sqrt H},e^{-a_0\sqrt H})\) 内。将相邻间隙 \(\le e^{-a_1\sqrt H}\) 的根连成组，直径至多 \(J e^{-a_1\sqrt H}\)，不同组距离至少 \(e^{-a_0\sqrt H}\)。

对一个含 \(z_0\ge\delta\) 的组 \(D\)，令
\[
           p_D(z)=z^q\!\!\prod_{w\ge\delta/2,\ w\notin D}(z-w),
\]
乘积按两个列的全部重数取。系数绝对和至多 \(2^J\)，
\(|p_D(z_0)|\ge \delta^q e^{-2Ja\sqrt H}\)。对 \(z\in D\)，有
\(p_D(z)/p_D(z_0)=1+o(1)\)，因为幂因子的相对变化为 \(O_\delta(q J e^{-a_1\sqrt H})\)，其余每因子的相对变化至多 \(J e^{-(a_1-a_0)\sqrt H}\)。对小于 \(\delta/2\) 的根，两列的绝对贡献之和至多 \(C(\delta/2)^{q-1}\)。由 (W2) 和所选常数，
\[
    2^J e^{-c\sqrt H}+C(\delta/2)^{q-1}=o(|p_D(z_0)|).
\]
所以 \(D\) 内两列的根数之差为 \(o(1)\)，因是整数而为零。各组内任意双射均给所述精度。此论证容许根彼此指数接近或完全重合，不作最小谱距假设。

## 3　用原格的两段、四段圆识别表示

本节只用于识别 \(Y_\alpha\) 的固定时长极限，精度只需 \(o(1)\)。要谨慎的是时间分支沿两条带之间的空段读取。[TRANSFER (19)](../physical-segments105/TRANSFER.md) 未直接比较这些空段的联合律。以下在中心读一个额外群坐标并重证所需的 [SEGMENTS (1)–(2)](../physical-segments105/SEGMENTS.md)。

**有根的时间运输。** 在 [LIFT §6](LIFT.md) 的每张通过的平凡空间分支片上，选择把单片修补化为平凡场的规变时，取其在空间根为一。这由常值左乘实现。仍用同一套可测规则，反向时一步 \(\theta\) 取逆。给定端点群坐标 \(s,t\)，将一单位弧分为前、后半弧，令 \(\Theta_-,\Theta_+\) 分别为其一步 \(\theta\) 的顺序积。在 \(\widehat R\) 上再插入实际带密度和中心群标号 \(\sigma\)，所得核为
\[
 \widehat C_{y,\sigma}((x,s),(x',t))
   =\int_{x\to x'} 1_{\rm pass}\,1_{E_{\mathbf 1}}(y)\,
        b(y\mid w)\,1_{\{ s\Theta_-=\sigma,\ \sigma\Theta_+=t\}}\ dQ(w).
                                                                    \tag{W3}
\]
这里 \(dQ(w)\) 指一段原核的路径积分，\({\rm pass}\) 要求所有板均通过且空间分支平凡。坐标 \(y\) 以概率 Haar 为底，群坐标用计数。由反射和左正则置换，\(\widehat C_{\theta y,\sigma}=\widehat C_{y,\sigma}^*\)，
\(U_b\widehat C_{y,\sigma} U_b^{-1}=\widehat C_{y,b\sigma}\)，且相加积分为 \(\widehat R\)。任一分块核逐点至多 \(C_y\)。所以 [BANDS (10)–(11)](../physical-segments105/BANDS.md) 乘固定群阶因子给 (1)，保留域取 \((Y_{\rm band}\cap E_{\mathbf1})\times P\)。这里 \(Y_{\rm band}\) 为该稿的健康带域，勿与第 1 节的算子 \(Y\) 混同。

**固定两个或四个带值。** 此时回到原本的塔，即令竖边均为一。除 [LIFT §2](LIFT.md) 的 \(\mathcal G\) 外，要求每个正中片空间根投影处，在任一后段层 \(i\) 半径 \(x_i^{20}/n_i\) 内都无 \(\mathcal B_i\) 缺陷。后段的这些额外条件仅在固定个锥上使用。其失败概率小于任意 \(e^{-D\sqrt H}\)。确实每层至多 \(C x_i^{80}\) 个候选，仍可用 LIFT §2 前段对 \(v_i\) 的证明逐点估计，\(x_i\) 允许比 \(H\) 大。单点在方体的上端为 \(\exp[-c\sqrt{x_i}M_i/(1+\log x_i)^C]\)，移至真实两个或四个单位圆只取固定次根并乘 \(e^{C\ell^C}\)。因 \(x_i\) 每步至少增加一个正常数，\(M_i\) 压过任意对数幂，求和后得断言。这里 \(L=2\) 直接用 [MULTI §2](../../2026-12-13/physical-renorm91/MULTI.md) 的固定形状移送，不须将两单位插入再和零长弧作 Cauchy。

在这两个或四个单位圆，要求所有 \(y_j\in Y_{\rm band}\cap E_{\mathbf1}\)。在 [BANDS (13)](../physical-segments105/BANDS.md) 的保留质量内，前段全部好胞已使前段无分支缺陷，最粗面也满足 \(\mathcal G\)。后段球内稀疏性和正中根的新条件，在抽最后一步噪声前即可判定。它们的失败质量乘 (9) 的 \(L\) 次方后仍小于任意 \(e^{-\ell^D}\)，**逐指定带值**成立。只在这两只短圆用该论证，丢弃的其它部分沿用 (13) 的密度误差。

在余集上，修补得到的完整平坦记号沿正中根竖链均为一。[LIFT §3](LIFT.md) 的大盒不能覆盖这些链，因为任一盒到相关缺陷只需 \(O(x_i^5)\) 粗单位。最细格的单片与板修补粘合场，与整圆水平修补场之间的点规变在每个正中根均为一。确实 [R86 COMPONENTS §2](../../2026-12-13/physical-confinement86/COMPONENTS.md) 的差异可由支在直径 \(4000M_{\rm top}^3\) 以内的合并盒中的点规变消去，\(M_{\rm top}=\lceil x_N^4\rceil\)，这些盒都避开正中根。所有中心带全标平凡三元组，故最粗空间分支平凡，最细格各板均通过。按平坦记号把相邻中心间的时间路滑到最粗格，得**有根元本身**的等号
\[
        \Theta_{j,+}\Theta_{j+1,-}
             =\pi\big(X_m(\text{从第 }j\text{ 根到下一根的时间直路})\big).
                                                                    \tag{W4}
\]
这里端点片的代表规变在根取一。只知道时间整圈的共轭类时得不到 (W4)。

**短圆密度。** 记 \(G_a(y,z)\) 为 [BANDS (14)–(15)](../physical-segments105/BANDS.md) 的段间积分，额外限制从前带中心根到后带中心根的时间直路分支等于 \(a\)。这条路两端部分由两个带本身确定。设
\[
              G^\sharp((y,\sigma),(z,\tau))
                          =G_{\sigma^{-1}\tau}(y,z).
\]
有 \(G_a(y,z)=G_{a^{-1}}(\theta z,\theta y)\)。给定全部中心群标号时，(W3) 取闭迹后每个段端点的群坐标唯一，条件就是 (W4) 的值等于 \(\sigma_j^{-1}\sigma_{j+1}\)。由上面的密度误差和 [FOLD (45)](../physical-bend104/FOLD.md) 对完整最粗场的逐点比较，在 (15) 的右侧只需把段间核换成 \(G^\sharp\)，没有群阶乘子。

对反射配对 \((y,\sigma),(\theta y,\sigma)\)，(17) 的下界仍成立。其低价补全把空段内时间边选在单位附近，两个带内的半条时间路彼此反向，故总时间分支为一。于是 (15) 的加性误差仍可按对角下界支付，证得 SEGMENTS (2)。两个小约定不影响该稿的证明。第一，有限群坐标用计数，(1)–(6) 逐式使用相同的测度即可。第二，(W3) 可能在部分端点为零，但 (2) 的对角已给 \(a_y>0\) 和首奇异值的平方至少 \((1-O_\infty)a_y^2\)，故首奇异值简单。核非负使第一对奇异向量可由正的常数函数迭代取得非负版本，所有等变性保留。严格逐点正只为保证这一选择。

## 4　角色极限和实际重数

将 [SEGMENTS (3)](../physical-segments105/SEGMENTS.md) 用于 \(S=U_b\)。群坐标从 \(\sigma_1\) 走到 \(b\sigma_1\)，所以
\[
 \mathrm{Tr}(\widehat R^L U_b)
   = e_0^L\!\int\!\chi\,e^{-\mathcal A_L}
           \prod_j1_{E_{\mathbf1}}(y_j)
           \#\{s\in P:\ s^{-1} b s=a_m\}\,dX_m+O_\infty .           \tag{W5}
\]
此处 \(a_m\) 是第一正中根处的最粗时间整圈分支。因 \(Y_\alpha\) 作用在重数空间，令 \(L=jm_0\)，有
\[
 \begin{split}
 \mathrm{Tr}Y_\alpha^j
   &=|P|^{-1}\sum_{b\in P}\overline{\chi_\alpha(b)}
                       \mathrm{Tr}(\widehat R^{jm_0} U_b)\\
   &=e_0^{jm_0}\int\chi\,e^{-\mathcal A_{jm_0}}
           \prod_i1_{E_{\mathbf1}}(y_i)
           \overline{\chi_\alpha(a_m)}\,dX_m + O_\infty .
 \end{split}                                                       \tag{W6}
\]
第一式对 \(\widehat P\) 中的表示使用，正则作用的字符投影除去维数。第二式中指示函数、\(\chi\)、字典及标量均与 (18) 一致。没有把原板的 \(\theta\) 直接当成最近整圈的函数。

固定整数 \(j\ge1\)。由 [矩阵稿 SLICE (S1)–(S2)](../physical-matrixwell105/SLICE.md) 和 [LIMIT §3](../physical-matrixwell105/LIMIT.md) 的单位图证明，\(a_m\) 是时间常值积 \(k_0\cdots k_{T-1}\) 的分支，允许作根处共同共轭。所有小指数都在 \(G^\circ\)，因此可先在每个分支单独作正的上、下估再求字符和。参照 [ENERGIES (E4)](../physical-segaudit105/ENERGIES.md)，(W6) 趋于
\[
 \int_G\overline{\chi_\alpha(\pi(k))}
              \mathrm{Tr}(e^{-j(\mathcal H-\lambda_0)}U_k)\,dk .
\]
若时间方向选为逆，热核实对称使插入 \(k,k^{-1}\) 的迹相同。先作 \(G^\circ\) 平均，得到 \(\mathscr H_\circ\)。其上 \(F\) 作用平凡。故此极限对不通过 \(\Gamma\) 的不可约表示为零，对通过 \(\Gamma\) 的表示等于 \(\mathrm{Tr}e^{-j(H_\alpha-\lambda_0)}\)。特别地，若 \(P\) 的一个不可约表示在 \(\pi(F)\) 上有非平凡作用，该表示在固定能窗内没有根。

对每个 \(\alpha\) 按 (W6) 的固定正整数矩确定有序正根的极限，方法同 [TRANSFER (24)](../physical-segments105/TRANSFER.md)。对 \(\alpha\) 通过 \(\Gamma\) 的部分，第 1 节中 \(P_f\) 固定子的维数就是 \(d_{f\alpha}\)。取第 2 节的 \(\delta<e^{-A}\)，并在两端保留固定余量。对充分大的 \(H,N\)，谱窗上界附近无根。\(Y\) 的每份根的 \(c_\alpha\) 个副本都能配到 \(X\) 的真根，且组内距离为 (W1) 量级。取负对数后乘 \((c_GH)^{1/3}/m_0\)，远离零处不改这个量级。先固定 \(H\) 在 \(N\) 上取普通谱的物理极限。窗内重数一致有界，可从有限种配对中选常值子列，组直径上端保留。每个孤立矩阵能量附近各表示的组数由前述矩极限决定，故允许不同表示的组同时趋向同一能量。

对于 (W1)，只有 (W2) 要求指数精度。第 3–4 节中高阶小量及固定正时间的 \(o(1)\) 仅用于辨认极限和计数。
