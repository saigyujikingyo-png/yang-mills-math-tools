# 真实电荷的首个可见差与中性费用的小盒斜率

沿用 [DETERMINANT (N56)](DETERMINANT.md) 的 \(SU(2)\) 结果、全部纸面输入及单位。\(K_\chi\) 表示电字符块的迹，\(K_z\) 表示中心元插入的迹。\(z\) 和 \(\chi\) 分属互为对偶的有限群，不能交换此处两种下标的解释。写
\[
    M_H=H^{3/2}\log H,\qquad K^0=K_{\chi=1},\qquad K=K_{z=\mathbf1} .
\]

## 1　每张小圆的差有绝对首项

对固定正有理 \(r\) 及固定有理 \(\sigma\)，直接由 Fourier 反演有
\[
 K_\chi(r,\sigma)-\tfrac18 K(r,\sigma)
        \ \longrightarrow\
   \tfrac1{16}\sum_{z\ne\mathbf1}\chi(z)e^{-r g_z}P_z(r,\sigma).
                                                                    \tag{N61}
\]
右边在 \(\chi=1\) 时严格正。由 [JOINT (N54)](JOINT.md) 的普通主项 \(K(r,\sigma)\asymp M_H\)，有
\[
   \log Q^\sigma(ru;u\mathbf a)-\log Z^\sigma(ru;u\mathbf a)
                         +\log8=O(M_H^{-1}).
\]
因此同一空间的中性 \(J^0-J=O(M_H^{-1})\)，中性 \(U^0-U/8=O(1)\)。对固定平移的负对数比 \(b^0-b=O(M_H^{-1})\)，其符号不能只由每个 (N61) 的正性决定。

### 第 104 轮的两个 \(SU(2)\) 严格符号

取 \(\mathbf a=(4,8,32)\)，本段的 \(b\) 指**原长轴半移**，时间一，\(J\) 取时间一与三十二。对 \(i=b,J\)，在 [R104 RETURN (59)–(61)](../physical-bend104/RETURN.md) 的同群输入下
\[
 \boxed{\quad
   \partial_H i^0(e^{-H})=\frac{4\Delta_i}{H(\log H)^2}
                            (1+O(1/\log H)),\qquad
   i^0(u)-i^0(2u)=\frac{4\Delta_i\log2}{H(\log H)^2}
                            (1+O(1/\log H)).
       \quad}                                                     \tag{N62}
\]
其中 \(0.857<\Delta_b<1.105,\ 0.460<\Delta_J<0.640\)。第二式已经直接来自 (N61) 和普通差分。第一式需要下述导数核验，不能仅对 \(O(M_H^{-1})\) 求导。

在四边倍率的固定正紧小邻域内，把未扣首根、已减同一全无限密度的各个复合迹除以 \(M_H\)，这里 \(u\) 固定。由 [JOINT §2](JOINT.md) 的换基，任一单轴的复变量上端只用无缝普通正矩形的值。所有出现的形状仍在一个固定正紧集，故上端为常数，由 [R91 UNIFORM](../../2026-12-13/physical-renorm91/UNIFORM.md) 的压强和 [THERMODYNAMICS](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md) 的真空归一迹。也可对后者用固定有限有理小盒沿各轴伸长，增量上端是伸长四体积乘无穷端压强。有限格时实部分别向两端留固定宽度，紧集有界及实轴唯一极限把单轴全纯延拓传给极限。因此所有固定阶纯偏导有一致上端。

为得到混合偏导，乘一个在更小邻域恒为一的光滑紧支撑截断，在 \(\mathbb R^4\) 作 Fourier 变换。沿最大频率坐标分部积分十二次得 \(C(1+|\xi|)^{-12}\)。这是先用逐轴光滑与一致有界性，再按 Fubini 计算分布导数，未预设联合解析。故总阶至四的全部偏导一致有界。在中心形状按 (N61) 和普通主项有正下端，沿 \(|H'-H|\le c\) 的短区间也有，仍以 \(M_H\) 为常数。由链式法则，\(f(H)=i^0(e^{-H})-i(e^{-H})\) 在此区间的四阶导数一致有界。

取步长 \(h=M_H^{-1/4}\)，四个节点 \(H+jh,\ 0\le j\le3\) 的三次插值导数给
\[
              |f'(H)|\le C M_H^{-1}/h+C h^3
                      \le C M_H^{-3/4}=o(1/(H\ell^3)).
\]
这就证明 (N62)。此处没有声称八阶导数也有同样相对精度。两次位移的 [GENERAL (N41)](GENERAL.md) 使用不同角度，不能把本段的 \(\Delta_b\) 搬给它。

## 2　何时不能再把不同电谱逐根等同

对任一非平凡电角色 \(\chi\)，令
\[
    g_\chi=\min_{\chi(z)=-1} g_z,\qquad
    d_\chi=\#\{z:\chi(z)=-1,\ g_z=g_\chi\}.
\]
由 (N56)，对每个固定 \(L>0,\ r=\lceil L\log H\rceil\)，及任何固定的有限组有理平移，
\[
        K^0(r,\sigma)-K_\chi(r,\sigma)
                 =\tfrac{d_\chi}8 e^{-r g_\chi}(1+o(1)).
                                                                    \tag{N63}
\]
原因是差中恰只留四个中心元，乘子 \(1/4\)，各自首系数 \(1/2\)，乘积 \(P_z\to1\)。每个原格的这个差也非负，因为它是这些真实正积分的和。

令 \(x_j=uE_{0,1,j},\ y_j=uE_{0,\chi,j}\) 分别为**真动量零**的两种电荷，按重数排序。任取 \(\delta>0\)，存在 \(A<\infty\)，使一切充分小的 \(u\) 都有某个 \(j\) 满足
\[
 \boxed{\quad
          x_j\le g_\chi+\delta,\qquad y_j-x_j\ge H^{-A}.
       \quad}                                                     \tag{N64}
\]
该结论也对不限制动量、只在各电块内排序成立。它给 [R105 ELECTRIC (43)](../physical-gapaudit105/ELECTRIC.md) 指数精度可用能窗的上限 \(g_\chi\)。并没有得到整个 \([0,g_\chi)\) 的指数精度。

证明时选 \(L\delta>3\)，再取固定大 \(q\)，使所有 \(m\in q\mathbb Z^3\setminus0\) 均有 \(a(m)>g_\chi+\delta+1\)。按 [R105 SHARP (S1)](../physical-momaudit105/SHARP.md)，在 \(w\le g_\chi+\delta\) 的普通能窗中，模 \(q\) 为零即是真零标记。对 (N63) 在 \(q^3\) 个平移上平均。两块中窗外的热权和各至多
\[
               C M_H e^{-(r-1)(g_\chi+\delta)}
                             =o(e^{-r g_\chi}).
\]
因此换成真零动量后仍有 (N63)。保留两列热权差中的正项，\(x_j>g_\chi+\delta\) 的部分也由同一尾界支付。其余每项至多 \(r (y_j-x_j)_+\)，项数至多 \(C_\delta M_H\)。所以有某项至少满足
\[
       y_j-x_j\ge c_\delta e^{-r g_\chi}/(r M_H).
\]
这给 (N64)，可取 \(A=L g_\chi+3\)。按 (N49) 和更高一截的 \(m=0\) 极限计数，也可确保比较的编号在两列中都存在。具体地，在 \(g_\chi+\delta+1\) 内第二列的极限计数严格多于第一列在 \(g_\chi+\delta\) 内的极限计数，因为两列的密度极限相同且在全部正能量处严格正。不限动量时直接用 \(\sigma=0\) 并在相应能窗对有限个动量求和即可。第 105 轮的最低簇和每个固定序号仍可有更高精度，此处的编号允许随 \(u\) 改变。

## 3　小空间的磁谱读法

取非零纯磁标 \(m=(m_{23},m_{31},m_{12})\in\mathbb F_2^3\)，其中至少一个分量为零。仍是原 \(SU(2)\) 群，不更换全局形式。在 \(u\mathbf a\) 的原空间和时间 \(ru\) 的矩形，按 [R89 HOLONOMY §6](../../2026-12-13/physical-real89/HOLONOMY.md) 把真实静态扭曲按**普通**首根归一，记迹为 \(K_m^{\rm mag}(r)\)。令
\[
 \begin{gathered}
      \mathcal L_m=\{v\in\mathbb F_2^3\setminus0:v\cdot m=0\},\\
      \delta_m=3B_0-\sum_{v\in\mathcal L_m}B_{v/2}
           =\frac{4V_s}{\pi^2}
               \sum_{j\bmod2\notin\langle m\rangle}
                            |\mathbf a j|^{-4}.
 \end{gathered}
\]
则对每个固定正有理 \(r\)，
\[
       K_m^{\rm mag}(r)\longrightarrow
       2e^{-r\delta_m}\prod_{v\in\mathcal L_m}
           \prod_{k\in\mathbb Z^3+v/2}(1-e^{-r a(k)})^{-2}.          \tag{N65}
\]
证明如下。所有非平凡面共用一根空间轴，以其为旧时间，得到 (N56) 的单一电缝且平移为零。共同全无限减法下的配分在换轴时不变，旧普通首指数因子趋于 \(e^{3t B_0^{\rm old}}\)，由 [R105 PRESSURE (25)](../physical-segments105/PRESSURE.md)。于是回到 (N59)，只剩坐标格的扭角行列式。三色四维扭角除 \(\pi\) 后恰为二周期矩阵在 \(\mathbb F_2\) 上的行空间中三个非零向量，按 (N58) 直接核对。换回待测时间，这三向量在时间分量全零，空间恰为 \(\mathcal L_m\)。故将 (N60) 的时间乘积改按此轴取，三个空间扭角都非零，今次没有零模的 \(1/4\)。再除当前普通首指数，即得 (N65)。\(\delta_m\) 的第二种写法是有限角色和。

因为极限的正整数重数明确，逐根结论按 [TRANSFER (24)](../physical-segments105/TRANSFER.md) 的正矩法得到。即前两根的 \(uE\to\delta_m>0\)，第三根的 \(uE\to\delta_m+\min_{v\in\mathcal L_m,\ k\in\mathbb Z^3+v/2}a(k)\)，其余固定序号同样由乘积展开给出。这里两份同极限不保证每个固定空间简并。本文暂未把此换轴论证用于三分量都非零的 \(m\)，其三张磁面没有共用的原坐标轴。以上各条只在小空间上成立。
