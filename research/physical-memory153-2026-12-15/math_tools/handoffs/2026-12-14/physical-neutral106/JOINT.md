# 同一小空间的电荷和真整数动量联合谱

本页给真实原表上的结论。取连通紧群，李代数实单且非交换，\(C=Z(G),\ \nu=|C|^3\)。空间 \(u\mathbf a\) 的三个倍率是预定的正有理数，时长 \(ru\)，\(H=\log(1/u),\ \ell=\log H\)。每个固定 \(u\) 先沿 [TABLE](TABLE.md) 的十月实裸原历史作物理极限，再令 \(u\downarrow0\)。额外纸面输入是 [R105 BANDS](../physical-segments105/BANDS.md)、[TRANSFER (19)](../physical-segments105/TRANSFER.md) 的有限段真律回传和 [R105 SHARP (S1)、(S5)](../physical-momaudit105/SHARP.md) 的普通动量窗与固定角公式。本页不借用其它群。

记
\[
 \begin{gathered}
     w_j=uE_j,\quad (m_j,\chi_j)\in\mathbb Z^3\oplus\widehat{C^3},\quad
     D=\dim G,\quad \alpha=3D/2,\quad M_H=H^{D/2}\ell^{\mathbf 1_{D=3}},\\
     a(k)=2\pi |k/\mathbf a|,\qquad
  F_\sigma(r)=-2\sum_{k\in\mathbb Z^3\setminus0}
        \log|1-e^{-ra(k)}e^{2\pi i k\cdot\sigma}|.
 \end{gathered}
\]
\(C_{\mathbf a,G}>0\) 是 (S5) 的同一常数，所有能量都按普通首根归零。

## 1　结论

每个固定电荷 \(\chi\) 和整数动量 \(m\) 都有局部弱极限
\[
 \boxed{\quad \frac1{M_H}\sum_{\chi_j=\chi,\ m_j=m}\delta_{w_j}
   \ \longrightarrow\
    \frac{C_{\mathbf a,G}}{\nu\,\Gamma(\alpha)}
       \sum_{\mathbf n:\sum n_k k=m}
          d_{\mathbf n}(w-A_{\mathbf n})_+^{\alpha-1}\,dw .
         \quad}                                                     \tag{N49}
\]
这里 \(\mathbf n=(n_k)_{k\ne0}\) 非负整数且只有有限个非零项，
\(A_{\mathbf n}=\sum n_k a(k),\ d_{\mathbf n}=\prod_k {n_k+2D-1\choose n_k}\)。
任一有界能窗内右端只有有限项。尤其在每个电荷内，包括平凡电荷，任意固定 \(m,j\) 的第 \(j\) 根满足
\[
            uE_{m,\chi,j}\ \longrightarrow\ a(m).
                                                                     \tag{N50}
\]
这里下标 \(j\) 在给定联合块内按重数排列。每个固定 \(m,\xi>0\) 的 \(|w-a(m)|\le\xi\) 内根数除以 \(M_H\) 甚至有严格正的极限，由 (N49) 积分给出。\(m=0\) 时 (N50) 仅说明未放大能量趋于零。

固定任意非零有理平移 \(\sigma\bmod\mathbb Z^3\)，定义
\[
 b_\sigma^0(r,u)=-\log[Q^\sigma(ru;u\mathbf a)/Q(ru;u\mathbf a)],
 \qquad a_*=\min_{k:k\cdot\sigma\notin\mathbb Z}a(k).
\]
则
\[
 \begin{split}
   \lim_{u\downarrow0} b_\sigma^0(r,u)&=
                         D(F_0(r)-F_\sigma(r))\qquad (r>0\text{ 固定}),\\
   \lim_{\substack{u\downarrow0\\r\to\infty}}
                -\frac1r\log b_\sigma^0(r,u)&=a_* .                 \tag{N51}
 \end{split}
\]
第二式对每一条同时变化的序列都成立，没有规定 \(r\) 与 \(H\) 的相对速度。对 \(SU(2)\) 和 [SHIFTS](SHIFTS.md) 的两个平移，在固定小空间 \(u(4,8,32)\) 上把时长各乘同一 \(r\to\infty\)，两费用分别为
\(\exp[-(\pi/16+o(1))r]\) 和 \(\exp[-(8\pi+o(1))r]\)。这里读到的仍是 \(u\downarrow0\)。它们不能直接支付 (N41) 中 \(u_n\to\infty\) 的费用。

## 2　同时保留电缝和平移的限序

对固定 \(z\in C^3\)、\(\sigma\in\mathbb Q^3/\mathbb Z^3\)，考虑
\(\operatorname{Tr}(V_z\tau_\sigma T^l)/\operatorname{Tr}T^l\)。只用对齐所有分母的偶整格。需要验证 [R104 §1.1、§18.1](../physical-curvature104/README.md) 的历史换算对这一个复合操作成立，不能从两组边缘谱推定联合谱。

先在固定层已对齐的盒上，用该页的 [R89 PLANES (P6)–(P7)](../../2026-12-13/physical-real89/PLANES.md) 两对径片根核提升。粗带和原片的同时平移协变见 [BANDS §2](../physical-segments105/BANDS.md)，中心截口的协变见 [R89 HOLONOMY §§2、5](../../2026-12-13/physical-real89/HOLONOMY.md)。先平移再乘固定截口，两份条件律仍由同一个复合变换交织。若改次序，截口相差顶点规变，Gauss 后无影响。对同一提升根核和第二端复合变换后的根核取内积，原、粗两侧的差仍由两倍根核距离控制。固定粗层随细化按 [R89 WINDOW](../../2026-12-13/physical-real89/WINDOW.md) 和 [R90 THERMAL](../../2026-12-13/physical-infra90/THERMAL.md) 的固定位移极限收敛。这给出对齐稠密形状的极限。

补齐对齐格之间的形状等度连续。记第一个空间分量 \(\sigma_1=r'/q\) 既约，\(\sigma_1=0\) 也允许 \(q=1\)。时间和此空间周期记作 \(a,b\)，另两空间周期为 \(c,e\)。将 \(a,b\) 如 (N4) 换基，但保留 \(a\) 中沿 \(c,e\) 的平移。新时间是长度 \(X_1/q\) 的该空间坐标，闭合平移和中心补偿均与 \(X_1\) 无关。新空间周期是
\(qa-r'b=(qt,0,q\sigma_2 X_2,q\sigma_3 X_3),c,e\)，磁背景在这三对上的值为 \(qz_2,qz_3,0\)。此处**不需要** \(d\mid q\)。按 [R88 MSEAM §4](../../2026-12-13/physical-twist88/MSEAM.md) 跨缝时将静态磁截口的移动用空间中心一上链补偿，仍是酉闭合。具体可在空间覆盖格上把磁二上链平移，两份上链的六面配对中相应空间三值相同，差是上边缘。选一个原像并加三条平坦一上链校正时间周期，有限格 Haar 积分保持。以 \(X_1/q\) 演化的磁带本身为正转移。

按本盒共同四体积作减法后，沿 \(X_1/q\) 的正谱为 \(e^{(X_1/q)\lambda_i}\)，闭合对角系数模至多一。删掉闭合的正迹改读 \(qt\) 为时间，空间为 \(X_1/q,X_2,X_3\) 的普通矩形。这个方向的磁背景为零，因为 \(c,e\) 配对为零，且先前删闭合时没有沿 \(X_1\) 的电值。于是只剩平移和电缝，可由这一普通矩形的无缝迹上控。在形状正紧集上，于当前 \(X_1/q\) 的一半和两倍处都得到统一上端，可先对齐再多一因子四。由
\(|\lambda|e^{t'\lambda}\le C_{t'}(e^{t'\lambda/2}+e^{2t'\lambda})\)
控制插值导数。若在两对齐长度之间插值，用更外侧的两对齐端即可。原时间直接用普通谱，其余两空间轴完全相同。除以普通配分用该表的正紧下端。故稠密形状可延至全部相应的对齐极限。

于是 [R91 SCALING (R3)](../../2026-12-13/physical-renorm91/SCALING.md) 在同一整数格匹配两次的步骤对复合比值逐字适用。辅助时钟只用于同一原群、表示和同格裸值换算，原指定历史的两层提取不变。下文每次只需固定的有限分母 \(q\) 和固定有限个整数时长。对每个固定物理盒可先在一列整格上对齐。若要同时读出全部有理角，则令有限组按整除链穷尽，固定低能簇的普通整数标记由 [R87 READOUT](../../2026-12-13/physical-shift87/READOUT.md) 锁定，加入有限电字符保留其配对。这里没有使用一般磁背景的单独首根下端。

## 3　先在无缝原圆上排除错标签

固定一个整数 \(k\ge1\)，只读时长 \(4ku\)。固定 \(\sigma\) 分母和这个时长，按 [BANDS §1](../physical-segments105/BANDS.md) 选原周期，使平移在全部所用层均为整格。记 \(Q_{\rm step}\) 为单位 \(u\) 的原首根归一正转移，沿用 [R105 PRODUCTS (24)](../physical-gapaudit105/PRODUCTS.md) 的一片读数 \(F\)。对每个 \(f\in C^3\) 以小的两两分离球 \(D_f\) 标记靠近 \(f\) 的带，全部起点作空间平均。相同半径、最大坐标范数保证中心乘子精确置换标签。标签在时间反射及所有对齐的空间平移下不变。用 \(R_f=Q_{\rm step}[1_{D_f}]\)，逐核非负、自伴，核的和逐点至多 \(Q_{\rm step}\)。

在 \(4k\) 的普通真圆有
\[
      \eta=\operatorname{Tr}Q_{\rm step}^{4k}
                  -\sum_f\operatorname{Tr} R_f^{4k}=o(M_H).
                                                                     \tag{N52}
\]
左边恰为无标记或各段标记不全相同的原权。这里只要相对 \(o(1)\)。由 [TRANSFER (19)](../physical-segments105/TRANSFER.md) 对这一个有限段事件作回传，在 [SHARP §2](../physical-momaudit105/SHARP.md) 的同一固定时长无缝辅助积分上检验。具体地，完整辅助作用在小面域上与直接项、行平方的指数差 \(o(1)\)。小面阈值可替成 \(\epsilon n^5\)，补域相对量趋零。固定形状下，四根基本圈集中到 \(C^4\) 的任意固定邻域，见 [R91 VOLUME](../../2026-12-13/physical-renorm91/VOLUME.md) 与 [R104 §§3–4](../physical-curvature104/README.md) 的平坦图。中心图剥去共同因子后，维数三时主量有一份发散的对数，远离所有中心图的紧部没有此对数。维数大于三时其余图相对损失一固定正幂。连通性保证伴随核正是真中心。带中心片任意起点的实际绕圈，经规变搬到公共起点，距相应根圈至多 \(C_{k,\mathbf a}\epsilon n^7=o(1)\)，用至多 \(O_{k,\mathbf a}(n^2)\) 张小面填充。于是所有带的 \(F\) 落在同一 \(D_f\)，一次排除普通圆上的错标签便得到 (N52)。最后用 \(\operatorname{Tr} Q_{\rm step}^{4k}\asymp M_H\)。没有对含电缝的斜格假设同一小面域。

## 4　带移位的非平凡电缝为低阶

令 \(A=Q_{\rm step}^{2k},\ B_f=R_f^{2k}\)。都是正半定的 Hilbert–Schmidt 算子，且 \(A-\sum B_f\) 逐核非负，故
\[
       \|A-\sum_f B_f\|_2^2+
                    \sum_{f\ne g}\operatorname{Tr}(B_f B_g)\le\eta .
\]
这是 [R105 SPLIT (31)](../physical-segments105/SPLIT.md) 的平方估计。令 \(W=V_z\tau_\sigma,\ z\ne1\)，则 \(W B_f W^*=B_{zf}\)。以 \(A^2\) 换为 \((\sum B_f)^2\) 后的迹范数误差至多 \(2\sqrt{\eta\operatorname{Tr}A^2}\)。对任意 \(f,g\)，有
\[
  |\operatorname{Tr}(W B_f B_g)|
   \le (\operatorname{Tr}(B_f B_g))^{1/2}
       (\operatorname{Tr}(B_g W B_f W^*))^{1/2}.
\]
这由 \(B_f^{1/2} B_g^{1/2}\) 与 \(B_g^{1/2} W B_f^{1/2}\) 的 Hilbert–Schmidt 比较给出。两因子中至少一个以不同标签配对，因 \(zf\ne f\)。另一因子至多 \((\operatorname{Tr} A^2)^{1/2}\)。求和得
\[
 \big|\operatorname{Tr}(V_z\tau_\sigma Q_{\rm step}^{4k})\big|
       \le (2+\nu^2)\sqrt{\eta\,\operatorname{Tr} A^2}=o(M_H).
                                                                     \tag{N53}
\]
该相对精度不能直接用于求七个指数小劈裂。取原限序、对电周期作 Fourier 反演，由 §2 和 (S5) 得每个 \(\chi\)
\[
 \lim_{u\downarrow0} M_H^{-1}
       \sum_{\chi_j=\chi} e^{-4k w_j} e^{2\pi i m_j\cdot\sigma}
       =\nu^{-1}C_{\mathbf a,G}(4k)^{-\alpha}
                            \exp[D F_\sigma(4k)].                  \tag{N54}
\]
没有要求每个 \(\chi\) 内的位移迹非负。

## 5　逐个整数与可变的时长

在固定 \((\mathbb Z/q)^3\) 上对 (N54) 作离散 Fourier，得到每个动量余类的极限。右侧展开
\(\prod_{k\ne0}(1-e^{-r a(k)}e^{2\pi i k\cdot\sigma})^{-2D}\)，
并用 \(r^{-\alpha}\) 的 Gamma 积分，得到 (N49) 右端在该余类的和。取 \(x=e^{-4w}\)，两侧计数测度先乘 \(x\) 再推到 \([0,1]\)。由 (N54) 的 \(k=1,2,\dots\) 得到所有非负整数阶矩及总质量的收敛，所以弱收敛。由此取回任一固定有限能窗。各极限均无原子。对给定上端 \(R\)，[SHARP (S1)](../physical-momaudit105/SHARP.md) 使 \(w_j\le R\) 的所有整数标记满足 \(a(m_j)\le R+1\)。先选固定 \(q\) 足够大使上述有限集与目标 \(m\) 模 \(q\) 无混叠，再用 \(A_{\mathbf n}\ge a(\sum n_k k)\) 控制极限侧，便得到精确标记的 (N49)。对 \(m\ne0\) 取 \(n_m=1\)，对 \(m=0\) 取空配置，都给阈值以上任何非空小区间严格正质量。结合 (S1) 得 (N50)。

任意固定 \(r>0\)，尾质量除 \(M_H\) 后至多 \(C_r e^{-rR/2}\)，用普通 \(K_u(r/2)\le C_r M_H\)。所以 (N54) 在全部 \(r>0\) 成立，紧时间内也可逐项取固定阶导数。平凡电荷取比，得 (N51) 第一式。

为证第二式，定 \(0<\delta<a_*/4\)。按 (N49)，\(m=0\) 与实现 \(a_*\) 的一个固定 \(m_*\) 在中性块内，各有至少 \(c_\delta M_H\) 个根落在自身阈值到阈值加 \(\delta\) 的区间。由 (S1) 所有能看见该平移的根均有 \(w_j\ge a_*-\delta\)。令 \(L(r)=K^0_u(r)-K^0_u(r,\sigma)\)，由普通一时迹上端和正权得到 \(r\ge1\) 时
\[
 \begin{split}
 c_\delta M_H e^{-r(a_*+\delta)}&\le L(r)
                  \le C_\delta M_H e^{-(r-1)(a_*-\delta)},\\
 c_\delta M_H e^{-r\delta}&\le K_u^0(r)\le C M_H .
 \end{split}
\]
左上用 \(1-\cos(2\pi m_*\cdot\sigma)>0\)。分子、分母的 \(M_H\) 消去，故 \(L/K^0\to0\)，且负对数除 \(r\) 夹在 \(a_*-2\delta+o(1),a_*+\delta+o(1)\) 之间。用 \(-\log(1-x)\sim x\) 并放开 \(\delta\)，即证 (N51)。特别当 \(r\) 增长得比 \(\log H\) 慢时，也不丢失指数率。

## 6　原近简并费用消失的区间

按 [R105 COOLING (59)–(64)](../physical-gapaudit105/COOLING.md) 和 [ELECTRIC (43)](../physical-gapaudit105/ELECTRIC.md)，最低 \(\nu\) 根每个电角色一份。因此对任何固定 \(\delta>0,\ r\ge e^{\delta\sqrt H}\)，
\[
       0\le K_u^0(r)-1\le
           H^C \exp[-(r-1)e^{-\delta\sqrt H/2}].                   \tag{N55}
\]
由 \(X^0\le(K^0)^2,\ J^0\le\log K^0,\ U^0\le2X^0 J^0\)，中性 \(J^0,U^0\) 在此区间按倍时长求整尾和都趋零，连续 \(dr/r\) 积分亦然。普通 \(SU(2)\) 的 (61) 则有严格正的 \(\log8\) 贡献，且 (64) 会遇到 \(U>.145\)。若再接受 [TRANSFER (24)](../physical-segments105/TRANSFER.md) 的矩阵极限与 [SPLIT (29)](../physical-segments105/SPLIT.md)，则可把 (N55) 改进为 \(C e^{-c r/H^{1/3}}\) 于 \(r\ge H^{1/3}\)，因为首时刻迹有界且中性第二根有 \(cH^{-1/3}\) 下端。这里的三种冷却都固定空间。共同放大仍需 [GENERAL](GENERAL.md)、[PREFIX](PREFIX.md) 或 [BAND](BAND.md) 的真实红外输入。
