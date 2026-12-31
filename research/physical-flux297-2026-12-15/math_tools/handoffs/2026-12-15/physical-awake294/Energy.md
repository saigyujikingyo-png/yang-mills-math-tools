# 保留两端的 \(6g\) 系数

沿用 [J1–6](Bridge.md)、[K1–6](Pairs.md)。\(F=F_{DD}(K)\) 是单张 \(y\) 片内函数，\(U=E|F|^2\)。沿 \(y\) 轴以真实两端运输对齐相邻片，写 \(V=\frac12 E|F_0-F_1|^2\)，在差的记号里已含对齐。证明
\[
                 2\beta V\le 6g U+C(1/n+K/\beta).                  \tag{L1}
\]
这里 \(K\le c_*n\)。对超长归一化路径，不能把 [F8](Frame.md) 中逐场模至多一的假设沿用到整路。

## 1　只在端盒求导

在 K6 后对全部盒外噪声积分得 \(f_*\)。记两条初始盒路的抽样为 \(\alpha\)，再抽两头第一次更新的切点和独立目标 \(\eta=(\eta_L,\eta_R)\)。令 \(A_L,A_R\) 为各端从根至第一次更新结束的归一化真积，方向从根向内。写
\[
 T_\gamma=A_L G_\eta \bar A_R,\qquad
 F=\mathbb E_\gamma T_\gamma .
\]
这里 \(\gamma\) 仅抽上述初始部分，其余已并入 K4 的 \(G_\eta\)。\(f_*\) 同式，只在 \(A_L,A_R\) 中初始盒边上仍读带噪延拓。每端初始部分长 \(O(n)\)，真积的权 \(1+O(n/\beta)\)，引入噪声仍有一致模上端。\(G_\eta\) 含长段全部权，K4 保证固定 \(\gamma\) 的 \(\|T_\gamma\|_4\le C\)。不需要 \(G_\eta\) 与盒内原场独立。

对盒内 \(e,f\) 记同时命中率 \(p_{ef}\)，\(p_{ee}=p_e\)。带噪函数的二阶导数逐路径至多 \(C I_e I_f |G_\eta|\)，包括同一根边二次求导。由 K4 和 Minkowski，按场与噪声取二范后至多 \(C p_{ef}\)。对导数再用一次高斯 Poincaré 得
\[
 E E_{\xi_{\rm in}}\|\partial_e f_*-
                 E_{\xi_{\rm in}}\partial_e f_*\|_{\rm HS}^2
     \le C\beta^{-1}\sum_f p_{ef}^2\le C n p_e^2/\beta.             \tag{L2}
\]
因为每路两盒总长 \(O(n)\)，\(\sum_f p_{ef}\le C n p_e\)，且 \(p_{ef}\le p_e\)。在单位球上沿切线求导，噪声均值精确给原函数的切向导数。径向导数在原键处为零，\(\mathcal R''\) 有界，故径向均值的原场二范至多 \(C p_e/\sqrt\beta\)，同样用 K4。这里求的是环境导数，配置依赖的正交坐标变换总在给定场后保持固定。由 T3 的左式、K6、盒内 Poincaré 及 L2，
\[
 2\beta V\le\sum_{e\in D_*}\sum_{i=1}^3 E|D_i(e)|^2
                                   +C(1/n+K/\beta).                 \tag{L3}
\]
\(D_i(e)\) 是真实无噪切向导数。T3 的左式适用于此有限实线性和，Gram 中的无偏性逐路径成立，原路径权不需和为一。

## 2　端盒命中与电势差

给原场后在两只开盒内各取根的坐标序树规。\(P_L,P_R\) 为到达 \(\eta_L,\eta_R\) 所定的同端点固定轴序**单位**积，不带长度权。记
\[
  T'_\gamma=P_LG_\eta\bar P_R,\qquad F'=\mathbb E_\gamma T'_\gamma,
               \qquad F_e=\mathbb E_\gamma I_e T_\gamma.
\]
给原场后，\(T'_\gamma\) 只依赖 \(\eta\)，与两只盒抽路独立，故 \(\mathbb E_\gamma I_e T'_\gamma=p_e F'\)。由 [F5](Frame.md) 的四范版本，存在只依赖 \(\alpha\) 的有界数 \(\varepsilon_\alpha\)，满足
\[
 \begin{split}
 \mathbb E_\alpha\varepsilon_\alpha^2 &\le C/n,\\
 \|A_L-P_L\|_4+\|A_R-P_R\|_4 &\le C\varepsilon_\alpha,\\
 \|v_{\gamma i}-e_i\|_4 &\le C\varepsilon_\alpha .
 \end{split}                                                       \tag{L4}
\]
其中 \(v_{\gamma i}\) 是过边前缀共轭后的纯虚单位轴，逆读时前缀包含该逆键。可以取两条盒路各前缀与坐标树路的最大场四范之和，再加 \(C\sqrt{n/\beta}\)。[Frame](Frame.md) 的按壳直段排序每个矩形有同阶四范，按几何平均时仍只需每壳直段数的一阶矩。第一次更新后至同端点坐标路只多常数个长 \(O(n)\) 的矩形，且 \(e^{O(n/\beta)}-1=O(1/n)\) 也被吸收。L4 对所有切点和目标一致。由 Hölder 和 K4，
\(\|T_\gamma-T'_\gamma\|_2\le C\varepsilon_\alpha\)。

令 \(b_e=\mathbb E_\gamma I_e\varepsilon_\alpha,\ t_e=\mathbb E_\gamma I_e\varepsilon_\alpha^2\)。由 A7 的逐路径电势差，
\[
 \sum_{e\in D_*} b_e^2\le\sum_{e\in D_*}p_e t_e
      =\mathbb E_\gamma\varepsilon_\alpha^2
                    \sum_{e\in D_*}p_e I_e\le C/n.                 \tag{L5}
\]
\(\|F_e-p_eF'\|_2\le C b_e\)，\(\|F-F'\|_2\le C/\sqrt n\)，故
\(\sum_e\|F_e-p_e F\|_2^2\le C/n\)。在平方展开的交叉项先求和，
\[
 \left\|\sum_e p_e(F_e-p_eF)\right\|_2
  \le\mathbb E_\gamma
       \left|\sum_e p_e I_e-\sum_e p_e^2\right|\|T_\gamma\|_2
  \le C/n.
\]
两和均在 \(D_*\)，前一和对每路等于 \(2g+O(1/n)\)，后一和是其几何平均。用 K1 的 \(U\le C\) 得
\[
                   \sum_e E|F_e|^2\le 2g U+C/n.                   \tag{L6}
\]

## 3　导数展开

以左端为例。各命中路的取向相同，忽略共同符号。记
\[
 \begin{split}
 K_i &=\mathbb E_\gamma I_e(v_{\gamma i}-e_i),\\
 R_i &=\mathbb E_\gamma I_e(v_{\gamma i}-e_i)(T_\gamma-T'_\gamma),\\
 D_i(e)&= e_i F_e+K_i F'+R_i.
 \end{split}
\]
式末使用 \(v_{\gamma i}\) 只依赖盒内前缀和场，第一次更新与该前缀抽样独立。由 L4，\(\|K_i\|_4\le C b_e\)，\(\|R_i\|_2\le C b_e\)，后式只用差轴模至多二。更重要的是
\[
 \|R_i\|_{4/3}\le C t_e,\qquad
 \|e_i F_e+K_i F'\|_4\le C p_e.
\]
前式由 \(\|v_{\gamma i}-e_i\|_4\|T_\gamma-T'_\gamma\|_2\le C\varepsilon_\alpha^2\)，后式用 \(|K_i|\le2p_e\) 和 K4。含 \(R_i\) 的平方误差遂至多 \(C(b_e^2+p_e t_e)\)。其余部分用恒等式
\[
 |e_iF_e+K_iF'|^2-|F_e|^2
 =(|p_e e_i+K_i|^2-p_e^2)|F'|^2+
                2\langle e_i(F_e-p_e F'),K_i F'\rangle .
\]
第一项非正，因为 \(|\mathbb E_\gamma I_e v_{\gamma i}|\le p_e\)。第二项期望绝对值至多 \(C b_e^2\)，用 \(L^2,L^4,L^4\) Hölder。右端反读并取四元数共轭。L5–6 求和后再代入 L3，证 L1。首系数的保留需要 L6 和这里的非正项，不能把每个导数在展开前只按 \(C p_e\) 计。
