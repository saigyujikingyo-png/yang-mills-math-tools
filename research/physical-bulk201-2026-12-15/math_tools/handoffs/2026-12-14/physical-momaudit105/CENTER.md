# 以固定整圈半径作逐片坐标

沿用 [TREE](TREE.md) 的 (T0)–(T6)。本页在 \(\rho<d\) 的空间整圈附近作换元。
[矩阵稿 SLICE (S1)–(S2)](../physical-matrixwell105/SLICE.md) 的小图为 \(\beta^{-\gamma}\)，
[HEALTH_PLUS](../physical-matrixaudit105/HEALTH_PLUS.md) 用 \(\Gamma^{-p}\)。
本页用**固定的**整圈半径，故另证逆图。为简化一阶项，
空间边用 \(\exp z_i\,\exp x_i\) 两个指数，与 (S1) 的坐标略异。
横向条件保留在 \(z_i\) 上。全过程保留精确 Haar 和精确慢作用。

## 1　共同的慢、快域

\(F=\ker\operatorname{Ad}\) 有限且与 \(G^\circ\) 逐元交换。取可交换三元组
\(f\in F^3\) 模 \(G\) 同时共轭的一套代表，\(K_f=\bigcap_i C_G(f_i)\)。
令 \(f_i(y)=f_i^{\mathbf1_{y_i=L_i-1}}\)，\(D_s\) 是普通空间差分。
取原点规变 \(\Omega_j(y)\)，写
\[
 \begin{split}
 U_i(y,j)&=\Omega_j(y)\exp z_{i,j}(y)\exp x_{i,j}
                       f_i(y)\Omega_j(y+e_i)^{-1},\\
 U_4(y,j)&=\Omega_j(y)\exp A_j(y)\,k_j\,\Omega_{j+1}(y)^{-1},\\
 0&=\sum_y z_{i,j}(y)=\sum_y A_j(y),\qquad D_s^\dagger z_j=0,
                                  \qquad k_j\in K_f .
 \end{split}                                                       \tag{C1}
\]
闭合处取
\[
 h_b(y)=\prod_i f_i^{\lfloor(y_i+b_i)/L_i\rfloor},\qquad
 \Omega_T(y)=\Omega_0(y+b)h_b(y)^{-1}.
\]
因 \(h_b(y) f_i(y+b) h_b(y+e_i)^{-1}=f_i(y)\)，
在该表示中 \(x_T=x_0,\ z_T(y)=z_0(y+b)\)。
时间简化前记
\[
 e_{i,j}=\operatorname{Ad}k_j\,x_{i,j+1}-x_{i,j},\qquad
 c_{il,j}=[x_{i,j},x_{l,j}],\qquad v=(z,A).
\]
固定小 \(\eta>0\)，选固定大 \(P_x,P_v\)，域取
\[
 \|x\|_\infty\le\eta/n,\qquad
 \max(\|e\|_\infty,\|c\|_\infty)\le\epsilon\ell^{P_x},\qquad
 \|v\|_\infty\le\epsilon\ell^{P_v}.                               \tag{C2}
\]
每个上确界取各点各分量的颜色范数。
对任意充分小的 \(\eta\)，可选 \(d>0\) 只依赖 \(\eta,G\) 和形状正紧集，
使下列结论同时成立。

* 凡 \(\rho<d,\ \max q_f\le\epsilon\ell^P\) 的场均在一张 (C1)–(C2) 图中。
* 不同代表的图互不相交。图内唯一到每片常值 \(v_j^0\in K_f\)，作用为
  \(\Omega_j\mapsto\Omega_j(v_j^0)^{-1}\)，
  \(x_j,z_j,A_j\mapsto\operatorname{Ad}v_j^0(x_j,z_j,A_j)\)，
  \(k_j\mapsto v_j^0 k_j(v_{j+1}^0)^{-1}\)。
* \(P_x,P_v\) 选定后，取 \(P_0\) 充分大，全部图像满足 \(\chi=1\)。
  后续可按 [AUDIT §2](AUDIT.md) 确定其余参数。

因此取各图**全部**积分，既不会重复计数，也无需对 \(\rho\) 执行非局部插入。
其余部分非负，在 \(e^{-TB}\) 的归一后由 (T1) 第二行与 (T6) 控制。

## 2　逆图和全部时间边

**三条圈。** 在空间轴向树规中，记 \(H_{i,j}\) 为每片根圈。
逐个时间面比较可见，在同一根点时间连接路共轭后，
\(H_{i,j}\) 与 \(H_{i,0}\) 距离至多 \(C T L_i\epsilon\ell^P=\epsilon\mathcal P\)。
故各片最近的 \(F\) 元唯一且三元组共轭。空间矩形给各片根圈交换子
\(\le C n^2\epsilon\ell^P\)。
取 \(d\) 足够小，最近三元组必两两交换，因 \(F\) 中不交换对的交换子离单位有正下界。
每片用同一代表 \(f\)，作根点共轭后令 \(Y_i=\log(H_{i,j} f_i^{-1})\)。
则 \(|Y_i|\le C d\)，\(|[Y_i,Y_l]|\le\epsilon\mathcal P\)，后一式用
\(\log[\exp Y_i,\exp Y_l]=[Y_i,Y_l]+O((|Y_i|+|Y_l|)|[Y_i,Y_l]|)\)。
置 \(x_i^*=Y_i/L_i\)。取 \(d\) 使 \(\|x^*\|_\infty\le\eta/(4n)\)。
背景 \(\exp x_i^* f_i(y)\) 的根圈正是 \(H_{i,j}\)，所有面均距一至多 \(\epsilon\mathcal P\)。
将场和背景用同一棵树分别规约，非树边各自与圈值和树边组成的平坦近似只差
\(\epsilon\mathcal P\)，由 [R91 HOLONOMY (H4)](../../2026-12-13/physical-renorm91/HOLONOMY.md) 的路径比较。
撤回背景的树规后，真实场逐边在此背景的 \(\epsilon\mathcal P\) 邻域。

**每片的微分。** 在 \((\Omega,x,z)=(1,x^*,0)\) 上对规变取均值零的对数坐标。
右平凡化后，规变列为
\[
       h(y)-\operatorname{Ad}(\exp x_i^*)h(y+e_i).
\]
在 \(x=0\) 它是 \(-D_s\)，在均值零上最小奇异值 \(\ge c/n\)，
与全部横向 \(z\) 和空间常值 \(x\) 的列正交。此处 \(x\) 可用 \(\sqrt S x\) 作 Euclidean 坐标。
在 \(x^*\) 上规变列变化 \(\le C\eta/n\)，\(z\) 仍是等距嵌入，
常值列乘 \(I+O(\eta/n)\)。取 \(\eta\) 足够小，逆范数至多 \(C n\)。
同样的界在 \(|x_i|\le2\eta/n,\ \|z\|_\infty\le\epsilon\mathcal P\) 上成立。
指数、乘法和局部对数的二阶导只有体积的多项式损失，
局部逆范围至少 \(\ell^{-C'}\)，足以吸收任意固定的 \(\epsilon\mathcal P\)。
这给出 \(z=O(\epsilon\mathcal P),\ x-x^*=O(\epsilon\mathcal P)\) 的表示，
并保留 \(\|c\|_\infty\le\epsilon\mathcal P\)。这一论证只在已找准的背景附近求逆，
未把固定 \(\eta/n\) 全域视作原点的一次逆映射范围。

若有两套表示，根点相对规变使两组 \(\exp(L_i x_i)f_i\)
同时共轭到 \(\epsilon\mathcal P\) 以内，因为每个圈只有 \(L_i\) 个小 \(z\)。
由 \(F\) 有限且正规、\(L_i\eta/n\) 充分小，相对规变把两组 \(f\) 逐元对应。
故代表相同，根点规变属于 \(K_f\)。去掉该常值规变后，取小对数可得两组
\(x\) 相距 \(\epsilon\mathcal P\)，沿树恢复其余点规变也都距一 \(\epsilon\mathcal P\)。
再去掉一个近一的常值 \(K_f\) 元使相对规变对数的均值为零
（沿常值的微分为 \(I+O(\epsilon\mathcal P)\)）。
利用刚证的局部逆唯一性即得空间部分。

**时间边。** 空间片对齐后，记时间边为 \(g_j(y)\)。小时间面沿一条空间整圈相乘给
\[
   \big\|g_j(0)^{-1}\exp(L_i x_{i,j}) f_i\,g_j(0)
             -\exp(L_i x_{i,j+1})f_i\big\|\le\epsilon\mathcal P .
\]
最后一片也成立，因取过 \(h_b\) 后零片在平移起点仍有相同的空间常值。
所以 \(g_j(0)\in K_f\) 且 \(\|\operatorname{Ad}g_j(0)x_{i,j+1}-x_{i,j}\|\le\epsilon\mathcal P\)。
沿空间树逐面递推，\(g_j(y)\) 全部在 \(g_j(0)\) 的 \(\epsilon\mathcal P\) 邻域。
由 \(\sum_y\log(g_j(y)k_j^{-1})=0\) 唯一求近邻 \(k_j\in K_f\)，
因为除以 \(S\) 后沿 \(k_j\) 的对数坐标微分为 \(-I+O(\epsilon\mathcal P)\)，
且 \(K_f\) 含 \(G^\circ\)。于是 \(A_j\) 和 \(e_j\) 都为 \(O(\epsilon\mathcal P)\)。
任意满足 (C2) 的表示都在这个唯一性邻域。先取 \(P_x,P_v\) 支付全部固定幂。
反过来整个 (C2) 上，每个时间面和空间面距一均至多
\(C(\|v\|_\infty+\|e\|_\infty+\|c\|_\infty)\)，故增大 \(P_0\) 即可。

## 3　Haar 体积只需局部比值

按 [SLICE §2](../physical-matrixwell105/SLICE.md)
先换空间边，再换时间边。取每片水平点规变微分，常值 \(K_f\) 的纤维因子为固定数，
空间 \(x,z\) 用欧氏体积，收回所有点的概率 Haar。时间边在固定空间规变下先左右平移，
再作均值零的 \(A_j\) 和常值 \(k_j\) 分解，用 \(K_f\) 的概率 Haar。
因顺序三角，时间边对相邻 \(\Omega\) 的微分不影响行列式。
对给定 \(f\)，精确密度可记为
\[
              C_f \prod_j J_j(x_j,v_j) .
\]
这里 \(C_f\) 可依赖格数，\(J_j>0\)，都与 \(b\) 无关。
规变列只通过 \(\operatorname{Ad} f_i=I\) 读取空间切口，时间边上的 \(h_b\) 是右平移。
\(J_j\) 在该片快变量同时作空间平移时不变，因为使用的均值零及横向空间在平移下正交不变。
在 (C2) 上，每个 \(\log J_j\) 对快变量的一阶导至多 \(\mathcal P\)，
由逆阵上端、维数及 \(\partial\log|\det M|=\operatorname{Tr}(M^{-1}\partial M)\)
直接得到。此处不需要把整片的 \(J_j(x_j,0)\) 展成常数。

用常值规变吸收前 \(T-1\) 个 \(k_j\)，留
\(k_{\rm col}=k_0\cdots k_{T-1}\in K_f\) 一份概率 Haar。以后按
\[
     x_{j+T}=O x_j,\qquad v_{j+T}=O P_b v_j,\qquad
     O=\operatorname{Ad} k_{\rm col},\quad (P_b v)(y)=v(y+b)         \tag{C3}
\]
在覆盖上读局部项。其余常值规变对欧氏体积及 (C2) 等距。
在此写法 \(e_j=x_{j+1}-x_j\)。慢域只依赖 \(x,O\)，快球也与 \(b\) 无关。

## 4　余项仍按时间窗口读取

令 \(\mathscr W_b=\exp[-\beta\|\mathcal R(x,v)\|^2/2]\)，
\(\mathcal R\) 含直接弦差矩阵和 (H1) 的实际行，固定 Euclidean 等距嵌入颜色。
记 \(L_b=\partial_v\mathcal R(x,0),\ A_b=L_b^\dagger L_b\)，快变量改用 \(v=\epsilon z'\)。
\(\mathcal R(x,0)=\mathcal R_0(x)\) 在各时间层空间常值且不读 \(b\)，
\(L_b z'\) 每层空间均值零。因此一次交叉项在每个时间层都消失。
\(\|\mathcal R_0\|\le\epsilon\mathcal P\) 由 (C2) 的真实 \(e,c\) 上端，
所有行的二阶余项模至多 \(\epsilon^2\mathcal P\)。
将 \(\log J_j(x_j,v_j)-\log J_j(x_j,0)\)、
\(-\frac\beta2(\|\mathcal R\|^2-\|\mathcal R_0\|^2-\epsilon^2\|L_b z'\|^2)\)
及 (A1) 的局部余项按时间起点相加。对每一项，只要它读到的整片快变量有一片越球，
就将该项置零。得到可测函数 \(G_{b,j}\) 满足
\[
             \sum_j\|G_{b,j}\|_\infty\le\epsilon\mathcal P .        \tag{C4}
\]
可取共同窗口半宽 \(w=C(1+\ell^{D_1}+W)=o(n)\)。
按 [AUDIT §1](AUDIT.md) 在每个可提升球中消去有限元，故对任意共同的整空间平移，
这些整层局部函数都不变。这里先合并同一时间层的一次交叉项，再执行整片截断。

取 \(P_v\) 再大到使 [DECAY (D5)](DECAY.md) 的条件快高斯
\(\nu_b=\mathcal N(0,A_b^{-1})\) 在 \(\|z'\|_\infty>\ell^{P_v}\) 的尾为
\(\epsilon_\infty\)。其所需方差界只读慢域，与 \(P_v\) 无关。
选完 \(P_v\) 再定 \(P_0\)。固定 \(f,x,O\) 时，提走所有共同正因子，
余下的条件快积分为
\[
     (\det A_b)^{-1/2}
       \left(\mathbb E_{\nu_b}\exp\Big[\sum_j G_{b,j}\Big]
                                      +O(\epsilon_\infty)\right).   \tag{C5}
\]
确实球外用 (C4) 与高斯尾，球内用精确 Jacobian。期望介于
\(\exp(\pm\epsilon\mathcal P)\)。对 \(b\) 的比较将直接在 (C5) 上进行，
无须估计每份共同正因子的大小。
