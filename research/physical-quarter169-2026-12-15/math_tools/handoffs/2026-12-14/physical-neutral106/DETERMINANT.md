# 非平凡 \(SU(2)\) 电缝的绝对首项

这里取原群 \(SU(2)\) 和十月实际忠实表示。允许用定义表示给群元写坐标，原作用和颜色度量均不更改。固定正有理空间倍率 \(\mathbf a\) 与有理平移 \(\sigma\)，\(u\downarrow0,\ H=\log(1/u),\ \ell=\log H,\ V_s=\prod a_i\)。按 [JOINT §2](JOINT.md) 的同一物理换算。另用 [R105 SEGMENTS (3)](../physical-segments105/SEGMENTS.md)、[BANDS](../physical-segments105/BANDS.md)、[TRANSFER (18)](../physical-segments105/TRANSFER.md) 的多段输入。公共标量可用 [SCALAR](SCALAR.md) 的树规证明或 [TRANSFER (23)](../physical-segments105/TRANSFER.md) 的矩阵数。有限维计算沿 [R91 SLICE](../../2026-12-13/physical-renorm91/SLICE.md)、[RECTANGULAR](../../2026-12-13/physical-renorm91/RECTANGULAR.md) 和 [R104 小盒稿 §§3–4](../physical-curvature104/README.md) 的同群行符号，在下面重做中心二周期部分。

令 \(z=(-1)^\zeta\in\{1,-1\}^3,\ \zeta\in\{0,1\}^3\setminus\{0\}\)，\(\lambda=\zeta/2\)。\(K_z(r,\sigma)\) 表示 \(u\mathbf a\) 上时间 \(ru\) 的普通首根归一迹，插入 \(V_z\tau_\sigma\)。\(K_{\bf1}\) 是普通迹。令
\[
 \begin{gathered}
 B_\lambda=\frac{V_s}{\pi^2}
       \sum_{j\ne0}\frac{\cos(2\pi j\cdot\lambda)}{|\mathbf a j|^4},
 \qquad
 g_z=2(B_0-B_\lambda)
       =\frac{4V_s}{\pi^2}
          \sum_{j:\zeta\cdot j\ \mathrm{奇}}\frac1{|\mathbf a j|^4}>0,\\
 a(k)=2\pi |k/\mathbf a|,\qquad
 P_z(r,\sigma)=
 \prod_{k\in\mathbb Z^3\setminus0}
       |1+e^{-r a(k)+2\pi i k\cdot\sigma}|^{-2}
 \prod_{k\in\mathbb Z^3+\lambda}
       |1-e^{-2r a(k)+4\pi i k\cdot\sigma}|^{-2}.
 \end{gathered}
\]
两个乘积都计 \(k\) 与 \(-k\)。有
\[
 \boxed{\quad K_z(r,\sigma)
       =\tfrac12 e^{-r g_z}P_z(r,\sigma)(1+o(1)).\quad}            \tag{N56}
\]
适用范围包括任一固定正有理 \(r\)，还包括固定有理步长 \(v>0\) 上的 \(r=kv\)，\(2\le k\le L\ell\)，其中 \(L\) 任意预定，误差对这段一致。固定 \(r\) 可选 \(v=r/4\)。有理平移取任一固定有限组。\(P_z(r,\sigma)\to1\) 当 \(r\to\infty\)。不把本式的相对精度用到 \(r\asymp H^{1/3}\) 或指数长的圆。

## 1　真带核的闭合可同时带中心缝

先以 \(v=1\) 写证明。沿 BANDS §1 原方体和对齐中间格，空间各边为 \(n a_i\)，时间格步 \(nr\)，\(n=\ell^{A+o(1)}\)，\(A\) 预先取充分大。记 \(\epsilon=(\beta_m')^{-1/2}\asymp H^{-1/2}\)，\(y=2+\log b_m\)。高段和粗带仍只在**普通圆**上取得。

把 SEGMENTS (3) 的 \(S\) 取成 \(V_z\tau_\sigma\)。[JOINT §2](JOINT.md) 已核实两端与全部粗化层的变换。对 BANDS 的精确 \(C_y\)，沿整个开路径每一时间片同时乘平坦中心截口，每步时间边不改，空间平移同步重排，故 \(C_{S y}=S C_y S^{-1}\)。反射仅在时间上，故与 \(S\) 交换。粗带好集、间隙局部作用及 \(G(y,y')\) 在该同时变换下不变，因为每个读取球中的平坦中心截口是点规变，按 BANDS (14) 的逐项规变平均使用。无需使 \(S\) 成为对合。于是
\[
       K_{z,N}(r,\sigma)=e_0^r\,\mathcal Z_{z,\sigma}
                             +O_\infty(H) .                        \tag{N57}
\]
这里 \(O_\infty(H)\) 表示小于 \(H\) 的每个固定负幂。\(e_0\) 与无缝时相同。沿尾部的充分大 \(N\) 使用，再在固定 \(H\) 取物理极限。

\(\mathcal Z_{z,\sigma}\) 是将带与空隙的同一局部公式逐个相乘，末带后用 \(S\) 闭合所得的实际有限积分。其四根周期为
\[
       b_i=n a_i e_i\ (i\le3),\qquad
       b_4=nr e_4+\sum_{i=1}^3\sigma_i b_i .
\]
空间三对中心值均为一，\(b_4,b_i\) 的周期为 \(z_i\)。可在闭合带内选一道缝，再把其中一侧作 \(S\) 的变量变换。跨缝读取在时间覆盖格上采用按 \(S\) 延长的边。等价地，在基本域中选一份闭中心二上链 \(\eta\)，在每个局部球内取一份中心一上链 \(d\gamma=\eta\)，用 \(\gamma U\) 的普通公式。两份选择差一个局部点规变，积分每项相同。特别地，小面阈值用**已乘中心价的面**检验。颜色搬运只看伴随表示。没有对原扭曲积分假设一套独立的有效作用，(N57) 的绝对误差来自无缝的二段和四段数据。

## 2　只有四个孤立的平坦类

设 \(H_i\) 为基准点的四根圈。已乘中心的小面都等于一时，基本圈关系为
\[
    H_i H_j=H_j H_i\quad(i,j\le3),\qquad
    H_4H_i H_4^{-1}=z_i H_i .
\]
取 \(\zeta_s=1\) 的一个 \(s\)。则 \(H_s\) 与 \(-H_s\) 共轭，故迹为零。共轭到 \(I=\operatorname{diag}(i,-i)\)，其余空间圈都在同一对角环面。\(H_4\) 必为非对角 Weyl 代表，再用该环面的共轭使 \(H_4=J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\)。于是 \(H_i\) 在 \(\zeta_i=0\) 时为 \(\pm1\)，在 \(\zeta_i=1\) 时为 \(\pm I\)。固定 \(H_s=I\) 后另两条轴的两个符号各自自由，合四类。共同稳定子仅 \(\{\pm1\}\)。沿原中心群的这些符号不可在 Gauss 积分中再除掉。

在斜环面上给定上述四元组确实得到一份平坦背景。取基本域，用每条边跨过的周期数将四个 \(H_i\) 的幂按固定次序相乘。每个小面只差一个中心符号。其二上链是闭的，在基本二圈上恰为所列交换子。与所需 \(\eta\) 之差是上边缘，沿边乘中心使两者相同。余下平坦一上链可用来把四条根圈的符号也调到指定。固定二上链后，以树换元，基本圈给定即唯一到点规变。

伴随颜色是三根独立实线。其四维扭角模 \(2\pi\) 为
\[
        2\pi(\lambda,0),\qquad
        2\pi(\lambda,1/2),\qquad
        2\pi(0,0,0,1/2).                                         \tag{N58}
\]
可在虚四元数的 \(I,J,IJ\) 三方向上直接核对。没有共同不动方向，因此没有谐模。给定非平凡缝时，这一点改变了整个积分的阶。

### 小面域没有漏图

在 \(\mathcal Z_{z,\sigma}\) 保留的阈值内，全部中心修正小面距一至多 \(\epsilon\ell^P\)，某个固定 \(P\)。树路径和实际根圈的添边闭路均可用 \(\ell^{O(1)}\) 张单位面换序，因整盒格数至多 \(\ell^{O(1)}\)，\(r\le L\ell\)。例如提升到坐标格后先扣四根基本圈各自的总次数，再按坐标顺序交换相邻步并消回步，面积至多路径长度的平方。中心符号按同一二上链逐张相乘。故四元组满足上述关系至 \(\epsilon\ell^{O(1)}\) 误差。

这一误差线性控制到最近的精确类的距离。交换子对数的微分按伴随颜色分开，是乘以向量 \((e^{i\phi_j}-1)_j\) 的外积，其核恰为共同共轭方向，因为每种扭角非零。沿轨道法切片用有界左逆及二阶余项，得到局部线性界。四个轨道紧而不交，其余闭部由紧性排除。规到同一树后，逐边路径比较给到相应精确背景的 \(\epsilon\ell^{O(1)}\) 误差。反向，小的固定多项式高斯球内用原小面截断，只需核实其高斯尾，见下节。

## 3　无谐模的横向行列式

取其中一个平坦背景 \(B\)，\(V=n^4 r V_s\)。记 \(D_B,d_B\) 为按其伴随的点边、边面微分。因伴随背景严格平坦，\(d_BD_B=0\)。在 \(\mathcal D=(D_B\mathfrak g^V)^\perp\) 取边变量 \(X\)，以 \(U=\Omega\cdot(\exp X\,B)\) 为坐标。此处 \(\dim\mathcal D=9V\)，\(D_B\) 的最小奇异值至少 \(c/(n(1+r))\)。理由是 (N58) 的联合 Fourier 基，任一非零扭角的周期配对给此下端。对 \(D_B\) 和 \(d_B\) 不再删模。紧轨道的局部切片有逆多项式半径，如 [SLICE (L2)](../../2026-12-13/physical-renorm91/SLICE.md)。具体地，线性逆范数和二阶导数均为 \(\ell^{O(1)}\)，上节误差给存在性。两个小表示相遇时，根规变将同一四圈搬到 \(\epsilon\ell^{O(1)}\) 以内，距共同稳定子至多此阶。沿树递推再用局部唯一性，恰只留两份常中心歧义。

用点概率 Haar \(d\Omega\)，按该页 (L3)，该类的体积元为
\[
         \tfrac12 j_0^{3V}(\det\Delta_B)^{1/2}
                             (1+o(1))\,d\Omega\,dX,
                  \qquad \Delta_B=D_B^*D_B .
\]
这里 \(j_0\) 是按原颜色度量的概率 Haar 在一处的密度。可直接在 \(X=0\) 取垂直的点、横向微分，Jacobian 为 \(\sqrt{\det\Delta_B}\)，乘边 Haar 和点 Haar 的比 \(j_0^{4V}/j_0^V\)，再除有限稳定子二。没有连续稳定子的体积因子。

按 [BANDS (14)](../physical-segments105/BANDS.md) 和 [R105 AUDIT (A1)](../physical-momaudit105/AUDIT.md)，被积权在截断内为
\[
         \exp[-\langle X,d_B^* M_B d_B X\rangle/(2\epsilon^2)]
                                      (1+o(1)),
\]
\(M_B\) 为原同层直接项及完整行平方。所有字在读取球内去中心后展开，背景项为零。指数余项及 Jacobian 对数余项至多 \(H^{-c}\ell^{O(1)}\)，取某个 \(c>0\)。截长与完整行的差按原槽指数尾支付。线性逆及 \(M_B^{-1}\) 只损失 \(\ell^{O(1)}\)。足够大的 \(\epsilon\ell^{P'}\) 横向球外高斯质量趋零。在球内 \(d_B X\) 每坐标的方差至多 \(C\epsilon^2 y^C\)，由 \(M_B\succeq y^{-C}I\)。原好面阈值均至少 \(c\epsilon\ell^{P_0}\)，\(P_0\) 可预先充分大，\(y=\ell^{o(1)}\)。对 \(\ell^{O(1)}\) 个面求并，二阶边误差仅 \(O(\epsilon^2\ell^{O(1)})\)，故小面截断确实只去掉 \(o(1)\) 的高斯质量。这里用相对估计，不靠在一张小扭曲配分上套普通归一的 \(o(1)\)。

置 \(A_B=d_B^*M_Bd_B+D_BD_B^*\)。在纵向和横向正交分解后，该类的高斯积分为
\[
   \tfrac12 j_0^{3V}(2\pi\epsilon^2)^{9V/2}\,
                 \frac{\det\Delta_B}{\sqrt{\det A_B}}(1+o(1)).
\]
四类的伴随扭角都相同。记 \(f(p)\) 为 R91 的每色 \(\log\Delta-\frac12\log\det A\)，以及
\[
      F_V=j_0^{3V}(2\pi\epsilon^2)^{9V/2}e^{3V\int f}.
\]
于是
\[
    \frac{\mathcal Z_{z,\sigma}}{F_V}
       =2\exp\!\left[\sum_{\phi\text{ 如 (N58)}}
                     \big(\Sigma^\phi f-V\!\int f\big)\right](1+o(1)).
                                                                     \tag{N59}
\]
\(\Sigma^\phi\) 是按含扭角的实际四周期格取和。

## 4　时间乘积、系数与原首根

对一种颜色写 \(\phi=2\pi(\lambda',b)\)，在空间 \(k\in\mathbb Z^3+\lambda'\)，时间相位为 \(2\pi(b-k\cdot\sigma)\)。有
\[
 \Sigma^\phi f-V\!\int f
   = r B_{\lambda'}
      -2\sum_{k\in\mathbb Z^3+\lambda'}
            \log |1-e^{-ra(k)+2\pi i(b-k\cdot\sigma)}| +o(1).
                                                                     \tag{N60}
\]
这里 \(k=0\) 只在 \(b=1/2\) 时出现。

给出增长时长下的误差核对。先令 \(\Delta(p)=\sum_i|e^{ip_i}-1|^2\)。按 [R104 (8)](../physical-curvature104/README.md)，\(f+\log\Delta\) 在零处值为零，零至五阶导数按 \(C y^C|p|^{1-j}\) 估计。在半径 \(1/n\) 截成零，改变的格点至多 \(C(1+r)\) 个，积分乘体积的损失同样至多 \(C(1+r)y^C/n\)。第五阶导 \(L^1\) 界为 \(C y^C(1+\log n)\)。任一格周期 \(Bj\) 满足 \(|Bj|\ge c n|j|\)，因为 \(r\ge2\)，\(\sigma\) 固定。Fourier 取和的总误差至多 \(C(1+r)y^C(1+\log n)/n=o(1)\)。

对 \(-\log\Delta\) 作完整 \(nr\) 个时间频率的乘积，正是 [RECTANGULAR §§1–2](../../2026-12-13/physical-renorm91/RECTANGULAR.md) 的 \(-nr\,\omega(p_s)-2\log|1-e^{-nr\omega(p_s)+2\pi i(b-k\cdot\sigma)}|\)。真空项的 Fourier 系数为 \(-1/(\pi^2|l|^4)+O(|l|^{-5})\)。后一误差可由其 (E4) 证明中再多积分一次得到，减掉截断的 \(|p_s|\) 后，五阶弱导在零处至多 \(C|p_s|^{-2}\)，可积，第四阶边界项为 \(O(\rho)\)。故真空项的总误差 \(O(r/n)=o(1)\)。热项用 \(|n\omega-a(k)|\le C|k|^3/n^2\) 于小波数、以及 \(n\omega\ge c|k|\) 于基本域内全部波数，非零模指数尾可和。零空间模直接给 \(-2\log2\)。由此得 (N60)。

在 (N59) 中把两种空间扭角 \(\lambda\) 的时间乘积相乘，得 \(P_z\) 的第二项。空间扭角零的一种给 \(P_z\) 的第一项及零波数因子 \(1/4\)。因此
\[
       \mathcal Z_{z,\sigma}/F_V
                 =\tfrac12 e^{r(B_0+2B_\lambda)}
                                      P_z(r,\sigma)(1+o(1)).
\]
系数 \(1/2\) 是 \(4/2\) 再乘 \(1/4\)，不能把该扭曲迹解作每个时间方向都有半份真空。

最后 [SCALAR](SCALAR.md) 给
\[
     e_0^r F_V=\exp[-3r B_0+O(r\ell^{-2})] .
\]
若直接使用矩阵输入，此处对数误差写作 \(O(rH^{-1/3}+r y^C(1+\log n)/n)\)。后一项来自精确格频率换成连续 \(B_0\)，在本层不能将其默认并入前项。\(r\le L\ell\) 时误差趋零，主项下端为 \(c H^{-L g_z}\)，足以支付 (N57) 的绝对误差。\(v\ne1\) 时以 \(vu\) 为单位，用 \(\mathbf a/v\) 和 \(H-\log v\)，\(B_\lambda,a(k)\) 都乘 \(v\)。这证明 (N56)。原电扇区、无缝与带移位的后果见 [SPLITTING](SPLITTING.md)。
