# 第 105 轮独立复核　两段、四段带值与长圆

2026 年 12 月 14 日。审核 [SEGMENTS](../physical-segments105/SEGMENTS.md)、[BANDS](../physical-segments105/BANDS.md)、[TRANSFER](../physical-segments105/TRANSFER.md)、[PRESSURE](../physical-segments105/PRESSURE.md)、[SPLIT](../physical-segments105/SPLIT.md)。沿用 [R91 来源表](../../2026-12-13/physical-renorm91/SOURCES.md)、[R104 FOLD](../physical-bend104/FOLD.md)、[小盒稿](../physical-curvature104/README.md) 所列的原历史、裸参数对齐及条件积分估计。本次按纸面推导复审应用处，并核对十月原件中的相关定义。矩阵稿 (M2) 的证明及更早的完整单步构造列为输入，未作新的 Lean 编译。

**判断。** 在所列输入下，(1)–(33) 的传递、几何和限序成立。抽象 (2) 中的 \(G\) 已明写为乘积 Borel 可测，并固定 \(G(y,\theta y)\) 等沿图的版本。完成测度下只给一个核等价类不足以作这个限制。实际带值由显式正密度和积分定义，满足此条件。

* §1 把抽象小误差的四次根收紧到平方根，给出允许平均误差的版本。只查两只短圆的整表全变差会漏掉一项，§2 的五段反例量出这个缺口。
* §§3–6 核对真实密度、同一时钟、压强的分母、两次极限和连通群电通量。
* [COMPONENTS](COMPONENTS.md) 在固定正时间的矩阵分图输入下，把最低簇劈裂上端推到 \(\operatorname{Ad}K_f\) 可以不同的所有群。新步骤是用空弧的块 Gram 阵控制带核，再按有限分支群的投影取差。该文不要求带核有实谱。
* [RATE](RATE.md) 另选中间格，重算读径、交换与逐点尾部，给出 \(uH^{1/3}E_\nu\le\exp[-M^{1/25}]\)，其中 \(M=\exp[(\log\log H)^2]\)。这一步使用矩阵稿容许 \(n=\beta^{o(1)}\) 的 (M2)，与 (25) 的两次实运行配准无关。
* [ENERGIES](ENERGIES.md) 用有限群投影和行列式处理任意固定有界能窗。若 \(G=SU(3)\rtimes C_2\)，每个复共轭偶、奇矩阵能级对应的组大小分别为 14 和 13。
* §7 补核 [MOMENTUM](../physical-segments105/MOMENTUM.md) 的共同周期选择，并给出固定阶动量与时间导数的上端。

## 1　平方根上端和可用的平均精度

沿 SEGMENTS 的记号，令 \(D_0=1+\int a_y\,dy\)。只需 \(C_y\) 的核非负，各核具有联合可测版本。在 \(Y\) 上记
\[
  \rho_y=C_y^* C_y/a_y^2,\qquad \sigma_y=C_y C_y^*/a_y^2,\qquad
  p_y=1-\operatorname{Tr}\rho_y^2 .
\]
两算子都是正的迹一算子。若最大特征值为 \(s_y\)，则 \(1-s_y\le p_y\)，因为 \(\sum\lambda_i^2\le s_y\sum\lambda_i\)。对一对相应非负右、左奇异向量 \(v_y,u_y\) 有
\[
 \|\rho_y-v_yv_y^*\|_1=\|\sigma_y-u_yu_y^*\|_1
      =2(1-s_y),\qquad
 \|C_y-a_y u_yv_y^*\|_2^2\le 2a_y^2 p_y .
\]
取 \(\rho_y\) 迭代常数一后归一所得的非负 \(v_y\)，再取 \(u_y=C_yv_y/(a_y\sqrt{s_y})\) 即可。最大特征空间含非负向量，因任一实最大本征向量取逐点绝对值后 Rayleigh 商不会变小，故此空间对常数一的投影非零。幂迭代在紧算子上收敛，给可测选择且与每个空间置换交织。逐点 (2) 还给 \(s_y>1/2\)，故此时首向量唯一到符号。

关键是保留两个正算子，直接计算
\[
 \left|\frac{\|C_y C_z\|_2^2}{a_y^2a_z^2}
                  -|\langle v_y,u_z\rangle|^2\right|
    =|\operatorname{Tr}(\rho_y\sigma_z)-
            \operatorname{Tr}(v_yv_y^* u_zu_z^*)|
    \le 2(p_y+p_z).                                               \tag{S1}
\]
相对误差为 \(\eta\) 的 (2) 给 \(p_y\le C\eta\)，
\(M_{yz}\le 2 b_y^2 b_z^2\)，从而
\[
       |L(y,z)^2-\widetilde G(y,z)^2|\le C\eta a_y a_z,\qquad
       \|L-\widetilde G\|_2\le C D_0\sqrt\eta .
\]
这里 \(\widetilde G=G\sqrt{d_z/d_y}\)。仅用正根及无除零的平方差。也允许 \(G(y,z)=0\)。

更一般地，任取沿闭环相消的同一正对角校正 \(\widetilde G\)，要求与所用空间置换相容。置
\[
 \begin{split}
  \Delta&=\int_Y a_y p_y\,dy,\qquad
  \tau=\left\|\int_{Y^c}C_y\,dy\right\|_2,\\
  J&=\int_{Y^2}\left|
        \frac{\|C_y C_z\|_2^2}{a_y a_z}-\widetilde G(y,z)^2
                      \right|\,dy\,dz,\qquad
  e=\tau+\sqrt{D_0\Delta}+\sqrt J .
 \end{split}
\]
由 (S1) 可得 \(\|L-\widetilde G\|_2^2\le4D_0\Delta+J\)。记 \(R_y=a_yu_yv_y^*\) 于 \(Y\)，在外取零。逐核取绝对值，Cauchy 给
\[
 \left\|\int |C_y-R_y|\,dy\right\|_2\le \tau+\sqrt{2D_0\Delta}.
\]
此处 \(\tau\) 使用 \(Y^c\) 上的非负性，保留了先积分再取范数的次序。

若 \(kD_0 e\) 足够小，则 (19) 左侧至多 \(CkD_0e\)。证明如下。\(Q,\int R_y dy\) 的算子范数至多 \(1+Ce\)，任意非空混合乘积在 \(k\) 以内的 Hilbert–Schmidt 范数至多 \(C D_0\)，只把一项按这个范数估。将 \(C_y\) 逐个换成 \(R_y\)，每次对核先取绝对值，再把各标记积分。通过迹的循环性和空间平移交织，剩余 \(k-1\) 项是上述混合乘积，故总误差至多 \(CkD_0e\)。

再由 \(L^i=B_0(AB_0)^{i-1}A\)，\(1\le i\le k\) 时 \(\|L^i\|_2\le C D_0\)。对长至多 \(k\) 的所有非空 \(L,\widetilde G\) 混合乘积取 Hilbert–Schmidt 范数与一的最大值 \(M\)。逐项换为 \(L\)，纯 \(L\) 前缀按算子范数，变化项按 Hilbert–Schmidt，后缀按算子范数，得 \(M\le C D_0+C k D_0 e M\)，所以 \(M\le C'D_0\)。在闭环的绝对差中每次只变化一项，余下 \(k-1\) 项由同一上端控制。两核均非负且 \(\||L-\widetilde G|\|_2=\|L-\widetilde G\|_2\)，故仍得 \(C k D_0 e\)。这里的结论直接对整条标记记录成立，不从矩形事件拼全变差。当 (1)、(2) 中各误差至多 \(\eta\) 时，\(e\le C D_0\sqrt\eta\)，所以
\[
 \boxed{\quad \text{(19) 左侧}\le C kD_0^2\sqrt\eta,\qquad
                      kD_0^2\sqrt\eta\le c .\quad}                 \tag{S2}
\]
平均量 \(\Delta,J\) 仍取自重合图上的四段表，不能用短圆整表的积分误差直接替换。

## 2　两个独立的反向检验

**平方根不能普遍再提高。** 三个标记等概率，\(\theta\) 恒等。在实二维正交坐标上取
\[
 u_1=(1,\eta)/\sqrt{1+\eta^2},\quad
 u_2=(\eta,1)/\sqrt{1+\eta^2},\quad u_3=(1,1)/\sqrt2,\quad
 C_i=a u_i u_i^*,\quad r=2\eta/(1+\eta^2),\quad a=3/(2+r).
\]
这是两点等概率空间相应的正交归一基表示。\(Q=\sum C_i/3\) 的首根一，另一根 \(a(1-r)/3\)。在精确的 \(a\langle u_i,u_j\rangle\) 上仅把 \(12,21\) 两项换成 \(a\sqrt\eta\) 得 \(G\)。核严格正，\(b_i=a\)，(2) 成立，因为 \(|\eta-r^2|\le\eta(1+\eta)\)。当 \(0<\eta\le1/16\)，三段闭迹差为
\[
  \frac{a^3}{27}\left[6(\eta-r^2)+3(1+r)(\sqrt\eta-r)\right]
          \ \ge\ \sqrt\eta/18 .
\]
除以 \(\sqrt\eta\) 后趋于 \(3/8\)。三段已见此障碍，长幂不必介入。

**两张整表足够接近仍可失效。** 真空间只有一点，\(C_y=Q=1\)。标记有一个大原子及两组各五个小原子 \((s,i)\)，\(s=\pm1,\ i\bmod 5\)，每个小原子质量 \(p\)。大原子固定，\(\theta(s,i)=(-s,-i)\)。令 \(G=1+p^{-1}\) 于 \((s,i)\to(s,i+1)\)，其余取一。满足反射，\(b_y=1\)，\(z=\theta y\) 的纯度数据完全正确。展开每个环权。长 \(k<5\) 时，任一非空真子集的跳边若有 \(r\) 个连通段，则该项的积分为 \((10p)^r\)，全部边都跳的项为零。因此两段和四段的未归一整表 \(L^1\) 误差各不超过 \(150p\)。五段全部跳的那项恰为 10，故长圆误差至少为 10。取 \(p=2^{-h}\) 即给任意幂精度的反向对照。坏的是 \((y,z,\theta z,\theta y)\) 的混合表。这里甚至 \(\|G\|_2\) 一致有界。

## 3　实际带值、许可和分母

**格与反射。** 固定历史可直接用十月 FullVolume/Cross 的 Run.kit 和 Roost/Foundry 的 Factor.floor，后者为 Pane/Divisors 中的 AsDivisors。令 \(L_0\) 是所有空间、两只短圆和所需固定有理时长的分子公倍数，再令 \(R\) 为相应各倒数整除数的十六倍公倍数。每个 \(d_i\) 整数，故所有切片和反射中心均对齐。固定 \(p\) 后选择 \(m\)，在两只短圆、每条带及任意后续时长上始终用同一个 \(n_N\) 和 \(T/\lambda\)。空间平移在原格按 \(d_N/d_m\) 倍嵌入。单位弧中留给读锥的每侧余量为 \(1/8\)，[CELLS §1](../../2026-12-12/physical-rg83/CELLS.md) 的几何级数给 \(O((1+J_{m+1})/n)=o(1)\)。

十月 [Branch/Transport](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Branch/Transport.lean#L20-L141) 的偏移、准入、分支质量和规变，配 [Branch/Covariant](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Branch/Covariant.lean#L13-L68) 的整核变换，逐项用在矩形上没有方盒联合分布的额外条件。具体地，改号后每个站点共用**同一份**重排标签，在时间反向边把起终点交换，连接器及噪声同时求逆时价格只作逆与共轭。应急分支的正规化所用计数由同一双射保持。独立重抽每条边的两个端点会改变整个标签和。树规对每一个给定细场都固定粗根，故对每个输出值的密度都等于不作树规时的密度。无须让胞树在反射下保形。许可指示只在比较积分时出现，\(C_y\) 中没有这个指示。因而原 Wilson 路径反射给 \(C_{\theta y}=C_y^*\)。\(Sf(x)=f(S^{-1}x)\) 时闭合端是 \(Sy_1\)，这一方向也由逐字复算验证。

**价格。** [R91 DIAGONAL (J2)](../../2026-12-13/physical-renorm91/DIAGONAL.md) 证明中的两端等距映射在两段 \(1/4\) 空弧上给 (10)，见 [COMPONENTS §1](COMPONENTS.md)。尾部 (11) 是自伴失败插入的平方迹，恰为双失败质量。对 (13) 只用无条件概率乘末核的峰值，没有在带固定后继续套用无条件坏胞界。先按 [MULTI §2](../../2026-12-13/physical-renorm91/MULTI.md)、[SHORT (I12)](../../2026-12-13/physical-renorm91/SHORT.md) 把每层的见证从方体搬到固定短盒。有限次四分之一弧的压缩只损失固定根和 \(\exp(C\ell^C)\)，不把顶层格数乘在同一层的所有见证上。前段概率的负对数为 \(M_m\) 的固定正幂，后段可按 \(x_i\) 求和。末核输入超标用 [CELLS (P15)](../../2026-12-12/physical-rg83/CELLS.md)，给定带内的末噪声超标用该边点密度，其余取峰值。三个误差都能压过 \(C n^4\ell\) 和所需 \(\ell^D\)。选择顺序为 \(A,P_0,C_3\)，之后 \(D,P_2,P_1\)。后两项无须小于 \(5A\)。原图内上界的必要小量为 \(\ell^{P_1}\ll M_m^{3/5}\)。真正使用 \(\ell^{P_1}\ll n^5\) 的 [RETURN (56)](../physical-bend104/RETURN.md) 受限入端证明不在此链上。

**(45) 的作用范围。** 本次需要的是 FOLD 的最后一个对数幂边长层。该式下端在方体由最后噪声、真实密度下界得到，再按 (47)–(52) 用从给定末层出发的条件墙记录和重接。其旧场重抽须按本墙的旧史进行，且需要 (49) 后的第二份缓冲。对本次的两只普通圆，所有分支提升均在短轴十分之一内，无需半移正谱。即使 \(P_1\) 很大，固定场下界的负对数仍为 \(\ell\) 的固定幂，低于 \(M_m\)。这里没有把 (58) 的积分版用作 (45)。

**(14)–(17)。** 截断后按原方体所有平移再按时间反射平均，保留了每个读径与截断误差。取空间和时间短格时原锚点恰重复 \(D_*/k\) 次。常数项在两只圆必取同一个 \(c_\square\)。故短盒带密度的分母为 \(Z_k^{\rm W}/(Z_\square^{\rm W})^{k/D_*}\)，乘回 \(K_N(k)\) 后留下 \(\omega_N^k\)。带内因子对半分，跨带因素仅归入它实际接触的一个空段。对 \(y,\theta y\) 而言，每一空段的两张空间端片逐边相同，常置空间边和单位时间边后，所有交界面都是原小面或恒等面。自由边半径 \(H^{-1}\) 的球在 Haar 下损失 \(\exp[-O(n^4\ell)]\)，价损失至多 \(C n^4\ell^{2P_0+C_3}\)，不需 \(P_1\) 进入此指数。因此 (13) 的绝对误差在 (15) 转成 (2) 允许的相对或混合误差。一般 \(y,z\) 间无需有补全的点态下界。

## 4　从有限原格回到真空归一迹

(19) 已在 §1 直接从逐核控制证明。其误差对所有整中间格平移统一，为未归一绝对差。固定 \(k/\beta^{1/3}\) 于正紧集时，按 \(\beta/H\to c_G\) 可用任意固定 \(1/2<P<P_0\) 使 [HEALTH (H3)](../physical-matrixwell105/HEALTH.md) 的 \({\cal D}_P\) 落在 \(\chi=1\) 中。给 \(P_1\) 另加一固定正余量即可从上包住该域。三、四次、loop 和正则项在整个域绝对费用 \(H^{-1/6+o(1)}\)，所以 (21) 成立。对普通圆 \(K_N(k)\ge1\)，以此消去加性误差再取倍时长比。该比值的极限严格正，加上 \(K_N(2k)\le K_N(k)\) 得到 \(K_N(k)\) 的常数上端。按 (23) 的有限次倍增，余项先用同一个 \(K_N(k)\) 上端，再令倍增次数趋无穷，即得 \(H^{1/3}D_N\to c_G^{-1/3}\lambda_0\)。无需以某个渐近真空频率和代替精确 (M3)。

回到物理时间的夹逼只用于没有位移的正谱迹。对固定 \(H\) 的有限多个时长先令 \(N\) 一致充分大，才能与 (R1) 的联合表识别。固定 \(j\) 的极限按权 \(x=e^{-uH^{1/3}E_j}\) 取矩，远离零才除 \(x\)。因此不丢重数。若要把任意空间位移的结果也送到连续谱，需另证位移的共同读数，不能直接对有位移的迹沿时间用单调性。

## 5　压强的 \(1/16\) 和第二个时钟

[PRESSURE (26)](../physical-segments105/PRESSURE.md) 中 \(D_*(\mathbf a)=8D_*(2\mathbf a)\)，故 \(\log e_0\) 的原方体和场无关标量精确消去。M3 的 Haar 与 \(\log\beta\) 两项亦如此。大空间每段时长仍为 \(u\)，于是 \(u^4(8V_s)P(\infty,2u\mathbf a)=b_{\mathbf a}(2u)/2\)。此处的 \(1/8\) 要再乘 \(1/2\)。

对 (27)，单看十月 RG/History 的 Selected.path_shared 只够比较同 \(N,m\) 的不同原周期。两种裸值重用全行系数依赖 [SUFFIX §§2–5](../../2026-12-13/physical-renorm91/SUFFIX.md) 的同一截取，及 [FIVE §2](../physical-returnaudit104/FIVE.md) 的节点量词。原件 [PCalc/Loop](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PCalc/Loop.lean#L73-L99) 的 Kin.path 只按 \(N,m\) 取， [PCalc/Band](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PCalc/Band.lean#L26-L36) 的 bases 令其与实际 recipe 相同，[Shoot/Criteria](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Shoot/Criteria.lean#L67-L79) 的 Lives 在每步固定了 path 与阶段 clip。两次都搬用这一份 Kin 与同一阶段表，且 \(J_m=J_{m+1}\)，\(\log H_*=\ell^2\)，\(n=(\log H_*)^{A/2+o(1)}\)。\(A/2\) 预先足够大时可取同一 \(m,N\)。不要求真实温度或活动相同。若另选路径，即使只差一个趋零误差，也未必给出 (27) 的精度。

[小盒 (78)](../physical-curvature104/README.md) 的第二式含 \(C_{\mathbf a}=-V_s\pi^{-2}\sum_{l\ne0}|\mathbf a l|^{-4}\)，乘 \(V_s\) 后为本次 \(b_{\mathbf a}^{\circ}\)。该式的幂精度在 \(H_*\) 上变为 \(O_\infty\)。矩阵基态能由伸缩满足 \(\lambda_0(2\mathbf a)=\lambda_0(\mathbf a)/2\)，故 (28) 的系数也为 \(15/16\)。迭代到 \(H/2\) 时小 \(o\) 一致，余项按 \(16^{-j}\) 可和。(25) 的符号成立，它不给相邻尺度差的符号。

## 6　电扇区的全部热权

[SPLIT (29)–(33)](../physical-segments105/SPLIT.md) 在其连通群和原热表输入下成立。给出三处额外核对。

1. 展开 \(\eta\) 后，(31) 右边与左边的差为 \(2\langle A-\sum B_f,\sum B_f\rangle_{\rm HS}\ge0\)。这里用核顺序，偶 \(k\) 保证 \(B_f\) 的算子平方根存在。对直和上的 \((z v)_f=U_zv_{z^{-1}f}\)，块行 \(D\) 交织。坐标换成 \(U_f^{-1}v_f\) 后每个字符恰有一份 \(B_1\)。按每个扇区的两笔平方误差计价，若两字符不同，四笔之和不超过同一个 \(\eta\)，Cauchy 给 \(2\sqrt\eta\)。有限秩截断可先用各自的谱截断，以两份截断像的线性和作共同有限维空间。没有要求 \(R_f\) 自身谱非负。
2. 在原格一整条时间线上，各空间轴末切口的乘子保持平坦。提升到每个局部 patch 是点规变，站点质量及端点连接器的质量不变，故交织在保留站点共用时成立。对径片与粗带两端的同步交织、取迹公式和固定形状的极限具体见 [R89 HOLONOMY §§2、5–6，特别是 (H4)](../../2026-12-13/physical-real89/HOLONOMY.md)。该页 §4 给高层平面估计，(H4) 在 §5。对任意固定紧裸位移，只需普通圆的 [R90 THERMAL §1](../../2026-12-13/physical-infra90/THERMAL.md) 与 (H4)，本次只加电缝。给定原盒和可对齐形状，其右端的固定层粗带律全变差收敛，原端与粗端误差随粗层趋高而消失。任一轴的紧集等度连续用 HOLONOMY §6。同整数格上的缝仍为固定中心元，故小盒稿 §1.1 的两次历史配对同样给这份比值的尺度律，不用正下端。再作有限 Fourier 反演即可识别每个物理扇区。
3. (19) 直接比较 \(2k\) 时长上所有不全同和漏标事件。只在该正事件内丢弃三四次、loop 和正则项，损失为乘性 \(1+o(1)\)。FAR 的坏质量仍保持原指数尾。取偶整数 \(k\le tH^{1/3}\) 后用 \(p=tH^{1/3}/k\)，函数 \(x^p\) 在 \([0,1]\) 上的 Lipschitz 常数一致有界。用 \(t/2\) 的两份热权和 Cauchy 得一范数上端。取 [RATE](RATE.md) 的参数，(29)–(30) 及任意固定 \(j\) 的缩放能级之差也可压到 \(\exp(-M^{1/25})\)。这里只改了 (19) 和图外尾的精度，单个矩阵能量的趋同速率没有因此提高。(33) 的另一向还依赖 [COLD (78)](../physical-irfork105/COLD.md)，该独立下端未在这里重证。

## 7　补核同一时钟的整动量读数

[MOMENTUM (34)–(37)](../physical-segments105/MOMENTUM.md) 所用的温度换算成立。此处另取 [HEALTH_PLUS](../physical-matrixaudit105/HEALTH_PLUS.md)、[TWIST_PLUS](../physical-matrixaudit105/TWIST_PLUS.md) 的共同慢域、快协方差和对数行列式为纸面输入。

* [R91 CLOCK §3](../../2026-12-13/physical-renorm91/CLOCK.md) 允许一次取原周期 \(4(M_0+p+1)\)。每个给定 \(H\) 只需有限个 \(p\)，而增长的 \(R_p\) 至多 \(C\ell^2\)。同一辅助历史 \(B\) 相对原历史 \(A\) 的联合表常数若按 \(F_h^B=F^A_{h+\Gamma_{BA}}\) 定义，所需裸位移为 \(a_p^B+c_G\log(R_p/L_0)+c_G H-\Gamma_{BA}\)。这里使用的是 [SCALING §5](../../2026-12-13/physical-renorm91/SCALING.md) 已含两侧锚点修正的常数。\(a_p^B\) 对所有周期有界，见 [R89 LIMIT §2](../../2026-12-13/physical-real89/LIMIT.md)。于是前段 \(R_p d_i\le H^{1001}\)，而 (7) 的 \(n\le\ell^{A+3}\) 对充分大 \(H\) 一致成立。提高一次 \(D,P_2,P_1\) 即能覆盖指定带密度的峰值。固定 \(H\) 后只在 (37) 需要各自的有限个整格闭合角，没有要求所有周期的物理极限收敛速度一致。
* (35) 的每项在读取球局部检查面阈值后可延拓为有界函数。正则项的原掩膜若另测旗，按 RG/Masks 的 inspected 再留一格余量。对给定慢域，(E8) 的 \(\beta\|R_0(x)\|^2\le T\mathcal P\) 和 \(T=\ell^{O(1)}\) 使漏掉的二次项也能逐时间窗口按绝对值相加。在展开指数时每个固定次数只读固定数目的窗口，移动一次空间缝后两份条件高斯的边缘协方差在这些窗口上以算子范数差 \(O_\infty\) 比较。压缩最小根至少 \(\Gamma^{-C'}\)，维数为固定对数幂，故全变差足够。不能只对原非二次项用两次独立的 \(H^{-1/2+o(1)}\) 绝对估计。
* 对每个分母分别在单轴平均，丢失的质量在热谱上非负。用 \(J=\lfloor\ell^2\rfloor\) 时 \(\log\operatorname{lcm}(1,\dots,J)\ge J\log2-\log(J+1)\gg (D+1)\ell\)，足以排除 [小盒 (80)](../physical-curvature104/README.md) 以内的全部非零倍数。

同一论证还有以下推论。对任意固定多重指标 \(\alpha\) 和固定 \(b\ge0\) 整数，
\[
 \sup_{r\ge 2\ell^C,\ \sigma\in(\mathbb R/\mathbb Z)^3}
 \left|\partial_r^b\partial_\sigma^\alpha
           [K_u(r,\sigma)-K_u(r,0)]\right|=O_\infty .
\]
事实上 [CHIRP (13)–(14)](../../2026-12-13/physical-shift87/CHIRP.md) 取 \(T\le1/4\) 并按小盒 §18.2 的振幅上端，给每个本征态 \(|m_j|_\infty\le H^{D+1}e^{9w_j/16}\)，这里 \(w_j=uE_j\)，固定对数幂已由额外的 \(H\) 吸收。故任意固定阶的导数在上述区间可由绝对收敛级数逐项计算。扣掉零动量后，每项至多付一个 \(H\) 的固定幂及 \(e^{(1+9|\alpha|/16)w_j}\) 乘数，余下仍由 (34) 控制。这一推论只涉及物理角标和时间，未微分盒的空间边长。

## 8　离线复算

从项目根执行

    python3 -B math_tools/handoffs/2026-12-14/physical-segaudit105/check.py

只需 Python 3.10 以上标准库，不写文件。可追加十月原件根目录参数，内含 YM/ 与 SOURCES.sha256。按 R91 的根清单哈希核对 14 份原件，固定提交为 3456e5e75cf8d4cd558955a5c7638fba2d68f464。脚本中所有断言用整数或有理数，只有显示三段误差比时转浮点。复算包括 2–4 段非对称核逐记录的三阶空间平移、两种反例、非交换 \(S_3\) 的共享标签噪声与分支群投影、三种有理空间的整除和压强系数。有限组试验只核对相应代数。

最后一项长幂检验的原型为可逆四步链。取 \(\phi=(1,1/\sqrt n,\ldots,1/\sqrt n)/\sqrt2\)，\(T=(I+\phi\phi^*)/2\)，\(Q=T^4\)。标记中间两步的两个端点，吸收离散参考权后 \(C_{xy}=T e_x(T^2)_{xy}e_y^*T\)。按原对称分摊 \(L=B_0A\) 时
\[
 \|L^m\|_2=\|A^*Q^{m-1}A\|_2\ge \|A^*\phi\|^2
   =\sum_{x,y}\phi_x^2(T^2)_{xy}\|Te_y\|/\|Te_x\|
   \ge 3\sqrt n/32 .
\]
只取 \(x=0,y>0\) 即得末式。按 \(\alpha_{xy}^2=\|T e_x\|^2(T^2)_{xy}\phi_y/\phi_x\) 和 \(\zeta_{xy}=\alpha_{yx}\) 分摊时，\(A_1 A_1^*=B_1^*B_1=T^2\)，两侧均为收缩，故新核的 \(m\) 次幂平方范数至多 \(1+n\,16^{-2(m-1)}\)。这解释 [COMPONENTS (A2)](COMPONENTS.md) 的对角校正为何需要单独证明。
