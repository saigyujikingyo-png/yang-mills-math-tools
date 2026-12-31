# 第 300 轮独立核对

核对对象为 [SliceInversion300](Slices.md) 的五份正文、脚本和输出。原稿主结论 SI2a、SI14、SI17–18、SI21–22 在所列固定几何与原峰前件下可保留。合订稿已采纳三向系数加强。没有得到实际 Wilson 反向上端。

## 合订口径与原稿勘误

* [Layers](Layers.md) 等引第 291 轮的 D12–49 应按合订后的 IQ12–49 标号，尤其 [IQ13–14](../physical-regulator291/Mask.md)、[IQ25–27](../physical-regulator291/Budget.md)、[IQ43–49](../physical-regulator291/Fixed.md)。引用第 296、297、299 轮时换成各自合订路径。SI14 的环片依据直接引 [TR3–5](../physical-relay290/Traverse.md) 及 [CC1](../physical-relay290/Triple.md) 即可。CT15–17 讨论跨圆似然。
* [Tests](Tests.md) 首段二向原费用的等号须补 \(r_y=d_y=1/(4M)\)。若 \(k_y=4\) 但 \(r_y<d_y\)，用 \(s_2(r_y)\)。第三向只有 \(k_z=4\) 恰用原 FX25 邻距，否则应写 \(e_{3,\delta}(d_z)\)。对等间隔网，错位份数取相容二幂。三向的 \(y\) 簇只要求步距相容。CY21 两时距还应写明 \(g_0,g_1\ge4\) 和[非对称两片读法](../physical-cylinder296/Delay.md)。SI17 的 \(k=1,l=8\) 单用 SR7–10、SR27，不调 IQ12 的 \(l\ge12\) 版本。
* SI7 是硬码本版 SI5 的必要条件。只有平均互信息预算时保留 Jensen 版，不能直接声称样本正超额趋零。SI19 的 \(E_\mu\min_\ell\) 精确平移等号需同形菜单及平移反射协变的联合重抽。SI20 的 \(\mathcal E(Z)\) 是给壁后的条件均值 \(\beta^2 E_p|m-\bar m|^2/4\)，详见 [CF15](../physical-collar299/Force.md)。
* 所有位置先在每层列定，固定整步分母、菜单、网数和正缝，原外盒内相容细限、同提取扩外盒，再过物理峰列，最后增 \(k_x\) 或倍增次数。全格点平均只共同平移整份已列布局，正部用凸性，重复位置复用重抽。加大 \(k_x\) 时色表可换，SI18 可先对每个 \(k_x\) 作 SR22–24，最终读数与色表无关，故直接送 \(k_x\to\infty\)。SI17 若要求同一指定表才用 CY21。尚不能把固定正缝上的 \(O(T+L)\) 直接用于随层收窄的布局。

## SI2a 和整圈上截

在 SI1 用补字 \(W'\) 还原 \(J\)，比较积码和 IQ48 的误差与选择规则无关。\(F_s={\bf1}_{\bar a_s>\rho b_s}\) 为同一份掩码，须在不同 \(v\) 上复用。写 \(C_v=(O_v,M_v)\)。给 \(C_v\) 后 \(D_v\) 与原场独立，但可能与掩码相关。此时
\[
 i_P(W:D_v\mid C_v)+i_P(\mathcal X:D_v\mid C_v,W)
 =i_P(W:D_v\mid C_v,\mathcal X).
\]
右边上端均值至多 \(n\log2\)，左边第二项负部均值至多一。即使摘要私币彼此相关或被掩码看到，这份费用仍为 \(o(b)\)。SI2a 两项可同时用。积分先截有限 \(z\) 再用 IQ47 的尾，避免把与 \(z\) 无关的 \(o(1)\) 积到无穷。

对 [SI9](Geometry.md) 给一个有限格常数。写 \(d=-\log\mu(E)\)、\(\epsilon_b=E_P(\Gamma-b)_+\)，一项增量差记作 \(\Delta\)。两个逐点上端为
\[
\begin{split}
 \Delta&=\Gamma-i_P(W:C)-i_P(W:\mathcal X\mid C,A)-i_P(W:A\mid C,D),\\
 \Delta&= i_\mu(A:B\mid Z)- i_\mu(A:C'\mid Z)-i_\mu(A:B\mid C,D)\\
 &\quad +[i_P(A:D\mid C)-i_\mu(A:D\mid C)]-i_P(A:D\mid C,W).
\end{split}
\]
第一行对超额付 \(\epsilon_b+3\)。第二个上端中，换律两项正号各至多 \(d\)，两项反号各付一，两个 \(\mu\) 负部各付 \(e^d\)，最后负部付一。取两上端的小值，再从真密度换成未筛选重抽付三，给
\[
 E_P(\Delta-S_\alpha)_+\le\epsilon_b+9+2d+2e^d .
\]
所以 SI9 全式正差至多 \(1+\#\{\alpha\}(\epsilon_b+9+2d+2e^d)\)。第三向从扩大内部换回 \(U_\delta\) 每处再付 \(e^d\)。\(\Gamma\le-\log P(J)\) 对由整字产生的模拟记录成立，SR27 直接给 \(\epsilon_b=o(b)\)。不需要把模拟整字硬截到 \(2L\) 段，也不能仅凭 \(E\Gamma\le b\) 替代正部条件。

按 [SR16](../physical-relay290/Grid.md)，令 \(u=1+\kappa_x/N\)，对任意固定 \(j\) 有
\[
 a_1\le u^{-j} a_{2^j}+(1-u^{-j})\,2\mathscr R_\mu/\kappa_x+o_j(1).
\]
先过原限序再增 \(j\)。由 [SR24](../physical-relay290/Readout.md)，两支权重相加为一，两小区各用一次，故 SI18 是 \(4/\kappa\)，二向 \(16/3\)。还可把 SI17–18 中的 \(\mathscr R_\mu\) 换成 \(E_\mu[(1-\mathcal F/L)\mathcal R]\)，因为 \(\mathcal R\) 对固定 \(M\) 一致有界，TR4 给出 \(E_P\mathcal R=2E_\mu[(1-\mathcal F/L)\mathcal R]+o(1)\)。筛选只作首样本权，不能改重抽分母。

## SI12 保留一组配对可改进三向系数

固定 \(X=X_0\)、一套实际 \(Y\) 和共同内部 \(\mathbf U=\bigcup_c U_c^*\)。记 \(I_X=i_P(W:X)\)、\(J_c=i_P(W:Y\mid X,U_c^*)\)、\(J_*=i_P(W:Y\mid X,\mathbf U)\)。SI12 的总相关估计先给
\[
 \sum_c i_P(W:X,Y,U_c^*)-i_P(W:X,Y,\mathbf U)
 \precsim (k_z-1)I_X+\sum_c J_c-J_* .
\]
固定一份 \(c=1\)。令 \(C=(X,U_1^*)\)、\(D=\mathbf U\setminus U_1^*\)。若 \(S_2(X,Y)\) 表该套网的第二向费用之和，未除以 \(b\)，则
\[
                  J_1-J_*\precsim S_2(X,Y).
\]
证明用上节第一行使 \(J_1-J_*\) 上截到 \(b\)，同时它至多为 \(i_\mu(Y:D\mid C)\) 加换律及一个负部。普通 \(S^{(2)}\) 直接按每张私墙展开后用 SI8。短矩形时只扩大这份 **\(\mu\) 下的正项**，将 \(Y\) 扩到 \((U_e,A_1,\ldots,A_m)\) 如 SI11。扩大付一个负部，首项满足
\[
 I_\mu(U_e:D\mid X,U_1^*)\le I_\mu(U_e:\mathbf U\mid X)=O(T+L).
\]
由 [FX12](../physical-flux297/Collar.md) 先沿 \(x\) 隔开 \(X\) 与 \((U_e,\mathbf U)\)，再沿 \(y\) 隔开 \(U_e,\mathbf U\)。其余各项用短侧壁的 SI8。将总正项截到 \(b\) 后用正截断次可加，按原核重抽，得到上式。固定有限菜单可照原稿取每处最小。偏心边带时 \(\mathbf U\) 包含内侧短壁，仍在相同的 \(x,y\) 留缝内。全程未把第二向额外短壁加进第三向的条件。

剩余 \(k_z-1\) 份 \(J_c\) 各用 SI11。对 \(y,z\) 平均得到
\[
 \langle i_P(W:G)\rangle_{y,z}
 \precsim (1-\kappa')\Gamma+\kappa' I_X+b(\mathcal R_2+\mathcal R_3),
 \qquad \kappa'=(1-1/k_y)(1-1/k_z).
\]
以下第一向和缺口步骤照旧。四份错位时 \(\kappa'=9/16\)，SI18 的三向总费系数 \(64/9\)，原式为 \(8\)。这也允许两向各两份错位。该改进只针对目标泄漏，FX25 的 \(r_{3,\delta}\) 不由此消失。

## 偏心内区与间距

原稿 \(y\) 侧偏移 \(t=j d_y\) 时，两侧边带宽度正是 \(\delta/2-t,\delta/2+t\)，\(x\) 两侧都是 \(\delta/2\)。\(k_y d_y<\delta/4\) 保证最小宽度大于 \(\delta/4\)。第三向按全部偏移平均，不能把期望一律换成同心试验。按边支架先给内外短壁，再给两端私边。第三向两臂由 \(z\) 反射联系，不依赖 \(y\) 同心性。

可进一步放宽第二向试验。设 \(s=(k_y-1)d_y\)、\(r_y\le d_y\) 且 \(s+r_y<\delta\)。以基准方格 \([0,w]^2\) 计，把共同闭矩形改为
\[
 D=[\delta,w-\delta]\times[\delta,w-\delta+s].
\]
对每个 \(0\le t\le s\)，闭矩形包含实际 \(U_\delta\)，到实际两张 \(y\) 墙的距离为 \(\delta-t,\delta-s+t\)，均大于 \(r_y\)。SI11 用到的实际条件就是内部留在试验外。短矩形同用此布局时再要求 \(r_2<\delta-s\)。取 \(r_y=d_y\) 便允许 \(r_y<\delta/k_y\)，四份时比原稿的 \(\delta/16\) 宽。此变式保留正缝，不能恢复原三向布局的 \(1/(4M)\)。

## 复算

本目录运行

~~~sh
python3 -IB first.py
python3 -IB recheck.py
~~~

原版输出逐行相符。[独立脚本](recheck.py) 验证 256 条两份摘要共同后选掩码的有理数记录，64 项私币比大于一。56 条筛选表内 \(\Gamma\)、真墙分数及增量差各有 28、28、20 条触发截断。原内区及放宽版共核对 3072 个闭边支架。脚本检验有限恒等式和位置，不执行 Wilson 生产测量。
