# 第 112 轮　光锥层的精确计数、移动谱窗与原场检验

沿用[第 107 轮](math_tools/handoffs/2026-12-14/physical-propagate107/README.md)中同群、同一原历史、完整 Gauss 谱、平移标记及共同四体积减法。取 \(u_n=2^nu_0,\ S_*=(4,8,32)\)，\(K_n(t)=K_n(t;S_*)\) 为时间 \(tu_n\) 上相对于本空间首根的全迹。记
\[
 X_n=K_n(1)^2/K_n(2),\qquad
 J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2).
\]
本轮各项均为有前提的推论。特别是 \(X_nJ_n=O(1)\) 仍待从原作用证明。先固定任意有限物理前缀及精度，取所有充分晚的外盒和依该盒而定的充分细原格。沿同一历史先加细再扩盒，所用实表与[原相传递](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)均保留上游条件。没有推出无条件的质量间隙。

## 1　固定质量平方窗

假设 \(X_nJ_n=O(1)\)，立方首指数 \(b_n\to0\)。先按[第 110 轮](math_tools/handoffs/2026-12-15/physical-cone110/README.md)形成同一剩余聚点 \(G\)，然后才改变纵向长度、整数动量、热时长和能窗。固定空间 \((x,Y,Z)\)，纵整数 \(m>0\)，两根旁观整数 \(h\in\mathbb Z^2\)，\(P=2\pi m/x,\ a=E^2-P^2\)。\(a\) 含旁观动量。这里的剩余谱是减去共同项后的正能量列，与指定相中的粒子谱须分开。

* [光锥层 (L1)–(L5)](math_tools/handoffs/2026-12-15/physical-light112/LIGHT.md) 将 K61 的上、下端收成同一等式。先保留纵长变化的同号差，再在小热参数上相消。对于 \(u=2\pi m/S,\ v=S(E-P)/(2x)\)，[联合极限 (L6)–(L10)](math_tools/handoffs/2026-12-15/physical-light112/MEASURE.md) 给 \(S^{-2}\sum_{i:h_i=h,m_i>0}\delta_{(u_i,a_i)}\to 2u\,du\,d\omega_h(a)\) 于 \(u>0\)，\(\omega_h\) 为原长轴的阈值测度。固定的质量窗可用，不需要假设窗高随动量增长。
* [算术 (L11)–(L13)](math_tools/handoffs/2026-12-15/physical-light112/ARITHMETIC.md) 和[零旁观行 (LA1)–(LA7)](math_tools/handoffs/2026-12-15/physical-lightaudit112/README.md)给出单个整数的上端及平均绝对误差。预测的每个 \(m\) 的质量测度除以 \(S\) 后为 \(4\pi u\,\Omega_{h,m}\)。在 \(h=0\) 行须保留全部公因子。纵整数的偶奇分量即使在只放一个零阈值的核算例中也有 \(17:15\) 的差异。
* [两种纵长 (L14)–(L18)](math_tools/handoffs/2026-12-15/physical-light112/RATE.md) 和[速率 (RA1)–(RA14)](math_tools/handoffs/2026-12-15/physical-rateaudit112/README.md)对全部旁观行及所有纵整数的同号差给出有限尺度估计。固定起点时，要求至少 \(\eta S\) 根在有界层中改变 \(v\) 达固定量的整数至多为 \(O(\sqrt S)\)，其中终点也固定。上端不直接限制某一个预选整数。
* [短区间 (L19)–(L29)](math_tools/handoffs/2026-12-15/physical-light112/WINDOW.md)将平均绝对误差推广到**每个**中心 \(m\asymp S\)、含 \(W\) 个整数、\(\sqrt S=o(W), W=o(S)\) 的纵向区间。两次反演间须先在复时间上消去同面积的公共项。若另无严格初值，由 LA5 后的下端，在 \(h=0\) 和适当的固定窗内，每个这样的区间除 \(o(W)\) 个整数外，每个整数都有至少 \(c S\) 个根。先固定窗再令 \(S\to\infty\)。
* [有序谱 (L30)–(L33)](math_tools/handoffs/2026-12-15/physical-light112/TRAJECTORY.md) 将伸长到 \(rS\) 的根按同一个整数标签下的序号配回。累积律为 \(4\pi\sqrt{p^2+r^2 A}\,\Omega[0,A]\)，其中 \(p=\lim u>0\)。若 \(r\) 从零或一个固定正数增至另一个固定正数，\(h=0\) 且原始阈值非空，则**每个**这样的纵整数都有一批有序根在两端改变质量平方至少固定量。初始纵长为固定值时只对起点缺陷给下端，终点上端为固定量。这里的配对不涉及本征向量。

进一步的[独立反演 (WA1)–(WA15)](math_tools/handoffs/2026-12-15/physical-winaudit112/README.md)先平均伸长量。当起点 \(S^{7/45}=o(x),\ x=o(S)\)，可收窄到含 \(\asymp S^{1/9}\) 个纵整数的区间。固定 \(x\) 时仍用上述平方根条件。[有序根复核 (O1)–(O10)](math_tools/handoffs/2026-12-15/physical-orderaudit112/README.md)还给出 \(z/S\to\infty\) 时所有非零纵整数的热变换。该极限只留下 \(\omega_0\) 的零阈值权，和原热迹二阶零原子应分别看待。

## 2　普通热迹检验

本节用 \(X_nJ_n=O(1)\) 且无严格初值，允许不预设 \(b_n\to0\)。任意固定正紧盒内以同一空间的时长一逆纯度 \(H\) 为基准，\(R(T)=H-K_n(T)^2/K_n(2T)\)，此处两项均按该空间读。若某列有 \(R(T)=o(\min(H,T^2))\)，[移动立方 (B1)–(B21)](math_tools/handoffs/2026-12-15/physical-pdouble112/README.md) 要求对未来层的三向无限压强作折扣后仍有发散下端。只用普通迹时，任意大固定 \(A\) 都有一个有限前缀和常数 \(c>0\)，使
\[
 R(T)\ge\min\{cH,cT^2,A/(\textstyle\sum_{j=0}^k 2^{-j}\sqrt{p_{n+j}^{(x)}})^4\}.
\]
这里 \(p_n^{(x)}=u_n^4P(\infty,\infty,\infty,u_n x)\)，\(x>0\) 固定。进一步的[短时检验 (P1)–(P3)](math_tools/handoffs/2026-12-15/physical-pa112/README.md)给出在合格折扣压强倒数的任意固定倍时间仍须出现的二次下降。倍数不能随层发散。违反必要下端才触发上游严格初值及共同正指数的回传。

## 3　原圆上的两类额外输入

[四方向局部预测](math_tools/handoffs/2026-12-15/physical-erasure112/LOCAL.md)在第 111 轮发散热秩分支上给出 \(O(k^{-4}+\delta)\) 均方差。它需要网格中放得下指定平移。多窗口检验中给定同一分类，再在有真端约束的条件律上比较。对不连通的 \(SU(2)\times S_3\) 有[有限分支反查](math_tools/handoffs/2026-12-15/physical-erasure112/BRANCH.md)，删去整跳时间键后猜中率可低至 \(26/63+o(1)\)。这不排除连通群上更强结论。

[单片固定硬窗](math_tools/handoffs/2026-12-15/physical-fixed112/README.md)保留第 109 轮 \(l=8d\) 的原圆。可在奇方向上改变单片符号，只要给定线性响应不小。用受限弧内的真实热浴和碰墙费用给原热浴单片的充分条件。可逆模型说明两种旧的静态条件均失败时仍可使用新检验。[独立审计](math_tools/handoffs/2026-12-15/physical-bridgeaudit112/README.md)核对了局部预测幂、有限分支和碰墙项。没有把加快更新后出现的硬谱窗直接移回原生成元。

## 核验和来源

在本目录运行 python3 -B check.py。发行物根目录的 replay-all.py 逐份重放。主入口用分数与浮点核查变量代换、除数、复射线、累计计数的两个组成部分，以及按序号配对的方向。有限核查不证明解析延拓、无限极限或物理输入。未另开生产链。公开来源以 2026 年 12 月 14 日的[第 107 轮扫描](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)及[第 109 轮补充](math_tools/handoffs/2026-12-14/physical-drift109/README.md)为准，本轮的新增推导不借用外部谱渐近定理。
