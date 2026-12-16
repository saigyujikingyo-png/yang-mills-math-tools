# 从 (P1) 接到三圆 (7) 的逐环审计

沿用 [AUDIT](AUDIT.md) 的历史和 [CONE](../physical-cone83/CONE.md) 的 \(F,S,S_2,J_R\)。本页只用第 83 轮的 (P1) 作长时间输入，不预设本轮矩形或短时间上端。结论为对任意一支撑相，只要在 \((0,g)\) 有非零投影，就有
\[
              J_R(t)\ge c_g R^3e^{-g t}\qquad(0<t\le R/2) .        \tag{7}
\]
常数与细化阈值可依赖见证、构造、体积提取和 \(g\)。先取本提取中的充分大 \(R\)，再在每个这样的 \(R\) 上取足够细的格，阈值对该盒上整段 \(t\) 同时适用。

## 1　正能量到有界带读数

这里可以不用任何小盒版稠密性或删动量平面的论证。见证词的空间和时间宽度只要是**某个有限常数**，足够后续的 \(O(1+t)\) 布局。

* [EveryPhase/Projection.lean 20–25、89–103](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L20-L103) 给实际附着映射的满射以及物理能量的热核。`Hilbert/Kolmogorov.lean` 33–38、`OS/Schwinger.lean` 78–83 给正时词在反射核空间的稠密张成，`Euclid/Lift.lean` 64–74 给标签代表的分离读数。因此若开窗有非零谱，有一个有限正时词 \(W\) 在更窄的正窗中有谱权。分离点 Gram 连续，若有同时刻点，作微小时间扰动后可取严格有序的词，所有点还可移到某个固定嵌套格。空词只在零能量。这里没有把单个基本场的谱当作所有词的谱。
* 令 \(Y=(1-\tau_1)W/2\)。差的谱乘子在正能上不为零。选闭窗内的非负连续谱测试，写为 \(z=e^{-E}\) 的连续函数，在该相有正值。由多项式一致逼近，逐相反射热矩只用分离词读数即可证明该测试连续。`Phase/Mixture.lean` 80–116 的 `weak, support, receives, barycenter` 给满支撑和精确重心。相空间紧，零时刻总质量由同一词读数连续性一致有界，故测试在混合读数中仍为正。这里不要求该单个相具有正测度。
* 取 \(g'<g_0<g_1<g\)，仍在 \(0<E<g'\) 有混合正质量。把 \(W\) 向正时间平移足够大的固定整数 \(s\)。在新词 \(Y_s\) 上有
\[
         Q_4(Y_s)-e^{-4g_0}Q_0(Y_s)>0,\qquad Q_0(Y_s)>0.
\]
事实上第一式积分的正窗部分至少是正数乘 \(e^{-2s g'}\)，负部分至多是总质量乘 \(e^{-2s g_0}\)。由此只须两处固定时距的有限逼近，无须取随 \(R\) 增长的滤波次数。
* 用 [uv53 §2–§4](../uv53/README.md) 的两类上游接口。`Nonperturbative/Continuum.lean` 给 `PositionsUV ... Sequence.full` 和同表的有序涂抹，`FullVolume/Profiles.lean` 25–36 给固定周期内所有无碰点位置的细格极限。`FullVolume/Discrete.lean` 48–52 与 `FullVolume/Literal.lean` 的 `genuine` 给分离点上一阶差分对所有 \(p\) 的上端。故可用小邻域涂抹、一致 Lipschitz 估计及最后缩小邻域识别大盒提取上的点值。轴坐标相同而点互异时仍适用，未直接调用只含一般位置的结论。
* `Run.again` 返回同一 `family` 的 `Ties.control,tabs,scrim`。由 `Extraction/Center.lean` 的 `Wcmain` 在固定棋盘层 \(J\) 上取得原槽的根上界。使用 `MergeProof/South/Dine.lean` 53 及 `FinalG.lean` 55–72 在取实部**前**的估计，误差按 \(k\) 至多为固定常数乘
\[
               \exp[-(\log d_k)/8+2\,{\rm columnLogs}(k)] .
\]
这里 `Work/D01.lean` 34 的 `columnLogs_le` 和 `Bid/Loan.lean` 130 的 `gainChart` 保证趋零。取 \(J\) 使棋盘室容于各分离槽周围，再固定 \(k\)，最后要求 \(N>k\)。`Overlay/Supplier.lean` 的 `clear_interior` 在每个充分大 \(N\) 上对全部周期成立。`FullVolume/Cohort.lean` 的 `staff` 和 `cohort` 允许把实际平移、反射和共轭后的槽放进同一棋盘，逐槽望远镜得乘积误差。只需负带与正带固定分离处的反射乘积，不需要同点原始二矩或任意未分离的 \(L^2\) 逼近。

共同缩放后得到 \(|V|\le1\)，\(X=(1-\tau_1)V/2\)，满足 [innovations60 (29)](../innovations60/README.md) 且严格差有共同正余量。复词按反射对称分为两份实自配对，至少一份保留一半余量。允许它随格距变化。固定带内部两端均留正间隙，保证 \(Q_0\) 的真实表示也不丢失零谱处理。

## 2　热跃迁有两个符号

在有限格对固定带 \(V\) 展开
\[
 Q_x(V)=\int e^{-x\omega}d\eta(\omega),\qquad
 \int d\eta\le1,\qquad\int e^{-(R-2w)\omega}d\eta\le1 ,
\]
其中 \(\omega=E_j-E_i\)，权由两段正空隙的正谱和插入核的矩阵元模方给出。若零端点有顾虑，带两端预留空段再扩进带内，矩阵元两侧均有正谱幂。对 \(X\) 的反射矩乘 \((1-e^{-\omega})^2/4\)。在负轴上，\(Q_4(X)\) 的贡献至多
\(C\sup_{v\ge0} v^2 e^{-(R-2w-6)v}=O(R^{-2})\)。
低于小固定 \(e_0>0\) 的正轴部分至多 \(e_0^2/4\)，而 \(\omega\ge g_1\) 的高窗至多 \(e^{-4g_1}Q_0(X)\)。由前一节的严格差，得 \(\eta([e_0,g_1])\ge c>0\)。

取 \(a=d_N^{-1}\)，\(s=2+a\lceil t/(2a)\rceil,\ b=s+1\)，正格步 \(\sigma\le1/4\)。直接对 \(U=V\) 做 [WINDOW (8)](../arc-pressure62/WINDOW.md) 的第二差分。乘子
\((1-e^{-\sigma\omega})(1-e^{-\omega})/\sigma\)
在整条实轴非负，故 \(x=b,b+1\) 至少有一处 \(|Q_{x+\sigma}-Q_x|/\sigma\ge c'e^{-g_1 b}\)。两处的空间布局可以分别搭建，读同一实际 \(U\)。单次差分的符号一般不受控。

## 3　只为 \(J_R(t)\) 收费

逐盒反证时可限于 \(J_R(t)\le R^3\) 的格。把 \(S(u)\) 在 \(R\) 的切线减去，余函数在 \([t,2R-t]\) 介于 0 与 \(J_R(t)\)。在 \(R\pm\sigma\) 改用各自切线也只需这个共同上端乘常数。这是下列 Hilbert–Schmidt 导数界的来源。

1. [ARC (2)–(6)](../arc-pressure62/ARC.md) 的三片对调中，对混合前的每一分支在格点上按导数下降方向取整步邻点，得到 \( |F_+-F|\le C(a\sqrt{FB}+a^2B)\)，共同包络的 \(L^2\) 范数逐盒有界。对 \(\min(F,G)\le a^2 B\) 的坏集，两个边缘和 \(\le C a^2B^2\)。剪到 \(\pm2|\log a|\) 后，遗漏的熵项每步只有 \(O_R(a^2(1+|\log a|))\)。好区用 \((p-q)\log(p/q)\ge4(\sqrt p-\sqrt q)^2\)。出现的两个线性积分均是 \(e^{L_r(r-a)}-1\ge0\)。沿长度一求和后，每分支的 Hellinger 平方和由 \(J_r(2u)/2+o_R(1)\) 上控。混合权与对调位置无关，取 \(u=s+i\sigma,r=R+(i+j-1)\sigma\) 后两端仍有余量，故 \(C_0=1/2\)。
2. [FISHER (F7)–(F16)](../innovations62/FISHER.md) 先由真条件核取得 \(A_l-A_{l+a}\ge0\)，再在同一对片上的得分变化付 \(O_R(a/\sigma)\)。二者不可互换。对正的 \(v_l\) 求和时用 \((v_l-v_{l+a})/v_l^2\le1/v_{l+a}-1/v_l\)。最终总长二阶导项由中央差 \(B_\sigma\) 抵消，得到 \(A_b+A_d-2B_\sigma\le J_R(t)+O_R(\sigma)+o_{R,\sigma}(1)\)。先定物理小步再取细格是必要的。
3. [DOUBLE (D1)–(D4)](../innovations62/DOUBLE.md) 使两个空弧向相反方向变长。得分差乘共同分母后是两个真实 \(R\) 圈的差，故下界的读数从不离开原圆。所有余量只依赖 \(s\in[t/2+2,t/2+2+a)\)，在单词情形 \(1\le t\le R/2\) 全段有效。对单个乘积 \(\|D\|_\infty\le1\)，得到 \(J_R(t)\ge c e^{-g_1t}\)。若选择 \(b+1\)，指数常数需按 \(b\) 的下界信号计算，仍只损失固定因子。

## 4　三维位置数

[DIAGONAL §1](../innovations59/DIAGONAL.md) 的穿镜面是实 Hilbert 空间特征内积。只有完成相邻层收缩以后才能按路径权取绝对值。原方环的切向半移作用在整个端点空间，得到 \(\operatorname{Tr}(P L^{n/2})\)。斜环无此半移。先以 \(x\) 轴转移去掉斜环的切向酉平移，再以 \(y\) 轴取 \(\operatorname{Tr}H^2\le(\operatorname{Tr}H)^2\)，得
\[
   0\le\Gamma\le S_2(R/2)
      \le2 S(t)\le 2J_R(t)+4S_2(R)\le C R^{7/2}.
\]
最后一步只用 (P1) 取 \(\epsilon=1/2\) 及正在反证的格。故 \(\log(1+\Gamma)=o(R/\log R)\)。

[SLIT](../relative-pressure61/SLIT.md) 在固定 \(R\) 上取实际镜对的细化子列。两个方向分别有界解析，格点极限连续。以张量 Chebyshev 系数的 \(\min(8^{-m},e^\Gamma8^{-n})\) 上端取得公共小盘，再由普通时间转移控制 \(|\Re z|>2B\) 的竖带。在 \(|\Re z|\le3B\) 的窄条上用调和屏障，其中心费用至多 \(2\sqrt2(\Gamma+\log16)e^{-\pi R/(73728B)}\)，对 \(B=O(1+\log R)\) 最终不超过一。这一步只识别极限，未假定两种切口的复幂在单个有限格上相同。

[MIRROR (6)–(12)](../relative-pressure61/MIRROR.md) 在空间方向逐频非负，用对数凸性把阶 \(k\) 拉到远端 \(n=\lceil k/\theta\rceil\)。固定 \(R\) 时只有有限个阶。中心实差取极限再以 Cauchy 估计导数，得两点上端 \(C_k(H/d)^{2k}\)，近点付常数。\(k=2\) 给三维壳的可和行界 \(C H^3\)。实际选择 \(M=(R/2)^3\) 个步距二的平移，两个乘积副本共同向负时间移 \(H,2H\)，\(H=4B+2,\ B=O(1+t)\)。两个副本完整落在负带，故改变正带时其内部读数不变。零位移的信号变化为 \(M(Q_{x+\sigma}-Q_x)\)，初始二矩至多 \(C M(1+t)^3\)。这给
\[
       J_R(t)\ge c R^3(1+t)^{-3}e^{-g_1t}
           \qquad (1\le t\le K\log R).
\]
信号平方下界在固定盒内有共同正下端。两种 \(x\) 和各个整数 \(B,H\) 的取值数在该盒内有限，谱导数的余量又统一，可先选目标 \(\sigma\) 再取充分细的格。若有人选随格反证的 \(t\)，同样可在该列上执行这套步骤。

最后 \(K>3/(g-g_1)\)，在 \(t>K\log R\) 只用单个词就可吸收 \(R^3\)。短段的 \((1+t)^3\) 由同一严格指数余量吸收。\(t<1\) 用凸性给出的 \(J_R\) 单调，减小常数即得 (7)。这没有把 (P1) 误读为短周期上端，也没有把 (7) 的必要下界倒过来当作正隙证明。
