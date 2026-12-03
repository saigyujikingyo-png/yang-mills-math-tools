# 固定物理源、反射面及指定相

[删星比较](../../../../scalar/shear_star_deletion.md)中第一至三节是普通有限 Wilson 圆上的论证。第四至五节按下面的输入作条件推论。这里只核读十月代码中对应的定义与结论，未重新编译上游整库，也未形式化下面的分析论证。

## 格点与标签

上游固定为 [3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。[周期](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L26-L92)为四的倍数。[裸耦合](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L35-L46)在末层取值，由[轴渐近](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L26)仅取 \(\beta=O(1+\log(1/a))\)。对固定标签和足够细的格，裸插入支架的物理半径趋零。[末层逆向界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean#L65-L99)和[有限基底估计](../../../../scalar/wall_fields.md)给出每个固定词的上确界至多为格距倒数的某个固定幂。涂抹的 \(a^{4n}\) 抵消紧集内求和的点数。无须对此幂作跨词的一致要求。改变切口不重新校准源。

## 平移误差的两次小量

对每个固定的物理时间 t，选正半边内有限个光滑涂抹词，支撑在与切口保持正距离的分离紧集内。反射后的乘积也在分离域。先取足够大的固定物理周期，将所有测试支撑略扩至仍合格的紧集 K。[原格顺序](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L73-L91)给出每组固定标签对每个支撑在 K 的光滑测试的逐点收敛。因此这些格点线性泛函在 Fréchet 空间 \(C^\infty_K\) 上逐点有界。每项为有限取值和，都是连续的。由一致有界原理，共享某个有限阶导数半范数上界。常数与阶数可依赖 K、标签、周期、t。

[反射与词配对](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L15-L26)在有限格上用反射标签及复共轭。[站点面的展开](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L98-L116)移到键心时，反射坐标由 \(-x_0\) 变为 \(a-x_0\)，只平移反射一侧的测试一个格步。由前述半范数界，其对原配对的误差为 \(O(a)\)。空间整格平移则在每个词的所有槽同时移动测试。对 \(\theta(F-\tau_uF)(F-\tau_uF)\) 的每一项，左、右各有一个测试差。任意固定阶导数各为 \(O(a|u|)\)，乘积给 \(O(a^2|u|^2)\)。故原键心反射半范数的差是 \(O(a|u|)\)。这些只用原作用的收敛。带缺陷的作用不享有一般空间平移不变性。

## 由混合谱到指定相

固定 \(\ell>0\)，令差分向量为 \(w=(1-e^{-\ell H})v\)。对每一相及混合，固定时距的原配对为
\[
 C(t)=\int_{[0,\infty)}e^{-tE}\,d\mu_w(E).
\]
若该正测度非零，记其支撑下端为 b。上界为 \(C(0)e^{-bt}\)，任意 \(\epsilon>0\) 有下界 \(\mu_w([b,b+\epsilon])e^{-(b+\epsilon)t}\)。所以任何无界递增时间序列读出同一指数。先对每一时间分别细化、扩盒，才令时间趋于无穷。删星数量 \(k_j=o(t_j)\) 的费用为 \(k_j\log D/t_j\to0\)。不需要一个统一切后真空，也不允许在固定格距先取无界时间。

原[相分解](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L74-L99)给全支撑概率、整词连续取值与重心。[场词连续性和重心](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Barycenter.lean#L48-L79)及[相内配对](../../../../scalar/phase_words.md)用于原词。更直接地，固定分离点的反射词先按整个词使用相分解，光滑测试可由相上一致的分离紧集矩界积分。若使用另一套重构，须单独核实下述三个输入。

1. 对每个固定 n，令 \(x=e^{-hE}\)，\(h>0\)。原相内差分源的 \(\int x^n\,d\mu_{w,\xi}\) 连续且重心为混合读数。其中 n=0 给出紧相空间上的总质量上界。
2. 对开低能带对应的 \((e^{-hm},1)\)，用多项式一致逼近支撑在其中的非负连续函数。相内积分仍连续、非负且有相同重心。混合读数为零时，由相测度全支撑，每一相的积分均为零。正能量上差分乘子不消失，故原 v 也无此带权。若只有可测性，只能得到几乎处处的结论。
3. 在目标相用正时间分离词的 OS 稠密性。分离点词可在互不相交的小邻域涂抹，反射范数收敛由分离域上的连续性给出。若对这族有同一 m，则有界谱投影在稠密子空间为零，因而全空间为零。单个裸 M 的结论不满足此覆盖要求。

目前缺少第 2 步的动力学前提，即同一正 m 下对所需各词的混合低能窗排除。删星比较只允许换用指定的切口积分来证明它。
