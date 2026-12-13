# 原 Wilson 截面上空间对角应力差的固定方向

在十月构造的基本表示 \(SU(2)\) 家族中，欧氏应力差 \(J_{11}-J_{22}\) 有一个格点代表。对每个达到四阶参考层的格距、每个物理周期、每个锚点和每个链接配置，该代表都是**同一个有限局部多项式的非零实倍数**。倍数可以随格距和周期改变，因而在同一格上测量其自配对时，未归一目标的符号与这个倍数无关。该局部多项式由原构造选定的四阶截面决定。以下给出它的源码位置、无迹对角推广和用有限单迹基底覆盖它的条件。[实际 Wilson 见证](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/Construction.lean#L15-L35) · [逐相应力及其平移归一](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L81-L115)

## 为什么本征方向在每一个截止都成立

以 \(t\) 记时间轴，\(1,2,3\) 为空间轴。用 \(p_{ai,bj}\) 表示四阶标签中的曲率颜色内积，置 \(A_a=\sum_i p_{ai,ai}\)，\(P=\sum_a A_a\)。\(A_a\) 是多项式标签，实际配置上的数值要经下文的截面求出。原构造给四个实系数的张量
\[
 B(w)_{aa}=w_0\,1+w_1 A_a+w_2P,\qquad
 B(w)_{ab}=w_3\sum_i p_{ai,bi}\quad(a\ne b).
\]
在单李代数规范群上，这个映射覆盖全部实、对称且按有符号轴置换协变的四阶多项式张量。向实际场表取商的等变映射也是满射。因而可给物理应力选择同一组 \(w\)，使 \(B(w)\) 的投影为 \(J\)。相同标签在每个相中给同一物理应力的该相实现。[曲率内积定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Polynomial.lean#L49-L54) · [四个系数的公式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Polynomial.lean#L174-L186) · [多项式张量满射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/FreeTests.lean#L219-L231) · [实际商张量的等变提升](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Lift.lean#L88-L93)

任取 \(\ell=(\ell_1,\ell_2,\ell_3,\ell_t)\in\mathbb R^4\)，满足 \(\sum_a\ell_a=0,\ \ell\ne0\)。置 \(D_\ell=\sum_a\ell_aA_a\)。则 \(\sum_a\ell_a B(w)_{aa}=w_1D_\ell\)，其中单位、总迹和非对角系数都消去。\(w_1\ne0\)。否则四个对角场都相同，利用连续欧氏旋转 \(45^\circ\) 可使各个非对角应力也为零，张量遂为 \(\delta_{ab}\Phi\)。解析延拓后它正比于度规，守恒给出 \(\partial_\mu\Phi=0\)。这将使指定真空相的连通迹两点在正距离为零，与已证的非零短距首项矛盾。对于空间对角差，还有直接核验。连续空间旋转把该差变成 \(\pm2T_{12}\)，其静止剪切谱在每个相都有无界质量支撑。这里的 \(45^\circ\) 旋转属于连续理论。[连续应力与 Wick 符号](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Tensor.lean#L19-L39) · [指定相的迹短距条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Headlines.lean#L26-L36) · [原剪切谱的非零性](stress_rest_channels.md)

固定四阶标签坐标 \(F\)、截面 \(D\)、格距 \(a_n\)、周期指标 \(p\) 和正阈值 \(\theta_n\)。以 \(T_{n,p}\) 记原构造的可逆校准映射。原格点插入为
\[
 O_{n,p}(Fv)=a_n^{-4}\,D.\mathrm{places}\!\left(F L_{n,p}v\right),\qquad
 L_{n,p}=F^{-1}\mathrm{scaled}(\theta_n^{-1})\,T_{n,p}^{-1}F .
\]
这里 \(Fv\) 表示取标签 \(v\) 的坐标。只要 \(n\ge\mathrm{ref}(4)\)，校准映射保实且与全部有符号轴置换可交换。阈值缩放也保实、可逆且与这些变换可交换。将 \(L_{n,p}\) 逐分量作用到 \(B(0,1,0,0)\)，得到一个同类实对称协变张量，故等于某个 \(B(\widetilde w)\)。在等式两边按 \(\ell\) 对角收缩便得
\[
 L_{n,p}D_\ell=z_{n,p}D_\ell,\qquad z_{n,p}=\widetilde w_1\ne0 .
\]
同一 \(z_{n,p}\) 对整个无迹对角子空间有效。由于 \(\ell\ne0\)，必有一对轴 \(i\ne j\) 满足 \(\ell_i+\ell_j\ne0\)。只让 \(F_{ij}\) 非零的光滑背景给 \(D_\ell=(\ell_i+\ell_j)\|F_{ij}\|^2\ne0\)，故 \(L_{n,p}\) 的可逆性排除 \(z_{n,p}=0\)。于是定义
\[
 R_\ell(o,U)=D.\mathrm{places}\!\left(FD_\ell\right)(o,U),
\]
就有精确的格点代表 \(a_n^{-4} w_1z_{n,p}R_\ell(o,U)\)。此公式保留了截面的完整时间支撑，涉及反射配对时须按真实锚点反射。[实际校准与局部性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L35-L70) · [原格插入与校准的实性和超立方协变](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L73-L114) · [坐标缩放的可逆性、协变及实结构](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L66-L111) · [原格插入的反射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L14-L19)

单取 \(J_{tt}\) 时，上面的求和条件消失。令 \(E=A_t\)、\(B=\sum_{i<j,\ i,j\ne t}p_{ij,ij}\)，则 \(P=2(E+B)\)。除去常数，原四阶对角公式给 \((w_1+2w_2)E+2w_2B\)。同理，逐截止变换后，两列 \(D.\mathrm{places}(FE),D.\mathrm{places}(FB)\) 足以覆盖这个分量，系数随截止及周期而定。单位确为格上常数，因为 \(a_{\mathrm{ref}(4)}^4 F1\) 是参考单位，在线性实际插入下恒取 1。对这个双列问题，可对 Ward 允许的向量证明交叉矩阵二次型的下界。[实际应力插入](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Cylinder.lean#L5-L24) · [参考单位公式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L77-L87) · [单位插入及线性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L100-L126)

## 哪个单迹基底覆盖实际截面

最终见证采用所选运行的家族。该家族的定义将截面固定为 \(D=\mathrm{Next.Foundations.localSection}(G,4)\)。它通过一个存在定理选择，域为固定有限支架上的链接矩阵元及其共轭，输出为有限多项式。源码给出规范不变性、实性、单位、超立方协变及光滑背景上到四阶的匹配。上述定义给出了确切的 \(R_\ell\)，其中的有限支架和多项式系数尚需具体提取才可送入数值环程序。[最终家族的来源](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Headlines.lean#L17-L26) · [家族对截面的指定](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L46-L55) · [固定截面的选择](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/FOUNDATIONS/Primary.lean#L91-L107) · [有限模板、多项式与投影条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L84-L147)

对基本表示 \(SU(2)\)，该固定多项式有有限实系数单迹展开。可将有限支架放进一个连通盒，在生成树上固定规范，剩下的是有限个基本绕环矩阵。矩阵元有限多项式在共同共轭下不变，按有限张量幂分解为有限个自旋网络，再化成 Wilson 环乘积。记 \(P(U)=\operatorname{ReTr}(U)/2\)。用恒等式 \(2P(U)P(V)=P(UV)+P(UV^{-1})\) 递归消去乘积，实性允许把系数取实部。因此所需的环数、长度及离原点的最大距离都是有限的，与格距、周期和跨阶滤子阶数无关。[Lévy，命题 4.3、4.4 和 5.4](https://arxiv.org/pdf/math-ph/0306059#page=6) · [原格单迹配对展开](energy_range_wilson_loops.py)

令 \(D_{12}=A_1-A_2\)，\(R_{12}\) 为它在截面 \(D\) 上的函数。枚举原点附近半径和字长不超过 \(r\) 的所有有锚点单迹，将每项 \(P_\gamma\) 替换成 \((P_\gamma-P_{\tau\gamma})/2\)，其中 \(\tau\) 交换空间轴 1、2。还可对各轴的符号翻转取平均。选定 \(R_{12}\) 在这两个操作下固定，所以存在有限 \(r_0\) 使它落入该基底的实线性包。各环相对同一锚点的位置须保留，直到拼成双插入后才可用期望的平移不变性。对其他 \(\ell\) 可直接使用全部有锚点单迹。

符号与光滑背景的匹配仍允许不同的裸函数。例如以每个平面基于锚点的四象限基本面 \(p\) 定义
\[
 H_{a,j}=\sum_{i\ne a}\sum_{p\subset(a,i)}(1-P_p)^j,\qquad
 R^{(\lambda)}=H_{1,1}-H_{2,1}+\lambda(H_{1,2}-H_{2,2}).
\]
任意实 \(\lambda\) 都给同型的无迹对角分量。平滑背景下 \(1-P_p=O(a^4)\)，故所有 \(R^{(\lambda)}\) 到四阶相同。令从锚点沿第 1 轴的一条链接取 \(\exp(i\alpha\sigma_3)\)，其余全取单位，在不绕回的格上两项差分别为 \(M(1-\cos\alpha)\) 和 \(M(1-\cos\alpha)^2\)，其中同一 \(M>0\)。它们逐配置线性独立。因此将某个短环源直接用于物理结论，还要验证它与 \(R_\ell\) 的关系，或用上面的基底涵盖该方向。[原截面的光滑背景条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L84-L99)

## 空间点、物理时间和结论的量词

用同一空间位置的应力自配对，\(J_{tt}=T_{00},\ J_{ii}=-T_{ii}\)。因此 \(\sum_a\ell_aJ_{aa}\) 的 Minkowski 场为 \(\ell_tT_{00}-\sum_i\ell_iT_{ii}\)。类时质量壳 \(s>0\) 上，设 \(E>\sqrt{s}\)、\(u=(E^2-s)/s\)，\(\mathbf n\) 为动量方向，\(L=I+(\sqrt{1+u}-1)\mathbf n\mathbf n^\top\)，\(A=-\mathrm{diag}(\ell_1,\ell_2,\ell_3)\)。将场提升到静止系，得到空间测试矩阵
\[
 M=L A L+\ell_t u\,\mathbf n\mathbf n^\top.
\]
以 \(d\sigma\) 记静止系 \(T_{12}\) 自谱，其正自旋二系数是 \(2\,\mathrm{tr}[(M-\mathrm{tr}(M)I/3)^2]\)。若两个空间权不同，让 \(\mathbf n\) 沿剩余空间轴，两个横向本征值便不同，在一个开角域上此系数严格为正。若三个空间权全等于 \(b\)，则 \(\ell_t=-3b\) 且 \(M=-bI-4bu\,\mathbf n\mathbf n^\top\)，在 \(u>0\) 也严格检出自旋二。特别地，\(J_{tt}-\sum_iJ_{ii}/3=(4T_{00}-\Theta)/3\) 可用于空间点测试，而这个组合在零空间动量的静止壳上只有自旋零。空间求和投影到零动量时需按该投影重新分析。[Wick 约定](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Tensor.lean#L19-L29) · [静止壳的两种正测度及低质量可积性](ward_audit.md)

设 \(g_\ell(E)\) 为空间点连续能量谱密度。壳相空间给正因子 \(\sqrt{E^2-s}/(4\pi^2)\)，原守恒张量给 \(\int_{(0,S]}s^{-2}(d\sigma+d\rho_\Theta)<\infty\)。这在任一正能量紧区间支配上述二次系数并给出连续性，质量原子在壳边界也因平方根而连续。光锥纵向项给一项非负的 \(E^5\) 倍数。因此 \(E>m_2=\inf\{\sqrt{s}:s\in\operatorname{supp}d\sigma\}\) 时 \(g_\ell(E)>0\)。固定物理 \(h>0\)，取带正时间缓冲的一次时间差源，范数平方为 \(V_h>0\)。其 \(x=e^{-hE}\) 概率密度是 \(w_h(x)=(1-x)^2g_\ell(-\log x/h)/(hV_h)\)。于是同一个跨阶核仍给
\[
 \lim_{N\to\infty}\frac{S_N}{N}=-\pi w_h(1/2),\qquad
 S_N=3G_N-2G_{2N}.
\]
若无界子列上 \(S_N\ge -o(N)\)，即得 \(m_2\ge\log(2)/h\)，继而 \(\Delta\ge\log(2)/(2h)\)。该充分条件允许该点场同时接收到迹和零锥的正权。[跨阶核极限](energy_range_increment.md) · [自旋二阈到全谱的传递](shear_gap_transfer.md)

具体地，可在无界子列上令 \(r_N\to\infty\)，用该阶基底的未归一交叉目标矩阵 \(Q_N\) 及同一组时间差的范数矩阵 \(H_N\)，证明 \(Q_N+\epsilon_N H_N\succeq0\)，其中 \(\epsilon_N\ge0,\ \epsilon_N/N\to0\)。在 \(r_N\ge r_0\) 时将 \(R_{12}\) 代入，再乘 \((a_n^{-4}w_1z_{n,p})^2\)，下界即传给实际代表。每个固定 \(N,h\) 先在原格族上取固定体积的细化和指定体积子列，保证相应时距与局部支架之间有正物理分离，再考察无界的 \(N\)。格上乘数可以发散，原裸目标的极限下端为零本身无法替代逐格符号或相对范数误差界。[固定物理位置及两次极限](wall_fields.md) · [未归一跨阶矩阵](energy_range_dual.md)

若估计先到混合表，可对这个正的混合张量谱作上述壳分解。中心密度为零使混合 \(d\sigma\) 在 \(0<s<(\log(2)/h)^2\) 为零。用消去标量和光锥项的局部应力导数作低能窗的正谱测试，混合读数为零，固定测试的相连续性及相测度满支撑将空窗传给指定相。对每个相分别得到的有限阶符号也可直接沿该相自身的无界子列使用。当前结论给出确切的格点代表和充分条件，固定物理 \(h\) 时无界阶的 Wilson 下界仍是待证的动力学估计。[只读自旋二的局部应力导数](stress_rest_channels.md) · [逐相的正谱测试与满支撑](phase_support.md)
