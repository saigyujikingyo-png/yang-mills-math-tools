# 固定正时空盒中的场词逐相稠密

设 \(F:\mathrm{Final}\ C\,f\,S\) 是十月构造的一个输出。固定有内点的有界物理时空盒 \(O\subset\{t>0\}\)。在 \(O^\circ\) 中取任意可数稠密点集 \(D\)，例如有理时空点。在每个整数级的原始复标签空间各取一组基。对**任意相字符** \(i\in F.\alpha.\mathrm{space}.X\)，以下两族分别在该相的物理 Hilbert 空间 \(H_i\) 中有稠密复线性张成。

1. 空词及每个有限长度、位置取自 \(D\)、时间严格递增、各插入取上述基标签的欧氏正时场词。
2. 空词及这些词的乘积型光滑涂抹。对每个词，取一列单位积分的非负局部近似恒等核，使各因子的支撑在 \(O^\circ\) 内、时间严格分开并分别收缩到其中心即可。

两族各自可数，取有理复系数的有限线性组合即得字面意义下的可数稠密集。盒、点、标签和涂抹核都可以在选相之前固定。这里的物理向量是正时欧氏词的 Osterwalder–Schrader 像，经该相的酉识别拉回。该判据涉及原构造提供的全部分级场标签。本文从固定提交源码推导这一结论，新增推论尚未在 Lean 中形式化。

## 每个相的反射 Gram 核与全纯见证

令 \(T_i=F.\alpha.\mathrm{ensemble}(i)\)，\(V_i\) 为其反射正性构造的空间，\(v_i(w)=V_i.\mathrm{GNS}.\mathrm{plant}(w)\)。原构造允许所有由两两不同的正时点组成的有限词，包含同一时刻的不同空间点以及空词。反射 \(\Theta\) 翻转时间、逆序并作用以反射共轭的标签。内积约定在第二槽线性，于是

\[
 \langle v_i(w),v_i(w')\rangle=T_i(\Theta w\,w').
\]

正时词的线性组合在 \(V_i\) 中稠密。每个相都有 \(J_i:H_i\to V_i\)，由 *links.acts.scale* 和 *reaches* 可知它是酉映射。下文只需在 \(V_i\) 中证明。[正时词与反射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L56-L85) · [反射 Gram 与正性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L119-L124) · [Schwinger 空间的核](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Schwinger.lean#L78-L83) · [Gram 空间的稠密性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Hilbert/Kolmogorov.lean#L33-L38) · [物理映射的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Core.lean#L154-L161) · [等距](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/Spectrum.lean#L101-L106) · [逐相满射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L17-L25)

源码中的量词覆盖全部字符。取一个 *Almanac F*，令 \(B=L.\mathrm{contours}(i)\)。\((L.\mathrm{cards}\ i).\mathrm{fromPhase}.\mathrm{heat}\) 给出 \(B.\mathrm{waves}.\mathrm{Region}(T_i)\)。从同一张相容证明的 *reveals* 取 \(Y\) 及 \(Y.\mathrm{lift}=B.\mathrm{waves}\)，再代入该相的 *actors.J* 与 *cores.induced*。*Reveals.visible* 与 *Neon* 给出 \(B.\mathrm{world}\) 的一个 \(Z\)，满足 \(Z.\mathrm{FullBody}(Y.\mathrm{lift})\)。这一步将全纯函数绑定到当前相的同一套欧氏相关，所选字符处还与原指定物理实现一致。[逐相结构](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pack.lean#L108-L132) · [Almanac 的存在](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pack.lean#L157-L164) · [Compatible 的两个接口](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Stage.lean#L190-L198) · [From 与 Region](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Boundary/Contour.lean#L115-L123) · [Neon 与 FullBody](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Org/Theatre.lean#L39-L50) · [源码中相同的见证取法](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Derivative.lean#L338-L346)

记 \(W(q)_j=(i t_j,\mathbf x_j)\) 为 Wick 嵌入，其中式内 \(i\) 为虚数单位。当 \(t_1<\cdots<t_m\) 时，\(W(q)\) 落在全部 \(4m\) 个复坐标的开管中。对固定的原始标签 \(\ell\)，以其在原商空间的像构造 \(\tilde\ell\)，*emit_root* 与 *at_project* 给出

\[
       T_i(q,\ell)=Z.\mathrm{emit}(\tilde\ell)(W(q)).
       \tag{1}
\]

*FullBody.hol* 保证右端对全部复时空坐标联合全纯。*Region.roots* 与 *FullBody.pure* 将其在有序欧氏点上的值识别为左端。这一联合全纯性允许下面的路径同时移动时间和空间位置。[Wick 坐标](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/C20.lean#L93-L101) · [有序点嵌入管内](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/C20.lean#L145-L155) · [FullBody 的联合全纯性与纯虚时值](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Shift/Sol.lean#L116-L124) · [Region 的原标签读数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Boundary/Contour.lean#L68-L85) · [emit_root](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Derivative.lean#L88-L101) · [at_project](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Lift.lean#L62-L72) · [每相继承标签关系](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Bid/Corners.lean#L23-L29)

## 从双参数 Gram 得到向量沿路径解析

固定 \(n\ge1\)、标签和一条仿射配置路径 \(q(u)\)，在开区间 \(I\) 内满足 \(0<t_1(u)<\cdots<t_n(u)\)。写 \(v(u)=v_i(w(q(u)))\)。对实数 \(s,t\in I\)，\(K(s,t)=\langle v(s),v(t)\rangle\) 对应 \(2n\) 个点，时间次序为

\[
 -t_n(s)<\cdots<-t_1(s)<0<t_1(t)<\cdots<t_n(t).
\]

反射和 Wick 嵌入使这些坐标在实参数 \(s,t\) 上分别仿射，每个分量都有复仿射延拓。由管的开放性，对任何 \(u\in I\)，其像在 \((u,u)\) 附近某个复双圆盘内仍落在管中。式 (1) 于是为 \(K\) 给出两变量的联合全纯延拓。这里先延拓标量相关函数，只在实参数上使用 Hilbert 内积等式。

平移使 \(u=0\)。取闭包仍在延拓域内的半径 \(r>0\)，写 \(K(s,t)=\sum_{m,n\ge0}c_{mn}s^mt^n\)。取该闭双圆盘上的上界 \(M\)，双 Cauchy 估计给 \(|c_{mn}|\le M r^{-m-n}\)。对实 \(h\ne0\) 定义

\[
 A_{m,h}=\frac{1}{m!h^m}\sum_{j=0}^m(-1)^{m-j}\binom mj v(jh).
\]

内积 \(\langle A_{m,h},A_{n,k}\rangle\) 恰为 \(K\) 的两个独立归一化差商，因而在 \((h,k)\to(0,0)\) 时趋于 \(c_{mn}\)。对每变量反复用微积分基本定理，可将该差商写成混合偏导除以 \(m!n!\) 在单位立方体上的平均，从而给出独立步长的联合极限。四项展开 \(\|A_{m,h}-A_{m,k}\|^2\) 可知 \(A_{m,h}\) 在 Hilbert 范数中趋于 \(a_m\)，且

\[
       \langle a_m,a_n\rangle=c_{mn},\qquad \|a_m\|\le \sqrt M\,r^{-m}.
\]

故 \(S(t)=\sum_m a_m t^m\) 对 \(|t|<r\) 在范数中收敛。对实 \(t\) 固定第二变量取第一个差商，得 \(\langle a_m,v(t)\rangle=\sum_n c_{mn}t^n\)。两次求和绝对收敛，故 \(\langle S(t),v(t)\rangle=\|S(t)\|^2=K(t,t)=\|v(t)\|^2\)，从而 \(S(t)=v(t)\)。这就证明了 \(v\) 沿 \(I\) 的 Hilbert 值实解析性，无须给所有词或所有相共用同一解析半径。更一般的核判据见 Neeb 定理 5.1。[Neeb，Hilbert 值映射的解析核判据，定理 5.1](https://aif.centre-mersenne.org/article/AIF_2011__61_5_1839_0.pdf#page=20)

## 从盒内点扩展到完整 Hilbert 空间

假设 \(b\in V_i\) 正交于第一族。每个等级 \(d\) 的原始标签空间为 \(\mathbb C^{\mathrm{extra}(d)+1}\)，原表对每个槽代数多线性，所以基标签张成任意固定标签词。向量的多线性可由其与所有生成词的内积多线性及稠密性得到。[每级坐标与基](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L15-L25) · [每级原始坐标](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Register.lean#L23-L28) · [逐槽多线性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Table.lean#L49-L65)

对全部正时、词内位置互异的配置，\(q\mapsto v_i(w(q))\) 范数连续。将 \(\|v(q')-v(q)\|^2\) 展开后，各项均为分离点上的 Gram 值。每一半内的点保持互异，两半以反射平面隔开，所以可直接用 *smooth_read*。取 \(D\) 的点逐槽逼近，可知 \(b\) 正交于 \(O^\circ\) 中所有严格正有序的词。[非接触配置上的光滑性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Table.lean#L86-L92) · [Hierarchy 的连续性条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L140-L148)

任取全空间中的严格正有序配置 \(x\)。在 \(O^\circ\) 的一个小开球中任选同样长度且时间严格递增的配置 \(y\)。严格正有序域由线性严格不等式定义，是凸开集。路径 \(q(u)=(1-u)y+ux\) 在略宽于 \([0,1]\) 的开区间仍在该域中，且在 \(u=0\) 的某个邻域，各槽仍在盒内。实解析函数 \(u\mapsto\langle b,v_i(w(q(u)))\rangle\) 于此邻域为零，唯一性给出它在 \(u=1\) 也为零。

时间互异时，任意顺序的词都可按时间重排，因为它与每个测试词的 Gram 在同时置换位置和标签后保持不变。若若干正时相等而空间位置互异，可以先按时间排序，再施以趋零的小时间扰动以打破平局。上述范数连续性保证所得严格有序词逼近原词。加上空词，就覆盖了全部正时生成向量，故 \(b=0\)。最后用 \(J_i^{-1}\) 得到 \(H_i\) 内的结论。[分离词的置换对称](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L103-L119)

对第二族，固定非负 \(\rho\in C_c^\infty(B_1(0))\)，积分为一。对某个非空的第一族点词，在每个中心 \(x_j\) 放置 \(\rho_\epsilon(\,\cdot-x_j)\)，\(\epsilon\) 取有理正数列趋零，使所有支撑落在盒的内部，不同槽的支撑在时间投影上有正距离。产品支撑紧，故连续的 \(v_i(w(q))\) 可在此作 Bochner 积分。涂抹向量与点词的距离以支撑上 \(\sup_q\|v_i(w(q))-v_i(w(x))\|\) 为上界，随 \(\epsilon\to0\) 消失。对两端积分 Gram 恢复原表上的反射涂抹内积。这也给出第二族的稠密性。欧氏正时开集的量子化域性质可对照 Hoole、Jaffe 与 Jäkel 的定理 2。本文逐相所需的解析输入由式 (1) 给出。[源码的涂抹 Gram](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L126-L138) · [Hoole、Jaffe、Jäkel，Quantization Domains，定理 2](https://arthurjaffe.org/Assets/pdf/QDNew.pdf#page=6)

## 对正能谱窗的直接结论

令 \(v_{ij}\) 为第一族在相 \(i\) 中的第 \(j\) 个物理向量，\(E_i(B)\) 为物理 Hamiltonian 在 Borel 集 \(B\subset(0,\infty)\) 上的谱投影。由于 \(E_i(B)\) 是正交投影，逐相有

\[
 E_i(B)=0
 \quad\Longleftrightarrow\quad
 \langle v_{ij},E_i(B)v_{ij}\rangle=0\quad\hbox{对每个 }j.
\]

固定 \(j\) 时，\(\|v_{ij}\|^2\) 是一项有序反射词的读数，依相字符连续，且字符空间紧，因此 \(M_j=\sup_i\|v_{ij}\|^2<\infty\)。例如取 \(j\ge1\)、\(c_j=2^{-j}/(1+M_j)\)，则同一个局部词目录及同一组正权给出逐相的有限正谱测度 \(\sum_j c_j\langle v_{ij},E_i(\,\cdot\,)v_{ij}\rangle\)，它在正能量上与 \(E_i\) 有相同的零集。证明应用于每个字符自身的 Hilbert 空间。对正谱窗给出动力学上界、进而证明出现正长度的空谱窗，是进一步需要的输入。[有序欧氏词随相连续](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pages.lean#L152-L170) · [字符空间的紧性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L65-L75)

第二族同样可取与相无关的权。对任一固定的非空涂抹词 \(f\)，设 \(k\in(0,1]\) 小于其支撑两端反射拼接后任意相邻插入的最小时间间隔。这包含穿过反射面的中央间隔。原构造的 *power* 对这 \(2n\) 个槽的固定标签给出 \(C,m\)，使核在这些支撑上满足 \(\sup_i|T_i(\Theta q\,q')|\le C k^{-m}\)。这里取实时间坐标为零并保留三个实空间坐标，纯虚时间取拼接后的欧氏高度，于是 *restricted* 正是式 (1) 的数值。双重积分得到 \(\sup_i\|v_i(f)\|^2\le Ck^{-m}\|f\|_1^2\)，其中 \(f\) 表示乘积测试函数。每个固定词有自己的间隔和常数，取上述可求和权时只需要各项分别有限。[逐相一致的 power 界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pages.lean#L14-L28) · [broad 的精确定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Shift/Ridge.lean#L26-L31)
