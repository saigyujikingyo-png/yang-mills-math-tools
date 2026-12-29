# 分离点伸缩恒等式的内球修正和无穷远项

这里使用同一十月构造中的平移与旋转壳，不假设独立的伸缩对称性，也不对随裸参数改变的相取导数。记 \(J\) 为欧氏应力，\(\Theta=\sum_a J_{aa}\)，
\[
 A=\operatorname{diag}(0,1,-1,0),\quad D=A:J,\quad
 x_\pm=\pm te_0/2,\quad C(t)=\langle D(x_+)D(x_-)\rangle .
\]
\(\langle\cdot\rangle\) 可指单相或实际混合表。为简记取 \(c_t=\langle\Theta\rangle C(t)\) 于单相，混合时取 \(\int\langle\Theta\rangle_\xi C_\xi(t)d\mu(\xi)\)。下文有限球恒等式可直接改取 \(c_t=0\)。写
\[
 K_{ab}(z)=\langle J_{ab}(z)D(x_+)D(x_-)\rangle
                   -\tfrac14\delta_{ab}c_t .
\]
下式中的 \(d\Omega\) 是单位三球面的面积测度，总量 \(2\pi^2\)。

## 1　只用分离三点和一次时间导数

取任意 \(R>t/2\)，在 \(B(0,R)\) 挖去端点半径 \(\epsilon\) 的两个球，余域记 \(U_{\epsilon,R}\)。定义
\[
 \begin{split}
 I_\epsilon(t,R)&=\int_{U_{\epsilon,R}}\!
       [\,\langle\Theta(z)D(x_+)D(x_-)\rangle-c_t\,]\,d^4z,\\
 B_\epsilon(x,y)&=\epsilon^4\!\int\!
        \langle\Theta(x+\epsilon n)\,[n^\top A J(x)n]\,D(y)\rangle
           \,d\Omega(n),\\
 F_t(R)&=R^4\!\int n_a n_b K_{ab}(Rn)\,d\Omega(n).
 \end{split}                                                        \tag{17}
\]
**精确的有限球公式**为
\[
 \boxed{\displaystyle
  -tC'(t)-8 C(t)=
    \lim_{\epsilon\downarrow0}\left[I_\epsilon(t,R)
          +B_\epsilon(x_+,x_-)+B_\epsilon(x_-,x_+)\right]- F_t(R).}      \tag{18}
\]
取极限前的误差是 \(O_{t,R,\gamma}(\epsilon^{1-\gamma})\)，任意 \(0<\gamma<1\)。收敛声明针对括号整体。没有断言两份 \(B\) 可丢，或 \(I\) 独立绝对收敛。有限球可令 \(R=t\)。在 (17) 改变常数 \(c_t\) 时，外通量与体积项的相应改变只差两个小球的体积，极限相同。各处只用分离物理插入和极限。特别是有符号行无需对格点的同点接触项额外选号。

**出处与所用前提。** 原 [StressLaws](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L37-L97) 给出平移和旋转壳，壳的向外法向为正。[各相的共用标签、导数与通量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L146) 及 [SeparatedOPE](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L22-L47) 允许对该读者使用共同的工程度截断。低于四级只有单位，见四级参考多项式的 [just_one](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/UVNext/FREE_STRESS_CERTIFICATE/Size.lean#L24-L54) 以及[原参考空间到场的核对](../../../../scalar/physical_field_buffer.md)。这里无须认定四级的自旋二为唯一局域场。

## 2　内球的张量计算

固定 \(x\ne y\)，写 \(P=J(x+rn),\ Q=J(x)\)。本节记号
\[
        [f(P,Q,n)]_r=r^4\int\langle f(P,Q,n)D(y)\rangle\,d\Omega(n)
\]
只用对 \(P,Q\) 双线性且对 \(n\) 偶的多项式。它满足交换律
\[
 [f(P,Q,n)-f(Q,P,n)]_r=O(r^{1-\gamma}),                           \tag{19}
\]
在左端再施一次 \(r\partial_r\) 后亦然。事实上交换位置、改 \(n\mapsto-n\) 并整体平移，把差换成旁观者 \(D(y)\) 到 \(D(y-rn)\) 的差，符号依交换顺序而定。对旁观者求一次位置导数，原两槽的三阶截断只剩余项 \(O(r^{4-8-\gamma})\)，因为单位乘此旁观者的期望为零。乘 \(r\) 的位移和 \(r^4\) 即得。求 \(r\) 导数时若打在一只近槽，将该槽换为五级位置导数，余项改为 \(O(r^{4-9-\gamma})\)，再由 \(r\partial_r\) 补回一幂。若打在旁观者位移处，直接用第一种余项。此处 \(t\) 固定，旁观者始终在有正间隔的紧集。未对 OPE 的误差式形式求导。

定义以下矩阵，互换 \(P,Q\) 的量加上撇号。令 \(d=r\partial_r\)。
\[
 \begin{array}{ll}
 R_{il}=[(n^\top Pn)Q_{il}]_r,&B_{il}=[(\operatorname{tr}P)n_i(Qn)_l]_r,\\
 U_{il}=[n_i(QPn)_l]_r, &V_{il}=[(Pn)_i(Qn)_l]_r,\\
 X_{il}=[n_i(n^\top Pn)(Qn)_l]_r,&Y_{il}=[n_i(Pn)_l(n^\top Qn)]_r.
 \end{array}
\]
在分离的球层用 \(\partial_a P_{ab}=0\) 与散度定理。有
\[
         (d+2)X=V+B+U,\qquad (d+2)Y=R'+2U'.                     \tag{20}
\]
第一式对 \(z=rn\) 的向量 \(P_{ab} z_i z_b(Qz)_l\) 作散度，第二式用 \(P_{al} z_i(z^\top Qz)\)，壳通量分别为 \(r^2 X,r^2Y\)。由 \(Y=X'\) 和 (19) 消去左边，得
\[
                       R=B+V-U+O(r^{1-\gamma}).
\]
取旋转 \(g=e_j e_i^\top-e_i e_j^\top\) 作用于中心槽 \(Q_{jl}\)，对 \(j\) 求和。向外角通量为 \(U_{il}-V_{il}\)。原张量作用导数在该槽为
\[
 \delta_{ij}Q_{jl}-Q_{il}+\delta_{il}Q_{jj}-\delta_{jl}Q_{ji}.
\]
按 \(j\) 求和后恰为 \(-4Q_{il}+\delta_{il}\Theta\)。与无迹 \(A\) 缩并，得
\[
 r^4\int n_a n_b\langle J_{ab}(x+rn)D(x)D(y)\rangle d\Omega(n)
            =4C(t)+B_r(x,y)+O(r^{1-\gamma}) .                   \tag{21}
\]
这一步解释了内球四次幂及角修正如何同时出现。

在 \(U_{\epsilon,R}\) 对 \(z_b K_{ab}(z)\) 作散度。两小球向外通量中，\(z_b=x_b+\epsilon n_b\) 的常向量部分由原平移壳给 \(x\cdot\partial_x C\)。两个端点合计为 \(t C'(t)\)。剩下部分用 (21)，真空常数的球面项只产生 \(O(\epsilon^4)\)。这就证明 (18)。原有的平滑截断可在固定非零半径、始终分离时取趋薄极限。

## 3　外球极限的严格含义

此节取 (17) 所定义的逐相中心化常数。把两端组成旋转平均的词
\[
 P_t=\int_{O(4)}
          J_{OAO^\top}(O x_+) J_{OAO^\top}(O x_-)\,dO,\qquad
 J_A=A:J ,
\]
其中 \(dO\) 为概率 Haar 测度。将 \(K\) 中的两端换为 \(P_t\)，记为 \(\overline K\)。这样 \(F_t(R)=2\pi^2 R^4 n_a n_b\overline K_{ab}(Rn)\) 与 \(n\) 无关，且 (17) 的外层体积分先作角平均得到同样的积分。这个替换只在半径大于 \(t/2\) 的外部使用。带两个被挖小球的内域保持原样。

存在实符号测度 \(\tau_t\)，其在任一有界质量窗上总变差有限，有
\[
 \begin{split}
 \overline K_{ab}(z)&=(\partial_a\partial_b-\delta_{ab}\Delta_{\rm E})
        \int_{[0,\infty)}\Delta(|z|;s)\,d\tau_t(s),\qquad |z|>t/2,\\
 d\tau_t(s)\big|_{s>0}&=-\frac{1}{3s}\,d\rho_{\Theta,P_t}(s),\qquad
 |\tau_t(\{0\})|^2\le c\,\rho_{P_t,P_t}(\{0\}),                 \tag{22}\\
 F_t(R)&=3\int g(R\sqrt{s})\,d\tau_t(s),\qquad
 g(y)=\frac{y^2K_2(y)}2,\quad g(0)=1 .
 \end{split}
\]
\(\rho\) 是下一段构造的标量交叉谱，\(c\) 为 [LIFT (5)](LIFT.md) 的纵向光锥系数。由此
\[
 F_t(\infty)=3\tau_t(\{0\}),\qquad
 \int_{R_0}^\infty |F'_t(R)|\,dR<\infty\quad(R_0>t/2).            \tag{23}
\]
所以取无穷远时，在 \(c=0\) 或 \(P_t\) 没有无质量壳时可去掉外项。通常应保留它。可由 \(C\) 的 \(t^6\) 极限独立检验 \(c\)。这里的可积性在角平均之后，不主张三点函数按全空间绝对值可积。

**球内词的标量谱。** 先在单相中对 \(P_t,\Theta\) 分别去掉真空。\(P_t\) 是半径 \(t/2\) 内的扩展欧氏词，不能预设为点状 Wightman 标量。对任意中心时间 \(b>t/2\)，其 OS 向量是实际正时间词向量的连续平均，范数只遇到分离点。词内两个点同时刻但不同位置时也可用连续逼近。对 \(\Theta\) 只要求 \(b>0\)。实空间平移和正时间平移给出 \((E,\mathbf p)\) 上的正半定矩阵谱。将 \(i,j\) 项的缓冲谱乘 \(e^{(b_i+b_j)E}\) 得到与缓冲无关的谱 \(dM_{ij}\)，局部有限。于是对于 \(\ell>a_i+a_j\) 有
\[
 K_{ij}(\ell,\mathbf x)=
       \int e^{-\ell E+i\mathbf p\cdot\mathbf x} dM_{ij},
   \qquad a_P=t/2,\quad a_\Theta=0 .
\]
这里 \(K_{ij}\) 是两个标量槽的连通配对。反射作用于整个球内平均而不改变它，故它依赖于 \((\ell^2+|\mathbf x|^2)^{1/2}\)。所用的 OS 谱与物理谱由[原附着和热核](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L89-L103)与[原相的正能锥及唯一零能](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L50-L86)识别。混合时取去掉各自真空后的配对平均，正半定性保持。各固定时距、固定读者标签上的积分由分离点表给出。

对径向函数作 \(\ell\partial_{x_k}-x_k\partial_\ell\) 得零。代入变换式，恰是 \(dM_{ij}\) 在
\(p_k\partial_E+E\partial_{p_k}\) 下的不变性。严谨地，测试 \(e^{-\ell E+i\mathbf p\cdot\mathbf x}\) 的积分先在实区间为零，再全纯延到 \(\Re\ell>a_i+a_j\)，固定实部后用 Fourier 唯一性，得到指数阻尼后的分布导数为零，最后在紧集除去阻尼。这里导数先作用在未阻尼测度上，故没有额外的阻尼导数。空间旋转不变性同理。将不变正测度按 \(s=E^2-|\mathbf p|^2\) 分解，在每条正能轨道上用齐次空间的不变壳测度 \(d^3p/((2\pi)^3 2E)\)。由极化得正半定标量矩阵谱 \(d\rho_{ij}(s)\)，得到 \(K_{ij}=\int\Delta\,d\rho_{ij}\)。在原点没有剩余，质量零的非零光锥允许保留。若需处理总测度无穷，先乘足够大的指数阻尼作有限测度分解，逐壳除去阻尼，再用可数稠密群元及连续性检验不变性。

**恢复张量及边界。** 真实迹在非零光锥上没有权，故 \(\rho_{\Theta,P_t}(\{0\})=0\)。对 \(s>0\) 定义 (22) 的 \(\tau_t\)。由
\(\int_{(0,1]} s^{-2}d\rho_{\Theta,\Theta}<\infty\) 与矩阵正性，其低端总变差有限。高端对每个 \(r>t/2\) 及任意多项式 \(p\) 有 \(\int_{s>1} |p(s)| e^{-r\sqrt{s}}d|\tau_t|(s)<\infty\)。例如先给 \(\Theta\) 自谱正时距 \(\ell_1>0\)，\(P_t\) 自谱正时距 \(\ell_2>t\)，令 \((\ell_1+\ell_2)/2<r\)，由各自有限读数、稍短时距和 Cauchy–Schwarz 得此界。

对 \(s>0\)，\(\Delta_{\rm E}\Delta(r;s)=s\Delta(r;s)\) 在 \(r>0\) 上成立。因此 (22) 右侧先只积正质量时，所得张量的迹等于 \(\operatorname{tr}\overline K\)，且自动无散度。差值是 \(O(4)\) 协变、无迹且守恒的径向张量，必为 \(a(r)(\delta_{ab}-4 n_a n_b)\)，散度给 \(a'=-4a/r\)。故差值恰为一个常数乘 \(\partial_a\partial_b\Delta(r;0)\)。这唯一确定 (22) 的原子。再看 \(00\) 分量，其非零光锥交叉密度为 \(|\mathbf p|^2\tau_t(\{0\})\)，两个自谱密度分别为 \(c|\mathbf p|^4\) 与 \(\rho_{P_t,P_t}(\{0\})\)。用交叉谱正性即得所列原子界。

最后 \(n_an_b(\partial_a\partial_b-\delta_{ab}\Delta_{\rm E})f=-3f'/r\)。由壳核直接积分得 \(-2\pi^2 r^3\partial_r\Delta(r;s)=g(r\sqrt{s})\)。也可用 [DLMF 10.29](https://dlmf.nist.gov/10.29) 复核 \(g'(y)=-y^2K_1(y)/2\)。它从 1 下降到 0，因而总变差由 \(3\int g(R_0\sqrt{s})d|\tau_t|\) 上控，支配收敛给 (23)。

## 4　所缺的动力学符号

用 (18) 的右端除以 \(C(t)\) 定义 \(\mathcal A(t)\)。精确地
\[
 \mathcal A(t)=t\mu(t)-8,\quad
 \lim_{t\to\infty}\frac{\mathcal A(t)}t=m_D,\quad
 \lim_{t\downarrow0}\mathcal A(t)=0 .
\]
紫外值由 [U1 的应力及位置导数](../../2026-12-12/physical-ward83/ULTRAVIOLET.md) 给出。记
\[
 J(t)=\int_t^{2t}[\,\mathcal A(v)+2\,]\frac{dv}{v}.
\]
则 \(2J(t)-J(2t)=\log[C(t)^2 C(4t)/(64 C(2t)^3)]\)。由 [EXPOSED (10)](EXPOSED.md)，只要混合表沿二倍列最终有 \(J(2t)\ge2J(t)\)，即可证明共同正隙。连续充分条件是原三点响应最终满足 \(t\mathcal A'(t)\ge\mathcal A(t)+2\)。仅有 \(\mathcal A\ge0\) 或单调还不足以从等式推出它。例如正 Laplace 曲线 \(t^{-8}e^{-\sqrt t}\) 给 \(\mathcal A=\sqrt t/2\)，而谱底为零。它的正 Laplace 性可由密度 \(e^{-1/(4E)}/(2\sqrt\pi E^{3/2})\) 与 \(t^{-8}\) 的正谱卷积直接验证。这个例子只检验响应的推理。

(18) 允许在每个 \(t\) 只用半径 \(t\) 的紧球。它不要求首个小球项本身有符号。尚未从指定格作用估出 \(2J(t)-J(2t)\) 在所有长尺度的符号。

## 5　非零角修正的显式核对

取四维无质量实自由标量的导数子代数。取与本文平移壳同号的欧氏张量
\[
 J_{ab}=-:\!\partial_a\phi\,\partial_b\phi\!:
        +\tfrac12\delta_{ab}:\!|\partial\phi|^2\!: .
\]
在 \(t=1\) 时，\(\partial\phi\) 从原点到单位方向 \(n\) 的协方差是
\((I-4nn^\top)/(2\pi^2)\)，在距离 \(r\) 时再乘 \(r^{-4}\)。对称矩阵 \(M\) 代表二次型 \(:\!(\partial\phi)^\top M\partial\phi\!:\)。记 \(N=nn^\top\)，则
\[
 J_{nn}\leftrightarrow I/2-N,\quad D\leftrightarrow-A,\quad
 \Theta\leftrightarrow I,\quad n^\top A Jn\leftrightarrow
      \tfrac12[\operatorname{tr}(AN)I-AN-NA].
\]
以 \(D\) 为远端，令 \(U=I-4N,\ V=I-4e_0e_0^\top\)。两个近槽为 \(M_1,M_2\) 时，乘 \(r^4\) 作单位球面积积分再取极限，Wick 收缩给
\[
 \frac8{(2\pi^2)^2}
   \mathbb E_n\operatorname{tr}[M_1 U M_2 V(-A)V].
\]
利用 \(\mathbb E N=I/4\) 和
\(\mathbb E n_i n_j n_k n_l=(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}
 +\delta_{il}\delta_{jk})/24\)，得 \(C(1)=4/(2\pi^2)^2\)，(21) 左端为 \(3C(1)\)，而 \(B_r\to-C(1)\)。于是 (21) 的 \(4C+B\) 恰好正确。远端外通量趋零，\(-tC'-8C=0\)。由散度定理，挖球后迹积分先取小半径极限再取大半径极限恰为 \(2C(1)\)。[复算](check.py) 用 24 个方向准确积分至四次的所有单项式。

这个定标例只用于核查张量角项，不能代表原 Yang–Mills 的迹短距系数。对实际 Wilson 槽，可用 [DIFFERENCE (24)](DIFFERENCE.md) 的双读数相减把未知近端项整体消去。
