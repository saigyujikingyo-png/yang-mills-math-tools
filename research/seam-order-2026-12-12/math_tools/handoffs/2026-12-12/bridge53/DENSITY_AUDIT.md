# 随空间体积增长的奇约束与两次截断

**审计结论。** [慢方向计数](../seam-order/NECESSITY.md) 的低能推论可加强到每层任意 \(o(R^3)\) 个连续奇实约束。第 1 至 6 节给出单簇的独立证明。第 7 节核对[多簇主稿](../seam-order/DENSITY.md)的 \(o(R^{3l})\) 扩展，\(l=2^b\) 固定，此时质量隙判据的系数除以 \(l\)。这里 \(R\) 是物理周期。先固定传播长度 \(A\)，再取足够大的 \(R\)，最后在该盒取足够小的 \(a\)。对数账的损失须以乘法处理。若同时截断源和高斯预测，甚至不需要把层成本封顶。没有从这些必要条件推出 Wilson 一致正质量隙。

**维数的含义。** 对固定 \(A\)，构造的是一张从 \(S^{2k-1}\) 到低成本单位读数的连续奇映射，\(k\ge c_A R^3\)。截断前的域是复线性空间，截断后的像一般不封闭于加法。如果某个复线性空间的全体单位向量都满足 \(\|p\|_\Box\le B\)，取其真实二范数正交基 \(e_i\)，则逐点 \(\sum_i|e_i(w)|^2\le B^2\)，积分给 \(\dim\le B^2\)。因此固定 \(B=e^{A^2}\) 时，无论是否限制能量，都无法声称有此规模且全体单位向量满足同一幅度界的线性空间。

## 1　先滤空间再选时间组合

沿用 [NECESSITY 第 1 至 3 节](../seam-order/NECESSITY.md) 的群、空间盒、几何和代价。若某个支撑相在 \(0<E<g\) 有正谱权，可在正时小盒中取一份局域词 \(F\)，使
\[
              (1-\tau_1)\prod_{i=1}^3(1-\tau_{e_i})^2F
\]
在此窗仍有正权。第一个平移沿时间，后三个是物理长度 1 的空间平移。各格精确对齐。时间差在正能处不为零。空间差乘子的零集是可数个空间动量平面。非零前向锥上任一点沿 Lorentz 群变换再投影到三维空间，三个 boost 给空间投影满秩微分，包括非零光锥。若采用欧氏 Fourier 对偶，则用逆转置的群作用，结论相同。Tonelli 和强连续性使这些平面的联合谱投影在非真空空间为零。

这一步按[逐相词稠密](../../../../scalar/local_word_density.md)和[空间平移秩](../../../../scalar/thermal_translate_rank.md)使用同一相的识别。逐项核对了固定十月提交中的 [Chamber.across](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Dynamics.lean#L57-L64)、[Intervenes.across](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/Spectrum.lean#L101-L106)、[逐相满射与热核](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L17-L103)、[逐相协变及正能锥](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L49-L81)和[周期整除](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L26-L76)。本文使用这些已给出的输入作纸面推导。

**顺序。** 存在正谱权后再按 [SOURCE 第 4 节](../two-cut-gap/SOURCE.md) 作短时间平移的有限组合，使混合极限有
\[
                       q_0>0,\qquad q_4>e^{-4g}q_0 .
\]
若先取得此比值再乘空间差，空间权重改变未必保住同一严格不等式。用[有界代理](../uv53/README.md)只逼近这个固定组合的两个对角配对。单词的每个展开项仍有固定的槽内分离，跨反射两边有共同正时余量。固定物理步差只把空间支架扩大一个常数。可先选未作空间差的同一个有界代理，再做所有平移和差分。这样每个实际读数 \(U_x\) 是 \(U_0\) 的严格平移，有 \(\|U_0\|_\infty\le M\)，\(M\) 独立于 \(A,R,a\)。根据两个严格余量选代理精度，不能用其普通二范数逼近原词。

核对入口有 [dine 的振幅和室内条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/Dine.lean#L47-L81)、[任意坐标的原槽反射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L14-L20)、[原分离矩的量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)和[简单群的实际输入](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L58-L62)。

## 2　同一热圆的近端和远端积分

对普通矩阵 \(P_{xy}=E\,\overline{U_x}U_y\) 及两种反射矩阵 \(Q_{s,xy}=E[(\Theta U_x)\tau_s U_y]\)，\(s=0,4\)，均有
\[
           |G_{xy}|\le K(1+\operatorname{dist}_\infty(x,y))^{-4}.  \tag{D1}
\]
距离按物理环面取最短距离。这里可以直接在有界代理上证明 [空间平移秩 (2)](../../../../scalar/thermal_translate_rank.md) 所需的全弧积分界。

选实现最大坐标差的空间轴作转移轴，设正转移为 \(T\)，其非负积分核取自[原等边 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L21-L44)。正半定性也可由电面指数的张量幂展开、框架平均的正交投影和磁半权夹乘直接得到。先移出该轴的两次差，保留其他方向的差，普通共轭或时间反射共轭和平移也都放进对应的两份带词。两带用共同宽度 \(d=O(1/a)\) 格，补空带使带词仅在带内读取，定义其转移核 \(A_1,A_2\)。它们有统一的**配置端点**界
\[
                        |A_i(x,y)|\le M_0 T^d(x,y).
\]
对任意整数 \(0\le t\le L-2d\)，在转移本征基中
\[
 \begin{split}
 J_A(t)&=Z_L^{-1}\sum_{k,l}\lambda_l^t\lambda_k^{L-2d-t}|A_{kl}|^2\\
 &=Z_L^{-1}\operatorname{Tr}(A T^t A^*T^{L-2d-t})\le M_0^2 .
 \end{split}                                                       \tag{D2}
\]
上界回到配置核中逐点取绝对值再积分。\(t=0\) 或 \(L-2d\) 时相应端点直接相接，零次幂按恒等算子处理。这样近端和绕回的远端都在同一个真实圆上，且两侧分别为 \(A\) 或 \(A^*\) 时都成立。逐条目上界只在配置基使用。对未作有界代理的重整化词，不能据此给出同一普通矩阵的对角界。

令空弧长 \(u,v\)，\(u+v=L-2d\)，\(l_0=\min(u,v)\)。在正本征值项设 \(z=\log(\lambda_l/\lambda_k)\)。两份沿该轴的二次差产生
\[
 (1-e^{bz})^2(1-e^{-bz})^2=(2\sinh(bz/2))^4,\qquad b=1/a.
\]
时间反射与空间平移交换，故对两张反射表也是同一因子。若 \(l_0\ge16b+4\)，令 \(w=\lfloor l_0/2\rfloor\)，上式至多
\[
                   C(b/l_0)^4(e^{wz}+e^{-wz}).
\]
由 \(|2\sinh(bz/2)|\le b|z|e^{b|z|/2}\) 及 \(w-2b\ge l_0/4\) 得到。两项分别使空弧变成 \(u\pm w,v\mp w\)，均严格为正。零本征值原本也因正空弧消去。每项的矩阵元绝对和用 Cauchy 及 (D2) 在 \(A_1,A_2^*\) 上估计。物理距离足够大时 \(a l_0\) 与其同阶。其余距离直接用两份代理的幅度界，得到 (D1)。

按固定大整数间距 \(S\) 在长 \(R/3\) 的三维方盒内取网格，点数 \(r\asymp R^3\)。各非对角行和均至多 \(KS^{-4}\sum_{z\in\mathbb Z^3\setminus0}|z|_\infty^{-4}\)。先取代理，再选 \(S\)，均可独立于 \(A\)。以两个严格对角余量，按行和界得
\[
    P\preceq C^2 I,\qquad Q_0\succeq c I,\qquad Q_4\succeq e^{-4g}Q_0 ,
                                                                    \tag{D3}
\]
其中 \(C,M\) 可增到至少 1，\(c>0\)。只对固定的两个对角读数用原极限，未把随 \(R\) 增长的整张表送入固定词收敛定理。

## 3　每层选择系数并同时截断两张表

沿用 [NECESSITY (7)–(9)](../seam-order/NECESSITY.md)，记
\[
 b_A=\sqrt c\,e^{-gA},\qquad
 C^2 I\succeq P\succeq C_0\succeq\cdots\succeq C_n\succeq b_A^2 I .
\]
固定一层 \(j\)，令 \(d=\lfloor r/A\rfloor\)，取 \(C_{j+1}^{-1/2}C_j C_{j+1}^{-1/2}\) 最小的 \(d\) 个本征向量，按 \(C_{j+1}^{-1/2}\) 拉回。在此域用**欧氏**正交坐标。对任一单位 \(v\)，
\[
 \frac{v^*C_jv}{v^*C_{j+1}v}\le\theta_{j,d},\qquad
 \log\theta_{j,d}\le\frac{\log\det C_j-\log\det C_{j+1}}{r-d+1}.
\]
令 \(U(v)=\sum_x v_x U_x\)，\(H(v)=E[E[U(v)\mid X_j]\mid G_j]\)。两张表作为 \(\mathbb C^d\to L^2\) 的线性映射都满足
\[
     \|T\|_{2\to2}\le C,\qquad
     \sup_\omega\Big(\sum_{\ell=1}^d |Te_\ell(\omega)|^2\Big)^{1/2}
         \le M\sqrt r .                                             \tag{D4}
\]
第二式对源直接由全表逐项有界及正交投影收缩给出，对预测按同一向量取条件期望。整行同时选版本，零测集上置零。\(G_j\) 的密度处处正，故任一平移高斯下仍能用同一版本。

令 \(\Pi_L\) 为复平面到闭圆盘 \(|z|\le L\) 的径向投影，取
\[
                 \epsilon=e^{-A^2/2},\qquad L_A=4M A^{3/2}.
\]
对充分大的 \(A\) 和依赖 \(A\) 的充分大 \(r\)，存在复线性子空间，维数为
\[
       k=\left\lfloor
        \frac{d\epsilon^2}{64\pi^2 C^2\log(1+4C/\epsilon)}
       \right\rfloor\ge c_A R^3 ,
\]
使每个单位 \(v\) 对 \(T=U,H\) 同时满足
\[
                     \|Tv-\Pi_{L_A}Tv\|_2\le\epsilon .              \tag{D5}
\]
子空间可以随层改变。

**证明。** 设 \(\Phi_L(v)=\|(|Tv|-L)_+\|_2\)。它在欧氏范数下是 \(C\)-Lipschitz。取 \(Z=(X+iY)/\sqrt{2d}\)，两份实向量为独立标准高斯。逐点 \((TZ)(\omega)\) 是圆对称复高斯，方差 \(\rho^2\le M^2r/d\le2M^2 A\)。由 \((u-L)_+^2\le(u^2-L^2)_+\) 对 \(u\ge0\) 成立，
\[
 E_Z\Phi_{L_A/2}(Z)^2
 \le 2M^2 A\exp[-L_A^2/(8M^2A)]\le\epsilon^2/64
\]
在大 \(A\) 时成立。这里不要求各配置点或各分量独立。

为核对浓缩常数，对实标准高斯的任一 \(K\)-Lipschitz 实函数 \(f\)，有
\[
          E e^{t(f-Ef)}\le e^{\pi^2t^2K^2/8}.
\]
先用独立副本 \(Y'\) 及 Jensen 把中心换成 \(f(Y')\)。沿 \(X'\cos\theta+Y'\sin\theta\) 积分导数，\(0\le\theta\le\pi/2\)，再对归一化角度用 Jensen。对每个角度位置与速度是独立标准高斯，条件高斯矩母函数即给上式。可先平滑再取极限。应用于 \(K=C/\sqrt{2d}\)，得
\[
             \Pr\{\Phi_{L_A/2}(Z)>\epsilon/4\}
                \le e^{-d\epsilon^2/(16\pi^2 C^2)}.
\]
高斯的半径和方向独立，由 \(E\|Z\|^2=1,\ E\|Z\|^4\le2\) 得 \(\Pr(\|Z\|\ge1/2)\ge9/32\)。设 \(V=Z/\|Z\|\)。在该半径事件上有 \(\Phi_{L_A/2}(Z)\ge\Phi_{L_A}(V)/2\)，因此单位球面方向的 \(\Phi_{L_A}(V)>\epsilon/2\) 概率至多上述指数的四倍。

将 \(\mathbb C^k\) 等距随机嵌入 \(\mathbb C^d\)，每个固定单位向量在像空间中按环境球面均匀分布。单位球面的 \(\epsilon/(2C)\)-网可取至多 \((1+4C/\epsilon)^{2k}\) 点。对网点及两张表作并集，失败率至多 \(8\exp[-d\epsilon^2/(32\pi^2 C^2)]<1\)。用 Lipschitz 性得到 (D5)。每层可以分别取一次存在性结论，绝不需要把失败概率乘上 \(A/a\)。

## 4　先截高斯读数，再平滑、中心化和截阶

固定上述子空间的单位 \(v\)，略去 \(v,j\)。令 \(h(w)=E_\xi H(\sqrt\beta w+\xi)\)，\(H'=\Pi_{L_A}H\)，\(h'\) 为 \(H'\) 的平滑。记 \(t=\|H\|_2^2\)。据 [NECESSITY (9)](../seam-order/NECESSITY.md) 的正交投影证明，
\[
 b_A\le\|h\|_2\le\sqrt t\le C,\quad
 \langle U,h\rangle=t,\qquad
 \log\left(1+\frac{2\mathcal D_{\infty}(h)}{\|h\|_2^2}\right)
          \le\tfrac12\log\theta_{j,d}.
\]
这里 \(\mathcal D_\infty\) 收全部多重指标的阶乘权，不限每边阶数。给定 \(w\) 作平移高斯的 Hermite 正交展开，有
\[
 \mathcal D_\infty(h')=E_w\operatorname{Var}_\xi H'(\sqrt\beta w+\xi)
            \le E_w\operatorname{Var}_\xi H(\sqrt\beta w+\xi)
            =\mathcal D_\infty(h).
\]
不等式来自圆盘投影的 1-Lipschitz 性和独立副本方差公式。不能先把 \(h\) 平滑后再对它逐值作截断来断言所有高阶导数收缩。

按 [高阶 Hermite (3a)](../verify52/RESISTANCE.md) 对 \(H'\) 取各边零平移总次数至多 \(m\) 的投影，平滑后减去其真实均值，得多项式 \(p\)。这和先在 \(H'\) 中减去真实均值等价到常数，最终仍需按真实 \(w\) 律中心化。用 \(k_{\rm der}=m-b\) 指每边保留导数阶数，区别于上文子空间维数。取
\[
 D=6L^3,\quad m=\lceil\log^2(D+1)\rceil,\quad
 b=\lceil16\sqrt{m\beta}+\log^{3/2}(D+1)\rceil,\quad
 \eta=L_A[(1+\sqrt2\,2^{-b})^D-1].
\]
任一平移下 \(\|H'\|_2\le L_A\)，故可以使用逐平移算子范数估计。横向 Hermite 指标相同的块内部保持 \(m'-k'_{\rm der}=b\)，每一边的总次数投影与每个端点正交框架变换交换。对所有边作 Hilbert 张量积，多重指标向量的误差为上述 \(\eta\)，不额外收费指标个数。沿原轨迹，固定 \(A,R\) 时 \(b=o(m)\)，\(\eta=o_{A,R}(a^N)\) 对每个固定 \(N>0\) 成立。这里没有把有限表的导数上限提高到 \(m\)。

中心化是实际二范数的正交投影，\(h\) 本身已中心化，故
\[
 \|p-h\|_2\le\epsilon+\eta,\quad
 \|p\|_\Box\le 2(L_A+\eta),\quad
 \sqrt{\mathcal D_j(p)}\le\sqrt{\mathcal D_\infty(h)}+\eta.           \tag{D6}
\]
取 \(A\) 充分大使 \(\epsilon\le b_A/4\)，再取足够细的格，则 \(\|p\|_2\ge b_A/2\)，\(\|\widehat p\|_\Box\le e^{A^2}/2\)，其中 \(\widehat p=p/\|p\|_2\)。所有操作对实球面连续且奇。固定有限格上截断系数连续可由逐点线性版本、圆盘投影及支配收敛直接得出。若需显式规范不变版本，先对 \(H\) 作紧群平均，其等价类不变。

**对数账。** 利用 \(\sqrt{\mathcal D_\infty(h)}\le C\)，(D6) 给
\[
 \log(1+2\mathcal D_j(\widehat p))
 \le\frac{(1-\epsilon/b_A)^{-2}}2\log\theta_{j,d}
          +o_{A,R}(a).                                             \tag{D7}
\]
先在有下界的分母和有上界的分子中丢掉 \(\eta\)，代价 \(O_A(\eta)\)。再对 \(x\ge0,\ t_0\ge1\) 用 \(\log(1+t_0x)\le t_0\log(1+x)\)。固定 \(A\) 时 \(\epsilon\) 没有随 \(a\) 变小，将它逐层作为加法残差会破坏极限。

## 5　低占盒拒绝与费用封顶

**无封顶证明。** 同时取 \(U'=\Pi_{L_A}U-E\Pi_{L_A}U\)。由 (D5)，\(\|U'-U\|_2\le\epsilon\)，\(\|U'\|_\infty\le2L_A\)。它仍只读支架远离两切口的原链接，因而对 [pair53audit (B)](../pair53audit/README.md) 的外部可测。由 (D6)，
\[
 \operatorname{Re}\langle U',\widehat p\rangle
 \ge \frac{t-C(\epsilon+\eta)}{\sqrt t+\epsilon+\eta}-\epsilon
 \ge b_A/2 .
\]
最后一步对充分大 \(A\)、充分细的格一致成立，因 \(\epsilon=o_A(b_A^2)\) 当 \(A\to\infty\)。对每层的低占盒族 \(\mathcal F_j\)，\(2\delta+\sigma<3/2560\)，(B) 直接给
\[
 \sup_{F\in\mathcal F_j}|\langle U',F\rangle|
 \le C_G L_A\,\beta^{2\delta+\sigma-3/2560}(\log\beta)^{3/8}
       \longrightarrow0 .
\]
由上确界与一范数对偶，
\[
                \inf_{F\in\mathcal F_j}\|\widehat p-F\|_1
                        \ge b_A/(8 L_A)\ge e^{-A^2}.
\]
不能把 \(\epsilon\|F\|_\infty\) 当作消失项。这里把 (B) 用在截断后的 \(U'\) 和原来的 \(F\) 上。

**独立的封顶证明。** 如果只对 \(H\) 做球面估计，可令层成本为 \(\min\{\sqrt a,\inf_{\rm admissible}\mathcal D_j\}\)，空集先取 \(+\infty\)。对奇约束产生的 \(\widehat p\)，若 \(\mathcal D_j(\widehat p)>\sqrt a\)，封顶直接给出所需上界。否则 [pair53audit (R)](../pair53audit/README.md) 的第一项在带上 \(\|F\|_\infty\) 后至多 \(C_G\beta^{\sigma+11/5120}a^{1/4}\)，第二项至多 \(C_G e^{A^2}\beta^{2\delta+\sigma-3/2560}(\log\beta)^{3/8}\)，都趋零。由 \(\|\widehat p\|_\Box\le e^{A^2}/2\) 得同一拒绝。此写法需约束在还没有施加低占盒拒绝的整个候选球面上连续奇。无封顶证明对所有方向预先给出了拒绝。

## 6　通过奇约束和取极限

令每层有 \(m_j\) 个连续奇实约束，定义在上述有效读数上。复约束算两个实约束。设对每个充分大的固定 \(A\)，
\[
 \limsup_{R\to\infty}\limsup_{a\downarrow0}
             \frac{\max_{0\le j<A/a}m_j}{R^3}=0 .
\]
则在相应阈值后 \(m_j<2k\)。将约束与 \(v\mapsto\widehat p(v)\) 复合，在实球面 \(S^{2k-1}\) 上按 [Borsuk–Ulam 定理](https://strickland1.org/courses/MAS61015/notes_html/S24.html) 同时取零。故在这些约束下单个合法单位多项式的代价下确界 \(\lambda_j\) 满足 (D7) 的同一上端。无需安排各层选中的 \(v\) 一致。

最后按 (D7) 求和，取行列式望远镜。以 \(d=\lfloor r/A\rfloor\)，得
\[
 \frac1A\sum_j\log(1+2\lambda_j)
 \le (1-\epsilon/b_A)^{-2}
       \frac r{r-d+1}\left(g+\frac{\log(C^2/c)}{2A}\right)
            +o_{A,R}(1).
\]
先细化、再扩盒、最后 \(A\to\infty\) 的上极限至多 \(g\)。所以改造后的层成本仍给 [NECESSITY (4)](../seam-order/NECESSITY.md) 的充分条件。这里只需每个固定 \(A\) 有自己的正密度常数 \(c_A\)。若删去的约束数仅为逐层非一致的 \(o(R^3)\)，或对 \(A\) 随格距任意增长，以上量词不能直接使用。

## 7　多簇主稿复核

本节仅用[主稿](../seam-order/DENSITY.md)中的编号 (D1)–(D10)。分离尺度和前缀操作另见[多簇空间秩](../../../../scalar/thermal_multicluster_rank.md)。

**独立选位与 (D4)。** 采用 \(6l+2\) 阶空间差时，先做差再选短时间组合的理由与第 1 节相同。空间反射 \(\Theta_{\rm sp}\) 包含复共轭，和时间反射 \(\Theta_t\) 对易，也和时间平移对易。故作用在 \((\Theta_t Y_x)\tau_{2A}Y_x\) 上，结果恰是把两处都换成同一个 \(\Theta_{\rm sp}Y_x\) 的时间配对。空间反射正性对原带和常数 1 用 Cauchy 给出 \(|E D_r|^2\) 的下界。[十月原格的全切口正性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Certificate.lean#L13-L24)适用。乘开两份平均时两个指标独立求和，因此共有 \(l\) 个独立的位置指标。若把两侧强制成同一指标，会丢掉所需的计数。令 \(w=R/(64l)\)，各组沿第一轴的总跨度满足 \(W_{2r}\le 2W_r+2w+O_l(1)\)，故 \(W_l\le(3l-2)w+O_l(1)<R/4\)。支架宽和取整项只用固定物理常数。

**轴向距离与 (D5)。** 第 2、3 轴按宽度不超过 \(\delta_A R/16\) 的分段作整组筛除，删组只需计入原先两坐标相距小于 \(2\delta_A R\) 的坏集。组内每个位置区间和其他簇在该轴上的区间相距至少 \(\delta_A R\)，第一轴使用宏盒本身的分离。取两配置对应坐标的最大位移 \(D\)，则同组有 \(D\le\min(\delta_A,1/(64l))R/16\)。选取得到最大位移的轴和单个簇。在这条轴上，孤立词距配对词为 \(D\)，距其余簇至少 \(16D\)，这里计的是格点中心，实际带宽和差分位移另扣 \(O_l(1)\)。坐标可能经空间镜面而反向，使用负步差或调换排序即可。其余词若彼此重叠，不影响分成前缀和补集的两带。

具体地，单词平移是 \(SV^{-1}\)，其中 \(V,S\) 分别平移它之前和包括它在内的前缀。二者作用于标号位置而交换，在
\[
       \big[(S-1)V^{-1}+(V^{-1}-1)\big]^{6l+2}
\]
的每项，至少一侧有 \(d_*=3l+1\) 阶差。把多出的差及裸平移展开，只使支架再移动 \(O_l(1)\)。若所留前缀为空或为全部，相关差因恒等或整体平移不变而为零。其余项在该前缀和补集间保有短空弧 \(\ge D-O_l(1)\)。沿外空弧将较短的带补到共同宽度 \(d\)。若原带跨度 \(d_1,d_2\) 和中间空弧 \(u\) 总和小于 \(L/4\)，则 \(2\max(d_1,d_2)+u<L/2\)，因此补后外空弧仍大于 \(L/2\)。这一步允许 \(d\) 随体积变大。

设两空弧格步较小数为 \(r_0\)，\(b_a=1/a\)。当 \(r_0\ge 8d_* b_a+8\) 时，
\(\lfloor r_0/4\rfloor-d_* b_a\ge r_0/8-1\)。增大常数阈值即可用正比 \(r_0\) 的余量吸收 \(|z|^{d_*}\)。移位后的两条空弧仍正，第 2 节的全弧积分证明在两大带上照用。带核的逐配置幅度只依赖固定簇数和固定代理，不依赖 \(\delta_A\)。故 \((1+D)^{-3l-1}\) 的系数可独立于 \(A\)。对均值，单簇空间差均值为零，多簇沿第一轴用 \(R/(64l)-O_l(1)\) 分离。按 \(3l\) 维网格分壳，壳点数 \(O_l((1+D)^{3l-1})\)，行和有界。

**(D6) 与 (D8) 的两个子空间。** 每一列减真均值后，普通 Gram 和时间反射 Gram 都减去同一个正半定均值外积。由 (D5) 反射对角平均损失至多 \(C(1+R)^{-6l-2}\)，对固定 \(A\) 小于 \(\rho_A/4\)。于是 \(0\preceq C_n\preceq CI\)，\(\operatorname{tr}C_n\ge N\rho_A/2\)。若有 \(r\) 个特征值至少 \(\rho_A/4\)，则
\[
                 N\rho_A/2\le rC+(N-r)\rho_A/4
                    \ \Longrightarrow\ r\ge N\rho_A/(4C).
\]
对所有层固定这一次选出的同一复子空间，才能望远镜相消。随后各层另取 \(q=\lfloor r/A\rfloor\) 个最小广义特征方向，拉回后取 Hermitian 正交基再将系数限为实数。这样欧氏行范数界保持原常数，且所有实向量仍有原瑞利上界。足够大 \(R\) 时 \(q\ge N\rho_A/(8CA)\)。指数 \(e^{-2lgA}\) 用在 \(q/N\) 下界中，最后的行列式只收 \(r/(r-q+1)\)，没有再付 \(N/r\)。

**(D7) 的实参数版。** 对主稿的高斯矩阵 \(D_0\)，给定单位 \(x\)，\(V=D_0x\)。复输出的实虚二维协方差记为 \(\Sigma\)，则四阶矩是 \((\operatorname{tr}\Sigma)^2+2\operatorname{tr}\Sigma^2\le3(\operatorname{tr}\Sigma)^2\)。故 \(E F_i\le\sqrt{12}\,C_2 N/(qL)\le(\sqrt{12}/32)\eta<\eta/8\)。旋转证明沿用上文第 3 节，实高斯方差现在为 \(1/q\)。网点放大到任意单位向量后
\[
 \|D_0\|\le\frac{5/4}{1-\tau}<2,\quad
 \inf_{\|x\|=1}\|D_0x\|\ge3/4-2\tau>1/2,\quad
 F_i(D_0x)\le\eta/4+2C_1\tau<\eta/2.
\]
半径 \(s=\|D_0x\|\ge1/2\) 时，\((|T_i D_0x|/s-L)_+\le2(|T_i D_0x|-L/2)_+\)，足以覆盖像空间全部单位向量。因 \(c_A^{-1}\le C A e^{2lgA}\)，主稿的 \(L_A=e^{3A^2/4}\)、\(\eta_A=e^{-A^2/2}\) 对任意固定 \(l,g\) 都满足大 \(A\) 阈值。

**(D9)、(D10) 与约束。** 主稿在高斯卷积前已把 \(H'\) 中心化，所以逐平移的输入上端是 \(2L_A\)。若 \(\epsilon_a=(1+\sqrt2\,2^{-b})^D-1\)，二范数和各阶截断代价平方根的合计误差至多 \(2\sqrt2L_A\epsilon_a\)。逐点中心化后的误差至多 \(4L_A\epsilon_a\)，故 \(\|p\|_\Box\le(2+4\epsilon_a)L_A\le3L_A\)。截断高斯的固定损失用 \((1-\eta_A/b_A)^{-2}\) 乘在对数比上，因 \(b_A=(c^{l/2}/2)e^{-lgA}\)，该乘数趋一。有限阶误差在固定 \(A,R\) 后为 \(o(a)\)。同时 \(\eta_A=o(b_A^2)\)，\(b_A/(8L_A)>e^{-A^2}\)，故主稿直接使用低占盒 (B) 的配对证明过线，无需封顶。

当 \(k_j<u_A\) 时，实球面 \(S^{u_A-1}\) 上的 \(k_j\) 个连续奇实约束有共同零点。按 (D1) 先取各固定 \(A\) 的上极限，这个严格不等式对所有层同时成立。约束在合法集上连续已足够，因为未调用任何约束前，整个参数球面的归一像已满足幅度和低占盒限制。复约束要收两个实坐标。最终只以 \(-\log(\rho_A/4)/(2A)=lg+\log(4/c^l)/(2A)\) 收取传播率，故主稿 (D2) 的 \(1/l\) 与量词正确。

## 8　复核范围

全弧核积分、高斯旋转和网点数都是解析计算。在项目根运行了

    python3 -B math_tools/handoffs/2026-12-12/verify52/check.py
    python3 -B math_tools/handoffs/2026-12-12/pair53audit/check.py
    python3 -B -m scalar.thermal_multicluster_rank

三份均通过。最后一份使用包内相对导入，需按模块运行。它以整数系数复核 \(8,14,26,50\) 阶前缀恒等式，四维高斯对照中两簇和四簇的独立选位比值为 \(1.1198090\) 和 \(1.0009380\)。配套的局部盒估计见 [pair53audit](../pair53audit/README.md)。数值脚本不能替代上述反射、连续奇映射或先后极限的证明。逐项来源是本稿所用的固定版本，未对整个十月构造重做形式验证。
