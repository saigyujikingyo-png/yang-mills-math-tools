# 第二十三轮　双臂分部积分与空间释放的必要尺度

四维各向同性纯 SU(2) Wilson，无限格平移不变 Gibbs 态，逐格 \(0<\beta<\infty\)。沿用[时间规与一步转移](seed19-sources.md)、[三个普通方向的联合锥](../mirror-state/SPECTRUM.md)及[上轮第 1、4 节的条件方差与单球 Poincaré 界](seed22-explore.md)。本稿给出新的解析估计。没有增加聚类、谱尾密度或波的四阶矩假设。

## 1　可直接传出的量

中央片记 X，前后相邻片记 Y、Z，给定 X 后二者独立同律。P 为规范不变片函数的一步非负自伴转移。设 F 是预定的 k 条中央空间边，\(k\ge1\)。三种 D 均为 u 在给定信息后的条件方差的期望。\(D_F^0\) 给定中央片 F 外部，\(D_F^-\) 再给定全部过去，\(D_F^\pm\) 同时给定全部过去和未来。依次不增。所有平方均取模平方。

令 \(s=1-P\)，\(d=\langle u,su\rangle>0\)，定义
\[
 \eta=\frac{\langle u,s^2u\rangle}{d},\qquad
 \theta^2=\frac{\langle u,s^3u\rangle}{d},\qquad
 B=\beta\sqrt{3+18\beta}.
\]
它们满足 \(\eta\le\theta\le\sqrt\eta\le1\)。若 \(d=0\)，三种 D 均为零，见[空间尾等于固定域](seed22-proof.md)。

**带限估计。** 若 u 的谱落在 \(s\le t\le1/4\)，则
\[
 \boxed{\quad \sup_e E|\nabla_e u|^2\le5B t^{3/2}d,\qquad
             D_F(u)\le5B Q_F t^{3/2}d .\quad}                       \tag{1}
\]
梯度取单位三球度规。适用的 \(Q_F\) 见下表，各个适用的上界可取最小。

| 条件方差 | 几何 | \(Q_F\) |
|---|---|---|
| 三种 | 任意 | \(k e^{12\beta k}/3\) |
| 双侧 | 任意两边不共空间面 | \(k\) |
| 双侧 | 选定排序的最大跨切口磁面数为 c | \(k^2 e^{4\beta c+16\beta}\) |
| 双侧 | 沿某坐标分层，每层至多 A 条边，邻层间至多 b 个跨层磁面 | \(50 k e^{16\beta b+4\beta A}\) |

跨面只计同时含切口两侧 F 边的面。可取 \(c\le40k^{2/3}\)，\(b\le4A\)。表中后两行见第 5、6 节。

**不作谱截断。** 对任意平方可积规范不变片函数 u，
\[
 \boxed{\quad
 \sqrt{D_F(u)/d}\le
 \min\left\{(4+2\sqrt{5BQ_F})\sqrt\eta,\ 8\theta+6\sqrt{5BQ_F}\,\theta^{3/4}\right\} .\quad}      \tag{2}
\]
若用任意 k 个单边双侧热浴的损失之和，按单边 \(Q=1\) 取 (1)、(2) 后把平方上界乘 k。选边可依赖所用态和波，不准先看到随机样本再选。

**缓冲。** 若 \(u=P^m w,\ m\ge1\)，只需真实比值
\(R=\langle w,sw\rangle/d\ge1\)，就能在 (2) 用
\[
 \theta\le\frac{\sqrt{(\log R)^2+2\log R+2}}{2m}.                  \tag{3}
\]
第 4 节给出同源六矩、固定物理时间与细管的推论。

## 2　双臂消去后直接估计梯度平方的二范数

对 \(g=Pf\) 有全空间估计
\[
 \boxed{\quad
 \left(\sum_e (E|\nabla_e g|^2)^2\right)^{1/2}
       \le B\,(\|f\|^2-\|g\|^2).\quad}                             \tag{4}
\]
特别地，任意 M 条边的梯度能量之和至多为右边乘 \(\sqrt M\)。第 2 节只用时间规 DLR 和双臂条件性质，无须空间锥。

先取有界 f。令 S 为有限空间边集，\(x=X_S,\ W=X_{S^c}\)。给定 \(W,Y,Z\)，x 的真实密度正比于 \(e^{V(x)}\)，其中
\[
 V(x)=V_{\rm mag}(x;W)+\beta\sum_{e\in S}x_e\cdot(Y_e+Z_e).
\]
允许同一磁面碰 S 中多边。固定 W、Z，用该密度对 Y 的后验条件均值求导。归一化项对 x 的导数与 Y 无关的部分消去，给定 X 后 Y 不再依赖 Z。因此
\[
 \nabla_e g
 =\operatorname{Cov}(f(Y),\beta\Pi_e Y_e\mid X)
 =\tfrac12 E[(f(Y)-f(Z))\,\beta\Pi_e(Y_e-Z_e)\mid X],              \tag{5}
\]
\(\Pi_e=I-x_ex_e^\top\)。固定有限 S 的条件密度光滑，密度及其各固定阶导数对其余变量有一致界，后验分母有正下端。这里的协方差对 f 线性。

取有限实权 \(w_e,\ e\in S\)，记
\[
 A_e=w_e\beta(Y_e-Z_e),\quad h_e=A_e\cdot x_e,\quad
 h=\sum_e h_e,\qquad L=\Delta+\nabla V\cdot\nabla .
\]
对给定 \(W,Y,Z\) 的条件律记积分为 \(E_*\)。有 \(E_*Lh=0\) 及
\[
 E_*|Lh|^2
 =E_*\left[\sum_e(3h_e^2+2|\nabla h_e|^2)
                  -\operatorname{Hess} V(\nabla h,\nabla h)\right]
 \le 4B^2\sum_e w_e^2 .                                             \tag{6}
\]
确实，先写左侧为 \(-E_*\,\nabla h\cdot\nabla Lh\)。用
\(\Delta h=-3h\) 和 \(\operatorname{Hess} h_e=-h_e I_3\)，余下的
\(E_*\sum_e h_e\nabla h_e\cdot\nabla V\)
对 Haar 分部积分，得到 \(E_*\sum_e(3h_e^2-|\nabla h_e|^2)\)，即上式。每条边碰四个磁面、两个电面，单边对角 Hessian 范数至多 \(6\beta\)。每个磁面至多还有三条边，混合二阶导数双线性范数至多 \(\beta\)，因单位四元数乘法和取逆保范，切向量各出现一次。由 \(2ab\le a^2+b^2\) 得整个 Hessian 的绝对二次型界 \(18\beta I\)。最后用 \(h_e^2+|\nabla h_e|^2=|A_e|^2\) 和 \(|Y_e-Z_e|\le2\)。

置 \(D=f(Y)-f(Z),\ H=(f(Y)+f(Z))/2\)，与条件方差的下标符号分开。把 (5) 与 \(\nabla\bar g\) 配对，给定两臂和 W 后分部积分，得到
\[
 \sum_e w_e E|\nabla_e g|^2
    =-\tfrac12 E[(\bar g-\bar H)D\,Lh].                            \tag{7}
\]
关键是 H 给定两臂后是常数，可在分部积分后减掉。记
\(v=E\operatorname{Var}(f(Y)\mid X)=\|f\|^2-\|g\|^2\)。
双臂条件独立同律给 \(E|g-H|^2=v/2,\ E|D|^2=2v\)。又 D 在 (6) 条件下已固定。故 (7) 的绝对值至多
\[
 \tfrac12\sqrt{v/2}\sqrt{4B^2\|w\|_2^2\,2v}=B\|w\|_2 v.
\]
对有限权作二范数对偶并穷尽得 (4)。一般 f 可截断，对差用同一界，逐边梯度在二范数下收敛。有限边条件密度与 Haar 一致双向比较给弱梯度的闭性，有限集先过极限即可。

## 3　动量窗与时间损失的同分母估计

在 \(s\le t\le1/4\) 上取 \(f=P^{-1}u\)，只对该有界谱段使用逆。因 \(\lambda\ge3/4\)，
\[
 \|f\|^2-\|u\|^2
 =\int\frac{1+\lambda}{\lambda^2}(1-\lambda)\,d\nu_u
 \le \tfrac{28}{9} d .
\]
普通锥给 \(2|\sin(p_i/2)|\le t/\sqrt{1-t}\)。用
\(\arcsin z\le z/\sqrt{1-z^2}\)，可取
\[
 |p_i|\le t/\sqrt{1-t-t^2/4}\le 6t/5=:a .
\]
在动量圆上取
\[
 K(p)=\frac1{2a}\int_{-a}^a 1_{\{|p-q|\le2a\}}\,dq .
\]
它在 \(|p|\le a\) 为一，至 \(3a\) 线性降到零。Fourier 系数记为 \(\widehat K\)。按 \(dp/(2\pi)\) 的 Parseval 和两个区间指示系数的 Cauchy，
\[
 \|\widehat K\|_1\le\frac{\pi}{a}
             \sqrt{\frac{a}{\pi}\frac{2a}{\pi}}=\sqrt2,\qquad
 \|\widehat K\|_2^2=\frac{5a}{3\pi}=\frac{2t}{\pi}.
\]
三维乘积的 Fourier 系数记为 c。有 \(u=\sum_x c_x U_x u\)，且
\(\|c\|_{4/3}^2\le\|c\|_1\|c\|_2\le(4t/3)^{3/2}\)。
在任一固定边处，该级数也按均方梯度收敛，由 (4) 的统一单边界和绝对可和性即得。记 \(a_e=E|\nabla_e u|^2\)。平移交织和 Hölder 给
\[
 \sqrt{a_e}\le\sum_x |c_x|\sqrt{a_{e+x}}
 \le\|c\|_{4/3}\left(\sum_x a_{e+x}^2\right)^{1/4}.
\]
因 \((28/9)(4/3)^{3/2}<5\)，代 (4) 得 (1) 第一式。三种条件方差都可用有限条件律与 Haar 比较，振幅至多 \(12\beta k\)，Haar Poincaré 常数为 \(1/3\)。双侧且不共面的条件律为球面线性倾斜之积，Poincaré 常数至多 1。见[上轮第 4 节](seed22-explore.md)。这给表的前两行。

为证 (2)，以 \(t=2^{-j},\ j\ge2\) 划壳 \(t/2<s\le t\)，各壳时间损失记为 \(d_t\)。有
\[
 \sum d_t\le d,\quad \sum t d_t\le2\eta d,\quad
 \sum t^2 d_t\le4\theta^2 d .
\]
高段 \(s>1/4\) 的范数至多 \(\sqrt d\min(4\sqrt\eta,8\theta)\)。零段的条件方差消失。条件方差的平方根是半范数，故低壳总贡献除以 \(\sqrt d\) 至多
\(\sqrt{5BQ_F}\sum_t t^{3/4}\sqrt{d_t/d}\)。
先按 \(t^{1/4} \sqrt{t d_t/d}\) 用 Cauchy，因 \(\sum\sqrt t<2\)，该和至多 \(2\sqrt\eta\)。另按 \(t\le\theta\) 和 \(t>\theta\) 分开，分别由零次、二次矩界得到
\[
 \sum_t t^{3/4}\sqrt{d_t/d}\le
 \left[(1-2^{-3/2})^{-1/2}+2(1-2^{-1/2})^{-1/2}\right]\theta^{3/4}
 <6\theta^{3/4}.
\]
不需要各壳的局部条件残差互相正交。

## 4　真实行与物理尺度

在时间损失归一律 \(s\,d\nu_u/d\) 下，若 \(u=P^m w\)，则
\[
 \Pr(s>r)\le\min(1,R e^{-2mr}),\qquad
 \theta^2=\int_0^\infty 2r\,\Pr(s>r)\,dr .
\]
在 \(r=(\log R)/(2m)\) 分段即 (3)。另有直接的缓冲界
\[
 \sqrt{D_F(u)/d}\le\sqrt R
    \left[2(3/4)^m+\sqrt{15B Q_F}\,m^{-3/4}\right].               \tag{8}
\]
高段用 \(s>1/4\)，低壳 \(d_t\le e^{-mt}d_t(w)\)，作一次 Cauchy。所用
\(\sum_t t^{3/2}e^{-mt}\le3m^{-3/2}\)，因
\(\int_{t/2}^t r^{1/2}e^{-mr}\,dr
 \ge (2/3)(1-2^{-3/2})t^{3/2}e^{-mt}\)，且 \(\Gamma(3/2)<1\)。

**同源六矩。** 沿用同起点符号源 \(v=\operatorname{sgn}(P_{xz}-P_{yz})\)，记
\(C_j=\langle v,P^jv\rangle,\ \rho=C_{2n+1}/C_{2n},\
u=P^n(P-\rho)v\)。对 \(0\le j\le3\) 置
\[
 R_j(q)=C_{2q+j+2}-2\rho C_{2q+j+1}+\rho^2 C_{2q+j}.
\]
写 \(R_j=R_j(n)\)。则
\[
 d=R_0-R_1,\quad
 \eta=(R_0-2R_1+R_2)/d,\quad
 \theta^2=(R_0-3R_1+3R_2-R_3)/d .
\]
同一最早时刻的 \(C_{2n},\ldots,C_{2n+5}\) 足够。若 \(m\le n\)，
\(R=[R_0(n-m)-R_1(n-m)]/d\)，较早四矩仍用**原来的** \(\rho\)。因 \(\|v\|\le1,\ \|P-\rho\|\le1\)，还有 \(R\le1/d\)。式 (2)–(3) 对任意预定稀疏时间组合也成立，缓冲前移时保留全部原系数。

**必要规模。** 若 \(D_F\ge\alpha d\)，则
\[
 \begin{array}{ll}
 Q_F\ge \alpha/(80B\eta), &\eta\le\alpha/64,\\[2pt]
 Q_F\ge \alpha/(720B\theta^{3/2}), &\theta\le\sqrt\alpha/16 .
 \end{array}                                                       \tag{9}
\]
固定 \(\beta\) 的无隙同源晚波满足 \(\eta\to0\)，固定列数的稀疏表也一致如此，见[上轮第 5 节](seed22-explore.md)。因此双侧互不共面时 \(k=\Omega_{\alpha,\beta}(\eta^{-1})\)。任意共面的双侧整块由第 5 节给
\(k=\Omega_{\alpha,\beta}((\log(1/\eta))^{3/2})\)，若装在边长 W 的立方则 \(W=\Omega_{\alpha,\beta}(\sqrt{\log(1/\eta)})\)。有界截面长管由第 6 节仍有 \(k=\Omega_{\alpha,\beta,A}(\eta^{-1})\)。单侧和仅给中央片外部时，任意块仍保留表中第一行的对数必要规模。

**固定正物理缓冲。** 现在条件化地沿无限格态族取格距 \(a\downarrow0\)，令 \(m\asymp1/a\)。若 \(R=O(1)\)，则 \(\theta=O(a)\)。对双侧互不共面整块，或任意 k 个单边双侧损失之和，后者记作 \(D_\Sigma\)，有
\[
 \frac{D_F^\pm}{d}=O(a^2+B k a^{3/2}),\qquad
 \frac{D_\Sigma}{d}=O(k a^2+B k a^{3/2}).                          \tag{10}
\]
直接有六矩的 \(\theta=O(a)\) 时也成立。若另有 \(\beta=O(\log(1/a))\)，
\(k=o((a\log(1/a))^{-3/2})\) 即足以使份额消失。例如固定物理长度、横截面边长为
\(o(a^{-1/4}\log(1/a)^{-3/4})\) 格的管中，所有单边损失总和都趋于相对零。整管任意共面时须用表中后两行，不能把单边和直接当作整管上界；特别地，当 \(\beta,A\) 一致有界时任意满管也有 \(O(a^2+k a^{3/2})\) 上界。

若只有 \(R=O(a^{-q})\)（例如上述符号残差 \(d\ge c_0 a^q\)），由 (3) 可在 (10) 的幂次中将 a 换成 \(a\log(1/a)\)。同一对数耦合上端下，充分规模变成 \(k=o(a^{-3/2}\log(1/a)^{-3})\)。以上均保留同一波的真实时间损失作分母。没有证明指定连续提取的耦合速度、真实缓冲比或残差下端，也未把固定物理体积的整个三维块纳入消失范围。

## 5　双侧任意块只按切口付指数

固定全部 F 外部，记 F 的条件律为 \(\mu\)。取独立 \(x,y\sim\mu\)。按某顺序将 x 的每一条边依次换成 y 的相应边。第 i 步前将二者已换过的前缀互换，得到当前配置 z 及互补配置 \(z'\)。该换位保乘积 Haar。两份作用之和仅在跨前缀与后缀的磁面上有差，绝对值至多 \(4\beta c\)。时间边和仅碰 F 中一边的项完全抵消。沿路径用平方三角，
\[
 \operatorname{Var}_\mu u
 \le \frac{k e^{4\beta c}}2
      \sum_i E_{\mu\otimes\mu}|u(z)-u(z^{i\leftarrow z'_i})|^2 .
\]
此式右端已把两份配置换回独立的 \(\mu\) 律。给定 \(z_{-i}\)，新边来自无条件边缘。任意两套 F 内其余边的取值，只能改变该边至多四个磁面项，单边对数未归一密度之差至多 \(8\beta\)。故无条件边缘相对给定 \(z_{-i}\) 的单边条件律至多 \(e^{16\beta}\)。重抽成条件律后，半差平方就是相应的单边条件方差。对外部平均并用单球 Poincaré 界得
\[
 D_F^\pm(u)\le k e^{4\beta c+16\beta}\sum_{e\in F} E|\nabla_e u|^2 .  \tag{11}
\]

**排序。** 按正向边的起点把空间分成边长 \(L=\lfloor k^{1/3}\rfloor\) 的格盒，选择模 L 的均匀随机平移。每个碰 F 的磁面仅在两个方向上横跨一步，故其 F 边分属不同盒的概率至多 \(2/L\)。这样的面总数期望至多 \(8k/L\)。固定一个不超过期望的平移，逐盒排序，盒内先按第一坐标排。单个盒内若有跨切口面，前缀中有一条该面上的边，起点第一坐标为当前层或前一层。两层至多 \(6L^2\) 根边，每根至多四面。因而
\(c\le8k/L+24L^2\le40k^{2/3}\)。若整块本在边长 W 的盒内，可只用 \(24W^2\)。

## 6　双侧细长管的长度只付一次

依正向边起点的某个固定坐标分层，空层可保留为单点状态。给定 F 外部，磁面最多碰相邻两层。记每层边数至多 A，邻层跨面数至多 b，\(J=\beta b,\ K=e^{4J}\)。此处 b 只计每个邻层对之间同时碰 F 两层的磁面。固定外部后是有限非齐次链，每一步核有形式
\[
 p_i(x,dz)=e^{V_i(x,z)}\nu_i(dz)/Z_i(x),\qquad |V_i|\le J ,
\]
\(\nu_i\) 是已吸收层内作用和右侧配分函数的概率律。首层用无前驱的分布。故
\(e^{-2J}\nu_i\le p_i(x,\cdot)\le e^{2J}\nu_i\)，任意两前驱的核之比至多 K。若 \(\mathcal D_j\) 是给定其余层后第 j 层的平均条件方差，则
\[
                   \operatorname{Var}_\mu u\le 50 K^4\sum_j\mathcal D_j .      \tag{12}
\]

给出证明以保留长度一致性。按层顺序揭示，记第 i 个 Doob 差为 \(M_i\)。固定共同前缀至 \(i-1\)，第 i 层独立抽 X、Y 两值，以后每步取共同子测度 \(r_j=e^{-2J}\nu_j/2\)。以其总质量 \(\delta=e^{-2J}/2\) 同步抽取同一个值，此后两链共行。若未同步，以各自的剩余概率律独立抽取。同步之前的未同步步骤联合次概率核为
\[
 \frac{(p_j(x,\cdot)-r_j)\otimes(p_j(y,\cdot)-r_j)}{1-\delta}.
\]
两边的边缘转移始终正确。由条件 Jensen，
\(\|M_i\|_2^2\le E|u(X)-u(Y)|^2/2\)，这里对前缀也取平均。

从 X 开始逐层换入 Y，记第 j 层的函数差为 \(T_{ij}\)，\(j\ge i\)。有
\[
 E|T_{ij}|^2\le 4K^2 q^{(j-i-1)_+}\,\mathcal D_j,\qquad
 q=1-1/(2K).                                                        \tag{13}
\]
具体地，同步已发生时差为零。对未同步到第 \(j-1\) 层的前缀，积分掉 X 分支，只留 Y 前缀。每个未同步步骤的 Y 次概率边缘 \(p_l(y,\cdot)-r_l\le q\,p_l(y,\cdot)\)，故得上式的 q 幂。第 j 层若 \(j>i\)，未同步联合核至多
\(2K\,p_j(Y_{j-1},dX_j)p_j(Y_{j-1},dY_j)\)，因为 \(1/(1-\delta)\le2\)，且可把 X 的前驱换成 Y 的前驱。若 \(j=i\)，独立抽取直接满足此界。此后只保留 X 的右尾，它给定当前两值后仍按原链从 \(X_j\) 生成。于是由 Y 前缀、\(X_j\)、X 右尾拼成的配置在上述比较后正好服从原律。额外的 \(Y_j\) 仍是只给前驱的核。再给下一层值时只多一项振幅至多 \(2J\) 的对数作用，故可再付 K 换成给定其余层的条件律。此时两种值的平方差期望为 \(2\mathcal D_j\)，证得 (13)。

用三角不等式得
\(\|M_i\|_2\le\sqrt2K\sum_{j\ge i}q^{(j-i-1)_+/2}\sqrt{\mathcal D_j}\)。
对 i 取二范数，右侧平移系数的绝对和
\(1+(1-\sqrt q)^{-1}\le1+4K\le5K\)。Doob 差正交给 (12)。
每层内部给定其余层后，只需删去同时碰本层至少两根 F 边的磁面，至多 \(2A\) 个。删后是单球线性倾斜的乘积，恢复作用的最大最小密度比至多 \(e^{4\beta A}\)。乘积 Poincaré 界及 (12) 给表中最后一行。这里用的是双侧真实条件律，仅给过去缺少上述邻层链的直接表示。

## 7　反查与复算

**仅知二阶时间差时不能把 (2) 的 \(\eta\) 平方份额直接提升为 \(\eta^{3/2}\)。** 看一个抽象正自伴谱对照，取 \(s=\operatorname{diag}(\varepsilon,1)\)，波 \(u=(1,\varepsilon)\)，局部损失为第二坐标正交投影的平方。每个 \(t\le1/4\) 的低谱段该损失恒零，满足 (1) 的方差上界。但 \(D/d=\varepsilon/(1+\varepsilon)=\eta/2\)，
\(\theta^2=\varepsilon\)。此例只检验从低段到整波的推论，不具备 Wilson 作用。六矩、前移的真实比值或别的谱尾控制可排除这种把少量高能混进整波的障碍。

从项目根运行，Python 标准库，无文件写入。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed23-explore.py

程序以有理数核对球面双臂混合的分部积分和非零交叉项、动量窗常数、同源六矩与缓冲、切口计数、两链相遇估计及上述反查。有限算术不代替无限格 DLR、梯度闭性与联合锥的证明，未作生产抽样。

