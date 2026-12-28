# 第 146 轮 P2　原热圆的逐级小规范、真空项和六面力校准

2026-12-16。页内编号为 F。独立复核 [G1–44](../physical-gauge143/README.md) 和 [H1–48](../physical-heat144/README.md)。以下为一份需再经独立审阅的扩展证明。使用同一四维各向同性基本表示 \(SU(2)\) Wilson 积分，所有估计先在有限格上做。

**最终范围。** 带源压强、首根归一热迹与反向中心奇能量可取格步 \(R\le\beta^\gamma\) 的任意固定 \(\gamma<3/8\)。F79–80 与 F87 给出从两格到真空的统一无源压强与逐点力误差，F108–109 先对所有长圆的力差取上确界，再作裸耦合积分。F112–114 允许同时对所有大四维周期盒取上确界，F115–116 给出例外裸耦合的尾长及共同加性平移结论。六面作用的逐点绝对差有 \(\sup B' R^4 |A_{2R}-A_R|\to0\)，其中 \(\beta\le B'\le2\beta,\ 2\le R\le\beta^{\gamma_0},\ \gamma_0<1/6\)。在固定物理前缀上 \(\beta\asymp\log k\)，这两个幂次窗口的物理宽度都趋零。没有从这些界推出任何原相的质量隙。

| 读数 | 基础证明 | 加强所需的步骤 | 取到的范围 |
|---|---|---|---|
| 原热迹和绕时角 | F1–44，先到 \(1/3\) | 第 11 节的列阵添行、递归标架、三次配对与迹范数 | \(\gamma<3/8\) |
| 真空压强 | F4 | F56、F68 | 余项 \(O_\delta(\beta^{-3/2+\delta})\) |
| 换轴中心奇能量 | F45–46 | F37 的各级真实联合费用 | 保留热短轴，给上端 |
| 长圆作用差 | F5、F47–48 | F56、F108–111 | 所有 \(M'\ge R\ge\beta^a,\ 0<a<3/8\) |
| 逐点六面力 | F49–55，先到 \(1/8\) | F69–78 的整圆标架与低频三根计数 | \(\gamma_0<1/6\) |
| 全时长无源压强和相对真空逐点力 | F56、F69–78 | F79–85 的时间圈端点规变与 F87–95 的点逆、试点改进 | 全部整数 \(R\ge2\) 及真空 |
| 原热迹的前两项格色散修正 | F79–85 | F86 的角平均和 F87 的余项 | 依次 \(\gamma<1/4,\ \gamma<1/6\) |
| 普通转移的微正则态数与热权排序 | F96–99 | F100–101 的分位，F102 的低能上端 | 正紧能量段，固定热权所需秩的指数为 \(4\pi^2/15\) |
| 时间带转移的相对低秩误差 | F98–100 | F105–107 的奇异值与热权分位 | \(pR\to\infty,\ pR\le\beta^\gamma,\ \gamma<3/8\) |

**统一读法。** 记 F1–2 中的无源每点压强为 \(p_R\)，六张正向面作用的每点均值为 \(A_R=-\partial_{B'}p_R\)。对 \(\beta\le B'\le2\beta\) 固定同一空间，\(N_i\ge2\lceil(2\beta)^3\rceil\)。任意固定 \(\delta>0\)，全部整数 \(R\ge2\) 以及真空都有
\[
 \left|p_R(B')-p_0(B')-\frac{c_{\rm vac}}{B'}-\frac{H_R(0)}R\right|
 +\left[B'\left(A_R(B')-\frac9{2B'}-\frac{c_{\rm vac}}{(B')^2}\right)\right]^2
 \le C_\delta\beta^\delta
                    \left(\frac1{\beta R^2}+\frac1{\beta^{3/2}}\right).
\]
真空处 \(1/R=0\)。这是 F79–80、F87 的合写，力的平方先用 \(\delta/2\)。在 \(R\ge\beta^{3/8}\) 另由 F108 给
\[
   \frac1\beta\int_\beta^{2\beta}
       \sup_{M\ge R} [B'|A_M(B')-A_\infty(B')|]^2\,dB'
                   \le C_\delta\beta^{-9/8+\delta}/R .
\]
第二式只用 F56、凸性和 F111，不依赖 F87 的进一步改进。两式都用原各向同性权重，积分时空间格数与各时长不随裸耦合移动。第 15 节的谱分位主要计 \(E_j\asymp V/R^4\) 的热态，F102 明确给出降到固定物理能量时未消去的费用。

F112–114 进一步把上式的空间也放入上确界。四个周期都至少为 \(L'\ge2\lceil(2\beta)^3\rceil\) 时，可统一比较到四维热力学压强及其几乎处处的作用导数，右端把 \(R\) 换成 \(L'\)。这一步只用无源普通圆的四轴对称性和同一长圆估计。

F115–116 把 F114 换回裸耦合 \(s\)。除去总长度有限的裸耦合集，所有最短边 \(l\ge2\lceil (2s)^3\rceil\) 的盒同时有 \(s\sqrt l |A_{\mathbf n}-A_{\rm th}|\le s^{-\alpha}\)，其中 \(0\le\alpha<1/16\) 预先固定。例外集依赖 \(\alpha\)。单个指定加细历史仍可能经过它。

第 16 节列出对 H1–48 的核查意见、反测、物理边界与复算命令。

## 1　传出的量

正边用概率 Haar，反向读逆。实部是单位四元数的实部，即基本半迹。时间周期 \(R\ge2\)，空间周期 \(N_i\)，\(V=N_1N_2N_3\)。正时间边在 \(R=2\) 时仍按起点区分。记
\[
 \begin{split}
 S&=\sum_p(1-\operatorname{Re}P_p),\qquad
 \phi_x=\arccos\operatorname{Re}\prod_{t=0}^{R-1}U_0(t,x),\\
 Z_R[f]&=\int e^{-\beta S+R^{-3}\sum_x f(\phi_x)}\,dU,\qquad
 p_R[f]=(RV)^{-1}\log Z_R[f],\\
 p_\infty&=V^{-1}\log\lambda_{\max},\qquad
 K(R)=Z_R[0]/\lambda_{\max}^R,\qquad X_R=K(R)^2/K(2R).
 \end{split}                                                       \tag{F1}
\]
一步普通转移的首根 \(\lambda_{\max}\) 与圆取同一空间、同一裸耦合。取完整 Gauss 迹，保留一份首根和所有重数。普通圆律为 \(\rho_R\)，带源律为 \(\rho_{R,f}\)。\(\int_\xi\) 是三维 Brillouin 区 \([-\pi,\pi]^3\) 的归一积分。令
\[
 \begin{split}
 \cosh\omega&=1+2\sum_{i=1}^3\sin^2(\xi_i/2),\\
 p_0&=3\log[(2\pi/\beta)^{3/2}/(2\pi^2)]-3\int_\xi\omega ,\\
 H_R(\theta)&=-2\int_\xi\log(1-e^{-R\omega})
             -4\int_\xi\log|1-e^{-R\omega+2i\theta}|,\qquad
 \mathcal W_R(\theta)=R^3[H_R(0)-H_R(\theta)].
 \end{split}                                                       \tag{F2}
\]

**短圆定理的基础版。** 设 \(L=\lceil\beta^3\rceil,\ N_i\ge2L\)。任取固定 \(0<\gamma<1/3\) 及 \(B<\infty\)。当 \(2\le R\le\beta^\gamma\)，实函数 \(f\) 满足 \(\|f\|_\infty+\operatorname{Lip} f\le B\) 时存在 \(c>0\)，使下列估计一致成立。常数 \(c_{\rm vac}\) 是 H37、H48 的同一极限，独立于周期、角和源。
\[
 \boxed{\quad
 p_R[f]=p_0+c_{\rm vac}/\beta+
         R^{-4}\max_{0\le\theta\le\pi}(R^3H_R(\theta)+f(\theta))
                   +O_B(R^{-4}\beta^{-c}).
 \quad}                                                           \tag{F3}
\]
任一给定 \(\theta\) 的下端可以只取 \(\max_x|\phi_x-\theta|\le C R\beta^{-1/2}\log\beta\)，右边用该角的值。同一空间有
\[
 \begin{split}
 p_\infty&=p_0+c_{\rm vac}/\beta+O_\delta(\beta^{-4/3+\delta})
                                      \qquad(\delta>0),\\
 V^{-1}\log K(R)&=H_R(0)+O(R^{-3}\beta^{-c}),\\
 \frac{R^3}{V}\log E_{\rho_R}\exp\{R^{-3}\textstyle\sum_x f(\phi_x)\}
   &=\max_\theta(f(\theta)-\mathcal W_R(\theta))+O_B(\beta^{-c}).
 \end{split}                                                       \tag{F4}
\]
允许缩小 \(c\)。三维大空间上的中心号及保留这根热短轴时的反向中心奇能量见第 9 节。**格步**的指数 \(1/3\) 取开端。这里没有把 \(\beta\) 的幂换成加细倍数的幂。

**长圆的独立校准。** 在一段裸耦合 \(\beta\le B'\le2\beta\) 上固定格点数，取 \(N_i\ge 2\lceil(2\beta)^3\rceil\)。记 \(\bar L=S/(RV)\)，在不同圆分别按各自的四体积取平均，\(A_R(B')=E_{R,B'}\bar L\)。对每个固定 \(0<a<1/3\) 及任意整数 \(R\ge\beta^a\)，第 10 节证明
\[
 \begin{split}
 0\le \frac{\log X_R}{2RV}&\le C_a\,\beta^{-3a}/R,\\
 \beta\int_{\beta}^{2\beta}|A_{2R}(B')-A_R(B')|^2\,dB'
                 &\le C_a\,\beta^{-3a}/R .
 \end{split}                                                       \tag{F5}
\]
同一端点可把 \(2R\) 换成任意更长的整圆，第一行相应取两圆压强差。此处没有对大 \(O\) 求导，积分中绝对值不能带着 \(R^4\) 送到物理厚度。第 10 节还给短圆减去显式热项后带绝对值的力差。

**基础版的三个变化。**

* 在已有小标架的盒内，把作用 Hessian 中的曲率一次项作分部求和。于是条件真密度的强对数凹只需 \(u\,d\ll1\)，\(u\) 为当前长度，\(d\) 为局部边对数上界。每次只放大一个小幂，由较短一级的条件均值与真偏差给下一级标架。
* 在三次多项式换元后保留**推前密度**的全部相对熵。用反向高斯试点对齐，再用奇偶消去一阶。每顶点余项可到 \(C b^{C_0}(\beta^{-3/2}+\beta^{-2}u^2)\)，\(b\) 为可取很慢的正幂。不再为二次系数乘上一个固定比例熵的损失。
* 比较二阶收缩时，物理协方差与点规逆分别用质量 \(b^5/\sqrt u,\ b^5/u\)。在局部周期盒按迹范数或 Hilbert–Schmidt 范数比较整块，免去逐条目求和。统一误差取 \(C b^{200}/(\beta u)\)。乘 \(u^4\) 后的关键量为 \(b^{200}u^3/\beta\)。

## 2　尺度、截面和线性算子

取 \(\max(\gamma,0.260)<a<1/3\)，
\[
 \eta=(1/3-a)/10^5,\quad b=\beta^\eta,\quad \epsilon=\beta^{-1/2},
 \quad r=2^{\lceil\log_2(Rb^2)\rceil},\quad D(u)=32u,\quad
 e=\epsilon b^5,\quad h=\epsilon b^{30}.
                                                                    \tag{F6}
\]
以下先证至 \(R\le\beta^a\)。\(R\le\beta^{0.249}\) 时只需一次初始图，长度 \(u=r\)。其余先取 \(s_0=2^{\lfloor 0.240\log_2\beta\rfloor}\)，将 \([s_0,r]\) 分成有限级 \(s_0<s_1<\cdots<s_J=r\)，均为二的幂，\(b\le s_j/s_{j-1}\le b^3\)。例如取 \(J=\lfloor\log(r/s_0)/(2\log b)\rfloor\)，各段按对数等分后下整到二的幂，因 \(\log(r/s_0)/\log b\) 充分大而成立。级数上界可依赖 \(a\)。

辅助时间长度写 \(T\in[R/2,R]\) 的整数，\(T\ge2\)。沿空间切成三边顶点数在 \([L,3L]\) 的大开盒，保留全部时间。一个大盒内部顶点数 \(M\le C\beta^{10}\)，正边数 \(E=4M-O(M/L)\)。空间端点自由。跨大盒的面上端可删除，下端留跨盒边全 Haar、每面付 \(2\beta\)，每顶点总费用 \(O(\beta/L)\)。记
\[
 \tau=u^{-1},\qquad v(t)=t^3\min(t,T),\quad
 q=M/v(u)+M/L,\quad J_0=1+\log\beta+u/T\le C b^3 .
\]
初始图用 \(u=s_0\) 或短圆的 \(u=r\)。其余称为后续图，\(s_0\le u\le r\)。在后续图有 \(u\le 2\beta^a b^2\)，故 \(b^{300}u^3/\beta=o(1)\)。下文 \(\mathrm{negl}\) 表对 \(\beta\) 比任意固定负幂更小的量，次数与维数都只用到多项式上界。

### 2.1　覆盖和截面

* 初始图要求每面 \(|1-P_p|\le e\)。任一边长至多 \(10u\) 的开小盒，时间按提升格算，沿坐标路规到角点可使边距一至多 \(k_0=Cue\)。每次把一格换过其余坐标只扫 \(O(u)\) 张面。取 \(d=\epsilon u b^{14}\)。有 \(d^2=o(e),\ e u^2=o(1),\ e d u^3=o(1)\)。
* 后续图要求各边长至多 \(10u\) 的同类小盒存在使边距一至多 \(k_0=C h\) 的点标架，取 \(d=\epsilon b^{42}\)。常数倍的 \(h\) 足够，毋须标架有时间周期。

在空间取间距 \(\asymp u\) 的有界交叠小盒，时间取长 \(\asymp\min(u,T)\) 的开弧。帽权和为一，逐边差至多 \(C/\min(u,T)\)，有权的点及其邻边都在本图。时间少于 32 格时，每片单取连同左右邻片的提升，权只在中片非零。两格时按所用的实际时间边选择邻片提升。两局部标架的过渡群元沿一边变化 \(O(k_0)\)，所以每个交片记录一点的 \(k_0\) 精度网值即可确定至 \(Cuk_0\)。交片依不同提升分开，总数 \(O(q)\)。取每个非空记录的一份真实场作中心 \(U^0\)，个数 \(\le e^{Cq\log\beta}\)。同记录两场间的局部点变换在交叠处相差 \(O(uk_0)\)。按帽权作四元数平均后单位化，所得规变使两场逐边对数差至多
\[
                         d_0=C k_0(1+u/T).
\]
权差项用权差总和零，单位化与群乘对易。两种图都有 \(b^6 u d_0=o(1),\ b^3d_0=o(d),\ ud=o(1)\)。

对实三色点函数设
\[
 (D_U z)_i(x)=z(x)-\operatorname{Ad}U_i(x)z(x+\hat i),\qquad
 \Delta_U=D_U^*D_U.
\]
下标 0 表在中心。令 \(P\) 为 \(\Delta_0\ge4\tau^2\) 的点正交列基，\(H=D_0P(P^*\Delta_0P)^{-1/2}\)，\(\mathcal S=(\operatorname{im}H)^\perp\)。写 \(U(a)_j=\exp(a_j)U_j^0\)，\(W(a)\) 是逐边左平凡化指数导数 \(\int_0^1\operatorname{Ad}\exp(ta_j)\,dt\)。面两条正向对角路积为 \(Q_1,Q_2\)，取 \(F_p=Q_1-Q_2\in\mathbb R^4\)，内部作用 \(S_Q=\|F\|^2/2\)，\(B_U=\partial_{\rm left} F\)。截面域 \(\Omega\) 为 \(\mathcal S\) 上 \(\|a\|_\infty<d\)，初始图另加 \(\|F_0+B_0a\|_\infty<3e\)，为凸域。令
\[
             N_a=H^*W(a)^{-1}D_{U(a)}P,\qquad
             w(a)=\det W(a)\,|\det N_a|.                         \tag{F7}
\]
有 \(N_a=N_0+O(d),\ N_0=(P^*\Delta_0P)^{1/2}\)，故逆范数至多 \(u\)。

给出截面控制的细节。取光滑 \(\chi\) 在 \([0,1]\) 为零，在 \([4,\infty)\) 为一。\(0\le\chi\le1\)。令
\[
 \mathcal L=\chi(\Delta_0/\tau^2)\Delta_0^+D_0^*,\qquad
 u^{-1}\|\mathcal L\|_{\infty\to\infty}
            +\|D_0\mathcal L\|_{\infty\to\infty}\le C b^3 .          \tag{F8}
\]
证明如下。点懒游走 \(I-\Delta_0/16\) 被自由端点的标量懒游走逐项支配，其对角到 \(n=u^2\) 至多 \(C/v(\sqrt n)\)，以后取 \(C/v(u)\)。按周期或余弦基，单轴归一基平方至多 \(C/\text{轴长}\)，谱权受 \(e^{-n\lambda/16}\) 控制，逐轴求和即得。于是频段 \(\lambda\le C/t^2,\ 1\le t\le u\) 上
\(\|z\|_\infty+t^2\|\Delta_0z\|_\infty\le C\|z\|/\sqrt{v(t)}\)。
在半径 \(3t+6\) 的局部标架写 \(D_0=D_{\rm fl}+O(k_0)\)，真实开壁按偶反射加倍，折返边置一。用中心为一、半径 \(2t+4\) 外零的帽乘 \(z\)，普通点 Laplace 的右端写为 \(g+D_{\rm fl}^*j\)，有
\[
 \|g\|_\infty\le C\{\|\Delta_0z\|_\infty+
          (t^{-2}+k_0/t)\|z\|_\infty+k_0\|D_0z\|_\infty\},\quad
 \|j\|_\infty\le C(t^{-1}+k_0)\|z\|_\infty.
\]
展开差分平方即可，帽交换子用流 \((\zeta_x-\zeta_y)(z_x+z_y)\) 的散度减 \(z_x\Delta_{\rm fl}\zeta_x\)。无限格标量懒游走 \(n\) 步一差核绝对和 \(\le C(1+n)^{-1/2}\)，因给定每轴步数后为平移二项分布，再平均步数。卷积分两半给二差 \(\le C/(1+n)\)。迭代至 \(\lceil t^2\rceil\) 步并差一次，中心普通梯度至多
\(C[t^{-1}\|z\|_\infty+t\|g\|_\infty+\log(2+t)\|j\|_\infty]\)。
取最大值，吸收 \(Ctk_0=o(1)\)，故协变梯度在频段的行二范至多 \(C\log(2+t)/(t\sqrt{v(t)})\)。

将 \(\chi(\lambda/\tau^2)/\lambda\) 按 \(t=u,u/2,\ldots\) 分成 \(t^2g_0(t^2\lambda)\)，\(g_0(s)=(\chi(s)-\chi(s/4))/s\)，余下最短一项是零点邻域为零的一致光滑乘子。以 \(\lambda=8(1-\cos z)\) 作余弦展开截到 \(\lceil bt\rceil\)，由分部积分尾至多 \(C_j b^{1-j}\)，\(j\) 可任取。多项式核传播距离至多 \(bt+3\)，行二范转一范只乘 \(C b^2\sqrt{v(t)}\)。右端 \(D_0^*\) 在频段贡献 \(C/t\)，左差用刚证的梯度界。大盒维数仅多项式，求和即 F8。

从初始对数 \(a^0\) 作点规 \(\exp z\)，新对数为 \(a^0+D_0z+\mathcal N(z)\)。逐边展开 \(\log(\exp z_x\exp a_j^0\exp(-\operatorname{Ad}U_j^0z_y))\) 得余项上端 \(C(\|z\|_\infty+d_0)(\|D_0z\|_\infty+d_0)\)，两点差同样按乘积差估计。解 \(z=-\mathcal L(a^0+\mathcal N(z))\)，在 \(u^{-1}\|z\|_\infty+\|D_0z\|_\infty\le C b^3d_0\) 上收缩，因 \(b^6u d_0=o(1)\)。高频上 \(\chi=1\)，所得代表 \(H^*a=0,\ \|a\|_\infty<d/4\)。初始图由 \(d^2=o(e)\) 还在面条件严格内区。

### 2.2　测度上下端

对非负规不变权 \(\Phi\)，每份覆盖类的原格积分上端为
\[
      e^{Cq\log\beta}(2\pi^2)^{M-E}
                  \int_\Omega\Phi(U(a))w(a)\,da.                  \tag{F9}
\]
平坦 \(U^0\) 取空间边一、时间同一缝元。原积分下端用 \(e^{-Cq\log\beta}\) 和 \(\mathcal S\) 中 \(\|a\|_\infty<\alpha=\epsilon\log\beta\) 替换前因子与域，可限在这份小图的轨道。此处也允许 \(u<T\)。

简证。以 \(m=\dim P\)，令 \(O\) 是所用开条件去掉 \(H^*a=0\) 后的集合。对固定场，令 \(a=\log((g\cdot U)(U^0)^{-1})\) 逐边取主值，积分
\[
 \int 1_{a\in O}\,1_{\|H^*a\|<\lambda}\,|\det N_a|\,
                                  dg/\operatorname{vol}_m(B_\lambda).
\]
先按 \(U\) 以连续不变权积分，再令 \(\lambda\downarrow0\)，由概率 Haar 和正交分解得 \((2\pi^2)^{-E}\int_{\mathcal S\cap O}\Phi w\)，边界在截面零测。每个开限制是二次不等式，恒定行严格在内。对内区代表 \(g_*\)，写 \(g=\exp(Py+P^\perp z)g_*\)。原点的 \(y\mapsto H^*a\) 导数为 \(N_{a_*}\)，二范 \(\beta^{-40}\) 球内变化 \(O(\beta^{-40})\)，由逐边局部性和正交基即得。固定 \(\|z\|\le\beta^{-45}\) 用原导数迭代，覆盖 \(\|H^*a\|<\beta^{-46}\) 且单射。实际导数行列式与 \(|\det N_a|\) 之比及点 Haar 非常数因子在 \([1/2,2]\)，因维数 \(O(\beta^{10})\)。低维数 \(3M-m=O(q)\) 见 F11，故 \(z\) 球付 \(e^{-Cq\log\beta}\)，得到 F9。内区代表有统一余量，可先取所有有该余量的场，用紧轨道空间上的测度序将连续非负权推广到可测权。

反向将所有使 \(\|a\|_\infty<\alpha\) 的 \(g\) 按**四维**点网格值分组，网距 \(\asymp u\)，时间至多取 \(C(1+T/u)\) 片，精度 \(\alpha\)。组数 \(\le e^{Cq\log\beta}\)。同组固定 \(g_0\)，沿边相对群元经中心搬运后变化 \(O(\alpha)\)，从网点走 \(O(u)\) 步得 \(g=\exp\psi\,g_0\)，\(\|\psi\|_\infty\le C u\alpha,\ \|D_0\psi\|_\infty\le C\alpha\)。在这两个凸限制的整个交上 \(a=O(\alpha)\)。令 \(D'=H^*W(a)^{-1}D_{U(a)}\)，\(W_{\rm pt}\) 为点指数导数。固定 \(P^\perp\) 坐标，实际导数为 \(D'W_{\rm pt}P\)，右乘 \(N_0^{-1}\) 后距一 \(O(u\alpha)\)，因共轭等变给 \(D_0 W_{\rm pt}=W_{{\rm pt},x}D_0+O(\alpha)\)。故在此凸切片上单射。将 \(W_{\rm pt}\) 在 \([P,P^\perp]\) 基下左乘对角块为一、上右块为 \(N_a^{-1}D'P^\perp=O(u\alpha)\) 的单位上三角块阵。所得阵距一 \(O(u\alpha)\)，左上块为 \(N_a^{-1}D'W_{\rm pt}P\)。于是点雅可比乘 \(|\det N_a|\) 除实际导数行列式，绝对值只剩低维 Schur 补的行列式，至多 \(C^{3M-m}\)。余坐标体积 \(\le(C\sqrt M)^{3M-m}\)，合起各组得反向。要限在小图轨道，先用 \(\alpha'<\alpha\)，将 \(\|H^*a\|<\lambda\) 用二范 \(O(u\lambda)\) 的小规变送到零，先令 \(\lambda\downarrow0\)，再送 \(\alpha'\uparrow\alpha\)。

### 2.3　高频及曲率平方费用

置 \(G_U=B_U^*B_U+D_U D_U^*\)。\(\mathcal A_U\) 按边方向分块。在第 \(i\) 块对第 \(j\) 向取两种协变 Laplace 的平均，运输为 \(X_j(x), X_i(x)X_j(x+\hat i)X_i(x+\hat j)^*\)，其中 \(X=\operatorname{Ad}U\)。本向开端按边格 Dirichlet，异向自由。则
\[
 \begin{split}
  B_UD_Uz|_p &=z_xF_p-F_p z_{x+\hat i+\hat j},\\
  G_U&=\mathcal A_U+\mathcal C_U+\mathcal R_U,\qquad
  G_U+\tau^2 I\asymp\mathcal A_U+\tau^2 I .                         \tag{F10}
 \end{split}
\]
\(\mathcal C\) 只有异向块，系数至多本面 \(C|F_p|\)，\(\mathcal R\) 只有同向块，系数至多 \(C|F_p|^2\)。第一式直接对规变求导。写 \(Q_1Q_2^{-1}=s+w\)，两路左速度的交叉系数为 \(sI+[w]_\times=\frac12(I+\operatorname{Ad}(s+w))+O(|F_p|^2)\)。异向相邻边在平坦时与散度项抵消，在本面规到三边为一即得所述余项。最后的二次型比较用边起点帽 \(\zeta\) 作 \(\sum\zeta^2=1\) 的分割，尺度 \(u\)，相邻差 \(O(1/u)\)。对任意有界局部对称阵，分帽的二次型和偏差至多 \(C u^{-2}\|v\|^2\)，因逐项出现帽差平方。在各帽上换局部标架，\(B,D^*\) 及 \(\mathcal A\) 的一阶因子离平坦至多 \(C(k_0+d)=o(1/u)\)。平坦时旋度平方加散度平方恰为各方向边差分的平方和，含本向开端的零延拓。逐帽比较再加回 \(C\tau^2\|v\|^2\) 即可。若帽跨多份时间，先在 \(jT\) 周期上重复向量 \(j=\lceil 20u/T\rceil+1\) 次，最后二次型除 \(j\)。

对 \(A=\mathcal A_U,\Delta_U\)，设 \(R_A=(A+\tau^2)^{-1}\)。同 F8 的懒游走证明，行列块受自由标量核支配，几何级数求和给
\[
 \#\{\lambda(A)\le C_0\tau^2\}\le C M/v(u),\qquad
 (R_A)_{ii}\le C,\qquad (R_A^2)_{ii}\le C J_0.                    \tag{F11}
\]
平方逆在级数中多乘 \(n+1\)。F10 将计数、逆对角和平方逆**迹**上端传给 \(G_U\)。下文 \(R_0=(\mathcal A_0+\tau^2)^{-1}\)。

在 \(\mathcal S\) 上将 \(B_0\) 右奇异值 \(\ge2\tau\) 的正交列基记为 \(T_1\)，其余列为 \(T_2\)。在截面上 \(\|D_0^*v\|\le2\tau\|v\|\)，故 F10–11 给 \(\dim T_2=O(q),\ l=\dim T_1=3(E-M)+O(q)\)。固定低坐标，任取域内点 \(a_*\)，星号表示在该点。定义
\[
 A=B_* W_* T_1,\qquad K_1=(A^*A)^{1/2},\quad L_1=T_1 K_1^{-1},
 \qquad C_1=L_1L_1^* .
\]
因 \(A=B_0 T_1+O(d)\)，在 \(T_1\) 空间比较 \(G_0+\tau^2\) 后用逆二次型变分式得
\[
 K_1\succeq\tau I,\quad C_1\preceq C R_0,\quad
 \operatorname{Tr}C_1^2\le CM J_0,\quad (C_1)_{ii}\le C,\quad
 \|L_1^* m(v)L_1\|_{\rm HS}^2\le C J_0\|v\|^2 .                  \tag{F12}
\]
最后一式用于系数至多相邻 \(|v_j|\) 之和的有界近邻阵。写 \(L_1=R_0^{1/2}E_0,\ \|E_0\|\le C\)，在 \(R_0\) 的本征基中用平方平均，得到上端 \(C\operatorname{Tr}R_0^2(mm^*+m^*m)\)。两局部阵受相邻 \(v_j^2\) 之和的对角阵控制，用 F11。

令 \(\ell(A)=\operatorname{Tr}\log\max(A,\tau^2 I),\ f_*=\|F_*\|_2\)。有
\[
 \begin{split}
 \ell(G_*)&\ge4\ell(\Delta_*)-C(q+J_0 f_*^2)\log\beta,\\
 \log[\det K_1/w(a_*)]&\ge\ell(\Delta_*)-Cq\log\beta
        -\beta f_*^2/32-CM\beta^{-1}(d^2J_0+d^4u^4).
 \end{split}                                                       \tag{F13}
\]
任意固定正小常数都可代替 \(1/32\)。平坦 \(a_*=0\) 时第二行有双向 \(O(q\log\beta)\) 误差。

证明。将 \(\mathcal A_*\) 低根抬到 \(\tau^2\) 得 \(\widehat A\)，只改 \(O(q)\) 秩。\(Z=\widehat A^{-1/2}(\mathcal C_*+\mathcal R_*)\widehat A^{-1/2}\) 满足 \(|\operatorname{Tr}Z|\le C f_*^2,\ \|Z\|_{\rm HS}^2\le C J_0 f_*^2\)，异向一次迹为零，平方用 F12 的同一证明。去掉 \(|\lambda(Z)|>1/2\) 的本征部分，所弃秩和迹绝对值至多 \(C J_0 f_*^2\)。余下用 \(\log(1+t)\ge t-Ct^2\)，再以交错按每秩 \(O(\log\beta)\) 恢复截断对数。补空间边到周期只改 \(O(M/L)\) 秩。此时每方向块是点 Laplace 与其终点平移并搬运后的酉共轭的平均，抬低根后用对数行列式凹性，按秩付回即第一行。

省略星号，置 \(C_P=P^*\Delta P,\ \mathcal K=[B;P^*D^*]\) 为上下堆叠，\(\mathcal J=[WT_1,DP]\) 为左右并列。添 \(WT_2\) 后方阵绝对行列式为 \(w\)，添列范数至多一，故 \(\operatorname{vol}\mathcal J\ge w\)，体积取 Gram 行列式平方根。归一后
\[
 \mathcal K\mathcal J\,\operatorname{diag}(K_1^{-1},C_P^{-1})
 =\begin{pmatrix}A K_1^{-1}&X\\Y&I\end{pmatrix},\qquad
 X=BDP C_P^{-1},\quad Y=P^*D^*W T_1 K_1^{-1}.                     \tag{F14}
\]
\(A K_1^{-1}\) 等距。由 \(P^*D_0^*T_1=0\) 和 F12，
\[
 \|Y\|\le Cdu,\quad\|Y\|_{\rm HS}\le Cd\sqrt M,\quad
 \|X\|\le C u^2\|F_*\|_\infty,\quad
 \|X\|_{\rm HS}\le C(\sqrt{J_0}+du^2) f_* .
\]
末式由 F10。具体令 \(J_P=P C_P^{-1}P^*\)，有 \(\|J_P\|\le u^2,\ \|D J_P\|\le u\)。在
\(J_P=J_{P,0}-J_{P,0}\{D_0^*(D-D_0)+(D-D_0)^*D\}J_P\)
中，中心 \(J_{P,0},J_{P,0}D_0^*\) 各行二范分别至多 \(C\sqrt{J_0},C\)，故 \(J_P\) 行二范至多 \(C(\sqrt{J_0}+du^2)\)。

初始图 \(\|X\|\|Y\|\le C e d u^3=o(1)\)，后续图至多 \(C d^2u^3=o(1)\)。用第二组列消去 \(Y\)，首组上块 \(A K_1^{-1}-XY\) 最小奇异值至少 \(1/2\)。右下角一使整个列阵最小奇异值有多项式下端，先由下块取末坐标再解首块即可。因归一前后的列范数至多多项式，\(\mathcal K\) 限于 \(\operatorname{im}\mathcal J\) 也有该下端。其平方压缩与 \(G\) 只差 \(O(q)\) 个删维及秩变化，故
\(\log\operatorname{vol}(\mathcal K\mathcal J)\ge\log w+\frac12\ell(G)-Cq\log\beta\)。
另一面两组分付体积，首组沿 \(tXY\) 积分对数体积导数，额外至多 \(C\|X\|_{\rm HS}\|Y\|_{\rm HS}\)，第二组额外至多 \(\|X\|_{\rm HS}^2/2\)。又 \(\log\det C_P\le\ell(\Delta)+Cq\log\beta\)。合计误差
\[
 C(J_0+d^2u^4) f_*^2+
 C\sqrt M (d\sqrt{J_0}+d^2u^2) f_* .
\]
第一项系数连同 \(CJ_0\log\beta\) 为 \(o(\beta)\)，第二项配平方即 F13。平坦零点 \(B_0D_0=0\)，\(G_0\) 的正谱是旋度平方与 \(\Delta_0\) 的正谱并，F10 的余项为零，所以平坦双向式成立。

## 3　条件强凸与一阶差分

固定低坐标，用截面上的无源权 \(w(a)e^{-\beta S_Q(U(a))}\) 取高坐标条件律。以下结论用于任意非空开凸切片。对 \(\log w\)，令
\[
 V_a=W(a)^{-1}D_{U(a)},\quad Z_a=P N_a^{-1}H^* .
\]
每行 \(Z_a\) 二范至多 \(C\)，且 \(\|Z_a\|_{\mathfrak S_4}^4\le CM J_0\)，由 \(N_a=(I+O(du))N_0\) 和 F11。这里 \(\mathfrak S_j\) 为奇异值的 \(j\) 范数，\(\|\cdot\|_1\) 对矩阵表示迹范数。\(V_a^{(j)}[v^j]\) 每行局部且至多 \(C|v_i|^j\)。对数行列式求导得
\[
 |(\log w)''[v,v]|\le C\|v\|^2,\qquad
 |(\log w)^{(3)}[v^3]|\le CM J_0\|v\|_\infty^3.                   \tag{F15}
\]
二阶的两项是 \(\operatorname{Tr}V_a'' Z_a-\operatorname{Tr}(V_a' Z_a)^2\)，后者表示矩阵平方的迹。用 \(Z_a\) 行界得 \(\|V_a'[v]Z_a\|_{\rm HS}\le C\|v\|\)。三阶的一因子、两因子同理，三因子用 \(\|Z_a\|_{\mathfrak S_3}^3\le CM J_0\)。逐边 \(\log\det W\) 有相同界。三阶式没有 \(u\) 因子。

**曲率项的分部求和。** 记 \(v\in\operatorname{im}T_1,\ E_v=\|B_0v\|\)，则 \(\|v\|\le u E_v\)，有
\[
 \begin{split}
 |\langle F,F''[v,v]\rangle|&\le C d\|v\| E_v,\\
 |S_Q^{(3)}[x,v,v]|&\le C\|x\|_\infty\|v\| E_v .                 \tag{F16}
 \end{split}
\]
\(F\) 与导数在任一图内点，均对边对数求导。为证，在每面起点插入 F10 的帽平方和，取局部标架，使 \(U_j^0=\exp w_j,\ |w_j|\le C k_0\)。\(a,x,v\) 均按起点共轭，\(F\) 按首尾搬运。于是
\[
 F=d_{\rm fl}(w+a)+O(d^2),\qquad
 F''[v,v]=L_p(v,v)+O\big(d\!\sum_{j\in p}|v_j|^2\big).
\]
\(d_{\rm fl}\) 是普通旋度，\(L_p\) 为平坦零点的常系数二阶双线性式，同方向各面互为平移。三阶式的平坦主部是
\[
        (d_{\rm fl}x)_p\cdot L_p(v,v)
               +2(d_{\rm fl}v)_p\cdot L_p(x,v),
\]
余项总和至多 \(C d\|x\|_\infty\|v\|^2\)。两式都只需控制 \(\sum_p\zeta_p^2 (d_{\rm fl}z)_p\cdot L_p(v,v)\)，其中 \(z=w+a\) 或 \(x\)。将差分移到帽平方与双线性式上，在内区只得边差乘边值及 \(C u^{-1}|v|^2\)。加宽一层的帽仍有界重叠，局部普通边差分平方和由 F10 的逐帽比较至多 \(C E_v^2\)。外壁留下的固定宽度边层用
\[
 |z_0|^2\le C u^{-1}\sum_{j=0}^{u-1}|z_j|^2+
 C\Big(\sum|z_j|^2\Big)^{1/2}\Big(\sum|z_{j+1}-z_j|^2\Big)^{1/2}
\]
沿内法线应用于 \(|v|\)。这是逐个终点望远镜求差再平均，绝对值差受正交搬运后的边差控制。故总上端 \(C\|z\|_\infty(\|v\| E_v+u^{-1}\|v\|^2)\)，提升格始终除重复数。用 \(du=o(1)\) 得 F16。第一行靠局部原边小，允许 \(u^2\|F\|_\infty\) 很大。

因 \(B_U W=B_0+O(d)\)，F15–16 给负对数权 Hessian 在高坐标上至少为 \(c\beta T_1^*B_0^*B_0 T_1\)。令 \(\bar a\) 为真高坐标均值，无源条件律满足
\[
 E\exp\langle\xi,a-\bar a\rangle
        \le \exp(C\epsilon^2\langle\xi,R_0\xi\rangle).              \tag{F17}
\]
确实扣去上述二次下端后的密度乘凸域指标仍对数凹，平移高斯中心再积分保持对数凹。后一条可逐坐标用单调分位匹配证明，对两个归一截面以 \(T_0\) 匹配，中间点的换元导数 \((1-t)+t T_0'\ge(T_0')^t\)。指数倾斜配方，再用对数在零点的切线与 F12 即得 F17。故限在 \(\|a-\bar a\|_\infty<\epsilon b/4\) 仅损失 \(\mathrm{negl}\) 比例。令 \(a_*\) 为截后均值，\(\|a_*-\bar a\|_\infty=\mathrm{negl}\)。以下高频积分算整个凸域，先算截后再付回。涉及稀有事件的偏差概率始终用未截的 F17。

## 4　保留推前相对熵的高频积分

令 \(g\sim\gamma_l=N(0,I_l)\)，\(a=a_*+\epsilon L_1 y,\ x=L_1 y\)。截后 \(y\) 的真密度为 \(p\)，\(E_p y=0,\ \|x\|_\infty\le b\)。以下导数在 \(a_*\) 求，\(\nabla\) 对 \(y\) 求。置
\[
 \begin{split}
 Q_F(y)&=\tfrac12\langle F_*,F''[x,x]\rangle,\qquad
 P_3(y)= S_Q^{(3)}[x^3]/6,\\
 J_4(y)&=\tfrac12(\log w)''[x,x]-S_Q^{(4)}[x^4]/24,\\
 B(y)&=(\nabla P_3(y)-E_\gamma\nabla P_3(g))/3,\qquad
 J_3(y)=\|B(y)\|^2+\|B'(y)\|_{\rm HS}^2,\\
 c_Q&=M^{-1} E_\gamma[J_4+J_3/2].
 \end{split}                                                       \tag{F18}
\]
向量多项式 \(B(y)\) 与表示面导数的 \(B_U\) 分开。高坐标积分 \(I\) 取正交坐标 \(T_1\)，结论为
\[
 \begin{split}
 \log I\le {}&\tfrac l2\log(2\pi/\beta)-\log[\det K_1/w(a_*)]
       -\tfrac12\beta f_*^2-E_\gamma Q_F+M\epsilon^2 c_Q\\
       &+\beta f_*^2/32+CM b^{24}(\epsilon^3+\epsilon^4u^2).
 \end{split}                                                       \tag{F19}
\]
平坦下端 \(a_*=0\) 取 \(F_*=0\)、低坐标先为零，余项改为负，积分只需 \(\|a\|_\infty<\alpha/2\)。

### 4.1　三次项的范数

F12 和 F16 给
\[
 \|B'(y)\|_{\rm HS}\le C\sqrt{J_0}\|x\|,\quad
 |z^*B'(y)z|\le C\|x\|_\infty\|z\|\|L_1z\|,\quad
 \|B'(y)\|_{\mathfrak S_3}^3\le CM J_0\|x\|_\infty^3.              \tag{F20}
\]
中式用 \(\|B_0 L_1z\|\le C\|z\|\)，故算子范数至多 \(Cu\|x\|_\infty\)。末式在 \(L_1\) 前 \(j-1\) 个右奇异方向的正交补上用中式，\(B'\) 的第 \(j\) 个正根及第 \(j\) 个负根的绝对值分别受 \(C\|x\|_\infty s_j(L_1)\) 控制，再用 F12。高斯二次式的方差配对给
\[
 E_\gamma\|B'\|_{\rm HS}^2=2 E_\gamma\|B\|^2,\qquad
 E_\gamma J_3\le CM J_0,\quad E_\gamma|J_4|\le CM .                 \tag{F21}
\]
最后一步用 F12、F15 和局部四阶界。

在下述事件上作高斯试点
\[
 \Gamma=\{\|L_1g\|_\infty\le(\log\beta)/4,\quad
             \|L_1 B(g)\|_\infty\le u b^3\},\qquad
                 g'=g-\epsilon B(g).
\]
\(\gamma_l(\Gamma)=1-\mathrm{negl}\)。第一项由 F12，第二项对 \(L_1\) 每行 \(v\)，\(v B(g)\) 的方差是平均梯度平方的一半，由 F20 至多 \(Cu^2 E\|L_1g\|_\infty^2\le Cu^2\log\beta\)。中心化高斯二次式的双侧尾 \(\le C e^{-ct/\sigma}\)，\(\sigma\) 为标准差。将其写为 \(\sum\lambda_i(g_i^2-1)\)，在 \(|s|\le c/\sigma\) 用对数矩上端 \(Cs^2\sigma^2\) 即得。对多项式个行求并即可。在 \(\Gamma\) 上 \(\|L_1g'\|_\infty\le(\log\beta)/2\)。以下写全高斯期望时，\(\Gamma\) 外对任何出现的固定次多项式都可付 \(\mathrm{negl}\)，因为所有系数、维数及 \(p\) 的支撑半径都有多项式上界。后一条用 \(\|K_1\|\le C\)。

### 4.2　上端与反向试点比较

直接写熵，展开作用和体积，线性项因 \(E_p y=0\) 消失。F19 第一行前两项及 \(-\beta f_*^2/2\) 以外，得到
\[
  -D(p\Vert\gamma_l)-E_p Q_F-\epsilon E_p P_3+\epsilon^2 E_p J_4
                  +O(M\epsilon^3 b^8).
\]
Gram 二次正好是 \(\|y\|^2/2\)，余项由 F15 和逐面五阶界。令 \(\mathcal T(y)=y+\epsilon B(y)\)，在 \(\|L_1y\|_\infty\le b\) 的凸域上导数距一 \(O(\epsilon u b)=o(1)\)，故单射。记 \(D'=D(\mathcal T_\#p\Vert\gamma_l)\)。换元并用 F20 的三次迹界得
\[
 -D(p\Vert\gamma_l)-\epsilon E_pP_3
       =-D'+\epsilon^2 E_p J_3/2+O(M\epsilon^3 b^6).                \tag{F22}
\]
这里 \(y\cdot B(y)-P_3(y)\) 及 \(\operatorname{Tr}B'(y)\) 是线性式。保留 \(D'\) 是以下精度所需。

耦合 \(Y\sim p,\ g\sim\gamma_l\) 使 \(E\|\mathcal T(Y)-g\|^2\le2D'\)。给出支撑可能不凸时的理由。先将推前变量作 \(Z\mapsto\sqrt{1-\delta}Z+\sqrt\delta G\)，\(G\) 为独立高斯。该核保持标准高斯，相对熵不增。所得密度为正且平滑，逐坐标给定前缀作单调分位变换 \(T_0\)。一维换元及高斯分部积分给条件熵
\(\frac12 E|T_0(g)-g|^2+E(T_0'(g)-1-\log T_0'(g))\)。
分位函数为有界平移高斯的混合所产生，增长至多线性，分部积分可截断后取限。按条件链式相加，令 \(\delta\downarrow0\)，取紧耦合子列，用非负连续成本下半连续性，再由单射取回 \(Y\)。此处没有对 \(\mathcal T_\#p\) 假定凸支撑。

在 \(\Gamma\) 上 \(Y,g'\) 连线内 \(\mathcal T\) 双 Lipschitz，且
\(\|\mathcal T(g')-g\|\le C\epsilon^2 ub\|B(g)\|\)。由 F21，
\[
 \begin{split}
 (E\|Y-g'\|^2)^{1/2}&\le C\{\sqrt{D'}+\epsilon^2 ub\sqrt{M J_0}\}
                                  +\mathrm{negl}=:\mathcal E,\\
 (E\|Y-g\|^2)^{1/2}&\le C(\sqrt{D'}+\epsilon\sqrt{M J_0})+\mathrm{negl}.
 \end{split}                                                       \tag{F23}
\]
故 \(Q_F\) 与高斯的均值差至多 \(C bu f_* (\sqrt{D'}+\epsilon\sqrt{M J_0})+\mathrm{negl}\)，配平方后付 \(\beta f_*^2/32+C\epsilon^2 b^2 u^2 D'+CM\epsilon^4 u^2 b^2 J_0\)。

下面比较 \(J_4,J_3\)。对试点 \(g'\)，有
\[
 |E(J_i(g')-J_i(g))|\le CM\epsilon^2 u^2 b^{10}
                +\mathrm{negl},\qquad i=3,4.                       \tag{F24}
\]
两式的一阶项均为奇多项式，均值零。对 \(J_4\)，余项由 F15 的二阶界和局部四次式至多 \(C\epsilon^2 b^2 u^2 E\|B(g)\|^2\)。对 \(J_3\)，令 \(z=B(g)\)，精确展开
\[
 B(g')=z-\epsilon B'(g)z+\tfrac12\epsilon^2 B'(z)z,\qquad
 B'(g')=B'(g)-\epsilon B'(z).
\]
在 \(\Gamma\) 上，\(\|B'(g)\|\le Cub,\ \|B'(z)\|\le Cu^2 b^3,\ \|B'(z)\|_{\rm HS}\le C\sqrt{J_0}u\|z\|\)。展开两平方并用 F21 即 F24。

沿 \(Y,g'\) 的连线，\(J_4\) 的均值差至多 \(C u b^3\sqrt M\,\mathcal E+\mathrm{negl}\)。由 F20，\((B,B')\) 对向量二范和矩阵 HS 范数的合并 Lipschitz 常数至多 \(Cu(b+\sqrt{J_0})=:D_1\)。所以 \(J_3\) 均值差至多 \(C D_1\sqrt{M J_0}\,\mathcal E+C D_1^2\mathcal E^2+\mathrm{negl}\)，用 F21、F24。乘 \(\epsilon^2\)，含 \(\sqrt{D'}\) 项配平方各付 \(D'/8\)，其余含 \(D'\) 项可吸收，因 \(\epsilon^2 u^2 b^6=o(1)\)。剩余至多 \(CM\epsilon^4u^2 b^{24}\)。合入 F22 即 F19。

### 4.3　平坦下端

在 \(a_*=0\) 的高坐标用 \(g'\) 试点。其映射在 \(\|L_1g\|_\infty<(\log\beta)/4\) 上单射，\(\Gamma\) 像在所要求的小图内。用 \(\gamma_l\) 在 \(\Gamma\) 上的归一限制做换元和 Jensen。对数积分扣去 F19 前两项后的下端为
\[
 \log\gamma_l(\Gamma)+E_\Gamma\left[
 \tfrac12(\|g\|^2-\|g'\|^2)+\log\det(I-\epsilon B'(g))
   +\epsilon(\log w)'[L_1g']-\epsilon P_3(g')+\epsilon^2 J_4(g')\right]
                   -CM\epsilon^3 b^8 .
\]
行列式用 F20 展开至二次，\(J_4\) 用 F24。三次多项式 \(P_3(g-\epsilon z)\) 的二阶项 \(P_3''(g)[z,z]\) 为奇，余下 \(\epsilon^4 |P_3(z)|\) 在 \(\Gamma\) 上由 F20 至多 \(C\epsilon^4u^2 b^3\|z\|^2\)，因为 \(6P_3(z)=3z^*B'(z)z\)。其余多项式换回全高斯期望。一次项为零，\((\log w)'[L_1 B(g)]\) 也因中心化而均值零。除 \(J_4\) 外，二次系数
\[
 E_\gamma\{\nabla P_3\cdot B-\tfrac12\|B\|^2
                               -\tfrac12\|B'\|_{\rm HS}^2\}
                       =\tfrac12 E_\gamma J_3
\]
由 F18、F21。故得匹配下端。低坐标恢复二范 \(\beta^{-40}\) 球，体积至少 \(e^{-Cq\log\beta}\)，由局部光滑、维数及 \(\|N_a^{-1}\|\le u\)，作用和对数体积的变化可忽略。F9 下端适用，所有基本时间角与指定角相差至多 \(CT\alpha\)，由群测地距离的双边等距性。

## 5　两个不同质量与共同二阶常数

本节只对后续图。固定任意 \(a_*\) 在图内，证明
\[
 |c_Q-c_{\rm vac}|\le C b^{40}/u,\qquad
 |E_\gamma Q_F|\le C b^{20}u^{-1/2}\sqrt M f_* .                  \tag{F25}
\]
初始图只用 F21 与 \(|E_\gamma Q_F|\le C\sqrt M f_*\)。下文 \(\sigma,\zeta\) 分别为两个质量，
\[
 \sigma=b^5/\sqrt u,\qquad \zeta=b^5/u,\qquad n=\lceil u/b^4\rceil .
\]
有 \(\tau\le\zeta\le\sigma=o(1),\ n=o(\min(u,T)),\ h/\sigma\le C\tau\)。为简洁在本节记 \(D=D_0,\ B_0=B_{U^0},\ G=G_0,\ \Delta=\Delta_0\)。取
\[
 \Pi=I-D(\Delta+\sigma^2)^{-1}D^*,\quad
 C_m=\Pi(G+\sigma^2)^{-1}\Pi,\quad Z_m=(\Delta+\zeta^2)^{-1}D^*,
 \qquad Z_*=P N_{a_*}^{-1}H^* .
\]
若维持第 5 节的估计次序，同质量用在两个点逆会使至少一处失去所需的精度。第 11.4 节改动次序后这一限制消失。以下先证
\[
 \begin{split}
 \|C_1-C_m\|_1&\le CM J_0(d+\sigma^2),\\
 \|Z_*-Z_m\|_{\rm HS}&\le C\sqrt{M J_0}(d+\zeta).
 \end{split}                                                       \tag{F26}
\]

### 5.1　去压缩的迹范数估计

先将 \(C_1\) 回到零点。记 \(A'=B_0 T_1\)，在逆差公式中写
\(A'^*A'-A^*A=A^*(A'-A)+(A'-A)^* A'\)。
第一项左逆乘 \(A^*\) 的 HS 范数 \(\le C\sqrt M\)，右逆 HS 范数 \(\le C\sqrt{M J_0}\)，第二项左右交换。由 F12 和 \(\|A'-A\|\le Cd\)，合计迹范数 \(CM d\sqrt{J_0}\)。这一步若只按相对算子误差 \(du\) 付费就不够。

改成 \(\mathcal S\) 上的全带质量逆 \((B_0^*B_0+\sigma^2)_{\mathcal S}^{-1}\)，下标表示先压缩再取逆并补零。高频付 \(C M J_0\sigma^2\)，低频付 \(Cq/\sigma^2\)。改用 \(C_s=(G+\sigma^2)_{\mathcal S}^{-1}\) 仅增加 \(\le4\tau^2\) 的压缩二次型，逆差的迹范数至多 \(CM J_0\tau^2\)，因原逆平方迹由 F12 及 \(q/\sigma^4\le CM J_0\) 控制。记 \(P_s=I-HH^*,\ R_g=(G+\sigma^2)^{-1}\)。有精确恒等式
\[
 C_s-P_s R_g P_s
   = C_s B_0^* (B_0D)
         [P(P^*\Delta P)^{-1}P^*D^*] R_g P_s.                     \tag{F27}
\]
从 \(C_s(G+\sigma^2)R_g P_s=C_s\) 按 \(P_s+(I-P_s)\) 展开即得，\(DD^*\) 与 \(P_s\) 对易。\(B_0D=O(h)\)，由各面有小标架和 F10。三因子 \(C_sB_0^*\)、中括号、\(R_gP_s\) 分别用 \(\mathfrak S_4,\mathfrak S_4,\mathfrak S_2\)，乘积上端 \(CM J_0\)。第一项用 \(C_s B_0^*B_0 C_s\preceq C_s\)，其余用 F10–11。故 F27 的迹范数 \(\le CM J_0 h\)。另有 \(\|\Pi-P_s\|_{\rm HS}^2\le C(q+M\sigma^4 J_0)\)，高频逐根用 \(\sigma^4/(\lambda+\sigma^2)^2\)。与 \(R_g\) 的 HS 界相乘即得 F26 第一式。这里 \(q/M\le C(b^2 u^{-4}+L^{-1})\)，所有低维费用均在所列余量内。

对 \(Z_*\) 用 \(N_{a_*}^{-1}-N_0^{-1}=N_{a_*}^{-1}(N_0-N_{a_*})N_0^{-1}\)，两逆各用 \(\mathfrak S_4\)，误差 \(\le Cd\sqrt{MJ_0}\)。零点为 F27 中括号。改成 \(Z_m\) 时，低频 HS 平方至多 \(Cq/\zeta^2\)，高频用 \(\zeta^4/(\lambda(\lambda+\zeta^2)^2)\le\zeta^2/\lambda^2\)。故得第二式。

### 5.2　有限传播与局部对照

有
\[
 C_m\preceq C R_0,\qquad
 \sup_i\|\operatorname{row}_i Z_m\|_2+
 \sup_i\|\operatorname{row}_i Z_*\|_2\le C .                        \tag{F28}
\]
行界由 F11、F15。对首式取 \(z=(\Delta+\sigma^2)^{-1}D^*v\)。有
\(\|B_0D z\|\le C h\sigma^{-1}\|v\|\le C\tau\|v\|\)，
\(\|D^*D z\|\le\|D^*v\|\)，\(\|\Pi v\|\le\|v\|\)。所以 \(\Pi\) 在 \(G+\tau^2\) 的能量范数中有界，由自伴对偶在逆范数中亦有界。用 F10 即得。**要点**是 \(h u^{3/2}/b^5=o(1)\)。点规逆 \(Z_m\) 的较小质量 \(\zeta\) 若也用于这里，会要求 \(h u^2/b^5=O(1)\)，在新窗上端无此保证。

将上述所有带质量逆替换为多项式。固定 \(c_0\) 大于所有原矩阵范数，令 \(\mathsf T_j(\cos t)=\cos(jt)\)，对 \(m'=\sigma,\zeta\) 取
\[
 p_{m',n}(\lambda)=
 \frac{1-\mathsf T_{n+1}(1-2\lambda/c_0)/
               \mathsf T_{n+1}(1+2(m')^2/c_0)}
               {\lambda+(m')^2}.                                  \tag{F29}
\]
分子在 \(-(m')^2\) 消失，故次数至多 \(n\)。在 \([0,c_0]\) 为正，误差 \(\le2(m')^{-2}\exp(-c n m')=\mathrm{negl}\)，用双曲余弦公式。所得 \(\widetilde C,\widetilde Z\) 传播距离至多 \(10n\)，\(\widetilde C\succeq0\)。F26、F28 保持，因 \(R_0\) 有常数下端。

将距真实壁 \(100n\) 以外的第一位置分组到边长不超过 \(n\) 的立方格子，时间按周期分段，体积为 \(O(n^4)\)，组数 \(\le CM/n^4\)。每组在邻域中取统一局部小标架，在边长 \(80n\) 的辅助周期四盒内复制所需原边，余边置一。只需各组 \(30n\) 邻域，因 \(n=o(\min(u,T))\)。若一组切到距壁 \(100n\) 内便整组另计。局部色标架按边起点、面首尾作用，在所有闭合收缩中相消。记辅助盒点数 \(M_1=(80n)^4\)，与同一盒全平坦阵比较，有
\[
 \|\widetilde C-\widetilde C^{\rm fl}\|_1
        \le C M_1 J_0 h+\mathrm{negl},\qquad
 \|\widetilde Z-\widetilde Z^{\rm fl}\|_{\rm HS}
        \le C\sqrt{M_1 J_0} h+\mathrm{negl}.                        \tag{F30}
\]
这是**整只辅助盒**的估计，绝对值或迹范数不跨标架平均。证明时先还原带质量逆。该盒所有边距一 \(O(h)\)。在尺度 \(80n\) 上 F10–11 仍成立，因 \(n h=o(1)\)，且 \(\zeta n\ge b\)。\((G+\sigma^2)^{-1}\) 与平坦逆之差，按 F26 开头用一阶矩阵 \([B_0;D^*]\) 的差 \(O(h)\)，得迹范数 \(\le C M_1 h\sqrt{J_0}\)。对任一所用质量 \(m'\)，写 \(R_D=(D^*D+(m')^2)^{-1},\ Z_D=R_D D^*\)，\(D'\) 表平坦，\(E'=D-D'\)。则
\[
 Z_D-Z_{D'}=R_D(E')^*(I-D' Z_{D'})-Z_D E' Z_{D'} .
\]
第一项用 \(R_D\) 的 HS 范数和 \(\|I-D'Z_{D'}\|\le1\)，第二项两端用 \(\mathfrak S_4\)，总 HS 至多 \(C\sqrt{M_1J_0} h\)。故 \(\Pi\) 的差 HS 亦得此界，和中间逆的 HS 范数相乘即可。最后再作 F29 替换。F28 在辅助盒按尺度 \(80n\) 同样成立。

### 5.3　收缩时的误差

给出将 F26、F30 代入 F18 的细节。写 \(\Delta C\) 为一次协方差替换的差。逐面四次项的高斯期望为有限个邻项协方差乘积，改变一根后余下为有界稀疏矩阵，代价 \(\le C\|\Delta C\|_1\)。\(\log\det W\) 是逐边项。截面行列式二阶导数为
\[
        \operatorname{Tr} V_{a_*}''[x,x] Z_*
               -\operatorname{Tr}( V_{a_*}'[x] Z_* V_{a_*}'[x] Z_*).
                                                                    \tag{F31}
\]
改点逆为 \(\widetilde Z\) 付 \(C\sqrt M\|Z_*-\widetilde Z\|_{\rm HS}\)，由 \(\|V'[x]Z\|_{\rm HS}^2\) 期望 \(\le C\|Z\|_{\rm HS}^2\)。再改协方差付 \(C\|\Delta C\|_1\)，因 \(|\operatorname{Tr}(V'[v]\widetilde Z)^2|\le\|V'[v]\widetilde Z\|_{\rm HS}^2\le C\|v\|^2\)。一次迹为局部二次式。上述均允许只取指定一组第一位置，在迹中插入相应对角投影即可，常数不变。

对三次张量 \(T_{ijk}=S_Q^{(3)}{}_{ijk}/6\) 有
\[
 \tfrac12 E_\gamma J_3
      =3\sum T_{ijk}T_{i'j'k'} C_{1,ii'} C_{1,jj'} C_{1,kk'} .     \tag{F32}
\]
中心化二次式的两种配对和 F21 给这个系数。将张量展成从第一条边色到同面边色对 \((j,k)\) 的矩阵 \(U\)，其行列非零数有界，算子范数有界。对 \(C',C''\preceq C R_0\) 均半正定，同面边对投影 \(P_2\) 有
\[
 \|P_2(C'\otimes C'')P_2\|
         \le C\|P_2(R_0\otimes R_0)P_2\|\le C J_0.
\]
首步是正阵张量积次序，末步对每行绝对和用 Cauchy 和 F11，因为每根边只与有界条边同面。因此替换 F32 任一根付 \(C J_0\|\Delta C\|_1\)。按第一面指定一组时，\(U\) 两份可不同，范数界不变。F30 中分组换到平坦导数，局部张量差 \(O(h+d)\)，同理付 \(CM_1 J_0(h+d)\)。F31 及逐面四次项的局部导数替换可用同一上端。先用 F26 在整个大盒替换，再在每组用 F30，所有组的 \(M_1\) 和至多 \(CM\)。

对 \(Q_F\) 只需比较邻项。任一协方差差 \(\Delta C\) 的邻项绝对值之和至多 \(C\|\Delta C\|_1\)，可在邻项取逐项符号作有界稀疏阵。邻项本身有界，故平方和亦受此上端。平坦零点的 \(E F_p''[x,x]\) 在全色共轭下不变，为实四元数。局部标架中 \(F_{*,p}\perp Q_1+Q_2\)，而 \(Q_1+Q_2=2+O(d+h)\)，故其实部至多 \(C(d+h)|F_{*,p}|\)。导数差也为 \(O(d+h)\)，用 Cauchy 即得所需收益。

剩下真实开壁附近 \(O(Mn/L)\) 个第一位置。F32 可用每位置 \(C/\sigma^2\)，因为 \((\widetilde C^2)_{ii}\le\|\widetilde C\|\widetilde C_{ii}\le C/\sigma^2\)，三根中一根取最大条目，其余两根逐行二范。F31 可用 \(C/\zeta^2\)，位置固定后一行一列各取二范。平坦端同理。\(Q_F\) 用每面 \(C|F_{*,p}|\)。由 \(n/L=O(u/L),\ u^4/L=o(1)\)，这些费用均在 F25 余量内。

令 \(c^{\rm loc}(u,b)\) 为全平坦零点按 F29 取核、按 F31–32 和其余局部项作收缩的每顶点值。因传播有限，在任一边长 \(>60n\) 的平坦四周期盒相同。以上给出
\[
 \begin{split}
 |c_Q-c^{\rm loc}(u,b)|&\le C[J_0^2(d+\sigma^2)+
            \sqrt{J_0}(d+\zeta)+(n/L)(1+\sigma^{-2}+\zeta^{-2})],\\
 |E_\gamma Q_F|&\le C\sqrt M f_*[d+
               \sqrt{J_0(d+\sigma^2)+n/L}].
 \end{split}                                                       \tag{F33}
\]

### 5.4　极限常数

令 \(c_N\) 为边长 \(N\) 全平坦四周期盒的 F18，每方向常边及常点规均去掉，\(\tau=1/N\) 用于定义 \(P,T_1\)。第一非零平坦根 \(4\sin^2(\pi/N)>4\tau^2\)。高频协方差正是旋度平方的 Moore–Penrose 逆，点逆为 \(D^+\)。这是 H48 的有限和，亦可直接用 F18、F31–32 定义。为见其与同一极限相合，对所有 \(N\in[u,2u]\) 用本节的质量和 F29。F26 的低维数有界，F28 的能量界因 \(h=0\) 自动成立，\(J_0\) 换为 \(C(1+\log u)\)。于是
\[
 |c_N-c^{\rm loc}(u,b)|\le C(1+\log u)^2 b^{10}/u+\mathrm{negl}.
\]
先取 \(b=(1+\log u)^2\)，误差仍比任意负幂小的部分来自 F29。按翻倍区间求和得 \(c_N\) 存在极限 \(c_{\rm vac}\) 且 \(O((1+\log N)^{22}/N)\) 收敛。再取实际 \(b=\beta^\eta\)，代入 F33 即 F25。平坦的三阶张量在颜色上反对称，内部配对消失，跨两面收缩是一对有序三边的 \(6\det\) 乘半因子。零点 \(V(tx)=D-t[x]_\times A+t^2[x]_\times^2D/3+O(t^3)\)，\(A\) 为边两端点值之和，\(\log\det W(tx)=-t^2|x|^2/3+O(t^4)\)。代回 F31 正是 H48 的前三项。此识别未用有限数值外推。

合并 F13、F19、F25，后续图高频对数除了高斯常数、\(-\ell(\Delta_*)\)、\(M c_{\rm vac}/\beta\) 和保留的 \(-c\beta f_*^2\) 外，上端余项为
\[
      C q\log\beta+C M b^{200}/(\beta u).                           \tag{F34}
\]
例如 \(E Q_F\) 用 \(\beta f_*^2/32+CM b^{40}/(\beta u)\) 吸收，\(\epsilon^4u^2\le C/(\beta u)\)，\(d^4u^4\le C b^{168}/u\)，由 \(u^3/\beta=o(1)\)。平坦下端去掉曲率负项，有相同误差。初始图删去共同 \(M c_{\rm vac}/\beta\)，后一项改成 \(CM b^{30}/\beta\) 即可。

## 6　协变行列式、均值场与一只大盒

设 \(D_T(\theta)=3\int_\xi\omega-H_T(\theta)/T\)。在任一图有
\[
 \begin{split}
 \ell(\Delta_*)\ge {}& T\sum_{x\ {\rm 空间}} D_T(\phi_x(U_*))
       -CM\big[(u^2+\log\beta)/L+1/v(u)\big]
       -C\sqrt M f_*\,T^{-2}\log\beta .
 \end{split}                                                       \tag{F35}
\]
平坦空间边一、时间同一缝元时误差双向，最后一项为零。只取上端所需的粗式时，也可直接令右边所有角为零且删去最后一项。

补空间周期付 \(O(M\log\beta/L)\) 秩费用。用 F11 得
\[
 \ell(\Delta)=3M\log16-\sum_{j=1}^{\lfloor u^2\rfloor}
                    j^{-1}\operatorname{Tr}(I-\Delta/16)^j
                         +O(M/v(u)).
\]
\(\lambda\le\tau^2\) 的有限和与截断对数差 \(O(1)\)，余根的尾由 \(C e^{-c u^2\lambda}\) 控制，再用标量核对角。无限空间平坦缝元的每点全和为 \(D_T\)，时间各色角 \(0,\pm2\theta\) 的根乘积分别为 \(2(\cosh T\omega-\cos\theta')\)，按单位圆分解即可。未截尾按标量步路给 \(O(1/v(u))\)。距外壁 \(u^2+2\) 以内的起点逐点粗付常数，因为 \(\sum_{j\ge1}1/[jv(\sqrt j)]<\infty\) 且一致有界。所有回路伴随迹至多三，零绕或粗式取此方向即可。

对其余起点和净位移 \(w=jT\hat0\ne0\) 的 \(n'\) 步路，给定终点后增量可交换，长 \(k\) 子段净位移二矩 \(\le Ck+(k/n')^2|w|^2\)。逐层将相邻两半程的定序直角路合并，异向交换数至多常数乘两子段净位移的平方和，同向反向对消。得到将路拉直的填充，面数均值 \(\le C(n'\log(2+n')+|w|^2)\)，且留在坐标包内。对固定步路和每个相对面位置，内区起点平移到该面是单射，时间按周期计，故所有起点的弦距和 \(\le\sqrt M f_*\)。伴随迹为 Lipschitz。覆盖格终点概率 \(\le C(n')^{-2}e^{-c|w|^2/n'}\)，将步数平分，一半用最大点质量，另一半用偏移至少 \(|w|/2\) 的有界增量尾，两半互换相加。用
\(\sum_{j\ne0,n'\ge1}(n')^{-2}e^{-c j^2 T^2/n'}\le C/T^2\)
即得 F35。最后一项可吸收进 \(\beta f_*^2/32+CM\beta^{-1}T^{-4}\log^2\beta\)。

为将各项送进筛选，先取无源。在固定图、固定低坐标下，包含 F9 的 Haar 常数，令
\[
 (p_\diamond,\mathfrak e_u)=
 \begin{cases}
 (p_0,b^{30}/\beta),&\text{初始图},\\
 (p_0+c_{\rm vac}/\beta,b^{200}/(\beta u)),&\text{后续图}.
 \end{cases}
\]
由 F34、F35 粗式、\(l=3(E-M)+O(q)\)，整个高坐标对数积分的上端为
\[
 M p_\diamond-c\beta\|F_*\|^2+
 CM\{T^{-4}+\log\beta/v(u)+(u^2+\log\beta)/L+\mathfrak e_u\}.        \tag{F36}
\]
图数、截面重数和低坐标总体积 \(\le e^{C q\log\beta}\)，可吸收到所列误差。正向第一项来自 \((M-E)\log(2\pi^2)+\tfrac l2\log(2\pi/\beta)-3M\int_\xi\omega\)，符号固定。平坦大盒下端取零角，去掉曲率负项，误差同阶。全部大盒合并时每点再付 \(C\beta/L\)。这些下端不依赖尚待证明的标架筛选。

## 7　逐级筛选与不整除的时间圆

先取 \(N_i\) 是 \(2D(r)\) 的倍数。每级空间轴都可分成边长 \(D=D(s_j)\) 的偶数个闭区间，共用端点，积块数 \(Q=V/D^3\)。在原时间 \(R\) 的圆上对固定空间闭块 \(B\) 和整数 \(t\) 定义

* \(\mathcal B_j(B,t)\) 表空间块乘开提升时间区间 \([t,t+D]\) 上没有标架使所有边距一 \(\le h\)。提升的不同时间副本允许不同点标架。
* \(D\le R/2\) 时，\(\mathcal E_j(B,t)\) 要求该四维闭块内每个边长 \(D(s_{j-1})\) 的闭子块都有上一层标架。\(j=1\) 时换成每张面距一 \(\le e\)。
* \(D>R/2\) 时，\(\mathcal E_j(B,t)\) 的空间范围仍限在 \(B\)，时间改为**整条圆的所有起点**。即空间小块完全在 \(B\)，时间提升任取。\(j=1\) 时要求该空间块乘整圆内每张面合格。

这些事件可测，因存在性是紧群上连续函数的最小值条件。置 \(\mathcal A_j=\mathcal B_j\cap\mathcal E_j\)。证明
\[
 \rho_{R,f}\{\text{一份全铺每块在同一 }t\text{ 都有 }\mathcal A_j\}
      \le e^{-c b^{38} Q},\qquad
 \rho_{R,f}(\mathcal B_j(B,t))\le C e^{-c b^{10}}.                 \tag{F37}
\]

### 7.1　开盒小曲率与跨缝标架

在四边长 \(\asymp D\) 的开盒内，若 \(\|F\|\le C\epsilon b^{20}\)，则能规到所有边距一至多 \(C'\|F\|\)。沿坐标路规到角点，一根边扫 \(O(D)\) 张面且重数有界，故初始最大对数 \(\le C\sqrt D\|F\|\)。在平坦中心用 F8 和随后的收缩，四开端用偶反射及余弦谱，取 \(\tau=c_0/D\) 足够小覆盖全部非零点根，\(v(t)\asymp t^4\) 到固定倍 \(D\)。有
\[
              b^6D^{3/2}\epsilon b^{20}=o(1)
\]
由 \(D\le64\beta^a b^2\)。所以得到普通散度为零且 \(D\|a\|_\infty=o(1)\) 的边对数。平坦开盒边格本向 Dirichlet，第一根 \(\ge c/D^2\)，各方向逆对角有一致上端，见 F11 与第一根。Hodge 恒等式和 Cauchy 给
\[
 \|a\|\le CD\|d_{\rm fl} a\|,\quad
 \|a\|_\infty\le C\|d_{\rm fl}a\|,\quad
 \|d_{\rm fl}a\|\le\|F\|+C\|a\|_\infty\|a\|.
\]
吸收末项即得。只对条件均值场使用这个引理。

设每一个被铺的闭大块都满足 \(\mathcal E_j\)。令 \(s=s_{j-1}\)。初始图的全体面合格，包括落在铺块端面的面。后续图需要的小盒可能跨铺块缝。任取边长 \(\le10s\) 的小盒，每个轴至多遇到一条缝，因为 \(D/s\ge32b\)。将各子矩形在所属闭大块内补到边长 \(32s\)，取给出的标架。两个相邻子矩形的标架在共面上的相对群元沿切向边变化 \(\le2h\)。把这个相对群元沿法向逐点常延拓到第二块，左乘它对齐共面，法向边误差不变，切向边误差至多原来的三倍。每次沿同一轴先合相同横截的两半，再做下一轴，共至多四次乘固定常数。因用闭块，跨缝的每一条边在至少一块内。这证明整个小盒有 \(Ch\) 标架。对 \(D>R/2\) 不需切时间，上一层定义已覆盖任意时间提升。

### 7.2　铺满时的保留费用

先考虑两种辅助积分。

1. \(D\le R/2\) 时令 \(m=2\lfloor R/(2D)\rfloor,\ T=mD\in[R/2,R]\)，在此普通 \(T\) 圆的时空四维 \(D\) 闭块全铺上要求每块都有 \(\mathcal A_j\)。其事件按本段的提升边定义，不涉及时间段外的边。
2. \(D>R/2\) 时取 \(T=R\)，只在空间全铺，每块取同一提升时间 \([t,t+D]\)，带源可先付 \(B V/R^3\)。

在对应圆切空间大盒，段内顶点数取 \(D\) 的倍数。每轴丢掉右端最后一排不完整的闭块，保留相间子列，时间若整铺也取相间子列。保留块之间的原格距离 \(\ge D\)，总数在每只大盒内
\[
                    m_0\asymp M/(D^3\min(D,R)).
\]
第二种情形每个面在任一保留块的时间提升里重数 \(\le C(1+D/R)\le C b^2\)。按上节拼接，上一层图可用于所有大盒。用 F9 后，固定图和低坐标，在整个无源高坐标律取 \(\bar a\)，在 F17 的截后律取 \(a_*\) 及 \(F_*\)。F36 已给了整个积分和均值场作用的上端。

若保留块的不同原面满足
\[
                  \sum_{p\text{ 在此块}}|F_{*,p}|^2
                                         \le\epsilon^2 b^{38},      \tag{F38}
\]
提升后的曲率二范至多 \(C\epsilon b^{20}\)。同一均值标架下，若实际点在块内各边 \(|a_i-a_{*,i}|\le\epsilon b^{19}\)，则所有边距一 \(\le C\epsilon b^{20}<h\)。故 \(\mathcal B_j\) 不成立。

至少一半保留块违反 F38 时，因面不交，由 F36 多付 \(c m_0 b^{38}\)。否则至少一半保留块各有一根边的一个带符号色坐标偏离 \(\bar a\) 至少 \(c\epsilon b^{19}\)。在这些坐标上 \(R_0\) 的压缩范数有常数上端。对角用 F11，异点有
\[
                 |R_0(i,j)|\le C s^2 e^{-c\,{\rm dist}(i,j)/s}.
\]
以 \(e^{\zeta_0{\rm dist}(\cdot,j)/s}\) 共轭 \(\mathcal A_0+s^{-2}\)，对称部变化至多 \(C\zeta_0^2/s^2\)，因为相邻系数只乘邻差的双曲余弦。取小固定 \(\zeta_0\) 后求逆即得。\(D/s\ge32b\)，大盒维数至多多项式。对符号坐标和用 F17，先固定每块的坐标与号，再按所有选择求并，费用上端 \(\exp[-c m_0 b^{38}+C m_0\log\beta]\)。这一步用全律，没有把 F17 的截断概率当成整铺概率。

设 \(v_D=D^3\min(D,R)\)。F36 的每点粗误差含切盒费乘 \(v_D\) 至多 \(C_B b^{14}\)。确实 \(v_D/v(s)\le Cb^{12},\ v_D/T^4\le C b^6\)，后续图 \(s^4\mathfrak e_s=b^{200}s^3/\beta=o(1)\)，初始图 \(s_0^4 b^{30}/\beta=o(1)\)。剩余边壁项按 \(L\ge\beta^3\) 更小。分母用 F36 在原 \(R\) 圆、同一 \(s\) 的平坦下端，若时间取 \(T\) 则分母对数乘以 \(T/R\)，共同的 \(TVp_\diamond\) 完全扣掉。故第一种的无源全铺带事件积分 \(Z_T^{\rm all}\) 满足
\[
              Z_T^{\rm all}/Z_R[0]^{T/R}\le e^{-c b^{38}m Q}.       \tag{F39}
\]
第二种直接得到 F37 第一式。这里 \(D>R/2\) 即使小于 \(R\) 也可用，关键在 \(\mathcal E_j\) 已要求整圆的上一层条件。

### 7.3　时间余段及棋盘

对第一种情形回到原 \(R\) 圆。令 \(S\) 为一步无源正转移，\(A\) 为一段长 \(D\) 内所有空间块都插入 \(\mathcal A_j\) 的核，界面磁权各半。时间镜像下事件不变，故 \(A=A^*\)。用 Schatten Hölder，\(m'=m/(m-1)\) 得
\[
 \frac{|\operatorname{Tr} A S^{R-D}|}{Z_R[0]}
 \le\frac{(\operatorname{Tr}A^m)^{1/m}
                  (\operatorname{Tr} S^{(R-D)m'})^{1/m'}}{Z_R[0]}
 \le\left(\frac{Z_T^{\rm all}}{Z_R[0]^{T/R}}\right)^{1/m}.           \tag{F40}
\]
因 \(mD\le R\)，有 \((R-D)m'\ge R\)，对正谱用序列范数单调即可。分数次幂只用于谱求和。两端源权改回相差至多 \(e^{2B V/R^3}\)，每空间块只多 \(O_B((D/R)^3)\)。这证明 F37 第一式，不要求时间整除。

沿每一空间轴按宽 \(D\) 切带，插入本带指定块的事件，界面磁权及源各半。闭块事件在本带可测，法向反射不变，带核自伴。同轴带数 \(N_i/D\) 偶，取相同 Schatten 指数，按三轴依次铺满。除以无插入迹后，任意同网格、同时间的 \(l'\) 个指定块同时有 \(\mathcal A_j\) 的概率至多 \(e^{-c b^{38} l'}\)。共用端面重复的指标照乘。

初始坏面另有对任意指定不同面集 \(\mathcal P\) 的上端
\[
 E_{\rho_{R,f}}\exp\{\tfrac16\textstyle\sum_{p\in\mathcal P}
              \beta(1-\operatorname{Re}P_p)\}\le e^{C|\mathcal P|}. \tag{F41}
\]
每面指派一个所含空间轴，沿该轴转移，时间列源是同一正片乘子。对应步的电卷积耦合从 \(\beta\) 改为 \(\beta/2\)。单边核 \(e^{-s(1-\operatorname{Re}U)}\) 质量 \(\asymp s^{-3/2}\)，由 \(\sin^2\theta\) 角密度积分。归一后维数 \(j\) 不可约分量的根为 \(I_j(s)/I_1(s)\)，由 \(\sin(j\theta)/\sin\theta\) 特征标积分分部即得。\(I_j\) 为 \(e^{s\cos\theta}\) 的第 \(j\) 个 Fourier 系数。各相邻比 \(I_{j+1}/I_j\) 是密度正比于 \(e^{st}(1-t^2)^{j-1/2}\) 在 \([-1,1]\) 的均值，由幂级数或分部积分，导数为方差，故变核在正算子序下至多常数倍原核。张量积、点规投影和两端相同的半片乘子保持此序。同轴各步用 Schatten Hölder 及特征值单调，三组再用普通 Hölder，即得 F41。故一张面违反 \(e\) 代价 \(\le e^{-c b^{10}}\)。

由 \(\mathcal B_j\subset\mathcal A_j\cup\mathcal E_j^c\)，后者取多项式个上一层坏块或坏面的并。级数有固定上界。按平移和上段的单块上端递推得 F37 第二式。该式足以合并压强。多层缺陷的联合界在第 9 节单独给出。

## 8　压强和首根归一

在 \(R>\beta^{0.249}\) 取最后一级 \(u=r\)。要求大盒内所有完整的 \(D(r)\) 闭空间块、所有时间起点都有所需标架。任一小盒均可在空间大盒内补到该尺寸。由 F37、平移和多项式个候选，大盒失败概率 \(\le e^{-c b^{10}}\)。在 \(R\le\beta^{0.249}\) 直接以 F41 将每张面限于 \(e\)，用初始图 \(u=r\)，失败概率同阶。两种情形在**带源原圆**上按坏盒体积比例用 Markov，至少一半积分来自坏盒体积比 \(\le e^{-c' b^{10}}\) 的配置。上端删跨大盒面，坏盒付全 Haar 和源上确界，按至多 \(2^{V/L^3}\) 份名单求和。每顶点损失 \(O_B(e^{-c'b^{10}}\log\beta+L^{-3})\)。

对每只余下的盒固定图和低坐标，高坐标的 \(a_*\) 不含源。整个图内同一列角与 \(\phi_x(U_*)\) 相差 \(\le C R d\)。F35 的角就是这份均值场角，可逐列将 \(R^3 H_R(\phi_x(U_*))+f(\phi_x(U_*))\) 按最大值付费。用 F34–35 吸收所有曲率项，结合 F9、图数、低坐标体积，及平坦指定角的下端，得到 F3，两侧每顶点误差至多
\[
 C_B\left[
 \frac{\log\beta}{Rr^3}+\frac{\beta+r^2+\log\beta}{L}
 +R^{-4}(Rd+\beta^{-1}\log^2\beta)+\mathfrak e_r
 +e^{-c'b^{10}}\log\beta+L^{-3}\right].                            \tag{F42}
\]
初始图恢复 \(c_{\rm vac}/\beta\) 也在 \(\mathfrak e_r\) 内。按 \(R^4\) 放大，第一项至多 \(Cb^{-6}\log\beta\)，后续图 \(R^4\mathfrak e_r\le b^{200}R^3/\beta=o(b^{-4})\)，初始图至多 \(\beta^{-0.004}b^{30}\)。其余逐项 \(O_B(b^{-4})\)。平坦下端的限制是 \(\max_x|\phi_x-\theta|\le CR\alpha\)，跨大盒边的全 Haar 不改变任何时间列。

任意空间周期向上舍入到 \(2D(r)\) 的倍数，新旧共同开内区以外的面按每张 \(2\beta\)，新增边全 Haar，源按列最大值。体积归一也只付 \(O_B((1+\beta)D(r)/L)\)，用 \(|p_R[f]|\le C\beta+B\)。乘 \(R^4\) 后仍在余量内。指定角下端在原空间直接分段作平坦积分即可。因而 F3 的压强式实际已证至任意预置 \(a<1/3\)。

令 \(R'\) 为 \(\beta^a\) 以下最大偶数，用同一正一步谱
\[
 \frac{\log Z_{R'}[0]-\log Z_{R'/2}[0]}{R'/2}
            \le\log\lambda_{\max}\le\frac{\log Z_{R'}[0]}{R'} .
\]
\(H_R(0)=O(R^{-3})\)，故 \(p_\infty=p_0+c_{\rm vac}/\beta+O(\beta^{-4a})\)。按需选 \(a\) 并留下 \(a>\gamma\) 即 F4。对 \(R\to\infty,\ R\le\beta^\gamma\)，用 \(R^3\int_\xi e^{-jR\omega}\to1/(\pi^2 j^3)\) 和 \(Cj^{-3}\) 的支配上端，得到
\[
 \frac{R^3}{V}\log K(R)\to\frac{\pi^2}{15},\qquad
 \frac{R^3}{V}\log X_R\to\frac{\pi^2}{8},\qquad
 \mathcal W_R(\theta)\longrightarrow
            \frac4{3\pi^2}\theta^2(\pi-\theta)^2 .                 \tag{F43}
\]
第二项用稍大的固定指数包括 \(2R\)。最后一项一致于角，因余弦级数为 \(4\pi^{-2}\sum_{j\ge1}(1-\cos2j\theta)/j^4\)，分部积分即可核算。有限 \(R\) 时 \(\mathcal W_R\) 一致有界 Lipschitz，且由第一项 \(\mathcal W_R\ge c\sin^2\theta\)。用 F4 的 \(f=\mathcal W_R\)，Jensen、平移和 Markov 给
\[
 E_{\rho_R}\sin^2\phi_0\le C\beta^{-c},\qquad
 \rho_R\{V^{-1}\sum_x\mathcal W_R(\phi_x)\ge v\}
                   \le e^{-(v-C\beta^{-c})V/R^3}.                  \tag{F44}
\]
对任一指定角窗，F3 的限制下端给 \(\rho_R\) 概率至少 \(\exp[-(\mathcal W_R(\theta)+C\beta^{-c})V/R^3]\)。

## 9　多级缺陷的联合上端与反向奇能量

令 \(B_*=16r,\ D_*=2B_*,\ N_i=B_* n_i,\ n_i\in4\mathbb N,\ A_{\min}=\min_{i<j} n_i n_j\)。仍要求 \(N_i\ge2L\)。取 \(T_x=\cos\phi_x\)。有
\[
 \begin{split}
 \rho_R\{T_x T_y<1/2\}
 &\le C e^{-c b^6}+C n_1n_2n_3 e^{-c b^6 A_{\min}},\\
 0<-\log\lambda_-&\le e^{-c b^6 n_2n_3}
                      \le e^{-c' b^2 N_2N_3/R^2}.                  \tag{F45}
 \end{split}
\]
\(\lambda_-\) 是沿第一**空间**轴转移、保留旁观 \(R,N_2,N_3\) 时，时间缝共同乘 \(-1\) 的奇扇区最大根，按该轴的首根归一。

先给出联合控制，避免把单块概率当作独立。每个间距 \(B_*\) 的粗点取边长 \(D_*\) 的中心闭块。若全块角在 \([0,\pi/4]\) 或 \([3\pi/4,\pi]\) 内，分别标好正、好负，其余标坏。非坏相邻块同号。后续图若最末标架在 \(t=0\) 存在，时间 \(0,R\) 的同一原空间边在两份提升中均距一 \(\le h\)，故点规相对群元 \(g(0,x)g(R,x)^{-1}\) 沿一根空间边差 \(\le2h\)。它的角和 \(\phi_x\) 相差 \(\le C R h\)，由提升的时间路积。全块振幅至多 \(C(D_*+R)h=o(1)\)。初始图若全块每面合格，同一论证用坐标路标架给 \(C D_*^2 e=o(1)\)。故坏块若无缺陷，其全部角均在 \([\pi/6,5\pi/6]\)。

在任意 \(m\) 个指定粗点取最大的坐标奇偶类，至少 \(m/8\) 个，落在同一份闭块铺中。全角中间这一类，整铺由 F44 付 \(e^{-c V/R^3}\)，再做三次空间棋盘，指定 \(l'\) 块费用 \(\le e^{-c b^6 l'}\)。其余缺陷沿 \(\mathcal B_j\subset\mathcal A_j\cup\mathcal E_j^c\) 下溯，必有**本闭块内**一只某级 \(\mathcal A_i\)，或一张坏面。每个根块的候选至多多项式，因每级事件都可直接按空间起点、时间模 \(R\) 和级号列出。不同根块的坏面重数至多八，用 F41 即得 \(e^{-c b^{10} l'}\)。

还需证明同一级 \(i\) 的见证小块在各自根块内任意平移、时间也各不相同的联合费用。每个根块只指定一只。对根块宽的带作三次棋盘，标记在带内可以偏心。此时带核 \(A\) 不必自伴，用偶数指数 \(p\) 的 \(\|A\|_{\mathfrak S_p}^p=\operatorname{Tr}(A^*A)^{p/2}\)，即带与镜像带交替重复。每个原根块最终给出该根块的镜像全铺概率的 \(1/Q_*\) 次幂，\(Q_*=V/D_*^3\)。每一份镜像全铺只来自**一个**原见证，因此所有时间相同，小块的空间起点按三轴各自独立地在偶奇根带内镜像，构成三个一维排列的直积。各轴上这些小区间长 \(D_i=D(s_i)\)，内部不交，中间可能有零长或正长的空隙。

对该全铺沿一轴再切成小区间和正长空隙，每段用 Schatten 指数 \(N_j/\text{该段宽}\)。空隙给普通转移的相应次幂，范数恰为无事件迹的该段宽比例次幂。小区间上的事件本身在法向对称，且 \(N_j/D_i\) 偶，所以它给沿此轴铺满小块的迹的 \(D_i/N_j\) 次幂。除以无事件迹，依次做三轴，总指数为 \((D_i/D_*)^3\)。F37 第一式给
\[
          (e^{-c b^{38} V/D_i^3})^{(D_i/D_*)^3}
                        =e^{-c b^{38} Q_*}.
\]
回代第一次棋盘得 \(l'\) 个同级指定见证的联合费用 \(\le e^{-c b^{38} l'}\)。选最大的一类或一级，因级数有固定上界，损失常数比例。按每根块多项式个可能选择求并，吸收 \(O(m\log\beta)\)。于是
\[
             \rho_R\{\text{这 }m\text{ 个粗点全坏}\}\le e^{-c m b^6}.
                                                                    \tag{F46}
\]

坏块任填正号，标出异号边，共基本面为邻接。每个连通分量与任一基本面交边数为偶。一个大小 \(j\) 的指定分量每边需至少一个坏端点，至多 \(2^j\) 种选法，至少 \(j/6\) 个不同坏点。含一根根边的连通集数至多 \(C^j\)，可由生成树往返编码。大小 \(\ge A_{\min}\) 的对所有根边求并给 F45 第一行第二项。较小分量沿每轴均漏掉一条同向整圈，按面平移知与所有闭路交数为偶。两点异号时某分量与它们间的路交数为奇。其每轴顶点投影须含两点坐标中的至少一个，否则两点所在横截面均不碰该分量，可经所漏整圈相连。分量投影径至多 \(2j+2\)，根边候选至多 \(C(j+1)^3\)。用 F46 求和，再付两点所选根块本身坏的概率，得 F45 第一行。

固定 \(R,N_2,N_3\)，取最大四的倍数 \(n_1\le\exp(c_1 b^6 n_2n_3)\)，\(c_1\) 充分小，\(d_1=N_1/2\)。有 \(E T_0T_{d_1}\ge1/3\)。以 \(S_1\) 为第一轴归一正转移，\(O=T_x\) 为片乘子。因它只连接相反中心特征且范数至多一，
\[
 1/3\le\operatorname{Tr}(O S_1^{d_1}O S_1^{d_1})/
                      \operatorname{Tr} S_1^{2d_1}
             \le2\lambda_-^{d_1}\operatorname{Tr} S_1^{d_1}.
\]
未归一片核严格正，积分底为概率 Haar，核在 \(e^{-C\beta R N_2N_3}\) 与一之间。常数试律下界首根，二次 HS 上端给 \(\log\operatorname{Tr} S_1^{d_1}\le C\beta R N_2N_3\)。首根单重且中心偶，代回吸收多项式即 F45。这里的长轴选择不改变横截面或转移本身。

对 [G36–39](../physical-gauge143/README.md) 的原带和 [WL28、37](../physical-walls141/README.md) 的真实中心化源，原来用 \(\gamma<1/4\) 的上端都可取固定 \(\gamma<1/3\)。例如在长圆两侧各留空 \(s\) 步、余弧 \(m\ge2s\) 时，同一正核的 G36 给 \(I(A:B)\le2\log K(2s)+2\log K(m)\)。\(s\le\beta^\gamma,\ s\to\infty,\ m/s\to\infty\) 时，将 \(m\) 下取至 \(\min(m,\lfloor\beta^{\gamma'}\rfloor)\)，\(\gamma<\gamma'<1/3\)，F43 给 \((\pi^2/60+o(1))V/s^3\)。G39 的交叠时间带取 \(M'=\lfloor\log\beta\rfloor,\ p=\lfloor\beta^{\gamma'}\rfloor\)，附加 \(M'(s/p)^3+M'ps^3\log(2+\beta)/k=o(1)\)，所以同一先固定墙宽再加细的次序有 \(\limsup s^3 E_\rho D_0\le\pi^2/60\)。这一步仅调用原带的有限格比较，未证明热浴的物理慢谱控制。

## 10　六面力的绝对值与逐点校准

### 10.1　任意长整圆

在本节固定格点数，\(N_i\ge2\lceil(2\beta)^3\rceil\)，在 \([\beta,2\beta]\) 改变裸耦合 \(B'\)。不带源，省略方括号。令 \(M'\ge R\) 为任意整数。因 \(K(R)\) 在固定空间随时长递减且 \(\ge1\)，有
\[
 0\le g=p_R-p_{M'}\le (\log K(R))/(RV).
\]
给任意 \(0<a<1/3,\ R\ge\beta^a\)，将 \(K(R)\) 上控到 \(\lfloor\beta^a\rfloor\)，F4 得 \(g\le C_a\beta^{-3a}/R\)，而 \(M'=2R\) 时 \(g=(\log X_R)/(2RV)\)。在有限格
\[
 p_R'=-A_R,\qquad p_R''=\operatorname{Var}_{R,B'}(S)/(RV)\ge0,
 \qquad 0\le A_R\le C/\beta .                                     \tag{F47}
\]
末式由 F41，适用任意时间长度。因此 \(\sup|g'|+\int_\beta^{2\beta}|g''|\le C/\beta\)。对任意不随 \(B'\) 变的实数 \(q'\)，分部积分
\[
 \beta\int_\beta^{2\beta}|A_{M'}-A_R|^2
     =\beta[(g-q')g']_{\beta}^{2\beta}
           -\beta\int_\beta^{2\beta}(g-q')g''
         \le C\sup_{\beta\le B'\le2\beta}|g-q'| .                  \tag{F48}
\]
取 \(q'=0\) 即 F5。于是任意长圆还给
\(\int_\beta^{2\beta}|A_{M'}-A_R|\le C_a(\beta^{-3a}/R)^{1/2}\)。
用 F3 的范围 \(R\le\beta^\gamma,\ \gamma<1/3,\ M'=2R\)，可取
\(q'=H_R(0)/R-H_{2R}(0)/(2R)\)，得到
\(\beta\int|A_{2R}-A_R|^2\le C R^{-4}\beta^{-c}\)，而有符号原函数满足
\(\sup_{b_1,b_2\in[\beta,2\beta]}R^4|\int_{b_1}^{b_2}(A_{2R}-A_R)|\le C\beta^{-c}\)。
同一段内也可取多组固定圆，所有估计沿同一裸历史逐格使用。

### 10.2　较短圆的逐点式

更强的原场结论是，任取固定 \(0<\gamma_0<1/8\)，存在 \(c_0>0\)，使
\[
 \boxed{\quad
 \sup_{\substack{\beta\le B'\le 2\beta\\2\le R\le\beta^{\gamma_0}}}
         B' R^4 | A_{2R}(B')-A_R(B')|\le C\beta^{-c_0}.
 \quad}                                                           \tag{F49}
\]
故这里也有 \(R^4\int_{\beta}^{2\beta}|A_{2R}-A_R|\to0\)。证明的核心是无源压强在 \(u\gg R\) 的绝对误差。F42 的一般带源版直接差商不足以得到 F49。

为说明常数，以下独立选择 \(b=\beta^\vartheta\)，\(\vartheta>0\) 任意充分小，可取 \(0<\vartheta<10^{-6}\)，\(\epsilon=(B')^{-1/2}\)。在扩大的区间 \(\beta/2\le B'\le3\beta\) 用 \(L=\lceil\beta^3\rceil\) 和同一格点数，\(\epsilon\asymp\beta^{-1/2}\)。取 \(s_0=2^{\lfloor0.240\log_2\beta\rfloor}\)。为每个 \(2\le R\le\beta^{0.20}\)，定义
\[
 u_{\rm end}=
 \begin{cases}
 s_0,&R\le\beta^{0.10},\\
 2^{\lfloor\log_2((\beta/R)^{1/3})\rfloor},&\beta^{0.10}<R\le\beta^{0.20}.
 \end{cases}
\]
下证
\[
 |p_R(B')-p_0(B')-H_R(0)/R|
          \le C\left(\frac{b^{24}}{\beta}+
                      \frac{\log\beta}{R u_{\rm end}^3}\right).       \tag{F50}
\]
\(R\) 很小时保留全部格色散 \(H_R(0)\)，没有用大 \(R\) 的渐近代替它。

#### 10.2.1　同时控制一整时间圆

在空间开盒 \(B\) 上称有精度 \(k_0\) 的标架，若在时间提升 \([0,R]\) 上所有边距一 \(\le k_0\)，且标架端点满足
\[
                 g(R,x)=H\,g(0,x),\quad x\in B                    \tag{F51}
\]
其中 \(H\) 是某个与 \(x\) 无关的单位四元数。等价地，在原周期格上可规到距一份空间边为一、时间为同一缝元的平坦场逐边 \(\le k_0\)。任意空间常值的时间链可由只依赖时间的点规移到同一接缝。F51 可按 \(g(t+R,x)=H g(t,x)\) 继续提升，所有边的误差保持。拼接相邻空间闭盒时，共面上的相对群元 \(j=g_1g_2^{-1}\) 满足 \(j(R)=H_1 j(0)H_2^{-1}\)，法向常延拓后 \(j g_2\) 符合同一 \(H_1\)，与第 7 节一样只多固定倍的误差。

若局部有 F51，F9 前的同记录覆盖可改为 \(d_0=C k_0\)，没有 \(u/R\) 损失。仅取空间小盒的帽权，除相邻交片的一个过渡值外，再为每个小盒记录 \(H\) 到 \(k_0\) 精度。在一份提升 \([0,R]\) 上过渡误差 \(O((u+R)k_0)=O(u k_0)\)，同记录两场的局部点变换在 \(0,R\) 相差 \(O(k_0)\)（由左乘的两个 \(H\) 相差 \(O(k_0)\)）。空间帽权差 \(O(1/u)\)，时间权差为零，单位化后直接把末端换为首端，接缝上也只多 \(O(k_0)\)。记录数 \(O(M/(Ru^3))\)，\(M\) 仍指大盒四维点数。其余 F8、F9 不变。

给出初始图的 F51。假设每张面距一 \(\le e=\epsilon b^5\)，空间盒边长 \(O(u)\)，\(u=s_0\)。时间规到仅留最后一缝 \(H_x\)，空间在第零片用坐标路，空间边 \(V_{xy}(t)\) 满足
\[
 |1-V_{xy}(0)|\le C e u,\quad
 |V_{xy}(t)-V_{xy}(0)|\le C e R,\quad
 |H_x V_{xy}(0)-V_{xy}(0)H_y|\le C e R.                             \tag{F52}
\]
后一式把整条时间带消去。故相邻特征角差 \(\le C e R\)。要在局部标架使普通差 \(|H_x-H_y|\le CeR\)，分两种情形。

* 若某点 \(\sin\phi_x\le R/u\)，全盒 \(\sin\phi_x\le R/u+CeRu\le CR/u\)，因 \(e u^2=o(1)\)。与 \(V(0)\) 的交换误差至多 \(C e u\sin\phi_y\)，直接得到所需差界。
* 否则 \(n_x=\operatorname{Im}H_x/\sin\phi_x\) 满足 \(|n_x-n_y|\le C e u\)，将 F52 共轭后除以最小正弦即可。全盒方向落在半径 \(C e u^2=o(1)\) 的球内。取一个固定方向 \(n_0\) 在其中，用 \((1-n_0 n_x)/|1-n_0 n_x|\) 将 \(n_x\) 共轭到 \(n_0\)，在所有时间片做同一变换。相邻变换差 \(O(eu)\)，空间边仍距一 \(O(eu)\)，时间缝差只由特征角决定。

任选一处的 \(H_*\)，有 \(|H_x-H_*|\le C e R u=o(1)\)。置 \(A_x=R^{-1}\log(H_*H_x^{-1})\)，在第 \(t\) 片左施 \(\exp(tA_x)\)。时间边除缝外为 \(\exp(-A_x)\)，缝为 \(\exp(-A_x)H_*\)，距平坦场 \(\le C e u\)。相邻点的规变差 \(\le C e R\)，故空间边也有同阶上端。得到 F51 的 \(k_0=C e u\)。这一构造包括 \(R=2\)。

#### 10.2.2　大空间块的确定性小标架

只在 \(\beta^{0.10}<R\le\beta^{0.20}\) 使用。设空间闭块边长 \(D\le32(\beta/R)^{1/3}\)，\(D\ge s_0\)，时间为原 \(R\) 圆。若其不同原面曲率二范
\[
                            f_0\le\epsilon b^{19},
\]
则有精度 \(C f_0\) 的 F51。证明如下。

选空间曲率二范至多 \(f_0/\sqrt R\) 的一张片，先把它作为时间零点。在该三维开盒作第 7.1 节的坐标路和普通散度规。三维 F8 的 \(v(t)\) 换成 \(t^3\)，开边格逆对角仍有统一上端，因为 \(\sum n^{-3/2}<\infty\)。收缩条件 \(b^6 D^{3/2}f_0/\sqrt R=o(1)\) 成立，故零片所有空间边距一 \(\le C f_0/\sqrt R\)。再规到只留一道时间缝 \(H_x\)。每片空间边与第零片的差 \(\le C\sqrt R f_0\)，而 F52 最后一式左端对全部空间边的二范至多 \(C\sqrt R f_0\)，因带内用 Cauchy，每面重数有界。沿任意长度 \(O(D)\) 的简单坐标路求和，共轭差用二范，与零片空间边的交换误差逐边付费，故
\[
 |H_x-H_*|\le C f_0(\sqrt{DR}+D/\sqrt R).
\]
同上分摊到各时间片，相邻规变变化 \(\le C\sqrt R f_0\)，得到一份距平坦场逐边至多
\[
       k_{\rm rough}=C f_0(\sqrt R+\sqrt{D/R}+D/R^{3/2})             \tag{F53}
\]
的周期代表。时间缝如需移回预定位置，只作时间片常值规变。上述对数都有定义，且 \(b^6 D k_{\rm rough}=o(1)\)。例如
\[
 \epsilon D\sqrt R\le C\beta^{-1/6}R^{1/6},\quad
 \epsilon D^{3/2}/\sqrt R\le C/R,\quad
 \epsilon D^2/R^{3/2}\le C\beta^{1/6}R^{-13/6}\le C\beta^{-1/20}.
\]
粗界乘 \(R\) 后仍保证缝元差趋零，因为 \(R\ll D\)。

在这份平坦中心用 F8，\(\tau=c_1/D\) 足够小，规到 \(H^*a=0,\ D\|a\|_\infty=o(1)\)。此处 \(H\) 在 \(H^*a\) 内仍指高频列基。为免近中心角时错误丢掉低根，分解平坦 \(G_0\) 在 \(4\tau^2\) 以下的 \(a_{\rm lo}\)，余者 \(a_{\rm hi}\)。开空间三轴的非零空间点根、本向开边 Dirichlet 第一根均 \(\ge c/D^2\)，由平坦 Hodge 等式，低边模只能是空间常值的**时间边**，并且低点规的 \(D_0\) 像也只在这些低边模中。于是 \(D_0^* a_{\rm hi}=0\)。时间缝在伴随三色有三支扭相，各支时间 Fourier 根为 \(4\sin^2((2\pi j+\theta')/(2R))\)，因 \(R\ll D\) 每支至多一个低频。归一基沿时间等模，故 \(\|a_{\rm lo}\|_\infty\le C\|a\|_\infty\)。任意这种低向量单独指数化都是空间常值的时间链，给 \(F(a_{\rm lo})=0,\ B_0 a_{\rm lo}=0\)，不必将它除以一个可能很小的根。

在高频用 F11（\(v(t)=t^3\min(t,R)\)，只需逆对角）和谱下端，得到
\[
 \|a_{\rm hi}\|_\infty+D^{-1}\|a_{\rm hi}\|
 \le C\|B_0a_{\rm hi}\|
 \le C f_0+C\|a\|_\infty\|a_{\rm hi}\|.
\]
末步将 \(F(a)-F(a_{\rm lo})\) 沿高坐标线展开，因 \(\|a_{\rm lo}\|_\infty\le C\|a\|_\infty\)，二阶只需付一份高坐标。吸收即得 \(\|a_{\rm hi}\|_\infty\le C f_0\)，将低链并入平坦场即 F51。整个证明用周期上的不同原面，不将时间副本的二范重复计费。

#### 10.2.3　无源粗压强

这里 \(u\in[s_0,u_{\rm end}]\)，\(J_0\) 可大到 \(C(\log\beta+u/R)\)。说明沿用哪些估计。初始图用 \(d=\epsilon s_0 b^{14}\)，后续图用 \(d=\epsilon b^{42},\ h=\epsilon b^{30}\)。F51 使 \(d_0=C k_0\)，故 F8 收缩、F9 及 F10–17 适用。F13 中后续图 \(d^2u^3\le Cb^{84}/R=o(1)\)，初始图仍有 \(e d u^3=o(1)\)。两图都有 \(d^2J_0+d^4u^4=O(1)\)，\(J_0+d^2u^4=o(\beta/\log\beta)\)。

只需 F19 的粗版。由 F20 中间的二次型界按同一极小极大证明，
\[
       \|B'(y)\|_{\rm HS}^2\le C\|L_1y\|_\infty^2\operatorname{Tr} C_1
                                            \le CM\|L_1y\|_\infty^2 .
\]
故 \(E_\gamma\|B(g)\|^2\le CM\log\beta\)，用 F12 高斯行尾及二次式配对。在截后域 F22 的三阶余项包括 F15 至多 \(CM\epsilon^3 b^6(1+u+J_0)\le CM\epsilon^2 b^6\)。用 F22 的推前耦合，在 \(\|L_1g\|_\infty\le b\) 上比较 \(Y,g\)，得
\[
 E\|B(Y)\|^2\le CM\log\beta+
       C u^2 b^2\{D'+\epsilon^2 E\|B(Y)\|^2\}+\mathrm{negl}.
\]
因为 \(Y-g=\mathcal T(Y)-g-\epsilon B(Y)\)。\(\epsilon^2u^2 b^2=o(1)\)，先吸收右边末项，再乘 \(\epsilon^2\) 并在 F22 中吸收 \(D'\)。另外 \(J_4\) 用 \(CM b^4\)，\(Q_F\) 用 \(C b^2\sqrt M f_*\) 配平方。高坐标对数上端在 F36 的相同位置保留 \(-c\beta f_*^2\)，粗余项每点 \(C b^{24}/\beta\)。平坦下端可直接在 \(\|a\|_\infty<\alpha/2\) 的高斯小图将 \(a,-a\) 配对，三次作用抵消，F15 二阶和作用四阶总费用至多 \(CM(\alpha^2+\beta\alpha^4)\)，保留高斯质量 \(1-\mathrm{negl}\)。

现在 F35 上端只要伴随迹 \(\le3\) 的粗式，下端取零角平坦。共同基准为 \(p_0(B')+H_R(0)/R\)，**没有** \(O(R^{-4})\) 损失。故 F36 中每点误差可用
\[
       C\{\log\beta/(R u^3)+(u^2+\log\beta)/L+b^{24}/\beta\}.       \tag{F54}
\]
初始图直接合并即给 F50 第一档。第二档按第 2 节同样的二进尺度分段取 \(s_0\) 到 \(u_{\rm end}\)。每级均 \(D\gg R\)，只做空间全铺。坏块改成没有精度 \(h\) 的 F51，\(\mathcal E_j\) 要求全部空间子块在同一时间圆有上一层 F51，第一层仍只要求全部面合格。跨缝拼接用第 10.2.1 节。F38 的阈值沿用，不再重复提升，直接用第 10.2.2 节的确定性结论。保留块间距、F17 的同时偏差、坐标号选择与第 7 节相同。每块粗费用由 F54 乘 \(R D^3\)，上端 \(C(b^9\log\beta+b^{24}+1)\)，因 \(R D^3\le C\beta\)，比 \(b^{38}\) 小。普通分母始终用相同 \(p_0+H_R(0)/R\) 的平坦下端。空间棋盘与逐级求并仍给单块 \(e^{-c b^{10}}\) 尾。用第 8 节坏盒体积法，舍入付 \(O(\beta u_{\rm end}/L)\)，这在 F50 余量内。证毕。

#### 10.2.4　取差商

令 \(E_R=b^{24}/\beta+\log\beta/(R u_{\rm end}^3)\)。在 \([\beta,2\beta]\) 任一点 \(B'\) 用 \(B'\pm\beta\sqrt{E_R}\) 处的 F50 和凸性夹导数。\(H_R(0)/R\) 在该区间是常数，\(p_0'=-9/(2B'),\ |p_0''|\le C/\beta^2\)。故
\[
         B'\left|A_R(B')-\frac9{2B'}\right|\le C\sqrt{E_R}.         \tag{F55}
\]
第一档乘 \(R^4\) 后，第二个误差为 \(C(\log\beta)^{1/2}R^{7/2}\beta^{-0.36}\le C(\log\beta)^{1/2}\beta^{-0.01}\)。第二档 \(R u_{\rm end}^3\asymp\beta\)。对 \(R,2R\le 2\beta^{\gamma_0}\)，选 \(12\vartheta<1/2-4\gamma_0\)，两档的剩余项均趋零且有负幂余量，即得 F49。若改读六面力，以出边的单位三球左梯度为 \(\nabla_e\)，每个顶点四根出边取平移均值，按 Haar 分部积分
\[
 A_{2R}-A_R=\frac{B'}{12}\sum_{e\ {\rm 出边}}
       ( E_R|\nabla_e S|^2-E_{2R}|\nabla_e S|^2).
\]
因每面半迹对其中任一边的球 Laplace 为 \(-3\) 倍自身，每面计四次。这个式子和 F47–55 都使用同一份原圆。

## 11　进一步扩展到任意固定 \(\gamma<3/8\)

**加强定理。** F3、F4 后两行、F43–46 及第 9 节原带的指数范围可从 \(1/3\) 扩至 \(3/8\)，都取开端。F4 第一行和 F5 相应加强为
\[
 \begin{split}
 p_\infty&=p_0+c_{\rm vac}/\beta+O_\delta(\beta^{-3/2+\delta})
                                                \qquad(\delta>0),\\
 0\le p_R-p_{M'}&\le C_a\beta^{-3a}/R,\qquad
 \beta\int_\beta^{2\beta}|A_{M'}-A_R|^2\le C_a\beta^{-3a}/R,
 \qquad M'\ge R\ge\beta^a,\quad 0<a<3/8 .
 \end{split}                                                       \tag{F56}
\]
本节尚只使用 F49 中的 \(\gamma_0<1/8\)。第 12 节再单独改进。本节给出比第 2–8 节需要更细的四处估计。保留较短路线是为了在不使用本节的强估计时也能独立复算到 \(1/3\)。

重新取 \(\max(\gamma,1/3)<a<3/8,\ \eta=(3/8-a)/10^6,\ b=\beta^\eta\)。其余 F6 的初始图、后续图、级数、\(D(u)\)、\(d\) 和 \(h\) 不变。现在
\[
       u\le2\beta^a b^2,\qquad b^{1000}u^8/\beta^3=o(1).
\]
只在后续图改进。初始图仍限 \(u\le2\beta^{0.249} b^2\)。F8、F10–12、F15–18、F20–22 的证明只需原有的 \(u(k_0+d)b^{O(1)}=o(1)\)、\(J_0\le Cb^3\) 及小图覆盖，所以不变。

### 11.1　不要求列消元乘积小

在 F14 左边，将 \(\mathcal K\) 上下再添一组 \(\delta_1 I\)，\(\delta_1=\beta^{-10}\)，记为 \(\mathcal K_+\)。此处仅为有限维行列式比较。对 \(\mathcal K\) 平方在 \(\operatorname{im}\mathcal J\) 上的压缩，交错仍给 \(O(q)\) 个低根以及与 \(\ell(G)\) 的 \(O(q\log\beta)\) 截断对数差。添行后所有根至少 \(\delta_1^2\)，未截断对数只在低根多付 \(O(q\log\beta)\)，因其余根上升。于是
\[
 \log\operatorname{vol}(\mathcal K_+\mathcal J)
                  \ge\log w+\tfrac12\ell(G)-Cq\log\beta .
\]
另一面仍用第二组列消去 \(Y\)。归一后首组与等距阵 \([A K_1^{-1};0;0]\) 的差为
\[
       [-XY;\ 0;\ \delta_1(W T_1 K_1^{-1}-DP C_P^{-1}Y)] .
\]
首组对数体积上端为该差的迹范数，因为对每个奇异值 \(\log s\le s-1\)，再用迹范数三角不等式。故只需付
\[
             \|X\|_{\rm HS}\|Y\|_{\rm HS}+CM\delta_1 u(1+du).
\]
第二组原费用多 \(CM\delta_1^2 u^2\)。加总得 F13，至多另有 \(CM\beta^{-9}\)。不需要原 \(\|X\|\|Y\|=o(1)\)。仍用 \(J_0+d^2u^4=o(\beta)\)，实际后续图残余为 \(CM\beta^{-1}(d^2J_0+d^4u^4)\)，其中末项的阶为 \(CM b^{168}\beta^{-3}u^4\)。

### 11.2　先有小盒标架再在合并后的开盒重做一次散度规

第 7.1 节的确定性结论仍成立。若边长大于 \(\beta^{0.24}\)，在每条过长轴按中点对半切成共用端点的开子盒，长宽比保持有界。递归到各边 \(\asymp\beta^{0.24}\) 或更小的起始箱，那里用第 7.1 节。对一般层的父盒，所有子盒曲率二范至多父盒的 \(f_0\)。若子盒已有 \(C_* f_0\) 标架，先按第 7.1 节的共面法合并，四向至多乘 \(3^4\) 和一个固定对数换算常数。随即在**整只父盒**用平坦开盒 F8 收缩到普通散度为零。现在只需 \(C_* b^6 D f_0=o(1)\)，由 \(f_0\le C\epsilon b^{20}\) 和 \(D\le64\beta^a b^2\) 一致成立。吸收非线性后得 \(\|a\|_\infty\le 2C_{\rm Hodge}f_0\)，其中 \(C_{\rm Hodge}\) 只依赖长宽比与维数。预取 \(C_*\) 大于这个数和起始常数，归纳闭合。各层的拼接乘数不连乘。此论证可用每步四轴同时二分到边长第一次小于上述门槛，端点取相邻整数，所有中间比例仍有固定界。

### 11.3　用高斯配对校准试点和导数

改进 F19 的误差为
\[
      CM b^{60}\big(\epsilon^3+\epsilon^6u^4\big) .                 \tag{F57}
\]
保留 \(\beta f_*^2/32\) 及所有主项。设 \(T_{ijk}^{y}\) 是 F32 对称张量沿 \(L_1\) 在三根上同时拉回，以下简写 \(t_{ijk}\)。令 \(t_i=(t_{ijk})_{jk}\)，\(A_{ij}^\circ=\operatorname{Tr} t_i t_j\)。有
\[
 B_i(g)=\sum_{jk}t_{ijk}(g_jg_k-\delta_{jk}),\qquad
 B'(y)_{ij}=2\sum_k t_{ijk}y_k,\qquad
 0\preceq A^\circ\preceq C J_0 L_1^*L_1 .
\]
末式因 \(\|B'(y)\|_{\rm HS}^2=4y^*A^\circ y\)，用 F20。置 \(z=B(g)\)。则
\[
 \begin{split}
 \operatorname{Tr}[(A^\circ)^2] &\le CM J_0^3,\qquad
 E\|L_1 z\|^2\le CM J_0^2,\\
 E\|B'(g)z\|^2+|E P_3(z)|&\le C\operatorname{Tr}[(A^\circ)^2],\\
 E\|\nabla J_3(g)\|^2+E\|\nabla J_4(g)\|^2&\le CM J_0^3 .
 \end{split}                                                       \tag{F58}
\]
第一行的迹表示先平方再取迹。先用 F12 和 \(E zz^*=2A^\circ\)。为证第二行，在
\(2\sum_{jkab} t_{ijk}t_{jab} g_k(g_ag_b-\delta_{ab})\)
中分出三次 Wick 多项式
\(:g_k g_a g_b:=g_k g_a g_b-\delta_{ka}g_b-\delta_{kb}g_a-\delta_{ab}g_k\)。
余下线性式为 \(4(A^\circ g)_i\)。三次张量 \(\sum_j t_{ijk}t_{jab}\) 的全部平方和是 \(\operatorname{Tr}[(A^\circ)^2]\)，对称化不增加，高斯方差多 \(3!\) 倍。另有
\[
 E P_3(z)=8\sum_{ijk}t_{ijk}\operatorname{Tr}(t_i t_j t_k).
\]
三份中心化二次式配对必须互相成三角。展开后将 \(\sum_i t_{ijk}t_{iab}\) 与 \(\sum_c t_{jbc}t_{kca}\) 按 \(j,k,a,b\) 配对，二者平方和都为 \(\operatorname{Tr}[(A^\circ)^2]\)，即可。

\(\nabla J_3(g)=2B'(g)z+8A^\circ g\)。对 \(J_4\) 的二次项，用 \(\|L_1^* D L_1\|_{\rm HS}^2\le\|D\|^2\operatorname{Tr}C_1^2\) 及 F15。面四次项对边变量求导得局部三次向量，再左乘 \(L_1^*\)。其线性 Wick 投影系数局部有界，用同一 HS 界。剩余三次部分的均方是两面之间四根协方差的收缩，三根来自跨两面的 Wick 配对，另一根来自 \(L_1 L_1^*\)。取两根条目上界，另两根按绝对值平方平均，用同面邻接数有界和 \(\operatorname{Tr}C_1^2\le CM J_0\)，即 F58。

令 \(\Lambda=1+\epsilon u^2\)。在 F23 中用精确余项
\[
        \mathcal T(g')-g=-\epsilon^2 B'(g) z
                              +\tfrac12\epsilon^3 B'(z) z .
\]
第一项用 F58，第二项在 \(\Gamma\) 上用 \(\|B'(z)\|\le Cu^2 b^3\) 和 F21。于是
\[
      (E\|Y-g'\|^2)^{1/2}
       \le C\sqrt{D'}+C b^8\epsilon^2\Lambda\sqrt M+\mathrm{negl}
          =:\mathcal E_1.                                         \tag{F59}
\]
又有
\[
              |E(J_i(g')-J_i(g))|\le CM b^{16}\epsilon^2\Lambda^2
                            +\mathrm{negl},\qquad i=3,4.            \tag{F60}
\]
对 \(J_4\) 的一阶仍为奇，余项由 \(C b^2\epsilon^2 E\|L_1 z\|^2\) 控制。对 \(J_3\)，F24 后的精确展开中，一、三次幂项均为奇。二次幂系数只涉及 \(E\|B'(g)z\|^2,\ E z^*B'(z)z=2E P_3(z),\ E\|B'(z)\|_{\rm HS}^2\)，用 F58、F20。四次幂系数用 \(\|B'(z)\|\le Cu^2 b^3\)，得 F60。

比较 \(Y,g'\)，在 \(\Gamma\) 上置 \(\Delta=Y-g'\)。对 \(i=3,4\) 都有
\[
 \left|J_i(Y)-J_i(g')-\nabla J_i(g)\cdot\Delta\right|
        \le C b^4 u^2\|\Delta\|(\|\Delta\|+2\epsilon\|z\|).          \tag{F61}
\]
\(J_4\) 由在 \(\|L_1y\|_\infty\le b\) 上的 Hessian 范数 \(C b^2u^2\) 得。对 \(J_3\) 无需求整个域的三次复合项 Hessian。写成
\[
 \|B(y)\|^2=\|z\|^2+2z^*(B(y)-z)+\|B(y)-z\|^2 .
\]
中项在 \(g\) 的线性以外是 \((y-g)^*B'(z)(y-g)\)（张量完全对称），用 \(\Gamma\) 上的算子界。末项用 \(B\) 在凸域内的 \(Cub\) Lipschitz 界。另 \(\|B'(y)\|_{\rm HS}^2=4y^* A^\circ y\)，其范数系数至多 \(C J_0 u^2\)。这证 F61。由 F58–59 和 Cauchy，均值差至多
\[
 C b^9(\sqrt M\,\Lambda\mathcal E_1+u^2\mathcal E_1^2)
                    +\mathrm{negl}.
\]
乘 \(\epsilon^2\)，用 \(\epsilon^2u^2 b^{20}=o(1)\) 吸收 \(D'\) 项，剩余至多 \(CM b^{36}\epsilon^4\Lambda^2\)。

对 \(Q_F\) 也先用试点。\(Q_F(g')-Q_F(g)\) 的一次项为奇，其余取 \(C\epsilon^2 f_* E(\|L_1 z\|_\infty\|L_1 z\|)\le C\epsilon^2 u b^6 f_*\sqrt M+\mathrm{negl}\)，由 \(\Gamma\) 和 F58。再比较 \(Y,g'\) 只付 \(Cbu f_*\mathcal E_1+\mathrm{negl}\)。配平方付 \(\beta f_*^2/32+o(1)D'+CM b^{24}\epsilon^6u^2\Lambda^2\)。合并 F22，因 \(\epsilon^4\Lambda^2\le 2(\epsilon^4+\epsilon^6u^4)\)，得 F57 上端。平坦下端中唯一曾以 \(u^2\) 粗付的 \(\epsilon^4 E P_3(z)\) 已由 F58 控制，\(J_4\) 用 F60，故同样改进。全节在 \(\Gamma\) 外先用多项式矩界，奇偶消项都对全高斯作。

### 11.4　点规逆改按迹范数，协方差先加质量

在后续图改 F25 为
\[
 \begin{split}
 |c_Q-c_{\rm vac}|&\le C b^{180}(\epsilon+u^{-2}),\\
 |E_\gamma Q_F|&\le C b^{60}(\epsilon+u^{-2})^{1/2}\sqrt M f_* .
 \end{split}                                                       \tag{F62}
\]
此时取
\[
     \sigma=\zeta=b^{25}\max(\beta^{-1/4},u^{-1}),\qquad
      n=\lceil b/\sigma\rceil .
\]
这里两种质量可取相同，关键是改变了 F26 第二行的用法。\(n=o(\min(u,T))\)，\(\sigma^2\ge b^{50}\epsilon\gg h+d\)，\(u^{-1}\le\sigma=o(1)\)。F26 第一行的证明仍成立，低频只用 \(q/M\le C(b^2u^{-4}+L^{-1})\)。F28 的投影改在 \(G+\sigma^2\) 的能量范数中比较，因 \(h/\sigma\le C\sigma\)。由 F10 和 \(\sigma\ge\tau\)，仍得 \(C_m\preceq CR_0\)。F29、F30 的证明沿用，辅助盒上 \(n\sigma\ge b\)，局部 \(h/\sigma\le C\sigma\)，可以同样使用这个能量比较。

**需要的额外行界。** 对后续图中心阵，仍用第 5 节的 \(D,\Delta,G\)，写
\[
 Z_0=P(P^*\Delta P)^{-1}P^*D^*,\qquad
 R_g=(G+\sigma^2)^{-1},\quad R_\Delta=(\Delta+\sigma^2)^{-1}.
\]
则
\[
 \sup_i\|C_m e_i\|\le C(\sqrt{J_0}+\log^2\beta),\qquad
 \sup_i(\|Z_0 e_i\|+\|Z_m e_i\|)\le C\sqrt{J_0}.                  \tag{F63}
\]
后一式由 F11，\(D^* e_i\) 只含两个端点。第一式先看 \(R_g e_i\)。因 \(\|G-\mathcal A_0\|\le Ch=o(\sigma^2)\)，用逆差吸收得 \(\|R_g e_i\|\le C\sqrt{J_0}\)，由 \(\mathcal A_0\) 的平方逆对角。再用
\[
 R_g D R_\Delta D^*
    =D R_\Delta^2 D^* -R_g B_0^*(B_0D)R_\Delta^2 D^* .            \tag{F64}
\]
这是 \(GD=D\Delta+B_0^*(B_0D)\) 的直接结果。令 \(y=R_\Delta^2D^*e_i\)。在点谱 \(\lambda\le\sigma^2\) 上用 F8 证明中的梯度行界，取 \(t=1/\sigma\) 并注意 \(t\le T\)，得
\(\|1_{\Delta\le\sigma^2}D^*e_i\|\le C\sigma^3\log\beta\)。
乘两逆后至多 \(C\sigma^{-1}\log\beta\)，左侧再差一次至多 \(C\log\beta\)。对其余点谱按 \(\lambda\asymp t^{-2}\) 二进分段，每段两上界分别 \(Ct\log\beta,\ C\log\beta\)，因 \(v(t)=t^4\)，最短一段用有界性。相加得
\(\|y\|\le C\sigma^{-1}\log^2\beta,\ \|Dy\|\le C\log^2\beta\)。
且 \(\|R_g B_0^*\|\le1/\sigma,\ \|B_0D\|\le Ch\)，故 F64 的各列至多 \(C\log^2\beta\)。用 \(C_m=\Pi R_g\Pi\) 与 \(\|\Pi\|\le1\) 即证 F63。

**替换次序。** F31 先把 \(Z_*\) 换为 \(Z_0\)，按原来 F26 的两份 \(\mathfrak S_4\) 界只付 \(CM d\sqrt{J_0}\)。再把 \(C_1\) 换成 \(C_m\)，按 F26 第一行与 F31 的有界二次型付费。此时才改 \(Z_0\) 为 \(Z_m\)。高频奇异值差 \(\sigma^2/[\sqrt\lambda(\lambda+\sigma^2)]\le\sigma^2\lambda^{-3/2}\)，低根按 \(C/\sigma\)，故
\[
      \|Z_0-Z_m\|_1\le C(MJ_0\sigma^2+q/\sigma)
                            \le C M J_0\sigma^2 .                 \tag{F65}
\]
为与迹范数配对，需
\[
       \|E_{C_m}\{V'[x] Z V'[x]\}\|\le C b^5,\qquad Z=Z_0,Z_m .
                                                                    \tag{F66}
\]
\(V'\) 每行仅涉及本边颜色和两端点，系数有界。对第一根边 \(i\) 和末点 \(p\)，矩阵元受常数倍的
\(\sum_{j\sim p,\ z\sim i}|(C_m)_{ij}|\,|Z_{zj}|\)
控制，颜色按有界数目求和。行绝对和用 \(C_m\) 行二范与 \(Z\) 行二范，后者有 F28 的常数界，零点同理。列绝对和用 \(C_m\) 与 \(Z\) 列二范，由 F63 足够。取行列和的几何平均即 F66。F31 首项的 \(E V''[x,x]\) 是有界局部阵，直接配迹范数。因此 F65 替换总费用至多 \(CM b^5 J_0\sigma^2\)。这里若在替换协方差之前使用 F66，就缺少 \(C_1\) 的行二范依据，单靠 F12 的正阵序不允许这么做。

接下来改 F29 的有限传播多项式，再按组用 F30。F32 的同面张量压缩不变，\(Q_F\) 用 F33 的第二行。开壁的第一位置粗付 \(C(1+\sigma^{-2})\)，占比 \(O(n/L)\)，有 \(n\sigma^{-2}/L\le C b\,u^3/L\ll u^{-2}\)。合起得到
\[
 \begin{split}
 |c_Q-c^{\rm loc}|&\le C\{J_0^2(d+\sigma^2)+b^5J_0\sigma^2+
                               (n/L)(1+\sigma^{-2})\},\\
 |E_\gamma Q_F|&\le C\sqrt M f_*[d+\sqrt{J_0(d+\sigma^2)+n/L}].
 \end{split}
\]
平坦参考盒 \(N\in[u,2u]\) 仍可同样比较 F18，F63 的高频行界在平坦周期盒由点 Fourier 基或同样梯度证明，\(J_0\) 可取 \(C(1+\log u)\)。在参考盒先取 \(b_f=(1+\log u)^2,\ \sigma_f=b_f^{25}/u,\ n_f=\lceil b_f/\sigma_f\rceil\)，上述同一比较给
\[
              |c_N-c_{\rm vac}|\le C(1+\log N)^{130}/N^2            \tag{F67}
\]
（同一多项式先比较 \(N\in[u,2u]\) 的任意两盒，再按翻倍区间求和）。因 F29 尾比任意负幂小，且 \(b_f^{55}(1+\log u)^2\le(1+\log u)^{112}\)，所列次数有余量。再对实际 \(b,\sigma\) 比较同一参考盒，\(N\asymp u\) 且 \(u\ge s_0\) 时 \((1+\log N)^{130}\le C b^{130}\)，即得 F62。F67 是终值收敛率，不给无显式常数的有限格小数作严格误差认证。

### 11.5　各级合并

将 F34 的后续图费用换成
\[
 Cq\log\beta + CM b^{220}
        \{\beta^{-3/2}+\beta^{-3}u^4+\beta^{-1}u^{-2}\}.             \tag{F68}
\]
F13 的辅助行、F57、F62 逐项均在其中。具体地 \(E Q_F\) 付 \(\beta f_*^2/32+CM b^{120}(\epsilon+u^{-2})/\beta\)，F13 新余项中的 \(d^4u^4/\beta=\beta^{-3}b^{168}u^4\)，其余由 F57 直接给出。令 \(\mathfrak e_u\) 为 F68 后项除 \(CM\)。在新窗上
\[
 u^4 \mathfrak e_u\le C b^{220}
          (u^4/\beta^{3/2}+u^8/\beta^3+u^2/\beta)=o(b^{-14}).
\]
故第 7 节的 \(v_D\mathfrak e_s\) 仍有足够余量，因 \(v_D/s^4\le Cb^{12}\)。开盒小曲率用第 11.2 节代入，F37–41、F46 的整铺及联合上端不变。F42 的最终空间舍入新增
\(O_B(R^4(1+\beta)D(r)/L)=O_B(b^2\beta^{5a-2})=o(b^{-4})\)，其余各项也满足原精度，且 \(R d=o(b^{-4})\)。因此 F3 证至新 \(a\)。在该窗口顶端取最大偶数与其半长估首根，先给 \(p_\infty=p_0+c_{\rm vac}/\beta+O_a(\beta^{-4a})\)，再留任意严格余量，即得本节加强定理。F56 第二行沿用 F47–48，先在同一裸耦合下用正谱单调将 \(R\) 下取至 \(\lfloor\beta^a\rfloor\)。

第 10、11 节的两个端点可分别核算。F68 若取 \(u\) 与 \(\beta^{3/8}\) 同阶，\(u^8/\beta^3\) 不再变小。F49 若取 \(R\) 与 \(\beta^{1/8}\) 同阶，F55 的 \(R^4/\sqrt\beta\) 也不再变小。这两项分别限制这里的证明，不能据此判定真实热迹或力差在端点处失效。

## 12　短轴上的二阶比较与更大的逐点力窗口

**逐点力加强式。** F49 可取任意固定 \(\gamma_0<1/6\)。更具体地，仍在第 10.2 节的固定格点数和扩大的裸耦合区间上，任意 \(\delta>0\)，当 \(\beta^{0.10}<R\le\beta^{0.20}\) 时
\[
 \boxed{\quad
 p_R(B')=p_0(B')+\frac{c_{\rm vac}}{B'}+\frac{H_R(0)}{R}
                        +O_\delta(\beta^{-1+\delta}R^{-2}).
 \quad}                                                           \tag{F69}
\]
故在 \(\beta\le B'\le2\beta\) 上
\[
 B'\left|A_R(B')-\frac9{2B'}-\frac{c_{\rm vac}}{(B')^2}\right|
                         \le C_\delta\,\beta^{-1/2+\delta}/R .      \tag{F70}
\]
本节和 F56 在不同的纵横比上用同一二阶系数。这里只取无源的平坦角零，才能在大空间截面上保留 \(H_R(0)/R\) 的精确值。以下给出误差证明。

取 \(0<\vartheta<10^{-7}\) 充分小，\(b=\beta^\vartheta,\ \epsilon=(B')^{-1/2}\)。按第 10 节用 F51 的整圆标架，终点改为
\[
 r_1=2^{\lfloor\log_2[(\beta R)^{1/3} b^{-300}]\rfloor}.
\]
仍有 \(r_1/s_0\) 大于 \(b^3\)，在其间按 F6 分级。令 \(s_0\le u\le r_1\) 是任一后续图的长度，\(J_0=1+\log\beta+u/R\asymp u/R\)。特别
\[
 \begin{split}
 J_0&\le C b^{-300}(\beta/R^2)^{1/3},\qquad
 \epsilon^2u^2J_0\le Cb^{-900},\\
 d\sqrt{J_0}&\le Cb^{-108} R^{-2},\quad d=\epsilon b^{42},
 \quad h=\epsilon b^{30},\qquad
 u^4 R^2/\beta^2\le C b^{-1200}.                                  \tag{F71}
 \end{split}
\]
后两式用 \(R^5\le\beta\)。F51 的初始图与第 10.2.1 节相同。第 10.2.2 节的确定性结论延至 \(D\le32r_1\)，证明可只在边长 \(\asymp s_0\) 用 F53，再每次沿空间三轴二分拼回。每个子盒都有 F51 的精度 \(C_* f_0\)，共面拼接后将整个父盒当成一份平坦缝元附近的图，用第 10.2.2 节后半的高低模论证重新给出 \(C_* f_0\)，与第 11.2 节一样预置固定 \(C_*\)。只需 \(b^6D f_0=o(1),\ R\ll s_0\)，这里即使 \(r_1>(\beta/R)^{1/3}\) 也满足。

### 12.1　高坐标余项在 \(J_0\) 很大时的核算

F13 按第 11.1 节添行，F17 仍成立。改进 F57 的变量依赖，误差可取
\[
          CM b^{60}(\epsilon^3+\epsilon^4 J_0^3+\epsilon^6u^4).
                                                                    \tag{F72}
\]
由 F71，括号内各项 \(\le C/(\beta R^2)\)。下面特别检查三阶迹、试点及 \(A^\circ\) 项。

由 F8、F11 的谱计数证明，对 \(w\in[\tau,1]\) 有
\[
 \#\{\lambda\le Cw^2\}\le C M (w^4+w^3/R),\qquad
 (1_{\lambda\le C w^2})_{ii}\le C(w^4+w^3/R)                       \tag{F73}
\]
用于 \(\Delta_0,\mathcal A_0\)，取懒游走步数 \(\asymp w^{-2}\)。这使 F15 中 \(Z_a\) 的三次奇异值和至多 \(CM(1+\log\beta)\)，因为非零点规高根每个二进频段只多乘 \(C w^{-3}\)。第一、二因子的三阶导仍用行界，故 \(\log w\) 三次余项至多 \(CM\epsilon^3 b^4\)。\(L_1\) 同样有 \(\sum s_j(L_1)^3\le CM(1+\log\beta)\)，用 F12 和 F73 的带质量计数。F20 的三次迹界亦只需 \(C M(1+\log\beta)\|x\|_\infty^3\)。由第 10.2.3 节的 HS 界，\(E_\gamma\|z\|^2\le CM\log\beta\)。F58 直接保留原来显示的 \(J_0\) 幂。

现在置
\(\Lambda_1=J_0^{3/2}+\epsilon u^2\)。
F59 用 \(\Lambda_1\) 代 \(\Lambda\)，因 \(E\|B'(g)z\|^2\le CM J_0^3\)，\(\Gamma\) 上 \(\|B'(z)\|\le Cu^2 b^3\)，故可取
\[
      \mathcal E_1=C\sqrt{D'}+C b^8\epsilon^2\Lambda_1\sqrt M
                                       +\mathrm{negl}.
\]
F60 的二次幂系数至多 \(CMJ_0^3\)，四次项至多 \(CM u^4 b^7\)，故原式以 \(\Lambda_1\) 成立。F61 中 \(J_4,\ \|B(y)\|^2\) 的部分保持 \(C b^4 u^2\) 系数。对 \(\|B'(y)\|_{\rm HS}^2=4y^* A^\circ y\) 单算。记 \(\Delta=Y-g'\)，扣除 \(8(A^\circ g)\cdot\Delta\) 后，余下
\[
   4\Delta^* A^\circ\Delta-8\epsilon (A^\circ z)\cdot\Delta,\qquad
   E\|A^\circ z\|^2=2\operatorname{Tr}[(A^\circ)^3]
                     \le C M u^2 J_0^4 .
\]
末步由 \(\|A^\circ\|\le C J_0u^2\) 和 F58。关键是
\(\epsilon u J_0^2\le C J_0^{3/2}\)，由 F71。故两份 \(J_i\) 的均值差从 \(Y\) 到 \(g'\) 至多
\[
  C b^9\{\sqrt M\,\Lambda_1\mathcal E_1+J_0u^2\mathcal E_1^2\}
                    +\mathrm{negl}.
\]
乘 \(\epsilon^2\) 后，F71 允许依旧吸收 \(D'\) 项，剩余至多 \(CM b^{36}\epsilon^4\Lambda_1^2\)。\(Q_F\) 的试点余项相应为 \(C\epsilon^2 u b^3 J_0 f_*\sqrt M\)，因为 \(E\|L_1 z\|^2\le CMJ_0^2\)。用 \(J_0\le\Lambda_1\) 与同一配平方。平坦下端三次试点余项由 \(E P_3(z)\) 的 \(CM J_0^3\) 上界给出。合并即 F72。若在 \(A^\circ z\) 一项直接付 \(J_0 u^2 \|z\|\)，这里会有额外损失。

### 12.2　对低频三根同时作计数

取
\[
         \sigma=\zeta=b^{25}/R,\qquad n=\lceil b/\sigma\rceil .
\]
则 \(\tau\ll1/R\le\sigma,\ \sigma^2\gg h+d,\ n=o(R)\)。本节要证
\[
 |c_Q-c_{\rm vac}|\le C b^{180}R^{-2},\qquad
     |E_\gamma Q_F|\le C b^{60} R^{-1}\sqrt M f_* .                 \tag{F74}
\]
当 \(u\gg R\) 时，若将 F26 的 \(J_0\) 和 F32 的 \(J_0\) 都付到低频误差，幂次不够。先处理正的质量差。记
\[
 C_{\sigma,T_1}=T_1(K_1^2+\sigma^2)^{-1}T_1^*,\qquad
 E_c=C_1-C_{\sigma,T_1}\succeq0,\qquad
 R_\tau=(\mathcal A_0+\tau^2)^{-1}.
\]
F12 给 \(E_c\preceq C R_\tau\)，\(K_1^2\) 的 \(\le Cw^2\) 根数受 F73 同样上端控制。于是
\[
                 \operatorname{Tr} E_c\le C M\sigma^2\log\beta .
                                                                    \tag{F75}
\]
确实每段差根至多 \(C\sigma^2/[w^2(w^2+\sigma^2)]\)，乘 F73 根数后每段至多 \(CM\sigma^2\)，用 \(\sigma R\ge1\)。

将 F32 右边除以 3 的三线性收缩记为 \(\mathcal Q(C',C'',C''')\)，同一个对称张量在两端。三个矩阵为正时非负并逐项单调，因为它就是向量与正张量积的二次型。替换 \(C_1\) 为 \(C_{\sigma,T_1}\) 的每一份差，至多
\(C\,\mathcal Q(E_c,R_\tau,R_\tau)\)。
把 \(R_\tau\) 按 \(\mathcal A_0+\tau^2\) 的 \(\lambda\asymp w^2,\ \tau\le w\le C\) 分成二进频段 \(R_w\)，则
\[
       \|R_w\|\le C w^{-2},\qquad
       (R_w)_{ii}\le C(w^2+w/R).                                  \tag{F76}
\]
第一段含全部最低根，末段为固定尺度。对后两根各取一段 \(w,v\) 有以下两种估计。

1. 若 \(w\ge v,\ w\ge\sigma\)，按正序用 \(C w^{-2} I\) 上控 \(R_w\)。单位阵使两端张量有一个公共指标，另两对必在它的固定邻域。\(R_v\) 条目至多 \(C(v^2+v/R)\le Cw^2\)，而 \(E_c\) 的邻项绝对值之和至多 \(C\operatorname{Tr} E_c\)。故这两段的费用至多 \(C\operatorname{Tr} E_c\)。两段互换同理。
2. 若 \(w,v<\sigma\)，改用 \(E_c\preceq C R_\tau\)，将第一根也分段。设三者最大频率 \(t\)，另两者 \(t_1,t_2\) 都 \(\le\min(t,\sigma)\)。将最大频率根上控为 \(Ct^{-2} I\)，同样按公共指标计，费用至多
\[
          C M t^{-2}(t_1^2+t_1/R)(t_2^2+t_2/R)
                  \le C M(\sigma+1/R)^2.
\]

有 \(O((1+\log\beta)^3)\) 个段组，故 F32 这一步的总误差至多 \(CM\sigma^2(1+\log\beta)^4\)。该比较在全盒用同一张量，尚未按第一位置截组。F31 和面四次只需 F75。这里没有假定 \(E_c\) 和 \(\mathcal A_0\) 可同时对角化。

### 12.3　带质量部分的替换

F26 对 \(C_{\sigma,T_1}\) 的替换估计改为
\[
 \begin{split}
 C_{\sigma,T_1},C_m&\preceq C(\mathcal A_0+\sigma^2)^{-1},\\
 \|C_{\sigma,T_1}-C_m\|_1&\le C M(1+\log\beta)^2
                         (d+h J_0^{1/4}+\sigma^2).
 \end{split}                                                       \tag{F77}
\]
首行对受限逆用 F12 的变分比较，加上质量后保留同一个常数，\(C_m\) 用第 11.4 节。第二行逐项如下。

* 带质量的两份高频逆之间改 \(A\) 到 \(B_0 T_1\)，按 F26 的 HS 两乘，现带质量逆平方迹至多 \(CM(1+\log\beta)\)，因 F73 从 \(w\ge\sigma\) 求和，\(\sigma R\ge1\)。更低一整段用 \(\le C M\sigma^4\) 根数。因此费用 \(\le CM d\sqrt{1+\log\beta}\)。
* 添回低坐标付 \(Cq/\sigma^2\le CM\sigma^2\)。压缩阵加 \(D_0D_0^*\) 用 \(C M\tau^2(1+\log\beta)\)。
* F27 的三份 Schatten 范数中，仅中括号无质量，\(\mathfrak S_4\) 至多 \(C(MJ_0)^{1/4}\)。另外两份用带质量根数，费用至多 \(CM h J_0^{1/4}(1+\log\beta)^{3/4}\)。
* \(P_s\) 改 \(\Pi\) 的 HS 差平方 \(\le CM\sigma^4(1+\log\beta)\)，按 F73 低于 \(\sigma\) 一段全计，其余按 \(\sigma^4/w^4\) 计。和带质量逆 HS 范数相乘。

这证明 F77。两端都受带质量标量比较，故改 F32 的余下部分，按同面边对压缩每次只乘 \(C(1+\log\beta)\)，用 F11 在尺度 \(1/\sigma\le R\) 上的平方逆对角。无需给 F27 的中间投影阵另作支配。

对 F31，先改 \(Z_*\) 到 \(Z_0\) 的费用仍为 \(CM d\sqrt{J_0}\)，由 F71 足够。再用 F75、F77 改协方差。F65 的计数按 F73 给
\[
            \|Z_0-Z_m\|_1\le CM\sigma^2(1+\log\beta).
\]
因为 \(\sum_{\lambda\ge4\tau^2}\lambda^{-3/2}\le CM(1+\log\beta),\ q/\sigma\le CM\sigma^2\)。F63 的第一式改用 \(\mathcal A_0+\sigma^2\) 的平方逆对角，至多 \(C(1+\log\beta)^2\) 的行二范，F64 的估计只用 \(t\le1/\sigma\le R\)。对 \(Z_0 e_i\) 及 \(Z_m e_i\) 的列二范避免用 \(\sqrt{J_0}\)。按 F8 的梯度行界在 \(t\le u\) 的频段分别估计，平方至多
\[
                   C\log^2(2+t)\, t^2/v(t).
\]
按二进 \(t\) 求和有一致上端，因 \(t^2/v(t)\le 1/t\) 对 \(t\ge1\) 成立。\(Z_0\) 不含低于 \(4\tau^2\) 的根，\(Z_m\) 在低于 \(\sigma^2\) 的一段直接以 \(t=1/\sigma\) 估计。因此 F66 仍可用，实际只损失对数因子。

最后 F29–30 局部比较用边长 \(80n\) 的辅助周期四盒，所有轴同长，\(n\sigma\ge b\)，F11 只需 \(C(1+\log\beta)\) 的上端。真壁费用 \(C M(n/L)(1+\sigma^{-2})\) 更小。\(Q_F\) 用 F75、F77 的邻项平方和、F33 的局部实部论证和 F71。平坦极限按 \(N\in[R,2R]\) 使用 F67 和第 11.4 节的同一多项式比较。合起得 F74。特别，均值场曲率一次项配方后与二阶系数的误差都能按 \(CM b^{180}/(\beta R^2)\) 付清。

### 12.4　合并到作用导数

后续图的无源大盒共同基准为 \(p_0(B')+c_{\rm vac}/B'+H_R(0)/R\)。F13 的 \(d^4u^4/\beta\le C b^{168}u^4/\beta^3\) 由 F71 控，\(d^2J_0/\beta\) 更小。F72、F74 给上端和匹配下端的每点余项
\[
   C\left(\frac{\log\beta}{Ru^3}+
              \frac{u^2+\log\beta}{L}+\frac{b^{220}}{\beta R^2}\right).
                                                                    \tag{F78}
\]
仍保留上端的负均值场作用，初始图沿用 F54。每次以 \(s\) 筛下一层 \(D\le 32 b^3 s\)，新末项乘 \(RD^3\) 至多 \(C b^{220-900}\)，初始图的 \(b^{24}RD^3/\beta\) 用 \(R\le\beta^{0.20},\ s_0^3\le\beta^{0.72}\)，同样有余量。第 10.2.3 节的同圆筛选和拼接照用。最后 \(R r_1^3\asymp \beta R^2 b^{-900}\)，舍入 \(O(\beta r_1/L)\le C/(\beta R^2)\)，因为 \(r_1 R^2\le C\beta^{1/3} R^{7/3}=o(\beta)\)。取 \(901\vartheta<\delta\)，由 F78 得 F69。对主部在耦合区间作双侧差商，二阶导数有 \(C/\beta^2\) 上界，得到 F70。于是第二档乘 \(R^4\) 的误差至多 \(C_\delta\beta^{-1/2+\delta}R^3\)，第一档用 F55，增减 \(c_{\rm vac}/(B')^2\) 的贡献至多 \(C R^4/\beta\)。分别用于 \(R,2R\)，任意固定 \(\gamma_0<1/6\) 可取 \(0<\delta<1/2-3\gamma_0\)。这证明 F49 的加强式。该差商的限制现为 \(1/6\)，与带源热迹的 \(3/8\) 不同。

## 13　从两格到真空的统一无源校准

**全时长定理。** 取第 10 节的格点数，固定空间，\(\beta/2\le B'\le3\beta\)。令
\[
    \mathcal E_\beta(R)=\frac1{\beta R^2}
           +\frac1{\beta^{9/7}R^{4/7}}+\frac1{\beta^{3/2}} .
\]
任给固定 \(\delta>0\)，对全部整数 \(R\ge2\) 以及 \(R=\infty\)，一致有
\[
 \boxed{\quad
 \left|p_R(B')-p_0(B')-\frac{c_{\rm vac}}{B'}-\frac{H_R(0)}R\right|
                    \le C_\delta\beta^\delta \mathcal E_\beta(R).
 \quad}                                                           \tag{F79}
\]
取 \(R=\infty\) 时热项为零，\(R^{-1}=0\)。对 \(\beta\le B'\le2\beta\) 有
\[
 \boxed{\quad
 B'\left|A_R(B')-\frac9{2B'}-\frac{c_{\rm vac}}{(B')^2}\right|
                  \le C_\delta\beta^\delta\sqrt{\mathcal E_\beta(R)}.
 \quad}                                                           \tag{F80}
\]
真空 \(A_\infty=-p_\infty'\)。特别，\(B'|A_R-A_\infty|\) 及 \(B'|A_R-A_{M'}|\) 对任意 \(M'\ge R\) 有同一上端（常数可变）。三个误差项分别在 \(R\le\beta^{1/5}\)、\(\beta^{1/5}\le R\le\beta^{3/8}\)、\(R\ge\beta^{3/8}\) 的区间为最大。这里用等幂交点标示误差，未断言真实压强出现转折。F56 的长圆平方积分还保留 \(R^{-1}\)，与 F80 的逐点式可分别使用。

### 13.1　大时间圆与最小的时间圈

不妨 \(0<\delta<10^{-2}\)，取 \(\rho=\delta/12,\ 0<\vartheta<\rho/10^6,\ b=\beta^\vartheta\)。F3、F56 在固定比区间的 \(B'\) 一致成立。若 \(B'>2\beta\)，大盒仍用 \(L=\lceil\beta^3\rceil\)，各项只改固定常数。对 \(R\ge\beta^{3/8-\rho}\) 将热迹上控到 \(j_*=\lfloor\beta^{3/8-\rho}\rfloor\)，\(j_*\le(B')^{3/8-\rho/2}\)。同一空间正谱给
\[
      0\le p_R-p_\infty\le \log K(j_*)/(RV)\le C_\rho j_*^{-4},
      \qquad H_R(0)/R\le C j_*^{-4}.
\]
用 F56 的真空式即有 F79。对其余 \(R\) 取
\[
 r_2=2^{\lfloor\log_2\{b^{-300}
              \min((\beta R)^{1/3},(\beta^3/R)^{1/7})\}\rfloor}.      \tag{F81}
\]
有 \(r_2/s_0\gg b^3,\ r_2/R\gg b^3,\ r_2\le\beta^{2/5}b^{-300}\)。按 F6 的倍数分级。所有 \(u\le R\) 的层采用第 2–9、11 节的开提升标架，所有 \(u>R\) 的层采用 F51。若初始 \(s_0>R\)，直接用 F52 的证明。以下说明跨过 \(u=R\) 时所需的确定性结论和不同时长的分母。

给空间闭块边长 \(D\ge R\)，时间为原 \(R\) 圆，若曲率二范 \(f_0\le\epsilon b^{19}\)，则有 F51 的 \(C f_0\) 标架，适用至 \(D\le32r_2\)。在本页实际的二进块上，先沿空间三轴二分到边长 \(D_0=2^{\lceil\log_2 R\rceil}\in[R,2R)\)。每只小块乘 \([0,R]\) 的开提升中，每原面至多计两次，四轴可比。用第 11.2 节递归开盒引理得逐边 \(C f_0\) 的标架 \(g\)。该引理只需 \(b^6D f_0=o(1)\) 和起始层 \(b^6 \min(D,\beta^{0.24})^{3/2} f_0=o(1)\)，此处均成立。若起始块边长有界，直接用坐标路即可。

设 \(H_x=g(R,x)g(0,x)^{-1}\)。比较时间 \(0,R\) 的同一根原空间边，\(|H_x-H_y|\le C f_0\) 对相邻点成立。任选一处的 \(H_*\)，令
\[
          \widetilde g(t,x)=
      \exp\!\left(\frac{t}{R}\log(H_* H_x^{-1})\right)g(t,x).
\]
有 \(|1-H_*H_x^{-1}|\le C D_0 f_0=o(1)\)。新左因子沿空间边变化 \(\le C f_0\)，沿时间边变化 \(\le C (D_0/R) f_0\)，且 \(\widetilde g(R,x)=H_*\widetilde g(0,x)\)。所以得到 F51，在每次合并后仍用第 10.2.2 节的平坦高低模比较恢复固定的 \(C_* f_0\)。此处 \(D\ge R\) 即够，第一非零空间根 \(\gtrsim D^{-2}\)，时间扭相每支在 \(4c_1^2/D^2\) 以下至多一根，只需选小固定 \(c_1\)。近中心的低根仍整条并入平坦链。

### 13.2　各尺度用同一个无源热项

长度 \(u\le R\) 时 F68 的费用在 \(u^4\) 单位下有严格余量，因 \(u\le\beta^{3/8-\rho}\)。辅助时间 \(T\in[R/2,R]\) 下 \(u/T\le2\)，直接用原图。分母按原 \(R\) 取下端，公共基准为 \(p_0(B')+c_{\rm vac}/B'\)，两圆各自的热项 \(H_T(0)/T,\ H_R(0)/R\) 之差为 \(O(R^{-4})\)。若时间反射用 F40，则 \(D\le R/2\)，这份误差乘 \(D^4\) 有界。若下一层已是 \(u>R\)，只做空间反射，\(T=R\)。即使上一层仍用短尺度的开提升图，也在 F35 采用全角取零的上端和零角平坦下端，故共同 \(H_R(0)/R\) **完全相同**。新层的合格条件是 F51，上一层 \(\mathcal E_j\) 要求空间块内所有上一层小块及全部时间起点合格。确定性小标架已由第 13.1 节给出。若上一层 \(s\le R\) 而当前 \(D>R\)，误差由 \(RD^3/s^4\le C b^{12}\) 及 F68 吸收。初始 \(s_0\le R\) 时同理用 F36 的初始图 \(\mathfrak e_{s_0}\)。

对 \(R<u\le r_2\)，置
\(\Xi=R^{-2}+\beta^{-2/7}R^{-4/7}+\beta^{-1/2}\)，故 \(\mathcal E_\beta(R)=\Xi/\beta\)。F71 改成
\[
 \begin{split}
 J_0&\le C b u/R,\qquad \epsilon^2u^2J_0\le C b^{-899},\\
 d\sqrt{J_0}&\le C b^{-107}\beta^{-2/7}R^{-4/7},\\
 \epsilon^4J_0^3&\le C b^{-897}/(\beta R^2),\qquad
 \epsilon^6 u^4\le C b^{-1200}\beta^{-9/7}R^{-4/7}.
 \end{split}                                                       \tag{F82}
\]
第一行及第三行首项用 \(r_2\le b^{-300}(\beta R)^{1/3}\)，另两项用 \(r_2\le b^{-300}(\beta^3/R)^{1/7}\)。因此 F72 原样成立。 \(d^4u^4/\beta\) 也是末项多乘 \(C b^{168}\)。

若 \(R\ge b^{50}\)，在第 12.2–12.3 节改取
\(\sigma=\zeta=b^{25}\max(R^{-1},\beta^{-1/4}),\ n=\lceil b/\sigma\rceil\)。
仍有 \(n=o(R),\ n\sigma\ge b,\ \sigma=o(1),\ \sigma^2\gg h+d\)，且 \(\sigma^2\le b^{50}\Xi\)。F75–77 的谱段计数、\(\sigma R\ge1\) 的最大频率比较及 F65–66 的点逆替换都不变。这里 \(u>R\) 且 \(u\le\beta^{2/5}\)，所以 \(q/M\le C(1/(Ru^3)+L^{-1})\le C\sigma^4\)。辅助周期盒边长 \(80n\)，真实壁费用 \(O(n(1+\sigma^{-2})/L)=o(\Xi)\)。平坦参考取 \(N=R\)，传播长度 \(o(R)\)，F67 的误差 \(\le C b^{130}R^{-2}\)。所有 \(d\sqrt{J_0}\) 项用 F82。于是 F74 变成
\[
       |c_Q-c_{\rm vac}|\le C b^{180}\Xi,\qquad
       |E_\gamma Q_F|\le C b^{60}\sqrt\Xi\,\sqrt M f_* .            \tag{F83}
\]
若 \(2\le R<b^{50}\)，直接用 \(|c_Q|\le C(1+\log\beta)\) 和 \(|E_\gamma Q_F|\le C\sqrt M f_*\) 就有 F83。前者由第 10.2.3 节的 HS 界及 F21 的配对等式，因 \(E\|L_1g\|_\infty^2\le C\log\beta\)。这一步没有在固定两格的时间圆上作长距离平坦替换。

合并 F13、F72、F83，将 F78 最后一项换成 \(b^{220}\mathcal E_\beta(R)\)。因
\[
                  R r_2^3\mathcal E_\beta(R)\le C b^{-900},
 \qquad (R r_2^3)^{-1}\le C b^{900}\mathcal E_\beta(R),             \tag{F84}
\]
每级筛选费用仍可吸收，后续图 \(u>R\) 都用 F51，且仅做空间反射。若初始 \(s_0>R\)，其首次筛选费用 \(b^{24}R D^3/\beta\) 的控制需注意 \(R\) 现在可大于 \(\beta^{0.20}\)。因为 \(R<s_0\le\beta^{0.24}\) 且 \(D\le32 b^3 s_0\)，仍有 \(C b^{33}\beta^{-0.04}\)。F84 的头两份热误差分别由 F81 的两种候选给出，真空项用 \(R\le\beta^{3/8}\)。终点空间舍入付 \(C\beta r_2/L\le C\beta^{-8/5}\)，小于 \(\mathcal E_\beta(R)\)。按 F84 吸收 \(\log\beta\)，取 \(901\vartheta<\delta\)，这就证明 F79。

### 13.3　真空、力与低温的剩余误差

在 F79 用 F47 的凸性双侧差商，步长可取 \(\beta^{1+\delta'}\sqrt{\mathcal E_\beta(R)}\)，先选 \(0<2\delta'<\min(\delta,1/10)\)，用 F79 中的 \(2\delta'\) 精度。主部二阶导数 \(O(\beta^{-2})\)，热项在固定 \(R\) 时常数，故 F80。\(p_\infty\) 为凸函数逐点极限，同一差商约束全部次梯度。固定有限格上的真空导数确实存在。一步严格正对称核的算子范数随 \(B'\) 可微于简单首根，直接证明可用双侧 Rayleigh 夹逼。核及其耦合导数在紧空间连续，故算子族按范数可微。固定格的正首向量随耦合连续，因为将扰动后单位首向量按原首向量正交分解，原谱隙乘正交分量平方至多两倍算子扰动范数，正号排除相反方向。分别以新旧首向量夹两份首根差，导数相等。没有用固定格以外的谱隙下端。

由 F79 同一空间相减还有
\[
 \left|\frac{\log K(R)}{V}-H_R(0)\right|
                \le C_\delta R\beta^\delta\mathcal E_\beta(R),\qquad
 \left|\frac{\log X_R}{2RV}
         -\frac{H_R(0)}R+\frac{H_{2R}(0)}{2R}\right|
                \le C_\delta\beta^\delta\mathcal E_\beta(R).        \tag{F85}
\]
当 \(R\gg\beta^{3/8}\) 时第一式改用不乘 \(R\) 的 F56 单调上端更好。合并 F48 可在任意 \(R\) 的同一形状、同一格距上择较小误差。F80 在 \(R\asymp k\) 一致地控制原每点作用的绝对误差，仍缺把它乘 \(R^4\) 所需的精度。

### 13.4　普通热迹能分辨的两项格色散修正

取 \(R\to\infty\)，先保留格色散，再按 F85 取原圆。令
\(\mathfrak R_\delta=R^{-6}+\beta^\delta R^4\mathcal E_\beta(R)\)，则
\[
 \begin{split}
 \frac{R^3}V\log K(R)&=\frac{\pi^2}{15}
       +\frac{8\pi^4}{315R^2}+\frac{\pi^6}{63R^4}
                          + O_\delta(\mathfrak R_\delta),\\
 \frac{R^3}V\log X_R&=\frac{\pi^2}{8}
       +\frac{\pi^4}{20R^2}+\frac{85\pi^6}{2688R^4}
                          + O_\delta(\mathfrak R_\delta).
 \end{split}                                                       \tag{F86}
\]
在 \(R\le\beta^\gamma\) 时，第一修正的系数能单独取限到任意固定 \(\gamma<9/38\)，第二修正到任意固定 \(\gamma<1/6\)。这里在每个范围选充分小的 \(\delta\)。可分辨的含义是扣除前面所有显式项、乘相应的 \(R^2\) 或 \(R^4\) 后取限。

为证，写 \(\xi=r n\)，\(|n|=1\)，置 \(A=\sum n_i^4,\ B=\sum n_i^6\)。在原点邻域按径向展开
\[
 \omega=r+\alpha r^3+\kappa r^5+O(r^7),\qquad
 \alpha=-(1+A)/24,\qquad
 \kappa=(B-1)/720-\alpha^2/2-\alpha/6 .
\]
由 F2 逐次比较 \(\cosh\omega\) 的系数，余项一致于球面，因为 \(2\,\operatorname{arsinh}(\sqrt{\sum\sin^2(\xi_i/2)})=\omega\)。球面归一平均给 \(E A=3/5,\ E B=3/7,\ E A^2=41/105\)。可取三个独立高斯，除以半径得到均匀方向，分离半径矩即得。故
\(E\alpha=-1/15,\ E\alpha^2=17/3780,\ E\kappa=61/7560\)。
在 \(s=tr\) 后保留 \(s\le t^{1/8}\) 即够，外部用 \(\omega\gtrsim|\xi|\) 给超多项式小尾。内部 \(e^{-t\omega}\) 除以 \(e^{-s}\) 的展开是
\[
      1-\alpha s^3/t^2+(\alpha^2s^6/2-\kappa s^5)/t^4
                   +O(t^{-6}(s^7+s^8+s^9)).
\]
按 \(s^2 ds/(2\pi^2)\) 和球面平均积分，
\[
       t^3\int_\xi e^{-t\omega}
          =\pi^{-2}(1+4/t^2+25/t^4+O(t^{-6})).
\]
代 \(t=jR\)，在 \(H_R(0)=6\sum_{j\ge1}j^{-1}\int_\xi e^{-jR\omega}\) 中求和。用 \(\sum j^{-4}=\pi^4/90,\ \sum j^{-6}=\pi^6/945,\ \sum j^{-8}=\pi^8/9450\) 即得第一行。第二行对第 \(R^{-2i}\) 项乘 \(2-2^{-3-2i}\)。最后 \(R^6\mathcal E_\beta(R)\) 的三个幂次门槛依次为 \(1/4,9/38,1/4\)，\(R^8\mathcal E_\beta(R)\) 的三个门槛为 \(1/6,9/52,3/16\)，这给所列两段。F86 不是对物理热表的低温展开。

## 14　消去中间尺度的误差

**统一校准的加强。** F79、F80、F85、F86 中可同时将 \(\mathcal E_\beta(R)\) 换为
\[
             \boxed{\quad \mathcal E'_\beta(R)=
                        \frac1{\beta R^2}+\frac1{\beta^{3/2}}.\quad} \tag{F87}
\]
F86 第一项格色散修正因而可分辨到任意固定 \(\gamma<1/4\)，第二项仍到 \(1/6\)。本节在第 13 节统一校准之上进一步改进。原始误差先保留，便于分开检验以下三个替换。它们都只需在 \(u>R\) 的后续图实施。全节时间就是 \(R\)，\(L,\rho,\vartheta,b\) 由第 13.1 节，\(2\le R\le\beta^{3/8-\rho}\)。取
\[
 r_3=2^{\lfloor\log_2[b^{-300}\min((\beta R)^{1/3},
                                      \beta^{1/2}R^{-1/3})]\rfloor}.
                                                                    \tag{F88}
\]
有 \(r_3\le b^{-300}\beta^{5/12}\)，峰值在两项相接的 \(R=\beta^{1/4}\)，并有 \(r_3/\max(s_0,R)\gg b^3\)。对 \(R<u\le r_3\) 用 \(J_0=1+\log\beta+u/R\le C b u/R\)，得
\[
 \epsilon^2 u^2 J_0\le C b^{-899},\qquad
 \epsilon^4 J_0^3\le C b^{-897}/(\beta R^2),\qquad
 \epsilon^2 d^2 J_0\le C b^{84}\epsilon^4 J_0^3 .                  \tag{F89}
\]
仍有 \(b^{50}u\epsilon=o(1)\) 和 \(\beta r_3/L\le C\beta^{-19/12}\)。但 F82 里 \(d\sqrt{J_0}\) 和 \(\epsilon^6u^4\) 两份粗费用均不能直接沿用。

### 14.1　点上压缩逆的行二范

以下 \(D=D_*,\ D_0\) 分别在 \(a_*\) 和零点，\(P,J_P,J_{P,0}\) 如 F14。对每一个点色 \(i\)，有
\[
                         \|J_P e_i\|\le C\sqrt{J_0}.               \tag{F90}
\]
证明时保留 F14 的逆差式。给 \(\|x\|=1\)，置 \(y=J_P x\)。则
\(\|y\|\le C u^2,\ \|Dy\|\le C u,\ \|D_0 y\|\le Cu\)。
第一根 \(J_{P,0}\) 自身行二范 \(O(\sqrt{J_0})\)。逆差式中
\(J_{P,0}(D-D_0)^*Dy\) 的每个坐标由此至多 \(Cdu\sqrt{J_0}\)。余下要控
\(\langle D_0 J_{P,0} e_i,(D-D_0)y\rangle\)。

按 \(\Delta_0\) 的二进段 \(\lambda\asymp t^{-2},\ 1\le t\le u\) 拆 \(y\)，各段 \(y_t\) 有
\(\|y_t\|_4\le C v(t)^{-1/4}\|y_t\|\)，由 F8 的点上界和二范插值。又 \(\|y_t\|\le C t\|D_0y\|\)，所以
\[
                \|y\|_4\le C b u(1+u/R)^{1/4}.
\]
范数在这里均为计数测度。把 \(D_0 J_{P,0}\) 写成 F8 的 \(\mathcal L^*\) 加上支撑在 \([\tau^2,4\tau^2]\) 的一段。该段作用于 \(e_i\) 的二范至多 \(C u/\sqrt{v(u)}\)，和 \((D-D_0)y\) 配对费用至多
\(Cdu^3/\sqrt{v(u)}\le Cdu(1+u/R)^{1/2}\)。
对 \(\mathcal L^*\) 的第 \(t\) 段，其列二范至多 \(Ct/\sqrt{v(t)}\)，按 F8 的有限传播截断后只在 \(C b^4 v(t)\) 个坐标上非零，余下为 \(\mathrm{negl}\)。故列 \(4/3\) 范至多 \(Cbt/v(t)^{1/4}+\mathrm{negl}\)。求和后至多 \(C b^2(1+u/R)^{1/4}\)。由于 \(D-D_0\) 是 \(O(d)\) 有界邻接阵，全部费用至多 \(C b^3 d u\sqrt{J_0}\)，即 F90。这里没有对硬谱截止使用有限传播。

于是 F14 的 \(\|X\|_{\rm HS}\) 可改为 \(C\sqrt{J_0} f_*\)。在第 11.1 节添行后，F13 的最后一项只余 \(CM\epsilon^2 d^2 J_0\) 和可忽略的添行费 \(CM\beta^{-9}\)。这一步避免了列消元产生的 \(\epsilon^2 d^4 u^4\)。

### 14.2　试点的平均四次矩

F72 可收紧为
\[
                     CM b^{60}(\epsilon^3+\epsilon^4 J_0^3).
                                                                    \tag{F91}
\]
首先，F12 和第 16.1 节的平均平方论证给
\[
     \sum_i((C_1^2)_{ii})^2\le C M J_0^2,\qquad
     E\|B'(z)z\|^2\le CM u^2 J_0^4,\qquad z=B(g).                  \tag{F92}
\]
确实 \(E zz^*=2A^\circ\preceq C J_0 L_1^* L_1\)，故 \(E|(L_1 z)_i|^2\le C J_0(C_1^2)_{ii}\)。每项是中心高斯二次式，其四次矩不超过二次矩平方的 15 倍。对角化后四次矩为 \(12(\sum\lambda_j^2)^2+48\sum\lambda_j^4\)。另一方面，\(B'(z)z\) 是将两份 \(L_1 z\) 在同一张面收缩、最后作用 \(L_1^*\) 所得。直接用 \(\|L_1\|\le u\) 和每面邻接数有界给
\(\|B'(z)z\|^2\le C u^2\sum_i |(L_1 z)_i|^4\)。这证明 F92。

以下 \(L^2\) 表示概率空间上取二次矩平方根，向量仍先取二范。由 F58、F89、F92，
\[
 \|B(g')-z\|_{L^2}\le C\epsilon\sqrt M J_0^{3/2},\qquad
 \|Y-g'\|_{L^2}\le C\sqrt{D'}+
                C\epsilon^2\sqrt M J_0^{3/2}+\mathrm{negl}
                =:\mathcal E_2 .
\]
第一式直接展开 B，第二式用 \(\mathcal T(g')-g=\epsilon(B(g')-z)\)。F60 的四次幂项用 F92 和 \(\epsilon^2 u^2 J_0=o(1)\)，所以 F60 可用 \(J_0^{3/2}\) 替换原来的 \(\Lambda\)。

从 \(g'\) 到 \(Y\)，照第 12.1 节用 \(\Delta=Y-g'\)。对 \(J_4\) 扣去 \(\nabla J_4(g)\cdot\Delta\) 后，直接在边变量上用二阶界，余项至多
\(C b^2(u^2\|\Delta\|^2+\epsilon u\|L_1z\|\|\Delta\|)\)。
对 \(J_3\) 的 \(\|B(y)\|^2\) 部分，写成
\[
        \|z\|^2+2 z^*(B(y)-z)+\|B(y)-z\|^2 .
\]
中项从 \(g'\) 到 \(Y\) 的精确差为
\[
  2 z^*B'(g)\Delta-2\epsilon z^*B'(z)\Delta+
                                  \Delta^* B'(z)\Delta .
\]
前两项用 F58、F92 的 \(L^2\) 界，末项在 \(\Gamma\) 上用 \(C u^2 b^3\|\Delta\|^2\)。最后一份平方之差用
\(C u^2 b^2\|\Delta\|^2+C ub\|\Delta\|\|B(g')-z\|\)。
\(4y^*A^\circ y\) 的差仍按第 12.1 节。故 \(J_3,J_4\) 的均值差都至多
\[
       C b^9\{\sqrt M J_0^{3/2}\mathcal E_2+
                    J_0 u^2\mathcal E_2^2\}+\mathrm{negl}.
\]
如前全部非奇项的估计可先限于 \(\Gamma\)，其余只付可忽略费用。乘 \(\epsilon^2\)，F89 足以吸收 \(D'\)。\(Q_F\) 在 \(Y,g'\) 间仍用 \(Cbu f_*\mathcal E_2\)，试点的均值余项为 \(C\epsilon^2 u b^3 J_0 f_*\sqrt M\)，配方后新增量至多 \(CM b^{24}\epsilon^6 u^2 J_0^3\)，由 F89 足够。平坦下端照第 12.1 节，三次多项式试点的最后一项用 F58 的 \(E P_3(z)\)。故 F91 成立。此处消去的是 F61 中将 \(\|B(g')-z\|\) 再按最坏点 Lipschitz 估计的损失。

### 14.3　去掉点规逆中的两份 \(J_0\) 损失

令 \(\Xi'=R^{-2}+\beta^{-1/2}\)。F83 的两式都可以用 \(\Xi'\)，即
\[
     |c_Q-c_{\rm vac}|\le C b^{180}\Xi',\qquad
     |E_\gamma Q_F|\le C b^{60}(\Xi')^{1/2}\sqrt M f_* .            \tag{F93}
\]
\(R<b^{50}\) 仍用原粗界。否则以第 13.2 节同一 \(\sigma,\zeta,n\) 做 F75–77。F77 的 \(h J_0^{1/4}\) 可换为 \(h\)。为证，将 F27 右端中括号按点谱 \(4\tau^2\le\lambda<\sigma^2,\ \lambda\ge\max(4\tau^2,\sigma^2)\) 分开，分别得 \(U_{\rm lo},U_{\rm hi}\)。后者用三份 Schatten 界，因中括号已去低根，费用 \(CM h(1+\log\beta)\)。前者秩至多 \(CM\sigma^4\)，由 F73 与 \(\sigma R\ge1\)。全差 \(W=U_{\rm lo}+U_{\rm hi}=C_s-P_s R_g P_s\) 的算子范数至多 \(2/\sigma^2\)。若 \(P_{\rm lo}\) 正交投影到 \(U_{\rm lo}\) 的像，便有
\[
 \|W\|_1\le\|P_{\rm lo} W\|_1+\|(I-P_{\rm lo})U_{\rm hi}\|_1
                \le CM[\sigma^2+h(1+\log\beta)].
\]
这里只在**全差**上使用算子范数，毋须 \(U_{\rm lo}\) 自身有该范数。余下 F77 原样成立。

F31 的替换次序也作一次改变。先保留 \(Z_*\) 改 \(C_1\) 到 \(C_m\)，其二次型有界只用 F15 的行二范。再注意
\[
 Z_*-Z_0=-Z_0(V_*-D_0)Z_*=-Z_*(V_*-D_0)Z_0,\qquad
                     \|Z_*-Z_0\|_1\le CMd .                       \tag{F94}
\]
此处 \(V_*=W_*^{-1}D_*\)。两份等式由 \(N_*=H^* V_* P\) 的逆差式，迹界由两端的 HS 范数至多 \(C\sqrt M\) 得。F77 后已证 \(Z_0\) 列二范有常数上端，第二份等式和 \(\|Z_*\|\le u\) 表明 \(Z_*\) 列也一样。故 F66 对 \(Z_*,Z_0,Z_m\) 都成立。此时改 \(Z_*\) 到 \(Z_0\) 只付 \(CM b^5 d\)，不含 \(\sqrt{J_0}\)。再按第 12.3 节的迹界改到 \(Z_m\)。在其余局部替换中，F30 只用周期辅助盒 \(80n\) 的平方逆，在每个轴长相同的该盒可取 \(C(1+\log\beta)\)。壁费用不变。因此 F83 再无 \(d\sqrt{J_0}\)，由 \(h+d\le C b^{42}\Xi'\) 得 F93。

### 14.4　合并

代入 F90、F91、F93，后续图 \(u>R\) 的每点费用为
\[
 C\left\{\frac{\log\beta}{R u^3}+\frac{u^2+\log\beta}{L}
       + b^{220}\mathcal E'_\beta(R)\right\}.                       \tag{F95}
\]
F13 的列消元不再需要乘积小，由第 11.1 节的添行论证保证。F89 使三次和列消元的余项都在末项内。近壁项 \((n/L)(1+\sigma^{-2})\) 仍有余量，因 \(n\le C b\beta^{1/4}\) 且 \(L\ge\beta^3\)。F51 的标架递归只用 \(b^6 u\epsilon b^{20}=o(1)\)。F88 给
\[
                 R r_3^3\mathcal E'_\beta(R)\asymp b^{-900}.
\]
于是 F84 的吸收、舍入和初始层拼接不变，\(u\le R\) 或 \(R\ge\beta^{3/8-\rho}\) 时仍用第 13.1–13.2 节的论证。故 F79 用 F87 成立。差商、首根归一、热迹减法和角平均完全相同。\(R^6\mathcal E'_\beta(R)\) 的两份门槛均为 \(1/4\)，\(R^8\mathcal E'_\beta(R)\) 的两份门槛为 \(1/6,3/16\)，即本节所列。F87 在中间范围的改进没有消去 \(\beta^{-3/2}\)，也没有处理 \(R\asymp k\) 时相对热信号的误差。

## 15　普通转移的能量分层、热权重和态数

这节只使用正转移的谱、F43、F56、F85–87。不需要本征向量的构造。固定第 10 节的格点数条件，令 \(R\to\infty,\ R\le\beta^\gamma,\ \gamma<3/8\)。把正的归一根按重数从大到小写为 \(e^{-E_j}\)，\(0=E_1\le E_2\le\cdots\)。零根不计。用
\[
   W_R=V/R^3,\qquad e_j=R^4 E_j/V,\qquad
   A=\pi^2/15,\qquad
   \nu=R^{-1}+\beta^{\delta/2}(R/\sqrt\beta+R^2\beta^{-3/4}).
\]
取 \(\delta>0\) 足够小使 \(\nu\to0\)。本节 \(W_R\) 是数，和 F2 的角函数 \(\mathcal W_R\) 无关。\(W_R\nu^2\ge V/R^5\to\infty\)。对 \(t\) 在 \((0,\infty)\) 的任意固定紧子区间，定义
\[
    \Psi(t)=W_R^{-1}\log K(tR),\qquad
    q_j(t)=e^{-t W_R e_j}/K(tR).
\]
这里的实参数只表示原算子的谱幂。实际使用 F85 时全为整数圆。

### 15.1　实参数、能量和熵

有一致界
\[
 \left|\Psi(t)-A t^{-3}\right|\le C\nu^2,\qquad
 \left|\sum_j q_j(t)e_j-3A t^{-4}\right|\le C\nu,\qquad
 \left|-\frac1{W_R}\sum_j q_j(t)\log q_j(t)-4A t^{-3}\right|\le C\nu .
                                                                    \tag{F96}
\]
在 \(tR\) 整数时，F85–87 直接给第一式。对其余 \(t\)，\(\log K\) 凸，上端用包围 \(t\) 的相邻网点线性插值，下端用左方紧邻两格的割线外推。真主项二阶导有界，网宽 \(1/R\) 的误差 \(O(R^{-2})\)，所用误差系数有界。可在略大紧区间取常数。谱幂可逐项求导，因对 \(tR>4\) 可用 \(K(tR/2)\) 控带任意固定能量幂的尾和。再用 \(\nu\) 宽的凸差商给第二式，第三式由熵恒等式得到。

存在 \(C,c,r_0>0\)，使
\[
       \sum_{|e_j-3At^{-4}|\ge r} q_j(t)
                   \le 2e^{-c W_R r^2},
                    \qquad C\nu\le r\le r_0.                      \tag{F97}
\]
上侧用 \(q(t-s)\)，下侧用 \(q(t+s)\)，各自概率对数除 \(W_R\) 至多
\(-s r+C_1s^2+C_2\nu^2\)，由 F96 第一式。取 \(s=r/(2C_1)\)，缩小 \(r_0\) 后取大 \(C\) 即证。

### 15.2　计重的微正则态数

对固定正紧能量段中的 \(e\)，令
\[
 t_e=(3A/e)^{1/4},\qquad
 \mathscr S(e)=\inf_{t>0}(te+At^{-3})=4A(e/(3A))^{3/4},
 \qquad \mathcal N(e)=\#\{j:e_j\le e\}.
\]
存在固定 \(C_0,C_1\) 使
\[
 \mathscr S(e)-C_1\nu
 \ \le\ W_R^{-1}\log\#\{j:e-C_0\nu\le e_j\le e\}
 \ \le\ W_R^{-1}\log\mathcal N(e)
 \ \le\ \mathscr S(e)+C_1\nu^2 .                                  \tag{F98}
\]
上端把每项按 \(q_j(t_e)\) 计。下端在 \(e'=e-2C\nu\) 取 \(t_{e'}\)，由 F97，区间 \([e-3C\nu,e-C\nu]\) 的权重至少 \(1/2\)。用该区间内每态权重上界得到态数下界
\(\frac12\exp(W_R[t_{e'}(e-3C\nu)+\Psi(t_{e'})])\)。用 F96、一阶连续性和 \(W_R^{-1}=o(\nu)\) 即证。上侧区间 \([e,e+C_0\nu]\) 的对应下端也成立，将 \(e'\) 换成 \(e+2C\nu\) 即可。F98 所计的是**全体**态的重数，能量尺度 \(E_j\asymp V/R^4\)。

在 \(t=1\) 下令 \(I(e)=A+e-\mathscr S(e)\)。\(I(3A)=0\)，在两侧严格单调，且 \(I'(e)=1-t_e\)。有
\[
 \begin{array}{ll}
 -W_R^{-1}\log\sum_{e_j\le e}q_j(1)=I(e)+O(\nu),&0<e\le3A,\\
 -W_R^{-1}\log\sum_{e_j\ge e}q_j(1)=I(e)+O(\nu),&e\ge3A.
 \end{array}                                                       \tag{F99}
\]
上端用 \(q(t_e)\) 改权，概率至多
\(\exp(W_R[(t_e-1)e+\Psi(t_e)-\Psi(1)])\)。下端用 F98 单侧小区间乘最小权重。严格不等号也可用，按刚才的内缩区间作下端。两式在正紧能量段的相应侧一致。

### 15.3　按热权排序的尾部与有效维数

令 \(M_m=\lfloor e^{m W_R}\rfloor,\ e(m)=3A(m/(4A))^{4/3}\)，\(Q_M=\sum_{j\le M}q_j(1)\)。在一切秩至多 \(M\) 的正交投影中，能保留的最大普通热权就是 \(Q_M\)。在本征基取投影对角元，每项在零一之间，总和至多 \(M\)，优先放在较大根即得。对任意固定 \(m>0\)，
\[
 \begin{array}{ll}
 -W_R^{-1}\log Q_{M_m}= I(e(m))+O_m(\nu),& m<4A,\\
 -W_R^{-1}\log(1-Q_{M_m})= I(e(m))+O_m(\nu),& m>4A.
 \end{array}                                                       \tag{F100}
\]
事实上，F98 及 \(\mathscr S'(e)=t_e>0\) 给
\(\mathcal N(e(m)-C_m\nu)<M_m<\mathcal N(e(m)+C_m\nu)\)，再用 F99 即得。临界 \(m=4A\) 时，保留与遗漏的两个权重的负对数除 \(W_R\) 均趋零。分别在 \(3A\) 两侧取上述夹逼和 F99 即可，不声称两个权重本身有特定极限。

对固定 \(0<\eta<1\)，令 \(M(\eta)\) 为保留 \(1-\eta\) 权重所需的最小秩。F96–97 给
\[
 \frac{\log M(\eta)}{W_R}=4A+O_\eta(\nu),\qquad
 \frac{\log X_R}{W_R}=\frac{15}{8} A+O(\nu^2),\qquad
 -\frac{\log Q_{\lfloor X_R\rfloor}}{W_R}
      =A\{3(15/32)^{4/3}-7/8\}+O(\nu).                            \tag{F101}
\]
第一式在 \(|e_j-3A|\le C\nu\) 内每态热权均为 \(e^{-W_R(4A+O(\nu))}\)，该段总权趋一。第二式为 F86，亦由 \(X_R=(\sum_j q_j(1)^2)^{-1}\) 得。第三式用 F100 中的上、下能量夹逼，\(m\) 在 \(15A/8\) 邻域各常数可统一。其主项 \(I(3A(15/32)^{4/3})>0\)。因而即使选最重的前 \(\lfloor X_R\rfloor\) 态，其总热权仍指数小。这里的有效秩、碰撞概率的倒数与任一局部观测在各态间的矩阵元是三种不同的量。

### 15.4　降到固定物理低能时还剩多少

不再限制 \(R\)。对任意 \(0\le E\le V\) 及任意固定 \(\delta>0\)，同一原空间有
\[
 \log\#\{j:E_j\le E\}
        \le C_\delta\left(V^{1/4} E^{3/4}
                         +V\beta^{-9/8+\delta}\right).             \tag{F102}
\]
对充分小 \(\delta\) 取 \(a=3/8-\delta/4\)。用 \(s E+\log K(s)\) 上控左端，取整数 \(s\asymp\min((V/E)^{1/4},\beta^a)\)，\(2\le s\le\beta^a\)，\(E=0\) 时取最后一档。由 F4、F56 的范围，\(\log K(s)\le C_a V/s^3\)。代回即得。任意较大的 \(\delta\) 自动成立。这里甚至不用第 14 节的误差改进。

若 \(V\asymp k^3\) 且 \(E\asymp 1/k\)，第一项有界，第二项仍随 \(k\) 增大。F98 只在归一能量 \(e\) 远离零时有确定下端。F102 不能把固定物理低能的谱数控到常数，更不能精确到一。这正是把热端计数用于原相时的限制。

### 15.5　整数热迹对谱导数的分辨极限

F96 的 \(1/R\) 损失仅靠热迹在整数点的本页精度一般去不掉。以下为有限维严格正转移的反测，保持整数重数、共同真空项与 F87 的全部普通圆精度。它没有四维局部性。

取 \(L_0=\lfloor\beta^{3/8}\rfloor\)，任选 \(2\le R\le L_0\)。对实数 \(s\ge2\) 写
\(h(s)=-6\int_\xi\log(1-e^{-s\omega})\)，因此 \(h(n)=H_n(0)\)。有
\[
       h(s)\asymp s^{-3},\qquad
       -h'(s)\asymp s^{-4},\qquad h''(s)\asymp s^{-5}.
\]
第一式用 F43 及有界区间上的正性。后两式直接对积分求导，分别积
\(6\omega/(e^{s\omega}-1)\) 和 \(6\omega^2 e^{s\omega}/(e^{s\omega}-1)^2\)。由 \(\omega\asymp|\xi|\) 径向放缩得上端，在 \(1/(2s)\le|\xi|\le1/s\) 得下端。

对两种符号 \(+,-\) 和每个整数 \(2\le n\le L_0\)，置
\[
 a_n^\pm=-h'(n)\ \pm\ \kappa R^{-5}1_{n=R},\qquad
 b_n^\pm=h(n)+n a_n^\pm,\qquad
 d_n^\pm=\left\lfloor e^{V b_n^\pm}\right\rfloor .                \tag{F103}
\]
其中 \(\kappa>0\) 足够小且固定。取一份首根一，并取 \(d_n^\pm\) 份根 \(e^{-V a_n^\pm}\)。各 \(a_n^\pm>0\)。记相应的热迹为 \(K^\pm\)。对所有整数 \(2\le m\le L_0\)，
\[
 \left|\log K^\pm(m)-V h(m)\right|
                  \le C e^{-c V/L_0^5},\qquad
 \left|-\frac{R^4}{V}\frac{d}{ds}\log K^\pm(s)\bigg|_{s=R}
                  -R^4 a_R^\pm\right|\le C e^{-c V/L_0^5}.         \tag{F104}
\]
为证，原切线 \(h(n)-h'(n)(n-m)\) 在 \(m\ne n\) 低于 \(h(m)\) 至少 \(c(m-n)^2/L_0^5\)。有扰动的 \(n=R\) 项还需一份局部下端。将二阶积分余项只取从 \(R\) 向 \(m\) 的前半格，因 \(|m-R|\ge1\)，可得 \(c |m-R|/R^5\)。故取 \(\kappa\) 小于该常数的一半就保留原差的一半。实际每份指数为 \(b_n^\pm-m a_n^\pm\)，在 \(n=m\) 正好 \(h(m)\)。主项的取整相对误差至多 \(e^{-V h(m)}\)，首根及其余项的相对和至多 \(C L_0 e^{-c V/L_0^5}\)。在能量均值上最多再乘 \(C R^4\)，可吸收到指数中，因 \(V\ge c\beta^9\)。这给 F104。

任一这类有限正谱 \(1=s_1>s_2\ge\cdots\ge s_D>0\) 都有逐项严格正的对称转移实现。取依次把一个块分为两块的嵌套分割，\(P_i\) 为 \(i\) 块内取均值的正交投影，\(P_1\) 为全平均，\(P_D=I\)。则
\[
           s_D I+\sum_{i=1}^{D-1}(s_i-s_{i+1})P_i
\]
在相邻投影的像差上有给定根，每个条目至少 \((1-s_2)/D>0\)。两个转移按同一 \(e^{V(p_0(B')+c_{\rm vac}/B')}\) 缩放，整个裸耦合区间保持 \(a_n^\pm,d_n^\pm\) 不动。F104 给到 \(L_0\) 的压力精度，\(m\ge L_0\) 用热迹单调及 \(h(m)/m\le C L_0^{-4}\) 得 \(O(\beta^{-3/2})\) 精度。因此它们都满足 F79–80 的 F87 加强式，并且各自所有整数圆的作用导数相同。可是 F96 中 \(t=1\) 的两份能量均值相差
\(2\kappa/R+O(\exp(-cV/L_0^5))\)。即使 \(R\le\beta^\gamma,\ \gamma<1/4\) 使 F96 中其余两份误差均可比 \(1/R\) 小，也不能从如此精确的整数热迹恢复更小阶的普遍导数误差。此反测不在原 Wilson 场上引入任何额外自由度。

### 15.6　原时间带转移算子的低秩近似

令 \(S\) 表示按首根归一的普通时间转移，\(1\le p<\infty,\ 0<\eta<1\)，记
\[
 D_p(M;R)=\inf_{\operatorname{rank} A'\le M}
              \|S^R-A'\|_{\mathfrak S_p}/\|S^R\|_{\mathfrak S_p},
 \qquad M_p(\eta;R)=\min\{M:D_p(M;R)\le\eta\}.
\]
允许任意有限秩线性近似。令 \(\ell=pR,\ w_\ell=V/\ell^3\)，则
\[
 D_p(M;R)^p=\frac{\sum_{j>M}e^{-\ell E_j}}{K(\ell)} .              \tag{F105}
\]
上端保留前 \(M\) 份即可。下端对任意 \(j\)，在前 \(j+M\) 个本征向量张成的空间内，\(A'\) 的核至少 \(j\) 维。在这份子空间上，\(S^R-A'\) 的最小伸长至少 \(e^{-R E_{j+M}}\)，故其第 \(j\) 奇异值不小于此数。求和得 F105。

对任意固定 \(0<\eta<1\)，若 \(\ell\to\infty,\ \ell\le\beta^\gamma,\ \gamma<3/8\)，允许 \(p\) 随格子变动，甚至 \(R\) 固定。则
\[
  \boxed{\quad
    \frac{\log M_p(\eta;R)}{w_\ell}
      =4A+O_\eta\big(\ell^{-1}+
        \beta^{\delta/2}(\ell/\sqrt\beta+\ell^2\beta^{-3/4})\big).
  \quad}                                                          \tag{F106}
\]
在 F96–97 中用整数 \(R_0=\lfloor\ell\rfloor\) 代 \(R\)，\(t=\ell/R_0\in[1,2]\)。在所取区间内每态的负对数热权为 \(W_{R_0}(4A/t^3+O(\nu_0))\)，其中 \(\nu_0\) 是以 \(R_0\) 代入的 \(\nu\)。区间外总权至多 \(2e^{-c W_{R_0}\nu_0^2}=o(\eta^p)\)，因 \(W_{R_0}\nu_0^2\ge V/R_0^5\gg p\)。保留整段给秩上端。秩下端用该段内必须保留权至少 \(1-\eta^p-o(1)\ge1-\eta-o(1)\)。这证明 F106。特别，\(R\to\infty,\ R\le\beta^\gamma\) 时，固定相对误差所需秩的 \(\log M_p/W_R\) 在迹范数下趋 \(4\pi^2/15\)，在 Hilbert–Schmidt 范数下趋 \(\pi^2/30\)。

对固定 \(p<\infty\) 还可看 \(M=\lfloor X_R\rfloor\)。设 \(m_*=15A/8,\ p_*=(32/15)^{1/3}\)，在同一短圆范围有
\[
 \begin{array}{ll}
 -W_R^{-1}\log(1-D_p(M;R)^p)
     \longrightarrow p^{-3} I(e(p^3 m_*)), &1\le p<p_*,\\
 -W_R^{-1}\log D_p(M;R)
     \longrightarrow p^{-4} I(e(p^3 m_*)), &p>p_* .
 \end{array}                                                       \tag{F107}
\]
两处右端严格正。事实上 \(W_R^{-1}\log M\to m_*\)，由 F98，秩分位所对应的 \(e_j\) 趋于 \(e(m_*)\)。在 F99 换 \(t=1\) 为 \(p\)，同一改权证明给速率 \(A/p^3+p e-\mathscr S(e)\)，分界点 \(3A/p^4\)。代 \(e=e(m_*)\) 后正好为 \(p^{-3} I(e(p^3m_*))\)，再用 F105。临界 \(p=p_*\) 的两个指数均为零。另一方面，在算子范数下固定相对误差只计 \(E_j<|\log\eta|/R\) 的根，F102 给上端，但在物理厚度处未给有界秩。这里的带转移近似没有要求局部性、可见性、给定探针的矩阵元或逐个原场配置上的条件近似。

### 15.7　真空力差先对所有长圆取上确界

F56、F80 还有一份长时间的一致加强。固定第 10 节格点数，始终在同一空间比较，定义
\[
 \begin{split}
    D_\beta(M)&=\frac1{\beta M^2}
              +\frac1{\beta^{9/8}(M+\beta^{3/8})},\\
    Y_M(x)&=\beta x\,|A_M(\beta x)-A_\infty(\beta x)|,\qquad
                           1\le x\le2 .
 \end{split}
\]
这节的 \(x\) 为裸耦合比。对所有整数 \(R\ge2\)，任意固定 \(\delta>0\)，有
\[
  \boxed{\quad
     \int_1^2\sup_{M\ge R}Y_M(x)^2\,dx
                 \le C_\delta\beta^\delta D_\beta(R).
  \quad}                                                          \tag{F108}
\]
进而有统一的分布上端和任意低于二次的矩。对 \(v>0,\ 0<q<2\)，
\[
 \begin{split}
 \left|\left\{x\in[1,2]:
     \sup_{M\ge2}\frac{Y_M(x)}{\sqrt{D_\beta(M)}}>v\right\}\right|
            &\le \min(1,C_\delta\beta^\delta/v^2),\\
 \left\|\sup_{M\ge2}Y_M/\sqrt{D_\beta(M)}\right\|_{L^q[1,2]}
            &\le C_{\delta,q}\beta^{\delta/2}.
 \end{split}                                                       \tag{F109}
\]
这里所有上确界在裸耦合积分**之内**。特别 \(M\ge\beta^{3/8}\) 时，可同时在力差上乘 \(\sqrt M\)，以 \(L^q(dx)\) 计的全部长圆上确界至多 \(C_{\delta,q}\beta^{-9/16+\delta/2}\)。F108 则在固定下端时给二次矩。用三角不等式，\(Y_M\) 可换成 \(\beta x|A_{M'}-A_M|\) 并对 \(M'\ge M\) 再取上确界。比较力时无需知道 \(c_{\rm vac}\) 的数值。

先取 \(f(x)=p_\infty(\beta x),\ g_M(x)=p_M(\beta x)-H_M(0)/M\)，定义在 \(I=[1/2,3]\)。都是可微凸函数，由 F47 及真空极限，导数均在 \([-C,0]\)。真空可微见第 13.3 节。对任意固定 \(\delta>0\)，
\[
               \sup_{x\in I}|g_M(x)-f(x)|
                 \le C_\delta\beta^\delta D_\beta(M)=:d_M.         \tag{F110}
\]
到 \(M\le\beta^{3/8}\) 用 F79、F87，此时第二项与 \(\beta^{-3/2}\) 同阶。更长时选 \(0<\delta'<\min(\delta/4,1/10)\) 和 \(j=\lfloor\beta^{3/8-\delta'}\rfloor\)。用同一空间的 \(\log K(M)\le\log K(j)\le C_{\delta'}V/j^3\) 与 \(H_M(0)\le C M^{-3}\)，即得。固定比的耦合扩区仍按第 13.1 节。证明以下各式可先将 \(\delta\) 缩小，保证 \(d_2=o(1)\)。

**同时的二次积分。** 若所有可微凸 \(g\) 都与同一可微凸 \(f\) 在 \(I\) 上相差至多 \(d\)，且各导数在 \([-C,0]\)，则对任意可数族
\[
                 \int_1^2\sup_g |g'-f'|^2\le 8C d.               \tag{F111}
\]
给定 \(x\)，在 \(f'(x)\) 和任一 \(g'(x)\) 之间的每个斜率 \(l\) 都满足
\[
       0\le f(x)-lx-\min_{y\in I}(f(y)-ly)\le2d .
\]
在 \(l=g'(x)\) 来自切线及两份 \(d\)，在 \(l=f'(x)\) 为零，中间用关于 \(l\) 的凸性。故 \(\sup_g |g'(x)-f'(x)|^2\) 至多将 \(2|l-f'(x)|\) 在上述允许斜率上积分。换序后固定 \(l\)，被积函数为 \(2|(f(x)-lx)'|\)。凸函数 \(f(x)-lx\) 在最小值以上 \(2d\) 的子水平集内，左右两支的总变差至多 \(4d\)，所以积分至多 \(8d\)。再积长度 \(C\) 得 F111。对 \(M\ge R\) 取共同 \(d=d_R\)，用 \(Y_M=x|g'_M-f'|\) 即得 F108。

在一般凸函数类上，F111 的 \(d\) 阶可以达到。取 \(f(x)=x^2/2-4x,\ d=w^2\)，在间距 \(w/4\) 的中心网格 \(z\in[1/2,3]\) 上令
\[
 g_z(x)=\max\{f(x)-d,\ f(z)+f'(z)(x-z)+d\}.
\]
它在 \(|x-z|<2w\) 内为仿射，处处与 \(f\) 相差不超过 \(d\)。若需处处可微，在实轴上同时与支撑 \([-w/8,w/8]\) 的光滑偶概率密度卷积，再都减该密度二次矩的一半。这样 \(f\) 不变，在 \(I\) 上各导数均有固定界。对每个 \(x\in[1,2]\) 取 \(x+w\le z\le x+5w/4\)，卷积后 \(|g'_z(x)-f'(x)|=|z-x|\ge w\)。所以左端至少 \(d\)。这是凸分析中的反测，未要求这批比较函数来自同一正谱。

**所有长度按自己的误差归一。** 设 \(\mu=df'\) 为 \(I\) 上的非负增量测度，质量至多 \(C\)，置
\[
       U(x)=1+\sup_{0<h\le1/2}
                   \frac{\mu([x-h,x+h])}{2h}.
\]
每个 \(g_M\) 沿两侧取宽 \(h\) 的凸差商，F110 得
\(
 |g'_M(x)-f'(x)|\le 2d_M/h+2h U(x)
\)。
取 \(h=\sqrt{d_M/U(x)}\) 即同时上控 \(Y_M^2/d_M\le C' U(x)\)，\(U(x)=\infty\) 处按平凡不等式。对 \(\lambda>2\)，\(|\{U>\lambda\}|\le C''/\lambda\)。确实每个点有中心区间使质量超过长度乘 \(\lambda/2\)。覆盖任一紧子集先取有限子覆盖，再按区间从长到短保留与已选闭区间不交者。三倍区间盖回原集，所选区间的质量和至多 \(C\)。用内正则性即得。可测性也由 \(f'\) 的连续性及有理宽度上确界得到。于是 F109 第一式成立，按分布积分得第二式。这里没有将 \(M\) 的对数个或无限多个尺度的坏集分别求和。

F109 的二次端点在一般凸函数上可有对数损失。取 \(x_0=3/2,\ f(x)=|x-x_0|-2x,\ d_j=2^{-j},\ 2\le j\le J\)，\(g_j(x)=\max(f(x),d_j-2x)\)。有 \(0\le g_j-f\le d_j,\ g_{j+1}\le g_j\)。全部函数与同一支撑半径 \(d_J/16\) 的光滑偶概率密度卷积，次序与误差不变。在 \(5d_j/8<x-x_0<7d_j/8\) 上仍有 \(|g'_j-f'|=1\)。这些区间两两不交，故
\(\int_1^2\sup_j |g'_j-f'|^2/d_j\ge (J-1)/4\)。
纵使多条比较曲线按序下降，单靠这一凸性方法也不能把 F109 的 \(q<2\) 换成 \(q=2\)。该例同样没有断言 Wilson 压强会达到这种损失。

F108–109 对真实低温长圆有效，仍缺单个指定裸耦合下的同阶 \(M^{-1/2}\) 估计。即使允许在固定格点数上作裸耦合平均，该率也抵不消把作用差换成物理热量时的 \(M^4\)。既定加细历史可能经过坏集，不能用这里的分布界排除该情形。

### 15.8　对所有大四维周期盒同时成立的长圆上端

原各向同性作用还可消除第 15.7 节对**固定空间**的依赖。这里专取无源普通圆，每个方向都足够长。写
\(L_* =2\lceil(2\beta)^3\rceil\)，\(\mathbf n=(n_0,n_1,n_2,n_3)\)，
\(l(\mathbf n)=\min_i n_i\ge L_*\)。
\(p_{\mathbf n}\) 与 \(A_{\mathbf n}\) 仍按四体积归一。定义四维热力学压强 \(p_{\rm th}\) 为所有轴同时趋于无穷的极限。它与固定三维空间的 \(p_\infty\) 分开。对 \(B'=\beta x,\ x\in[1/2,3]\) 一致有
\[
         0\le p_{\mathbf n}(B')-p_{\rm th}(B')
             \le C_\delta\frac{\beta^{-9/8+\delta}}{l(\mathbf n)} .
                                                                    \tag{F112}
\]
证明同时给出极限存在。任取一轴为时间，其余三轴满足大空间条件。该轴从 \(n_i\) 加到任意 \(m_i\ge n_i\)，压强递减，差由 F56 上控为 \(C_\delta\beta^{-9/8+\delta}/n_i\)。如 F110 取 \(a<3/8\) 充分接近端点，大盒尺度仍取同一 \(\lceil\beta^3\rceil\)。两盒逐轴加到坐标最大值即可比较，每次其余三轴都保持条件。由下有界和单调性，极限是全部大盒压强的下确界，逐轴费用之和给 F112。普通热迹的换轴在此改变了谱的标记和横截面，各次上端都独立使用 F56。未把不同方向的首根当成相同。

\(p_{\rm th}\) 为凸极限。写 \(A_{\rm th}=-p_{\rm th}'\) 于导数存在处，其余用右导数的负值，仅影响零测集。令
\(Y_{\mathbf n}(x)=\beta x |A_{\mathbf n}(\beta x)-A_{\rm th}(\beta x)|\)。
任意 \(L'\ge L_*\)，有
\[
 \boxed{\quad
 \int_1^2\sup_{l(\mathbf n)\ge L'} Y_{\mathbf n}(x)^2\,dx
               \le C_\delta\,\beta^{-9/8+\delta}/L' .
 \quad}                                                           \tag{F113}
\]
进一步有
\[
 \left|\left\{x\in[1,2]:
          \sup_{l(\mathbf n)\ge L_*}
              \sqrt{l(\mathbf n)}\,Y_{\mathbf n}(x)>v\right\}\right|
        \le \min(1,C_\delta\beta^{-9/8+\delta}/v^2),\qquad v>0.      \tag{F114}
\]
即使把某一个坐标换成无穷也成立，表示在其余三轴固定下的 \(p_\infty\) 和 \(A_\infty\)。此时 \(l\) 取其余三轴最小值。任意两只大盒的作用差可用三角不等式，F114 的长度取两盒较短者。

给出消除极限可微性假设的证明。对任一有限份候选盒，取四轴都为 \(D\) 的参考盒，\(D\) 不小于候选中所有有限长度。与有一轴无穷的候选比较时仍由 F112 分别到 \(p_{\rm th}\)，无穷轴由固定横截面上的谱极限得到。每个候选与参考压力相差至多 \(C_\delta\beta^{-9/8+\delta}/l(\mathbf n)\)，对有限参考用 F111 和 F109 的中心区间证明，所得上端独立于 \(D\) 与候选数目。固定 \(\beta\)，令 \(D\to\infty\)。沿对角参考序列，其压力导数几乎处处收敛到 \(p_{\rm th}'\)，在极限函数可微点用两侧差商夹逼再送宽度到零即可。凸函数左右导数有序且单调，二者不同只发生在至多可数个点。用 Fatou 分别于平方和严格超水平集，再将有限候选族增至全部候选，即得 F113–114。

因此可以按 \(x\) 选取任意可测的大格点数组合，包括固定物理比例下相容的格子。比较对象是**各自固定盒内**定义的作用均值，完全没有对随 \(x\) 改变格点数的函数求导。对同一空间的两种热时长与真空、或者不同长宽比的盒，F114 均给积分变量内的 \(L^q,\ 0<q<2\) 上端 \(C_{\delta,q}\beta^{-9/16+\delta/2}\)，带两盒最短边平方根的权。这个结论仍以裸耦合 Lebesgue 测度计，不能在一条指定加细序列上直接取用。若四轴长都与 \(k\) 同阶，F112 的每点误差乘四体积后至多 \(C_\delta k^3\beta^{-9/8+\delta}\)，依然缺少低温谱数的有界性。

### 15.9　例外裸耦合的总长度与共同加性平移

F114 中的指数 \(9/8>1\) 允许去掉区间归一。写 \(s\) 为裸耦合，取
\[
 Z(s)=\sup_{l(\mathbf n)\ge 2\lceil(2s)^3\rceil}
           \sqrt{l(\mathbf n)}\,s\,|A_{\mathbf n}(s)-A_{\rm th}(s)|.
\]
仍允许任一轴取无穷。任意固定 \(0\le\alpha<1/16\)，令
\(\mathcal X_\alpha=\{s\ge s_0':Z(s)>s^{-\alpha}\}\)，\(s_0'\) 为足够大的常数。对 \(0<\delta<1/8-2\alpha\) 有
\[
       \boxed{\quad
       |\mathcal X_\alpha\cap[T,\infty)|
            \le C_{\alpha,\delta}T^{-1/8+2\alpha+\delta},
                \qquad T\ge s_0'.
       \quad}                                                      \tag{F115}
\]
在 \([B,2B]\) 用 F114 的 \(\beta=B,\ v=(2B)^{-\alpha}\)，\(s=Bx\)。此处 \(Z(s)\) 中的允许盒族包含于 F114 的盒族。换回 \(ds=B\,dx\) 后该段例外集长度至多 \(C_\delta B^{1-9/8+\delta+2\alpha}\)。按 \(B=T,2T,4T,\ldots\) 求和即得。共同极限 \(p_{\rm th}(s)\) 不依赖取哪一段，因为是同一原压强的热力学极限。可将其全部不可微点加入例外集，长度不变。

给任意指定实数列 \(t_j\to\infty\)，在有界正长度区间 \(\Theta\) 取一个共同平移 \(\theta\) 的均匀分布。由 F115，\(Z(t_j+\theta)\le(t_j+\theta)^{-\alpha}\) 的概率趋一。若 \(t_j\) 的每个单位区间内项数还有统一上端（例如相邻递增之差有固定正下界），则对几乎每个 \(\theta\in\Theta\) 有
\[
           Z(t_j+\theta)\le (t_j+\theta)^{-\alpha}
                          \qquad\text{对全部充分大的 }j .            \tag{F116}
\]
事实上 \(\sum_j|\{\theta\in\Theta:t_j+\theta\in\mathcal X_\alpha\}|
\le C_\Theta|\mathcal X_\alpha|<\infty\)，因为平移区间有界重叠。对给定序列可同时取可数多个趋于 \(1/16\) 的 \(\alpha\)，从而取得任意严格小于端点的指数。这里所有 \(j\) 共用**同一**平移，不需要独立性。

例如 \(t_j=c\log k_j+d\log\log k_j\)，固定 \(c>0,d\in\mathbb R\)，\(k_j=2^j\) 时该条件成立。\(k_j=j\) 时上述有界重叠理由不成立。这里的平移是关于裸参数的测度结论，不能假定平移前后是同一物理相或同一加细历史。特别，F116 不保证指定的 \(\theta=0\)。即使在合格平移上与最短边的平方根配合，仍没有物理四次幂的增益。

## 16　独立核查、反测和原相边界

### 16.1　对 H1–48 的核查

按原稿自己的 \(\beta^{0.261}\) 条件逐段复核，未发现推翻 H2–3 的步骤。以下说明哪些条件确实在用，并标出本页重证的位置。

| 原稿 | 核查要点 | 本页 |
|---|---|---|
| H1–7 | 单位四元数 Haar 总几何体积 \(2\pi^2\)，正边和点规的幂分别为 \(-E,M\)。下端消去重数需用低维 Schur 补，不能给全部点规导数逐根乘误差。 | F1–9 |
| H8–13 | 同方向须取始、终点两份运输的平均。对 \(\mathcal A\) 可逐点控平方逆，对正阵序下的 \(C_1\) 先只用平方迹。 | F10–12 |
| H14–18 | 消去的是 \(Y\)，首组上块为 \(AK^{-1}-XY\)。原窗的第二图 \(d^2r^3=O(\beta^{-0.094})\)。绕时填充的每个相对位置要先对所有内区起点平移求和。 | F13–14、F35、§11.1 |
| H19–28 | 开壁分部求和有真壁层的二次项。偏置中心上必须扣掉 \(\nabla P_3\) 的高斯平均。两端高斯修正的符号均为正的 \(\frac12 E J_3\)。 | F15–24、F57–61 |
| H29–37 | \(C_1\) 换元与 \(Z_*\) 换元的范数不同。三次收缩可用同面边对的正张量积。H33 的 \(\Pi_\nu\) 需要能量比较，单有算子范数不超过一的界不够。 | F25–34、F62–67 |
| H38–44 | 先整铺的是缺标架且每面合格的交事件。原 \(R D^3 b^{-960}\) 至多 \(C b^{87}\)，可被每块 \(b^{90}\) 吸收。单面尾和截后条件均值分别在带源原圆、无源高坐标律上。 | F35–44 |
| H45–47 | 两个端点标架消去的是同一根原空间边。与真空不同的转移方向要保留热短轴。 | F45–46 |
| H48 | 平坦零模删法、三边有序子集、每张面一次和色配对因子 \(3\) 都影响常数。 | §5.4、F67、下表 |

补充说明原 H12 的平均平方界。若 \(0\preceq C\preceq R\)，写 \(C=R^{1/2}E R^{1/2},\ \|E\|\le1\)。对任意实对角阵 \(m\)，
\[
 |\operatorname{Tr}(m C^2)|\le
 \|R^{1/2}mR^{1/2}\|_{\rm HS}\,\|E R E\|_{\rm HS}
 \le (\operatorname{Tr}(m^2 R^2))^{1/2}\,(\operatorname{Tr}R^2)^{1/2}.
\]
第二步在 \(R\) 本征基用平方平均。取对角二范对偶即原式。这个推导并不给 \(C^2\preceq R^2\)。本页 F63 的行界另用加质量和 F64，F76 的低频比较另用三线性正性。

### 16.2　反测与否证点

* 在 \(3\times2\) 个顶点的开平面双面上，两根底边依次取 \((3+4\mathbf i)/5,(5+12\mathbf j)/13\)，其余边取一。F10 的 \(BD\) 不为零。质量平方 \(1/7\) 时，直接有理消元给 \(\operatorname{Tr}(C_s-P_sR_gP_s)\) 严格负，约 \(-0.2764651\)。去掉 F27 的右端会改变结果。这是局部矩阵反测。
* 在四根边的三个实高斯方向上，脚本构造一份真实面三次式，\(\frac12 E J_3=3287/1000000\)，而 \(\frac12 E P_3^2=2021/400000\)。F58 的 \(E P_3(B(g))=11710589/3375000000000\) 非零，不能把试点的所有奇次复合式都按奇函数消去。F29 在长度 23 的周期一维 Laplace 上取 \(n=8,\ (m')^2=1/2,\ c_0=4\)，八步外为零，逆核行一范误差精确为 \(2048/262145\)。
* 若把 F37 单块小概率直接取幂，完全同一的 Bernoulli 事件已反驳该步。多级联合界要保留子块在根块内的实际偏移，F46 的第一次反射可能给 \(A^*A\)，不能换成 \(A^2\)。例如 \(A=\left(\begin{smallmatrix}1&5\\2&4\end{smallmatrix}\right)\) 的两个迹分别为 46 与 37。
* 只凭两份负斜率凸压强在一段上相差 \(\delta\) 不能把导数差也估成 \(O(\delta)\)。在 \(0\le x\le1\) 取 \(p=x^2/2-3x,\ q=p+\delta\sin(x/\sqrt\delta)\)，\(\delta=(2\pi m)^{-2}\)，\(m\) 为正整数。两者都凸且递减，\(\sup|p-q|=\delta\)，但导数差上确界为 \(\sqrt\delta\)，绝对值积分为 \(2\sqrt\delta/\pi\)。这是 F48 及 F55、F70 的差商反测。它不声称存在对应的 Wilson 圆。
* 在任一固定空间正转移上张量乘
\[
 \tfrac12\begin{pmatrix}1+e^{-d}&1-e^{-d}\\1-e^{-d}&1+e^{-d}\end{pmatrix},
 \qquad d=V^{-2}.
\]
该矩阵逐项严格正，首根一。普通热迹多一因子 \(1+e^{-Rd}\)，源若不看该位，源对数矩不变。固定格点数时该因子的裸耦合导数为零，\(\log K(R)\) 改变至多 \(\log 2\)。在 \(V\asymp k^3\) 时另添能量 \(kd\to0\)。因此这些热迹精度和力差精度本身仍容许漏掉一份任意慢的正谱。该例保留正整数重数和时间正核，破坏原四维局部作用及换轴条件，不能当成 Wilson 的反例。

### 16.3　适用边界与下一项核查

同一原历史上先固定物理前缀、盒形、相容整步、裸耦合和所需观测，再按既定的加细、扩盒限序。\(k\) 个格步为一物理单位，\(\beta\asymp\log k\)。F3、第 11 节的带源短圆主项以及 F49 的带权逐点上端分别只取 \(R\le\beta^\gamma,\ \gamma<3/8\) 和 \(R\le\beta^{\gamma_0},\ \gamma_0<1/6\)。F56 第二行可用在 \(R\asymp k\) 或更长的格圆，但乘 \(R^4\) 后的裸耦合绝对值积分上端仅为 \(C R^{7/2}\beta^{-3a/2}\)，对固定物理厚度无效。积分时格点数和几何不动，不能把 \(R\) 随 \(B'\) 改动而仍沿用 F48。共同四体积减法在差中消失，不能随热时长重选。

* 三色自由 Maxwell 非零动量振子可给相同的 \(\pi^2/15\) 热系数。取纵向动量 \(p=(2\pi/x,0,0)\) 的横极化光子，\(x=Y\) 时 \(Y E=2\pi\)，固定 \(Y\) 再伸长 \(x\) 则 \(Y E\to0\)。只按热系数或有限比例的对角时长判断会漏掉后者。另在紧 \(U(1)\) 纯 Wilson 圆，任意全局相位乘时间缝使单点环均匀，\(E\sin^2\phi=1/2\)。F44 的中心角费用不传给它。平坦角和通量须另计。
* 四维 Banks–Zaks 共形窗口或带热边界的 \(\mathcal N=4\) 对照另有物质积分和边界条件。F41 的单核比较、F18 的顶点权及 F32 的色收缩都需要针对其真实权重重证。同比放大后若仍有非平凡有界的共形热表，本文的短圆主幂和裸耦合校准没有排除这种表。
* 三维 Ising 型解禁闭临界对照要固定非零物理宽 \(Z_c\)，即 \(R/k\to Z_c\)。F45 是保留一根趋零物理热宽的**另一轴**奇能量上界。F56、F79–80、F87 的长圆上端没有判定 \(Z_c\) 的中心相关、临界指数或可解析延拓。

尚缺同一真空减法与原相接口下的物理慢谱控制、冷端 \(X_nJ_n=O(1)\)、\(b_n\to0\) 或对应的单尺度 32。没有证明某一相或所有相的正隙，也没有推出无隙。建议独立复查 F16 的壁层、F40 的时间余段、F58–61 的三次张量、F63–66 的改换次序、F75–77 的低频正性及 F51 的跨缝端点、F79 通过时间圈尺度的拼接。F87 还可分别核查 F90 的硬截止余段、F92 的平均四次矩、F93–94 的低秩分开与点规逆的替换时机。若其中某一步需要一项未列出的 \(u^2 h\ll1\) 或把两个不同时长的真实场逐点对齐，就不能用来支持本页加强范围。

### 16.4　确定性复算

在项目根执行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-force146/check.py
~~~

只用 Python 3.9 以上标准库，固定输入均在代码内，无网络、无外部数据，无文件写入。当前通过 13865 项断言。检查含 F6–95 的幂次预算、F86 的球面矩和两份格色散修正、F92 的中心二次式四次矩、F93–94 的低秩与逆差恒等式、F96–102 的热权分位、F103–104 的切线分离与严格正核、F105–107 的秩比较、F108–111 的共同凸函数比较、F112–114 的四向盒比较、F115–116 的尾长与平移重叠、双面的非平坦矩阵、有理高斯配对、有限传播余项、非对易正阵的低频三根分解、时间余段和偏心反射、整圆标架及角近中心的一个或三个时间低色、F47 的导数符号。浮点用于角、标量导数、有限熵恒等式与 Fourier 尾等反测。下列 H48 的数值由**整数分圆环和有理数**直接计算。

| 平坦周期 \(N\) | 每点 \(c_N\) 的精确值 | 十进近似 |
|---:|---:|---:|
| 2 | \(11833/16384\) | 0.7222290039 |
| 3 | \(17011/19683\) | 0.8642483361 |
| 4 | \(3856896829/4315938816\) | 0.8936402932 |
| 6 | \(25340216870670782027/27991271993997312000\) | 0.9052899374 |

每个非零动量取 \(d_i=1-e^{i\xi_i},\ \lambda=\sum|d_i|^2,\ C=(I-dd^*/\lambda)/\lambda,\ Z=d^*/\lambda\)，常点、常边删去。上表周期的 \(\lambda\) 均为整数，根单位可在 \(z^2=(2\cos(2\pi/N))z-1\) 的整数表示内运算。四次项直接对四个四元数指数的次数分配，四个虚基乘积实部的三色高斯配对给 \(9C_{ij}C_{kl}-3C_{ik}C_{jl}+9C_{il}C_{jk}\)，按各边次数的阶乘除。三次项同时核对十六个有序三阶子式与合并行列式。\(N=2\) 的五项依 H48 次序为
\[
 -103/256,\quad -1545/8192,\quad -667/24576,\quad
                 186793/147456,\quad 2711/36864 .
\]
脚本只核验有限恒等式、反例和幂次选择。无界体积、全部足够大裸耦合及角窗的一致性依赖前面的分析证明。
