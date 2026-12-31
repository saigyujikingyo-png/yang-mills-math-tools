# 整圈有差额时，最低一批理想的首列必须看见哪些动量

沿 [LNR §1](../physical-lantern271/README.md)、[LNC1–11](../physical-lantern271/Capacity.md) 和 [LSP1–14](../physical-latticearc272/Spectrum.md)，两轴均取全表 \(F=I\)。本页用一头固定在首列的跃迁加强 LSP10。若有差额，则在首能最低的那一批差额理想内，接近最低斜率的动量中有任意长的连续整数段。至少一只这样的理想，其原热迹在零附近不可积。另在回程中加一道整圈检查，可以只在分裂理想里重做这一检验。见 XLM4–5、XLM22–29 及[有限复算](lowest_check.py)。

## 1　固定的热表和结论

同一普通四维各向同性基本 \(SU(2)\) Wilson 原史和指定相，真时间键全积，普通 Gauss 全迹。沿用全尾 S1 有界支、正峰 DAP10、横首 BU28 及同一横零能参考 \(i\)。周长为 \((t,x,y,z)=(4,T,8,32)\)。每次先定有限布局、正距和相容整步，在晚外盒各取充分细格，再升物理层作共同保尾星限。加密、缩宽和下文的长程极限均在其后。

横读固定在 \(\mathcal H_4\)，取 [LZG3](../physical-lozenge265/README.md) 的不交热理想 \(\mathcal I_j\)、非负单位首列 \(\xi_j\) 和首能 \(a_j\)。每只理想内首能简单，切向平移固定首列。按理想取共同正交单位热基，约定
\[
 \begin{gathered}
 B_v=e^{-vH},\quad Z_T^x=\operatorname{Tr}B_T,\quad
 H\phi_k=E_k\phi_k,\quad X_t\phi_k=e^{i\omega_{p_k}t}\phi_k,
 \qquad \omega_n=\pi n/2,\quad p_k\in\mathbb Z,\\
 P=P_4^0,\quad J=L_{\rm circ},\quad L_h=L_{[0,h]},\quad
 Q_h=P-L_h,\quad M_t=X_t M X_t^*
 \quad(M=L_h,Q_h).
 \end{gathered}                                                   \tag{XLM1}
\]
下标平移写成 \(L_{h,t},Q_{h,t}\)。\(P\) 选整只理想，\(J\le L_h\le P\) 是支集投影，均保理想。于是 \(0\le Q_{h,t}\le P-J\)。假定 \(J<P\)，记
\[
 \mathcal D=\{j:(P-J)|_{\mathcal I_j}\ne0\},\quad
 a=\min_{j\in\mathcal D} a_j,\quad
 \mathcal D_*=\{j\in\mathcal D:a_j=a\}.
                                                                  \tag{XLM2}
\]
正时热迹有限，故最小值取得，\(\mathcal D_*\) 非空且有限。这里同时包括 \(P=I,J=0\) 的整只理想和 \(J\) 在理想上非平凡的情形。\(\mathcal D\) 之外的首能允许低于 \(a\)。

对 \(n\ne0\)，令
\[
 \begin{split}
 e_n=\min\{E_k:\ &\phi_k\in\mathcal I_j,\ j\in\mathcal D_*,
 \quad p_k=n,\\
 &\langle\phi_k,Q_h\xi_j\rangle\ne0\ \text{对某 }0<h<2\},\\
 \alpha=\inf_{n\ne0}\frac{e_n-a}{|\omega_n|},\qquad
 \Gamma_\sigma&=\{n\ne0:e_n-a<\sigma|\omega_n|\}.
 \end{split}                                                      \tag{XLM3}
\]
每个 \(e_n\) 都有限，且 \(e_n=e_{-n}>a\)。这里以相对首能和单个动量定义斜率，LSP9 的斜率另用两端能量和。对每个 \(\sigma>\alpha\)，每个有限 \(F_0\subset\mathbb Z\) 和每条长度 \(0<|I|<4\) 的弧，都有
\[
 \boxed{\quad
 \overline{\operatorname{span}}\{e^{i\omega_n t}|_I:
                n\in\Gamma_\sigma\setminus F_0\}=L^2(I).
 \quad}                                                          \tag{XLM4}
\]
特别地
\[
 \boxed{\displaystyle
 \exists j\in\mathcal D_*\qquad
        \int_0^1\operatorname{Tr}_{\mathcal I_j}B_v\,dv=\infty .}
                                                                  \tag{XLM5}
\]
最低一批只在横读的同一张原热表中选。证明不要求在另一个方向实现任何单只理想的投影。

## 2　每个频率都从首列看得见

在 \(T=4\) 用 [LLP1–6](../physical-latticearc272/Gaps.md) 的失败集 \(\mathcal K\) 及空窗端点 \(u_i,v_i\)，窗长 \(\ell_i=v_i-u_i\)。在 \(j\in\mathcal D\) 上以 \(\xi_j^2\) 作概率 \(\pi_j\)。LLP6 保证上述非空失败集的几何结论和各有限批不同空窗端点的绝对连续性在 \(\pi_j\) 下也成立。令 \(N_h=\#\{i:\ell_i>h\}\)，空失败集时记零，\(N_h\le4/h\)。以 \(\mathsf P_n\) 记动量 \(n\) 的正交投影。对 \(n\ne0\)，
\[
 \mathsf P_n Q_h\xi_j
  =\frac14\int_0^4 e^{-i\omega_n t}Q_{h,t}\xi_j\,dt
  =-\frac{\xi_j}{4i\omega_n}
   \sum_{\ell_i>h}\big(e^{-i\omega_n u_i}
                     -e^{-i\omega_n(v_i-h)}\big).
                                                                  \tag{XLM6}
\]
第一式用 \(X_t\xi_j=\xi_j\)。第二式在非空样本上将通过窗的起点区间 \((u_i,v_i-h)\) 逐一积分，失败取补给负号。空样本两边为零。对每个固定平移使用 LCV14，再由 Fubini 积分即可。

在 \(N_h=m\ge1\) 时，只要固定其余端点，和式为零对第一只左端点仅有有限个解。该批端点律受 LLP4 的计数测度支配，故和式几乎必不为零。又 \(\pi_j(\mathcal K\ne\varnothing)>0\)，非空时最大空窗长严格正，所以对每只 \(j\in\mathcal D\) 及其充分小的 \(h>0\)，所有 \(n\ne0\) 均有 \(\mathsf P_n Q_h\xi_j\ne0\)。这给 XLM3 的存在性，离散谱保证取得最小值。实结构给正负动量的对称性，首列简单且动量为零给严格不等式。

还可逐理想定量读出高频。展开 XLM6 的平方，全部对角项共 \(2N_h\) 项。其余每项含一只或两只空窗的不同端点之差，按 LLP4 的可积密度用 Riemann–Lebesgue 引理。固定 \(h\) 后窗数有上界，故
\[
   \lim_{|n|\to\infty}16\omega_n^2
     \|\mathsf P_n Q_h\xi_j\|^2=2\mathbb E_{\pi_j}N_h .
                                                                  \tag{XLM7}
\]

## 3　任意小窗也能检出给定的最低能量

**先变横周。** 取 \(U,V>0,\ T=U+V\)。普通时间读在 \(\mathcal H_T\)，记
\[
 T_v=e^{-vH_T},\quad K_T=\operatorname{Tr}T_4,\quad
 S_x(v)=E_{\mathcal V(x)}(v),\quad
 S_{\{0,U\}}(v)=E_{\mathcal V(0,U)}(v),\quad
 S_U(v)=Y_U S_0(v)Y_U^* .
                                                                  \tag{XLM8}
\]
\(Y\) 是这张表上的横移。改变 \(T\) 时 XLM8 的整张表可变。横读的 \(B,X,P,L_h\) 保持不变，由 [LPT12–13](../physical-lantern271/Point.md) 的同段实现、唯一性及 LNC1–3、[LNR8](../physical-lantern271/README.md) 得到。所需不同横周可逐批加入同一提取。以下等式先在各个固定实参数成立，谱式的解析延拓只在星限后使用。

对 \(0<h<2\) 写
\[
 f_{U,V}(h,t)=\frac{\operatorname{Tr}(L_h B_U L_{h,t} B_V)}{Z_T^x},
 \qquad C_n(U,V;h)=\frac{Z_T^x}{4}\int_0^4
                            f_{U,V}(h,t)e^{-i\omega_n t}\,dt .
                                                                  \tag{XLM9}
\]
普通时间读 \(K_T f_{U,V}(h,t)\) 为下列每行乘积的迹
\[
 \begin{cases}
 S_0(t)S_{\{0,U\}}(h-t)S_U(t)T_{4-h-t},&0<t<h,\\
 S_0(h)T_{t-h}S_U(h)T_{4-h-t},&h<t<4-h,\\
 S_U(w)S_{\{0,U\}}(h-w)S_0(w)T_{4-h-w},&
                         w=4-t,\quad 4-h<t<4 .
 \end{cases}                                                      \tag{XLM10}
\]
中行按 LSP11 留两道不同的正横隙。在第一行，将窗按 \(0,t,h,h+t\) 切开，重叠段用 LNC5–10 的两位置同网，另外两段各加密一只位置。固定横宽时，同刻两投影按 LPT17 前的错时法相乘。公共端点可共用相应投影，贴单位置的一侧因幂等而消去，或各段取内网再趋端点。三段正长，各自的嵌套网核受同长原核逐点支配，按 LNC8 的二范收敛过积，再缩宽按升域强收敛，正长余程付迹范。末行从第二只窗的左端起读，原先的两位置互换。横读始终有 \(U,V\) 两个正热程。端点值在积分中不计。

**对窗长作复延拓。** 在 XLM9 三段依次代入 \(t=vh,\ h+v(4-2h),\ 4-vh\)，\(0<v<1\)，末段倒转积分方向。对 \(0<\Re h<2\)，XLM10 中每段复长度 \(\ell_i\) 有正实部，实部长之和为四。按 Schatten Hölder 取 \(p_i=4/\Re\ell_i\)。每个热因子的 \(p_i\) 次范数幂是对应生成元的长四热迹，按限制型最小最大值至多为 \(K_T\)。各迹内点全纯，支配积分给
\[
 \frac{|C_n(U,V;h)|}{Z_T^x}\le
       \frac{2|h|+|4-2h|}{4}\,e^{|\omega_n|\,|\Im h|},
       \qquad 0<\Re h<2 .
                                                                  \tag{XLM11}
\]
这一界与 \(U,V\) 无关。只对 XLM10 的热长度作延拓，未对移动的支集投影求导。

**保留最低项。** 对实 \(h\)，在 XLM9 将两个 \(L\) 换成 \(Q\)，仅零频系数会变，因为 \(P\) 约化 \(B,X\)。约定 \(M_{rk}=\langle\phi_r,M\phi_k\rangle\)，内积对第二变量线性。由 \((Q_{h,t})_{kr}=e^{i\omega_{p_k-p_r}t}(Q_h)_{kr}\) 得
\[
 C_n(U,V;h)=\sum_{p_k-p_r=n}|(Q_h)_{rk}|^2
                     e^{-UE_k-VE_r},\qquad n\ne0 .
                                                                  \tag{XLM12}
\]
两个指标必在同一只差额理想中才有贡献。固定 \(n\ne0\)，取 \(\delta>0\) 使差额理想内高于 \(a\) 的原能量都至少为 \(a+\delta\)。选 \(\beta>0\) 满足 \(\beta\delta>e_n-a\)，令 \(\lambda=\beta a+e_n\)。对整数 \(m\ge1\)，
\[
 \begin{split}
 F_m(h)&=e^{m\lambda} C_n(m,\beta m;h),\\
 c_n(h)&=\sum_{j\in\mathcal D_*}
  \sum_{\substack{\phi_k\in\mathcal I_j\\p_k=n,\ E_k=e_n}}
               |\langle\phi_k,Q_h\xi_j\rangle|^2,\qquad
 0\le F_m(h)-c_n(h)\le C e^{-\eta m}\quad(0<h<2)
 \end{split}                                                      \tag{XLM13}
\]
对某 \(\eta>0\) 成立。确实 \(E_r>a\) 时 \(E_k+\beta E_r\ge a+\beta(a+\delta)>\lambda\)。若 \(E_r=a\)，则 \(r\) 只能为所列首列，\(E_k<e_n\) 的系数按定义对全部 \(h\) 消失。剩余严格高项有共同正隙，按 \(m=1\) 的两份热尾求和。XLM11 又使 \(F_m\) 在每个复紧集上至多为 \(C'e^{m\lambda}\)，因 \(Z_{(1+\beta)m}^x\le Z_{1+\beta}^x\)。

因此 \(c_n\) 在整个实区间内实解析。为说明这步，在任意内点 \(x_0\) 取小方形 \(|x-x_0|,|y|\le\rho,\ h=x+iy\)，闭包留在复带内。对上半方形用调和函数
\[
 b(x,y)=2y/\rho+\big((x-x_0)^2-y^2\big)/\rho^2 .
                                                                  \tag{XLM14}
\]
它在底边非负，上边与两侧至少为一。在 \(\log|F_{m+1}-F_m|\) 上用次调和最大值原理，得上界 \(C''-\eta m+(\lambda+\eta)m b(x,y)\)。下半方形反射处理。因 \(b(x_0,0)=0\)，差级数在内点的一只复邻域一致收敛。由 XLM3，\(c_n\) 非负且不恒为零，故任意小的正窗长区间都可选到 \(c_n(h)>0\)。

## 4　只拉长回程，剔除无差额理想

固定 \(0<h<2,\ s>0\)，取 \(T=s+V\)。置
\[
 G_{s,V}(t)=e^{aT}\operatorname{Tr}(Q_h B_s Q_{h,t}B_V),
 \qquad D=P_T^0 T_h-S_0(h).
                                                                  \tag{XLM15}
\]
在 \(h<t<4-h\)，有
\[
 G_{s,V}(t)=e^{aT}\frac{Z_T^x}{K_T}
       \operatorname{Tr}(D T_{t-h}Y_s D Y_s^*T_{4-h-t}).
                                                                  \tag{XLM16}
\]
先展开乘积。两只 \(S\) 的项用 XLM10，中间两个单窗项用 LNC5，因 \(P_T^0\) 约化原热步且在每只 \(S\) 的像上为恒等。最后的空窗项由 LNR8 对应 \(P B_T\) 的迹。横读同样有 \(P L_{h,t}=L_{h,t}\)。这一步以 \(P-L_h\) 为差，若换成 \(I-L_h\)，\(P^\perp\) 内可能有比 \(a\) 更低的根。

对 \(h<\Re z<4-h\)，右边按正热尾全纯。令 \(u=\Re z\)。在普通时间的热步、横移共同本征表上，\(D\) 自伴，故乘积迹展开为 \(|D_{rk}|^2\) 乘两只热权和一个单位相位。去掉虚程相位和横移相位得
\[
 \begin{split}
 |G_{s,V}(z)|
 &\le e^{aT}\frac{Z_T^x}{K_T}
            \operatorname{Tr}(D T_{u-h}D T_{4-h-u})\\
 &=e^{aT}\operatorname{Tr}(Q_h Q_{h,u}B_T)\\
 &\le \sum_{j\in\mathcal D}\operatorname{Tr}_{\mathcal I_j}
                   e^{-T(H-a)}\le C_*,\qquad T\ge1 .
 \end{split}                                                      \tag{XLM17}
\]
中间等号在固定 \(T\) 另取两条正横隙 \(\epsilon,T-\epsilon\)，先用 XLM16 后送 \(\epsilon\downarrow0\)。普通时间的两个空程均正，横移强趋恒等。横读用 \(B_\epsilon\to I\) 强收敛和余程迹范连续性。最后用同一墙上的两个 \(Q\) 对易，其积受差额理想和的投影支配，\(C_*\) 可取末和在 \(T=1\) 的值。整个比较没有把 \(J\) 与 \(B\) 交换，也没有给 \(P-J\) 作跨轴换位。

让 \(V\to\infty\)，可取整数列。横读只在差额理想和上作极限，\(e^{aV}B_V\) 在此处按迹范趋到 \(\{\xi_j:j\in\mathcal D_*\}\) 的正交投影。因 \(s\) 固定，实轴上得
\[
 \begin{split}
 G_s(t)&=\sum_{n\in\mathbb Z}A_n(s)e^{i\omega_n t},\\
 A_n(s)&=\sum_{j\in\mathcal D_*}
 \sum_{\substack{\phi_k\in\mathcal I_j\\p_k=n}}
   |\langle\phi_k,Q_h\xi_j\rangle|^2 e^{-s(E_k-a)},\qquad
 \sum_n A_n(0)\le|\mathcal D_*|.
 \end{split}                                                      \tag{XLM18}
\]
这里 \(h\) 固定而略记。XLM17 和正规族给 \(G_s\) 在 \(h<\Re z<4-h\) 内的全纯延拓，实内段确定唯一极限，界仍为 \(C_*\)，与 \(s\) 无关。选择最低一批依靠横读的回程。普通时间在各个 \(T\) 只提供同一个模界，无需比较不同 \(T\) 的单根。

## 5　弧上完备性

设 XLM4 失败。平移弧使其中心为二，取非零正交补函数的共轭，零延拓到实线。其变换在 \(\Gamma_\sigma\setminus F_0\) 上消失。取 \(k>0\) 属于 \(\Gamma_\sigma\)，存在性来自 XLM3 与正负对称。可以在略扩的一条真弧内取光滑紧支函数 \(\psi\)，满足
\[
 \Psi(z)=\int\psi(t)e^{i\pi zt/2}\,dt,\qquad
 \Psi(k)=1,\qquad \Psi|_{\Gamma_\sigma\setminus\{k\}}=0 .
                                                                  \tag{XLM19}
\]
确实先卷小光滑核取得非零光滑函数，再用 \((2i/\pi)\partial_t\) 的多项式杀掉除 \(k\) 外有限个漏项。若变换在 \(k\) 处为零，将当前函数 \(f\) 换成
\[
       \frac{\pi}{2i}e^{-i\omega_k t}
             \int_{-\infty}^{t} e^{i\omega_k v}f(v)\,dv .
\]
因积分总值为零，支架仍在原区间内，变换恰除以 \(z-k\)。非零整函数的零点阶有限，重复后归一即可。

由 XLM13–14，选定 \(h>0\) 使 \(\operatorname{supp}\psi\Subset(h,4-h)\) 且 \(c_k(h)>0\)。对充分小的实 \(z\) 展开
\[
 \int\psi(t)G_s(t+z)\,dt
 = A_k(s)e^{i\omega_k z}
 +\sum_{n\notin\Gamma_\sigma}\Psi(n)A_n(s)e^{i\omega_n z}.
                                                                  \tag{XLM20}
\]
左侧在 \(|\Re z|<\epsilon\) 内全纯且模至多为 \(C_*\|\psi\|_1\)，取足够小的固定 \(\epsilon>0\)。补集上 \(A_n(s)\le e^{-s\sigma|\omega_n|}A_n(0)\)，包括零频。因此右端的和在 \(|\Im z|\le\sigma s\) 一致受 \(|\mathcal D_*|\|\psi\|_1\) 控制且在内部全纯。由唯一性可在两带的交内使用 XLM20。取
\[
 \frac{e_k-a}{\omega_k}<\tau<\sigma,\qquad z=-i\tau s,\qquad
 A_k(s)e^{i\omega_k z}\ge
                c_k(h)\exp\{s(\tau\omega_k-e_k+a)\}.
                                                                  \tag{XLM21}
\]
这与 \(s\to\infty\) 时其余两项均有界矛盾。这里先在实轴用带正号的变换 XLM19 消去其余频率，再对所剩级数延拓。没有对 XLM18 的整个级数代入复位移。

## 6　可在原谱上检验的三个推论

**任意长的连续段。** 对所有整数 \(M,N\ge1\) 有
\[
       \exists b>N\qquad \{b,b+1,\ldots,b+M-1\}\subset\Gamma_\sigma .
                                                                  \tag{XLM22}
\]
否则由正负对称，删掉有限项后所得 \(\Gamma'\) 的补集每 \(R\) 个连续整数中至少有一点，\(R\) 可取充分大。取整数 \(Q>2R\) 使 \(e^{\pi R/Q}-1<1\)，在 \([Qk,Qk+R)\) 选一只补集点 \(m_k\)，\(k\in\mathbb Z\)。限制到长度 \(4/Q\) 的中心弧，取 \(u=Qt\in[-2,2]\)。这些指数与标准 Fourier 基的合成算子之差，在归一测度 \(du/4\) 上满足
\[
 \left\|\sum_k d_k(e^{i\omega_{m_k}u/Q}-e^{i\omega_k u})\right\|_2
 \le \sum_{l\ge1}\frac{(\pi R/Q)^l}{l!}\|d\|_2 .
                                                                  \tag{XLM23}
\]
这是展开额外相位后逐阶用 Parseval，先取有限列。故新合成算子可逆。另取一只未用的补集频率，例如 \([R,2R)\) 中的一点，在这只小弧上按新基展开。两边用同一系数放回整圆，级数在整圆也按二范收敛。两者相减在小弧上为零，整圆上却非零且频谱只在补集，违反其余弧上的 XLM4。

**各余类的倒数和。** 对整数 \(q\ge1,\ r\in\mathbb Z\)，
\[
 \boxed{\displaystyle
      \sum_{\substack{n\in\Gamma_\sigma\\n\equiv r\pmod q}}
                              \frac1{|n|}=\infty .}
                                                                  \tag{XLM24}
\]
否则先取测度 \(q^{-1}\sum_{j=0}^{q-1} e^{-2\pi i rj/q}\delta_{4j/q}\)，按 XLM19 的变换恰选出该余类，支架跨度 \(4-4/q\)。取此余类中一只未入 \(\Gamma_\sigma\) 的非零频率 \(l\)，收敛假设保证可取。对该和中充分靠后的每个 \(n\)，卷上位于 \(\pm1/|n|\) 的等权两点概率。其第 \(n\) 个系数为零。尾部可取总跨度 \(\sum 2/|n|<4/q\)，且 \(|n|>2|l|\)。无穷卷积可用绝对收敛的独立位移和实现。第 \(l\) 个系数仍非零，因为各因子 \(\cos(\omega_l/|n|)\) 为正且亏量可和。再卷小光滑核保留此系数，得到支在真弧内、变换消去 \(\Gamma_\sigma\) 除有限项外全部频率的非零函数。取共轭与 XLM4 矛盾。

**短时热迹。** 每个 \(n\in\Gamma_\sigma\) 各选 XLM3 的一列，不同动量对应不同列。因 \(e_n<a+\sigma\pi|n|/2\)，XLM24 使这些列的 \(\sum(1+e_n)^{-1}\) 发散。对任意 \(E\ge0\)，\(\int_0^1e^{-vE}\,dv\ge e^{-1}/(1+E)\)，只积到 \(1/(1+E)\) 即可。最低一批有限，故 XLM5 成立。固定任一余类只计其中的列也能得到一只这样的理想，所选理想可依余类而变。

若每只可能有差额的理想都能证明短时热迹可积，即可推出 \(J=P\)。本文未从全尾 S1 得到此上界，也未断言 XLM22 给出通常自然密度或 \(\alpha>0\)。

## 7　只在部分通过整圈的理想中检验

按 [XMA17](Axes.md) 的全表结论，\(J<P\) 时至少有一只分裂理想。仅假定这类理想存在也可直接使用本节。取
\[
   \mathcal D^{\rm sp}=\{j:0\ne J|_{\mathcal I_j}\ne I\},\qquad
   \theta_j=\langle\xi_j,J\xi_j\rangle\in(0,1)
                   \quad(j\in\mathcal D^{\rm sp}).
                                                                  \tag{XLM25}
\]
严格性来自首列在本理想内严格正。把 XLM2–3 中的 \(\mathcal D\) 换成 \(\mathcal D^{\rm sp}\)，重新取最低一批、\(a,e_n,\alpha,\Gamma_\sigma\)。对这组新参数 **XLM4–5、XLM22、XLM24 仍成立**。两批最低首能未作相等假设。以下核对需要改变的步骤。

**回程插入。** 取 \(T=U+2V,\ y=U+V\)。XLM9 的横迹改为
\[
      \operatorname{Tr}(L_h B_U L_{h,t} B_V J B_V).
                                                                  \tag{XLM26}
\]
普通时间在位置 \(y\) 始终加密整圈。XLM10 中的 \(T_v\) 换成 \(S_y(v)\)，每只限制热步的位置集都再加 \(y\)。三位置用相同正宽的三域交，取升域后的型闭包。固定有限网时先错开各位置的时间网，按 LPT17 前的做法撤错位得到对易投影之积。按 XLM10 的分段加密，每段均有正长度，可各用二范收敛，缩宽后由最小最大值及逐根收敛再过迹。此步不需要三位置的二范闭包等于 \(P_T^0\mathcal H_T\)。限制型的热迹上端相同，故 XLM11 不变。

**有号的余项。** 因 \([J,X_t]=0\)，两只 \(L\) 仍可同时换成 \(Q\) 而不改非零频系数。支集投影及热步都保理想，\(J=0\) 或 \(J=I\) 的理想分别被 \(J\) 或 \(Q_h\) 杀掉。以 XLM9 同一约定记新系数为 \(\widetilde C_n\)，则
\[
 \widetilde C_n(U,V;h)=
  \sum_{p_k-p_l=n,\ p_l=p_r}
       (Q_h)_{rk}(Q_h)_{kl}J_{lr}\,
           e^{-UE_k-V(E_l+E_r)},\qquad n\ne0 .
                                                                  \tag{XLM27}
\]
按新 \(a,e_n\) 选 \(\beta\delta>e_n-a\)，取 \(U=m,V=\beta m\)，指数归一改为 \(\lambda=2\beta a+e_n\)。若 \(E_r,E_l\) 有一个高于 \(a\)，相应能量和至少为 \((1+2\beta)a+\beta\delta\)。若两者都是 \(a\)，则同理想内 \(\phi_r=\phi_l=\xi_j\)，XLM13 的首项在各理想多一个正因子 \(\theta_j\)。剩余项以三份正热尾取绝对值上控，XLM13 最后改成 \(|F_m-c_n|\le C e^{-\eta m}\)。这仍足以使用 XLM14。

**复位移的上端。** 令 \(U=s\)，写 \(D_x=S_y(h)-S_{\{x,y\}}(h)\)，\(x=0,s\)。XLM15 的横迹换为 \(\operatorname{Tr}(Q_h B_s Q_{h,t}B_V J B_V)\)，仍乘 \(e^{aT}\)。普通时间的表达式相应为
\[
 e^{aT}\frac{Z_T^x}{K_T}
       \operatorname{Tr}\big(D_0 S_y(z-h)D_s S_y(4-h-z)\big).
                                                                  \tag{XLM28}
\]
实内段按 XLM26 展开，利用 \(PJ=J\) 和 \(P\) 与热步对易即可核对各单窗项和整圈项。对 \(h<u=\Re z<4-h\)，在 \(S_y\) 的热基上按带热权的 Cauchy 估计，XLM28 的模至多为下面两只第一行实数的几何平均
\[
 \begin{split}
 & e^{aT}\frac{Z_T^x}{K_T}
        \operatorname{Tr}\big(D_x S_y(u-h)D_x S_y(4-h-u)\big)\\
 &\quad\le e^{aT}\frac{Z_T^x}{K_T}\operatorname{Tr}(D_x S_y(4-h))
   =e^{aT}\operatorname{Tr}(Q_h B_{y-x} J B_{T-y+x})\\
 &\quad\le \sum_{j\in\mathcal D^{\rm sp}}
      \operatorname{Tr}_{\mathcal I_j}e^{-T(H-a)},\qquad x=0,s .
 \end{split}                                                      \tag{XLM29}
\]
第一行非负，因两次用同一自伴 \(D_x\)。第二行用删约束所得的核序 \(0\le D_x\le S_y(h)\) 放宽其中一只，再用 LNC10 第二行。横隙按从 \(x\) 到 \(y\) 的顺序写，逆序也可由取伴随和循环性得到。最后逐只分裂理想用两段正核放宽两只支集投影。此处不需要连续移动两位置交域中的单个位置。

在分裂理想和上 \(e^{2aV}B_V J B_V\) 按迹范趋到最低一批首列上的对角算子，系数为 \(\theta_j\)。这是两侧 \(e^{aV}B_V\) 分别收敛的结果。故 XLM18 的各理想项也只多同一正因子，XLM19–24 全部适用。结论给出至少一只**首能最低的分裂理想**具有不可积的短时热迹。

## 8　有限复算的范围

[程序](lowest_check.py) 分开检查空窗积分、非等长两热程的有号频率及首项、三段复热迹的上界、去相位比较、调和函数边界、短弧指数扰动和余类筛选。另以不与原生成元对易的整圈投影检查 XLM27 的有号余项，以路径上的吸收热核检查 XLM28–29 的 Cauchy 界和核序。有限表可有不同的型域闭包，且测试相位时特意使用正负频率权重不同的复矩阵。这些例子只核各步有限等式和估计。它们不实现两轴共同的 Wilson 原史，也不验证解析延拓、无穷卷积或不可积性。
