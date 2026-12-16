# 第 135 轮　原轴与斜轴的等面积导数，移动近零窗及三维全零行

沿用 [第 134 轮 DL1–DL3](../physical-dilation134/README.md)、[第 133 轮 S133.3–6](../physical-spectral133/README.md)、[Z1–Z4](../physical-zero116/README.md) 和[原相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。固定一条四维基本表示 \(SU(2)\) Wilson 历史和一张相容实表，保留完整 Gauss 空间、正整数重数、联合平移、普通及斜转移、同一四体积减法。每个有限物理前缀先布置所需形状、时间、角度、精度，依约加细及扩外盒，随后才在实表放开物理层、长度和谱窗。假设全尾 \(X_nJ_n=O(1)\)，反设无严格初值且有 \(X_n\to\infty,\ c_n\to0\) 的列。以下全是必要条件。

**结果。** 只看等面积热和差，纯体积项逐份消失。本轮先用 Harnack 比较处理移动谱窗，再在同一历史内换单位并按整数重数计数。在一个显式发散的长度范围内，全零行在固定离零窗有完整的计数极限。每个低能倍频窗仍可能有常数个按体积移动的全零副本。对非零标记，沿整个 DL1 范围给出带速率的下端。§7.1 还可在单只普通短圆上用四个投影矩读出严格正极限。

## 1　记号、结论与第 134 轮核查

记
\[
 \epsilon=c_n+1/X_n,\quad R_n=\left\lfloor
       \frac{\log(1/\epsilon)}{2\log16}\right\rfloor,\qquad
 m=n+j,\quad R_n/2\le j\le R_n .
\]
每段任取 \(m\)，同抽固定形状、标记、固定层移的聚点 \(G\)。长度以 \(u_m=2^mu_0\) 为单位。对固定 \(Y,Z>0\)，记
\[
 \begin{split}
 v_i(x)&=w_i(x,Y,Z)-a_m(x,Y,Z),\qquad
 Z(t;x)=\sum_i e^{-t v_i(x)},\quad \min_i w_i=0,\\
 a_m(S)&=u_m^4 \operatorname{vol}(S)P(\infty,u_m S),\quad
 \mathbf k_i=(M_i,h_i)\in\mathbb Z\times\mathbb Z^2,\quad
 Z_{\bf0}(t;x)=\sum_{\mathbf k_i=0}e^{-t v_i(x)},\\
 \Xi(s)&=\min\{s,\log(1/\epsilon)\}.
 \end{split}
\]
\(h_m\) 始终为共同热秩基准。\(h_i\) 是两个旁观整数。依 DL2，在全零行用
\[
 \nu=\nu_{\Omega_{0,0},0},\qquad
 N(u)=\nu([0,u])=2u\,\Omega_{0,0}([0,u^2]),\qquad
 b_0=\inf\operatorname{supp}\nu>0.
\]

* 对每个 \(L\to\infty,\ L\sqrt\epsilon\to0\)，有
\[
 \boxed{\qquad L\inf_{\mathbf k_i\ne0} w_i(L)\ \ge c\,\Xi(L).\qquad} \tag{T1}
\]
空行下确界取无穷。常数可依赖运行、\(Y,Z\)。在 \(L=O(\log(1/\epsilon))\) 内给出了非零标记的固定正隙。对更长的轴，右边除以 \(L\) 可能趋零。
* 以下更强的结论取
\[
                  1\ll L\le\epsilon^{-1/10000},\qquad L\to\infty.
                                                                  \tag{T2}
\]
指数为便于复核的充分选择。对任意 \(L^{-5/4}\le\rho\le c\,\Xi(L)/L\)，有
\[
 \boxed{\quad\#\{i:\rho\le w_i(L)\le2\rho\}\le C .\quad}          \tag{T3}
\]
这些副本全在三维零标记，配回固定纵长后 \(v_i(x)/x\) 在 \(1\le x\le L\) 上只变相对 \(o(1)\)，见 §6。对固定空间，另有从 \(\epsilon^{1/4096}\) 起的逐档常数上端。
* 在 T2，对连续紧支撑 \(\phi\) 满足 \(|\phi(u)|\le C|u|^3\) 于零附近，有
\[
 \boxed{\quad
 \frac1{2\pi L}\sum_{\mathbf k_i=0}\phi(v_i(L))
                       \longrightarrow \int \phi\,d\nu .
 \quad}                                                         \tag{T4}
\]
离零窗可以直接改用 \(w_i\)。对 \(A>0\) 为 \(\nu\) 的连续点，
\[
 \boxed{\quad
    \#\{i:\mathbf k_i=0,\ w_i(L)\le A\}
                      =h_m+2\pi L N(A)+o(L).
 \quad}                                                         \tag{T5}
\]
开上端也成立。对任一固定 \(0<B<b_0\)，在 \(L^{-5/4}\le A\le B\) 上一致为 \(h_m+o(L)\)，所以这个移动窗中的全零副本合计 \(o(L)\)。所需绝对误差为 \(o(L)\)，单有相对 \(h_m\) 的小误差不够。T4 近零的三阶消去针对未归零的 \(v\)，未把它搬到巨量的归零谱 \(w\)。

### 1.1　沿用的输入和量词

核查 [DL3–DL31](../physical-dilation134/README.md) 时，未发现会推翻上述条件输入的矛盾。以下列出对本轮最敏感的步骤。

1. DL7 的有理空间斜缝是沿 \(X\) 复化整谱，先用矩形无缝压强给倍率，角色在实段按整数重数接续。若先逐角色用 W66 取复上端，分母常数一般随层发散。DL9 的亏量传到 \(rt\) 时至少保留 \(R^{-2}[1/2-F(\eta/(3R))]\)，为 \(R^{-3}\) 级，与固定聚点的指数上端冲突。这里先固定任一整数 \(r\)。DL10 的截断只要求固定正时间，超过 \(Q^{16}\) 的尾由 DL11 和更短正时间支付。复角拼合在 DL13 的极限函数上做。
2. DL14 的 \(q\) 可解 \(aq\equiv-1\bmod d\)，旁观角另近似到 \(q^{-1}\mathbb Z^2\)。DL15 从共同短边出发时以该边作时间，才有 \(O(Q^4)\) 费用。DL18 的 32 阶余项是 \(L^2u^{-8}\)。DL19 每档的归一积分费用为 \(u^{9/4-4}\)。反演时 \(d^{-2}\) 另有位移与热核各 \(d^{-1}\)，得到 DL2 的 \(d^{-4}\) 和 DL3 的 \(2\pi L\)。本轮只需其中三维全零的固定时间公式。
3. DL20 两项中的平衡盒仍需 DL15 才能消去。DL21 的 \(o(1/L)\) 只和带平方的普通热和相乘。DL22–24 能直接比较有向区间，正谱下端 DL5 单独不给上端。DL25 先在固定低窗用 DL3、DL8，DL26 再配往 \(X=DLA_L\)，只在 \(LA_L\to\infty\) 时调用移动极限。有界 \(LA_L\) 由固定盒的非零标记计数处理。DL27 的原子是 \(v^2\) 的，不能用它假定低窗根数小。
4. DL28–29 沿两点连线估计梯度，误差 \(O(L^3/h_m)\) 除以 \(L\) 后才消失。网格尾 DL30 按每档区间数另付 \(u^{5/2}/d_x\)，故离散部分是 \(u^{-3/2}\)，不能对 DL3 的逐项误差求无穷和。DL31 的两点使用同一组阶，半长盒动量 \(2p\)，有 \(\tfrac12 N_{h,M,2p}(u/2)\le N_{h,M,p}(u)/4\)。这些检验均保留各自的先后极限，不构成上游原格提取的独立证明。

## 2　原轴和斜轴的等面积导数

### 2.1　有限物理层的共同上端

下文 §§2–5 也在 \(\ell=m+d,\ |d|\le(\log_2(1/\epsilon))/200\) 上使用。凡另作较早层移，下文只需总偏移仍在此段。令
\[
 \tau=\epsilon^{1/20},\qquad S_\infty=\epsilon^{-1/120}.
\]
因 \(2^{j+d}\tau\to\infty\)，由逐轴压强单调和 \(a_n(4,8,32)=O(\epsilon)\)，对各边至少为固定正常数倍 \(\tau\) 的空间，
\[
            0\le a_\ell(S)\le C\epsilon^{0.48}\operatorname{vol}S.
                                                                  \tag{T6}
\]
在此段每个固定层移的压强也趋零，故可取 Z1 聚点。以下压强和根都按所在层读。取原轴 \(P=A\) 或归一斜轴 \(P=D\)，后者用 \((t_{\rm old}+x_{\rm old},x_{\rm old}-t_{\rm old})/\sqrt2\)，固定两旁观边。写 \(Z_P(t;x)=\sum e^{-t v_i(x)}\)，\(M_P(t;x)\) 为该轴纵整数非零的热和，\(H_P(t;x)=Z_P(t;x)-Z_P^{-t/x}(t;x)\)。在本节 \(v_i\) 按 \(P\) 区分。按 [K2、K6](../physical-cone110/README.md)，在每个实表就有
\[
 \begin{split}
 Z_A(t;x)-H_A(t;x)
 &= Z_D(x/\sqrt2;\sqrt2 t)-H_D(x/\sqrt2;\sqrt2 t),\\
 0\le H_P(t;x)&\le 2M_P(t;x),\\
 Z_P(t;x)-Z_P(2t;x/2)
 &=H_P^{1/2}(t;x)-H_P^{1/2}(x/2;2t).
 \end{split}                                                       \tag{T7}
\]
\(H_P^{1/2}\) 表示半圈亏量。首行可交换 \(A,D\)，用反射去缝的符号。这些是同一格基的两套读法。本文不在有限层调用 K49 的连续旋转。

令 \(q=YZ\,u_\ell^4 P_{\rm press}(\infty,\infty,u_\ell Y,u_\ell Z)\)，\(P_{\rm press}\) 表示公共压强。由 [R1–R4](../../2026-12-12/physical-thermal85/ROOTS.md)，原轴首指数不超过 \(q x+B\) 于 \(x\ge\tau\)，可取 \(B=a_\ell(\tau,Y,Z)\)。斜轴首指数按[第二套正谱 (7)](../../2026-12-13/physical-shift87/SECOND.md) 取时间为斜空间的整数倍、再送到无穷，至多 \(\sqrt2 a_\ell(x/\sqrt2,Y,Z)\)，故也有同一上端，\(B\) 改成 \(\sqrt2 a_\ell(\tau/\sqrt2,Y,Z)\)。两者均有 \(q\lesssim\epsilon^{0.48}\)、\(B\lesssim\tau\epsilon^{0.48}\)。整谱乘 \(e^{-qtx}\) 后，在 \(\Re x>\tau\) 的模由实部处普通正和上控，故 R3–R4 的整个象限证明给
\[
 D_i(x)=v_i(x)+qx+B\ge0,\qquad
 |D_i'(x)|\le D_i(x)/(x-\tau),\qquad
 \frac1r D_i(x)\le D_i(y)\le rD_i(x),\quad r=\frac{y-\tau}{x-\tau}
                    \quad(y\ge x>\tau).
                                                                  \tag{T8}
\]
沿实支用 [#107 (5)](../../2026-12-14/physical-mark107/README.md) 或 SECOND (9)–(10) 保持标记。也可分角色后沿实段排序，交叉时换支。这里只对整谱使用与分母无关的导数界。原轴可保三维标记，斜轴只需保纵整数。

当 \(c\le t,x\le C S_\infty\)，有
\[
 \begin{split}
 |Z_P(t;x)-h_\ell|&\lesssim_c(1+tx)^2,\qquad
       \sum v_i(x)^2e^{-t v_i(x)}\lesssim_c 1+x^2,\\
             M_P(\theta x;x)&\lesssim_{c,\theta}1\qquad(\theta>0).
 \end{split}                                                       \tag{T9}
\]
固定正紧段原轴用 #107 (3)，斜轴用 [#106 §7、(14)](../../2026-12-14/physical-additive106/README.md)，其中含斜纵标记的绝对热和。由固定小盒先伸一轴再伸另一轴。在起点邻域用凸割线及二阶中心差，向右积分两次。因 T6，二阶正和增加的倍率至多 \(e^{C\epsilon^{0.48} S_\infty^2}=O(1)\)。更明确地，先在三处固定短时伸 \(x\)，得到三处 \(O(1+x^2)\)，再沿时间伸长给首行。末式用 T8 配回固定空间，\(\theta x/r\) 有固定正下端，附加指数 \(O_\theta(\epsilon^{0.48} x^2)\)。这些界在任一固定数目的 \(c,C,\theta\) 上通用。

### 2.2　一个对两变量都几乎非增的量

置
\[
 \begin{split}
 J_P(t,x)&=(x\partial_x-t\partial_t)Z_P(t;x)/t
              =\sum_i(v_i-xv_i')e^{-tv_i},\\
 Q_P(t,x)&=\frac{J_P(t,x)}{x(x-t)}
     =-\frac1x\int_0^1\partial_t J_P(x+u(t-x),x)\,du .
 \end{split}                                                       \tag{T10}
\]
交换轴给 \(J_P(x,x)=0\) 及 \(Q_P(t,x)=Q_P(x,t)\)，对角用积分式。各偏导可逐项求，固定层在任一正紧段用 T8 和较短时间支付，一阶根在碰撞处按整簇相加。也可用两变量分别复化和张量 Chebyshev 估计得到混合导数。\(J_P\) 本身不用去掉 \(h_\ell\)，常数微分为零。由 T8，
\[
 v_i-xv_i'\ge-\frac{\tau(v_i+qx)+x B}{x-\tau}
                  \ge-C_c \tau(1+|v_i|).
\]
因而在 T9 范围
\[
 \partial_t^2 J_P(t,x)\ge-C_c\tau S_\infty^2,\qquad
 \partial_t Q_P,\ \partial_x Q_P\le C_c\tau S_\infty^2.
\]
这里必先微分两次使误差带 \(v_i^2\) 后才用 T9，避免付 \(h_\ell\tau\)。有限矩形内逐坐标放大，\(Q_P\) 的上升量至多 \(C\tau S_\infty^3\)。

记 \(F_P(r,u)=Z_P(re^{-u};re^u)\)，\(w=\tfrac12\log2\)。则
\[
 \partial_u F_P(r,u)=2r^3\sinh u\, Q_P(re^{-u},re^u).
\]
在 \(r=2S_\infty,\ 0\le u\le2w\)，两边均至少 \(S_\infty\)。由 T7 的半圈式，积分是
\(Z_P(S_\infty;4S_\infty)-Z_P(2S_\infty;2S_\infty)\ge-2M_P(2S_\infty;2S_\infty)\ge-C\)。对每个 \(c\le t,x\le S_\infty\)，用逐轴上升界上控该积分中的 \(Q_P\)，故
\[
 \boxed{\quad Q_P(t,x)\ge-C_c\epsilon^{1/40},\qquad
 Q_P(t',x')\le Q_P(t,x)+C_c\epsilon^{1/40}
                  \quad(t'\ge t,\ x'\ge x).\quad}                 \tag{T11}
\]
第二式两端均取所述范围。两项误差由 \(S_\infty^{-3}=\tau S_\infty^3=\epsilon^{1/40}\) 给出。

## 3　非零纵整数的同时下端

定义 \(b(s)=\max(0,\inf s v_i(s))\)，下确界在原、斜两种纵整数非零行合取。下文只读 \(s\ge1\)。令
\[
 u_1=2w/5,\quad u_2=3w/5,\quad r_0=2^{1/5}s,\quad
 \mathcal H_P(r,u)=H_P(re^{-u};re^u).
\]
T7 第一行使 \(F_A(r,u)-\mathcal H_A(r,u)=F_D(r,w-u)-\mathcal H_D(r,w-u)\)。因此
\[
 \sum_{P=A,D}[F_P(r_0,u_2)-F_P(r_0,u_1)]
   \le\sum_{P=A,D}\mathcal H_P(r_0,u_2)
   \le 2\sum_{P=A,D}M_P(2^{-1/10}s;\sqrt2s).                      \tag{T12}
\]
核对几何，\(u_1+u_2=w\)，在整个 \([u_1,u_2]\) 上时间不超过 \(s\)，空间不超过 \(\sqrt2 s\)。而 \(r\in[\sqrt2s,\sqrt{2.02}s]\)、\(0\le u\le w\) 时，两者分别至少为 \(s,\sqrt2 s\)。

取 \(1\le s\le\epsilon^{-1/1000}\)。由 T11，T12 左侧每个括号至少为 \(-Cs^3\epsilon^{1/40}\)，可分别估计。再对每个较大形状的 \(Q_P\) 用 T11 第二式，按 \(2r_0^3\sinh v\,dv\) 在 \(u_1\le v\le u_2\) 积分取平均。该权的积分为常数乘 \(s^3\)。沿 \(0\le u\le w\) 积回得
\[
 |F_P(r,u)-F_P(r,0)|
 \ \lesssim\ \sum_{P'=A,D}M_{P'}(2^{-1/10}s;\sqrt2s)+s^3\epsilon^{1/40}.
                                                                  \tag{T13}
\]
因 \(F_A(r,0)=F_D(r,w)-\mathcal H_D(r,w)\) 及对换式，两张方形之差的绝对值也满足 T13。取 \(x=2s,\ t=as,\ 1\le a\le1.01\)。此时 \(r=\sqrt{tx}\) 在指定段，\(0\le u\le w\)。由 T7 得
\[
 H_P(as;2s)\lesssim
       \sum_{P'=A,D}\big[M_{P'}(2^{-1/10}s;\sqrt2s)
                   +M_{P'}(\sqrt2s;\sqrt2 as)\big]+\epsilon^{1/50}.
\]
右边两种时间与空间的比至少 \(2^{-3/5}\)。用 T8 从 \(s\) 配出，各份的时长乘能量至少
\((t'/s)(s-\tau)/(x'-\tau)\cdot s v_i(s)-O(1)\)，其中 \(t',x'\) 表示对应的一对边长。留 \(s/100\) 在原点支付 T9 的热和，因 \(2^{-3/5}-1/100>5/8\)，得到
\[
              H_P(as;2s)\lesssim e^{-5 b(s)/8}+\epsilon^{1/50}.
\]
当 \(b(s)=0\) 可直接用 T9。对 \(a\) 积分。每个 \(k\in\mathbb Z\setminus\{0\}\) 的 \(\int_1^{1.01}(1-\cos(\pi k a))da\) 有共同严格正下端，因各自正且大频极限为 \(1/100\)。取两种谱中一份达到最低值的真实副本，得到
\[
 e^{-101 b(2s)/200}\lesssim e^{-5 b(s)/8}+\epsilon^{1/50},\qquad
 b(2s)\ge\min\left\{\tfrac{125}{101} b(s),
                            \tfrac4{101}\log(1/\epsilon)\right\}-C .
                                                                  \tag{T14}
\]
若两行均空，以扩展实数读。整数重数用于左侧单根下界。

**起点。** 在已取完的每张固定聚点上，[K49](../physical-cone110/EXACT.md) 及[原斜格基相容](../physical-cone110/ROWS.md) 使归一斜矩形连同纵缝读数和原轴相同。先用有理矩阵和实数乘有理行的交集，随后用实连续性即可。因此 [C15、C34](../physical-cusp114/README.md) 在固定 \(Y,Z\) 给两种非零纵标记共同的严格正隙。所选层段有 Z1 的固定移位闭合性，[K4](../physical-cone110/README.md) 的紧性与整数性使任何固定形状的有界能量非零纵副本不能消失。也可只用角平均的热和相等及热变换唯一性。故任意大的固定 \(s_0\) 上，充分晚的层有 \(b(s_0)\ge c_*s_0\)，这里 \(c_*\) 可与 \(s_0\) 无关，起始层允许依赖 \(s_0\)。用 T8 将它送到 \([s_0,2s_0]\)。没有在原层假定长盒能隙。

因 \(125/101>2^{1/4}\)、\(4/101>3/100\)，取 \(s_0\) 足够大，在首段选 \(c_1>0\) 使 \(c_1s^{1/4}\le b(s)\) 且 \((125/101-2^{1/4})c_1s_0^{1/4}>C\)。用 T14 归纳，得到
\[
 \boxed{\quad b(s)\ge
    \min\{c_1s^{1/4},(3/100)\log(1/\epsilon)\}
       \qquad(s_0\le s\le\epsilon^{-1/1000}).\quad}                \tag{T15}
\]
若上一档已达到截点，\(125/101>1\) 也足以支付常数。对 \(1/8\le\theta\le 8\)，给 T9 留一半的时间，
\[
 M_P(\theta s;s)\le C(e^{-c_2s^{1/4}}+\epsilon^{3/1600}).
                                                                  \tag{T16}
\]
所有起点只需在同一有限组旁观对上选择。T15–16 先只含非零纵整数。

### 3.1　缩短到 \(\sqrt2\) 倍一步，保住指数中的线性系数

现在用 T15 和 T9 得 \(M_P(1;s)\le Cs^4\)，只需用 \(v_i(s)\ge1/s\) 把正和换成带平方的正和。下述 \(s\) 足够大且 \(s\le\epsilon^{-1/1000}\)。重新取
\[
 \delta=1/s,\quad u_1=w/2-\delta,\quad u_2=w/2+\delta,\quad
            r_0=2^{-1/4}e^{-\delta}s .
\]
在 \(u_1\le u\le u_2\) 上时间不超过 \(s/\sqrt2\)，空间不超过 \(s\)。在右端恰为
\((2^{-1/2} e^{-2\delta}s;s)\)。取 \(x=\sqrt2s,\ t=as/\sqrt2,\ 1\le a\le1+\delta\)，较大形状的 \(r=\sqrt a\,s\)。在其整个 \(0\le u\le w\) 上两边分别至少为 \(s/\sqrt2,s\)，故 T12–13 的证明仍适用。这次比较区间的权积分为 \(\asymp\delta s^3\)，所以热和前要多付 \(1/\delta\)。T11 的加性误差在小区间积分时也乘 \(\delta\)，在取平均后仍只付 \(Cs^3\epsilon^{1/40}\)。在对偶轴上时空变成 \((s;as)\)。故 T7 给
\[
 H_P(as/\sqrt2;\sqrt2s)\lesssim
 \sum_{P'=A,D}\big[
 s M_{P'}(2^{-1/2}e^{-2/s}s;s)+M_{P'}(s;as)\big]+s^3\epsilon^{1/40}.
\]
第一项留时间一，第二项按 T8 配回 \(s\) 并留时间 \(s/100\)，故两项合计至多
\(Cs^5\exp[-(1/\sqrt2-C/s)b(s)]\)。对每个整数 \(k\ne0\)
\[
   \delta^{-1}\int_1^{1+\delta}(1-\cos(\pi ka))\,da\ge c\delta^2.
\]
的确 \(|k|\delta\ge1\) 时余弦均值模至多 \(1/\pi\)，否则在偶数上用 \(1-\cos y\gtrsim y^2\) 于 \([0,\pi]\)，奇数上均值非正。单份最低根遂给
\[
 \begin{split}
 e^{-(1+1/s)b(\sqrt2s)/2}
 &\le C s^7 e^{-(1/\sqrt2-C/s)b(s)}+C s^5\epsilon^{1/40},\\
 b(\sqrt2s)
 &\ge\min\{(\sqrt2-C/s)b(s)-C\log s,\ (7/200)\log(1/\epsilon)\}.
 \end{split}                                                       \tag{T15a}
\]
第二行先把右边和放大成最大项的两倍，再逐项取对数。\(s^5\epsilon^{1/40}\le\epsilon^{1/50}\)，且 \(2/(1+1/s)\) 充分接近二。

令 \(s_j=2^{j/2}t\)，\(t\in[s_*,\sqrt2s_*]\)，\(s_*\) 充分大但固定。在第二行的截点尚未达到之前，除以 \(s_{j+1}\) 迭代。乘法因子 \(\prod_{j\ge0}(1-C'/s_j)\ge1/2\)，加项总费用至多 \(C'(1+\log t)/t\)。T15 的起点 \(b(t)/t\ge c_1t^{-3/4}\) 足以支付，因 \(t^{1/4}/(1+\log t)\to\infty\)。一旦某点 \(r\) 达到截点，之后直接按 T8 从 \(r\) 配往 \(s\ge r\)，有
\[
          b(s)\ge(1-\tau/r)b(r)-C s^2\epsilon^{0.48}
                         \ge(3/100)\log(1/\epsilon).
\]
由此在 T15–16 的长度范围内（允许增大固定起点、缩小 \(c_1,c_2\)）有
\[
 \boxed{\quad
 b(s)\ge\min\{c_1s,(3/100)\log(1/\epsilon)\},\qquad
 M_P(\theta s;s)\le C(e^{-c_2s}+\epsilon^{3/1600})
                  \quad(1/8\le\theta\le8).
 \quad}                                                          \tag{T16a}
\]
这里只对标记行作热尾截取。全零行仍须经过下面的传递。

## 4　原层上的方向及短边回传

### 4.1　直接控制一整组伸长弦

现在回到原轴，取 \(s_0\le x\le\epsilon^{-1/1000}/2\)，同标记配对
\(a_i=v_i(x),\ d_i=v_i(2x)/2\)。记 \(k(z)=2e^{-z}(\cosh(z/4)-1)\)。则
\[
 \boxed{\quad
   \sum_i\left|\int_{xd_i}^{xa_i} k(z)\,dz\right|
           \le C(e^{-c_3 x}+\epsilon^{3/1600}).
 \quad}                                                          \tag{T17}
\]
确实，\(J(t)=[Z(t;x)-Z(t/2;2x)]/t=-\sum_i\int_{d_i}^{a_i}e^{-tu}du\)。于 \(t=x\) 取步长 \(x/4\) 的二阶中心差，乘 \(-x\)，右边正好是 T17 左边不加绝对值的和。三处左边由 T7 两份半圈、T16a 控制，非零标记的时间与空间比至少 \(3/16\)。每个固定层均可按两端热迹的可和性积分换序。

若 \(d_i>a_i\)，T8 给
\[
  (d_i-a_i)_+\le C\tau(1+|a_i|),\qquad
   |a_i|+|d_i|\le C(1+|a_i|),\qquad
      \min(a_i,d_i)\ge-C x\epsilon^{0.48}.
\]
在 \(a_i\le1\) 时整个反向积分至多 \(C\tau x^3(a_i^2+d_i^2)e^{-c x a_i}\)，因为 \(z\ge xa_i\ge-o(1)\)，且 \(k(z)\le C z^2 e^{-z/2}\) 于该段。由 \(x(d_i-a_i)\lesssim x\tau\) 可把含 \(d_i^2\) 的一项改用 \(e^{-c x d_i}\)。\(a_i>1\) 时 \(d_i\le2a_i\)，留一部分指数支付 \(1+a_i\)。按 T9 求和，反向绝对费用至多 \(C\tau x^5\le C\epsilon^{0.045}\)。这证明 T17，未把零能量端点乘以总根数。

### 4.2　在缩窗参数上保持全纯和的符号

下述计算是 [Y3–Y9](../physical-shape115/README.md) 的有限层版本。原来的先取聚点结论不足以对本节的 \(T\) 取极限。取
\[
 T_0\le T\le\epsilon^{-1/4096},\qquad
 a=1/T,\quad \eta=T^{-5},\quad X=(1+\log T)^8,\quad
 F'(w)=w^7(1+w)^{-104},\quad F(0)=0 .
\]
\(T_0\) 是足够大的固定常数。\(F\) 为有理函数，记 \(F_\infty=F(+\infty)\)，\(F-F_\infty=O(|w|^{-96})\) 于 \(|w|\ge2\)。以下 \(C(1+X)^C\) 允许依赖固定的下端 \(x_0>0\) 及两旁观边，均为 \(T\) 的对数幂。

**短时间及复根计数。** 在此节以及下一节，若在 \(\ell\) 上应用，先限 \(|\ell-m|\le(\log_2(1/\epsilon))/1000\)。在 \(\Re z\in[x_0/4,8X],\ |\Im z|\le 8X\) 上，整数 \(p\ge1\) 满足
\[
 |Z_\ell(p\eta;z)-h_\ell|
       \le C(1+X)^C\eta^{-10}D^p .                              \tag{T18}
\]
这里复化的是普通空间边。令 \(2^k\eta\in[1,2)\)，则 \(k\le1+5(\log_2(1/\epsilon))/4096\)，\(\ell-k\) 仍在 T6 段。对实 \(x\) 在稍宽段和时间 \(\eta/2,\eta,3\eta/2\)，先移到 \(\ell-k\)，三根空间边均乘 \(2^k\)。从固定正紧盒逐轴作 T9 首行的积分，每步只付该轴倍率平方，三步首指数的放大因子至多 \(e^{C\epsilon^{0.48}(1+X)\eta^{-3}}\)。加回 \(h_{\ell-k}-h_\ell=O(1+k)\)，得
\[
   |Z_\ell-h_\ell|\lesssim(1+X)^C\eta^{-6},\qquad
   \sum_i v_i(x)^2e^{-\eta v_i(x)}\lesssim(1+X)^C\eta^{-8}.
\]
由普通割线和二阶差沿时间积分到 \(p\eta\) 只再付 \(C(1+p)^2 e^p\)。交换轴，实部处的二阶差上控复二阶导数，再沿竖线积分两次得 T18。

用普通行列式 [R3–R4](../../2026-12-12/physical-thermal85/ROOTS.md)，令 \(\lambda\) 为其非零倒根，实点即 \(e^{-\eta v_i}\)。在上方窄扇区有
\[
 |\lambda|\le e^{\eta(q\Re z+B)},\qquad
 \left|\arg(1-e^{-\eta(qz+B)}\lambda)\right|\le\arg(z-\tau).
                                                                  \tag{T19}
\]
必要时把 \(B\) 增加 \(\epsilon\) 以避免零值。下半面由反射处理。对 \(\Re z\in[x_0/2,4X]\)、\(|\arg z|\le\pi/100\)，有
\[
           \sum_\lambda|\lambda(1-\lambda)|^6
                         \le C(1+X)^C T^{100}.                    \tag{T20}
\]
说明幂数。以 \(\lambda^2(1-\lambda)^2\) 为新倒根，按 Y6 将 \(1-u\lambda^2(1-\lambda)^2\) 分成四个常数项为一的一次因子，取四份原行列式之积，得到关于 \(u\) 的整函数。第 \(j\) 次幂和由 T18 在 \(p=2j,\dots,4j\) 作二项差分，\(h_\ell\) 精确消去，模至多 \(A D_1^j,\ A=C(1+X)^C\eta^{-10}\)。故系数有 \((C A)^j\) 上端，实径因非负性多 \(1/j!\)。在实部 \(s\) 处取底边 \([s/2,3s/2]\)、高 \(s\) 的半矩形，R3 的正弦屏障在所需点超过 \(1/2\)。因而系数仍有 \((j!)^{-1/2}\)。半径 \(R\) 圆上对数模至多 \(C(1+A^2R^2)\)，在 \(R=2/u^2\) 用 Jensen 公式得 \(\#\{|\lambda(1-\lambda)|\ge u\}\le C A^2 u^{-4}\)，这里由 T19 可取 \(0<u\le6\)。积分后即 T20。

**保住虚部。** 设 \(Q(\lambda,z)\) 为
\[
       \frac{F((1-\lambda)/(\eta a z))-F_\infty}{(1-\lambda)^8}
\]
在 \(\lambda=0\) 的七阶 Taylor 多项式，置
\[
 U(\lambda,z)=F((1-\lambda)/(\eta a z))-F_\infty
                                  -(1-\lambda)^8 Q(\lambda,z),
       \qquad V(z)=\sum_\lambda U(\lambda,z).
\]
在 \(|\lambda|\le3/4\) 用无穷端界，\(Q\) 的每个系数为 \(O((1+X)^C T^{-576})\)，且 \(|\lambda|\le1/2\) 时 \(|U|\lesssim(1+X)^C T^{-576}|\lambda|^8\)。唯一可能的极点 \(\lambda=1+\eta a z\) 被 T19 的模界排除。有限根簇用轮廓积分，趋零的尾用 T20，故在窄扇区内 \(V\) 全纯，实径取实值。每层单独有有限多个靠近一的根，常数项不作绝对一致估计。

在 \(0\le\arg z\le\theta=\pi/(64\cdot104)\)，有
\[
             \Im V(z)\le C(1+X)^C T^{-40}.                       \tag{T21}
\]
小倒根及大倒根的 \(Q\) 修正已由 T20 支付。对 \(|\lambda|>1/2\) 记 \(w=(1-\lambda)/(\eta a z)\) 及
\[
       \widetilde w=(1-e^{-\eta(qz+B)}\lambda)/
                                  (\eta a (z-\tau)).
\]
由 T19，\(-2\arg(z-\tau)\le\arg\widetilde w\le0\)，且 \(\arg(z-\tau)\le2\theta\)。在到实轴的竖线段上 \(\Re F'\ge0\)，故 \(\Im F(\widetilde w)\le0\)。两自变量相差至多 \(C(1+X)^C T^6\tau\)。若 \(|1-\lambda|\ge\tau\)，连接两点的线段远离 \(-1\)，沿段 \(|F'|\le C(1+X)^C T^{42}|1-\lambda|^7\)。若 \(|1-\lambda|<\tau\)，直接用 \(|F(w)|\lesssim T^{48}|1-\lambda|^8\)。合计虚部正向费用至多 \(C(1+X)^C T^{148}\tau\)，因 \(\tau\le T^{-4096/20}\)，得 T21。没有将常数误差按 \(h_\ell\) 次相加。

在中心 \(s\) 半径 \(R=s\sin(\theta)/2\) 的圆盘，对关于实轴为奇的 \(-\Im V\) 使用 Poisson 积分。实点 \(s+hR\)、\(|h|\le1/2\) 的法向导数为
\[
 \frac2{\pi R}\int_0^\pi
 \frac{(1-h^2)\sin\varphi}{(1-2h\cos\varphi+h^2)^2}
                     [-\Im V(s+R e^{i\varphi})]\,d\varphi .
\]
核除去 \(\sin\varphi\) 后上下有界。加上 T21 的误差使边值非负后比较两个点，得到
\(-sV'(s)\le C[-s'V'(s')]+C(1+X)^C T^{-40}\)。沿实段逐固定小倍率连接 \(y\) 和 \(Xy/x\)，再于 \(x\le y\le 2x\) 对 \(dy/y\) 积分。至多 \(O(1+\log X)\) 步，故
\[
 V(x)-V(2x)\le C(1+X)^C
                    (|V(X)-V(2X)|+T^{-40})
                           \qquad (x_0\le x\le X).                \tag{T22}
\]

### 4.3　回到每一份真实副本

按 T8 在 \(x,2x\) 配对。记 \(a_i=v_i(x),\ d_i=v_i(2x)/2\)，并把所有 \(a_i\le1\) 的编号记为 \(I\)。在 \(x_0\le x\le X\) 一致有
\[
 V(x)-V(2x)=\sum_{i\in I}[F(Ta_i/x)-F(Td_i/x)]
                         +O((1+X)^C T^{-2}).                     \tag{T23}
\]
在 \(I\) 上两端 \(|v|\le3\)，\(|\lambda|>1/2\)，两份 \(-F_\infty\) 逐对相消。把 \((1-e^{-\eta v})/\eta\) 改到 \(v\) 的单项误差至多 \(C\eta T^3 |v|^4\)，因为近负端只到 \(-O(X\epsilon^{0.48})\)，且所需段上 \(|F'(z)|\le C|z|^2\)。按 T9 求和得 \(O((1+X)^C T^{-2})\)。其余编号的两个 \(v\) 均至少 \(1/3\)。\(\lambda>1/2\) 的部分，\((1-\lambda)/\eta\gtrsim v\)，每项去掉 \(F_\infty\) 后至多 \(C(1+X)^C T^{-96}\)，根数由 T18 前的实轴二阶和至多 \(C(1+X)^C T^{40}\)。另外的小倒根和全部 Taylor 修正仍用 T20。遂得 T23。

在 \(I\) 上的反向负贡献合计至多 \(C(1+X)^C T^3\tau\)。确实，若 \(0\le a_i<d_i\)，T8 给 \(d_i-a_i\le C\tau\)，用 \(|F'|\le C|z|^2\) 即得。任一端为负时，另一端的绝对值也至多 \(C\tau\)，仍可用 \(C T^3\tau(a_i^2+d_i^2)\)。求和用 T9。未把单根误差按无权根数相加。

在长端 \(x=X\)，若 \(a_i\le1/X\)，两端 \(X a_i,X d_i\) 均在固定有界段，\(k(z)\gtrsim z^2\)。故 T17 给
\[
 \sum_{a_i\le 1/X}|a_i^3-d_i^3|
   \lesssim X^{-3}(e^{-c_3 X}+\epsilon^{3/1600})
   \lesssim T^{-7} .
\]
这里 \(X=(1+\log T)^8\)，且 \(3\cdot4096/1600>7\)。T23 此段的绝对和至多 \(C T^3\) 乘该界。若 \(1/X<a_i\le1\)，两端至少 \(1/(6X)\)，至多 \(C X^4\) 个编号，每份至多 \(C(X^2/T)^{96}\)。因而 \(|V(X)-V(2X)|\le C(1+X)^C T^{-2}\)。

由 T22–23 和反向估计，任一配对的一端 \(Tv_i(y)/y\) 在 \([1/4,4]\) 内，\(y=x\) 或 \(2x\)，均有
\[
 \boxed{\quad
 \left|\frac{T v_i(x)}x-\frac{T v_i(2x)}{2x}\right|
               \le C/T\qquad (x_0\le x\le X).
 \quad}                                                          \tag{T24}
\]
实际上 T8 使另一端也在固定离零正紧段，故 \(F'\) 有固定正下端。正项总量 \(O((1+X)^C T^{-2})=O(T^{-1})\)，反向用 T8 逐份控制。这一证明只要两端配对满足 T8，故可保持所需标记。

## 5　同一物理层的移动倍频窗

固定 \(S=(x,Y,Z)>0\)。存在 \(e_0>0\)，对所有充分晚的层和
\(\epsilon^{1/4096}\le e\le e_0\)，
\[
 \boxed{\quad \#\{i:e\le v_i(S)\le2e\}\le C_S .\quad}             \tag{T25}
\]
取某个能量 \(v\) 为小正数且 \(v\ge\epsilon^{1/4096}\)，在 T24 取 \(T=1/v\)。若固定 \(x\) 使 \(1/x\) 在 \([1/4,4]\) 外，可将 T24 的这个区间换成预先指定的任意正紧段，证明只更改末步 \(F'\) 的下端。依次把三边翻倍，每次用当步的正能量选 \(T\)。取小门槛使每步能量至少乘 \(3/2\)，并预留末步前的上端。中间只使用 \(S,(2x,Y,Z),(2x,2Y,Z),(2x,2Y,2Z)\) 的轴置换。再把物理层移一，恰有
\[
  v_{\ell+1,i'}(S)=2v_{\ell,i'}(2S)
              =16v_{\ell,i}(S)(1+O_S(v_{\ell,i}(S))) .            \tag{T26}
\]
首个等号在同一物理空间按同一副本读，第二个沿形变可重排。每步保留整份重数。因没有假设 \(b_\ell\) 在全尾趋零，必须核查随 \(e\) 变的步数。

取小常数 \(e_*>0\)，令 \(k\) 为使 \(16^k 2e\le e_*\) 的最大非负整数，较大的 \(e\) 直接用固定窗二阶和。在 \(j\le k\) 步中，
\[
               \tfrac12\,16^j e\le v_j\le 4\cdot16^j e .
\]
确实只要此前上端成立，累计相对倍率的对数绝对值至多 \(C_S\sum_{i<j}4\cdot16^i e\le C'_S e_*\)，缩小 \(e_*\) 使它小于 \(\log2\) 即可。下端若在首步只给 \(e/2\)，实际仍有初始 \(v\ge e\) 及以后各步严格增长。\(k\le(\log_2(1/\epsilon))/16384\)，故 T18 的较早层、T24 所用各向固定空间以及全部前移层均在已证范围。终点每个副本落在 \([e_*/64,2e_*]\)，由 #107 (3) 根数一致有界。原根与末根一一对应，即得 T25。这个步骤不能只在三次单轴形变后另选一条历史。

## 6　再走长轴，核对所有标记

取 T2，必要时减小 \(c\)，令
\[
 L^{-5/4}\le\rho\le c\Xi(L)/L,\qquad
                 T=L/\rho,\quad X=(1+\log T)^8.
\]
于是 \(L\le T\le L^{9/4}\le\epsilon^{-1/4096}\)，且 \(X=o(L)\)。按 T8 从 \(L\) 开始逐次减半，直到纵长落在 \([1/2,1]\)。每份从 \(v_i(L)\in[\rho,2\rho]\) 出发的根有
\[
 \boxed{\qquad
     \sup_{1\le x\le L}
      \left|\frac{T v_i(x)}x-\frac{T v_i(L)}L\right|
                    \le C T^{-1/2}(1+\log L) .
 \qquad}                                                         \tag{T27}
\]
此处选择保持标记的实支或同一标记内的有序延续。证明时假设一步的较长端有 \(Tv_i(2x)/(2x)\in[1/4,4]\)，由 T8 较短端 \(T v_i(x)/x\) 也在固定正紧段内。\(x\le X\) 用 T24。\(x\ge X\) 时，两端 \(z=xv_i(x),xv_i(2x)/2\) 均介于 \(c_4 x^2/T,C_4 x^2/T\) 之间。因 \(\Xi(x)/x^2\) 非增，
\[
               x^2/T\le c\,\Xi(x).
\]
用 \(k(z)\ge e^{-z}z^2/16\) 及 T17，先取 \(c\) 使 \(C_4c\le\min(c_3/2,3/3200)\)，即得
\[
 \left|(xv_i(x))^3-(xv_i(2x)/2)^3\right|
       \lesssim e^{-c_3 x/2}+\epsilon^{3/3200}
       \lesssim T^{-7/2}.
\]
最后一步用 \(x\ge X\) 及 \(3\cdot4096/3200>7/2\)。除以 \((x^2/T)^3\)，归一两端相差 \(O(T^{-1/2})\)。初值在 \([1,2]\)，全程步数 \(O(1+\log L)\)，误差和趋零，故中间假设一直成立。任意相邻节点间用 T8 的上倍率分别从左端和该点出发，得 \(v_i(y)/y\le v_i(x)/x+O(\tau)\) 于本段 \(x\le y\le2x\)，可从两端夹住中间点，因为 \(T\tau\ll T^{-1/2}\)。这证明 T27。

于是每一份在 \(x=1\) 配至 \([1/(2T),3/T]\)，下端仍至少 \(\epsilon^{1/4096}\) 于充分晚的层。由 T25 及 #107 的固定空间非零标记下端，根数有界并且全为零标记。若改读 \(w_i(L)\)，偏移 \(a_m(L,Y,Z)\lesssim L\epsilon^{0.48}=o(\rho)\)，用略宽的固定归一段即可，得到 T3。更低的 \(0\le w_i(L)\le L^{-5/4}\) 直接由 #107 (5) 配回 \(w_i(1)=O(L^{-1/4}+L a_m(1/2,Y,Z))=o(1)\)，也全为零标记。这在 T2 内给出 T1。

**恢复整个 DL1。** 若 \(L>\epsilon^{-1/10000}\)，先在 \(L_0=\epsilon^{-1/10000}\) 处用刚证的下端，再用 #107 (5) 从 \(L\) 配回 \(L_0\)，左端取 \(1/2\)。每个非零标记满足
\[
 Lw_i(L)\ge
 \frac{L(L_0-1/2)}{(L-1/2)L_0}\, L_0 w_i(L_0)-L a_m(1/2,Y,Z).
\]
末项趋零，\(\Xi(L_0)=\Xi(L)=\log(1/\epsilon)\) 最终成立。由此证明 T1。不需要在超出 T2 的轴长上对平衡盒再作 T17。

特别在整个 DL1 范围，每个固定 \(\theta>0\) 有
\[
  \sum_{\mathbf k_i\ne0}e^{-\theta L w_i(L)}
                \le C_\theta e^{-c_\theta\Xi(L)} .
\]
用一半时长取 T1 的单根因子，另一半按 #107 (5) 配回纵长一。因
\(w_i(1)\le2L[w_i(L)+a_m(1/2,Y,Z)]\)，只需纵长一、时间 \(\theta/4\) 的非零标记热和。此处保留了归零 \(w\)，没有把 DL1 当成 \(L^2\sqrt\epsilon\to0\)。

## 7　消去 DL3 中全零行的平衡盒

设 \(u_i=\sqrt L\,v_i(\sqrt L)\)，所以 \(H_L(t)=\sum_i e^{-tu_i}\) 是 DL3 中出现的**普通**热和。这里所有空间仍为同一 \(Y,Z\)。由 T8 配到空间纵长一，对任意固定 \(t>0\) 有
\[
 \begin{split}
 \sum_{u_i\ge L^{-5/4}}e^{-tu_i}
  &\le C_t\sum_{v_i(1)\ge c L^{-9/4}}e^{-c_t v_i(1)}
       \ \lesssim_t\ 1+\log L,\\
 \#\{i:u_i<L^{-5/4}\}&=h_m+O(1+\log L).
 \end{split}                                                       \tag{T28}
\]
第一式中 T8 的两向倍率分别给出 \(v_i(1)\gtrsim u_i/L\) 和 \(v_i(1)\lesssim u_i\)，修正小于最小窗。\(c L^{-9/4}\ge\epsilon^{1/4096}\) 最终成立。从这里到固定小窗用 T25 按二进段求和，以上的热尾用 #107 (3) 的二阶和。第二式用 \(v_i(1)\le C L^{-5/4}\) 包含所有被计入的副本，反向则 \(v_i(1)\le c L^{-9/4}\) 的副本全部被计入。固定小窗计数为 \(h_m+O(1)\)，见 [PA1 计数式](../physical-paudit115/README.md)，其 Taylor 证明只需 #107 (3)，不需全尾 \(b_n\to0\) 或终非增。以 T25 填补两端即可。

负端 \(u_i\ge-C L\epsilon^{0.48}\)，且 \(\sum_i u_i^2 e^{-tu_i}=O_t(L^2)\) 由 DL7 或 T9。因此
\[
 \sum_i e^{-tu_i}|1-e^{-u_i}|^3
      \lesssim_t L^{-5/4} L^2+1+\log L=o(L).                     \tag{T29}
\]
更具体地，记 \(U_L=\{i:u_i<L^{-5/4}\}\)，则固定正紧 \(t\) 上
\[
 H_L(t)=h_m-t\sum_{i\in U_L}u_i+\frac{t^2}2\sum_{i\in U_L}u_i^2
                  +O_t(1+\log L+L^{3/4}).
\]
这是 T28 和带三阶余项的 Taylor 公式。未要求一次项为 \(o(L)\)，也没有对二次项趋于 \(L^2 B_G(Y,Z)\) 的误差要求线性精度。仅用 DL16 得不到这个余项。

对 DL3 的零行公式作三阶、四阶离散差，得到 \(j=3,4\) 及每个固定 \(t>0\) 上
\[
 \frac1{2\pi L}\sum_{\mathbf k_i=0}
           e^{-t v_i(L)}(1-e^{-v_i(L)})^j
            \longrightarrow \int e^{-tu}(1-e^{-u})^j\,d\nu(u).
                                                                  \tag{T30}
\]
四阶给正测度，用 \(t=1,2,\ldots\) 的矩与 \(t=1/2\) 截尾即给离零紧窗的弱收敛。三阶在负端有符号，T9 的二阶和及 \((v_i(L))_-\le C L\epsilon^{0.48}\) 给负端绝对费用 \(O(L^3\epsilon^{0.48})=o(L)\)。因此三阶正半轴上的加权测度也弱收敛，零点无原子。先离零除权，零附近用三阶上端，得到 T4。挪动 \(w_i-v_i=o(1)\) 只用于离零连续窗或开闭窗夹逼。

为回到包含全部负端与零点的计数，令
\[
          R(u)=1-(1-e^{-u})^4
                  =\sum_{j=1}^4(-1)^{j-1}\binom4j e^{-ju}.
\]
由 T28–29 有 \(\sum_i R(u_i)=h_m+o(L)\)。将 DL3 按此有限组合相加，得
\[
        \sum_{\mathbf k_i=0}R(v_i(L))
                       =h_m+2\pi L\int R\,d\nu+o(L).
\]
在 T4 测试 \(\mathbf1_{u\le A}-R(u)\)，跳点用连续点夹逼，远正尾用 T30 的半时间上端。相加及小挪窗即得 T5。若 \(A\ge L^{-5/4}\)，按 #107 (5)，固定纵长一且 \(v_i(1)\le c L^{-9/4}\) 的副本都满足 \(w_i(L)\le A\)，均为三维全零。T25 与 PA1 给这些副本数至少 \(h_m-C(1+\log L)\)。上端只要取固定的 \(B<b_0\) 即可，故
\[
 \sup_{L^{-5/4}\le A\le B}
   \left|\#\{\mathbf k_i=0,\ w_i(L)\le A\}-h_m\right|=o(L).
                                                                  \tag{T31}
\]
相同下端在 \(A=L^{-5/4}\) 处可严格留出余量，故闭窗 \([L^{-5/4},B]\) 的总数也是 \(o(L)\)。这没有给 \(A\) 极靠近首指数尺度的相对误差。

在 T3 适用的小窗还可加强为普通总计数
\[
    \#\{i:w_i(L)\le A\}=h_m+O(1+\log L),
       \qquad L^{-5/4}\le A\le c\,\Xi(L)/L .
\]
确实在下端直接配回 \(w_i(1)\lesssim L^{-1/4}\)，上界由 PA1 给出。再用 T3 覆盖至多 \(O(1+\log L)\) 个倍频窗。这些根都可在全零行读出。特别在 \(L=O(\log(1/\epsilon))\) 时，上端可取一个固定小正数。

### 7.1　一只普通短圆的四个矩

取空间 \((L,Y,Z)\)、时间一，依 [DL28 的对径片定义](../physical-dilation134/README.md)，\(P=BB^*\)，\(B\) 为对径联合律的逐点平方根。\(P\) 的本征值是 \(p_i=e^{-v_i(L)}/Z(1;L)\)。令
\(T_r=\operatorname{tr}(\Pi_{\mathbf0}P^r)\)，\(\Pi_{\mathbf0}\) 为三维平移全零投影。由 T30，在 T2 内有
\[
 \boxed{\quad
 \frac1{2\pi L}\sum_{j=0}^3(-1)^j\binom3j
                   (T_1/T_2)^{j+1}T_{j+1}
       \longrightarrow \int e^{-u}(1-e^{-u})^3d\nu(u)>0 .
 \quad}                                                         \tag{T32}
\]
多测 \(T_5\) 时可把三次、二项系数及求和上端一起换成四次，每份原项均非负。左边只用一只普通短圆的同一概率表，不需要第二种纵长。各矩组合有相消，要求传递到分子和的绝对误差 \(o(L)\)。

确实，置 \(y_i=(T_1/T_2)p_i=e^{-v_i(L)+\delta}\)，其中
\(\delta=\log[Z_{\bf0}(1;L)/Z_{\bf0}(2;L)]=O(L^2/h_m)\) 由 DL7。左边分子为 \(\sum_{\mathbf k_i=0}y_i(1-y_i)^3\)。把每份的 \(\delta\) 移到零，三次、四次总误差均至多
\[
   C\sum_{\bf k_i=0}e^{-v_i(L)}
       (|\delta| v_i(L)^2+|\delta|^3)
         \lesssim L^4/h_m+L^6/h_m^2=o(L).
\]
这里用 T9、DL7 和 [#108 P1](../../2026-12-14/physical-windcheck108/PRESSURE.md) 的 \(h_m\gtrsim \epsilon^{-1}\)。正性用 DL2 的 \(\pi_0\ne0,\ b_0>0\)。DL30 还允许把全部 \(T_r\) 中的投影同时换作同一有限群的平移平均，只要纵阶除以 \(L\) 趋于无穷、两旁观阶都趋于无穷。此时各原热矩和全零热矩之差为 \(o(L)\)，并且上述 \(\delta\) 估计仍成立。

### 7.2　保留和排除的代数对照

* 若仅看两种纵长的等面积差，可以在每层添加 \(\lfloor L\rfloor\) 个 \(v(x)=x/L\) 的全零副本（此例 \(Y=Z=1\)），并在固定盒的基准量上加 \(\lfloor L\rfloor\)。固定盒热和的变化扣基准后为 \(O(1)\)，二阶和变化为 \(O(1/L)\)，DL20 的差逐项为零。但在时间一、纵长 \(L\) 上，额外的四阶差除以 \(L\) 趋于 \(e^{-1}(1-e^{-1})^4\)。若强制该项遵守同一历史的四体积换单位，前移 \(k=\lfloor\log_{16} L\rfloor\) 层后，单位立方的能量为 \(16^k/L\in(1/16,1]\)，二阶和至少 \(\lfloor L\rfloor e^{-1}/256\)，违反 #107 (3)。T24–26 把这种排除扩到事先未知是否按体积变化的根。
* [Z21 后的双向几何列](../physical-zero116/README.md) 给出反方向核查。\(R(v)=\sum_{j\in\mathbb Z}(e^{-16^j v}-\mathbf1_{j<0})\) 绝对收敛，\(R(16v)=R(v)-1\)。各能量 \(16^j xYZ\) 逐份保持等面积，每个倍频窗至多一份。因此 T3 和 T25 的常数上端仍允许这类稀疏项，未构造从有限层开始、热秩非负且满足原历史的全尾反例。

## 8　物理对照和未决范围

采用 [#120 §§9.2–9.4](../physical-group120/README.md)、[#118 C36–C39](../physical-cross118/README.md)、[真紧圆检验](../../2026-12-14/physical-neutral106/CONTROLS.md) 和[固定临界短边](../physical-cold130/README.md) 的模型与限序。下文 \(K\) 指归零热迹，\(X=K(1)^2/K(2)\)，\(1+V/X=K(1)K(3)/K(2)^2\)，其中时间按各自的基准乘倍数。

1. 真紧 \(U(1)\) Wilson 和三份独立副本用 \(B_0\log(1/a_{\rm lat}), B_0>8\)，先固定物理盒再连续化。平坦角使 \(X\to\infty\)。标准盒磁片的 \(v_t=\coth(\pi t/32)\)，\(b=1,3\)，给 \(K(2)/\sqrt{K(1)K(3)}\) 上极限至多 \((2\sqrt{v_1v_3}/(v_1+v_3))^{2b}<1\)，故有界 S1 失败。该判断来自真场的有限分量。
2. 三色 Maxwell 固定 \(g>0\)，保留整数电磁通量，先取时长 \(\rho x\)。写 \({\cal Z}_d(\rho)=\prod_{k\in\mathbb Z^d\setminus\{0\}}(1-e^{-2\pi\rho |k|})^{-6}\)，\(\Theta(s)=\sum_{j\in\mathbb Z}e^{-\pi sj^2}\)。方盒 \(x=Y\to\infty,\ Z\) 固定时，\(K(\rho)\sim(x/(\rho Z))^3{\cal Z}_2(\rho)\)，\(X\to\infty\)，而 \(1+V/X\to(64/27){\cal Z}_2(\rho){\cal Z}_2(3\rho)/{\cal Z}_2(2\rho)^2>1\)。短边通量可给大量全零根，不能套用 T3。改为固定 \(Y,Z\) 单独令 \(x\to\infty\)，则 \(K(\rho)\to{\cal Z}_1(\rho)\prod_{s\in(Y/Z,Z/Y)}[\Theta(\rho g^2s)\Theta(\rho g^{-2}s)]^3\)，两项相同也都计入。此时 \(X\) 有界，单光子 \(xE=2\pi\) 违反 T1 的发散结论，该模型不具备本文的进入条件。若先固定时间再伸长，振子积分给 \(\log X,\log(1+V/X)\) 在两种形状下分别同阶于 \(x^2,x\)，通量只付对数项。四边固定比例放大则 \(K,X\) 不变。
3. 四维共形窗口若固定形状同放大时，归零热迹趋向含真空和正能级的同一张有限正热迹，则 \(X\) 有界，严格对数凸使 \(V/X\) 有正极限。未判定具体理论的相图。
4. 三维最近邻铁磁 Ising 的 \(2s\times R\times R\) 盒固定 \(s\ge6\)，固定 \(0<\beta<\infty\) 含临界值，先令 \(R\to\infty\)。C39 给片间亲和度 \(\alpha_R\le e^{-c_{\beta,s}^2R^2/72}\)，于是 \(X\ge K(1)\ge\alpha_R^{-2/3}\)。该信号在一般正耦合已有，常数没有在 \(s\to\infty\) 上统一。四维解禁闭热临界若固定物理 \(Z=Z_c\)，该边在层单位下趋零，脱离 T6 及固定旁观几何，不能把三维自旋翻转当成本轮的全零平移。

T4–5、T31–32 未覆盖 \(L=\epsilon^{-1/4}\) 等较快增长窗口。没有排除首指数尺度的全零大群、所有稀疏体积支，或非零标记中小于固定隙的离群根。未在原 Wilson 历史验证 S1 或独立证明 T32 左端的相反上端，未给出四维共同正隙。VerifiedCore-P0 等冻结输入保持原状。

## 9　复算

在项目根运行 [check.py](check.py)。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-torus135/check.py
~~~

只用标准库。检查两套轴向几何、等面积导数、长轴递推和误差幂次、二阶差分的弦核、复角和有理原函数、层移整数计数、平衡盒的近零消去、单圆归一矩与物理对照。共通过 14,434 项有限核对，最大归一误差约 \(8.235\times10^{-13}\)。另复跑第 134 轮原脚本，通过 15,287 项。有限核对不证明无穷极限、全纯延拓或原场输入。
