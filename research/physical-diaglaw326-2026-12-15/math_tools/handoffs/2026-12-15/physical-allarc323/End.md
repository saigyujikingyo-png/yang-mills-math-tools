# 本原周期取奇数系数时的端点主项与可变旁观热时的带缝上界

2026-12-31。条件稿。沿 #320 Arc、Sign 和 #319 Spectrum 的同一实表。使用四维各向同性基本表示 \(SU(2)\) Wilson 历史，保留完整 Gauss 迹、真平移和整数重数、整步正核及实际四体积乘同一密度的减法。以下引用的稿件位于 math_tools/handoffs/2026-12-15 中的 physical-subarc320、physical-coldgap319、physical-plateau313、physical-peakrelay277 和 physical-rootmarks308。

## 1　结论及取列

先固定充分大的 \(m\)，沿晚层令 \(T\to\infty\)。记
\[
 a=P(\infty,1,1,1)\to a_*=1/m,\quad b=P(\infty,\infty,1,1),
 \quad \Delta=a-b,\quad
 \tau=Y/T\in[\tau_0,M]\Subset(0,\infty),\quad x=1+v/T,\quad |v|\le V_0 .
\]
\(P\) 用原峰单位。设 \(T\Delta=O(1)\)，取 #319 Spectrum (4)、(12) 的同一子列，使
\[
 T\Delta\to D<\infty,\quad
 0=u_1\le\cdots\le u_J<\infty,\qquad
 E(\tau)=\sum_{j=1}^J e^{-\tau(D+u_j)} .
\]
\(D\) 和有限多重集在选端点之前固定。若仅知有界，以下主项按这样的子列陈述。半时全迹上端使用 #320 Subarc §1 的 \(\log h=aT+O_m(1)\)，实际只需 \(\log(2+h)=O(Y)\)。

如 #320 Arc (7)，令
\[
 E=(x,Y\eta),\quad F=(0,Y),\qquad
 M_t=\begin{pmatrix}1&t\\t&1\end{pmatrix},\qquad E_t=M_t E,\quad F_t=M_t F .
\]
\(E\) 是周期列，\(E(\tau)\) 是上面的函数。取任意互素整数 \(f,n\)，\(f\) 奇，令
\[
 r=f\eta+n>0,\qquad t=-\frac{fx}{Yr},\qquad
 L=Yr(1-t^2),\qquad X=x/r .
\]
取空间列 \(E_t,F_t,e_z\)，\(e_z\) 为末轴单位向量。\(D_y(t)\) 沿旁观轴读热时 \(y>0\)，时间列为 \(G=y e_y\)。\(D'_y(t)\) 将时间列换为 \(W=G+F_t/2\)，每个热时均插入同一次半周期平移。撇号表示插入。

若 \((r-1/2)_+\to0,\ L\to\infty,\ Yt^2\to0\)，则
\[
 \boxed{\begin{aligned}
 D_1(t)-h&=e^{aY}\big(E(\tau)e^{v\tau a_*}+o(1)\big),\\
 |D'_y(t)-h|&\le C(1+Y)^4\exp\{ayY+C Y(r-1/2)_+\}
                =\exp\{ayY+o(Y)\},\qquad 3/4\le y\le1,\\
 0\le D_{1/2}(t)&\le e^{CY}.
 \end{aligned}}                                                   \tag{1}
\]
第二行末式表示上界的阶。任给 \(\epsilon_T\downarrow0,\ R_T\uparrow\infty\)，(1) 对满足
\((r-1/2)_+\le\epsilon_T,\ Yt^2\le\epsilon_T,\ L\ge R_T\)
的全体端点及上述 \(v,\tau,y\) 一致。等价地，可沿每条满足三个极限的移动序列使用。\(f,n,\eta\) 可随层变动。无需给 \(\eta+x/Y\) 的最简分母另设范围。本页只估端点，不据此假设各点之间存在统一的斜轴复盘。

## 2　整换基和两道平移

固定端点后，\(F_t/2\) 在空间商格上与转移对易，平方为恒等。在每个相容有限格上可按 #320 Sign (S3) 写成
\[
 D_y(t)=\sum_i e^{y\xi_i},\qquad
 D'_y(t)=\sum_i \sigma_i e^{y\xi_i},\qquad \sigma_i\in\{-1,1\}.
\]
同一有限组 \(y\) 共用这些指数和符号，实际四体积的减法线性计入 \(\xi_i\)。以下在另一切口分别估计每个 \(y\) 的值。

取整数 \(c,d\) 使 \(cn-df=1\)，设 \(A=cE+dF,\ C=fE+nF\)。由 \(M_t\) 及行列式得
\[
 C_t=(0,L),\qquad A_t=(X,s_0),\qquad
 XL=xY(1-t^2),\qquad F_t=-f A_t+c C_t.
\]
以 \(Z_\ell(u,S;\omega)\) 表示热时 \(u\)、空间 \((S,\ell,1)\) 的普通迹，\(\omega\) 是三根空间轴上的平移周数。记 \(\theta=s_0/L\)，则
\[
 D_y(t)= Z_y(X,L;(\theta,0,0)).
                                                               \tag{2}
\]
对插入迹，在 \(A_t,C_t,W\) 的列基中右乘
\[
 \begin{pmatrix}
 (f+1)/2&0&f\\
 0&1&-c\\
 1&0&2
 \end{pmatrix}.
\]
其行列式为 \(f+1-f=1\)，负奇数 \(f\) 也适用。三列变成
\[
 B=W+\tfrac{f+1}{2} A_t=G+\tfrac12 A_t+\tfrac c2 C_t,\qquad
 C_t,\qquad 2W+f A_t-c C_t=2G .
\]
末轴 \(e_z\) 保持。第一列的普通时间分量为 \(X/2\)，另两分量是 \((s_0+cL)/2,y\)。故
\[
 D'_y(t)=Z_{2y}\!\left(X/2,L;\big((\theta+c)/2,1/2,0\big)\right),
 \qquad (X/2)L(2y)=XLy .                                      \tag{3}
\]
特别是变动 \(y\) 时空间边也变为 \(2y\)，该轴上的缝始终是半周。把 \((c,d)\) 改为 \((c,d)+j(f,n)\)，(2) 的周数增加 \(j\)，(3) 的首周数增加 \(j(1+f)/2\)，均为整数。所有读法保留同一商格和减法。

先在每个有限物理菜单固定有理数据、公分母、偶步和所需的同奇偶层，保留两步与半面正核，沿原提取加细、扩盒，之后才升物理层。整换基本身在相容有限格成立。实参数的端点可直接按 (2)–(3) 的普通实表读。为核对相容逼近，固定 \(f,n,c,d\)，以 \(X,L,\theta\) 为局部参数，反解为
\[
 Y=L(c-f\theta),\quad t=-fX/Y,\quad r=L/[Y(1-t^2)],\quad
 x=rX,\quad \eta=(r-n)/f .
\]
故有理参数仍给有理端点。可先固定有理周数 \(\theta\)，逐轴由有理长度补全实长度，空间轴用 #308 Transfer (1)–(4) 的单行实径连续性，热时用稍短时长的绝对可和性。最后在固定矩形上用同样的绝对可和性补实周数。边界处先略放宽固定紧段。各层可取任意精度，估计不含平移分母。

## 3　无插入迹的主项

有 \(X\ge2-o(1)\)，且
\[
 P_0=XL,\qquad P_0/T=\tau x(1-t^2)=\tau+o(1).
\]
故两边最终至少 \(3/2\)，均至多 \(C T\)。对旁观边均为一的矩形，记
\[
 H(z,S)=e^{-bzS}(Z_1(z,S;0)-h),\quad
 B_0(z,S)=e^{-bzS}\sum_{k_i(S)\ne0} e^{z\mu_i(S)} .
\]
这里 \(k_i(S)\) 为 \(S\) 向真整数。由 #319 Spectrum (16)，在 \(3/2\le S\le C T,\ z\ge3/2\) 有
\[
 B_0(z,S)\le C'e^{-c'z},\qquad
 \sup_{z\ge3/2} B_0(z,S)=o(1)\quad(S\to\infty).
\]
因此 (2) 在 \(y=1\) 去缝的 \(e^{-bP_0}\) 归一误差至多 \(2B_0(X,L)=o(1)\)。此处特意用 \(L\to\infty\)，不需 \(X\to\infty\)。

复述 Spectrum §5 的面积比较，以便核对 \(P_0\) 的变动。将 \((X,L)\) 排成 \(u\le w\)，无缝 \(H\) 对称。若 \(u\ge4\)，热时 \(w\)、空间边 \(u\) 的半缝列为 \((w,u/2),(0,u)\)。取第一列与两倍第一列减第二列，再换轴，得到热时 \(u/2\)、空间边 \(2w\) 的半缝。于是
\[
 |H(w,u)-H(u/2,2w)|\le 2B_0(w,u)+2B_0(u/2,2w).
\]
反复二分，乘积恒为 \(P_0\)，两边始终在 \([3/2,C T]\)。对固定 \(K>4\)，短边 \(u>K\) 的各步误差按二的幂求和至多 \(C e^{-cK}\)。余下至多 \(O(1+\log K)\) 步，\(w\ge\sqrt{P_0}\to\infty\)，第一项按热时上界、第二项按空间边发散各为 \(o(1)\)。先升物理层再送 \(K\to\infty\)。

最终短边 \(U\in[3/2,4]\)，长边 \(P_0/U\) 与 \(T\) 的比值在正紧段。以 \(U\) 为热时，在 #319 Spectrum (4) 中取 \(x_0=1,\ R=T\)，用其移动紧段结论得
\[
 H(X,L)=\sum_{j=1}^J e^{-(P_0/T)u_j}+o(1)
       =\sum_{j=1}^J e^{-\tau u_j}+o(1).
\]
这一步允许 \(\tau<1\)。最后
\[
 bP_0-aY=-\tau T\Delta+bv\tau-bxYt^2
           =-\tau D+a_*v\tau+o(1).
\]
结合去缝误差，得到 (1) 第一行。全过程只在普通迹扣除同一标量 \(h\) 后比较。

## 4　带缝矩形的可变宽度

以下给出 #320 Arc §1 所用二差法在可变宽度下的估计。设
\[
 U=X/2,\qquad \ell=2y\in[3/2,2],\qquad
 \sigma=\min(1,U)\ge1/2 .
\]
只知 \(U\ge1-o(1)\)，故须允许短边低于一的量大于 \(O(1/Y)\)。对所有 \(w\ge\sigma\)，由逐轴单调和紧段 Lipschitz 性，
\[
 P(\infty,w,\ell,1)\le P(\infty,\sigma,1,1)
 \le a+C(1-\sigma)=:\alpha .
\]
所需 Lipschitz 性也由 #277 A277.2 直接得到。函数 \(sP(\infty,s,1,1)\) 是长热时 \(R\) 下 \(R^{-1}\log Z_1(R,s;0)\) 的逐层 \(R\to\infty\) 极限。换轴后这些函数对 \(s\) 凸，极限在稍宽紧段有一致界，故在 \([1/2,1]\) 一致 Lipschitz。晚层 \(\alpha\) 有固定正下端和固定上端。

先证对 \(z,w\ge\sigma\) 一致有
\[
 |Z_\ell(z,w;0)-h|\le C e^{\alpha\ell zw}.                      \tag{4}
\]
将较长者记为 \(z\)。若 \(z>4\)，置 \(s=z/4\)，
\(F_j=Z_\ell(js,w;0)\)，\(H_j=e^{-\alpha\ell jsw}|F_j-h|\)，
\(\rho=e^{-\alpha\ell sw}\)。沿 \(z\) 读的首指数至多 \(\alpha\ell w\)。
按 #313 Cold §2，正二差逐根给
\[
 0\le F_4-2F_3+F_2\le \rho^{-1}(F_3-2F_2+F_1).
\]
两边常数项相消，故
\[
 H_4\le H_3+2\rho H_2+\rho^2H_1+2\rho H_3+\rho^2H_2
      \le(1+6\rho)\max_{1\le j\le3}H_j .
\]
只对无缝迹换轴和递推。新两边仍至少 \(\sigma\)，面积至多原来的 \(3/4\)。沿任一路径从末端反数，面积从至少 \(1/4\) 起按至少 \(4/3\) 增长，所以 \(\sum\rho\) 一致有界。终点两边至多四，#277 A277.2 给一致界，证得 (4)。

现固定空间 \((L,\ell,1)\)，令 \(N=\lceil Y\rceil,\ \delta=U/(2N)\)。在热时 \(U,U+\delta,U+2\delta\) 用同一 \(\sigma,\alpha,\ell\) 的 (4)。有 \(2\delta\ell L=\ell UL/N=O(1)\)。由 #313 Odd (O1) 取奇数 \(2N+1\) 及乘子一，三轴非零真整数的并满足
\[
 \sum_{\mathbf k_i\ne0}e^{U\mu_i}
 \le C(2N+1)^4\big[Z_\ell(U,L;0)-2Z_\ell(U+\delta,L;0)
                          +Z_\ell(U+2\delta,L;0)\big]
 \le C(1+Y)^4e^{\alpha\ell UL}.
\]
同层三个读数的 \(h\) 精确消去。任意真平移造成的误差至多为此非零权的两倍，包含 (3) 的两道缝。由
\[
 1-\sigma=(1-X/2)_+\le 2(r-1/2)_++|x-1|,\qquad
 \ell UL=yxY(1-t^2)\le yY+O(1)
\]
即得 (1) 第二行。此处只求次指数损失，无需 \(\Delta Y\) 有正下端。

对 (2) 的 \(y=1/2\)，用 \(\ell=1/2,\ \sigma=1\)，取固定正常数
\(\alpha\ge P(\infty,1,1/2,1)\)，由紧盒首指数上端可对各层同取。(4) 的证明逐字适用。沿旁观热时的正性及换轴后的酉平移给
\[
 0\le D_{1/2}(t)\le Z_{1/2}(X,L;0)
           \le h+C e^{\alpha XL/2}\le e^{CY}.
\]
仅此处使用平台的对数上界。前两行不以未扣平台全迹支付平移误差。

## 5　复算范围

在本目录运行 python3 -IB endcheck.py。标准库有理数检查 1,140 个端点，其中 304 个满足 \(X/2<1\)。另核 4,560 组换基和实际体积、3,420 组热时步长、836 步半缝二分与 700 组正二差递推。有限检查只核代数和取样，未验证渐近谱输入、原格条件或质量隙。
