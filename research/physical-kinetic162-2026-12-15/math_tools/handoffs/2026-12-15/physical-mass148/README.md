# 第 148 轮　六个时长的有效根数与每个大原子自己的有序热根

2026-12-16。沿 [AT14](../physical-atoms147/README.md) 的普通小首根列。以下各结论是对同一真实历史的必要条件。

* **新计数尺度。** 在截面 \((2,B,B)\) 只读一次普通热迹的六个时长，按 MA13 得 \(\mathcal N\in[c n,h]\)。[AT59、AT62–64、AT30–31](../physical-atoms147/README.md) 中，近号数、漏号率、真实窄窗及相邻层数都可用 \(\mathcal N\) 代替 \(n\)。若 \(\sqrt n\,p\to0\)，则 **\(\mathcal N/n\to\infty\)**。特别在两向无限压强决定 \(N_m\)、三向无限压强收得更快的分支上，这使原来的近号数和维数下端都多出一个发散因子。没有要求 \(\mathcal N\) 再满足 AT14 的压强上端。
* **逐原子比较。** 若一份小盒事件的普通质量为 \(O(n/h)\)，相隔 4 读两次的异号率为 \(o(n/h)\)，其在长圆上的极限热根律有固定总质量，一阶矩为零。在所有 \(1\le\tau<t<t'\) 上，**这一个事件内部**的同分位数满足 MA31 的双向比较。取 \(n=h\) 即适用于 [PO16](../physical-poles146/README.md) 的每个大原子。不同原子在总表上可恰好互相抵消的跨隙移重，已被单独排除。§9 给严格区分两种比较的正测度例。
* **逐原子分解三维质量谱。** 若原报告盒收缩，保留 [D36–42](../../2026-12-14/physical-double109/THREE.md) 所用的原轴、斜轴及标记，则 MA44 把普通的质量平方测度按局部原子非负分解。每个活跃原子满足 \(-t c'_b(t)>4c_b(t)\)。MA58 给可在有限多个温度上比较的判据。MA59 在质量平方上恢复权为 \(j^{-6}\) 的所有重复项，特别排除有界的活跃质量支撑。
* **整数覆盖。** 在同一个原子内，短轴能量测度减去所有重复覆盖的贡献后仍为非负测度，精确式见 MA36–37。§10 再给每个活跃原子在所有充分高的固定宽度能窗上的下端，以及曲率变换在零点的导数奇性。
* **范围。** §2–4 不要求动量以外的标记。§5–8 使用真实局部插入。未排除全部大原子、小首根列或正峰，未证明质量隙。本文与 [PK](../physical-packet147/README.md) 的共同点是保留真实两处读法，未借用其公共随机量上端。

## 1　输入、限序与记号

采用 [PO §1、§5.8 第一步](../physical-poles146/README.md)、[AT §1、§4、§11](../physical-atoms147/README.md) 的全部普通输入。即四维基本表示 \(SU(2)\) 各向同性单面 Wilson 历史、[原相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)、[普通 S1 全尾](../physical-spectra116/RECORDS.md)、反设无严格有限初值、[Z1](../physical-zero116/README.md) 所列高热秩小首根段及非退化的 [W17](../../2026-12-14/physical-winding108/SIX.md) 输入。完整 Gauss 空间、正实转移、真实格平移、重数和四体积共同减法均保留。第 \(m\) 层以 \(u_m\) 作单位，四边 16 的原律记 \(P_0\)，\(h=h_m=X_m+O(1)\)，\(X_m\to\infty\)，\(L=\log X_m\)。取

\[
\begin{gathered}
 p=\mathcal P_m(\infty,\infty,\infty,1),\quad
 q=\mathcal P_m(\infty,\infty,1,1),\quad b=\mathcal P_m(\infty,1,1,1)=o(1),\\
 1\ll n\le h,\qquad \sqrt n\,p=O(1),\qquad
 \sqrt n\,q^3=O(\log n),\\
 B=2^{\lfloor\log_2 n^{1/6}\rfloor},\qquad
 \alpha_m=\sqrt n/B^3\longrightarrow\alpha_*\in[1,8],\qquad
 Q=qB=O((\log n)^{1/3}).
\end{gathered}                                                     \tag{MA1}
\]

\(n\) 可为实数，允许 \(n/h\to0\)。每个有限物理前缀先固定层、实周期、整步可实现的分母、切口、读法所需精度和幂次数，沿同一历史加细并扩外盒，最后取物理层列。有严格余量处取相容近步。共同实形状、离散谱及标记按 [#107 (3)–(6)](../../2026-12-14/physical-mark107/README.md) 取相容聚点。局部读法可随原格改变，同一格上每次换轴与伸缩均保留原边和那一份函数。只在实际格步上用核的逐点正性。可数族按有限前缀对角取。下文总迹和局部积分在物理层极限前均按此顺序理解。

短边记作 \(t>1\)，另三边 \(u,v,w\) 沿 \(x,y,z\)。在任一空间截面 \(\Sigma\) 置
\[
 a(\Sigma)=\operatorname{vol}(\Sigma)\mathcal P_m(\infty,\Sigma),\quad
 \lambda_i(\Sigma)=a(\Sigma)-w_i(\Sigma),\quad \min_i w_i=0,\quad
 W_u=e^{u\Lambda},\quad
 Z(u,v,w;t)=\operatorname{Tr} W_u\quad(\Sigma=(t,v,w)).
\]
\(H_f(u,v,w;t)=Z E f\) 为同一圆的未归一积分，事件下标代表指示函数。\(U_f(R)=H_f(R,R,R;t)\)，省去下标时读法为一。定义
\[
 D_f(R)=\frac{U_f(2R)-9U_f(R)+8U_f(R/2)}{N_0 R^6},
 \quad N_0=441/8,\qquad
 d_2(z)=e^{64z}-9e^{8z}+8e^z .
\]
\(d_2\ge0\)，\(d_2(z)/z^2\) 是 \([1,64]\) 上正测度的 Laplace 变换，零点值 \(1764\)。沿每个所需的共同提取记
\[
 d_m(t)=\sqrt n\,t\mathcal P_m(\infty,\infty,\infty,t)
          \longrightarrow d(t),\qquad 1\le t<\infty .
                                                                    \tag{MA2}
\]
在 \(t>1\) 用凸性及 \(d_m(t)\le t\sqrt n\,p\) 作内紧段一致提取，另取 \(d(1)\)。这里不需要全尾 \(d(t)\le Kt^{-3}\)。所用普通曲率 \(C(t)\) 由 PO5 给出，\(0<C(t)\lesssim t^{-6}\)。每次扣基准都用 **\(h\)**。

## 2　不归一总根数，先取热迹的二阶导

### 2.1　将增长界延至任意固定倍数

先记一项后面要反复用的估计。在 \(1\le R\le K B\) 的二进档，\(K\) 任意固定，且 \(u,v,w\asymp R\)，有
\[
 |Z(u,v,w;t)-h|\le C R^6,\qquad
 \sup_{|f|\le1}|U_f(R)-h E_0 f|\le C R^6.                        \tag{MA3}
\]
第二式的读法局限于宽 \(<1/2\) 的固定盒。常数可依固定的可比范围、\(t,K\)。短边在内部紧段时也可先在外侧固定节点取界，再用沿短边的凸性与外割线。

给出扩档的细节。[PO §5.8 第一步](../physical-poles146/README.md) 已给 \(R\le c_* n^{1/6}\) 的立方界、PO5 两端和 PO12 的绝对和控制。对外面还差的有限档 \(R_j=2^j B\)，若 \(Q\) 有界，在同一截面 \((t,R_j,R_j)\) 用 PO7、PO10，\(R_j a(t,R_j,R_j)\le C_{j,t}\)。若 \(Q\to\infty\)，用 [P13–16](../physical-pressure115/README.md) 在当前与下一档同取一副 \((t,S_j,S_j)\)，其中 \(S_j=m_j B\)，\(m_j\) 取二进幂，\(m_j^2\asymp c Q\,8^{j/2}\)。对给定有限档取 \(c>0\) 充分小。时间取各立方体积除以 \(S_j^2\)，P12 交替减半的总误差为 \(n^{3/8+1/16+o(1)}=o(n)\)，P16 给 \((\sqrt n/S_j^2)a(t,S_j,S_j)\le C_{j,t}\)。两支上，二阶差在同空间的近似非负，且
\[
 \frac{d_2(8z)}{(8z)^2}\le e^{448z_+}\frac{d_2(z)}{z^2}.
\]
因此 \(D(R_{j+1})\le C_{j,t}D(R_j)+o(1)\)，负部为 \(o(1)\)。由较小档开始，有限次递推
\(U(2R)-U(R)=8[U(R)-U(R/2)]+N_0R^6D(R)\)
即得扩档。逐档的常数均允许依 \(K\)。

对一般长宽比，先在网点 \((8^iR,8^jR,8^kR)\) 以有限次 PO7 换到边长 \(2^{i+j+k}R\) 的立方。所需网点只取固定有限个，三边在每步均与 \(R\) 固定可比。由 PO3–4，误差为
\(O(R^{9/4}\exp C[pR^3+qR+b/R])=O(R^{5/2})\)
于大 \(R\)。此处 \(R\le B^{3/4}\) 时指数有界，其余档指数为 \(o(\log R)\)。对 \(Z-h\) 沿各轴逐一用两节点凸插值取上界，再由一侧多一节点的外割线取下界。固定小形状用 CP2。由此得 MA3 第一式。带插入的一式沿 PO10–11 扩档即可。确实带宽取 \(\Delta=1\)，积分核 \(|K_f|\le W_\Delta\) 逐点，故 \(|(K_f)_{ii}|\le e^{\Delta a}\)。负根上
\(e^{-\Delta\lambda}d_2(R\lambda)\le64 d_2(R\lambda/8)\)
于 \(7R/8\ge\Delta\)，正根直接去掉前因子。普通二阶差上端控制了 \(D_f\)，同一递推从 CP5 的固定起点给第二式。

### 2.2　曲率测度

令 \(\ell=\sqrt n/B^2=\alpha_m B\)，\(x_i=\ell\lambda_i(t,B,B)\)。考察
\[
 A_m(s,t)=\frac{Z(s\ell,B,B;t)-h}{n},\qquad
 \rho_{m,t}=\frac1n\sum_i x_i^2\delta_{x_i},\qquad s>0 .           \tag{MA4}
\]
在实正紧段，MA3 给 \(A_m\) 的双侧界。用
\(\delta^2 x^2\le e^{\delta x}-2+e^{-\delta x}\)
和 \(s\pm\delta\) 节点，得 \(\int e^{sx}d\rho_{m,t}\le C_s\)。再用 \(s/2,2s\) 去两尾，故可共同提取
\[
 A_m\to A,\qquad \rho_{m,t}\longrightarrow\rho_t\ \text{局部弱},\qquad
 \partial_s^2 A(s,t)=\int e^{s x}\,d\rho_t(x).                     \tag{MA5}
\]
例如先由凸性提取局部一致极限，再按分布求导。极限的指数积分在任一内点有限，因而二阶导是通常导数。没有将 \(n^{-1}\sum_i\delta_{x_i}\) 当作有界测度。

若 \(F\) 是局部事件，并且沿 \(x\) 切开的核 \(K_F\) 正半定，取
\[
 \rho_{F,m,t}=\frac1n\sum_i (K_F)_{ii}\,x_i^2\delta_{x_i}
                      \ \longrightarrow\ \rho_{F,t}.
\]
固定带宽 \(\Delta\) 大于支撑宽度，\(0\le(K_F)_{ii}\le e^{\Delta a}=1+o(1)\)，故 \(0\le\rho_{F,t}\le\rho_t\)。用 \(s_{j,m}=8^j/\alpha_m\to s_j\)，有
\[
 \lim_m D_F(2R_j)=\int k(s_j x)\,d\rho_{F,t}(x),
 \qquad k(z)=\frac{d_2(z)}{3528 z^2},\quad k(0)=\tfrac12 .         \tag{MA6}
\]
普通读法用 \(\rho_t\)。事实上将三只立方用 PO7 送到同截面 \((t,B,B)\)，时长依次为 \(8^j B(1,8,64)\)，误差 \(o_j(n)\)。分母为 \(3528 n s_{j,m}^2\)。带插入时多出 \(e^{-\Delta x_i/\ell}\)，由内点两侧的指数矩去尾后可去掉。该步骤不需要 \(h/n\) 有界。

当 \(j\le0\)，由立方增长界和固定 \(j\) 后取层限，\(|A(s_j,t)|\le C s_j^2\)，常数独立于 \(j\)。在相邻节点间再用凸性和外割线，得 \(A(0+,t)=\partial_s A(0+,t)=0\)。MA6 送 \(j\to-\infty\)，负半轴用单调收敛，正半轴由某个固定内点支配。PO5 的移动端给出
\[
 \boxed{\quad
 \rho_t(\mathbb R)=2C(t),\qquad
 A(s,t)=\int \frac{e^{s x}-1-s x}{x^2}\,d\rho_t(x).
 \quad}                                                          \tag{MA7}
\]
零点的被积函数取 \(s^2/2\)。即使只知缩小规模 \(n\) 的压强上端，也保住了全部二阶质量。

## 3　宽截面上只需先比较大时长

### 3.1　一处、两处和普通迹用同一个宽截面

固定 \(M\ge2\)，取二进幂 \(m_0\) 使
\[
 \tfrac14 M^2\max(1,Q)<m_0^2\le M^2\max(1,Q),\qquad
 S=m_0 B,\qquad \ell_S=\sqrt n/S^2,\quad
 x_i^S=\ell_S\lambda_i(t,S,S).
\]
令 \(W_*=S^2\mathcal P_m(\infty,\infty,S,S)\)。[P17、P23](../physical-pressure115/README.md) 的代数给
\[
 x_i^S\le d_m(t)+O_t(M^{-2})+o(1),\qquad
 0\le\ell_S W_*\le\ell_S(p+q)=O(M^{-2})+o(1).
                                                                    \tag{MA8}
\]
第一式只需 \(t\ge1\)，且 \(a(t,S,S)=o(1)\) 于固定 \(M,t\)。令 \(1\le\tau<t\)，记
\[
 \beta_m(t)=\ell_S[a(\tau,S,S)+(t-\tau)W_*],\qquad
 d_m(\tau)\le\beta_m(t)\le d_m(\tau)+O_{t,\tau}(M^{-2})+o(1).
                                                                    \tag{MA9}
\]
下界用逐轴压强单调。\(a(t,S,S)-tW_*\) 非增，见 [R1](../../2026-12-12/physical-thermal85/ROOTS.md)。

对充分大的固定 \(s>s_0(M,t)\)，有
\[
 H_f(s\ell_S,S,S;t)=H_f(s\ell,B,B;t)+o(n).                        \tag{MA10}
\]
这里允许普通读法、固定宽小盒读法，也允许两只小盒沿 \(x\) 相隔 \(s\ell_S/2\) 的**同一份联合读法**，右边保留这个实际间距。均要求 \(|f|\le1\)。

验证两处的费用。按 [P12](../physical-pressure115/README.md)、[PO7](../physical-poles146/README.md) 交替作 \((u,v,w)\mapsto(2u,v/2,w)\) 及交换 \(v,w\) 的步骤。两图都能容下这份联合读法。第一份缝沿 \(x\) 留下至少 \(u/3\) 的自由弧，另一段积分核由相应自由核逐点支配。按 PO3–4 去缝，代价至多
\[
 C(R^2/u)^{9/4}\exp C[pR^3+qR^2/u+b/u],\qquad v,w\asymp R,\quad u\le C_0 R .
\]
第二份缝沿 \(y\) 的时间 \(v/2\) 只占去固定宽，留至少 \(v/3\)。若 \(2u<v/2\)，按 P12 第二步，以 \(u\) 为短端将 \(2u\) 的有标记归零根配到 \(v\)，下端为
\(u w_i(v)/(v-u)-C(R/u)(q+b/R^2)\)。
故可在 \((t,v,w)\) 用时间至少 \(u/3\) 的 PO4，补上原首指数及短端费用仍为同一上端。三边可比时直接用 PO4。这里的谱标记为完整的真实非零动量，所用原格消混叠同 [L5–8](../physical-long120/README.md)。

当 \(u\le R\)，可比常数固定，\(pS^3=O_M(1+Q^{3/2})\)，\(qS^2/(s\ell_S)=O_M((1+Q^3)/s)\)。选 \(s_0\) 使费用中的后一项连同常数至多 \((\log n)/16+O_M(1)\)。多项式因子至多 \(n^{3/8+o(1)}\)。当 \(u>R\)，余下步数由 \(s\) 控制，三边均与 \(B\) 固定可比，指数为 \(O_{s,M,t}(1+Q)=o(\log n)\)。共 \(O_M(1+\log(2+Q))\) 步，得 MA10。小 \(s\) 不直接作此断言。

### 3.2　三向无限压强缩得更快时，二阶质量只能留在零点

将 MA4 中的 \(B,\ell\) 换成 \(S,\ell_S\) 记作 \(A^S_m,\rho^S_{m,t}\)。MA10 在任一充分大的开区间给 \(A^S_m\to A\)，依 MA5 的二差与去尾论证得
\[
 \rho^S_{m,t}\longrightarrow\rho_t\quad\text{局部弱},\qquad
                  \operatorname{supp}\rho_t\subset(-\infty,d(t)] .\tag{MA11}
\]
确实任一聚点与 \(\rho_t\) 的双侧 Laplace 变换在该开区间相等。用区间内一点的指数加权变成有限测度，用解析延拓和 Fourier 唯一性即得相等。支撑结论再用 MA8 送 \(M\to\infty\)。

若 \(\sqrt n\,p\to0\)，则 \(d(t)=0\) 于所有 \(t\ge1\)。固定 \(t'>t>1\)，在 **同一个** \(S\) 上用 [P17](../physical-pressure115/README.md) 对普通根排序比较。取 \(\tau=1,\ r=(t'-1)/(t-1)\)，\(y_i^S=\ell_S\lambda_i(t',S,S)\)，有
\[
 r^{-1}(\beta_m(t)-x_i^S)\le\beta_m(t')-y_i^S
                 \le r(\beta_m(t)-x_i^S).
\]
任给 \(0<\varepsilon<H\)，先取 \(M\) 足够大。对 \(x_i^S\in(-H,-\varepsilon)\)，其伙伴留在某个固定负紧区间内，且 \(|y_i^S|\ge |x_i^S|/(2r)\)。保留重数，乘平方，除以 \(n\)，左端用开区间，右端用闭紧区间，得到
\[
 \rho_t((-H,-\varepsilon))\le 4r^2\,2C(t') .
\]
送 \(t'\to\infty\)，上端为零。结合 MA7、MA11 即
\[
 \boxed{\quad \sqrt n\,p\to0\quad\Longrightarrow\quad
       \rho_t=2C(t)\delta_0,\qquad A(s,t)=s^2 C(t).\quad}          \tag{MA12}
\]
在 MA1 下 \(h/n\) 可能发散，零点可以留下二阶质量。若在此处套用总数已归一的 P22，会错误地排除这个可能性。

## 4　六个普通时长给出更大的近号组

### 4.1　量的定义和最小增长速度

本节固定 \(t=2\)。写 \(Z_j=Z(jB,B,B;2)\)，\(z_i=B\lambda_i(2,B,B)=x_i/\alpha_m\)。只读 \(j=1,8,15,64,71,127\)，作
\[
\begin{aligned}
 S_1&=Z_{64}-9Z_8+8Z_1=\sum_i d_2(z_i),\\
 S_2&=Z_{127}-18Z_{71}+16Z_{64}+81Z_{15}-144Z_8+64 Z_1
       =\sum_i e^{-z_i} d_2(z_i)^2,\\
 \mathcal N&=\min\{h,S_1^2/S_2\}.
\end{aligned}                                                      \tag{MA13}
\]
以后只取 \(S_1>0\) 的晚层，此时 \(S_2>0\)。MA5、MA7 给
\[
 \frac{S_1}{n}\to\int\frac{d_2(x/\alpha_*)}{x^2}\,d\rho_2(x)>0,
 \qquad
 \frac{S_2}{n}\to\int\frac{e^{-x/\alpha_*}d_2(x/\alpha_*)^2}{x^2}\,
                     d\rho_2(x)<\infty .
\]
第一被积函数在零点取 \(1764/\alpha_*^2\)，第二个取零。负半轴尾部仍有小正时长支配。正半轴取长于 \(127/\alpha_*\) 的时长。所有共同提取上第一项严格正，反例子列再提取即有 \(S_1\asymp n,\ S_2=O(n)\)。由 Cauchy，
\(S_1^2/S_2\le Z_1=h+O(n)\)。因此
\[
 \boxed{\quad
      c n\le\mathcal N\le h,\qquad
      \sqrt n\,p\to0\ \Longrightarrow\
         S_2/n\to0,\quad h/n\to\infty,\quad \mathcal N/n\to\infty .
 \quad}                                                          \tag{MA14}
\]
对固定聚点，\(S_2/n\to0\) 当且仅当 \(\rho_2\) 全在零点。没有断言这个条件反推 \(d(1)=0\)。

### 4.2　普通质量为 \(o(\mathcal N/h)\) 的事件不贡献局部曲率

用 [AT §4.1](../physical-atoms147/README.md) 的 \(4^4\) 票小布局，令
\[
 \mathscr D(f)=D_f(2B),\qquad \Omega=|\mathscr D|/\|\mathscr D\|_1 .
\]
与 AT §4.1 相比，这次固定使用 \(B\) 本档。在每个相容有限格上取该局部全变差律。由 MA3、MA6 及 MA13，
\(0<c\le\mathscr D(1)\le\|\mathscr D\|_1\le C\)。
断言对每个随格、随层的局部事件 \(E\)，有
\[
       \boxed{\qquad hP_0(E)=o(\mathcal N)\quad\Longrightarrow\quad
                            \Omega(E)=o(1).\qquad}                 \tag{MA15}
\]

证明。对 \(|f|\le\mathbf1_E\) 取固定宽 \(\Delta=1\)，\(\kappa_i=(K_f)_{ii}\)。核的逐点支配
\(|K_f|\le K_E\le W_\Delta\)
给 [PO19j](../physical-poles146/README.md) 的平方估计
\[
 \sum_i|\kappa_i|^2 e^{(u-2\Delta)\lambda_i}
 \le\|W_{(u-2\Delta)/4} K_f W_{(u-2\Delta)/4}\|_{\rm HS}^2
 \le H_E(u,B,B;2),\qquad u>2\Delta.
\]
右端是把同一夹核与 \(K_E,W_\Delta\) 两份夹核的逐点乘积作比较。PO10、Cauchy 给
\[
 |\mathscr D(f)|
 \le \frac{C}{n}
       \sqrt{H_E(u,B,B;2)\sum_i e^{-u\lambda_i}d_2(z_i)^2}
       +o(1).                                                     \tag{MA16}
\]
若 \(\mathcal N/n\to\infty\)，取 \(u=B\) 得
\[
       \Omega(E)\le C\sqrt{\frac{hP_0(E)+C n}{\mathcal N}}+o(1).
\]
若 \(\mathcal N/n\) 有界，取 \(u=8^{-l}B\)，先固定 \(l\ge1\)。对 \(0\le a\le1\)，
\(e^{-a z}d_2(z)^2\le C[d_2(z/8)+d_2(8z)]\)
由分正负半轴和零点阶数得出，故根和至多 \(C n\)，常数独立于 \(l\)。PO7 和 MA3 比到 \(2^{-l}B\) 立方，得
\(H_E(u,B,B;2)\le hP_0(E)+C\,2^{-6l}n+o_l(n)\)。
先取所有允许 \(f\) 的上确界，再取层限，最后送 \(l\to\infty\)。任一子列均可归入上述两支之一，再提取即可得 MA15。

### 4.3　接到 AT 的位置

还须核对 W 的障碍从较小档传到本档。设同一布局上满足 [W2](../physical-visible145/README.md) 的报告在 \(\Omega\) 下以 \(1-o(1)\) 全报同一个字母，而每个共同字母质量均为 \(o(1)\)。用 W10 删去至多缓增个字母，剩下共同事件之并记 \(E\)，仍有 \(\Omega(E)=1-o(1)\)。W4 给 \(K_E\succeq0\)。按 [PO §5.2](../physical-poles146/README.md) 的固定网格比较，
\[
  \limsup_m|D_E(2R_0)|\le C R_0^{-7/2}
\]
于每个充分大的固定二幂 \(R_0\)。再用 PO12 从 \(R_0\) 望远镜求和至 \(R_j\)，取层限、\(j\to-\infty\)、\(R_0\to\infty\)。由 MA6 得 \(\rho_{E,2}(\mathbb R)=0\)。因此在 **\(j=0\)** 上也有 \(\mathscr D(\mathbf1_E)\to0\)。这与 \(\mathscr D(\mathbf1_E)=\mathscr D(1)+o(1)\) 矛盾。

由此，AT §4.1 的两个输出，即 AT16 和 W 的障碍，均已对 \(\mathcal N\) 成立。其余调用逐项如下。

1. AT §4.2 的外树将 \(o(\mathcal N/h)\) 超限率压回 \(O(1/h)\)，叶项为 \(O_a(\mathcal N^{-2})o(\mathcal N/h)\)。停止线取 \(2\log\mathcal N\)，总深度费用 \(o(\log\mathcal N)\)。根与参考叶用 MA15 在 \(\Omega\) 下比较。无须扩大原来的长立方。
2. [B11–17](../physical-bands140/README.md)、[V2](../physical-visible144/README.md)、AT §§5–6、§15 只在普通圆读号和估计行。两段分界用 \(\mathcal N\) 与 \(h^{\epsilon_0}\)，多轮估计按 \(\log(2+\mathcal N)\) 计费。AT60 的两项 \(o(\mathcal N/h)\) 经 MA15 及第一步矛盾。于是对任意固定 \(\gamma>0,\ 0<\delta<2\gamma\)，在边长至多 \(h^{-\gamma}\) 的整原边盒上有真实 B11 号集 \(I\)，
   \[
    \boxed{\quad
    \#I\ge c\mathcal N,\qquad
    \max_{i,j\in I}{\rm TV}(\sigma_i,\sigma_j)
       \le C_{\gamma,\delta}
        \left[\frac{\log^2(2+\mathcal N)}{\mathcal N}
                         +h^{-2\gamma+\delta}\right].
    \quad}                                                        \tag{MA17}
   \]
   AT62 的母盒和同角子盒可按同样的慢档选择。先固定 \(\mathcal N\) 再选 AT41 的另一枚号亦可。
3. AT §7 对预选窄带号 \(U\) 只须把 \(I\) 裁成 \(\asymp\mathcal N\) 个。AT30 给长度 \(c\mathcal N\) 的名单仍须漏掉 \(\gtrsim\mathcal N/h\)，且真号后验 \(\le C/\mathcal N\) 的概率也有同一下端。故在这个盒上
   \[
       H(U\mid\mathcal Y)\gtrsim\mathcal N\log\mathcal N/h .         \tag{MA18}
   \]
   若 \(Y_k\) 装在盒内，由 \(H(U)\le L+O(1/h)\)，当 \(\sqrt n\,p\to0\) 有
   \(h(L-F_k)/(n\log n)\to\infty\)。
4. AT §8 的固定形状谱二差、核平方上端和中心平均只对裁下的号数计费。AT31 在完整 Gauss 空间给
   \[
   \mathcal V\subset
   \Pi E_{\rm tr}\mathbf1_{\{|\lambda|\le C/\sqrt{\mathcal N}\}}
        \mathcal H,\qquad
          \dim\mathcal V\gtrsim\mathcal N .                        \tag{MA19}
   \]
   这里 \(\Pi,E_{\rm tr}\) 是三位平坦中心与真实格平移平均。AT31 的输出误差式、AT62 的共同母盒照用 \(\mathcal N\)，输入的归零能量上端仍须加原来的 \(A_+\)。AT §16 的 \(D=o(\mathcal N)\) 层、四法向、同一批实际格边按 AT63–64 使用 \(\mathcal N\)。有限字典数 \(M_1\le h^{B_1}\) 的费用为
   \(h^{-2\gamma+\delta}+[D+\log^2(2+\mathcal N M_1)]/\mathcal N\)，盒宽条件仍为 \(2^{-D_-}h^{-\gamma}\)。全 TV 版本仍用 \(\mathcal N/(\log h)^2\to\infty\)。

因而，若在 \(n=N_m=\min\{h,p^{-2},q^{-6}\log^2(\mathrm e+1/q)\}\to\infty\) 上观察到 \(h(L-F_k)=O(N_m\log N_m)\)，适用盒宽同上，则必有 \(\liminf\sqrt{N_m}\,p>0\)。这也适用于同宽盒的最佳名单漏率只有 \(O(N_m/h)\) 且名单长为 \(O(N_m)\) 的情形。若有违反的子列，MA14 迫使这份名单远短于 \(c\mathcal N\)，漏率也过小。

### 4.4　若只在零点留下部分二阶质量

若还可读出一段谱，六时长的分母可进一步裁剪。给 \(t=2\) 的任一共同提取，假定
\(\rho_2(\{0\})>0\)。固定小常数 \(\eta>0\)。可取 \(0<\varepsilon_m\le1,\ \varepsilon_m\to0\) 使
\[
 T_m=\{i: |z_i|\le\varepsilon_m\},\qquad
     \sum_{i\in T_m}d_2(z_i)\ge\eta n,\qquad
     \mathcal N_T=\min(h,n/\varepsilon_m^2).                      \tag{MA20}
\]
事实上任一固定开邻域的内质量由 MA5 和 \(d_2(x/\alpha_m)/x^2\) 在零处的严格正值给下界。逐档缩小取连续点即可。反向若 MA20 成立，在固定闭邻域取上极限再收缩，亦有 \(\rho_2(\{0\})>0\)。可在相容原格按完整重数取窗。

将 \(\mathscr D\) 换成同截面上的
\[
       \mathscr D_T(f)=\frac1n
        \sum_{i\in T_m}(K_f)_{ii}e^{-\Delta\lambda_i}d_2(z_i).
\]
它是实有符号局部测度，整体值 \(\ge\eta\)，全变差有统一上端。对 W 的 \(E\) 有
\(0\le\mathscr D_T(\mathbf1_E)\le3528(B^6/n)D_E(2B)+o(1)\)
由正半定性及 PO10 得到，故同一障碍成立。又
\[
  \sum_{i\in T_m}e^{-z_i}d_2(z_i)^2
        \le C\varepsilon_m^2 n,\qquad
  \eta n\le C\varepsilon_m^2 Z_1 .
\]
第二式还给 \(h\gtrsim n/\varepsilon_m^2\)。用 MA16 的 \(u=B\) 得裁剪律版本的 MA15。于是 MA17–19 及相邻层推论都可用 \(\mathcal N_T\asymp n/\varepsilon_m^2\)。此处只要求有一份正的二阶质量收至零点，允许其余部分使 \(S_2/n\) 保持正下端。若按带权中位半径取窗，应先确认相应份额在该窗内，再使用 MA20。

## 5　小盒事件如何在长圆上读两次

下面始终用 MA1 的 \(n\)，并不把 \(\mathcal N\) 代回压强条件。

### 5.1　一条普通异号率足够

令 \(E\) 只读边长至多 \(1/128\) 的一只四维原盒，假设同一 \(16^4\) 圆上
\[
 \frac{h}{n}P_0(E)\longrightarrow p_E<\infty,\qquad
       hP_0(E\triangle\tau_{4e_x}E)=o(n).
                                                                    \tag{MA21}
\]
\(\tau_z\) 表真实平移。也可用另一根轴的相隔 4。所需的例子是 \(n=h\) 时 [PO §5.1–2](../physical-poles146/README.md) 的固定字母 \(\{\widehat G=b_1\}\)，由两处预测错率 \(o(1)\) 和真号的平移比较立即得到 MA21。若已经有宽 \(<1/2\) 的 [W4](../physical-visible145/README.md) 镜像单字母事件，可直接用作下文 \(F\)，只须在原方圆满足 MA21。

先把 MA21 送到任意平移。相隔 4 时，第二份任作切向移动只改变未归一错率 \(O(1)\)，见 [CP2–3](../physical-compression129/README.md)。两次此类比较可得任意纯切向平移的错率 \(o(n/h)\)。再以另一根轴的相隔 4 作中转，得到全部平移。所需步骤数有统一上端。

对一个坐标反射 \(\varrho\)，写 \(V=\mathbf1_E-\mathbf1_{\varrho E}\)，在该轴上取相对原点的两个镜像中心。按 [W2 前的平方](../physical-visible145/README.md)，反射带的方向翻转给 \(E_0 V_z V_{-z}\le0\)，所以
\[
       2 E_0 V^2\le E_0|V_z-V_{-z}|^2=o(n/h).
\]
对反射版的平移比较由原律的镜像不变性得到。于 \(x\) 轴和短轴各取中心 \(\pm1/32\)，在四个位置放按各轴反射过的同一份 \(E\)，交集记 \(F\)。则 \(hP_0(E\triangle F)=o(n)\)，\(F\) 仍满足全部平移错率上端。其带核沿 \(x\) 及短轴切开都为正半定，因沿任一轴都是一个半带核与其伴随之积。之后在 \(x\) 上周期重复任意多份，短轴的同一反射仍成立。固定带宽 \(\Delta<1\) 大于支撑宽度，带两端留空弧。

### 5.2　先在小立方保留两份，再只延长一根轴

以下两种事件统一记 \(D\)。

* 一份固定小盒读法，满足 \(hP_0(D)=o(n)\)，例如 \(E\triangle F\)。
* 两份 \(F\) 的异号事件。在 \(R^3\times t\) 立方上，先让第二份沿 \(y\) 离开第一份 \(R/4\)，短轴坐标相同。

对 \(16\le R\le B\) 的二进档，
\[
              H_D(R,R,R;t)^{1/2}\le o(\sqrt n)+C R^3 .           \tag{MA22}
\]
起点由 CP5 在固定位置比较。将 \(R^3\) 的三根长轴逐一加倍，保持两只盒的位置。每次用宽约 \(R/2\) 的整带包住相应支撑。按未归一 CP3，Hellinger 距离平方至多是两份热核差的 HS 平方及其乘积之和。每个 HS 平方都是三时长普通迹二差，常数 \(h\) 消去，由 MA3 至多 \(C R^6\)。同一事件的未归一质量开方之差因此至多 \(C R^3\)。将第二份的实际间距从 \(R/4\) 调到 \(R/2\) 时，先借 \(y\) 分隔沿 \(x\) 移出，再借 \(x\) 分隔调节 \(y\)，最后撤去 \(x\) 位移。由 [L4–5](../physical-long120/README.md) 的两带插入估计及 PO3–4，各步未归一费用为 \(O(R^{5/2})\)，因为两空弧均为固定比例。将开方费用按档作几何求和即得 MA22，常数独立于末档。

取小的固定二进幂 \(\delta\)，在 \(R=\delta B\) 后换到 \((u,B,B;t)\)，\(u=\delta^3 B\)。以 PO7 反向依次放大两边，联读仍留在两图中的同一块，第二份的 \(y\) 距离仍为 \(\delta B/4\)。每步在固定 \(\delta\) 后费用为 \(o_\delta(n)\)。因此
\[
                 H_D(u,B,B;t)\le C\delta^6 n+o_\delta(n).
\]
现在只延长 \(x\) 到 \(U=cB\)，\(c>0\) 固定，取 \(\delta^3<c\)。两处在 \(x\) 中共占固定宽，MA16 前的同一 HS 平方配 Cauchy 给精确界
\[
 |H_D(U)-H_D(u)|^2
      \le H_D(u)[Z(2U-u)-2Z(U)+Z(u)] .                            \tag{MA23}
\]
此处省略不变的 \(B,B;t\)。在谱和中留下的第二因子是
\(\sum_i e^{u\lambda_i}(e^{(U-u)\lambda_i}-1)^2\)。
括号为 \(O_c(n)+o_\delta(n)\)，常数独立于小 \(\delta\)，对 \(Z(u)\) 用换轴前的 \(\delta B\) 立方即可。于是 \(H_D(U)\le C_c(\delta^6+\delta^3)n+o_{\delta,c}(n)\)。两处情形，再借 \(y\) 分隔将 \(x\) 距离改成 \(U/2\)，借 \(x\) 分隔消去 \(y\) 距离。仍只付 \(o_{\delta,c}(n)\)。先取层极限，后送 \(\delta\downarrow0\)。从而对每个固定 \(s,t\)
\[
 \begin{aligned}
 &H_{E\triangle F}(s\ell,B,B;t)=o(n),\\
 &H_{F\triangle\tau_{s\ell e_x}F}(2s\ell,B,B;t)=o(n).
 \end{aligned}                                                     \tag{MA24}
\]
在 \(c\) 的正紧段内常数可统一。第一行同样适用于第一种 \(D\)。这一比较没有让 \(h/n\) 进入开方损失。

对 §3 的宽截面，只需 \(s>s_0(M,t)\)，有
\[
             H_{F\triangle\tau_{s\ell_S e_x}F}(2s\ell_S,S,S;t)
                            =o(n).                                \tag{MA25}
\]
确实先按 MA10 把两份同时送到 \((2s\ell,B,B;t)\)，相距仍为 \(s\ell_S\)。右边将此间距调成 \(s\ell\) 时，借 \(y\) 轴固定比例位移中转。最小空弧 \(g\gtrsim_{M,s} B/\max(1,Q)\to\infty\) 出现在 \(x\) 分隔的两步。此时 PO4 的 \(qB^2/g=O_{M,s}(1+Q^2)=o(\log n)\)，其余自由核范数至多 \(\exp O_{M,s,t}(1+Q)\)，多项式因子为 \(n^{3/8+o(1)}\)。故未归一移动费用 \(o(n)\)，用 MA24 即得。

### 5.3　事件自己的热根律

记 \(K=K_F^x\)，取正测度
\[
 \nu_{m,t}=\frac1n\sum_i K_{ii}\delta_{x_i}.
\]
在 \(s=s_{j,m}\) 的节点，\(H_F(s\ell,B,B;t)/n=hP_0(F)/n+O(s_{j,m}^2)+o_j(1)\) 对 \(j\le0\) 成立，由 MA3 和固定档 PO7 给出。每个固定 \(j>0\) 也有有限上端。节点中间按正核的迹展开用凸插值，取两侧邻点去尾。于是可提取
\[
 \boxed{\begin{aligned}
 F_E(s,t)&=\lim_m n^{-1}H_E(s\ell,B,B;t)
          =\int e^{s x}\,d\nu_{E,t}(x),\\
 \nu_{E,t}(\mathbb R)&=p_E,\qquad
 \int x\,d\nu_{E,t}=0,\qquad x^2\nu_{E,t}=\rho_{F,t}\le\rho_t,\\
 \operatorname{supp}\nu_{E,t}&\subset(-\infty,d(t)] .
 \end{aligned}}                                                    \tag{MA26}
\]
第一行先用 \(F\)，自由时长中的 \(-\Delta\) 在去尾后可去掉，再按 MA24 换回 \(E\)。由 \(F_E(s_j,t)=p_E+O(s_j^2)\) 先得质量，再用负轴的 \((1-e^{sx})/s\uparrow -x\) 得中心性。支撑用 MA11 及 \(d(t)\ge0\)。在固定 \(M\) 的宽截面，\(\nu_{m,t}^S\) 用 \(K_F^x\) 在 \((t,S,S)\) 上的矩阵元和 \(x_i^S\) 定义，仍有 \(\nu_{m,t}^S\to\nu_{E,t}\) 局部弱。只需在 \(s>s_0\) 用 MA10 和双侧 Laplace 唯一性，未使用小 \(s\) 的宽截面热迹上端。

也可在所有 \(s>0,t>1\) 上共同选取。先在正有理参数上取子列。沿短轴切开，镜像核取定，正指数积分在每个内紧段两侧的上端由前段给出。沿 \(x\) 亦然。原格上用相容有理网点，分别在两轴用凸插值及割线得局部等度连续，内点变换由稠密值唯一确定。因此对任一固定 \(t\) 的新提取都保留同一份值。由 [逐轴压强 P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 得 \(t d(t)\le d(1)\)。置
\[
 a_E(s,t)=F_E(s,t)-p_E,\qquad c_E(t)=\tfrac12\int x^2\,d\nu_{E,t}.
\]
中心性和 MA7 给
\[
 0\le a_E(s,t)\le s^2 e^{s d(t)} C(t),\qquad 0\le c_E(t)\le C(t).
\]
两者在 \(t\to\infty\) 趋零。由短轴正指数积分，正指数质量为零，零指数质量恰为 \(p_E\)。再用 \(s\downarrow0\) 和两侧节点取 \(a_E(s,t)/s^2\) 的极限，得到
\[
 a_E(s,t)=\int_{(0,\infty)} e^{-t y}\,d\omega_{E,s}(y),\qquad
 c_E(t)=\int_{(0,\infty)} e^{-t y}\,d\omega_E(y).                 \tag{MA27}
\]
这一步推广 [PO17a](../physical-poles146/README.md) 至 MA21 的稀少事件。若 MA12 成立，所有这样的 \(\nu_{E,t}=p_E\delta_0\)，因此任何承担非零曲率的可重复局部事件，其 \(hP_0(E)/n\) 必无有界子列。

## 6　周期重复同一报告，把局部权重变成有序根数

仅将 MA26 中的 \(K_{ii}\) 乘到普通根上，不能按普通根序号传送这些权重。下面改读一个真正的正算子的有序根。先在较大的时长上证明它近似投影，再对任意固定的小正时长作截断。

### 6.1　从两次相合得到加权投影误差

本节用 §3 的宽截面，\(Y=\ell_S\Lambda,\ K=K_F^x,\ D=e^{-\Delta a(t,S,S)}K\)，故 \(0\preceq D\preceq I\)。对每个充分大的固定 \(s\)，有
\[
 \operatorname{Tr}(D-D^2)e^{2sY}
     +\tfrac12\|[D,e^{sY}]\|_{\rm HS}^2=o(n).
                                                                    \tag{MA28}
\]
左边两项均非负。展开即
\(\operatorname{Tr}D e^{2sY}-\operatorname{Tr}D e^{sY}D e^{sY}\)。
在时长 \(2s\ell_S\) 的原圆，一份报告与相隔半圆的两份都报 \(F\) 的未归一积分之差由 MA25 为 \(o(n)\)。两项实际是
\[
 \operatorname{Tr} K e^{(2s-\Delta/\ell_S)Y},\qquad
 \operatorname{Tr} K e^{(s-\Delta/\ell_S)Y}K e^{(s-\Delta/\ell_S)Y}.
\]
去掉 \(\Delta/\ell_S\) 和 \(e^{\Delta a}=1+o(1)\) 只付 \(o(n)\)。确实在两侧邻点有
\(\sum_i D_{ii}e^{(2s\pm\epsilon)x_i^S}=O(n)\)，而
\(\sum_j |D_{ij}|^2\le D_{ii}\)。由均值定理，改动一个指数后的差在权 \(D_{ii}\) 下平方和为 \(o(n)\)，另一个指数平方和为 \(O(n)\)，逐项 Cauchy 即得。只用充分大的 \(s\)，可预先保留邻点。

### 6.2　任意小正周期的根计数

取固定 \(\eta>0\)，格上 \(T/\ell_S\to\eta,\ T>\Delta\)，两侧取相容整步。令
\[
 C_{\eta,t}=W_{(T-\Delta)/2}\,K\,W_{(T-\Delta)/2},\qquad
                 \mu_1(t)\ge\mu_2(t)\ge\cdots\ge0
\]
为其有序根，按重数计。断言
\[
 \boxed{\quad
     \frac1n\sum_{\mu_i(t)>0}\delta_{\mu_i(t)}
        \longrightarrow (x\mapsto e^{\eta x})_\#\nu_{E,t}
      \quad\text{在 }(0,\infty)\text{ 上局部弱}.
 \quad}                                                          \tag{MA29}
\]
对离零有距、端点无质量的上尾亦成立。此处 \(\eta\) 可以远小于 MA10 的时长门槛。

取 \(-H\) 为 \(\nu_{E,t}\) 的连续点，\(P=\mathbf1_{\{Y\ge-H\}},\ A=PDP\)。MA26 的宽截面版本和 MA8 给 \(\operatorname{Tr} A=O_H(n)\)。有
\[
 \operatorname{Tr}(A-A^2)
    =\operatorname{Tr} P(D-D^2)P+\|PD(1-P)\|_{\rm HS}^2=o_H(n).
\]
首项按 MA28 用 \(e^{2sY}\ge e^{-2sH}\) 于窗内。对第二项，窗内的 \([-H,-H+\epsilon]\) 贡献至多该带的 \(\sum D_{ii}\)，除以 \(n\) 后上极限随 \(\epsilon\downarrow0\) 趋零。其余跨窗项在 \(e^{sY}\) 下有固定间隔，按 MA28 的交换子支付。又在 \(P\) 上 \(e^{\eta Y}\) 是 \(e^{sY}\) 的 Lipschitz 函数，故
\(\|[A,Pe^{\eta Y}]\|_{\rm HS}=o_H(\sqrt n)\)，同样适用于任意固定正倍数的 \(\eta\)。

于是对每个正整数 \(k\)，
\[
 \frac1n\operatorname{Tr}(PC_{\eta,t}P)^k
       \longrightarrow \int_{[-H,\infty)}e^{k\eta x}\,d\nu_{E,t}(x).
\]
确实在有界窗上将 \((T-\Delta)/\ell_S\) 换为 \(\eta\)、去掉常数 \(e^{\Delta a}\) 的误差为 \(o_H(n)\)，可用 \(\operatorname{Tr} A=O_H(n)\)。迹内逐次交换指数和 \(A\)，每次另一份 \(A\) 的 HS 范数为 \(O_H(\sqrt n)\)，最后用
\(\|A-A^k\|_1\le(k-1)\operatorname{Tr}(A-A^2)\)。对离零有距的连续检验函数除以自变量，用多项式逼近，得压缩算子的计数极限。这里没有用常数项矩或 \(\operatorname{rank} P=O(n)\)。

最后，由 MA8 和 \(\|D\|\le1\)，
\(\|C_{\eta,t}-PC_{\eta,t}P\|\le C_{\eta,M,t}e^{-\eta H/4}\)
于充分晚的层，常数与秩无关。按有序根的极小极大原理，将上尾阈值向两侧平移这个范数，再送 \(H\to\infty\)。右边的总质量有限且谱顶一致有界，故得 MA29。这一步避开了小 \(\eta\) 时 \(h/n\) 很大可能引起的迹尾。

### 6.3　整周期幂共用的半平面

固定物理层、\(S,T,\tau\) 以及同一读法，\(1\le\tau<t\)。以下沿用 [R2–4](../../2026-12-12/physical-thermal85/ROOTS.md) 的行列式证明，核对带事件所需的新输入。

对每个正整数 \(k\)，\(\operatorname{Tr}C_{\eta,t}^k\) 等于 \(x\) 周期 \(kT\) 上每隔 \(T\) 放一份报告、要求全部报 \(F\) 的未归一积分。原格的相邻两份之间自由时长恰为 \(T-\Delta\)。换短轴作时间，这 \(k\) 份事件一起构成**同一固定宽度**的短轴镜像核。其余弧的谱给 \(S_k(z)\) 在 \(\Re z>\tau\) 全纯，且
\[
       |S_k(z)|\le S_k(\Re z)\le Z(kT,S,S;\Re z).
\]
第一步用短轴核正半定，第二步只在实形状上用指示函数上端。

说明实形状和原格的衔接。固定物理层时，对每个有限 \(k\) 及有理短边先取共用格距、共用报告和相容分母。短轴谱插值以实邻点的正矩去尾，在正紧段上给正常族。对每个 \(k\) 先后对角取，得到上述全纯函数。对固定实 \(t\) 的有序根，在原格有
\[
 0\preceq C_{\eta,t}\preceq e^{\Delta a(t,S,S)} W_{T-\Delta},\qquad
 \sum_i\sqrt{\mu_i(t)}
   \le e^{\Delta a(t,S,S)/2} Z((T-\Delta)/2,S,S;t).
\]
必要时 \(a\) 取原格谱顶，内限沿 CP2 的大整数时长论证控制。该上端在本层每个短边紧段有限，故有序根尾的各正整数幂无遗漏。实稠密点上 \(S_k(t)=\sum_i\mu_i(t)^k\)，取邻点极限还原每一实点。所有正幂确定非零根多重集，可用乘一个根权后的有限测度矩证明。故有序根连续，零根可补足。内限若只取得实表而无共同极限算子，下文的 \(\mu_i\) 就指这些数。MA28–29 的矩阵估计始终可在相容原格作，再沿内限取有序计数。每层只用有限窗和任意小的逼近误差，未要求在连续坐标上定义同一随机事件。

令 \(b_\tau(z)=a(\tau,S,S)+(z-\tau)W_*\)。由 MA9 前的单调性，
\(a(\Re z,S,S)\le b_\tau(\Re z)\)。因此
\[
 Q_k(z)=e^{-kT b_\tau(z)}S_k(z),\qquad
 |Q_k(z)|\le C_{T,S,I}\quad(\Re z\in I\Subset(\tau,\infty)),
\]
常数对 \(k\) 一致。确实除去谱顶后，\(kT\) 的普通热迹不超过 \(T\) 的。由 R3，在 \(|w|<1\) 定义
\(\exp(-\sum_{k\ge1}Q_k(z)w^k/k)\)，该圆盘内无零点。实边是根 \(e^{-T b_\tau(t)}\mu_i(t)\) 的乘积行列式，系数有阶乘上端。R3 的半矩形两常数估计使其对 \(w\) 整、对 \(z\) 全纯。所有倒根模长至多一，实边非负。对 \(0<\epsilon\) 用 R4 的象限辐角估计于 \(1-e^{-\epsilon}\lambda\)，其中 \(\lambda\) 走遍倒根。按 R §4 在实边取导、穿过碰撞和补零点、再送 \(\epsilon\downarrow0\)，即得
\[
 \begin{gathered}
 J_i(t)=1-e^{-T b_\tau(t)}\mu_i(t),\quad
 r=(t'-\tau)/(t-\tau),\qquad
               r^{-1}J_i(t)\le J_i(t')\le r J_i(t).
 \end{gathered}                                                    \tag{MA30}
\]
这里保留了 R §4 送指数步长至零**之前**的式子。固定层上不能让实际周期 \(T\) 小于报告带宽。

## 7　每个事件的分位数伸缩

令 \(p_E>0\)，定义上分位数
\[
      X_E(t,u)=\sup\{x:\nu_{E,t}([x,\infty))\ge u\},
                        \qquad 0<u<p_E .
\]
则同一事件在每一对短边上满足
\[
 \boxed{\quad
 r^{-1}\big[d(\tau)-X_E(t,u)\big]
       \le d(\tau)-X_E(t',u)
       \le r\big[d(\tau)-X_E(t,u)\big],
 \quad 1\le\tau<t<t',\quad r=\frac{t'-\tau}{t-\tau}.
 \quad}                                                          \tag{MA31}
\]
证明先固定 \(M,\eta\)。在两份分位数的共同连续点 \(u\)，由 MA29，MA30 中第 \(\lceil n u\rceil\) 个根分别趋于 \(e^{\eta X_E(t,u)},e^{\eta X_E(t',u)}\)。用上下两个正的连续阈值夹即可，离零很近的任意多根不参与计数。MA9 控制 \(T b_\tau(t)\) 和 \(T b_\tau(t')\)。先取层限，再送 \(M\to\infty\)，MA30 的两端即换成 \(1-\exp[-\eta(d(\tau)-X_E)]\)。除以 \(\eta\) 再送 \(\eta\downarrow0\)。最后用分位数的左连续性补齐全部 \(u\)。这些比较都在 MA26 的同一份极限上，可用相同的 \(u\) 对任意多对短边比较。没有给不同空间的本征向量作对应。

当 \(n=h\)，[PO16](../physical-poles146/README.md) 中任一 \(p_b>0\) 的局部原子都可作 \(E\)。该条结论适用于同时提取的每个字母。只在总谱上配对再按 \(K_{ii}\) 赋重，缺少 MA25 和 MA29，不能据此断定 MA31。

### 7.1　不同原子的最佳检验可分别选择

写 \(v_E(t)=\sqrt{2c_E(t)}\)，\(D_0=d(\tau)\)，令
\(W_E^2=\int_0^{p_E}|X_E(t,u)-X_E(t',u)|^2\,du\)。若 \(A_0=D_0-X_E(t,u),\ B_0=D_0-X_E(t',u)\)，则
\(r(A_0-B_0)^2\le(r-1)^2 A_0B_0\)。
用中心性积分，得
\[
 (r^2+1)W_E^2\le(r-1)^2
            [2p_E D_0^2+v_E(t)^2+v_E(t')^2].
                                                                    \tag{MA32}
\]
因此即使只记不同温度下的二阶曲率，也有
\[
 \begin{aligned}
 p_E D_0^2
   &\ge \frac{r[v_E(t)-r v_E(t')][v_E(t)-v_E(t')/r]}{(r-1)^2},
 \\
 p_E D_0^2
   &\ge(t-\tau)^2 v'_E(t)^2-v_E(t)^2 .
 \end{aligned}                                                     \tag{MA33}
\]
首行用 \(W_E\ge|v_E(t)-v_E(t')|\)，次行取导。由 MA27，\(c_E\) 处处正或恒为零。若 \(d(\tau)=0\)，MA31 和中心性迫使所有 \(t>\tau\) 的该律集中于零，进而 \(c_E\equiv0\)。

对 PO16 的活跃原子 \(\mathcal A=\{b:c_b>0\}\)，例如
\[
 \boxed{\quad
 \sum_{b\in\mathcal A}
     \sup_{\substack{1\le\tau<t<t'\\d(\tau)>0}}
     \frac{r[(v_b(t)-r v_b(t'))(v_b(t)-v_b(t')/r)]_+}
          {(r-1)^2 d(\tau)^2}
 \le p_{\rm act}=\sum_{b\in\mathcal A}p_b .
 \quad}                                                          \tag{MA34}
\]
可用 MA32 的实分位数距离加强。各字母上先取自己的最强下端再相加，允许各个 \(\tau,t,t'\) 全不同。无须 P27 的全曲线上端。

### 7.2　随温度不得穿越开隙移重

固定 \(t>\tau\)。MA31 在每个 \(u\) 上给连续路径，且
\[
 |X_E(t',u)-X_E(t,u)|\le(r-1)(D_0-X_E(t,u)).
\]
若一段温度内所有 \(\nu_{E,t}\) 在某个固定开区间都无质量，则该事件在此区间上方的总质量不随温度变化。可先在稠密温度上同时去掉零测集，再用路径连续性。若支撑由几条互不相交的连续曲线构成，每条曲线的质量也分别不变，在任一点附近逐缝使用上句即可。

还有无需选择支撑隙的一阶检验。由两端均中心化，在平方差除以二后可减任意常数乘分位数差。用上式，平方余项是 \(O((r-1)^2)\)，得
\[
 (t-\tau)|c'_E(t)|\le
          \inf_{z\in\mathbb R}\int|x-z|(d(\tau)-x)\,d\nu_{E,t}(x).
                                                                    \tag{MA35}
\]
这只读一份温度下的律和曲率导数。右边可取权 \((d(\tau)-x)d\nu_{E,t}\) 的任一中位数。

## 8　用真平移的有限覆盖恢复每个原子的正能窗

对 MA27 中的正测度，令 \(T_j\omega\) 为 \(y\mapsto jy\) 的推前，\(\mu_{\rm ar}\) 为算术 Möbius 函数。则在 \((0,\infty)\) 上
\[
 \boxed{\begin{aligned}
 \mathfrak P_{E,s}&=\sum_{j\ge1}\mu_{\rm ar}(j)T_j\omega_{E,s/j}
                              \ \ge0,\\
 \mathfrak P_E&=\sum_{j\ge1}\frac{\mu_{\rm ar}(j)}{j^2}
                               T_j\omega_E\ \ge0 .
 \end{aligned}}                                                    \tag{MA36}
\]
收敛按每个 \(e^{-t y},\ t>1\) 加权的测度全变差理解。由反演
\[
 \begin{aligned}
 \omega_{E,s}&=\sum_{j\ge1}T_j\mathfrak P_{E,s/j},\qquad
 \omega_E=\sum_{j\ge1}j^{-2}T_j\mathfrak P_E,\\
 \omega_{E,s}(jA)&\ge\omega_{E,s/j}(A),\qquad
 \omega_E(jA)\ge j^{-2}\omega_E(A)
 \quad(j\in\mathbb N,\ j\ge1)
 \end{aligned}                                                     \tag{MA37}
\]
对每个 Borel 窗 \(A\subset(0,\infty)\) 成立。这里 \(jA=\{jy:y\in A\}\)。例如若某个有界正能窗有正曲率质量，其整数倍窗口上的质量就不能是 \(o(j^{-2})\)。

证明。沿短轴取时间，长轴 \(x\) 周期 \(L_x=s\ell\)，按相容格步实现。对既约 \(a/j\) 在短轴闭合缝插入 \(x\) 平移 \(aL_x/j\)。在 \((t,x)\) 平面上有完全相同的周期格
\[
 \langle(t,aL_x/j),(0,L_x)\rangle
     =\langle(jt,0),(l t,L_x/j)\rangle,\qquad al\equiv1\pmod j .
\]
对恒等缝取 \(j=1,l=0\)。两图均保留同一份局部报告 \(F\)，不额外复制。沿第二图的 \(x\) 作时间，去掉剩下的短轴平移，费用由 PO4 的 \(2M(L_x/j-\Delta;jt,B,B)e^{\Delta a(jt,B,B)}=o(n)\) 控制。这里 \(M(\cdot)\) 为非零总动量热权，\(j,s,t\) 均固定。因此原来带平移的积分除以 \(n\) 后趋于 \(F_E(s/j,jt)\)。

取 \(J\ge2\)，\(L_J=\operatorname{lcm}(1,\ldots,J)\)。真实平移 \(U\) 一步为 \(L_x/L_J\)，其频率一投影是
\[
          P_1=L_J^{-1}\sum_{a=0}^{L_J-1}e^{-2\pi i a/L_J}U^a .
\]
在短轴谱中，\(P_1\) 与普通热核交换。虽未要求它与报告核交换，联合热根基上的投影及报告核对角元均非负。故 \(L_J\) 倍的投影迹除以 \(n\) 是短轴的正指数积分。按既约分母合并，系数为
\(\sum_{1\le a\le j,(a,j)=1}e^{-2\pi i a/j}=\mu_{\rm ar}(j)\)，
由在所有 \(j\) 次单位根上求和再作除数反演即可。常数 \(p_E\) 消去。固定 \(J\) 的极限为
\[
                     \sum_{j\mid L_J}\mu_{\rm ar}(j)a_E(s/j,jt).
\]
可在有理 \(s,t\) 的有限前缀上先使 \(L_J\) 整除实际步数。非负谱在短轴两侧邻点上取界，延至实参数。该有限和随 \(t\to\infty\) 趋零，故正指数积分只在严格正的能量上有质量。由 Laplace 唯一性，MA36 首行限于 \(j\mid L_J\) 的有符号测度非负。对该有限和除以 \(s^2\) 并送 \(s\downarrow0\)，同理得第二行的有限式。最后
\[
 a_E(s/j,jt)\le C_{s,t}j^{-8},\qquad
                j^{-2} c_E(jt)\le C_t j^{-8}
\]
由 MA27 前的估计给出，故送 \(J\to\infty\) 得 MA36。双和另有 \(\sum_{i,j}(ij)^{-8}<\infty\)，可反演并保留正项。只取指标为 \(j\) 的倍数的那些项，即 MA37 的窗口不等式。

## 9　严格性检验和物理反查

### 9.1　总谱满足伸缩、每份满足能窗正性，仍可违反 MA31

以下是一张极限测度表，供区分必要条件。未宣称可由真实 Wilson 历史产生。对 \(t>1\) 令
\[
 a=t^{-3},\quad d(t)=4t^{-3},\quad
 \theta_1(t)=\tfrac14+\tfrac18 e^{-t},\quad
 \theta_2(t)=\tfrac14-\tfrac18 e^{-t},
\qquad
 \nu_{b,t}=\tfrac{\theta_b(t)}2(\delta_a+\delta_{-a})
                 +(\tfrac12-\theta_b(t))\delta_0 .
                                                                    \tag{MA38}
\]
取 \(d(1)=4\)。每份质量 \(p_b=1/2\)、中心化。总表在正负两端各有 \(1/4\)，其余在零点，\(C(t)=t^{-6}/4\)。总分位数可沿三条曲线各自传送，因为
\(3(t-\tau)t^{-4}\le d(\tau)-t^{-3}\)，
积分对数导数即得 P25。甚至 P27 的负端也有余量。于 \(1<a_0<t\)，在其积分取 \(t-a_0\le u\le\sqrt2(t-a_0)\)，此段 \(d(a_0+u/\sqrt2)\ge4t^{-3}\)。于是
\(\mathcal L_{a_0}(t)\ge (16/\pi)t^{-3}\int_1^{\sqrt2}v^5/(1+v^4)\,dv
\ge (4/\pi)t^{-3}\)。
故 PO18a 的支撑方差上端逐份成立。

逐份有 \(a_b(s,t)=\theta_b(t)(\cosh(s/t^3)-1)\)。对 \(k\ge1\)，令 \(f_k(y)=y_+^{6k-1}/(6k-1)!\)。第 \(s^{2k}/(2k)!\) 项的正能量密度为
\(\tfrac14 f_k(y)\pm\tfrac18 f_k(y-1)\)，
落在 \([\tfrac18 f_k(y),\tfrac38 f_k(y)]\)。故 MA27 成立。在 MA36 中，第 \(j\) 项的密度在相同系数下换成
\(j^{-8k}[\tfrac14 f_k(y)\pm\tfrac18 f_k(y-j)]\)。
因 \(3\sum_{j\ge2}j^{-8}<1\)，首项已超过其余项的绝对和，故 MA36 也逐份成立。曲率按 \(k=1\) 读出。

仅看标量导数也不足。由 \(t|\theta'_b|\le\theta_b\) 得
\[
 |v'_b(t)|\le \tfrac72\sqrt{\theta_b}\,t^{-4},\qquad
 |c'_b(t)|\le \tfrac72\theta_b\,t^{-7}.
\]
令 \(y=\tau/t\)，有 \((1-y)y^3\le27/256\)。因此
\((t-\tau)|v'_b(t)|\le\tfrac18 \sqrt{p_b}\,d(\tau)\)。
若 \(1<r\le2\)，积分给
\(|v_b(t)-v_b(t')|\le\sqrt{p_b}\,d(\tau)(r-1)/8\)。
若 \(r\ge2\)，正值之差至多 \(\sqrt{p_b}d(\tau)/4\)。两支都小于
\(2\sqrt{p_b}d(\tau)(r-1)/(r+1)\)，故 MA33 两行均成立。MA35 右侧保留正负两端就至少为
\(\theta_b a(d(\tau)-a)\)，也超过左侧。

然而 \(t=2,\ t'=2+1/1000,\ \tau=1\) 时，取
\(\theta_1(t')/2<u<\theta_1(t)/2\)。
第一份的分位数从 \(1/8\) 变成零，MA31 要求
\(4\le(1001/1000)(4-1/8)\)，矛盾。总表中两份原子恰好抵消了这次移重。故即使将两向正指数表、总谱的 P25、逐份的能窗正性和上述标量限制同时使用，仍缺少真实周期重复所给的逐原子条件。

### 9.2　保留的物理范围

* **光子。** 对紧致 \(U(1)\)，须先固定物理盒再细化，保留平坦角、绕数和电磁通量。三色自由 Maxwell 亦保留相应通量。热时长 \(\rho x\) 时，纵向非零动量的横极化模 \(E=2\pi/x\)。取 \(x=Y\to\infty\)、\(Z\) 固定给 \(YE=2\pi\)，先固定 \(Y,Z\) 再取 \(x\to\infty\) 给 \(YE\to0\)，两者都有 \(xE=2\pi\)。这些伸缩和四轴同比的普通 S1 高秩小首根输入不同。MA19 中三位离散中心的平均不能沿用到这里。MA31 也只限满足同一历史、同一局部重复和 MA1 的热表。
* **四维共形候选。** 若 Banks–Zaks 候选、热边界 \(\mathcal N=4\) 在固定形状具有有限正热表及有界热秩，则不满足 \(X\to\infty\)。费米热边界换轴还须保留自旋结构，MA36 的普通平移循环投影不能径直套用。
* **固定临界厚度。** 三维 Ising 类解禁闭临界若有固定 \(Z_c=1/T_c\)，在所用单位下 \(Z_c/u_m\to0\)。MA3、MA21–31 都在固定正形状及 \(t>1\) 的短边上建立，临界薄圆缺少相同的常数。

MA12 仍容许大量尺度更小的根共同贡献二阶曲率。MA31 仍容许多个大原子各自沿合法路径运动。本文未从 Wilson 作用得到足以排除这两种情形的压强下端或局部识别上端，亦未推出正隙或严格低温界。

## 10　高能窗口和曲率变换的端点

以下把 [H64b–c](../physical-hodge136/README.md) 对电通量位所用的除数反演接到 §8 的局部报告上。这里有两处差别。第一处是 \(a_E(s,t)\) 在覆盖时还要把 \(s\) 除以分母。第二处是所有重复项可以共同落入一只窗口，因此可以对许多整数同时求和。下文的 \(\omega_E\) 均是短轴能量测度。

### 10.1　相对宽度的窗口至少收到一阶倒数质量

令
\[
 J_E=\int_0^\infty y\,d\mathfrak P_E(y)\in[0,\infty] .
\]
若 \(c_E\not\equiv0\)，则 MA37 给 \(J_E>0\)。对每个固定 \(\kappa>1,\ s>0\)，有
\[
 \boxed{\quad
 \begin{aligned}
 \liminf_{R\to\infty} R\,\omega_E((R,\kappa R))
      &\ge (1-\kappa^{-1})J_E,\\
 \liminf_{R\to\infty} R\,\omega_{E,s}((R,\kappa R))
      &\ge s^2(1-\kappa^{-1})J_E .
 \end{aligned}\quad}                                              \tag{MA39}
\]
这两式只用 MA26–27、MA36–37。首式将正项全部保留，在固定 \(y>0\) 用
\(R\sum_{R<jy<\kappa R}j^{-2}\to y(1-\kappa^{-1})\)，
再用 Fatou。次式注意
\(u^{-2}\mathfrak P_{E,u}\longrightarrow\mathfrak P_E\)
局部弱于 \(u\downarrow0\)。在变换上逐项取限并用 §8 的 \(j^{-8}\) 支配即可，取实邻点保证紧窗唯一性。在 \((0,\infty)^2\) 上有局部弱收敛
\[
 \frac1R\sum_{j\ge1} (j/R)^{-2}\delta_{j/R}
       \otimes\frac{\mathfrak P_{E,s/j}}{(s/j)^2}
         \longrightarrow \lambda^{-2}d\lambda\otimes\mathfrak P_E .
\]
先测两个紧支撑连续函数的乘积。左边涉及的 \(j\) 一致趋于无穷，余下是通常的 Riemann 和。紧盒上质量有界，故乘积近似足够。取开集 \(1<\lambda y<\kappa\)，由 MA37 左边恰为
\(R\,\omega_{E,s}((R,\kappa R))/s^2\)。
右边先积 \(\lambda\) 即得。

### 10.2　与普通曲率能量测度的支配

在 \(n=h\) 的 PO16 分解中，\(C=\sum_b c_b\) 以及各项的正指数表示直接给出逐原子测度的支配。对 \(n/h\to0\) 的 MA21 事件也有
\[
           0\le\mathfrak P_E\le\omega_E\le\omega_C,\qquad
          C(t)=\int_{(0,\infty)}e^{-ty}d\omega_C(y).
                                                                    \tag{MA40}
\]
这里须给最后一个差另证正性。只凭 \(c_E(t)\le C(t)\) 的函数值上端，不能得出测度序。

对 \(E^c\) 作 §5.1 的四处镜反交集，记 \(F_-\)。虽然 \(hP_0(E^c)/n\) 可能无界，仍有 \(hP_0(F_-\triangle E^c)=o(n)\)，故 MA24 第一行适用。若 \(E\) 起自一个宽 \(<1/2\) 的 W4 事件，也可取 §5.1 的小盒原报告，或在 \(x\) 与短轴各用一对紧邻的镜反副本。后者将支撑宽度扩成 \(<1\)，每向仍有正余量，§5 的固定带宽和大立方费用保持不变。于是
\[
 \frac{H_{F_-}(s\ell,B,B;t)}n-\left(\frac hn-p_E\right)
                \longrightarrow f(s,t)=A(s,t)-a_E(s,t)\ge0 .
\]
末式由 \(x^2\nu_{E,t}\le\rho_t\) 及 MA7 得到。对 \(F_-\) 按 §8 取频率一的投影。任一 \(L_J\) 上括号内的整个常数精确消去，未对发散的总质量作紧性假设。故
\(\sum_{j\mid L_J}\mu_{\rm ar}(j) f(s/j,jt)\)
为正指数积分，随 \(t\to\infty\) 趋零。取 \(s^{-2}\) 倍的 \(s\downarrow0\) 极限，再送 \(J\to\infty\)，得
\[
 \sum_{j\ge1}\mu_{\rm ar}(j) j^{-2}
             [C(jt)-c_E(jt)]
\]
是正能量上的正测度变换，支配仍为 \(C_t j^{-8}\)。对该变换作 MA37 的正项反演，得 \(C-c_E\) 也有正能量正测度，证明 MA40。还得到两份原始测度的相同支配。对一般 \(s\) 不取零端，重复同一反演可得 \(A(s,t)-a_E(s,t)\) 的正测度表示。

### 10.3　固定宽度的窗口也不能缺席

本段和下一段使用同一普通聚点的 [D40–42](../../2026-12-14/physical-double109/THREE.md) 三维表示。只需其无缝能量测度结论
\[
 \omega_C([0,y])=\frac{8\pi}{3}y
        \int(y^2-a)_+^{3/2}\,d\omega_3(a),\qquad
                   \omega_3([0,a])\lesssim a .
\]
它在先取普通聚点后建立，这里由 \(C(t)\) 在 \(t>1\) 的相等及变换唯一性认回同一测度。没有把 D36 的三条带缝长轴依次取限改成同时取限。若仅把前面的普通输入抽象成一个数值曲率函数，本段须另给上述表示或 \(d\omega_C/dy\lesssim y^5\)。由求导及 MA40，
\[
                0\le d\mathfrak P_E/dy\le d\omega_E/dy
                                  \le C y^5\quad\text{几乎处处}.
\]
于是对每个固定宽度 \(\delta>0\)，
\[
 \boxed{\qquad
        \liminf_{R\to\infty} R^2\,\omega_E((R,R+\delta))
                              \ge\delta J_E .
 \qquad}                                                         \tag{MA41}
\]
若 \(J_E=\infty\)，左边趋于无穷。这里各 \(R\) 在原极限测度形成后才选择。

证明在 MA37 中只留 \(a\le y\le b\)，\(0<a<b<\infty\)。对这些 \(y\)，落入窗口的 \(j\) 至多 \(1+\delta/a\) 个，且 \(R^2/j^2=y^2+O_{a,b,\delta}(1/R)\)。故只需验证
\[
 \int_a^b y^2\#\{j:R/y<j<(R+\delta)/y\}\,d\mathfrak P_E(y)
            \longrightarrow\delta\int_a^b y\,d\mathfrak P_E(y).
\]
端点集合为零测集。计数等于
\(\delta/y+\{R/y\}-\{(R+\delta)/y\}\)，
花括号为小数部分。换元 \(v=1/y\) 后，两个小数部分都对同一紧支撑 \(L^1\) 密度积分，各自趋于该密度积分的一半。对区间指示先按整周期求和，余两端费用 \(O(1/R)\)，再用阶梯函数在 \(L^1\) 逼近即可。现在放开 \(a,b\)，得 MA41。故只要存在固定 \(\delta>0\) 和 \(R_j\to\infty\) 使 \(\omega_E((R_j,R_j+\delta))=o(R_j^{-2})\)，就有 \(c_E\equiv0\)。MA39 和 MA41 给出两种不同宽度的检验。

### 10.4　原子曲率在变换零端的奇性

沿 MA40 的三维密度界，曲率变换由 \(t>1\) 唯一延到所有 \(t>0\)，仍记作 \(c_E(t)\)。这一步延拓的是测度变换，尚未给原物理层上 \(t\downarrow0\) 的移动热圆作一致比较。由 MA37 和正项求和，
\[
 \begin{aligned}
 -c'_E(t)&=\int y[-\log(1-e^{-t y})]\,d\mathfrak P_E(y),\\
 t c''_E(t)&=\int y\,\frac{ty}{e^{ty}-1}\,d\mathfrak P_E(y).
 \end{aligned}                                                     \tag{MA42}
\]
所以 \(t c''_E(t)\) 非增，且允许无穷值的极限满足
\[
 \boxed{\quad
 \lim_{t\downarrow0}t c''_E(t)
       =\lim_{t\downarrow0}\frac{-c'_E(t)}{\log(1/t)}=J_E .
 \quad}                                                          \tag{MA43}
\]
第一式用单调收敛，第二式从任一固定正时长积分，再作对数平均。若 \(0<J_E<\infty\)，则 \(\mathfrak P_E\) 总质量有限，零侧用密度上端，无穷侧用一阶矩。故 \(c_E(0+)<\infty\)，并有
\(c_E(0+)-c_E(t)\sim J_E t\log(1/t)\)。
特别地，若某个原子自己的曲率变换在零端具有有限的一阶导数，则它处处不活跃。若 PO16 只有有限多个活跃原子，由 \(C(t)\asymp t^{-6}\) 至少有一个 \(J_b=\infty\)。可数多个时只保证 \(\sum_b J_b=\infty\)。

## 11　缩小的报告还各自携带一份三维质量平方测度

本节加两项明确的输入。第一，MA21 的原盒宽度 \(r_m\to0\)。[PO §5.1–2](../physical-poles146/README.md) 的 \(\widehat G=\chi(Y_l)\) 满足，固定宽度的镜像布局仅作前面各节的辅助。第二，使用 [D1、D3–14](../../2026-12-14/physical-double109/README.md)、[D36–42](../../2026-12-14/physical-double109/THREE.md) 所需的同史普通原轴、斜轴和动量矩输入。在普通小首根聚点上按 [子列审计](../../2026-12-14/physical-windcheck108/PRESSURE.md) 和 [H1](../physical-hodge136/README.md) 保留这些表。以下是先取普通聚点再逐次放大，未要求把 H1 的可移动幂次扩大。

对每个这样的事件有非负的质量平方测度 \(\sigma_E\)，满足
\[
 \boxed{\qquad
 0\le\sigma_E\le\omega_3,\qquad
 \omega_E([0,Y])=\frac{8\pi}{3}Y\int (Y^2-a)_+^{3/2}\,d\sigma_E(a).
 \qquad}                                                         \tag{MA44}
\]
特别地，对 PO16 的同一组大原子有
\(\sum_b\sigma_b=\omega_3\)。
MA44 要求每一份能量分布按质量平方分解，比 \(\omega_E\le\omega_C\) 更细。证明中的主要问题是保留一份同时适合斜切和原轴切的报告，并补上带事件的周期连续性。

### 11.1　先在真正的斜方圆上比较轴互换

令 \(\mathscr B\) 为四维带符号坐标置换群。对任意 \(g\in\mathscr B\)，有
\[
                       hP_0(E\triangle gE)=o(n).
                                                                    \tag{MA45}
\]
坐标反射已由 §5.1 给出。还须比较两轴对角反射。取一对轴 \(t,x\)，在该平面用周期
\((8,8),(-8,8)\)，其余两边 16。以 \(u=t+x,\ v=x-t\) 作坐标，这是 \(u,v\) 两边均 16 的真实斜圆。原轴读法是 \((8,8),(0,16)\)，因而在不跨该缝的固定小布局上，任意有界联合读数的未归一积分与 \(16^4\) 圆之差为 \(O(1)\)。先由 CP2 去掉沿 \(x\) 的半平移，再用 CP5 改回边长 16。原格分母兼容两套格的偶步。

用 [斜切正核](../../2026-12-13/physical-shift87/DIAGONAL.md) 在 \(u=0\) 和 \(u=8\) 切开。此时两半有分开的内部，跨切口的面按该文的高斯半面分解。令 \(\varrho\) 为 \(u\mapsto-u\) 的局部反射，\(V=\mathbf1_E-\mathbf1_{\varrho E}\)。在原坐标 \((1,1)\) 及 \((-1,-1)\) 读 \(V_+,V_-\)，短记未归一斜积分为 \(I_\angle\)。两处都离切口有正距，反射给 \(I_\angle(V_+V_-)\le0\)，故
\[
        2 I_\angle(V_+^2)\le I_\angle((V_+-V_-)^2)=o(n).
\]
最后一式把同一对读数换回普通圆，用两份各自的平移误差。单份换回即得 MA45 对 \((t,x)\mapsto(-x,-t)\) 成立。配坐标符号变换生成整群，只用固定有限次。这里没有把原方圆上的单根不分隔对角线直接用作反射切口。

取一只宽度 \(l_m\ge r_m\) 的相容小盒，\(l_m\to0\)，在中心
\(l_m(4,8,12,16)\)
放一份 \(E\)，连同它的全部 \(2^4 4!\) 个群像一起要求报告成功。交集记 \(F_*\)。各副本离每个相关坐标或对角切面都有余量。按 MA45 和平移估计，
\(hP_0(E\triangle F_*)=o(n)\)。
在每条原轴及每一对斜坐标上，\(F_*\) 都可沿中心面切成一个半读数及其反射，且关于每个切向反射不变。它的整块支撑直径趋零。可选带宽 \(\Delta_m\downarrow0\) 同时容纳各次切法，必要时斜带宽取固定倍数。所有带核 \(K_*\) 正半定，逐点由该带的普通核支配，包括采用相同半面底测度的斜核。MA24、MA26 的长圆值与原 \(E\) 相同。

### 11.2　带报告的固定形状余项及其增长

在每个固定普通形状上先取
\[
  G_*^\theta(t;\mathbf L)
     =\lim_m\big[ H_{F_*}^{\theta}(t;\mathbf L)-hP_0(F_*)\big],
 \qquad \mathbf L=(X,Y,Z).
                                                                    \tag{MA46}
\]
上标是时间缝处沿三根空间轴平移的周数。保留同一个实际中心和读法，先对可数的有理前缀作共同提取。无缝记 \(G_*\)，无插入的普通聚点仍为 \(G\)。无缝的固定界来自 CP5。沿任一原轴切，带宽趋于零，\(0\le(K_*)_{ii}\le e^{\Delta_m a}=1+o(1)\)。谱顶上极限至多零。固定相容格点处的刻度先由凸性及两侧节点给一致控制，二阶导数按 CP2 的二差与更短时长去尾。因此对于任一轴 \(x\)，
\[
  0\le\partial_x^2 G_*\le\partial_x^2G,\qquad
           \partial_x^2 G_*\text{ 随 }x\text{ 非增}.              \tag{MA47}
\]
第二项亦可由三阶前差的正根贡献趋零得到，因谱顶正部趋零且二阶矩有界。若时间只向其它轴倾斜，沿无缝的 \(x\) 切仍是正核，倾斜留在空间。该空间谱顶以上述无缝谱顶为上端，对 \(x\) 的大整数倍先沿原时间去平移取绝对值，再以整数根次送到无穷即得。故此时 \(\partial_x^2 G_*^\theta\) 仍非负非增。实际相容时长可先沿 \(x\) 取自由弧谱插值，中间有理节点由同格积分认回。

固定时空上，从无缝到有缝的全部差可写为同一非零动量谱上以 \(\chi_i(\theta)-1\) 加权的和。每份权为
\((K_*)_{ii}e^{(t-\Delta_m)\lambda_i}\ge0\)。
故极限后带报告的非零动量测度由普通的逐测度支配。确实先限在有界能窗和有限组标记，系数至多 \(1+o(1)\) 倍的普通权，再用较短时长及 [L5–8](../physical-long120/README.md) 的消混叠去尾。实角的连续性、实际位移的矩上端和各阶紧性均由普通 [D37](../../2026-12-14/physical-double109/THREE.md) 传入，在大时间处也可用时间一的非零动量界。因每根权为非负的实对角元，插入不必与平移交换。

记 \(V=XYZ\)。对 \(X,Y,Z\ge1,\ t>0\)，有
\[
                |G_*^\theta(t;X,Y,Z)|
                       \le C V^2(1+t^2+t^{-6}).                  \tag{MA48}
\]
先证无缝。若一元函数满足 \(0\le g''\le f''\)，在节点 \(1,2\) 以外，\(g\) 与其外割线之差在零与 \(f\) 的相应差之间。先在其它轴取固定节点时对 \(t\) 应用，\(t\in[1,2]\) 用 CP5。再逐轴对 \(X,Y,Z\) 应用，节点间可用更外的固定锚点。每次由普通 \(G\) 的同一增长界支付，割线系数仅一次增长。对有缝部分用上一段的热权支配。若固定的旁观轴小于一，在该轴上改固定锚点，允许常数依赖它。所有上端都在先取 \(m\) 后使用。

特别地，三长边无缝的 \(G_*/V^2\) 有共同极限，等于任一逐次极限。为证，固定其它两轴。若 \(x\ge2\)，写
\[
 \frac{G_*(x)}{x^2}
   =\int_0^1(1-v)\,\partial_x^2G_*(1+v(x-1))\,dv
                                  +O_t((YZ)^2/x).
\]
这里 \(x\) 是第一空间边，省略其余参数。由 MA47–48 在 \(x=1\) 附近的二差及割线给出误差，积分随 \(x\) 非增。其它两轴相同。因此从任一三边同时较大的点向各轴增大，归一值最多上升 \(C_t(X^{-1}+Y^{-1}+Z^{-1})\)。取趋近下极限的点即可证明。按 D38 作逐次极限时，带旁观缝的各步存在性也从 MA47 的非负非增二阶导数及 MA48 得到。这些性质可先写成有限差分，再取每一步的极限。

记无缝共同极限为 \(C_*(t)\)。对于 \(t>1\)，它恰是 MA27 的 \(c_E(t)\)。事实上将 MA46 代入固定立方的 \(D_{F_*}(2R)\)，常数项精确消去。取 \(R\to\infty\) 时，三个六次幂的系数给
\((4^6-9\cdot2^6+8)/3528=1\)，故得到 \(C_*(t)\)。另一方面 PO12 先把固定大档比较到 \(R_j\)，再用 MA6 和 MA26，依次送 \(m\to\infty,\ j\to-\infty,\ R\to\infty\)，得到 \(\rho_{F_*,t}(\mathbb R)/2=c_E(t)\)。实际读法的宽度趋零，故这一步可以在任何固定正 \(t\) 的原格上保留报告。只有 \(t>1\) 处引用移动立方的 MA26。

### 11.3　带插入时重作 D3–8 的入口

这是 MA44 的换轴步骤。给定已按 D38 放开的 \(k=0,1,2\) 根无缝长边，所得函数记 \(G_{*,k}\)。下一根长边为 \(N x\)，\(N\to\infty\)，其余固定空间记 \(S'\)。取旁观角 \(\beta\) 有理，令
\[
 F^A_{N,x}(t,s)=
     \frac{G_{*,k}^{(s/(Nx),\beta)}(t;Nx,S')}{(Nx)^2}.
\]
\(s\) 是实际位移。以下核对 [D1 的证明 §§1–5](../../2026-12-14/physical-double109/README.md) 中受局部权重影响的每一项。若早先的长边仍有限，所有上端先乘这些边的长度平方之积，先取 \(m\) 后按原顺序取这些极限。

**实参数紧性。** 对位移 \(s\) 的连续性由非零动量支配及 D37 给出，时间由 MA48 和二阶导数控制。对 \(x\) 的连续性不能直接把 \(K_{ii}\) 跟随普通有序根传送。于 \(s=0\) 用沿 \(Nx\) 的凸割线即可。固定 \(s\ne0\)，设 \(d\) 为 \(\beta\) 总阶，取 \(j\in d\mathbb N\) 满足 \(j=Nx/|s|+O_d(1)\)。将角换成 \(\operatorname{sgn}(s)/j\)，费 \(O_s(1/N)\)。欲将 \(x\) 换到近邻 \(x'\) 时，两端先共用这个 \(j\)，在新点还原实际位移共付 \(O_s(|x-x'|+1/N)\)。在两端的共同有理角上用整基变换，改沿原来的长轴作时间。新时间为 \(Nx/j\) 或 \(Nx'/j\)，空间含一根纯边 \(jt\)，闭合为沿该边的 \(\pm t\) 及旁观位移 \(\pm\beta\)。因为 \(d\mid j\)，无额外旁观缝留在纯边上。此时只变一个正紧段内的热时长，报告不动。新时间的二阶导绝对值由同截面普通二阶导控制，因与热核交换的平移在联合根基上模为一。由 MA48 和普通差分在稍宽节点处都给 \(O_{s,t}(j^2)\) 的界，割线再给同阶一阶导。除以原先的 \((Nx)^2\)，换时长及外因子总共只付 \(O_{s,t}(|x-x'|)\)。对 \(s\) 在离零正距的紧集可统一，近零直接用位移连续性。由此有实紧段上的共同提取。固定有限 \(N\) 只须在有理节点和相容格步先实施这些变换，以连续性延至实点。

**斜插入和减法。** 仍用 \(u=t+x_{\rm old},\ v=x_{\rm old}-t\)，以 \(N X_0\) 为斜空间周长，斜时间 \(u\)，闭合沿斜空间位移 \(v\)。斜表 \(F^D_{N,X_0}\) 也减去 \(hP_0(F_*)\)，除以 \((NX_0)^2\)。沿 [斜格第二套谱](../../2026-12-13/physical-shift87/SECOND.md)，真实斜步均为两格，按共同分母取点。在斜无缝表上，\(NX_0/u\) 为整数的节点可原样换回有一道平移的原轴表，短边 \(u/2\)、长边 \(NX_0\)，同一 \(F_*\) 保留，MA48 给双侧界。用相邻整数比节点作凸插值，以时间在 \(u/4,u/2\) 附近的两节点作外推，得到 D4 的 \(C(1+u^2+u^{-6})\) 上端。斜谱顶在 \(m\) 的上极限至多零，沿斜时间取空间周长的整数倍，交换斜轴用 SECOND (7) 后由原轴谱顶支付。上述归一误差均先固定有限形状再取 \(m\)，没有把含 \(hP_0(F_*)\) 的项分别取绝对值。

**复上端和位移差。** 两种法向的极限都满足
\[
 \begin{split}
 |F^P_x(z,s)|&\le C(1+|z|^2+(\Re z)^{-6}),\qquad \Re z>0,\\
 |\Delta_j F^{P,\beta}(a)|&\le\Delta_j F^{P,0}(a),\quad
 \Delta_j f(a)=\sum_{l=-j}^j(-1)^l{2j\choose j+l} f(la),
           \qquad j\ge1,\quad P=A,D .
 \end{split}                                                      \tag{MA49}
\]
核对首式，沿 D5 证明分 \(\lambda\ge-1\) 及其余根。无缝读法现在以 \((K_*)_{ii}e^{-\Delta_m\lambda_i}\) 为谱系数。时间 \(1/2,1,3/2\) 的割线和二差给一阶带符号和及二阶绝对和的上端，\(\lambda<-1\) 在时间一的热权也由二差控制。在低段以零点展开时，总系数扣掉 \(hP_0(F_*)\) 为同阶有界，正指数的最大值趋零。因而在复时间低段的常数、一次项和积分余项共付 \(O(1+|z|^2)\)。高段用 \(\Re z\) 的无缝实界减去低段，即得其余费用。以上各项都已除以相应的长度平方。

低段插缝的差只需普通的 \(\sum(1-\Re\chi_i)e^{u'\lambda_i}\) 上端，因为报告权在低段至多 \(1+o(1)\)，且实核使共轭角色对角元相同。原轴用非零动量界，斜轴用 D5 证明取 \(u'=1+o(1)\) 的**普通**准确换基节点。那里原轴时间趋于 \((1+|v|)/2\)，长边平方之比趋于 \((1+|v|)^{-2}\)，恰能支付 MA48 的增长，常数不依赖固定的 \(v\)。无需先有斜标记的局部变化率。于是复紧段有正常族，可保留每个固定实际位移的时间全纯性。MA49 次式在原格上逐根为非负报告权乘
\((2-2\cos(\omega a))^j\)
与旁观角色，减法的常数严格抵消。所有有限差均可用同一实际格步的整数倍。同时，\(F_*\) 的全群镜反保证原轴与斜轴的主位移分别为偶函数，旁观角可以固定。

**几何与解析结论。** 取 \(v<u\)，\(q_0\in d\mathbb N\)，\(q_0=NX_0/(u-v)+O_d(1)\)，令
\(t'=NX_0/(2q_0),\ s'=t'+v,\ u'=2t'+v,\ x'=q_0u'/N\)。
在斜坐标中第二根周期减去 \(q_0\) 倍第一根并补回旁观整圈，得到
\[
 F^D_{N,X_0}(u',v)=\frac{(x')^2}{X_0^2} F^A_{N,x'}(t',s') .
\]
原报告仍在同一局部坐标图，减掉的一项相同。MA49 给内点时间导数控制，于是可以把 \(u'\) 改回 \(u\)。由前面的实紧性、斜偶性和实轴唯一性，取极限后 \(H^P=F^P/t^2\) 满足 D7–8。由于已核对 D5–8 的全部输入，[D9–14 的双变量解析引理](../../2026-12-14/physical-double109/README.md) 适用。它在保持面积和欧氏半径的角变量上，只允许常数和 \(z^2/(1+z^2)^2\) 两项，MA49 的有限差分符号在两套坐标上相反地约束后一项，迫使其为零。无位移极限由 MA47 得到，独立于 \(x\)。故
\[
 \lim_{N\to\infty} F^A_{N,x}(t,s)
      =\frac{t^2}{t^2+s^2}G_{*,k+1}^\beta(\sqrt{t^2+s^2};S').
                                                                    \tag{MA50}
\]
对前面的 \(k\) 条边，各个确切斜节点在它们仍有限时使用，按 D38 的顺序取完极限再送 \(N\)。剩余有理角向实角的延伸只用 D37 于仍固定的空间边。此处没有假设局部插入本身具有连续旋转对称性。

### 11.4　消去零频常数并按质量平方分解

对 \(k=0,1,2\) 顺次用 MA50，在时间 \(t\) 的三根空间轴上保持实际位移 \(\mathbf s\)，得
\[
 \lim_{Z\to\infty}\lim_{Y\to\infty}\lim_{X\to\infty}
 \frac{G_*^{(s_1/X,s_2/Y,s_3/Z)}(t;X,Y,Z)}{(XYZ)^2}
   =\frac{t^2}{R^2} C_*(R),\qquad R^2=t^2+|\mathbf s|^2 .
                                                                    \tag{MA51}
\]
在 \(G_*\) 的有限空间内，只取非零动量权，按同一顺序用热矩紧性抽取联合测度 \(\mathcal M_*\)。由 §11.2 的逐测度支配及 D40，\(0\le\mathcal M_*\le\mathcal M_G^{(3)}\)。具体可按稠密的实时间和有理位移，同时用一条对角列逼近两份逐次极限。非零动量权的尾由普通 D37 和稍短时长控制，普通非零部分的极限即 D40 的整份正测度。

对报告而言，MA51 与该非零部分的 Fourier–Laplace 变换之间至多差一个与 \(\mathbf s\) 无关的常数，可能依赖 \(t\)。不能把零动量行扣掉大基准后的符号看作已知。将二者在 \(\mathbf s\) 的大立方上取均值。右边由 \(C_*(R)=c_E(R)\le C(R)\lesssim R^{-6}\) 于 \(R>1\) 而趋零。非零部分的均值趋于 \(\mathbf p=0\) 的热质量，由普通 D41 的 \(d^3\mathbf p\) 分解及支配，该质量为零。因此上述常数恰为零。特别在 \(\mathbf s=0\) 时得到 \(C_*\) 在 \(t>0\) 的正指数表示，它与 §10.4 的延拓一致。

现在对两份正测度 \(\mathcal M_*,\mathcal M_G^{(3)}-\mathcal M_*\) 分别用 [D19–21](../../2026-12-14/physical-double109/THRESHOLD.md) 和 [D40–42](../../2026-12-14/physical-double109/THREE.md) 的分解。二者在普通能量锥内，均有 MA51 的径向变换，后一份的径向函数为 \(C-C_*\)。沿能量卷积正半轴的 \(r\,dr\) 后，变换只依赖 \(t^2-|\boldsymbol\alpha|^2\)，故各自洛伦兹不变。于 \(u=E^2-|\mathbf p|^2\) 记径向分布为 \(k(u)\)，负半轴延零。对能量作两次分布导数，正性给
\(2k'+4(u+|\mathbf p|^2)k''\ge0\)。在任一紧 \(u\) 窗送 \(|\mathbf p|\to\infty\) 得 \(k''\ge0\)，含零端。积分两次恢复 D41，空间动量积分正是 MA44。分解唯一且线性，故 \(\sigma_E\le\omega_3\)。PO16 的各曲率加和为 \(C\)，正项变换唯一性先给每份能量测度之和，再由 MA44 的唯一性给质量平方测度之和。亦可直接对可数个互斥字母先取有限和，保留普通支配，再送字母数趋于无穷。

### 11.5　逐原子的幂次和导数检验

MA44 给出更强的高能结论。若 \(c_E\not\equiv0\)，取一个有正 \(\sigma_E\) 质量的有界区间。对能量分布求导并只保留该区间，得
\[
       \frac{d\omega_E}{dY}\ge c(E)\,Y^3
                         \quad\text{于全部充分大的 }Y .          \tag{MA52}
\]
这里可取 MA44 的连续密度版本，常数依事件。因此对缩小的活跃报告，MA43 中必有 \(J_E=\infty\)。

还能把所有温度的导数放在同一个正测度上。对 \(z>0\)，
\[
 \boxed{\begin{aligned}
 z^2 c_E(\sqrt z)
  &=\frac{8\pi}{3}\int d\sigma_E(a)
              \int_0^\infty r^4 e^{-\sqrt{r^2+az}}\,dr\\
  &=\frac{\pi}{2}\int_0^\infty v^{-4} e^{-1/(4v)}
                    \int e^{-azv}\,d\sigma_E(a)\,dv .
 \end{aligned}}                                                    \tag{MA53}
\]
首行用 \(t\int e^{-tY}\omega_E([0,Y])\,dY\) 及 \(r^2=t^2(Y^2-a),\ z=t^2\)。次行用
\(e^{-\sqrt x}=(2\sqrt\pi)^{-1}\int_0^\infty v^{-3/2}e^{-1/(4v)-xv}\,dv\)
与高斯四次矩。前式也可从 \(u=1/(2\sqrt v)\) 的高斯积分对 \(\sqrt x\) 求导得到。因为 \(\sigma_E\le\omega_3,\ \omega_3([0,a])\lesssim a\)，零点无质量。活跃时 MA53 的每阶完全单调符号均严格。特别有
\[
   -t c'_E(t)>4c_E(t),\qquad
   \lim_{t\downarrow0}t^4 c_E(t)=64\pi\,\sigma_E([0,\infty))>0.
                                                                    \tag{MA54}
\]
极限可为无穷。结合 MA33、MA35，在 \(t>2\tau\ge2\) 得
\[
 \begin{aligned}
  p_E d(\tau)^2&>[4(1-\tau/t)^2-1]\,2c_E(t),\\
  \inf_z\int |x-z|(d(\tau)-x)\,d\nu_{E,t}(x)
                       &>4(1-\tau/t)c_E(t).
 \end{aligned}                                                     \tag{MA55}
\]
第二行亦适用于 \(1\le\tau<t\)。这些是对同一原子的检验，没有把其它原子的曲率算入右端。只需 \(t>1\) 的实测值时无需作零端延拓。

**与 §9 的严格性例相容。** MA38 的两份曲率甚至通过 MA44。要检验 \(e^{-t}t^{-6}\) 的质量平方测度受 \(t^{-6}\) 那份支配，只须比较能量累积量 \((Y-1)_+^6/720\) 和 \(Y^6/720\)。在 \(u=Y^2\) 及除掉 \(Y\) 后，同常数下比较
\(\phi_1(u)=(\sqrt u-1)_+^6/\sqrt u,\ \phi_0(u)=u^{5/2}\)。
有
\[
 0\le\phi_1'''(u)=\frac{15}{8\sqrt u}(1-1/u)_+^3
                  \le\frac{15}{8\sqrt u}=\phi_0'''(u).
\]
由 MA44 的 Abel 反演，质量平方密度正比于
\(\int_0^a(a-v)^{-1/2}\phi_i'''(v)\,dv\)。
确实先对核 \((u-a)_+^{3/2}\) 求两次导数，再卷积 \(u_+^{-1/2}\)，后者与自身的卷积为 \(\pi\mathbf1_{\{u>0\}}\)，且 \(\phi_i''(0)=0\)。所以两份曲率 \(t^{-6}(1/8\pm e^{-t}/16)\) 都有非负的 MA44 分解，仍然违反 MA31。此例检验的是这些具体的必要条件之间的关系。

## 12　可直接测的多温度判据

本节用于 §11 的 PO16 大原子。把可数个字母合成任一有限分组，允许只取若干大原子并把余者合成一项。令
\[
 K_t(a)=\frac{32\pi}{t^4}\int_0^\infty x^2
           \exp\{-x-at^2/(4x)\}\,dx,\qquad
 B_b(t)=c_b(t)/C(t).
\]
这是 MA53 中 \(x=1/(4v)\) 的换元。每个分组的读法都是同一份与温度无关的分配
\[
  c_b(t)=\int f_b(a)K_t(a)\,d\omega_3(a),\qquad
      f_b\ge0,\quad \sum_b f_b=1\quad(\omega_3\text{ 几乎处处}).
                                                                    \tag{MA56}
\]
\(f_b=d\sigma_b/d\omega_3\) 是质量平方上的权重。\(B_b(t)\) 是分担的曲率比例，和在普通圆上报该字母的质量 \(p_b\) 含义不同。

### 12.1　两温度时只须裁一端

设 \(t'>t>1\)，置
\[
 P_t(da)=K_t(a)d\omega_3(a)/C(t),\qquad
 H_{t,t'}(u)=\int f_u(a)\,P_{t'}(da),\quad 0\le u\le1.
\]
\(f_u\) 从最小的 \(a\) 向上截取 \(P_t\) 质量 \(u\)，若边界有原子只取合适的比例。则
\[
 \boxed{\quad
  1-H_{t,t'}(1-B_b(t))\le B_b(t')
                        \le H_{t,t'}(B_b(t)).
 \quad}                                                          \tag{MA57}
\]
甚至任意字母集的曲率之和都同时满足。证明 \(K_{t'}(a)/K_t(a)\) 随 \(a\) 严格递减即可。令
\(g(z)=\int_0^\infty x^2 e^{-x-z/(4x)}dx\)，
按被积函数归一取 \(E_z\)。对 \(x^3 e^{-x-z/(4x)}\) 积分求导给
\[
   -z(\log g)'(z)=E_z X-3,\qquad
   \frac{d}{dz}E_z X=\tfrac14(E_z X\,E_z X^{-1}-1)>0 .
\]
故 \(g(t'^2 a)/g(t^2a)\) 严格递减。将似然比减去截点处的值，乘 \(f_b-f_{B_b(t)}\) 后两侧均非正，积分即得上端。对补集用上端给下端。MA57 在 MA56 的两项分配问题上可取到，由端部截取给出。

### 12.2　多温度不必先猜分配函数

取有限个 \(t_i>1\)。表 \((c_b(t_i))\) 有 MA56 形式，当且仅当对任意实矩阵 \(A=(A_{bi})\)
\[
 \boxed{\qquad
   \sum_{b,i}A_{bi}c_b(t_i)\ \le\
          \int\max_b\left(\sum_i A_{bi}K_{t_i}(a)\right)
                           \,d\omega_3(a).
 \qquad}                                                         \tag{MA58}
\]
必要性按每个 \(a\) 的凸组合。反向，将底测度换成有限的 \(\sum_i K_{t_i}\,d\omega_3\)。单纯形值函数族在 \(L^\infty\) 的弱星拓扑下紧且凸，各有限读数连续。故所有可能的表形成有限维紧凸集。其在 \(A\) 上的最大值逐点取最大项得到，平局用固定次序。由分离即得充分性。可只测有理矩阵。这里的充要只针对 MA56 这张有限表，尚须另验 MA31 等真实周期要求。

## 13　把整数覆盖留到质量平方这一层

§8 只用短轴能量。§11 的缩小报告还能追踪真实空间动量，因而得到更细的正性。记 \(S_j\sigma\) 为 \(a\mapsto j^2a\) 的推前。则
\[
 \boxed{\begin{aligned}
 \Pi_E&=\sum_{j\ge1}\mu_{\rm ar}(j)j^{-6}S_j\sigma_E\ \ge0,\\
 \sigma_E&=\sum_{j\ge1}j^{-6}S_j\Pi_E,\qquad
              \sigma_E(j^2 A)\ge j^{-6}\sigma_E(A).
 \end{aligned}}                                                    \tag{MA59}
\]
这里的 \(\Pi_E\) 是测度，和 MA19 中的中心投影分开。式中六次幂含三维动量及能量换元的四次幂和报告曲率的二次幂。只对 MA36 的能量变换作形式上的质量反演，不能保证 MA59 的符号。

### 13.1　同一份报告，既有有理角又有固定位移

取正整数 \(b\ge2,\ (k,b)=1\)，在 MA51 第一根长轴上将角改成 \(k/b+s_1/X\)，其它两角不变。则
\[
 \lim_{Z\to\infty}\lim_{Y\to\infty}\lim_{X\to\infty}
 \frac{G_*^{(k/b+s_1/X,s_2/Y,s_3/Z)}(t;X,Y,Z)}{(XYZ)^2}
   =\frac{t^2}{b^2 R^2} c_E(b R),
 \qquad R^2=t^2+|\mathbf s|^2 .                                   \tag{MA60}
\]
右边用 §11.4 的 \(t>0\) 变换。先设 \(s_1>0\)，两旁观角 \(\beta\) 为有理数，总阶 \(d\) 与 \(b\) 互素。仿 [D35](../../2026-12-14/physical-double109/WINDING.md)，取
\[
 q\in d\mathbb N,\qquad kq\equiv-1\bmod b,\qquad
 q=X/(b s_1)+O_{b,d}(1),\qquad a=(kq+1)/b.
\]
中国剩余定理保证可取，\(a/q=k/b+1/(bq)\) 的实际位移误差 \(O(1/X)\) 由 D37 支付。角为 \(a/q\) 时，沿第一空间轴切作时间。新纯边是 \(qt\)，旁观角走 \(q\) 次恰好闭合。新时间为 \(X/q\)，沿 \(qt\) 位移 \(bt\)，旁观角 \(b\beta\)，因为 \(ab\equiv1\bmod q\)。保持同一报告以后，MA50 给除以 \(X^2\) 的极限
\[
    \left(\frac{t}{b s_1}\right)^2
       \frac{s_1^2}{s_1^2+t^2}\,
          G_{*,1}^{b\beta}(b\sqrt{t^2+s_1^2};Y,Z).
\]
第一因子是新旧长边平方之比。固定 \(Y,Z\) 时，可用总阶与 \(b\) 互素的有理旁观角逼近任意实角。位移误差用这两根仍固定的边的 D37 支付。于是可代回 \(\beta=(s_2/Y,s_3/Z)\)，再按 MA50 放开两边。负 \(s_1\) 时同时反射第一轴及 \(k\) 的符号，零值用位移连续性。由此得 MA60。

### 13.2　先投频率，再用正锥分解

固定 \(L_J=\operatorname{lcm}(1,\ldots,J)\)，\(J\ge2\)。把 MA60 与 \(b=1\) 的 MA51 按 §8 频率一投影相加。记 \(\mathcal T_b\) 为 \((E,\mathbf p)\mapsto (bE,b\mathbf p)\) 的推前，得到
\[
          \sum_{b\mid L_J}\mu_{\rm ar}(b)b^{-2}
                    \mathcal T_b\mathcal M_*\ \ge0.               \tag{MA61}
\]
逐步说明符号。在原格上沿短轴切开，先投第一位空间频率 \(1\bmod L_J\)，再插固定位移。报告核在联合根基上的对角元非负，角色来自所保留的那根真实动量。投影消去零行和整个 \(hP_0(F_*)\)。对每个固定 \(J\) 乘回 \(L_J\) 后，热矩紧性仍由 \(L_J\) 倍的非零动量热权控制。故逐次极限是正测度，全部实位移的变换由 MA60 认出为 MA61 左边。

写 \(\mathcal M(\sigma)\) 为 D41 的径向测度。将 \(d^3\mathbf p\) 与连续能量项、曲线项分别换元，得
\(\mathcal T_b\mathcal M(\sigma)=b^{-4}\mathcal M(S_b\sigma)\)。
MA61 先只给质量平方**有符号**组合的联合测度非负。按 §11.4 的 \(k''\) 证明，任何这样的非负联合测度在作能量卷积后都有 \(k''\ge0\)，因此有限组合
\(\sum_{b\mid L_J}\mu_{\rm ar}(b)b^{-6}S_b\sigma_E\)
本身为非负测度。由 \(\sigma_E([0,H])\le C H\)，每一项在固定窗上至多 \(C H b^{-8}\)。送 \(J\to\infty\) 并作绝对收敛的除数反演，得 MA59。§9 的两份曲率仍通过该式，因为 §11.5 的反演给出两份密度分别夹在普通平坦密度的 \(1/16\) 和 \(3/16\) 之间，\(3\sum_{b\ge2}b^{-8}<1\)。

对 PO16 的全部字母可写 \(\Pi_{\rm tot}=\sum_b\Pi_b\)，取 \(\omega_3\) 的同一反演即得 \(\Pi_{\rm tot}\)。故 MA58 还能使用替换
\[
       d\omega_3\ \mapsto\ d\Pi_{\rm tot},\qquad
       K_t(a)\ \mapsto\ \sum_{j\ge1}j^{-6} K_t(j^2a)
                    =\sum_{j\ge1}j^{-2}K_{jt}(a).
                                                                    \tag{MA62}
\]
这次先给各原始质量分组，再按同一分组恢复其所有重复项。MA58 的分离证明原样成立。

### 13.3　质量平方的重复窗口和零端的半次幂

活跃时 \(\Pi_E\ne0\)，且零点无质量。令 \(M_{5/2}=\int a^{5/2}\,d\Pi_E(a)>0\)，允许无穷。由 MA59 立即有
\[
 \begin{gathered}
  \int a^{5/2}\,d\sigma_E(a)=\infty,\qquad
  \liminf_{R\to\infty}R^{5/2}\sigma_E((R,\kappa R))
        \ge\frac{1-\kappa^{-5/2}}{5}M_{5/2}\qquad(\kappa>1).
 \end{gathered}                                                    \tag{MA63}
\]
第一式的正项系数是 \(\sum j^{-1}\)。第二式在固定 \(a>0\) 上将
\(R^{5/2}\sum_{R<j^2a<\kappa R}j^{-6}\)
作 Riemann 求和，再用 Fatou。特别地，任一活跃报告都不可能只分到有上界的一段质量平方。

令 \(g_E(z)=z^2c_E(\sqrt z)\)。MA53 给
\(g_E''(0+)=2\pi\int a^2\,d\sigma_E(a)\)。
若该值有限，则还有
\[
 \boxed{\quad
    \lim_{z\downarrow0}
        \frac{g_E''(0+)-g_E''(z)}{\sqrt z}
                    =\pi^2 M_{5/2}>0 .
 \quad}                                                          \tag{MA64}
\]
确实将 MA59 代入 MA53 的二阶导数差，所得商为
\[
  \frac{\pi}{2}\int v^{-3/2}e^{-1/(4v)}\,dv
          \int a^{5/2}
             \left[\sum_{j\ge1}\sqrt{avz}\,
                     \frac{1-e^{-j^2 avz}}{j^2 avz}\right]
                       d\Pi_E(a),
\]
其中内积分仍依赖外层变量 \(v\)。方括号是递减函数
\((1-e^{-u^2})/u^2\)
的右端 Riemann 和，受积分 \(\sqrt\pi\) 支配且趋于该值。外积分权本身积分为 \(2\sqrt\pi\)。有限 \(M_{5/2}\) 用支配收敛，无穷时用 Fatou，得到 MA64。故若某个缩小报告的 \(g_E''\) 在零端有限且变化为 \(o(\sqrt z)\)，该报告的曲率必为零。这里和 MA43 一样，零端属于极限变换。

## 14　独立复算与仍需核验的原场条件

在项目根可运行以下命令，只用 Python 标准库，默认不读其它文件也不写缓存。第二行另查本文的相对链接、公式编号和分隔符。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-mass148/check.py
python3 -I -B math_tools/handoffs/2026-12-15/physical-mass148/check.py --links
~~~

[check.py](check.py) 用整数和有理数作有限检查。

* 独立展开 MA13 的二阶差及平方，检查低阶矩消去、六项符号和 Cauchy。取 \(n=k^2\)，在 \(e^z=1\pm1/k\) 处各放 \(n^2\) 个根，再试加 \(n\) 个 \(17/16\) 的分离根。用 \(k=16384\) 时，保留窄窗和全表的有效根数各除 \(n\) 取整为 \(536869914,7567\)。这是检查裁剪效果的代数表。
* 在等自旋权二、异自旋权一的二维有限圆上，标记一只四角全正的方格。直接枚举、沿时间切、改沿覆盖后的空间方向切，六格乘两格的六种真实缝权均为
  \(49916416,39061504,34157824,33316864,34157824,39061504\)。
  既约分母为六时，标记本身跨过新缝，也按实际坐标计入。还检查短轴频率的 Hankel 正性、三步周期的重复标记、MA23 与不交换的 MA28。
* 单独枚举两条斜周期为 \((2,2),(-2,2)\) 的八点圆。偶奇斜片转移和原轴枚举给普通权 \(271618\)，镜反成对标记权 \(107617\)。另查四维 384 个群像沿 16 个镜面均成对，以及 MA60 的 312 组整基、旁观分母和面积因子。
* MA38 的跳跃用指数的有理上下多项式定位同一分位数，伸缩违例差为 \(969/8000\)。检查带移位密度的反演、MA39–41 在 \([1,2]\) 均匀原始测度上的窗口、MA53 的系数和 §11.5 的 Abel 反演符号。对单位质量平方的原始点测度，复算 MA59–64 的有限除数和、二阶与 \(5/2\) 阶矩系数、相对窗口和半次幂下端。
* MA57–58 另以三温度、四个有序节点的有理概率表校验。各行乘 40 后为
  \((4,8,12,16),(16,12,8,4),(27,9,3,1)\)。
  同一字母的候选三次观测 \((3,7,3)/40\) 严格落在每一对 MA57 的允许区间内。取该字母的三项系数 \((-1,1,-1)\)，其余系数全零，MA58 左边 \(1/40\)，右边零。这个例子只区分有限分配的两种检验，未要求表的行是实际的 \(K_t\)。

有限计算不验证无穷取限、全纯延拓或 Wilson 历史是否满足反设。用于原场时，可先按 MA13 测六个时长，另在同一批局部报告上检查 MA21，再比较 MA31 的分位数及 MA58、MA62 的有限温度费用。MA44 以后的三维结论需要缩小支撑和两套真实反射，固定宽度的单次局部读数只有前面各节的相应结论。所有宽度和温度的使用仍受 §9.2 的三类物理反查限制。

