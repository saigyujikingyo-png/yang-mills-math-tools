# 过单位边界的纵角环带上，三根真整数的联合总变差

2026-12-31。条件稿。以下原件均在 `math_tools/handoffs` 下，未标日期的目录属 `2026-12-15`。沿 #326 `physical-diaglaw326/Twist.md` §1 和 #277 `physical-peakrelay277/README.md` A277.1–9，固定同一普通 S1 历史和全零堆积反设选出的峰层。固定充分大的整数 \(m\)，\(a=A(1)\to 1/m>0\)，\(Y/T\) 在固定正紧段，\(x=1+v/T\)，\(|v|\le v_0\)，\(P=xY\)。四维各向同性基本表示 \(SU(2)\) 原 Wilson 面权，正边概率 Haar、逆边取逆，每正面一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)，保留真实时间键、完整 Gauss 迹、指定支撑相、通量、真平移、正整数重数、普通正核及上游斜切的同奇偶层两步正核与半面高斯。每张表按实际四体积乘同一密度减法，同层平台 \(h\) 共同。

记 \(e(u)=\exp(2\pi i u)\)，\(S w=P\)。用零空间缝的普通表
\[
 F_{S,w}(\alpha,\omega)=e^{-aP}\left[
 \sum_i e^{w\mu_i(S)}e(k_i\alpha+\ell_i\cdot\omega)-h\right],
 \qquad F=F_{Y,x},\quad C=F_{\sqrt P,\sqrt P}(0,0).
\]
\(\mathrm A\) 范数取全部 Fourier 系数的绝对和。固定 \(D>1\)，\(L=\log Y\)。允许 \(r=r_Y\) 和光滑函数 \(\phi=\phi_Y\) 逐层运动，满足
\[
 L^{-1}\le r\le D-1,\qquad \operatorname{supp}\phi\subset
 \{t:1+r\le |t|\le D\},\qquad
 \|\phi^{(j)}\|_\infty\le C_j L^j\quad(j\ge0).
\]
则
\[
 \boxed{\quad
 \left\|\sum_{n\in\mathbb Z}\phi(Y(\theta+n))
               [F(\theta,\omega)-C]\right\|_{\mathrm A(\mathbb T^3)}
       \ll_D Y^{-r}.\quad}                                      \tag{S1}
\]
常数允许依赖预定紧段、\(m\) 和有限个 \(C_j\)。特别，固定 \(r=\epsilon>0\) 即有 \(O(Y^{-\epsilon})\)，\(r\log Y\to\infty\) 也给 \(o(1)\)。这里使用光滑窗，直接乘区间示性函数可能破坏连续性。

只证正段。负段用 \(F(-\theta,\omega)=\overline{F(\theta,-\omega)}\)。每个有限物理前缀先对齐有理形状、角分母、整步及偶步，沿原提取加细、扩盒，取同一实表，再升物理层。可数菜单取共同有限前缀。下文所有比较在同一物理层，常数 \(C\) 始终保留该层真值。

## 1　用同一张普通表的两道时间缝消去整条平凡行

取固定 \(A>D+5\)。由 #325 `physical-twoarc325/Quant.md` (Q3) 可固定充分大的整数 \(B\)，使在 \(1\le t\le D+1\)，\(S=P/t\) 上
\[
 F_{S,t}(1/B,0)=F_{Bt,S/B}(1/B,0)= C+O(Y^{-A}).                \tag{S2}
\]
换轴取周期 \((t,S/B),(0,S)\)，后列换为 \(B\) 倍前列减后列，再交换坐标。新两长 \(Bt,S/B\) 均超出 (Q3) 下端，实际面积仍为 \(P\)。这一步允许原来的 \(t\) 接近一。

记 \(p=(k,\ell)\in\mathbb Z^3\)，\(p_i(S)=(k_i(S),\ell_i(S))\)，\(d_i(S)=aS-\mu_i(S)\ge0\)。对 \(p\ne0\)，置
\[
 w_p(t)=\sum_{i:(k_i,\ell_i)=p} e^{-t d_i(P/t)},\qquad
 G_t(\alpha,\omega)=\sum_{p\ne0}w_p(t)
       [e(k\alpha+\ell\cdot\omega)-e(k/B)] .                     \tag{S3}
\]
\(G_t\) 精确等于 \(F_{P/t,t}(\alpha,\omega)-F_{P/t,t}(1/B,0)\)。故 \(p=0\) 的所有根及平台都已相消，不用对平凡行随空间的变化求导。由 #325 `One.md` (L1) 和 #322 `physical-hardzero322/Shortfilter.md` (5)–(6) 在 \(x=1\) 取三整数全零的删集，对所有 \(S\asymp Y\) 一致有
\[
 d_i(S)\ge \log S-O(1)\quad(p_i\ne0),\qquad
 \sum_{p_i\ne0}e^{-d_i(S)}\ll 1,\qquad
 \sum_{p_i\ne0}e^{-u d_i(S)}\ll_D Y^{-(u-1)}
             \quad(1\le u\le D+1).                              \tag{S4}
\]
最后一步由前两条逐份延时。每个 \(S/T\) 都在预先稍扩大的固定正紧段，(L1) 只用在普通表上。没有对未扣平台的全迹取常数上界。

## 2　有限角色比较怎样给出逐真整数的共同上端

据 #308 `physical-rootmarks308/Transfer.md` (5)–(6) 和 #326 `Lift.md` §2，在每个固定群 \((Q^{-1}\mathbb Z/\mathbb Z)^3\) 的**每个限制角色内**按 \(d\) 升序计重，同序项在实 \(S,S'>1\) 满足
\[
 R^{-1}d(S)\le d(S')\le R d(S),\qquad
 R=\max\{(S-1)/(S'-1),(S'-1)/(S-1)\}.                            \tag{S5}
\]
这里可在 Transfer 取 \(\tau=g=1\)、斜率 \(a\)。确实，任一有理 \(\eta>0\)、整 \(j\ge1\) 及 \(\Re s>1\)，无插入总行有
\[
 |e^{-asj\eta}Z(j\eta,s)|\le e^{-a\Re s\,j\eta} Z(j\eta,\Re s)
                     \le e^{-a\Re s\,\eta} Z(\eta,\Re s).
\]
第一步按 \(s\) 作热时，第二步由普通压强逐轴非增。总行控制全部有限角色的无零单位盘，常数与 \(Q\) 无关。复数只用于标量谱比较。

取 \(B_0=4D+8,\ c_0=1/(4B_0),\ \rho=c_0/L\)。以任意 \(t_*\in[1+r,D+\rho]\) 为中心，\(S_*=P/t_*,\ v_*=t_*-B_0\rho\ge1\)，设
\[
 b_{*,p}=\sum_{i:p_i(S_*)=p}e^{-v_*d_i(S_*)}.
\]
对 \(|t-t_*|,|s-t_*|\le2\rho\) 和 \(p\ne0\)，有
\[
 \boxed{\quad
 0\le w_p(t)\le b_{*,p},\qquad
 |w_p(t)-w_p(s)|\ll_D \rho^{-1}|t-s|\, b_{*,p},\qquad
 \sum_{p\ne0} b_{*,p}\ll_D Y^{-(t_*-1)}.\quad}                    \tag{S6}
\]

先把 \(w,b\) 的标签条件 \(p_i=p\) 换成模 \(Q\) 同余。每张表都用同一有理平移群和本表自身的空间列系数。因 \(t,s\in[1,D+1]\)，充分晚时 \(P\ge 2(D+1)\)。若 \(t\ge s\)，则 \(R(P/t,P/s)=1+P(t-s)/[s(P-t)]\le1+2|t-s|\)，反向同理。在该有限角色内对同序一份写 \(d_*=d(S_*)\)，由 (S5)
\[
 t d(P/t)\ge \frac{t_*-2\rho}{1+4\rho}d_*\ge(v_*+\rho)d_*,
 \qquad |t d(P/t)-s d(P/s)|\ll_D |t-s|d_* .
\]
缺位的零权精确匹配。用 \(d_*e^{-\rho d_*}\le1/\rho\) 并逐份相加得到前两条的有限群版。按 `2026-12-13/physical-shift87/READOUT.md` §3，普通表的联合标记是真整数。固定本层与这三只长度，对每一只表，模 \(Q\) 同余的正权和在 \(Q\to\infty\) 趋于指定真行的正权和，因为该层正时迹可和，且每个不同整数最终都被排除。对任一指定 \(p\ne0\)，晚于某个 \(Q\) 时限制角色也非平凡。这样前两条逐行成立，无须在不同 \(Q\) 上保持逐根配对。最后由 (S4) 和 \(Y^{B_0\rho}=e^{1/4}\) 得第三条。整个论证对任两实点成立，故每行在该段上确为 Lipschitz 函数。

## 3　倒数网节点的两端去混叠

对整数 \(q\asymp Y\) 置 \(t_q=Y/q\in[1,D+1]\)。在 \(\omega\in G_q=(q^{-1}\mathbb Z/\mathbb Z)^2\) 上，
\[
 F(1/q,\omega)=F_{qx,t_q}(1/q,\omega).                            \tag{S7}
\]
这是 #325 `Narrow.md` (11) 在分子一的情形。取 \(E=(x,t_q,\omega), E'=(0,Y,0)\)。第二列换为 \(qE-E'=(qx,0,q\omega)\)，减去两横整周后为 \((qx,0,0)\)。换轴后第一列 \((t_q,x,\omega)\) 的空间列系数恰为 \((1/q,\omega)\)。两次都以 \(e^{-aP}\) 归一。先在相容有理长度上读，实长在本层保持 \(1/q,\omega\) 固定，由 Transfer (6) 逐有限角色的连续性和稍短热时的可和尾得到。此处 \(q\) 在该前缀固定。

给定真横行系数 \(c_\ell\) 与 \(c'_\ell\)，若两迹在 \(G_q\) 相等，则各自模 \(q\) 同一余类的系数和相等。取 \(K=\lfloor(q-1)/2\rfloor\)，内行模 \(q\) 互异，每个外行最多污染一只内行。故
\[
 \sum_\ell|c_\ell-c'_\ell|\le
      2\sum_{|\ell|_\infty>K}(|c_\ell|+|c'_\ell|).                \tag{S8}
\]
偶 \(q\) 的两只半周边界均在外部。两边都用 #308 `Thermal.md` (I6)。原表因 \(Y[A(x)-ax]=O(1)\)，归一横 \(2j\) 矩至多 \(C_j Y^j\)。第二张表由 \(t_q\ge1\) 和 \(d_i(qx)\ge0\) 比到一时，同样至多 \(C_jY^j\)。所以取 \(j>A\)，(S8) 为 \(O(Y^{-A})\)。联用 (S2) 得
\[
 \|F(t_q/Y,\cdot)-C-G_{t_q}(t_q/Y,\cdot)\|_{\mathrm A(\mathbb T^2)}
       \ll Y^{-A}.                                                \tag{S9}
\]

## 4　网间只对固定谱插值

给定 \(1+r\le t\le D\)，取固定整数 \(N>2A+4\)，令 \(q_i=\lfloor Y/t\rfloor-i\)，\(0\le i<N\)。节点 \(s_i=Y/q_i\ge t\)，到 \(t\) 距离至多 \(C_{D,N}/Y\)，相邻距离至少 \(1/Y\)。Lagrange 求值权绝对和有固定上端。由 (S6) 以 \(t_*=t\) 代入 (S9)，把 \(G_{s_i}(s_i/Y,\cdot)\) 改为 \(G_t(s_i/Y,\cdot)\)，每点在横 A 范数只付 \(O_D(Y^{-r}L/Y)\)，常数亦可依赖 \(N\)。

现在 \(u\mapsto F(u/Y,\cdot)-C-G_t(u/Y,\cdot)\) 的两张谱都固定。按 #320 `physical-subarc320/Full.md` (F1) 截至 \(K_*=C_A Y^{3/2}\sqrt L\)，在横 A 范数的误差可取 \(O(Y^{-A})\)。冷表仍以一时同归一权上控，\(P/t\asymp Y\)。截止内 \(N\) 阶导数上端为 \(C_N(K_*/Y)^N\)，用非零纵行权的常数界，纵零项精确再现。逐项插值余项加总至多 \(C_{D,N}(K_*/Y^2)^N=O(Y^{-A})\)。因此
\[
 \sup_{1+r\le t\le D}
 \|F(t/Y,\cdot)-C-G_t(t/Y,\cdot)\|_{\mathrm A(\mathbb T^2)}
 \ll Y^{-A}+Y^{-r}L/Y.                                          \tag{S10}
\]
这里纵相位保持 \(k u/Y\)，没有对移动空间的谱作高阶求导。

## 5　联合 Wiener 范数

记 \(W(\theta)=\sum_n\phi(Y(\theta+n))\)，只考虑正段。先控 \(\phi(t)G_t(t/Y,\omega)\) 在 \(t=Y\theta\) 的周期化。用中心 \(t_j=1+r+j\rho\)，\(0\le j\le\lceil(D-1-r)/\rho\rceil\) 的光滑单位分解，支撑 \(|t-t_j|\le\rho\)，一阶导数 \(O(1/\rho)\)。可取整格上一个固定单位分解缩放，丢去与支撑不交的项。对每个中心及每个 \(p\ne0\)，分片函数乘 \(\phi(t)w_p(t)\) 后按 \(t=Y\theta\) 周期化，记为 \(a_{j,p}\)。由 (S6) 有
\[
 \|a_{j,p}\|_\infty+(\rho/Y)\|a'_{j,p}\|_\infty\ll b_{j,p},
 \qquad |\operatorname{supp}a_{j,p}|\le 2\rho/Y .
\]
一阶导取弱导数。Cauchy 和 Parseval 给
\[
 \|a_{j,p}\|_{\mathrm A(\mathbb T)}
 \le \left(\sum_n(1+(n\rho/Y)^2)^{-1}\right)^{1/2}
 \left(\|a_{j,p}\|_2^2+(\rho/(2\pi Y))^2\|a'_{j,p}\|_2^2\right)^{1/2}
 \ll b_{j,p}.
\]
每一项乘 \(e(k\theta+\ell\cdot\omega)\) 只平移真整数，另项乘 \(e(k/B)\) 只改常相位。由 (S6)，周期化后的 (S3) 乘窗记作 \(V\)，满足
\[
       \|V\|_{\mathrm A(\mathbb T^3)}
       \ll \sum_j Y^{-(t_j-1)}\le Y^{-r}/(1-e^{-c_0})
\]
其中最后一步的固定常数并入前一不等式。

对 \(W(F-C)-V\) 的每个纵频，(S10) 与窗长给横绝对和至多 \(C_D Y^{-1}(Y^{-A}+Y^{-r}L/Y)\)。在 \(|k|\le2K_*\) 总计
\[
 O_D\big(Y^{1/2-A}\sqrt L+Y^{-r-1/2}L^{3/2}\big)=o(Y^{-r}).
\]
外段仅须估 \(W(F-C)\)。由 #322 (5)–(6) 取三整数全零的删集及 #325 (Q1)，\(\|F-C\|_{\mathrm A(\mathbb T^3)}=O(1)\)，其纵外尾由 (F1) 支付。又 \(\widehat W(n)=Y^{-1}\widehat\phi(n/Y)\)，故 \(\|W\|_{\mathrm A}\ll L^2\)，\(|n|>K_*\) 的尾至多 \(C_J L^J(Y/K_*)^{J-1}\)。取 \(J>2A+4\) 并做一次卷积，外段亦为 \(o(Y^{-r})\)。这证明 (S1)。

## 6　接口、量词和对照

若已由 #326 `Twist.md`、`Net.md`、`Joint.md` 取得固定大窗 \(\chi_D\) 外的联合界 \(O(Y^{-\sigma})\)，约定 \(\chi_D=1\) 于 \(|t|\le D/2\)，支撑于 \(|t|\le D\)，则可换成在 \(|t|\le1+r\) 等于一、在 \(|t|\ge1+2r\) 等于零的光滑窗 \(\chi_r\)，其中 \(1+2r<D/2\)，过渡段取固定光滑剖面缩放到宽 \(r\)。两窗之差满足 (S1) 的假设。因此新窗外为 \(O(Y^{-\sigma}+Y^{-r})\)。这里未给 \(r\log Y=O(1)\) 时的趋零结论，也没有将无速率极限主项代入反演。

沿 #277 `REDTEAM.md` §2，保留三类物理边界。紧 \(U(1)\) 的平坦角及通量须另计，三色 Maxwell 在 \(x=Y\) 时纵模 \(YE=2\pi\)，固定横宽后放长 \(x\) 的极限另计。Banks–Zaks 或热边界 \(\mathcal N=4\) 若同比放大时固定形状热表有界，就缺少发散热秩前件，积去物质后的正核也需独立核验。固定物理临界短周期 \(Z_c=1/T_c\) 再扩其余三向的 Ising 型临界不在该限序内。本文没有核实上游 S1、原格物理输入及堆积反设，未排除平台的全零堆积，未证明指定相或全相质量隙。

## 7　有限复算

在本目录运行 `python3 -IB globalcheck.py`。标准库脚本共通过 71,579 项核验。

* 两次商格读法包括 657 组带横周的倒数网换基、2,628 组固定纵缝比较。
* 18 组分段起点、1,800 组伸缩比、59,400 份有限余类内有重合及交叉的同序根比较、180 组真整数行恢复。此处测试谱取 \(d(S)=d_*[(S-1)/(S_*-1)]^j\)，\(j=-1,0,1\)，可恰取 (S5) 的两侧边界。
* 1,140 组横向余类相等、1,140 组两侧外尾不等式及 38 组偶数半周边界。另核对 48 组倒数网间距和 768 个插值再现及首个余项。以上全部用整数或有理数。
* 12 组有限循环群的一阶差分 Parseval 与 Cauchy 检查、3,750 个相位平移及常相位扣除的 Fourier 系数，使用复浮点交叉核验。

脚本不检验全纯延拓、无限谱、渐近估计或原 Wilson 历史的物理前件。
