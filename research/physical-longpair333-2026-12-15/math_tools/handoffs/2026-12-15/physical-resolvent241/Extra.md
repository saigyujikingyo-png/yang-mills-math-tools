# 第 241 轮补篇　只在一段时间内放置同高矩形

2026-12-27，式号 RSE。沿用[正文 RSV](README.md) 的格、两轴首根归一、物理合取和限序。[离线复算](check.py)

在时间圆上取连续 \(p\) 个高 \(h\) 的带，\(p\ge2,\ ph<4\)。把首末两片完整给出，只在 \(p-1\) 张内片留口。这样每个真实开积分都有**完全相同的格高**，即使该格高不能整除时间圆。下端每列计 \(p-1\) 份，矩形上端计 \(p\) 份。这个差额允许自由选 \(p\)，有两个用途。

* 在宽 \(L\) 的圆上，固定任意 \(d>0\) 和偶数 \(q\ge2\)，当 \(h\le4/(A_0L)\) 且 \(L\) 充分大时，RSV26 的 \((1-1/q)\Gamma L-O_{q,d}(1)\) 下端成立。所用的 \(p\) 可以随 \(L\) 预定。
* 给 \(0<2g<T,\ 0\le a<T-2g,\ L\ge4T\)，仍要求 \(h\le4/(A_0L)\)。把错开的矩形之间的原传递分给相邻的两只矩形，得到
\[
 \boxed{\displaystyle
 \liminf_*\log[(b+1) B_{T,a}(U)]
       \ \ge\ \Gamma L-O(\sqrt{LT}+1).}
 \tag{RSE1}
\]
这里 \(U=\mathcal L_g(D)\)，\(B_{T,0}=B_T\)。任意符合 RSV9 可积性和逐底普通秩条件的上包 \(D_f\ge K_f\) 都适用。取 \(h=4/n,\ L=\lfloor n/A_0\rfloor\)，若 \(T=o(n)\)，按 \(n\) 计的系数可达 \(\Gamma/A_0\)。单臂期望有同一下端，固定能窗的条件结论可取严格小于此值的任意系数，见 §5。当 \(L/T\) 较小时可保留原有的 RSV25a。

## 1　原圆上保留两片的联合律

工作圆的轴长为 \((4,L,8,32)\)，\(L\ge4\) 为整数。物理输入按 [RSV §5.1](README.md)，特别是 [SEC1–7](../physical-sectors238/README.md)、[POS1–5](../physical-positive239/README.md) 的同一普通正峰、热秩及逐分量开窗消失。沿 \(x\) 用 \(\mathcal Z\)，沿 \(t\) 用 \(K,H,\bar E\) 和真单片律 \(\pi\)。先定 \(T,L,p,q,h\)、所有正宽正隙、辅助参数和精度，再取共同晚外盒、各自充分细的原格，传原二重限后升层，最后消去标记误差。之后才让长圆或带数增长。每个固定菜单取共同整步 \(\tau_k\) 使 \(h_k=\tau_k/k\to h>0\)，\(p\tau_k<4k\)。下文有限格上 \(h\) 读作 \(h_k\)。所有涉及 \(T,L\) 的开积分沿同一裸史、同一个 \(k\) 和同一横向墙空间计算。

记 \(X_i\) 为 \(i\tau_k\) 步时刻的整张空间片，\(0\le i\le p\)。设
\[
 Y=(X_0,X_p),\qquad m=p-1,\qquad
 P=P_L^{Y,X_1,\ldots,X_m},\qquad Q=P_Y\otimes\pi^{\otimes m}.
 \tag{RSE2}
\]
\(P_L\) 为整张原圆概率。只在 \(X_1,\ldots,X_m\) 每片留同位的 \(q\ge2\) 个正宽口，坐标约定与 [RECT §1](../physical-rectangle240/README.md) 相同，沿时间把各口合为 \(C_j\)，\(Z\) 含 \(Y\) 和各内片余行。以下 \(-j\) 指保留 \(Z,C_{-j}\) 的投影。写 \(r\) 为沿 \(x\) 的零能首簇数。

**共同次概率。** 对充分大 \(L\)，可取同一份 \(P^\circ\le P\)，使
\[
 \mu=\|P^\circ\|\ge1-Ce^{-cL}-o_*(1),\qquad
 P^\circ_{-j}\le (2r)^m Q_{-j}\quad(1\le j\le q).
 \tag{RSE3}
\]
为说明两张完整片能否一起保留，逐项核对 [EA9–12](../physical-arms204/README.md)。

1. 沿时间的互补闭弧 \([ph,4]\) 上可读到**整个** \(Y\)，包括 \(4\) 与 \(0\) 重合的空间片。它到每个目标内片的圆上距离至少 \(h\)。取各目标的小邻域半径小于 \(h/8\)。EA10 中的外部读数 \(Y_i\) 可同时包括互补弧和其他内片的完整小邻域。对第 \(i\) 个邻域和其余读数，前后各能留一段固定正热隙。故 [EPK9–10](../physical-packet201/README.md) 的两隙展开适用，空隙可各缩至 \(\min(h/8,1/8)\)。这只用于 EA11 中在一个邻域重复许多次时给总信息一个固定菜单的有限上端。外部读数内部不要求有任何独立性。每个候选删口若宽于 \(L/8\)，先在里面选较窄的正宽子口，再投影丢去多读的资料。
2. 按 EA10 在各邻域同时选微移点，用同一个非零横向标记 \(J=\nu\)。记未条件微移律为 \(\check P\)，\(a_\nu=\Pr(J=\nu)\)。对每个删列投影，照 [POS44](../physical-positive239/README.md) 的逐片替换，用 EA10 允许保留的整段 \(Y_i\) 作外部读数。每步取其投影，已替换的因子仍是概率。取第 \(i\) 张内片删第 \(j\) 口后的变量 \(A_{ij}\)，把 EA10 的开段边缘换成微移后的实际条件边缘只多付一次投影误差。于是 \(\check P\) 在非零标记上的次律投影，与下式的总变差可任意小，所有 \(j\) 的误差之和也可任意小，
\[
       \sum_{\nu\ne0}a_\nu\,
           \check P^{Y\mid\nu}\otimes
             \bigotimes_{i=1}^{m}\check P^{A_{ij}\mid\nu}.
 \tag{RSE4}
\]
   这里的 \(Y\) 始终用一份联合边缘。由 SEC4 和取标记的原次序，充分晚、充分细及标记精度足够时 \(a_\nu\ge1/(2r)\)。时间平移给 \(\check P^{A_{ij}\mid\nu}\le a_\nu^{-1}\pi^{A_{ij}}\)，又 \(\sum_{\nu\ne0}a_\nu\check P^{Y\mid\nu}\le P_Y\)。故 RSE4 逐列受 \((2r)^m Q_{-j}\) 支配。无需用 \(P_{X_0}\otimes P_{X_p}\) 代换 \(P_Y\)。
3. 在微移表上先保留非零标记的次律。照 [DEN8](../physical-positive239/Dense.md)，对每个 \(j\) 将当前次律 \(R\) 乘上投影密度比 \(\min(1,(2r)^m dQ_{-j}/dR_{-j})\) 的拉回。密度按共用的积 Haar 底取值，在零分母处取一。删去的质量至多各列正差之和，且后删不会破坏先前的支配。取消标记后才从微移表移回。由 [QA9–10](../physical-quiet202/README.md)，对每个固定菜单，微移幅度足够小时，含两张未移端片的整表有 \(\operatorname{TV}(\check P,P)\) 任意小。确实每次只改变两个正热隙，核差按谱展开，余弧在两单位列绝对值之间的积分至多一。把所得次律再乘 \(1\wedge dP/d\check P\) 最多损失这份 TV，投影支配保持。非零标记的缺失率只付一次，得到 RSE3。

## 2　只对内片逐个积分

取 \(I=\log(dP/dQ)\)，\(I_0=\log(dP_Z/dQ_Z)\)，\(I_j=\log(dP_{-j}/dQ_{-j})\)。以 \(\mathcal D_P,\mathcal D_Q\) 表原列在两份律下各自的条件双总相关密度。由 [DEN9](../physical-positive239/Dense.md) 的逐点恒等式，
\[
 \mathcal D_P=\mathcal D_Q+(q-1)I+I_0-\sum_{j=1}^q I_j .
 \tag{RSE5}
\]
下面只需热熵项。沿用 [THN1–2、12–15、18](../physical-thinning240/README.md) 的真片单位向量 \(v(x)\)、热概率 \(w_l\)、距离 \(\rho(x,y)=\|v(x)-v(y)\|\)。设 \(B=C_*L\)，固定 \(C_*\) 充分大，写
\[
 m_B(x)=\sum_l v_l(x)^2\min(-\log w_l,B),\qquad
 F_B(x,y)=\frac{\exp(m_B(x)-8B\rho(x,y)^2)}{8e}.
 \tag{RSE6}
\]
给出一个无需额外平移分母的验证。固定 \(x\)，取 \(u=\pi\{\rho(x,\cdot)\le z\}>0\)，\(a(t)=\sum_{-\log w_l\ge t}v_l(x)^2\)。若 \(a(t)>4z^2\)，则球内在这批坐标上的内积至少 \(a(t)/2\)。由 \(E_\pi[v_l v_{l'}]=w_l1_{l=l'}\)，内积二矩至多 \(a(t)e^{-t}\)。故 \(a(t)\le4z^2+\min(1,4e^{-t}/u)\)，积分得 \(m_B(x)=\int_0^B a(t)\,dt\le4Bz^2+\log(4/u)+1\)。用 \(16Bz e^{-8Bz^2}\,dz\) 积分相应小球上端 \(u\le4e\exp(4Bz^2-m_B(x))\)，得 \(\sup_x E_\pi F_B(x,\cdot)\le1\)。

令 \(W=\prod_{i=1}^{m}F_B(X_{i-1},X_i)\)。在 \(Q\) 下先固定 \(Y\)，从 \(X_m\) 积回 \(X_1\)，恰有 \(m\) 次上述上端。于是 \(E_P e^{\log W-I}=E_Q W\le1\)。以下对次律的积分均不归一。因 \((\log W-I)_+\le e^{\log W-I}\)，在 \(P^\circ\) 上用 \(\log W\) 替换 \(I\) 至多损失一。用 \(0\le m_B\le B\) 及 [DEN18](../physical-positive239/Dense.md) 的 \(E_P\rho(X_{i-1},X_i)^2\le4h\bar E\)，得到
\[
 \int I\,dP^\circ
 \ge m[H-\epsilon_B-B(1-\mu)-32Bh\bar E-\log(8e)]-1,\qquad
 \epsilon_B=\sum_l w_l(-\log w_l-B)_+ .
 \tag{RSE7}
\]
每个父端在 \(P\) 下都是真片边缘，包括 \(X_0\)。THN18 给 \(\epsilon_B\le2 e^{-B/2} Z_2^{\,t}/\sqrt K\)，按 POS3 可使其为 \(O(e^{-cL})\)。\(\bar E=O(L)\)，此处及下文的跨格常数按同一物理限读取。

RSE3 给 \(\int I_j\,dP^\circ\le m\log(2r)+1\)，因为 \(\int e^{I_j}\,dP^\circ\le(2r)^m\)。另有 \(\int I_0\,dP^\circ\ge-1\)。在 \(Q\) 下的 \(\mathcal D_Q\) 逐点等于 \(m\) 份单片分数相加，每张片在 \(P\) 下也有真边缘。按 RECT1，每份分数的 \(q-1\) 个条件信息密度各自负部在真边缘上的积分至多一。故 \(\int\mathcal D_Q\,dP^\circ\ge-m(q-1)\)，同理 \(\int\mathcal D_P\,d(P-P^\circ)\ge-(q-1)\)。合入 RSE5–7，用 \(q/(q-1)\le2\)，有
\[
 \boxed{\displaystyle
 \liminf_*\frac{E_P\mathcal D_P}{pq}
 \ \ge\ (1-1/p)(1-1/q)
     \left[H(L)-C_0-C_1 L^2h/4\right].}
 \tag{RSE8}
\]
常数可统一增大，与 \(p,q,h\)、各口宽和正余量无关。达到给定精度所需的格细度仍依固定菜单。按 RSV21 后的约定预先取 \(A_0\)，当 \(h\le4/(A_0L)\) 时，中括号至少为 \(\Gamma L-O(1)\)。

## 3　相同格高和任意固定臂宽

### 3.1　余弧留在原场

给 \(Z\) 后，时间互补弧的原场与活动带内部隔着两张完整空间片。它的积分只读 \(Y\)。在活动带内，每个相邻口间隔的每带放一个矩形，首末片上与口同位的键也在 \(Z\) 内。两种切法如下。

* 沿 \(x\) 同位时，各间隔的中墙连同已给交线，切断 \(p\) 带内全部横向路径，两头落在完整片上。给 \(Z\) 和全部中墙后各列独立。给 \(C,Z\) 和全部端墙后，私中墙按各矩形的真桥独立。故 [RECT2–7](../physical-rectangle240/README.md) 仍给 \(E_P\mathcal D_P\le\sum_{e=1}^{pq} I_{P_L}(M_e:E_e\mid F_e)\)。右边每项仅给本矩形两底，已经按原圆积分掉其余读数。矩形宽、高和中墙相对位置相同时，按原平移各项完全相等。
* 沿 \(x\) 错开时，用端墙切割。跨带未给的底键只在内片口中，归本列。首末片没有未给底键。照 RSV16–18 取偶数 \(q\)，每个矩形秩至多 \(b+1\)，便有
\[
     E_P\mathcal D_P\ \le\ pq\log(b+1)+\log E_{P_L} L_* .
     \tag{RSE9}
\]
  \(L_*\) 是全部 \(pq\) 只上包核与原开积分之比的乘积。矩形私墙仍取自整张原场。合回 \(Y\) 后，期望在**完整原圆**上计算，时间互补弧一同回到每个横段的补带中。若各段的 \(x\) 投影不交且有正隙，RSV19 逐项成立，段数改为 \(pq\)。

### 3.2　取整

若 \(h=4/n,\ n\ge A_0L\)，取 \(p=n-1\)，实取每带 \(\lfloor 4k/n\rfloor\) 步。余弧至少一带长，趋于正物理长度 \(h\)。也可用别的共同整步逼近，只须各带相同且留正余弧。这个构造保留原整圆 \(4k\) 及同一裸格。用同位排布、\(q=2\)，宽 \(d_0<L/2\) 的矩形每间隔一排。由 RSE8 和上节第一种切法，
\[
 \liminf_* I_{P_L}(M:E\mid F)
       \ge \tfrac12(1-1/p)\Gamma L-O(1)
       \ge \tfrac12\Gamma L-O(1).
 \tag{RSE10}
\]
第二步用 \(L/p=O(1)\)。在 \(d_0=2g\) 或 \(2g+a'\) 上用 RSV9 或 RSV11a–b，便得到 RSV22 的同一下端。RSV23–25d、26a–f 随之适用于上述取整，各次插入须取同一个实格臂。若要在中段切正中墙，取偶数步的中段逼近。特别在任意预定 \(h>0\) 下可令 \(n=\lfloor4/h\rfloor\)，仍取 \(p=n-1\)、实取 \(\lfloor hk\rfloor\) 步，\(ph<4\) 且 \(h\le4/n\)。在 \(n\ge2A_0T\) 下取 \(L=\lfloor n/A_0\rfloor\)，即有
\[
 \liminf_*\log[(b+1)B_T(U)]\ge \frac{\Gamma}{A_0 h}-O(1).
 \tag{RSE11}
\]
这只要求 \(0<2g<T\) 和 \(L\) 充分大，未把短圆上的 \(2g\) 直接代入 TSL39。

### 3.3　固定任意宽度

取 \(h\le4/(A_0L)\)，先固定偶数 \(q\) 和任意 \(d>0\)。对充分大 \(L\)，选
\[
 p=\min\{\lfloor A_0L/2\rfloor,\lfloor L/(2qd)\rfloor\}.
 \tag{RSE12}
\]
于是 \(p\ge2,\ ph\le2,\ pqd\le L/2\)，且 \(L/p=O_{q,d}(1)\)。每个长 \(L/q\) 的区间安放 \(p\) 段及其间隙，把一处空隙留口，两头有正余量。按 RSV19 的整数格要求取充分细格，留出的总余长超过一。取同一宽 \(d\) 的局部上包规则，按时间平移使用，所有 \(U_e\) 的范数相同。由 RSE8–9 和 RSV19，
\[
 \boxed{\displaystyle
 \liminf_*\log[(b+1)\|U_d\|]
       \ge (1-1/q)\Gamma L-O_{q,d}(1).}
 \tag{RSE13}
\]
这里 \(U_d=\mathcal L_d(D)\)。与整圈错开相比，缩短了使用的时间段，单只矩形仍按原来的一整段 \(d\) 测算。先定任意 \(d>0\) 后可再取很大的固定偶数 \(q\)，随后才增长 \(L\)。

## 4　把两段原传递分给每只矩形

令 \(d=g,\ z=T-2g-a>0,\ a\ge0\)，在长圆上按第二种切法取 \(N=pq\) 段，并要求
\[
                  s'=L-NT/2\ge1.
 \tag{RSE14}
\]
先每隔 \(L/N\) 放入一段长 \(g\) 的矩形，各相邻段之间的余弧比 \((a+z)/2\) 多 \(s'/N>0\)。按时间带逐组排入每处间隔，在相邻两组之间的空隙内部留正宽口。整步取整时用同一 \(g\)，\(a,z\) 按 \(a+z=T-2g\) 相容选取，各实际余弧 \(\delta_e\) 仍有 \(\delta'_e=\delta_e-(a+z)/2>0\)。总和 \(\sum_e\delta'_e=s'\) 精确成立。若半长不能整分，以下半长幂仅在迹和范数里按谱取值，规定 \(W_0=I\) 包括零根空间。

对 \(U_e\) 写 \(H_e=W_{z/2} U_e W_{a/2}\)。RSV19 的迹用循环性重新组合，
\[
 \begin{split}
 \mathcal Z(L) E_{P_L}L_*
 &=\operatorname{Tr}\prod_{e=1}^{N}(U_eW_{\delta_e})
   =\operatorname{Tr}\prod_{e=1}^{N}(H_eW_{\delta'_e})\\
 &\le \mathcal Z(s')\prod_{e=1}^{N}\|H_e\|,
       \qquad
 \|H_e\|\le\|H_e\|_{\mathfrak S_2}
             =\sqrt{\mathcal Z(T)}\,B_{T,a}(U).
 \end{split}
 \tag{RSE15}
\]
两个相邻的 \(H_e\) 分别从中间的间隙取走 \(a/2\) 和 \(z/2\)。同一开积分及上包规则按真实时间平移，整墙的这种平移与普通 \(S_x\) 对易，故最后一式各段相同。迹上用指数 \(s'/\delta'_e\) 的 Schatten Hölder 即可，包括半步的情形。整个计算只在第一条迹用逐点非负的实际整步圆。未把分数幂当作概率核，也未交换 \(U_e\) 的次序。

把 RSE15 代入 RSE9。每只矩形除秩和 \(B_{T,a}\) 外只多付
\[
       \tfrac12\log\mathcal Z(T)
       +\frac1N\log\frac{\mathcal Z(s')}{\mathcal Z(L)}=O(1)
\]
的上端，来自 \(\limsup_*\mathcal Z(1)<\infty\)。因此 \(ph<4,\ h\le4/(A_0L)\) 下，每组满足 RSE14 的 \(p\ge2\) 和偶数 \(q\ge2\) 都有
\[
 \boxed{\displaystyle
 \liminf_*\log[(b+1)B_{T,a}(U)]\ge
       (1-1/p)(1-1/q)\Gamma L-O(1).}
 \tag{RSE16}
\]
最后在 \(L\ge4T\) 取
\[
                  p=q=2\left\lfloor\tfrac12\sqrt{L/T}\right\rfloor .
 \tag{RSE17}
\]
此时 \(\sqrt{L/T}/2\le p=q\le\sqrt{L/T}\)，\(ph\le2,\ s'\ge L/2\)。损失至多 \(4\Gamma\sqrt{LT}+O(1)\)，即 RSE1。RSE16 也可直接在整数可行组上选系数，\(p\) 无需偶数。若采用 RSV3，可由 RSV9 的中段版本把 \(B_{T,a}(U)\) 换成 \(1+2B_{T,a}(A)\)。对一般上包保留原式。

## 5　单臂期望和固定物理能窗

取 \(h=4/n,\ L=\lfloor n/A_0\rfloor,\ T=o(n),\ 0<2g<T\)。下文先逐固定 \(n\) 取原限，之后才增 \(n\)。辅助圆均在原限前定好，沿用同一只格臂。

**单臂期望。** 对 \(1\le s\le T\)，取 RSV26a–c 的 \(d_s,N_s,\mu_s\)。在 RSE1 中用横长 \(4T\) 代替 \(T\)，两侧留热长 \(2T-g\)，均大于 \(s\)。当 \(n\) 充分大时有 \(L\ge16T\)。由 RSV26b 的对角估计，
\[
 \sqrt{\mathcal Z(4T)}\, B_{4T,\,2T-g}(U)
   \le \langle d_s,U d_s\rangle
   = N_s E_{\mu_s}(D_f/K_f).
\]
因 \(1\le N_s\le\mathcal Z(1)\)，得
\[
 \liminf_*\log[(b+1)E_{\mu_s}(D_f/K_f)]
        \ge \Gamma L-O(\sqrt{LT}+1).
 \tag{RSE18}
\]
取 \(s=T-g\) 时 RSV26f 的真实回程比值仍须保留。对同一固定布局，RSE9、15 逐格给出下端 \(E_P\mathcal D_P/(pq)-\log[\mathcal Z(s')/\mathcal Z(L)]/(pq)-\log N_s\)，与上包选择无关。因此 \(b=0\) 时可以先对 RSV26e 的全部连续单侧势取下确界，再传限。其变分值也有 RSE18 的下端。

**能窗。** 取 \(0\le\alpha<\xi<\Gamma/A_0,\ b+1\le C e^{\alpha n}\)。令 \(V=U\)，或对 RSV3 单独取 \(V=A\)。假定
\[
 \limsup_{n\to\infty}\frac{1}{n}\limsup_*\log(1+R)\le B<\infty,\qquad
 R=\|V\|\quad\text{或}\quad R=B_{T,a}(V),\quad 0\le a<T-2g .
\]
选**固定**的 \(p\ge2\) 和偶数 \(q\ge2\)，使 \((1-1/p)(1-1/q)\Gamma/A_0>\xi\)，置
\[
 T_\sharp=2\lfloor L/(2pq)\rfloor,\qquad
 a_\sharp=z_\sharp=T_\sharp/2-g .
\]
当 \(n\) 充分大时，\(L-pqT_\sharp/2\ge L/2,\ ph<4\)。因为 \(g<T/2=o(L)\)，两侧热长均至少为 \(L/(4pq)\)，且各自比 \(a,z=T-2g-a\) 多至少 \(L/(8pq)\)。在 RSE16 用 \(T_\sharp\) 和 \(a_\sharp\) 得 \(\liminf_*\log B_{T_\sharp,a_\sharp}(V)\ge(\xi-\alpha)n-O(1)\)。对 \(A\) 这里用 \(B_{T_\sharp,a_\sharp}(U)\le1+2B_{T_\sharp,a_\sharp}(A)\) 和 \(\xi>\alpha\)。

按 RSV25b–d 将 \(\mathcal Z(T_\sharp)B_{T_\sharp,a_\sharp}(V)^2\) 中至少一边超窗的谱项分出。用范数假定时，超窗和至多为 \(2\mathcal Z(1)e^{-\Lambda(L/(4pq)-1)}R^2\)。用加热正迹假定时，先保留 \(a,z\) 的热权，超窗和至多为 \(e^{-\Lambda L/(8pq)}\mathcal Z(T)R^2\)。在 \(a=0\) 时，短圆零根空间的额外贡献非负。取固定 \(\Lambda>16A_0pq(B+1)\)，两种余项各在相应假定下随 \(n\) 指数衰减。用 \(\operatorname{rank}\Pi_\Lambda\le e^\Lambda\mathcal Z(1)\)，得到
\[
 \boxed{\displaystyle
   \liminf_*\log\|\Pi_\Lambda V\Pi_\Lambda\|
      \ge(\xi-\alpha)n-O_\Lambda(1).}
 \tag{RSE19}
\]
若要逼近 \(\Gamma/A_0\)，可以预先增大 \(p,q\)，能窗也随之增大。用 RSE17 随 \(n\) 增长的 \(p,q\) 不能从这里得到同一个固定能窗。

## 6　边界和复算

若把两张端片改为独立抽样，RSE3 的证明会失去 \(P_Y\)。例如令两个端点复制同一个公平位，联合对边缘积的最大密度比已经是二，换成 \(D\) 个等概率值就是 \(D\)。又如让 \(p\) 随原格细化增长，EA10 的两隙预算和移回精度没有给出所需的一致性。本篇的 \(h,p,q\) 始终预定，结论只是物理合取的必要条件。

按[正文 §7](README.md) 运行复算。新增检验覆盖完整端片的面分隔、保留相关端片的删列投影、从一端开始的逐片积分、分配热长后的非交换迹和整数参数。[Audit.lean](Audit.lean) 中的 `coupled_end_cap` 核对给定一对端片的有限混合上端，`inward_le_one` 和 `anchored_pair` 核对任意有限链长的逐叶积分和任意两端联合，`split_heat_length` 核对总剩余热长。连续空间、条件物理输入和极限由上文论证。
