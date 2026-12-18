# 第 139 轮　固定对径片后，同一张原片上撤去一组条带的代价

这里把峰心错位的一个必要条件写成**完整 Gauss 半圈核的相对熵**。可只用两组固定宽、相距固定正长的条带，两个变量都在时间零。也可同时用 \(m\asymp L^{1/3}\) 组窄条。在普通圆上固定对面片 \(t\)，逐组撤去本片的观测，观察余下边的条件律与普通边缘之间的 KL。

* [§2–3](#2固定对径片的相对熵) 证明若错位率为 \(\delta\)，则至少 \(\delta-o(1)\) 的对面片满足，未撤时 KL 是 \(L+o(L)\)，**任意非空撤法**的剩余 KL 都是 \(o(L)\)。所有 KL 都按同一对面片算。随机独立以 \(\theta/m\) 的概率撤每组，平均剩余 KL 除以 \(L\) 趋于 \(e^{-\theta}\)。可一直取到对数阶的混合差分。判断所需的量没有峰标签。
* [§4](#4同片空间两端的半圈核) 把这件事写到半圈核的**同一端**上。均方近似时，隔开固定距离的两组条带之间需要约 \(X\) 个方向。已有 [CX54](../physical-cone126/TWO_PLANES.md) 将核的两端各选一组。这里对端整片给定，空间切分发生在同一端。可用允许任意依赖已知场的奇异空间检验。
* [§5–7](#5在原时间方向上逐层撤约束) 给另一种读法。对一次撤法，把目标由对径片移至离本片 \(r\) 步的两片。每增一层可撤的原边，五面力的最小平方误差下降量正是这一层的条件信息，直线项另列。从 \(K L^{-1/3}\) 到半圈，**全部**下降量合计为 \(o(1)\)，费用本身在 \(0\) 到 \(L+o(1)\) 之间。反过来，只在 \(\beta^\gamma\) 步内作变分，任意高次、系数任读外场，仍须付 \(\asymp w k^3/r^3\) 的真磁面费用。\(w\) 是条带宽度，\(k\) 是物理单位内格步数。后一个结论不需低谱前提。
* [§8](#8同一热窗上的两种重抽) 给出同一热窗上的维数检验。一批真实热方向必须同时对全部两排删法敏感，又能由相邻时间片准确预测。即使每次更新几乎整只四维圆，只要仍保留一张预定完整片，这批方向也会限制更新速度。

这给出可直接代入原核的物理必要条件以及局部试探的限制。**尚未证明排除错位所需的反向估计。** 有界相对费用在物理宽度上成立，变分构造的定量双边阶只达到趋零的物理宽度。

## 1　圆、次序和两种条带

沿用[同一原历史](../../2026-12-14/physical-mark107/README.md)、[普通 S1](../physical-spectra116/RECORDS.md)、[峰分支及加宽的 P24](../physical-wall120/README.md)、[GG1–23](../physical-grid130/README.md) 所取的峰列和换圆。四维基本表示 \(SU(2)=S^3\)，积概率 Haar，作用 \(S=-\beta\sum_p\frac12\operatorname{ReTr}P_p\)。完整 Gauss、真实平移和中心标记、共同四体积减法均保留。每个有限物理前缀先定好几何、条带和核时距，按相容整步加细同一原历史，扩外盒，再沿物理层取列。\(u_n=2^n u_0\)，单位长度 \(u_n\) 内有 \(k\) 个格步，前缀固定时 \(\beta\asymp\log k\)。取偶 \(k\)，必要时加细到所用整除。文中先后极限可在每个有限前缀内将误差取小。有限格的信息和平方误差均先在该格求值。

普通圆 \(\rho\) 的形状为 \((1,4,8,32)\)。记热迹 \(K_j\) 对应时间 \(j\)，\(X=K_1^2/K_2,\ L=\log X\)。S1 为 \(X(K_1K_3/K_2^2-1)\) 后尾有界。以下假定 \(X\to\infty,\ c\ge c_*>0,\ F(T_{\rm pk})=2X,\ T_{\rm pk}\asymp L\)。峰律 \(\mu\) 及判别 \(D,C\) 取 GG 所用版本，
\[
 \delta=\mu(D\ne C),\qquad Q=\mu|_{\{D=1,C=0\}},\qquad
 2Q(1)=\delta+O(X^{-\xi}),\quad \mathcal P=\mu(\cdot\mid D=1).
 \tag{SH1}
\]
可以直接在 \(\delta\ge\delta_0>0\) 的子列读各结论。固定正幂 \(\xi\) 可缩小。

用 \(Z_j\) 表时间第 \(j\) 步的空间原边，\(Z=Z_0,\ T=Z_{k/2}\)。取充分小的固定 \(\sigma>0\)。在 \(x\in[0,\sigma]\) 排不交区间 \(I_i\)，每个长度至少 \(2h\)，\(h=K L^{-1/3}\)，\(K\) 固定充分大。每组 \(A_i\) 在 \(I_i,I_i+2\) 上取 \(Z\) 中的原边，另两轴绕满。区间格端点为 \(l,r\) 时，取 \(x\) 向起点 \(l,\ldots,r-1\) 的边，横向只取 \(l<x<r\) 的边。墙横边留在其余记录中。两处空弧的实际间距可留整步余量。写
\[
 P=Z\setminus\bigcup_{i=1}^m A_i,\quad
 Y_S=(P,(A_i)_{i\in S}),\qquad
 Y_{-i}=Z\setminus A_i,\qquad [m]=\{1,\ldots,m\}.
 \tag{SH2}
\]
可取下列两种具体布局。

1. 两组均宽 \(\sigma/8\)，第一组区间从 \(\sigma/8\) 开始，第二组从 \(5\sigma/8\) 开始。两组在空间上有固定正间隔，距对径片的时间为 \(1/2\)。这项检验有固定物理宽度和距离。
2. 按 GG 在每排每 \(4h\) 放宽 \(2h\) 的区间，\(m=\lfloor\sigma/(4h)\rfloor\)。可只用两端各一小段以留两簇间的固定距离。

在 [GG22](../physical-grid130/README.md) 的原两列格室里，普通律与保留高权态的信息门槛分别为 \((\delta/2-o(1))|A|L\) 与 \((1/2-o(1))|A|L\)。那里的额外条件只能由其余格室给出。这里不把 \(Y_{-i}\) 塞进 GG22，也不把此处两条合计的系数一套回单个格室。以下从峰支共用的名单估计重新出发。

## 2　固定对径片的相对熵

设 \(W\) 为时间半圈的原 Wilson 核。由反射切开，
\[
 \rho(dz\,dt)=\mathcal Z^{-1}W(z,t)^2\,dz\,dt,\qquad
 \mathcal Z=\int W^2,\qquad
 r_S(t)=D_{\rm KL}\big(\rho(Y_S\mid T=t)\Vert\rho(Y_S)\big).
 \tag{SH3}
\]
例如条件密度为将 \(W(z,t)^2\) 在未读的原边上积分，再除以 \(\int W(z,t)^2 dz\)。无需选定首根归一。对 \(t\) 固定，\(r_S(t)\) 随 \(S\) 增大而不减。写 \(r_{\rm all}=r_{[m]}\)，\(r_-= \max_i r_{[m]\setminus\{i\}}\)，下一式中 \(\ell=\log(2+L)\)。

**同一对面片的界。** 有可测 \(0\le a(t)\le1\)，使
\[
 \boxed{\quad
 E_\rho a(T)=\delta+O(X^{-\xi})+O(L^{-4/3}),\qquad
 E_\rho|r_{\rm all}(T)-L|=o(1),\qquad
 E_\rho\,a(T)r_-(T)\le C\ell^2 .
 \quad}                                                           \tag{SH4}
\]
故对任意 \(\ell^2\ll b_L\ll L\)，只用真核即可检验
\[
 \rho_T\{\,|r_{\rm all}-L|\le b_L,\quad
              \max_{S\subsetneq[m]}r_S\le b_L\,\}
        \ \ge\ \delta-O(\ell^2/b_L)-o(1).
 \tag{SH5}
\]
特别 \(b_L=\ell^3\) 即可。下述证明用标签构造权 \(a\)，式 SH5 无需该权。

### 2.1　热迹给完整记录的上端

取 \(U\) 为 [W1](../physical-wide119/README.md) 在 \([1/2,3/4]\) 两端的时间标签，\(J_0\) 为 \([0,1/4]\) 同型标签，\(J,J'\) 为 \(Z,T\) 的 [CX45](../physical-cone126/TWO_PLANES.md) 单片号。字母数 \(m_0=X+O(1)\)，\(H(U)=L+O(X^{-\xi})\)。W1 的平移错配及 CX45 给
\[
 \rho\{U,J_0,J,J'\text{ 不全相同}\}\le C L^{-4/3}.
\]
用错位指示分解条件熵得 \(H(U\mid Z)+H(U\mid T)=O(L^{-1/3})\)。

以 \(\mathcal Y_r\) 表时间两端顶点到零的圆距离都至少 \(r\) 步的全部原边。对 \(g=K_0 L^{-1/3}\)，固定充分大 \(K_0\)，有
\[
 \begin{split}
 L-O(L^{-1/3})\le I(Z:T)\le I(Z:\mathcal Y_r)
   &\le L+O(X^{-\xi})\qquad (gk\le r\le k/2),\\
 I(Z:T\mid U)&=O(L^{-1/3}).
 \end{split}                                                       \tag{SH6}
\]
下端用 \(I(Z:T)\ge H(U)-H(U\mid Z)-H(U\mid T)\)。上端只需在最小 \(r\) 使用 [CR7、CR9–11](../physical-corner125/README.md)。将首片补为约 \(g/2\) 宽的闭带，两条余隙至少 \(g/2\)，第二带含整个 \(\mathcal Y_{\lceil gk\rceil}\)。CR11 的对角抵消和热迹比较只用空隙与总长的余量，宽度可以这样取。选 \(K_0\) 足够大使 CR7 在 \(g/4\) 也成立。没有要求在窄带内读固定宽标签。第二行用 \(I(Z:T)-I(Z:U)+I(Z:U\mid T)\) 即得。

令 \(j(t)=J'(t),\ d_t=\rho(J=j(t)\mid T=t)\)，\(p^J\) 为 \(J\) 的边缘。按点投到 \(J=j(t)\) 得
\[
 r_{\rm all}(t)\ge d_t\log(1/p^J_{j(t)})-h_2(d_t).
\]
这里 \(h_2\) 是二点熵，零概率项按连续值。故 \((\log m_0-r_{\rm all})_+\) 的均值至多
\[
 (1-E d_T)\log m_0+h_2(1-E d_T)
   +\sum_j p^J_j[\log(m_0p^J_j)]_+ .
\]
最后一项等于 \(\log m_0-H(J)\) 加负部。负部以 \(\log s\le s-1\) 上控于 \(p^J\) 到均匀律的 TV。由错位及 W1 均趋于零。连同 SH6 的平均上端即得 SH4 中间一式。

### 2.2　把缺条名单的尾界变成一个可积读数

以下 \(\rho\) 的后验总按短圆计算。令
\[
 f(u,Z)=\max_{1\le i\le m}
     [\log(m_0\,\rho(U=u\mid Y_{-i}))]_+,\qquad
 p_u=\rho(U=u),\quad q_u=(2Q)(U=u),\quad
 G(u)=E_\rho(f(u,Z)\mid U=u).
 \tag{SH7}
\]
零质量行置零，\([\log0]_+=0\)。在峰圆仍用同一可测读法。对 \(z\) 从 \(C\ell\) 到 \(\log m_0\)，每个 \(Y_{-i}\) 上超过阈值的号数至多 \(m_0e^{-z}\)。可见弧各包在 \([0,2+\sigma]\)、\([2,4+\sigma]\) 加一格之内，缝宽至少 \(2h\)。由 [CX79–80](../physical-cone126/FAMILIES.md) 与 [GG6 的两弧验证](../physical-grid130/README.md)，
\[
 (2Q)\{ f(U,Z)>z\}
      \le C\frac{\log(2+z)}{1+z}+C m X^{-\xi}.
 \tag{SH8}
\]
详细说，CX79 只需给每份的两弧分开。单片可补到 GG6 的 \(2h\) 宽，或投影该记录。宽于 \(2h\) 的缝也可先在其中留两处正对的小缝，再丢弃额外边。两大弧覆盖所有选择，\(\log m=O(\ell)\)。名单上估的是 \(J_0\) 在 \(Q\) 上的命中率，峰平台内由 [P24 前的换圆](../physical-wall120/README.md) 和 W1 将 \(J_0\) 换成 \(U\) 仅付一次负幂。这里没有把 \(2Q\) 下的两弧当成独立。积分 SH8，得 \(E_{2Q} f\le C\ell^2\)。

要把这项结论移到真实条件行，直接以 \(\sup f\) 乘 [GG23](../physical-grid130/README.md) 的误差会出现 \(O(\sqrt L)\)。这里可以保留 \(\ell^2\)。在峰圆 \([0,T_{\rm pk}/4]\) 内把 \(Z\) 向右平移 \(2j\)，\(1\le j\le s,\ s\asymp L\)，预留标签及两端的余量。记 \(\bar f=s^{-1}\sum_j f(U,Z^{(j)})\)。按 GG23 中的平移与换号，\(E_{2Q}\bar f\le C\ell^2\)。GG2 允许读完整带，故允许读这里整张片。对 \(\mathcal P\) 用其两两比较，理想积行上 \(f^2\le(\log m_0)f\)，所以
\[
 E_{\mathcal P}\frac{(\bar f-G(U))^2}{1+G(U)}
 \le \frac{\log m_0}{s}\sum_u p_u\frac{G(u)}{1+G(u)}
                          +O(L^2 X^{-\xi})\le C .
\]
分母只读同一参考号，比较可先在联合律上做，未按最小行质量除。由 \(2Q\le (1+O(X^{-\xi}))\mathcal P\) 和加权 Cauchy，\(M=\sum_u q_uG(u)\) 满足
\[
 M\le C\ell^2+C\sqrt{1+M},\qquad
                 \boxed{\ \sum_u q_uG(u)\le C'\ell^2.\ }          \tag{SH9}
\]
所用独立性仅在 GG2 的平台比较表中。特别没有把 \(2Q\) 的所有重复记录写成积。

### 2.3　只用对面片选权

取 \(a_u=\min(1,q_u/p_u)\)，零行仍取零。由平台支配及 GG2 的边缘，\(\sum_u(q_u-p_u)_+=O(X^{-\xi})\)。令 \(a(t)=a_{J'(t)}\)。则 \(E_\rho a(T)\) 如 SH4。由 SH9 及 \(E|a(T)-a_U|\le C L^{-4/3}\)，
\[
                     E_\rho a(T) f(U,Z)\le C\ell^2.
\]
对任何 \(Y=Y_{-i}\) 及固定 \(t\) 用链式分解
\[
 \begin{split}
 D(\rho(Y\mid t)\Vert\rho(Y))
   &= E_\rho\!\left[\log\frac{\rho(U\mid Y)}{p_U}\,\middle|\,t\right]
      + E_{u\mid t} D(\rho(Y\mid u,t)\Vert\rho(Y\mid u))
      - I_{\rho(\cdot\mid t)}(Y:U)\\
   &\le E_\rho\!\left[f(U,Z)+[-\log(m_0p_U)]_+\,\middle|\,t\right]
      + E_{u\mid t}D(\rho(Z\mid u,t)\Vert\rho(Z\mid u)).
 \end{split}                                                       \tag{SH10}
\]
右端与 \(i\) 无关。最后一项平均为 SH6 的第二行，负对数项平均至多一。先取最大再按 \(a(T)\) 积分，证 SH4。整组上端没有乘上条带数或掩码数。

## 3　随机撤去、相邻增量和高阶响应

固定满足 SH5 花括号内条件的 \(t\)。设 \(D_t(S;i)=r_{S\cup\{i\}}(t)-r_S(t)\)，\(i\notin S\)。它是给 \(Y_S\) 后两种 \(A_i\) 条件律间的 KL，按 \(\rho(Y_S\mid t)\) 平均。沿任意加入次序，所有非末项的和至多 \(b_L\)，末项至少 \(L-2b_L\)。对每一个 \(i\) 都可让它成为末项。因此
\[
 \begin{split}
 I(A_i:T\mid Y_{-i}) &\ge(\delta-o(1))L,\\
 \sum_{i=1}^m I(A_i:T\mid Y_{-i}) &\ge m(\delta-o(1))L,\qquad
 I(Z:T)\le L+o(1).
 \end{split}                                                       \tag{SH11}
\]
加和的各项用不同前序，不能视作同一次链式的各项。

令各组独立以概率 \(p\) 保留，给定掩码后算 KL，再对掩码平均。得
\[
 F_t(p)=\sum_{S\subseteq[m]} p^{|S|}(1-p)^{m-|S|}r_S(t),\qquad
  \sup_{0\le p\le1}|F_t(p)-L p^m|\le b_L.
 \tag{SH12}
\]
第二种布局，\(p=1-\theta/m\) 时 \(F_t(p)/L\to e^{-\theta}\)，对 \(\theta\) 的有界非负区间一致。实际相对损失趋于 \(1-e^{-\theta}\)。若先混掉掩码再算 KL，SH12 没有作此断言。特别，即使平均去掉的物理宽度趋于零，能通过 SH5 的那批对面片仍给出正比例平均损失。

任取 \(J_*\subseteq[m]\)，\(|J_*|=j\ge1\)，在全读端作差分，
\[
 \left|\sum_{V\subseteq J_*}(-1)^{|V|}r_{[m]\setminus V}(t)-L\right|
 \le 2^j b_L,\qquad
 \left|\frac{F_t^{(j)}(1)}{(m)_j}-L\right|\le 2^j b_L .
 \tag{SH13}
\]
后一式将前式对大小 \(j\) 的集合平均，\((m)_j=m!/(m-j)!\)。取 \(b_L=\ell^3\)，任意固定 \(\epsilon>0,\ j\le(1-\epsilon)\log_2 L\) 均给主项 \(L\)。这是**原核部分积分后的读数**对揭示掩码的导数，不能将其当成裸作用中必须有 \(j\) 体势。

还有一个不依赖差分误差 \(2^j\) 的限制。若在全部掩码上用次数 \(d\) 的多重线性多项式逼近 \(r_S(t)/L\)，最大误差至多 \(1/8\)，则
\[
                              d\ge c\sqrt m .                      \tag{SH14}
\]
确实，把各二元变量取独立均值 \(p\)，得到次数至多 \(d\) 的一元多项式 \(q\)，与 \(p^m\) 的距离至多 \(1/8+b_L/L\)。在 \(1\) 与 \(1-1/m\) 之间函数值相差常数。也可只用 \(p=1\) 处的导数，因为全读和每次单删相差至少 \(1-2b_L/L-1/4\)，所以 \(q'(1)\ge m/2\)。验证端点导数上端时在 \([-1,1]\) 的 \(\cos(j\pi/d)\) 做 Lagrange 插值。各基函数在 1 的导数符号为 \((-1)^j\)，其绝对值和即插值 \(\cos(d\arccos x)\) 在 1 的导数 \(d^2\)。线性换元后 \(|q'(1)|\le2d^2\sup_{[0,1]}|q|\)，证 SH14。常数多项式由端点差直接排除。

## 4　同片空间两端的半圈核

把全部条带任意分成两非空组 \(A,B\)，保留 \(P\)。对 \(t,p_0\) 固定，把
\[
 V_{p_0,t}(a,b)=
 \frac{W((p_0,a,b),t)}
 {\left(\int W((p_0,a',b'),t)^2\,da'\,db'\right)^{1/2}}
 \tag{SH15}
\]
看成两组边的积 Haar 上的核。它的平方为 \(\rho(A,B\mid P=p_0,T=t)\) 的真实密度。令 \(\tau_d(V)=\sum_{j>d}s_j(V)^2\) 为降序奇异值的平方尾。允许对每一份 \(p_0,t\) 及每个切法各选最佳空间。

**全切法。** 取 \(d=\lfloor X e^{-6\sqrt L}\rfloor\)。有一组对面片，其普通概率至少 \(\delta-o(1)\)，在其中每份 \(t\) 上
\[
 \boxed{\quad
 \inf_{A\sqcup B=\cup_i A_i}
   E_{\rho(P\mid t)} \tau_d(V_{P,t})\ \ge\ 1-o(1).
 \quad}                                                           \tag{SH16}
\]
下确界限于整组的非平凡二分。此处可在读 \(t\) 后选二分。未将下确界移入 \(P\) 平均。

**单切法。** 对任一事前给定的二分，任意 \(d=o(X)\)，有
\[
                   E_{\rho(P,T)}\tau_d(V_{P,T})\ge\delta-o(1).
 \tag{SH17}
\]
包括第一种固定物理几何。两式中对 \(P,T\) 平均的权由 SH15 的分母平方除以 \(\mathcal Z\) 给出。因此 SH17 是原半圈核的相对均方误差下端。

### 4.1　把有符号的改变量留到最后

写 \(i\) 为以普通真密度算的点态信息。恒等式
\[
 \begin{split}
 i(A:B\mid P,T)= i(A:B\mid P)
 &+i(Z:T)+i(P:T)\\
 &-i(P,A:T)-i(P,B:T)
 \end{split}                                                       \tag{SH18}
\]
直接将四个条件密度约掉即得。右侧后三个含部分记录的项，正负号不同。对任意联合律的信息或条件信息，负尾至多 \(e^{-v}\)，负部均值至多一。又
\[
 E_\rho [L-i(Z:T)]_+ \le C .
 \tag{SH19}
\]
将 \(i(Z:T)\) 写成 \(i(Z:U)+i(Z:T\mid U)-i(Z:U\mid T)\)。第一项下缺的均值至多 \(|L-\log m_0|+H(U\mid Z)+E[\log(m_0p_U)]_+\)，中项负部至多一，末项正部至多 \(H(U\mid T)\)。

取 SH5 的 \(b_L=\ell^3\)，\(v=\sqrt L\)。除去 \(o(1)\) 的对面片，在剩余每个 \(t\) 上，\(i(Z:T)<L-v\) 或 \(i(P:T)<-v\) 或某一切法 \(i(A:B\mid P)<-v\) 的条件概率为 \(o(1)\)。这是 SH19、负尾及 \(2^m e^{-v}=o(1)\) 后按 \(t\) 作 Markov。对每一切法，给 \(t\) 的 \(i(P,A:T)\) 正部均值至多 \(r_{S_A}(t)+1\le b_L+1\)，其中 \(S_A\) 是组成 \(A\) 的指标集。因固定 \(t\) 后也是对两概率的对数密度比，负部均值仍至多一。另一项同理。所以在同一批 \(t\) 上对每种切法分别有
\[
            \rho\{i(A:B\mid P,T)\ge L-5v\mid t\}=1-o(1).
 \tag{SH20}
\]
上面两项正尾没有按 \(2^m\) 乘。SH20 也给各切法的普通 \(I(A:B\mid P,T)\ge(\delta-o(1))L\)，不得由此扣掉未给 \(T\) 的普通互信息均值。

对于预定二分可取任意 \(v\to\infty,\ v=o(L)\)，在 \(a(T)d\rho\) 下保留质量 \(\delta-o(1)\)。只须核对 SH18 中两个负号所乘的量不会经常偏大。以 \(Y=(P,A)\) 为例，它漏掉预定的一组，自己的后验也可在 SH8 用单份名单，阈值只需趋于无穷。由 GG23 的有界事件证明，\(2Q\) 与 \(\sum q_u\delta_u\otimes\rho(Z\mid u)\) 在 \((U,Z)\) 上差 \(O(L^{-1/2})\)，这里 GG2 同样可读整片。后者支配 \(a_Ud\rho\) 在这两项的边缘。换 \(a_U\) 为 \(a(T)\) 只付 \(O(L^{-4/3})\)。因此 \([\log(m_0\rho(U\mid Y))]_+\) 在该子律下一致紧。再用
\[
 i(Y:T)=\log(m_0\rho(U\mid Y))-\log(m_0p_U)
                      +i(Y:T\mid U)-i(Y:U\mid T).
\]
第二项正部均值至多一，第三项正部至多 \(1+I(Z:T\mid U)\)，末项只用负尾。得所需紧性。对 \(Y=(P,B)\) 相同。

### 4.2　由信息尾得秩尾

固定 \(p_0,t\)，简记 \(V=V_{p_0,t}\)，两边缘密度为 \(\alpha,\eta\)。令 \(G=\{V^2\ge e^s\alpha\eta\}\)。每个 \(\eta(b)>0\) 的截面满足 \(\int_{G_b}\alpha\le e^{-s}\)。前 \(d\) 项奇异截断 \(V_d=\sum_{j\le d}s_j u_j(a)v_j(b)\) 满足
\[
 |V_d(a,b)|^2\le\alpha(a)\sum_{j\le d}|v_j(b)|^2,\qquad
                       \int_G |V_d|^2\le d e^{-s}.
\]
第一步将平方奇异值全部留在 \(a\) 端。因而对按 \(P\mid t\) 或按 \(P,T\) 的平均均有
\[
              \sqrt{\Pr(G)}\le\sqrt{E\,\tau_d(V)}+\sqrt{d e^{-s}}.
 \tag{SH21}
\]
用 SH20 及 \(s=L-5v\) 得 SH16。预定二分取
\(v=\min(\sqrt L,\tfrac1{10}\log(X/(d+1)))\) 得 SH17。证明没有给同片 \(A,B\) 假定条件乘积，也不用把这两组对应到不同时间的相同标签。

## 5　在原时间方向上逐层撤约束

以下先在每一个有限原格工作。固定一组两条等宽 \(w\) 的条带 \(B=A_i\)，记 \(C_0=Y_{-i}\)，\(T\) 仍是对面片。对 \(1\le r\le k/2\)，记
\[
 \begin{split}
 \mathcal J_B(r)&=I_\rho(B:\mathcal Y_r\mid C_0),\\
 \mathcal J_B(r;t)&=E_{\rho(\cdot\mid T=t)}
       D_{\rm KL}\big(\rho(B\mid C_0,\mathcal Y_r)\Vert\rho(B\mid C_0)\big).
 \end{split}                                                       \tag{SH22}
\]
两片 \(Z_{-r},Z_r\) 已隔开两侧的基本面，故首式可把 \(\mathcal Y_r\) 换成这两片，重合时只给一次。第二式保留以未给 \(t\) 的普通条件律为分母。因 \(T\) 是 \(\mathcal Y_R\) 的一部分，\(r\le R\le k/2\) 时有精确的递推
\[
 \begin{split}
 \mathcal J_B(k/2;t)&=r_{\rm all}(t)-r_{[m]\setminus\{i\}}(t),\\
 \mathcal J_B(r;t)-\mathcal J_B(R;t)
   &= I_{\rho(\cdot\mid t)}(B:\mathcal Y_r\mid C_0,\mathcal Y_R)
      \ \ge 0 .
 \end{split}                                                       \tag{SH23}
\]
在第二式两分子中插入 \(\rho(B\mid C_0,\mathcal Y_R)\) 相消即可。这种非负性对固定对面片成立。

### 5.1　一次热迹预算可以覆盖多种切法

记 \(\mathsf T\) 为原一步转移除以最大根，\(\mathsf K(j)=\operatorname{Tr}\mathsf T^j\)，此处 \(j\) 按格步。先不需 S1。若 \(2\le r<k/2\)，有
\[
 \begin{split}
 0\le \mathcal J_B(r)-\mathcal J_B(k/2)
 &\le I(Z:\mathcal Y_r\mid T)
 \le 2\log\frac{\mathsf K(r)}{\mathsf K(k)},\\
 \mathcal J_B(r)&\le \log\frac{\mathsf K(r)^2}{\mathsf K(k)} .
 \end{split}                                                       \tag{SH24}
\]
这是 [CN12](../physical-cones136/README.md) 和 [FL75](../physical-local138/README.md) 的合用。为核对分母，写 \(D_r(z)=\mathsf T^r(z,z)\)，以 \(D_r/\mathsf K(r)\) 作 \(Z\) 的预报。对两端 \(u,v\) 给出的真桥密度，除以预报后由正定核的 Cauchy 上控于
\[
        \mathsf K(r)\sqrt{D_r(u)D_r(v)}/\mathsf T^{2r}(u,v).
\]
按真端点律平均后分母消掉，其余为
\(\mathsf K(r)\langle\sqrt{D_r},\mathsf T^{k-2r}\sqrt{D_r}\rangle/\mathsf K(k)\)。
算子范数一与 Jensen 给 \(I(Z:\mathcal Y_r)\) 上端。对径两片与边缘积的亲和度至多 \(\mathsf K(k)^{-1/2}\)，故 \(I(Z:T)\ge\log\mathsf K(k)\)。作差得 SH24。

峰支上用 SH6 还能去掉首根校准造成的常数。只要 \(r_0=\lceil gk\rceil\)，就有
\[
 \boxed{\begin{split}
 E_T\sup_{\substack{B\subseteq Z\\r_0\le r\le k/2}}
  [\mathcal J_B(r;T)-\mathcal J_B(k/2;T)]&\le C L^{-1/3},\\
 (\delta-o(1))L\le \mathcal J_{A_i}(k/2)
  \le \mathcal J_{A_i}(r)&\le L+O(X^{-\xi})
                   \qquad (r_0\le r\le k/2).
 \end{split}}                                                     \tag{SH25}
\]
第一行对任意边集取 \(C_0=Z\setminus B\)。逐 \(t\) 用 SH23 的非负性，再按条件链式上控于 \(I_{\rho(\cdot\mid t)}(Z:\mathcal Y_{r_0})\)。均值正好是 SH6 上下端之差。这里甚至允许事后看 \(T\) 再选边集和距离。第二行下端只对前述条带用 SH11。若沿任何预定递增格步列逐层相减，则自 \(r_0\) 起的所有非负增量都由同一个第一行上端支付。这个上端约束的是**下降量**，不约束对径处的剩余值。\(g\to0\) 指以 \(u_n\) 为单位，其格步数在每个固定前缀内先趋于无穷。

### 5.2　将下降量写成原 Wilson 变分

先把 \(B\) 的全部 \(x\) 向边 \(H\) 一起读掉。每条直线长 \(n=wk\) 步，端墙属于 \(C_0\)。可照 [PF2](../physical-force132/README.md) 先读各线全程有序积。两条带内每个 \(t=0\) 的内部顶点均可独立作点规，且不动 \(C_0,\mathcal Y_r\)。以各线部分积作其余坐标，这些坐标按两种给定都有独立 Haar 律。给其余原边后同一直线边不共面，故全程积的条件密度仍用 PF2 的卷积控制。于是
\[
 0\le H_r:= I(H:\mathcal Y_r\mid C_0)
   \le 2 N_y N_z\,32(1+6\beta)^2
              \left(\frac{6\beta}{1+6\beta}\right)^{n-1}
   =:\varepsilon_{k,w},\qquad H_r\ge H_R\quad(r\le R).
 \tag{SH26}
\]
在先后限序下，每个固定前缀的 \(\varepsilon_{k,w}\) 比 \(k\) 的任意负幂还小。卷积时只给其它线的全程积。

其余横边按条带、再按 \(x\) 层递增、层内按任意预定顺序揭示。记 \(C_e\) 为 \(C_0,H\) 以及全部前序。根 \(X_e=U_e\) 以左一层的三边旁路 \(r_e\) 为参照，首层用墙上的横边。它只读 \(C_e\)。以下所有 \(r,R\) **共用**这一揭示次序、同一根和辅助噪声。置 \(c_\beta=\beta^{-1/2}\)，独立取 \(u\) 在 \((0,1)\) 上均匀，\(a=\pm\sqrt u,\ b=\pm\sqrt{1-u}\) 的符号独立公平，\(G\) 为四维标准高斯。按 [PF7–10](../physical-force132/README.md) 取
\[
 \begin{split}
 Y_e&=aX_e+bc_\beta G,\qquad \mathcal H_e=(C_e,a,b,Y_e),\\
 v_e&=aY_e+b^2 r_e,\qquad D_e=b(X_e-r_e)/c_\beta-aG,\\
 F_{5,e}&=\beta\,\Pi_{X_e^\perp}\sum_{p\ne 0}s_p,\qquad
 R_e=c_\beta\left[F_{5,e}-3X_e+(X_e\cdot D_e)D_e+
                          \tfrac12 |D_e|^2 v_e\right].
 \end{split}                                                       \tag{SH27}
\]
\(s_p\) 为其余五个旁路按同一方向的有序积。记 \(P_{e,r}\) 为给 \((\mathcal H_e,\mathcal Y_r)\) 的条件期望，\(P_{e,\infty}\) 只给 \(\mathcal H_e\)。这些是按包含关系嵌套的正交投影。原场未筛，\(\sup\|R_e\|_p\le C_p\) 对每个固定有限 \(p\) 成立，\(\beta\ge1\)。PF8 的根边分部只需所给资料不再读根本身，参照已知，故可给整份前序与任一 \(\mathcal Y_r\)。由链式及嵌套正交，
\[
 \begin{split}
 2(\mathcal J_B(r)-H_r)&=\sum_e\|(P_{e,r}-P_{e,\infty})R_e\|_2^2,\\
 2[\mathcal J_B(r)-\mathcal J_B(R)-H_r+H_R]
              &=\sum_e\|(P_{e,r}-P_{e,R})R_e\|_2^2 .
 \end{split}                                                       \tag{SH28}
\]
投影的差本身是正交投影。第二行也可以逐 \(t\) 读，将 \(\mathcal J\) 换成 SH22 第二式、\(H\) 换成同样定义的直线条件 KL，平方范数在给 \(t\) 下算。确实在 \(\rho(\cdot\mid t)\) 上用 PF8，以 \(C_e,\mathcal Y_R\) 为先前资料、新增 \(\mathcal Y_r\)，两个投影都已包含 \(T\)。这里未在给定对面片下随意重选第一行的普通基准项。

## 6　只用有限次试探的相邻尺度比值

内层要给下端，外层要给上端。两处都可能有很大的仅由前序可预测的成分。让两种试探使用**同一份**前序预报，就能消去这个难以估准的量。记
\[
                     J(r)=\mathcal J_B(r)-H_r\ge0 .
\]
以下结论不需要峰支，直至 §6.3 才用 SH11。

### 6.1　内层读数，外层分部

固定 \(1\le r<R\le k/2\)。取任意四维向量多项式 \(\phi_e(\mathcal H_e)\)，另取 \(F_e\) 只读 \((\mathcal H_e,\mathcal Y_r)\)。后者可只用内层的两张真片，参见下文。记
\[
 \begin{split}
 S_e&=R_e-\phi_e,\qquad
 B_\phi=\tfrac12\sum_e\|P_{e,\infty}R_e-\phi_e\|^2,\\
 D_r&=\tfrac12\sum_e E\big(2\,S_e\cdot F_e-|F_e|^2\big)
       \ \le\ J(r)+B_\phi .
 \end{split}                                                       \tag{SH29}
\]
将 \(S_e\) 换成 \(P_{e,r}S_e\) 再配方即得。没有估算两份近乎相等的先验信息之差。

令 \(\mathcal D_{e,R}\) 为既未给 \(C_e\) 又不在 \(\mathcal Y_R\) 的原边集，包括根边。用左乘的三个虚单位标架 \(\partial_{ji}\)，微分时固定 \(Y_e\)。对任意向量多项式 \(V_{ji}\)，置
\[
 \begin{split}
 {\cal T}_{ji}V&=\partial_{ji}V-(\partial_{ji}S)V,\qquad j\ne e,\\
 {\cal T}_{ei}V&=bc_\beta(\partial_{ei}V-(\partial_{ei}S)V)
                         +a\,((\partial_{ei}X_e)\cdot G)V,\\
 V_e^*&=S_e-\sum_{j\in\mathcal D_{e,R},\,i=1,2,3}{\cal T}_{ji}V_{ji}.
 \end{split}                                                       \tag{SH30}
\]
系数可读全部原边和 \(a,b,Y_e\)。根边的作用导数保留全部六面，有向乘法和三球曲率均按 SH27 及 PF9。积分分部给 \(P_{e,R}V_e^*=P_{e,R}S_e\)。令 \(Q_{e,R}\) 为随机均匀选一根 \(\mathcal D_{e,R}\) 边，在保持 \(\mathcal H_e,\mathcal Y_R\) 下的真条件热浴。除根边外是原六钉分布。根边还要乘
\(\exp(-|Y_e-aX_e|^2/(2b^2c_\beta^2))\)。用 \(n_e\ge0\) 个步数，定义
\[
 N_R=\tfrac12\sum_e E\,V_e^*\cdot Q_{e,R}^{\,n_e}V_e^*
 \quad\Longrightarrow\quad
                       N_R\ge J(R)+B_\phi .                         \tag{SH31}
\]
确实 \(Q_{e,R}\) 是正交投影的平均，谱在 \([0,1]\)，保留给定表的函数。取 \(n_e=0\) 只用多项式平方。取正步数可从同一首份原场出发，用真热浴首尾交乘。按实坐标以 \(G\) 出现的项在更新根边后须以 \((Y_e-aX_e)/(bc_\beta)\) 重算。

于是只要 \(D_r>0\)，就有完全有限的上端
\[
 \boxed{\qquad J(R)\le \lambda(r,R) J(r),\qquad
       \lambda(r,R)=\min(1,N_R/D_r).\qquad}                       \tag{SH32}
\]
当 \(N_R<D_r\) 时，用 \(J(R)+B_\phi\le\lambda(J(r)+B_\phi)\)，舍掉 \(-(1-\lambda)B_\phi\)。其它情形只用单调性，分母不正也可记 \(\lambda=1\)。特别 \(\tfrac12\sum_e E(2S_e\cdot F_e-|F_e|^2)-N_R\) 是一整个时间壳下降量 \(J(r)-J(R)\) 的下界。分子可用跨过内层两端的分部，分母仍直接用 \(S_e\) 计算。

两端的期望不需真实后验密度。\(n_e=0\) 时可按 PF10 后的高斯配对及符号平均消掉全部辅助量，只剩原边矩。试探若从样本拟合，评价时仍须给出真期望界或相应的独立误差控制。

### 6.2　固定原格上的最优性与导数支撑

若 \(J(r)>0\)，SH32 在所有有限试探中的下确界正好是 \(J(R)/J(r)\)。先以多项式逼近 \(P_{e,\infty}R_e\)，令 \(B_\phi\to0\)。下端用 \(F_e\to P_{e,r}S_e\) 即取满。由基本面分隔，给 \(\mathcal H_e\) 后 \(P_{e,r}R_e\) 只再依赖 \(Z_{-r},Z_r\)，因为 \(R_e\) 自己只涉邻片以内的面与根噪声。外层取 \(V_{ji}=0\)，让热浴步数趋于无穷。正谱收敛到不动空间投影。每一给定表上的密度在自由边积球上光滑正，几乎处处不依赖任何一根自由边即为常量，所以不动投影是 \(P_{e,R}\)。这已给 SH31 的最优值。

也可全取 \(n_e=0\)。对任何 \(s\in[1,k/2]\) 逐格都有
\[
 \begin{split}
 \inf_{\phi,V}\tfrac12\sum_e E
 \left|R_e-\phi_e(\mathcal H_e)
       -\sum_{j\in\mathcal D_{e,s},i}\mathcal T_{ji}V_{ji}\right|^2
   &=J(s),\\
 \inf_{\psi,V}\tfrac12\sum_e E
 \left|R_e-\psi_e(\mathcal H_e,\mathcal Y_R)
       -\sum_{j\in\mathcal D_{e,r},i}\mathcal T_{ji}V_{ji}\right|^2
   &=J(r)-J(R).
 \end{split}                                                       \tag{SH33}
\]
根边辅助参数 \(bc_\beta\ne0\) 几乎处处。按 PF10 在给定表上取散度的正交补，测度的正性使其沿每根自由边的弱导数为零，只剩给定表的函数。多项式测试的稠密性可先在积球上作 \(C^1\) 逼近，再用 \(Y_e\) 的高斯尾分离给定表。具体地，任乘给定表多项式后都为零的符号矩，由指数可积性对特征函数展开即给零测度。SH30 的观测导数已经消去奇异尺度，矩估计在未筛原场及独立 \(G\) 下成立。于是固定 \(\phi,\psi\) 时先取分部闭包，剩下 \(P_{e,s}S_e\) 或 \(P_{e,r}R_e-\psi_e\)。再取低维表的投影得两式，后一式也可只给 \(\psi_e\) 读 \(\mathcal H_e,Z_{-R},Z_R\)。第一式的外层投影只读 \(\mathcal H_e,Z_{-s},Z_s\)。因此试探系数也可只在该闭带的原边上求稠密，上述证明在真实边界给定后原样成立。

**支撑限制是微分位置，不是系数次数。** 若 SH31 中所有分部及所有热浴更新都只用 \(\mathcal D_{e,s}\)，\(s\le R\)，则即使系数另读全部外场，仍有 \(N_R\ge J(s)+B_\phi\)。这些操作都保留 \(P_{e,s}\) 投影。尤其 \(s\le r\) 时不能给出任何 \(\lambda<1\)。这里热浴要求预定的随机扫描或任一正自伴且保留该投影的收缩。没有将一般的依状态选择顺序当作正自伴核。

### 6.3　有量纲因子的相邻尺度判别

先陈述下节证明的短格步估计。固定 \(0<\gamma<1/20\)，在给定前缀的 \(s\le\beta^\gamma\) 上有 \(J(s)\asymp w k^3/s^3\)。两常数与 \(w\) 无关，先取前缀内足够细的格。

从 \(s_0=\lfloor\beta^\gamma\rfloor\) 起逐次约加倍，最后截在 \(s_b=\lceil gk\rceil\)。也允许任意严格递增整步分割。每段任取 SH32 的预定有限试探。置
\[
 E_j=\left[\log\left(\lambda(s_j,s_{j+1})
                         (s_{j+1}/s_j)^3\right)\right]_+ .
\]
若 \(\lambda=0\) 直接令 \(E_j=0\)。逐段相乘给
\[
 \boxed{\qquad
 J(s_b)\le C w(k/s_b)^3\exp\!\left(\sum_{j<b}E_j\right).
 \qquad}                                                          \tag{SH34}
\]
只要一段 \(\lambda=0\)，余下 \(J\) 即为零。对第二种布局的**任意一组** \(w=2K L^{-1/3}\)，由 SH11、SH26 和 SH34，持续 \(\delta\ge\delta_0>0\) 必须满足
\[
 \liminf_{\rm 原限序}
       \left(\sum_{j<b}E_j-\log(1/w)\right)\ge -C_{\delta_0,K_0}.
 \tag{SH35}
\]
这里 \(g^3L=K_0^3\)，固定 \(K,K_0\) 各自充分大。因此若仅在一组上能使累计正部至多 \((1/3-\epsilon)\log L\)，便排除该峰列上的持续正错位。若所有整倍段都给 \(\lambda\le1/8\)，只剩末段至多 \(3\log2\)。还允许超过 \(1/8\) 的各层按对数超额支付。把每段都估成同一个大于 \(1/8\) 的常数则不够，固定前缀内段数已无界。第一种固定宽布局仍有 SH5、SH17 和 SH25，但 SH35 中的对数不再增长。

SH35 可在 SH32 的精确下确界上读，两种量均由真实 Wilson 条件积分定义。它把待证的相邻尺度方向写成了**较厚层的上端与较薄层的下端之比**。没有证明这些比值在中间格步范围满足所需的累计上端。

## 7　任意高次局部分部仍留下多少磁面费用

本节 SH36–38 只用原作用、[FL1–4、FL49–50、FL62](../physical-local138/README.md) 及前缀内的 \(\beta\asymp\log k\)。无需 S1。固定 \(0<\gamma<1/20\)，对 SH2 每组宽 \(w\)，\(1\le s\le\beta^\gamma\)，置 \(N_s=w k^3/s^3\)。则
\[
 \boxed{\quad c N_s\le J(s)\le\mathcal J_B(s)\le C N_s .\quad}       \tag{SH36}
\]
还可取 \(c>0\) 使
\[
 \begin{split}
 \rho\{\,\forall s\le\beta^\gamma,\
                 i(B:\mathcal Y_s\mid C_0)\ge cN_s\,\}&\longrightarrow1,\\
 \rho_T\{\,\forall s\le\beta^\gamma,\
                  \mathcal J_B(s;T)\ge cN_s\,\}&\longrightarrow1 .
 \end{split}                                                       \tag{SH37}
\]
这里 \(s\ge1\) 为整数，先在每个固定物理前缀加细。因组数在固定前缀有限，还可同时对所有预排组取交。短格步 \(s/k\) 在此前缀内趋零。

### 7.1　给真余片后，下端仍来自条带内部

从两条带中的第一条取一个三维长方体 \(D\)，每一轴取中间一半，格点数 \(|D|\asymp w k^3\)。令 \(Y\) 为时刻 \(s\) 的 \(D\) 内部闭图，时刻零同型图在 \(B\) 内。由 FL49 的矩形版本，
\(\rho\{i(B:Y)<c_1 N_s\}\le C e^{-c_2N_s}\)，其中由子图扩至 \(B\) 只多付一次条件信息负尾。两种原图的边界相隔 \(s\) 步，检验直接读磁面。关键是证明 \(C_0\) 对 \(Y\) 所能预报的部分仅占小量。

取 \(\gamma<\gamma'<1/20\)，在 FL1 中用 \(\gamma'\)，选 \(0<\eta<\gamma'-\gamma\)。在 \(Y\) 上用步长 \(q=s\lfloor\beta^\eta\rfloor\) 的矩形单元，边宽在 \([q,2q]\)。按字典序扫闭图，首个以外都是 FL4 的常规位置。核对边界时，邻域是截在矩形内的坐标积。在未被截的坐标上，较早邻居组成下集，从每一个较早邻居向坐标较小处均可走到同一最小邻居。当前不是首个时，有某个负向共面邻居已读。边界顶点处，若在某坐标上只留一侧，取该侧为小侧，其余坐标仍按通常方向。已读族仍是下集。邻域无绕圈，\(C_0\) 到这些盒的空间间距至少 \(c w k-O(q)>0\)。故 \(C_0\) 只属待比较的远处记录，不能先把它塞进局部前序。

在 FL62 中把被扫片换成 \(Y\)、外部资料换成 \(C_0\)。逐块给盒壁后，分子是同一真盒律，预报只用已读局部前序。常规块平均至多一个常数。首块逐边给积 Haar，六钉真条件密度至多 \(C(1+\beta)^{3/2}\)，对其再条件混合仍成立。得到
\[
 I(C_0:Y)\ \le\ C |D|/q^3+Cq^3\log(2+\beta)
                  \ =\ O(\beta^{-3\eta}N_s)+o(N_s/\beta).
 \tag{SH38}
\]
末项用固定前缀的 \(k\) 比 \(\beta\) 的任意幂增长快。于是 \(i(C_0:Y)\) 的正部均值至多 SH38 加一。逐点恒等式
\[
 \begin{split}
 i(B:\mathcal Y_s\mid C_0)
 =i(B:Y)-i(C_0:Y)+i(C_0:Y\mid B)
                   +i(B:\mathcal Y_s\setminus Y\mid Y,C_0)
 \end{split}
\]
中两项条件信息只付指数负尾。先在二进步数和最后 \(\lfloor\beta^\gamma\rfloor\) 上作比较，共 \(O(\log\beta)\) 次，SH38 的 Markov 误差和趋零。任意中间步数 \(s\) 向上取已比较的 \(s'\le2s\)，再扣 \(i(B:\mathcal Y_s\mid C_0,\mathcal Y_{s'})\) 的负尾，这一步可对所有 \(s\) 求并。取足够小的 \(c\) 得 SH37 第一行。给 \(t\) 后大概率事件的条件概率对趋一质量的 \(t\) 仍趋一。原信息密度的负部均值给 \(t\) 后也至多一，因为给 \((\mathcal Y_s,C_0)\) 已含 \(t\)，分子仍为真条件密度。下调常数得第二行。再用 SH26 即得 SH36 下端。

### 7.2　上端只按条带体积计算

若 \(s\) 大于 FL4 需要的固定起点，按宽度在 \([s,2s]\) 的单元扫两条带的三维闭图，墙边已给，仍按字典序。内区离墙及周期切口超过 \(4s\)，前序在每个 FL2 盒内同矩形扫描，\(C_0\) 在盒外，\(\mathcal Y_s\) 也在盒外。逐块用 FL62 给平均上端 \(C\)。贴墙及贴切口的单元涉及 \(O(sk^2)\) 根边，以积 Haar 粗付 \(O(sk^2\log(2+\beta))=o(N_s)\)。若 \(s\) 小于固定起点，直接用 SH26、SH27、一致二矩及 SH28，全部横边只有 \(O(wk^3)\) 根。得 SH36 上端。

因此选择充分大的固定整数 \(b_0\)，只要 \(b_0s\le\beta^\gamma\)，就有
\[
       c' w k^3/s^3\le J(s)-J(b_0s)\le C w k^3/s^3 .               \tag{SH39}
\]
要用较大固定比值，是因为 SH36 本身没有给出相邻两倍下端常数。SH39 仅说明在这些格步上跨过一批层确有相应费用。

### 7.3　不能以增加次数替代时间厚度

对 SH33 第一式，即使系数读全部原场，导数位置局限于 \(\mathcal D_{e,s}\) 仍给下端 \(c N_s\)。对第二式，外层 \(R\ge gk\) 时，峰支上由 SH25 与 SH36 得
\[
 \inf_{\psi,V}\tfrac12\sum_e E
   \left|R_e-\psi_e(\mathcal H_e,\mathcal Y_R)
                -\sum_{j\in\mathcal D_{e,s},i}\mathcal T_{ji}V_{ji}\right|^2
       \ \ge\ c N_s-L-O(X^{-\xi}).
 \tag{SH40}
\]
故哪怕把**整个物理远场**免费放进分母预报，若只在 \(\beta^\gamma\) 步内消去散度，平均每根横边仍有 \(c/s^3\) 量级的平方费用。把允许位置扩大到 \(\mathcal D_{e,\lceil gk\rceil}\)，对于同一外层 \(R\)，第二式的**总和**却由 SH25、SH28 控制在 \(O(L^{-1/3})\)。这两项取了各自的最优闭包，没有给出达到物理上端所需的具体多项式次数或热浴步数。

SH37 与 SH23 还给出固定对面片下的核查。对趋一质量的 \(t\)，所有上述短层在到达 \(R\) 前仍要损失至少 \(c' N_s\)。确实在每个有限前缀，先由 SH24 在一处固定正物理时距给 \(\mathcal J_B(R)\) 有限上端，且同一热迹提取控制该处值，Markov 后远小于最小 \(N_s\)。这里远层可取预定 \(gk\) 再用单调性。若按 SH28 第二行扣直线部分，它在给 \(t\) 下非负，最大全部不超过第一步直线条件 KL，普通均值由 SH26 控制。也可在同一批 \(t\) 上忽略。

## 8　同一热窗上的两种重抽

令 \(\nu=\rho_Z\)，在 \(L^2(\nu)\) 上用 [WD2、WD4、WD11](../physical-ward130/README.md) 的等距变换
\[
 O h=h\sqrt{d\nu/dz},\qquad
 \sigma_{\rm th}=O^{-1}\frac{\mathsf T^k}{\mathsf K(k)}O,\qquad
 \langle h,D_s h\rangle=\tfrac12 E_\rho|h(Z)-h(Z_s)|^2 .
\]
在时刻零两排各放 \(m\) 只宽 \(2h_{\rm gap}=2K L^{-1/3}\) 的前述区间。允许第一排选 \(i\) 又在第二排独立选 \(j\)。记这两窗的并为 \(B_{ij}\)，\(\Pi_{ij}\) 为只给 \(Z\setminus B_{ij}\) 的条件期望投影。令 \(M=m^2\)。也可只留一对固定物理宽度的窗，此时 \(M=1\)。下面 \(h\) 指函数，\(\ell=\log(2+L)\)。

**共同子空间。** 令 \(p_\alpha\) 为 \(\sigma_{\rm th}\) 的特征值，\(\mathcal P_0\) 为 \(|Xp_\alpha-1|\le X^{-1/4}\) 的热谱投影。可取
\[
 \begin{split}
 \mathcal V\subseteq\operatorname{Ran}\mathcal P_0,\qquad
 &\dim\mathcal V\ge(\delta-o(1))X,\\
 h\in\mathcal V,\quad \|h\|_\nu=1\quad\Longrightarrow\quad
 &\sum_{ij}\|\Pi_{ij}h\|_\nu^2
                   \le C M\ell^2/L=o(1),\\
 &\langle h,D_1h\rangle\le C\ell/k,\qquad
  \sup_{s}\langle h,D_s h\rangle\le C\ell L^{-4/3}.
 \end{split}                                                       \tag{SH41}
\]
所有谱组合都在相同 Gauss 空间的同一窗内。可再交上零均值超平面，至多损失一维。若只需 \((\delta-\epsilon)X\) 维，三个上端都可少一个 \(\ell\) 因子，常数另依赖固定 \(\epsilon>0\)。

在第一种重抽中，给同片余边，成对重抽这两窗，\(h\) 的平均条件方差为 \(1-\|\Pi_{ij}h\|^2=1-o(1)\)。在第二种重抽中，即使只固定相距 \(s\) 的一整片，重抽整张 \(Z\)，平均条件方差也不超过 \(2\langle h,D_s h\rangle\)，用 \(h(Z_s)\) 预报即可。前一种重抽要将其它时刻积分掉。直接把两窗原边换成给定全外场的热浴，不会实现前一种重抽。

### 8.1　从半核列到真实热窗

令
\[
 v_t(z)=\sqrt{\frac{d\rho(Z\mid T=t)}{d\nu}(z)},\quad
 A_*=\int a(t)\,|v_t\rangle\langle v_t|\,d\nu(t).
\]
半核正且对称，SH3 给
\[
   \|v_t\|_\nu=1,\quad \int |v_t\rangle\langle v_t|\,d\nu(t)=\sigma_{\rm th},
   \quad 0\le A_*\le\sigma_{\rm th},\quad \operatorname{Tr}A_*=\delta+o(1).
 \tag{SH42}
\]
取 SH7–8 中的名单同时覆盖 \(M\) 份，每份用 \(Y_{ij}=Z\setminus B_{ij}\)。每一份仍有两条空间弧，统一放在同一对固定大弧内。这里换用 \(J\) 在普通律下的后验来列名单，取 \(z=L/2\)。记
\[
 f_0(u,Z)=\mathbf1\{\exists i,j:\ 
           \rho(J=u\mid Y_{ij})>e^{L/2}/m_0\},\qquad
 G_0(u)=E_\rho(f_0(u,Z)\mid U=u).
\]
SH8 的名单可以是任意可测名单，故 \(E_{2Q}f_0(U,Z)=O(\ell/L)\)。按 SH9 以 \(s\asymp L\) 份平移重复这枚指示，分母换成 \(s^{-1}+G_0(U)\)。方差上端为 \(1/s+O(s X^{-\xi})\)，因为行内方差不超过 \(G_0(u)\)。于是 \(M_0=\sum q_uG_0(u)\) 满足
\[
 M_0\le C\ell/L+C\sqrt{(s^{-1}+M_0)/s},
 \qquad M_0\le C'\ell/L .
\]
由一次 CX45 及 SH4 选权，\(a(T)d\rho\) 下 \(J\ne J'(T)\) 或 \(f_0(J'(T),Z)=1\) 的质量至多 \(C\ell/L\)。

固定 \(t\)，在上述好事件上截取 \(v_t^+\)，剩下 \(v_t^-\)。给任一 \(Y_{ij}\)，在 \(\nu\) 下好事件的条件概率至多 \(e^{L/2}/m_0\)。条件 Cauchy 得
\(\|\Pi_{ij}v_t^+\|^2\le(e^{L/2}/m_0)\|v_t^+\|^2\)。
坏部按原范数支付，因其平方正是给 \(t\) 的失败概率。故
\[
        \operatorname{Tr}\left(A_*\sum_{ij}\Pi_{ij}\right)
                                      \le C M\ell/L.                \tag{SH43}
\]
这里给 \(t\) 的坏部保留在二范数的**平方**上，没有先对最坏的对面片取界。

### 8.2　时间搬运的两个精度

由 WD11–12 和 \(\mathsf K(\lfloor k/2\rfloor)/\mathsf K(k)=O(1)\)，
\[
                    \operatorname{Tr}(\sigma_{\rm th}D_1)\le C/k .
\]
热迹比来自 [#107 (3)](../../2026-12-14/physical-mark107/README.md)，也可先用 \(k e_\alpha e^{-k e_\alpha}\le C e^{-k e_\alpha/2}\) 控制 WD12 的主项。对任意 \(s\)，\(D_s\preceq D_{k/2}\)。确实对有界 \(h\) 将 \(E\overline{h(Z)}h(Z_s)\) 按两段核的谱展开。每对根的配对因子是
\((\lambda_i^s\lambda_j^{k-s}+\lambda_j^s\lambda_i^{k-s})/2\)，系数是乘法算子的矩阵元模方，真转移的 \(\lambda_i\ge0\)。算术几何平均给半圈最小，截断逼近到 \(L^2\) 即得。

另令 \(F_u=\sqrt{d\rho(T\mid U=u)/d\nu}\)，\(D_U\) 表在原圆上给 \(U\) 的平均条件方差型，作用于 \(h(Z)\)。有
\[
 \begin{split}
 E_\rho\|v_Z-F_U\|_\nu^2&\le C L^{-4/3},\\
 \operatorname{Tr}\big[\sigma_{\rm th}(D_U+D_{k/2})\big]
                                            &\le C L^{-4/3}.
 \end{split}                                                       \tag{SH44}
\]
这里用两条固定宽带 \([0,1/4]\)、\([1/2,3/4]\)。[W1 §6](../physical-wide119/README.md) 给 \(I(Z:T\mid U)\le X^{-1+o(1)}\)。在 \(v_Z\) 与 \(F_U\) 中间插入 \(\rho(T\mid Z,U)\) 的平方根密度。到 \(F_U\) 的平方距离均值由该 KL 上控。到 \(v_Z\) 的平方距离至多两倍 TV 之均值，而给 \(Z\) 后混合行到自身第 \(u\) 行的 TV 至多 \(1-\rho(U=u\mid Z)\)。按 \(U\) 平均，\(1-\sum p_{u\mid Z}^2\le2(1-p_{J\mid Z})\)，CX45 即给第一行。给 \(U\) 取最佳预报只使费用减少，得 \(D_U\) 项。时间平移和 W1 给 \(E\|v_T-F_U\|^2\) 同阶上端，具体地先以 \(J_0\) 为参考号，再扣 \(\rho(U\ne J_0)\) 的四倍。由 SH42，\(\operatorname{Tr}\sigma_{\rm th}D_{k/2}=\tfrac12 E\|v_Z-v_T\|^2\)，得第二项。此处不用 Fano 的对数字母损失。

取 \(A_0=\mathcal P_0 A_*\mathcal P_0\)。有限原格的热有效秩若与选定的 \(X\) 有误差，先在固定前缀内取到远小于窗宽。S1 给 \(\operatorname{Tr}[(I-\mathcal P_0)\sigma_{\rm th}]\le C X^{-1/2}\)，故
\[
 \operatorname{Tr}A_0=\delta-o(1),\quad
 \|A_0\|\le (1+X^{-1/4})/X,\quad
 \operatorname{Tr}\left(A_0\sum\Pi_{ij}\right)
                         \le C M(\ell/L+X^{-1/2}) .
\]
最后一项用 \(\Pi_{ij}\mathcal P_0 v_t=\Pi_{ij}v_t-\Pi_{ij}(I-\mathcal P_0)v_t\)。时间各项则直接由 \(A_0\preceq\sigma_{\rm th}\) 支付，故没有 \(k X^{-1/2}\) 的错误。压缩到 \(\mathcal P_0\) 的非负型
\[
         \frac{L}{M\ell}\sum_{ij}\Pi_{ij}
            +kD_1 + L^{4/3}(D_U+D_{k/2})                            \tag{SH45}
\]
与 \(A_0\) 配对的迹有界。在其大于 \(\ell\) 的谱区，\(A_0\) 的质量至多 \(C/\ell\)。余下用 \(\|A_0\|\) 计维数即得 SH41，且该空间上 \(\langle h,D_U h\rangle\le C\ell L^{-4/3}\)。换用充分大固定切口给固定损失版本。

### 8.3　不用未知后验的谱检验

给每个 \(Y_{ij}\) 任取有限个在 \(\nu\) 中标准正交的规不变读数，记它们所张空间的投影为 \(G_{ij}\)。允许不同组之间不正交。用 \(P_1 h=E[h(Z_1)\mid Z]\)，\(D_1=I-P_1\)。由 SH41 的构造，将 SH45 中时间末项整个去掉，再以 \(G_{ij}\preceq\Pi_{ij}\) 替换，得
\[
 \#\left\{\text{特征值}\left(
    P_1-\frac{L}{kM\ell}\sum_{ij}G_{ij}\right)
                          \ge 1-\frac{\ell}{k}\right\}
                      \ \ge\ (\delta-o(1))X .                     \tag{SH46}
\]
特征值按重数计。取的是 SH45 中特征值至多 \(\ell\) 的那批组合，故这里保留 \(\ell\) 而无需未知常数。有限格 \(P_1\) 由普通相邻片联合律给出，在紧空间上有光滑有界密度核。它是紧自伴算子，右阈值为正时计数有限。式中只需相邻片和有限个真片函数的内积。若能用某批读数把这项计数压到 \(o(X)\)，就排除持续正错位。单独压缩到任意试探子空间只会给计数下端。要验证反向计数上端，仍要控制未测空间的算子误差。

### 8.4　即使更新几乎整只圆

这里给一个关于实现重抽的限制，另用 [W1](../physical-wide119/README.md) 的宽带预测。取 \(0<d\le1/8\)，允许 \(d^{-3}=o(L)\)，每个前缀内先对齐。SH41 可再删 \(o(X)\) 个方向，使以下结论对其余整个单位球面同时成立。设 \(Q_*\) 是保普通四维律的更新，实函数 \(h\) 以 \(h(Z)\) 提升到四维场。下表的“保留”指一次更新前后这些空间片完全相同。

| 每一步的保留条件 | 同一可逆核迭代所需步数下端 | 任意预定的保平衡核序列所需步数下端 |
|---|---:|---:|
| 保留给定的 \(Z_1\) 或 \(Z_{-1}\) | \(c k/\ell\) | \(c\sqrt{k/\ell}\) |
| 保留任一事先指定的整片，允许预定权的平衡更新混合 | \(c L^{4/3}/\ell\) | \(c L^{2/3}/\sqrt{\ell}\) |
| 至少保留一段长 \(4d\) 的全部空间片，位置可依实际转移而变 | \(X^{1-o(1)}\) | \(X^{1/2-o(1)}\) |

步数以下列**必要的二次型试验**为标准。以平衡启动，最终对这批 \(h\) 至少做到
\(\tfrac12 E|h(Z^{\rm end})-h(Z^{\rm start})|^2\ge1/2\)。
若给 \(Y_{ij}\) 后独立重抽 \(B_{ij}\)，左端为 \(1-o(1)\)。§8.5 另用有界读数控制总变差。对第三行，\(d\) 可固定，也可以例如取 \(L^{-1/4}\)。本小节没有取常数倍 \(L^{-1/3}\) 的端点。

先证明前两行。若更新固定片 \(Z_s\)，在更新前后都用 \(h(Z_s)\) 作同一比较，则一步的左端至多 \(4\langle h,D_s h\rangle\)。若可逆，谱在 \([-1,1]\)，\(1-x^b\le b(1-x)\) 表明 \(b\) 步至多放大 \(b\) 倍。一般序列用平方三角不等式至多放大 \(b^2\) 倍。预定混合只要求各分量也保平衡。

为证明第三行，取环上间距至多 \(d\) 的 \(O(1/d)\) 个起点，每处读两片 \(A=(Z_\tau,Z_{\tau+d})\)。任意长 \(4d\) 的完整保留段含一份 \(A\)。从每个 \(A\) 均有预先选定的 \(\widehat U_A\) 使
\[
                     \rho(\widehat U_A\ne U)\le X^{-1+o(1)} .
 \tag{SH47}
\]
验证不同带宽之间的换号。以 \(A'\) 表 \(A\) 的半圈平移。用间距 \(d\) 的同型 W1 标签及其近均匀性，\(I(A:A')\ge L-X^{-1+o(1)}\)。另一方面将两带各从对应起点加宽至 \(1/4\)，两处空弧各长 \(1/4\)。在第二带用宽 \(1/4\) 的 \(U'\) 作标签，W1 §6 给 \(I(A:A'\mid U')\le X^{-1+o(1)}\)。故 \(H(U'\mid A)\le X^{-1+o(1)}\)。以条件众数预测，再由宽 \(1/4\) 标签的平移错配换回 \(U\)，即 SH47。没有预设两个不同宽度的编号相同。

令 \(Bh=E[h(Z)\mid U]\)，将其视作标签的函数。由 SH45，
\(\|h(Z)-(Bh)(U)\|_2^2\le C\ell L^{-4/3}=o(1)\)。
对 SH41 子空间内任意标准正交基 \(h_j\)，Bessel 给
\(\sum_j |(Bh_j)(u)|^2\le1/p_u\le C X\)，末步来自 W1。于是
\[
   \sum_j\sum_A E|(Bh_j)(U)-(Bh_j)(\widehat U_A)|^2
                              \le C X\,d^{-1} X^{-1+o(1)}
                              =X^{o(1)} .
\]
记此非负型的实际迹为 \(b_*\)，在大于 \(\ell(1+b_*)/X\) 的方向上至多损失 \(X/\ell\) 维。余下单位组合的整组误差之和至多 \(X^{-1+o(1)}\)。转移前后必有一份 \(\widehat U_A\) 未动，分别比较两侧再对全组求和，利用两端平衡，\((Bh)(U)\) 的一步平方变化至多 \(X^{-1+o(1)}\)。按前两行办法迭代这个**宽带函数**，只在初末两端换回 \(h(Z)\)，各付 \(o(1)\) 二范误差。得第三行。这里并未把宽带的一步精度直接赋给单片函数。

### 8.5　有界检验给出理想重抽的总变差障碍

对给定 \(i,j\)，令 \(P_{\rm id}^{ij}\) 为同一份 \(Y_{ij}\) 下独立抽两次 \(Z\) 所得的有序对律，\(P_{\rm run}\) 为从普通圆启动，经 \(b\) 步更新，取初末两张时间零片所得的有序对律。以下甚至只须每一步两端都是普通平衡律，第一行另需同一可逆核。在每个固定物理前缀先读有限格下式，步数因子乘在对应的**有限格上端**上。对每个 \(i,j\)，
\[
 \boxed{\quad
 {\rm TV}(P_{\rm id}^{ij},P_{\rm run})
     \ \ge\ \delta-C\ell/L-\begin{cases}
     Cb/k,&\text{保留给定邻片，同一可逆核},\\
     Cb^2/k,&\text{保留给定邻片，一般序列},\\
     Cb L^{-4/3},&\text{每步预先选任一完整片保留},\\
     C L^{-4/3}+Cb\,d^{-1}e^{C(d^{-3}+L/\ell)}/X,
                   &\text{每步实际保留某个长 }4d\text{ 的整带}.
                    \end{cases}
 \quad}                                                           \tag{SH48}
\]
末行 \(K_* L^{-1/3}\le d\le1/8\)，\(K_*\) 固定充分大。整带位置可以随场改变，不要求前后留下同一段。只须段内的空间片相同。预先选定整片的版本也可按预定权混合各自保平衡的步。若每一步还都保留 \(Y_{ij}\)，左端即给定初态 \(Z\) 的输出律到理想重抽律的平均 TV。式中按原限序可另有每个前缀内任意小的热表提取误差。

用两个确实有界的读数证明。其一为
\[
       C_*(z,z')=1-\langle v_z,v_{z'}\rangle_\nu\in[0,1].
\]
由 SH42–43，对每个 \(i,j\) 单独用其证明的单项上端，
\[
 E_{\rm id} C_*=\operatorname{Tr}[\sigma_{\rm th}(I-\Pi_{ij})]
       \ \ge\ \operatorname{Tr}[A_*(I-\Pi_{ij})]\ge\delta-C\ell/L .
\]
保留邻片时，一步的均值是向量 \(v_Z\) 变化的半平方，至多 \(4\operatorname{Tr}(\sigma_{\rm th}D_1)\le C/k\)。如 §8.4 迭代，得到前两行。

其二为 \(1_{\{J(z)\ne J(z')\}}\)。理想重抽第一张片可先连同 \(T\) 按普通圆抽出，第二张仅给 \(Y_{ij}\) 独立重抽。只计权 \(a(T)\) 的好事件，其质量至少 \(\delta-C\ell/L\)，在其上第二张再报相同号的概率至多 \(e^{L/2}/m_0\)，由 §8.1。故理想重抽的错配概率也至少 \(\delta-C'\ell/L\)。每一步保留预定片，前后都与该片的单片读号比较，用 [W21](../physical-wide119/README.md) 的平移及 W1，错配概率至多 \(C L^{-4/3}\)。逐步求并即得第三行。若留下某个整带，只在初末两次用单片错配，逐步比较的是固定的 \(U\)。预排的 \(O(1/d)\) 份片对中至少一份没动，故可用 SH47 或下述端点加强后求并，得第四行。此证明直接控制有序对律，与 §8.4 的无界二范读数区分。

**核对短带端点。** 对 SH47 的每一份 \(A\)，包括 \(d=K_* L^{-1/3}\)，实际可取
\[
             \rho\{\widehat U_A\ne U\}\le C L e^{C/d^3}/X
                              +X^{-1+o(1)} .                      \tag{SH49}
\]
右边最后的次幂项来自固定宽度 W1。固定宽 W1 的该项至多 \(e^{C L/\ell}/X\)，代入 SH48 可将 \(L\) 的因子也吸收到此指数。要点是只需比较两条带的互信息，无需在该宽度调用 W1 的标签构造。

按 [W2、W22–23](../physical-wide119/README.md) 将时间核校准为 \(S_v=e^{cv}\mathsf T^{vk}\)，\(F(1)=F(2)=X\)。记 \(P_*\) 为 \(\lambda_\alpha=\log(Xp_\alpha)\ge-1\) 的窗。对所有用到的实际 \(v\in[d/2,2]\)，有
\[
 |F(v)-X|+\|S_v-P_*\|_{\rm HS}^2\le H_d=C e^{C/d^3},\qquad
 \sum_{\alpha\in P_*}\lambda_\alpha^2\le C .
\]
第一项在端点也由 [#107 (3)–(4)](../../2026-12-14/physical-mark107/README.md) 的短时上端和 \(c-a_n=O(1/X)\) 得到，窗内一次和有界，窗外直接付 \(F(v)\) 减窗内和，平方误差用 \(F(2v)\) 的尾或单调性。\(K_*\) 取得充分大使 \(H_d\le X^{1/4}\)。对 \(d\le v,w\le1-d\)，把
\(Q_v=X^{-1}S_v\circ S_{1-v}\) 在 \(S_d\) 处逐点展开，二次项一范数费用 \(O(H_d/X)\)。线性项中的
\(S_v+S_{1-v}-S_w-S_{1-w}\) 在窗内逐根消去常数项和一次项，窗外由短时尾，迹范数至多 \(C H_d\)。与 \(S_d\) 逐点乘后，一范数至多再乘 \(\|S_d\|_{\rm op}\)，逐个单位谱向量取绝对值再配对即可。故
\(\|Q_v-Q_w\|_1\le C H_d/X\)。

像 CR10 一样扣去共同对角，非共同质量的对数代价 \(\le C L H_d/X\)。共同部分把核比值积分扩至 \(Q_w\)，只多付非共同质量及 \(|F(1+v-w)/X-1|\le H_d/X\)，再交换 \(v,w\)。于是 W23 对 \(A,A'\) 的两条短带给
\[
                  |I(A:A')-L|\le C L H_d/X.                       \tag{SH50}
\]
两带的开内部给各自端点后为独立桥，故只用四张片仍为等式。接续 SH47 的宽带比较即得 SH49。

### 8.6　同一可逆核保留整带时，可把步数提高到近线性

在 SH48 的末行若迭代同一可逆核，有更强的
\[
 {\rm TV}(P_{\rm id}^{ij},P_{\rm run})
       \ge \delta-C\ell/L-Cb\,d^{-1}L e^{C/d^3}/X .
 \tag{SH51}
\]
例如固定 \(d>0\)，即使 \(b=o(X/L)\)，TV 仍至少是 \(\delta-o(1)\)。在 \(d=K_* L^{-1/3}\) 处，充分大固定 \(K_*\) 可使每步费用至多 \(X^{-1+\epsilon}\)，其中 \(\epsilon>0\) 先给定。这里没有把一个固定 \(K_*\) 写成已经给出 \(X^{-1+o(1)}\)。

取 \(\alpha=d/32\)，时间圆上放两条宽 \(\alpha\) 的完整带 \(A_0,A_*\)，分别从零、半圈起。按至多 \(\alpha\) 的网距预排 \(O(1/d)\) 条同宽带 \(A_i\)，只取离这两条带至少 \(\alpha\) 的那些。任何长 \(4d\) 的保留段仍有一条完整落在其中，因两处禁用起点各只有 \(O(\alpha)\) 长。各带以下只读它的两个端点片。按 SH50 对每一组三带做 W23 的同一次计算，三带总相关是 \(2L+O(LH_d/X)\)，两两信息各为 \(L+O(LH_d/X)\)，\(H_d=C e^{C/d^3}\) 的常数可增大以容纳 \(\alpha\)。故
\[
 I(A_0:A_*\mid A_i)+I(A_0:A_i\mid A_*)\le C L H_d/X .
\]
确实每个条件信息是三带总相关减去两项含所给带的两带信息。端点已经决定相应密度比，丢掉带内部原边没有损失。

写 \(e_J\) 为 \(J(Z)\) 的单位坐标向量，\(\Phi=E[e_J\mid A_*]\)，\(\Phi_i=E[e_J\mid A_i]\)。插入给 \(A_*,A_i\) 的共同预测，对两项分别以 Pinsker 控制向量平方差，得
\[
 E\|\Phi-\Phi_i\|^2\le C L H_d/X,\qquad
 E\|\Phi-e_J\|^2\le E\|e_{J'}-e_J\|^2\le C L^{-4/3}.
\]
第一项利用 \(J\) 是 \(A_0\) 的函数，第二项因 \(J'\) 可由 \(A_*\) 读出。每步有某个 \(\Phi_i\) 在前后相同。两侧向它比较后对 \(i\) 求和，一步 \(\Phi\) 的均方变化至多 \(C d^{-1} L H_d/X\)。可逆迭代只放大 \(b\) 倍，最后在首末两端才换回 \(e_J\)。因标签错配概率等于两个单位坐标向量的半平方距离均值，得到 SH51。对一般序列这里仅得 \(b^2\) 倍，所以仍保留 SH48 的最后一行。

SH48 和 SH51 的理想对照是***同片给余边后重抽***。这些障碍不排斥用一次同时触及全时间圆的更新，也不表示原理论已经存在物理质量隙。

## 9　对照与尚缺的物理估计

* **紧 \(U(1)\) 与三色 Maxwell。** [紧圆和通量的对照](../../2026-12-14/physical-neutral106/CONTROLS.md)、[G §9](../physical-group120/README.md) 及 [T §8](../physical-torus135/README.md) 所取的紧圆 Wilson 对数轨道上，一份或三份的平坦角使 \(X\) 增长，固定磁模使 \(K_1K_3/K_2^2\) 与一有正间距，S1 失败。三色自由 Maxwell 要保留整数通量，基准热时长取 \(\varrho x\)。固定 \(Z\)，\(x=Y\to\infty\) 时 \(K_1\) 的通量因子按 \((x/(\varrho Z))^3\) 增长，三迹比的通量因子趋于 \(64/27\)。若固定 \(Y,Z\) 后令 \(x\to\infty\)，\(K_1\) 有有限极限。两者的纵向 \(xE_\gamma=2\pi\)，但 \(YE_\gamma\) 分别为 \(2\pi\) 与趋于零。条件信息递推可用于这些概率模型，三球力、非交换分部及峰支低泄漏都需各自另证。
* **四维共形。** 若四轴同比放大后固定形状有含真空及正能级的有限前三热迹极限，则 \(X\) 有界，严格 Cauchy 给 \(K_1K_3>K_2^2\)。没有 SH1 所用的 \(L\to\infty\) 列。这里仅对照此种有限热表。
* **三维 Ising 临界点。** 固定热临界周长 \(Z_c\)，再让其余方向增长时 \(Z_c/u_n\to0\)。[C39](../physical-cross118/README.md) 的三维最近邻铁磁 Ising 在 \(2s_0\times R'\times R'\) 盒、固定 \(s_0\ge6\)、正有限耦合含临界值时，两片亲和度至多 \(e^{-c_{\beta_{\rm I},s_0}^2 (R')^2/72}\)。整片短距费用按面积增长在临界点同样可见。SH36 的短距费用单独不判别质量隙。

**适用限度。** 单份固定宽几何可由 SH5 或 SH17 直接反查。逐尺度方法必须跨过 \(\beta^\gamma\ll s\ll gk\) 的区间，不能把 SH36 外推过去。SH32 给这一段的具体上下试探，SH35 给容许的累计误差。没有证明反向物理估计、普通 S1、排除其它峰支或共同四维正质量隙。

## 10　有限复算

在项目根目录执行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-shell139/check.py
~~~

* 五组加法表与一个额外已知位，核对 32 个掩码、30 次有向非空二分、混合差分和秩尾估计。另以 2187 行非乘积接受表查加权方差，并查 1 至 63 次的端点导数。
* 四态六步正转移圆穷举 4096 条路径。逐对面片验证 SH23，同步验热迹上端、投影差、热浴交乘、半核列、重抽损失及三带条件信息。37 步交乘给比值上端 \(0.542966074\)，投影直接计算得 \(0.536605092\)。在这个有限例子中理想重抽的 SH48 亲和度损失为 \(0.123727000\)。
* 用六条非交换的三边旁路，在 \(SU(2)\) 单根后验上作 3840 点球面积分。核对 SH27 的逐点修正及 SH30 的三个左乘方向，归一分部残量最大约 \(2.4\times10^{-16}\)。用另一离散标量源直接积分条件高斯预测差，对数信息的误差约 \(2.31\times10^{-9}\)。
* 另查非整倍末层、三次方尺度累积、紧圆热比、两种 Maxwell 通量极限、有限热表及 384 条给外场的 Ising 路径。有限复算只核查所列步骤，没有用有限模型替代四维 Wilson 的物理估计。
