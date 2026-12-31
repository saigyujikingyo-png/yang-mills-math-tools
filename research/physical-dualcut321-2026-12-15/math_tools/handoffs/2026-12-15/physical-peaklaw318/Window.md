# 任意大长边上的中心窗与真实零动量

2026-12-31。核对 [Z1](Central.md) 及其在 [#318 (23)](Energy.md) 的用途。沿 [#277 A277.2、9](../physical-peakrelay277/README.md) 的同一普通实表、整重数、共同实际四体积减法及真平移。固定充分大的 \(m\) 后取晚层，以所选立方边为单位。记
\[
 Z(S,x)=\sum_i e^{x\mu_i(S)}=\sum_j e^{S\lambda_j(x)},\qquad
 A(x)=\max_j\lambda_j(x),\qquad a=A(1)\ge a_0=1/(2m).
\]
长空间边为 \(S\)，其余两条空间边为一。\(P_i=(k_i,\ell_{1i},\ell_{2i})\) 是真实三维整数。固定 \(r>0\)，记
\[
 E(S)=e^{aS}/\sqrt S,\quad C_S=\{i:|\mu_i(S)|\le r\},\quad
 I_S=C_S\cap\{P_i=0\}.
\]
以下各式对充分晚的层和充分大的实 \(S\) 同时成立。无需 \(S\) 接近 \(T\)，也无需 \(h e^{-aS}\) 有界。

\[
 \boxed{\quad \#(C_S\setminus I_S)\le C_{m,r} E(S),\qquad
   \left|\sum_{i\in I_S}e^{z\mu_i(S)}-h\right|
                  \le C_{m,r,M}E(S)\quad(|z|\le M).\quad}         \tag{1}
\]
第二式允许复 \(z\)。特别可取 \(z=0\) 作计数。可把 \(P_i=0\) 换成 \(k_i=0\)。这里 \(h\) 全程保留原值，无需取整。Z1 的证明核对与补充见[附页](CenterAudit.md)。

## 一　同一角色内退一步

令 \(n_S=\#(C_S\setminus I_S)\)。取 [#308 Transfer (5)–(6)](../physical-rootmarks308/Transfer.md) 的普通矩形，\(g=b=c=1\)，半平面起点取一，故 \(L\) 可固定且与层、长度、群阶均无关。对 \(S\ge4\) 比较 \(S,S-1\)，在每个模 \(Q\) 的三维角色内按序号计重。记 \(U=LS-\mu\)，\(U'=L(S-1)-\mu'\)。有
\[
 0\le U,\qquad \rho^{-1}U\le U'\le\rho U,\qquad
 \rho=\frac{S-1}{S-2}.
\]
从 \(|\mu|\le r\) 出发，
\[
 |\mu'-\mu|\le L+\frac{LS+r}{S-2}\le 3L+r/2 .
\]
故取 \(r'=2r+3L+1\) 即得固定目标窗。每层每只源窗根数有限，因为正时迹有限。取 \(Q\) 大于源窗全部标记的最大绝对坐标，非零源标记都有非平凡角色，目标标记必非零。只证 \(k\ne0\) 时只要求第一个余类非零。若要真整数逐个相同，再取 \(Q\) 大于两窗全部标记差的最大绝对坐标即可。

相应角色的序号给单射，碰撞按重数保留。记 \(N_u(b)=\#\{i:|\mu_i(u)|\le b\}\)。目标在 \(r\) 窗外的部分至多是全标记的环带，故由同层、同长、同一 \(h\) 的 Z1 得
\[
 n_S\le n_{S-1}+N_{S-1}(r')-N_{S-1}(r)
     \le n_{S-1}+ C E(S-1).                                      \tag{2}
\]
下一步只对固定 \(r\) 窗重用此式，窗宽不累加。各有限物理前缀中只有有限步，分母可先共同取倍数，相容整步加细后按原史扩盒。实端点用 Transfer §2 的角色行连续化与 [#87 READOUT](../../2026-12-13/physical-shift87/READOUT.md) 的普通谱标记。模数可在同表固定一层后选择，所用 \(L\) 只来自总行。没有要求跨层的统一整数上限或本征函数对应。

## 二　收尾的两种做法

直接取固定 \(S_0\ge4\) 超过 Z1 在 \(r,r'\) 的共同起点。迭代到 \(s=S-\lfloor S-S_0\rfloor\in[S_0,S_0+1)\)。这个正紧盒上 A277.2 已给
\[
 n_s\le e^r\sum_{P_i\ne0}e^{\mu_i(s)}=O_{m,r}(1).
\]
因 \(a\ge a_0>0\)，在 \(j\le S/2\) 上 \(E(S-j)/E(S)\le\sqrt{2}e^{-a_0j}\)，其余项之和除以 \(E(S)\) 至多 \(C\sqrt S e^{-a_0S/2}\)。故 (2) 给出 (1) 第一式。

也可只迭代到 \(s=S-\lfloor S/2\rfloor\)。此处用 [#313 Odd O1](../physical-plateau313/Odd.md)，取 \(x=c=1,\ l=\lceil s\rceil,\ p=2l+1,\ d=1/(2l)\)。对三轴取并得
\[
 n_s\le C_r p^4[Z(s,1)-2Z(s,1+d)+Z(s,1+2d)]
         \le C_{m,r}(1+s)^4 e^{as}.
\]
三项同减 \(h\)。末步由 \(A(1+jd)=a+O(1/s)\) 和 [#302 C6](../physical-peakturn302/Cone.md) 的积分证明，保留 \(\lambda\ge A/2\) 的有界多份头根，余项至多 \(C_m(1+s)^2e^{sA/2}\)。这个收尾除以 \(E(S)\) 指数小。O1 仅在这条备选证明中使用。

## 三　热偏置与正测度

[附页](CenterAudit.md) 的式 (5) 给 (1) 第二式在整个 \(C_S\) 上的版本。删去其中 \(P_i\ne0\) 的根只花 \(e^{Mr}n_S\)。还得到
\[
 |Z(S,1)-h|+\sum_{P_i\ne0} e^{\mu_i(S)}
       +\sum_{i\notin I_S} e^{\mu_i(S)}\le C_m' e^{aS} .          \tag{3}
\]
常数允许依赖 \(r\)。第一项用上面的头根估计，余下用 (1) 和正性。

令 \(Y/T\in[\tau_0,M_0]\Subset(0,\infty)\)，\(R_i=2\pi k_i/(Y\sqrt T)\)，\(V_i=\mu_i(Y)/T\)。删去 \(I_Y\) 后有真实正测度
\[
 \nu_{n,Y}=e^{-aY}\sum_{i\notin I_Y} e^{\mu_i(Y)}\delta_{(R_i,V_i)} .
\]
由 (1) 对一切实 \(u\) 和有界复 \(w\) 一致地有
\[
 e^{-aY}\left[\sum_i e^{\mu_i(Y)}e^{iuR_i+wV_i}-h\right]
      =\int e^{iuR+wV}\,d\nu_{n,Y}+O_{m,r,w}(Y^{-1/2}).            \tag{4}
\]
若对全谱作 \(R\) 截断且保留零点，(4) 的两端同时截断也成立。实热偏置给 \(\int e^{W|V|}\,d\nu_{n,Y}=O_{m,r,W,M_0}(1)\)，因 \(Y[A(1\pm W/T)-a]=O_{W,M_0}(1)\)。中心窗在 \(V\) 的任意固定阶导数也可由 (1) 的复盘上端支付。涉及正次 \(R\) 的矩在 \(I_Y\) 上恒为零。

当 \(0<\tau<1\) 时，\(h e^{-aY}\) 可能指数大。这里确立的是所列测试的相消及对应正测度，不能把减去一个点质量的带符号测度当作总变差有界的测度。式 (4) 本身也不给动量紧性、复角增长率、实轴逐点非负或完整的 #318 联合极限延拓。

## 四　有限复算

在项目根运行 `python3 -IB math_tools/handoffs/2026-12-15/physical-peaklaw318/windowcheck.py`。脚本用有理数检查 16,896 组迁移区间端点、3,096 组含大平台的环带计数、387 组调和上界，并检查本目录文稿的本地引用。原 Z1 的有限频率测试另见 `python3 -IB math_tools/handoffs/2026-12-15/physical-peaklaw318/centralcheck.py`。这些单项复算不验证同史谱输入、无限根极限或解析延拓。
