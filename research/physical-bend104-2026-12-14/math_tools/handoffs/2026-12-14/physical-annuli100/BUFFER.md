# 缓冲带不动时，允许任意固定正物理厚度的内部改动

这是对 [SEWING (53)](../physical-holonomy99/SEWING.md) 与
[TAIL (59)](../physical-holonomy99/TAIL.md) 的扩展。
不在任意改动以后的整图上假设协变拉普拉斯有 \(c/\beta\) 下端。
改动区可任意宽，里面的链接甚至可以全部变平。
只有隔开不同改动的带需要真原作用下的探针。

## 1　几何和结论

取紧连通单群，\(D=\dim G\)，四维有限 Wilson 周期格，允许有限份副本。
固定一批不相交的活动顶点集 \(A_1,\ldots,A_m\)，余下顶点为 \(S\)。
没有 \(A_i\) 到 \(A_j\) 的边，\(i\ne j\)。
一套内容 \(u_i\) 任改 \(A_i\) 内部链接和由 \(A_i\) 到 \(S\) 的链接，
包括整层重接和重编号。要求每个版本满足下列条件。

* 各 \(A_i\) 的接触点在固定的 \(C_i\subset S\) 内，各 \(x\in S\)
  的外接边数固定，\(S\) 内部不改。度数有固定上界，所有活动分支都能走到
  \(S\) 或规变钉点。允许在不同活动区按不同规则选择内容。
* 记 \(d_{ij}\) 为 \(C_i,C_j\) 在 \(S\) 内的图距离。
  可为无穷。取 \(\ell=\lceil\sqrt\beta\rceil\)，把 \(S\) 分割成各边在
  \([\ell,2\ell]\) 的坐标长方盒，内部近邻完整，边上用原场。
  每盒向内删固定宽度后有足够的私边探针。对物理正宽的整层时间带，
  可先把各条带固定加厚的边缘归入相邻活动区。
* 概率按未改的真 Wilson 原律。可乘任意只读活动区及固定边层的非负可积权，
  条件于这些链接也可，只要求盒中探针私边的原条件律保留。
  选 \(u_i\) 以后不再要求其满足任何条件分布。
  场依赖的任意选择也在下述逐场统一上包内。对四格交叉，
  同一 \(u_i\) 在两种远处布局下须相同。

令 \(H=d_U^*d_U\)，\(h=\sqrt{\det H}\)，
\(d_U F(e)=\operatorname{Ad}U_e F_y-F_x\)。
可取整图，也可把固定顶点的规变参数设零，后者在未钉顶点上取行列式。
下文凡在 \(S\) 内有钉点均用零延拓。空块行列式为一。
存在 \(c,C,M>0\) 及只读 \(S\) 的 \(B\ge0\)，使每个固定 \(p\ge1\)
在 \(\beta\) 足够大时有
\[
              E e^{pB}\le \exp(C_p |S|e^{-c_p\beta^2}) .                 \tag{1}
\]
记 \(\rho_{ij}=C e^{-c d_{ij}/\ell}\)，
\(n_i=D|C_i|\)。若 \(\max_i\sum_{j\ne i}\rho_{ij}\le1/2\)，
存在只读同一缓冲场的 \(b_0(S)\) 和只另读第 \(i\) 份内容的 \(b_i(S,u_i)\)，
使得在同一原场上同时有
\[
 \boxed{\quad
 0\le b_0+\sum_i b_i-\log h(u_1,\ldots,u_m)
       \le B+\sum_{i<j}\min(n_i,n_j)\rho_{ij}^{\,2}=:B+T .\quad}          \tag{2}
\]
这里允许每个 \(b_i\) 读整份 \(S\)。未声称它只读固定步数。
\(b_0\) 在本页是实数函数，和后文数连通分支的记号区分。
对任意两组选择各取两个版本，其余不变，记
\(\Delta f=f_{11}+f_{00}-f_{10}-f_{01}\)。在只有两组活动区域时，
\[
 \boxed{\quad E\sup_{\text{四格内容}} e^{p|\Delta\log h|}
   \le \exp\!\big(2pT+C_p |S|e^{-c_p\beta^2}\big).\quad}                \tag{3}
\]
对一般 \(m\) 在 (2) 的假设下也有同式。上确界可直接用右侧的随机上包理解。
若两组 \(C_i\) 相距固定正物理量，在十月对数裸轨道上先固定物理形状细化，
总顶点数 \(V=e^{O(\beta)}\)，(3) 右端减一小于任意格距幂。
结论包括活动区本身有固定正物理厚度的情况。对 \(m\) 增长，
(1) 不重复支付 \(m\) 倍坏盒费用。

## 2　仅补缓冲带的少量低根

对每只小盒 \(J\subset S\)，取
[COLOR (G69)–(G70)](../../2026-12-13/physical-gauge93/COLOR.md)
的带柄面探针 \(s_x\in[0,1]\)。只取完全在盒内部且避开外权的探针，
未用点置零。对大 \(\beta\)，未用点不到四分之一。
闭路望远镜后，可用同一个常数 \(c_1>0\) 使
\[
 H\succeq\bigoplus_{J\subset S} A_J,\qquad
 A_J=c_1(H^{\rm Neu}_{U,J}+\operatorname{diag}(s_x^2)).
\]
右边在活动区为零。这个比较只用了每只盒内的原边能量。
令 \(m_J\) 是 \(\sqrt\beta s_x\) 的下中位数，
\(\theta_J=\min(1,m_J/u)\)，其中 \(u\) 为足够小的固定正数。
由标量模长 Poincaré 和至少半数点的下端，
\(\lambda_{\min}(A_J)\ge a_*\theta_J^2,\ a_*=c_0/\beta\)。
Neumann 自由热迹在时间 \(c_1\beta\) 有常数上端，
逐轴特征值为 \(2-2\cos(\pi k/L)\)。游走支配给
\(\#\{\lambda(A_J)<a_*\}\le M\)。这两步也可逐式见
[TAIL 第 1 节](../physical-holonomy99/TAIL.md)。

定义在全盒空间上的正算子
\[
  R_J=(a_* I-A_J)_+,\qquad R=\bigoplus_J R_J,\qquad
  \widehat H=H+R,\qquad B=M\sum_J\log(1/\theta_J) .
\]
再将 \(R\) 压缩到未钉方向。补项只在 \(S\) 内，
\(\|R_J\|\le a_*\)，每块传播距离至多 \(8\ell\)。
\(\widehat H\succeq a_* I_S\)，同时仍支配全部原边能量。
对 \(\theta_J>0\) 的场，由活动分支接触条件，\(H\) 也正定。
令 \(E_S\) 把未钉向量限制到 \(S\)，在钉点补零。
由二次型对偶
\(E_S H^{-1}E_S^*\preceq(\bigoplus_J A_J)^{-1}\)。
这一步可把 \(\sup_v(2\langle f,E_Sv\rangle-\langle v,Hv\rangle)\)
放宽为在不受限的整份 \(S\) 向量上取上确界。
用行列式引理及特征根比较，
\[
 0\le \log\sqrt{\det\widehat H}-\log h
 \le\tfrac12\sum_J\sum_{\lambda(A_J)<a_*}\log(a_*/\lambda(A_J))\le B .    \tag{4}
\]
不要求 \(H\) 有与 \(S\) 同量级的全图下端。

共同原律的尾部理由如下。
任给若干指定盒及 \(t_J\ge1\)，若各有 \(\theta_J<t_J^{-1}\)，
则每盒内有正比例的可用点小于 \(u/(\sqrt\beta t_J)\)。
抽出每盒 \(c|J|\) 个彼此分离且跨盒仍分离的点。
对固定选择的私边条件概率按 (G69) 取乘积，再求和所有选择，
取 \(u\) 足够小，得到
\[
 \Pr(\forall J\text{ 指定},\ \theta_J<1/t_J)
       \le\prod_J e^{-c|J|} t_J^{-c|J|}.
\]
由此所有 \(\theta_J>0\) 几乎处处。
将 \(\prod_J [1+(\theta_J^{-pM}-1)]\) 按子集展开，
每个括号用
\(\int_1^\infty pM t^{pM-1}\mathbf1_{\theta_J<1/t}\,dt\)。
\(|J|\ge\ell^4\ge\beta^2\)，积分后每盒只付 \(e^{-c'|J|}\)，得 (1)。
该费用对所有激活内容共用。

## 3　用能量最小延拓归一化，避免活动区的最低根

记 \(L=\widehat H_{SS}\) 为限制在未钉点的主块。
因对每个 \(x\in S\) 外接边数不变，\(L\) 与各选择 \(u_i\) 无关。
消去 \(L\) 后的 Schur 补记 \(K\)，有
\[
  K_{ii}=\widehat H_{ii}-H_{iS}L^{-1}H_{Si},\qquad
  K_{ij}=-H_{iS}L^{-1}H_{Sj}.
\]
其中 \(K_{ii}\) 只读 \(S,u_i\)。
对 \(a\) 支于 \(A_i\)，取 \(z\) 在 \(A_i\) 等于 \(a\)，在其余活动区为零，
在 \(S\) 上取使 \(E(z)=\langle z,\widehat H z\rangle\) 最小的值。
对 \(b\) 支于 \(A_j\) 同样取 \(w\)。于是
\[
 E(z)=\langle a,K_{ii}a\rangle,\quad E(w)=\langle b,K_{jj}b\rangle,\quad
 \langle z,\widehat H w\rangle=\langle a,K_{ij}b\rangle .
\]
我们证明
\[
 \|K_{ii}^{-1/2}K_{ij}K_{jj}^{-1/2}\|\le C e^{-c d_{ij}/\ell}.           \tag{5}
\]
若 \(d_{ij}=\infty\)，两接触集合分属不同的 \(S\) 分支，\(L^{-1}\) 的对应块为零。
小于 \(\ell\) 的距离由正定性。以下取 \(d=d_{ij}\ge\ell\) 有限。

在 \(S\) 上取 \(f(x)=\min(d,\operatorname{dist}_S(x,C_i))\)，
在 \(A_i\) 取零，在 \(A_j\) 取 \(d\)，其它活动区随意。
令 \(\phi=e^{\epsilon f/\ell}\)，\(\psi=e^{\epsilon(d-f)/\ell}\)。
因 \((\widehat H z)|_S=0\)，
\(\langle\phi^2 z,\widehat H z\rangle=E(z)\)。
右边和 \(E(\phi z)\) 的差在原边上由下式控制
\[
   \sum_{xy}|\phi_x-\phi_y|^2\,|z_x|\,|z_y|
                 \le C\epsilon^2\ell^{-2}\|\phi z\|_S^2 .
\]
接触 \(A_i\) 的边两端权相同，其余接触边有一个零向量。
补项的差是双交换子 \([\phi,[\phi,R_J]]\) 的二次型乘 \(\pm1/2\)。
每只盒先从 \(\phi\) 减去该盒最小值，其余算子范数至多
\(C\epsilon\min_J\phi\)，故差的模至多
\(C\epsilon^2 a_* \|\phi z\|_J^2\)。
取足够小的固定 \(\epsilon>0\)，用
\(E(\phi z)\ge a_*\|\phi z\|_S^2\) 吸收。得
\[
 E(\phi z)\le2E(z),\qquad
 \|\phi z\|_S\le C\ell\sqrt{E(z)},\qquad
 \|\phi_{\rm tail} d_U z\|_{S\text{ 内边}}\le C\sqrt{E(z)} .             \tag{6}
\]
末式用一次乘积差分。对 \(\psi,w\) 相同。

令 \(\chi=f/d\)。因为 \(\chi z,(1-\chi)w\) 只支在 \(S\)，
\[
 \langle z,\widehat H w\rangle
           =\langle z,[\widehat H,\chi]w\rangle .
\]
对原边用乘积差分，余下
\(\sum_{xy}(\chi_y-\chi_x)
(\langle d_U z,T_{xy}w_y\rangle-\langle T_{xy}z_y,d_U w\rangle)\)。
接触边或权差为零或两份延拓在活动端均为零。
由 \(|\nabla\chi|\le1/d\)、相邻点权比有界及 \(\phi\psi=e^{\epsilon d/\ell}\)，
(6) 给上端 \(C(\ell/d)e^{-\epsilon d/\ell}\sqrt{E(z)E(w)}\)。
在每盒上 \(\|[R_J,\chi]\|\le2a_*\)，两份权的盒内最大最小比有界，
故所有补项相加也至多 \(C e^{-\epsilon d/\ell}\sqrt{E(z)E(w)}\)。
这就得到 (5)。特别地，活动区内体积和条件数均未乘到 (5) 上。

## 4　合并行列式

令 \(K_0=\bigoplus_i K_{ii}\)，
\(Z=K_0^{-1/2}K K_0^{-1/2}-I\)。矩阵 \(Z\) 对角块为零，
非对角块秩至多 \(\min(n_i,n_j)\)，由 (5) 及块 Schur 估计
\(\|Z\|\le\max_i\sum_{j\ne i}\rho_{ij}\le1/2\)。
在 \(|x|\le1/2\) 有 \(0\le x-\log(1+x)\le x^2\)，所以
\[
      0\le -\tfrac12\log\det(I+Z)
         \le \tfrac12\operatorname{Tr} Z^2
         \le\sum_{i<j}\min(n_i,n_j)\rho_{ij}^2 .
\]
取 \(b_0=\tfrac12\log\det L,\ b_i=\tfrac12\log\det K_{ii}\)，
合并 (4) 得 (2)。四格交叉抵消所有单项，
两正两负各有 \(2(B+T)\) 上端，按 (1) 即得 (3)。

这一结论没有比较两张**独立**缓冲场上的单区费用。
即使两区的单项都只读同一份 \(S\)，对 \(S\) 再取积分也会产生相关。
[票据](TICKETS.md) 给出保留该相关的一种正积分。

