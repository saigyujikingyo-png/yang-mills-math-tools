# 第 279 轮　并号后控制空号交叠与原更新的逐列谱界

沿用 [Original M1–M5](Original.md) 的规则一、固定实数 \(w\) 与同一限序。记 \(n=|I|\sim X,\ a=\sum p_i=1/2+o(1),\ L=\log X,\ u=\log L,\ d=e^{-w},\ R=1-e^{-d}\)。输入为该页 M3、非空号均匀性 B277.3、可见压缩逆矩 \(B\le R\)，以及 [Sharp (1)](Sharp.md) 对任意预置单片分类的一致界。沿任一 M1 的共同极限子列，以下结论成立。

## 1　与更新无关的子事件

记 \(b_i=\Pr_T(J(Z_0)=i)\)，\(N=\sum_i1_{B_i}\)，取 \(M=L^{1/4}\)。只保留 \(b_i\le X^{-1/2}/2,\ \mu(B_i)\le M/X\) 的号，把它们的 \(B_i\) 换成 \(E_i=B_i\cap\{N\le M\}\)，其余取 \(E_i=\varnothing\)。则
\[
 \boxed{\quad E_i\subseteq B_i,\qquad \text{M3 对 }E_i\text{ 仍成立},\qquad
 X\sum_{i\ne j}\mu(E_i\cap E_j)^2=O_w(M^3/L)=o(1).\quad}             \tag{1}
\]
M3 前两式由包含关系。按 M3 及 \(\sum b_i\le1\)，删去至多 \(2\sqrt X+O_w(X/M)\) 个号。B277.3 给每号质量 \(O(1/X)\)。对其他号，M3 末式只需另付第二边缘 \(\Pr(N>M)\le EN/M\)，因为第一边的 \(A_i\) 两两不交。

证明交叠式。任取保留号上的匹配 \(\mathcal M\)，把每条边的两个号在同一单片分类中合为一个新号，其他全报空。每个新号的单片质量至多 \(X^{-1/2}\)。若某边 \(ij\) 的两端都达标，真空号中这个新号的占比严格大于 \(2(u+w-m^{-1/2})/L\)。在 Sharp (1) 取
\[
 w'=\min\{u,u+2w-2m^{-1/2}\}=u+O_w(1)
\]
即得
\[
 \Pr\big(\exists\,ij\in\mathcal M:\ E_i\cap E_j\big)\le C_w/L.
\]
这里用的是达到 \(w'=u\) 的一致估计。匹配可由整张概率表预选，未按本次样本选择。设 \(\sigma_{ij}=\mu(E_i\cap E_j)\) 于 \(i\ne j\)，\(\sigma_{ii}=0\)，则
\[
 \sum_{ij\in\mathcal M}\sigma_{ij}\le C_w M/(2L),\qquad
 \sum_j\sigma_{ij}\le M\mu(E_i)\le M^2/X.
\]
依次选当前最大权无向边，删去与其任一端相接的全部边，直至没有正权。每步所有删边的权平方和至多为所选边权乘两行和。所选边构成一个匹配，故有序对平方和乘 \(X\) 至多 \(4M^2\sum_{\mathcal M}\sigma_{ij}\)。证毕。

**直接加权的变体。** 若只求下文的原谱结论，可只删 \(b_i>X^{-1/2}/2\) 的号，不截 \(N\) 或 \(\mu(B_i)\)。记 \(k_i=K1_{A_i}\)，取权
\(\tau_{ij}=\int_{B_i\cap B_j}k_i k_j\,d\mu\) 于保留的异号。行和至多 \(\int k_i=p_i=O(1/X)\)，因为 \(\sum k_i\le1\)。在任意匹配中，逐点有 \(\sum_{\mathcal M} k_i k_j\le1/4\)，合并号同证给 \(\sum_{\mathcal M}\tau_{ij}=O_w(1/L)\)。上面的贪心法给 \(X\sum_{i\ne j}\tau_{ij}^2=O_w(1/L)\)。这只给交叠部分的速率，M3 末式本身允许无指定速率的误差。

## 2　从交叠到 \(H\) 的逐列近似

设 \(v_i=1_{A_i}/\sqrt{p_i},\ k_i=K1_{A_i}\)，记
\[
 t_i=\langle v_i,Kv_i\rangle,\quad
 \ell_i=\|K v_i\|^2,\quad z_i=\mu(E_i)/p_i,\quad
 r_i=\langle 1_{A_i},K1_{E_i}\rangle/p_i.
\]
删去 \(o(n)\) 行后，在余集 \(J_0\) 一致有 \(p_i=(1+o(1))a/n,\ t_i+r_i=1+o(1)\)。对其任一子集 \(J\)，以 \(V=(v_i)_{i\in J},\ C=V^*KV\) 表示压缩。M3 末式和非负对称行和给
\(\|C-\operatorname{diag}(t_i)\|_{\rm op}=o(1)\)，同 Original §4。另有
\[
 \|V^*K^2V-\operatorname{diag}(\ell_i)\|_{\rm HS}=o(\sqrt n).      \tag{2}
\]
证明。令 \(Y=KV,\ \widehat Y_i=1_{A_i\cup E_i}k_i/\sqrt{p_i}\)。逐点 \(0\le k_i\le1\)，由自伴性和 M3 末式，
\[
 \|Y-\widehat Y\|_{\rm HS}^2
 \le \sum_{i\in J}(1-t_i-r_i)=o(n).
\]
又 \(|\widehat Y v|\le Y|v|\)，故两者算子范数均至多一，Gram 矩阵的 HS 差为 \(o(\sqrt n)\)。异号只有 \(E_i\cap E_j\) 能共同贡献，故
\(0\le(\widehat Y^*\widehat Y)_{ij}\le Cn\,\sigma_{ij}\) 于 \(i\ne j\)。由 (1) 得 (2)。直接加权时把 \(\sigma_{ij}\) 换为 \(\tau_{ij}\) 即可。

固定 \(\delta>0\) 为 \(\nu\) 的连续点，取 \(J=J_0\cap\{t_i\ge\delta\}\)。由 \([\delta/2,1]\) 上多项式一致逼近，\(C^{-1/2}=\operatorname{diag}(t_i^{-1/2})+o_\delta(1)\) 为算子范数估计。在 M4 的等距压缩 \(H\) 上有
\[
 \boxed{\quad
 \|H-\operatorname{diag}(\ell_i/t_i)\|_{\rm HS}
 +\|H^{-1}-\operatorname{diag}(t_i/\ell_i)\|_{\rm HS}=o_\delta(\sqrt n).
 \quad}                                                         \tag{3}
\]
第一项由 (2)，第二项用 \(H\succeq C\succeq(\delta/2)I,\ \ell_i\ge t_i^2\) 和逆矩阵之差。这里的逐列误差是均方趋零，可以再删 \(o_\delta(n)\) 个例外列取得每个余列的范数误差一致趋零。没有对全体列主张算子范数趋零。

## 3　原谱逐列比较

在 \(J_0\) 上有 \(\sum z_i/n\le d+o(1)\)。由 \(0\preceq K\preceq I\) 和 \(A_i,E_i\) 两处 Cauchy，
\[
                 t_i^2\le\ell_i\le t_i,\qquad z_i(\ell_i-t_i^2)\ge r_i^2.
\]
沿更细子列取 \((t_i,\ell_i,z_i)\) 的经验联合弱极限 \(\pi\)，可行性由上述一阶矩界。其 \(t\) 边缘是 \(\nu\)，\(Ez\le d\)。PK6 给 \(t>0\) 几乎处处且 \(E x=B\le R\)，其中 \(x=(1-t)/t\)。故
\[
 z(\ell-t^2)\ge(1-t)^2,\quad z\ge x,\quad
 h=\ell/t\ge h_0(x,z)=\frac{1+x^2/z}{1+x},\qquad
 h^{-1}-1\le f(x,z)=\frac{x(z-x)}{z+x^2}.                         \tag{4}
\]
在 \(x=z=0\) 置 \(h_0=1,\ f=0\)。

对每个连续非增 \(\varphi:[0,1]\to[0,\infty)\)，
\[
               \boxed{\quad \int\varphi\,d\rho
                         \le E_\pi\varphi(h)\le E_\pi\varphi(h_0).\quad}   \tag{5}
\]
确实在固定的 \(J\) 上，由 (3) 以对角阵替换 \(H\) 的归一化 \(\varphi\) 迹只付 \(o_\delta(1)\)。对每个单项式可作幂差展开并用 \(\|D\|_1\le\sqrt n\|D\|_{\rm HS}\)，再一致逼近。由 M4 的变分比较，添回缺行并去常数只付 \(\|\varphi\|_\infty(n-|J|+1)/n\)。先取当前子列限，再令 \(\delta\downarrow0\) 即得 (5)。特别地，截断逆矩后单调取限给
\[
                  \int(\lambda^{-1}-1)\,d\rho\le E_\pi f(x,z).       \tag{6}
\]
同一 \(\pi\) 的先乘幂界也可直接写成 \(\liminf n^{-1}\operatorname{Tr}(P_G K^r P_G)\ge E_\pi[t h^{r-1}]\) 于固定实数 \(r\ge2\)，此式沿抽取 \(\pi\) 的子列读。证明只需对各 \(v_i\) 的谱测度按 \(\lambda\) 加权归一并用 Jensen，不需要 (1)。

## 4　只用 \(B,d\) 的显式改进

记 \(s=z-x\)，故 \(Es\le d-B\)。设
\[
 g(v,s)=\frac{vs}{s+v+v^2},\qquad
 G(v,s)=g(\min\{v,\sqrt s\},s),\qquad g(0,0)=0.
\]
\(G\) 在非负象限联合凹且各变量非减。因 \(g_v=s(s-v^2)/(s+v+v^2)^2\)，对 \(v\le\sqrt s\) 只需核对 Hessian，
\[
 g_{ss}=-\frac{2v^2(1+v)}{(s+v+v^2)^3},\qquad
 \det\nabla^2 g=\frac{v^3[(3v+4)s-v^3-v^2]}{(s+v+v^2)^5}.
\]
在内点前者为负，后者在 \(s\ge v^2\) 为正。另一侧 \(G=s/(1+2\sqrt s)\) 的二阶导为 \(-(3+2\sqrt s)/(2\sqrt s(1+2\sqrt s)^3)\)。交界两侧梯度相同，沿任意线段拼合再连续延至坐标轴。由 \(f(x,z)=g(x,s)\le G(x,s)\) 及 Jensen，
\[
 \boxed{\quad
 \int(\lambda^{-1}-1)\,d\rho\le G(B,d-B)=
 \begin{cases}
 B(d-B)/(d+B^2),& B^2\le d-B,\\
 (d-B)/(1+2\sqrt{d-B}),& B^2\ge d-B .
 \end{cases} \quad}                                                 \tag{7}
\]
对 \(0<B\le R<d\) 严格小于 M1 的 \(B-B^2/d\)。第二段比较只需 \((d-B)/B\le\sqrt{d-B}\)。第一段沿 \(B\) 的导数为 \(d(d-2B-B^2)/(d+B^2)^2\)，第二段递减，故不知 \(B\) 时令 \(b=\min\{R,\sqrt{1+d}-1\}\)，得到系数 \(b(d-b)/(d+b^2)\)。在 \(w=0\) 为 \((\sqrt2-1)/2\)。

**按每个阈值单独优化。** 令 \(0<\theta<1,\ y=\theta^{-1}-1,\ A=\{h_0\le\theta\}\)。由 (5) 以连续非增函数从上逼近 \(1_{[0,\theta]}\)，\(\rho([0,\theta])\le\pi(A)\)。在 \(A\) 上 \(y\le x-(1+y)x^2/z\)。置 \(a_* = E[x1_A]\le B\)，用 Cauchy 与 \(E[z1_A]\le d-B+a_*\) 可得
\[
 y\,\rho([0,\theta])\le
 a_*-\frac{(1+y)a_*^2}{d-B+a_*}
 \le b_\theta-\frac{(1+y)b_\theta^2}{d},\qquad
 b_\theta=\min\{B,d/[2(1+y)]\}.                                    \tag{8}
\]
第一上端可在 \(a_*=\min\{B,(d-B)(\sqrt{(1+y)/y}-1)\}\) 取最大。若不知 \(B\)，第二上端中的 \(B\) 可换为 \(R\)。于是
\[
 \boxed{\quad
 \liminf X^{-1}\operatorname{rank}1_{(\theta,1]}(K|_{1^\perp})
 \ \ge\ 1-\frac{b_\theta-(1+y)b_\theta^2/d}{y},
 \qquad b_\theta=\min\{R,d\theta/2\}.\quad}                         \tag{9}
\]
沿任意子列再抽取共同弱极限并对开集取下极限即可。固定阈值时减项严格小于 M2 的减项，必要时还可用秩非负。在 \(w=0\) 得 \(1-\theta^2/[4(1-\theta)]\)，特别 \(\theta=1/2\) 时为 \(7/8\)。

## 5　M3 作为抽象条件时的反例

取 \(w=0,\ X=n\) 偶数。令 \(A_i\) 为 \(n\) 个各质量 \(1/(2n)\) 的原子。每一对 \(2j-1,2j\) 共用一个同质量的空号原子 \(D_j=B_{2j-1}=B_{2j}\)，剩余 \(1/4\) 质量为独立固定空号。对每个三原子块依次取 \(A_{2j-1},A_{2j},D_j\)，更新矩阵为
\[
 \begin{pmatrix}2/3&0&1/3\\0&2/3&1/3\\1/3&1/3&1/3\end{pmatrix}.
\]
这是自伴 Markov 正收缩，特征值为 \(1,2/3,0\)。M3 三个左端依次是 \(1/4,1/2,0\)，且 \(B=1/2<R\)。任何仍满足 M3 末式的子事件都至多丢弃 \(o(n)\) 个号，因为每个号贡献的流是 \(1/(6n)\)。故 \(X\sum_{i\ne j}\mu(E_i\cap E_j)^2\to1/4\)。即使把空号原子细分，保留原转移按条件律均匀落入该块，M3 末式也迫使丢失总质量 \(o(1)\)，结论不变。逐列有 \(t_i=2/3,\ \ell_i=5/9,\ h_i=5/6\)。原核去常数后前 \(n\) 根的逆矩是 \(1/4\)，大于 (7) 会给出的 \(1/5\)。

本例只说明 M3 和更新正性不够。全部配对一并合号时，双达标概率为 \(1/4\)，直接违反 Sharp 的并号界。故该例没有实现 #277 所需的峰圆正半群。满足 (1) 所用全部输入的一般正半群及条件 Wilson 分支都服从上述结论。本页未给 Wilson 的独立动力学输入、真实堆积判定或界的最优性。

## 6　有限复算

在项目根运行 `python3 -I -B math_tools/handoffs/2026-12-15/physical-turnclock279/check_clash.py`。脚本仅用标准库的有理数算术。已复核 2340 组匹配贪心界、5460 个抽象三原子块族的保留子集、12100 组凹上界支撑面和 1400 组阈值预算。有限复算只覆盖这些代数步骤。
