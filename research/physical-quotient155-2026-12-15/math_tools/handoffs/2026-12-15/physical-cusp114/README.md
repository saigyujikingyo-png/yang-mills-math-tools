# 第 114 轮　零二次系数时的双长轴谱、单长轴能量下界和低能来源

使用[第 113 轮 M1–M6](../physical-modular113/POSITIVE.md)、[R4–R6 和 §2.3](../physical-rigid113/README.md) 及 [P4、P6–P8](../physical-pack113/README.md)。先在同一原历史、全 Gauss 谱和共同四体积减法下取满足 \(X_nJ_n=O(1),\ b_n\to0\) 的剩余聚点 \(G\)，固定旁观长度 \(Y,Z>0\)，再取双长轴同面积方形差极限 \(F\)。记
\[
 D=8\omega_0(Y,Z)\{0\},\qquad c(s)=H(s/2),\qquad h(s)=c'(s).
\]
\(D\) 来源于长轴质量平方测度，与原迹二阶谱的零能原子 \(2A_G\) 分开。

**结论。** 在上述实表接口下有
\[
 \boxed{\quad D=0\quad\Longrightarrow\quad
  h(+\infty)<\infty,\qquad F\equiv0,\quad \lambda=0,\quad
  \{(m,i):m\ne0,\ W_{mi}^{\infty}<\infty\}=\varnothing .\quad}   \tag{C1}
\]
事实上 \(h\equiv0\)。[O2–O3](../physical-orderaudit112/README.md) 给出反方向。故有限的非零纵标记根只要留下一根，就有 \(D>0\)，每个非零纵整数的零旁观行都留下无穷多根。\(D\) 对固定表与两根旁观边无关，见 [R19–R22](../physical-rigid113/README.md)。

本稿处理 \(h(+\infty)=+\infty\) 的可能性。核心是用**两种实温度的一次矩之差**给整数谱的平方和下端，再用倒数变换证明同一平方和比这一下端小。零纵行不要求整数性、离散性或固定空间的一阶可和性。有限斜率一支采用主控提出的边界 Fourier 平均，§5 补齐细节。未证明实际运行的费用条件，未排除 \(D>0\)，也未给出正质量间隙。

**有限纵长的新结论。** 对同一张 \(D=0\) 的表，§§7–11 进一步证明

* 固定旁观长度 \(Y,Z\)，纵长 \(x>0\) 与非零纵整数可同时任取。所有这些根具有共同的严格正能量下端。若非空，最低能量在 \(x\to\infty\) 时有有限正极限 \(\gamma\)，扣除纵动量平方的最低质量平方趋于 \(\gamma^2\)。长轴质量平方测度满足 \(\omega([0,\gamma^2))=0\)。见 C15、C25、C28、C31。
* 零行每个固定正根的能量下极限也至少为 \(\gamma\)。允许从越来越低的有序编号补入新根，固定尺度窗 \(a\le xE_i(x)\le b\) 只能来自 \(x=1\) 处 \([a/x^2,O_{a,b}(x^{-2}\log^2x)]\) 内的全零标记根。见 C22–C24、C27。
* §12 将这些结论接入同轮 V10，消去四分之一次幂系数 \(\kappa_Z\)。若全部聚点均有 \(D=0\)，则 C34–C35 对非零标记给出 \(c_*/S_2\) 的下端，其中 \(S_2\) 是第二长空间边。C36 给原物理层先固定形状的计数检验。
* §13 另证存在 \(\delta>0\) 使 \(B_G(t,Z)-t^2C_G(Z)=O(t^{-7/2-\delta})\)，并给出整族一致版本。§14 在整族条件下以 \(\beta=1/4+\delta/2<1/2\) 同时控制 \(|h|\le H\) 的质量平方窗，得到 \(O(Ha^\beta)\) 的 C46–C47。窗宽 \(a\downarrow0\) 时可取 \(H\le c_I a^{-1/2}\)。

§§7–12 可从[同轮 B8](../physical-boundary114/DICHOTOMY.md) 直接起步，独立于下文 §§1–5 对零二次系数的另一份证明。这里不使用 \(D>0\) 的排除论证。§§12–14 对[两方向比较稿](../physical-cone114/README.md) 只用其 §§1–5。该稿的 V16–V20 提供固定表的独立推法，依赖关系没有回环。

## 1　把未知尖点增长与实轴正和对齐

下文假定 \(D=0\)。由 M2，对 \(\Re z\ge0\) 有
\[
 h'(s)=\tfrac14\int e^{-sE/2}\,d\lambda(E)\quad(s>0),\qquad
 h(1+z)-h(1)=\int e^{-E/2}\frac{1-e^{-zE/2}}{2E}\,d\lambda(E).
\]
定义 \(g(x)=1+h(1+x)-h(1)\)，\(x\ge0\)。于是
\[
 \begin{gathered}
 g(0)=1,\qquad g\text{ 非减且凹},\qquad g(x)=o(x),\\
 |h(1+z)-h(1)|\le4[g(|z|)-1],\qquad
 h(+\infty)<\infty\iff\int_{(0,1]}E^{-1}\,d\lambda(E)<\infty .
 \end{gathered}                                                     \tag{C2}
\]
确实 \(h'(s)\to0\) 由 \(\lambda\) 在零点无原子与热支配得到。复数界用 \(|1-e^{-w}|\le\min(2,|w|)\le4(1-e^{-|w|})\) 于 \(\Re w\ge0\)。最后一式用单调收敛。

只取已留下的 \(m>0\) 根，每份整数重数逐一列出。令
\[
 P_m=2\pi m,\qquad V=(W_{mi}^\infty-P_m)/2,\qquad U=P_m+V .
\]
对 \(B>0,\ \Re T>0\) 定义
\[
 A_B(T)=\sum V e^{-BV-TU},\qquad C_B(T)=\sum U e^{-BU-TV}.
\]
由 \(U\ge W_{mi}^\infty/2\) 和 R4，\(C_B\) 在闭右半平面绝对一致收敛。由 M6 对第二个变量求导，得到 P4 的零角情形
\[
 A_B(T)+B^{-2}A_{1/B}(1/T)
   =h(T+B)-C_B(T)+B^{-2}\{h(1/T+1/B)-C_{1/B}(1/T)\}.              \tag{C3}
\]
令 \(A=A_1\)，在 \(B=1\) 时将右边记为 \(L(T)\)。有
\[
 \boxed{\begin{split}
   A_B(1/X)&=B^{-2}g(X)+O_B(1) &&(X\ge1),\\
   |L(T)|&\le C g(1/|T|) &&(0<|T|\le2,\ \Re T>0).
 \end{split}}                                                      \tag{C4}
\]
第一式用 \(A_{1/B}(X)\le A_{1/B}(1)\) 和
\(|h(X+1/B)-h(X+1)|\le |1/B-1|h'(1)\)。第二式由 C2 及 \(g(0)=1\) 得到。下文不需要假设 \(g\) 有幂次渐近或倍增比的极限。

## 2　整数重数迫使平方和至少与尖点导数同阶

反设 \(g(X)\to\infty\)。置
\[
 a_j=V_j e^{-V_j},\qquad
 r_k=\sum_{k\le U_j<k+1}a_j,\qquad
 Q(X)=\sum_{k\ge0}e^{-2k/X}r_k^2 .
\]
由 R4 得 \(r_k=O((1+k)^2)\)，且 \(U_j\ge2\pi\)。特别地 \(Q(X)/X^\alpha\) 对任意固定 \(\alpha>0\) 在每个 \((0,M]\) 有界。由于每项重数为正整数，分箱平方至少保留每个副本自身的平方。又 \(V\ge1-e^{-V}\)，故
\[
 \begin{split}
 Q(X)&\ge\sum_j e^{-2U_j/X}V_j^2 e^{-2V_j}\\
     &\ge A_2(2/X)-A_3(2/X)\\
     &=\tfrac5{36}g(X/2)+O(1)\ \ge\ \tfrac5{72}g(X)-O(1).
 \end{split}                                                       \tag{C5}
\]
最后一步用凹性。C5 无需先把 \(V\) 截到某个正宽窗，允许 \(V=0\) 或 \(V\) 任意小。若把一个单位副本换成权 \(0<w<1\) 的单点，平方给的是 \(w^2\)，这一步就失去了统一下端。

## 3　倒数变换将增长率降到任意小正幂

写 \(T=X^{-1}+i\theta\)。对固定 \(H_0\ge1\) 有
\[
 \int_{|\theta|\le1/H_0}|L(T)|^2\,d\theta=o(g(X)).                 \tag{C6}
\]
事实上给定 \(\epsilon>0\)，取 \(g(x)\le C_\epsilon+\epsilon x\)。由于 \(1/|T|\le\min(X,1/|\theta|)\)，C4 给出左侧至多
\[
 O_\epsilon(1)+C\int_0^1\min\{g(X),\epsilon/\theta\}^2d\theta
       \le O_\epsilon(1)+2C\epsilon g(X).
\]
先送 \(X\to\infty\) 再送 \(\epsilon\downarrow0\)。这正是 \(D=0\) 使主项从平方和估计中消失的地方。

沿用 P6、P8 的常数，令 \(K=200000\)，\(\delta_j=2^{-j}/H_0\)。则
\[
 \begin{split}
 Q(X)&\le16H_0\int_{|\theta|\le1/H_0}|A(T)|^2d\theta,\\
 \int_{\delta/2\le|\theta|\le\delta,\ |\theta|\ge2/X}
       |A(1/T)|^2d\theta&\le K\delta\,Q(4X\delta^2)
                   \qquad(0<\delta\le1).
 \end{split}                                                       \tag{C7}
\]
为说明两处尺度，第一式用三角核 \((1-H_0|\theta|)_+\)，频差在一以内时核变换至少 \(1/(2H_0)\)，其余配对仍非负。第二式写 \(1/T=s+iy,\ s_0=1/(2X\delta^2)\)，则
\(s_0\le s\le8s_0,\ |y|\le2/\delta,\ |d\theta/dy|\le(25/12)\delta^2\)，每一侧单调。按 P7 在长度 \(\ell\) 的 \(y\) 段积分，用
\[
 |A(s+iy)|^2\le2|A(s_0+iy)|^2+
    14s_0\int_{s_0}^{8s_0}|A'(u+iy)|^2du,\qquad
 U e^{-uU}\le(2/s_0)e^{-s_0U/2}
\]
得上端 \(394\cdot38(1+\ell)Q(2/s_0)\)。两侧各取 \(\ell\le2/\delta\) 即得。小段 \(|\theta|\le2/X\) 有 \(\Re(1/T)\ge X/5\)，故倒数项指数小。

将 \(A(T)=L(T)-A(1/T)\) 代入，C5–C7 给出对每个固定 \(H_0\) 的递推
\[
 Q(X)\le o_{H_0}(Q(X))
           +32K H_0\sum_{j\ge0}\delta_j Q(4X\delta_j^2).            \tag{C8}
\]
此处 \(o_{H_0}(Q(X))\) 表示先固定 \(H_0\) 后令 \(X\to\infty\)。现在任给 \(\alpha>0\)，先取足够大的 \(H_0>2\) 使
\[
 32K H_0\sum_{j\ge0}\delta_j(4\delta_j^2)^\alpha
   =\frac{32K\,4^\alpha H_0^{-2\alpha}}{1-2^{-1-2\alpha}}<1/4 .
\]
例如 \(\alpha=1/4,\ H_0=2^{56}\) 即可。再取 \(X_0\) 使 C8 首项至多 \(Q(X)/2\)。对任意 \(M\ge X_0\)，记 \(S_M=\sup_{0<X\le M}Q(X)/X^\alpha<\infty\)。在 \(X_0\le X\le M\)，右边子尺度均小于 \(X\)，故 \(Q(X)/X^\alpha\le S_M/2\)。于是 \(S_M\le S_{X_0}\)，送 \(M\to\infty\) 并用 C5，得
\[
 \boxed{\quad Q(X)+g(X)=O_\alpha(X^\alpha)\qquad
                          (X\ge1,\ \alpha>0).\quad}                \tag{C9}
\]
C9 仍允许对数或更慢的发散。不能直接把 \(\alpha\) 取零。

## 4　倒数相位的曲率排除任意慢的发散

由 C4、C9，
\[
 \sum_{U_j\le R}a_j\le e A(1/R)=O(R^{1/4})\quad(R\ge1),
 \qquad \sum_j a_j U_j^{-1/2}<\infty .                            \tag{C10}
\]
第二式按二进段相加。下面证明 \(r_k\to0\)。

取 \(\rho(\theta)=(1-|\theta|)_+\)，其 Fourier 变换为
\(\operatorname{sinc}^2(\xi/2)\)，其中 \(\operatorname{sinc}x=\sin(x)/x\)。令 \(k\ge2\) 为整数，\(\sigma=1/k\)。核的变换非负，在 \(|\xi|\le1\) 上至少为 \(1/2\)，故
\[
 \frac{e^{-2}}2 r_k\le
 I_k:=\int_{-1}^1\rho(\theta)e^{ik\theta}A(\sigma+i\theta)\,d\theta .
                                                                    \tag{C11}
\]
右边为实数。在 C3 中用 \(B=1\) 将被积函数中的 \(A(T)\) 换成 \(L(T)-A(1/T)\)。对 \(L\) 项，由 C4、C9 绝对值受 \(C(1+|\theta|^{-1/4})\) 支配，且 \(\theta\ne0\) 时 \(L(\sigma+i\theta)\to L(i\theta)\)。因此去掉 \(e^{ik\theta}\) 后有 \(L^1\) 收敛，原积分趋零。这里对固定可积函数的 Fourier 系数趋零可直接用阶梯函数逼近。

对倒数项，固定 \(k\) 时 \(\Re(1/T)\ge\sigma/(1+\sigma^2)>0\)，可以逐项积分。每个频率 \(u=U_j\) 对应的核为
\[
 I_k^*(u)=\int_{-1}^1 \rho(\theta)e^{-u\sigma/(\sigma^2+\theta^2)}
       \exp\!\left[i\left(k\theta+\frac{u\theta}{\sigma^2+\theta^2}\right)\right]d\theta .
\]
固定 \(u>0\) 时同样有 \(I_k^*(u)\to0\)，因为去掉 \(e^{ik\theta}\) 后在 \(L^1\) 中收敛到 \(\rho(\theta)e^{iu/\theta}\)。关键是求和时还可用与 \(k\) 无关的上端
\[
                       |I_k^*(u)|\le C u^{-1/2}\qquad(u\ge1).       \tag{C12}
\]

在 \(|\theta|\le2\sigma\) 中，用 \(4\sigma e^{-u/(5\sigma)}\le20\sigma^2/u\) 即够。在 \([2\sigma,1]\) 中写相位为 \(\phi\)，有
\[
 \phi''(\theta)=\frac{2u\theta(\theta^2-3\sigma^2)}
                         {(\sigma^2+\theta^2)^3}
    \ge\frac{32u}{125\theta^3}\ge u/4 .
\]
因此 \(\phi'\) 单调，\(|\phi'|\le\sqrt u\) 的区间长度至多 \(8/\sqrt u\)。余下至多两段各用一次
\(e^{i\phi}=(i\phi')^{-1}(e^{i\phi})'\) 积分分部。振幅是两个取值在 \([0,1]\) 的单调函数之积，总变差至多二。在每一段上 \(1/\phi'\) 的绝对值和总变差均至多 \(u^{-1/2}\)，故端点项与积分项之和至多 \(5/\sqrt u\)。负半段取共轭。这证明 C12，无需假定各 \(U_j\) 彼此分离。

由 C10、C12 可在 \(\sum_j a_j I_k^*(U_j)\) 中逐项送 \(k\to\infty\)。于是 C11 右边趋零，得到 \(r_k\to0\)。给定 \(\epsilon>0\)，对充分大的 \(k\) 有 \(r_k^2\le\epsilon r_k\)，所以
\[
 Q(X)\le O_\epsilon(1)+\epsilon\sum_{k\ge0} e^{-2k/X}r_k
      \le O_\epsilon(1)+\epsilon e^{2/X} A(2/X).
\]
由 C4 和 \(g(X/2)\le g(X)\)，先送 \(X\to\infty\) 再送 \(\epsilon\downarrow0\)，得 \(Q(X)=o(g(X))\)，与 C5 矛盾。由此 \(h(+\infty)\) 必有限。整个反证只使用非零纵行的整数重数。

## 5　有限斜率消掉严格锥内根，纯光状根由整数性消掉

令 \(a=h(+\infty)\)。由 C4 和实轴单调收敛，
\(\sum_j V_j e^{-V_j}<\infty\)。故
\[
 J(T)=\partial_B\mathcal F(T,B)|_{B=1}=h(1+T)-A(T)-C_1(T)
\]
在 \(T=0\) 从闭右半平面连续。M6 给 \(J(T)=-J(1/T)\)。固定 \(s>0\)，则 \(J(s+it)\to-J(0)\) 当 \(|t|\to\infty\)。另一方面
\[
 a-J(s+it)=
  \int e^{-it E/2}\frac{e^{-(1+s)E/2}}{2E}\,d\lambda(E)
   +\sum_j\left(
        V_j e^{-V_j-sU_j}e^{-it U_j}
       +U_j e^{-U_j-sV_j}e^{-it V_j}\right).                       \tag{C13}
\]
由 C2 和热可和性，这是有限正测度的 Fourier 变换。任取 \(\xi>0\)，两侧乘 \(e^{it\xi}\) 对 \([-R,R]\) 取平均。左侧因有常数极限而趋零，右侧由正弦核支配收敛给出该测度在 \(\xi\) 处的质量。若有 \(V_j>0\)，取 \(\xi=U_j\) 即矛盾。\(V_j=0\) 的反向项落在频率零，不能在此丢掉。

最后仅余精确光状根。由 [R 稿 §2.3](../physical-rigid113/README.md) 的纯光状证明，混合导数反演迫使 \(s^2c''(s)\) 为常数。减去相应 Eisenstein 级数的有限部分后，基本域通量与调和最大值原理给出
\(n_m=n_1\sigma_{-1}(m)\)，其中 \(n_m\) 为光状重数。若 \(n_1>0\)，取素数 \(p>n_1\)，则 \(n_p=n_1+n_1/p\notin\mathbb Z\)。故无任何非零纵根。此时 \(F\) 与角无关，反演和 \(F(1,0)=0\) 给出 \(F\equiv0\)，由 M2 得 \(\lambda=0\)。C1 得证。

## 6　回到有限纵长的零行和原有序编号

沿用 [ZA3–ZA5](../physical-zeroaudit113/README.md) 的相对有序编号。固定 \(r>1,\ y>0\)，设 \(s=r^2\)。对原剩余表上纵零行的每个**正**根，记 \(W_i(x)=xE_i(x)\)，有
\[
 W_i(x)\le W_i(rx)\le s W_i(x),\qquad
 N_{x,r}(u)=\sum_i {\bf1}_{W_i(rx)/s<u<W_i(x)} .
\]
由 C1 和 M3–M4 的导数取限，
\[
 \int_0^\infty u e^{-yu}N_{x,r}(u)\,du\longrightarrow0 .
\]
这一步也可直接用 M3 未微分式在 \([y/2,y]\) 的割线和 \(x^2d(x)\to0\)。每条弦上 \(e^{-yu}\ge e^{-yW_i(x)}\)，故
\[
 \boxed{\quad
  \sum_i e^{-yW_i(x)}
     \left[W_i(x)^2-\frac{W_i(rx)^2}{r^4}\right]
     \longrightarrow 0 .\quad}                                    \tag{C14}
\]
这包括近零端，允许零行有无穷多个正根向零累积。对任意 \(0<b_1<b_2\) 尤其有
\[
 \sum_{b_1\le W_i(x)\le b_2}
           \left(1-\frac{W_i(rx)}{s W_i(x)}\right)\longrightarrow0 .
\]
若某固定正根 \(W_i(x)\) 有有限极限 \(w\)，则单调性给 \(w>0\)，它在 C14 中单项趋于 \(e^{-yw}(1-s^{-2})w^2>0\)，矛盾。因此 **所有固定正根的尺度能量都趋于无穷**。非零纵行由 C1，非零旁观行还可直接用 K42。零行若向下无界，仍可能有不断更换的编号进入固定正窗。C14 控制的是总伸缩亏量，未推出这些窗的计数有界。

进一步，若某个固定空间的全零标记正根下端严格正或该行为空，则由 ZA3 的双向倍率配对，所有固定形状保持这一性质。各非零标记在固定空间有 K42 的一致正下端。此时全正谱若非空可从最低根开始排序，按 R2 在纵长上比较总有序根。由 C1、C14 及 K42，任意给定的有界尺度能窗最终为空。具体在 \(x\ge1\) 时只需检查 \(x=1\) 处同一窗上端以内的有限组正根，各自都已发散。这条附加结论依赖正根下端条件。

## 7　非零纵标记有跨全部纵长的一致正下端

这里把 C1 加强到随 \(x\) 漂移的整数和编号。在同一张表、同一对固定旁观长度上，存在 \(\eta>0\)，使得
\[
 \boxed{\quad
 E_i(x,Y,Z)\ge\eta\qquad
             (x>0,\ \text{任一纵整数 }m_i\ne0).
 \quad}                                                           \tag{C15}
\]
这项结论依赖 C1 的全逃逸，也使用原有限形状上的换轴、正性和同面积凹性。单独的逐根发散不够，例如 \(xE(x)=2\pi+\log(1+x)\) 仍允许 \(E(x)\to0\)。

令
\[
 M(t;x)=\sum_{m_i\ne0}e^{-tE_i(x)},\qquad
 b(x)=\min_{m_i\ne0} xE_i(x),\qquad
 \mathcal D(t,x)=G(t;x)-G(\sqrt{tx};\sqrt{tx}).
\]
仅对纵标记求和，包含所有旁观标记。若这一行族在一处为空，[K7](../physical-cone110/README.md) 使它处处为空，C15 自动成立。否则每个 \(x\) 的最小值存在，\(b(x)\ge2\pi\)，且 K7 给出
\[
 b(x)\le b(ax)\le a^2 b(x)\quad(a\ge1),\qquad
                          b(x)\longrightarrow\infty .
\]
末式在 \(x\ge1\) 时只须看 \(x=1\) 上给定上端内的有限组根，用 C1 和 K42。由[实倍率 (67)](../../2026-12-14/physical-cusp108/REAL.md)，\(\mathcal D\ge0\)。以下的关键是保住指数 \(e^{-b(t)}\) 的系数一。

### 7.1　把纵横比二拆成接近方形的小步

任给 \(r>1,\ z>0\)。由 (67)，
\[
 J_r(L;z)=\frac{G(L;z)-G(L/r;rz)}{L}
\]
是 \(L\) 的凹函数，且 \(J_r(rz;z)=0\)。故 \(L\ge r^2 z\) 时
\[
 G(L;z)-G(L/r;rz)\le
 \frac{L(L-rz)}{r^2 z(r^2z-rz)}\ \mathcal D(z,r^2 z).             \tag{C16}
\]
这里 \(\mathcal D(z,r^2z)=r^2z J_r(r^2z;z)\) 用了普通换轴。对于右边的近方形，在时间 \(z\)、空间 \(r^2z\) 加实纵移 \(z\sqrt{r^2-1}\)，由 [K49](../physical-cone110/EXACT.md) 转为边长 \(rz\) 的方形，仍带时间缝。加缝的费用至多 \(2M(z;r^2z)\)，结果不超过无缝方形，故
\[
                  0\le\mathcal D(z,r^2z)\le2M(z;r^2z).            \tag{C17}
\]
这一步在原有限形状成立。

取 \(t\ge1,\ b=b(t),\ N=\lceil b\rceil,\ r=2^{1/(2N)}\)。令 \(z_j=r^jt,\ L_j=2t/r^j,\ 0\le j<N\)，则
\(r^2 z_j\le L_j\le2z_j\)。C16 的系数至多 \(4/(r-1)\)，且 \(1/(r-1)\le2N/\log2\)。望远镜恰在 \(z_N=L_N=\sqrt2\,t\) 结束。由 K7 及 [K3](../physical-cone110/README.md)，对某个固定 \(p,C\) 有
\[
 \begin{split}
 M(z_j;r^2z_j)
 &\le\sum_{m_i\ne0} e^{-t E_i(t)/r^2}
 \le e^{-(r^{-2}-1/b)b}\sum_{m_i\ne0} e^{-tE_i(t)/b}\\
 &\le e^{1-b/r^2}M(1/b;1)
 \le C b^p e^{-b}.
 \end{split}
\]
指数最后一步用 \(1-r^{-2}=1-e^{-(\log2)/N}\le(\log2)/N\)。通过固定纵长一的热和支付多项式，不在 \(x\to\infty\) 时假设热权的一致渐近。相加得
\[
                     \mathcal D(t,2t)\le C b^{p+2}e^{-b}.          \tag{C18}
\]

### 7.2　按实角平均，取回全部非零纵标记

对任意 \(|\alpha|\le1/2\)，K49 把时间缝读数 \(G^\alpha(t;2t)\) 转到空间边 \(\rho=t\sqrt{1+4\alpha^2}\)，时间 \(U=2t^2/\rho\)，保留一个实余角。由于 \(t\le\rho\le\sqrt2\,t\le U\)，K7 给
\(M(U;\rho)\le M(t;t)\)。因此
\[
 G^\alpha(t;2t)\ge G(U;\rho)-2M(t;t)
         \ge G(\sqrt2\,t;\sqrt2\,t)-2M(t;t).
\]
对整个周期积分，原来非零纵标记恰好消掉。上式和 C18 给出
\[
 e^{-b(2t)/2}\le M(t;2t)\le
     \mathcal D(t,2t)+2M(t;t)\le C b(t)^{p+2}e^{-b(t)} .           \tag{C19}
\]
这里用一个实际的最小根作下界，正整数重数不可略去。上端的 \(M(t;t)\) 用 §7.1 的同一热和估计。纵横比二保证所有余角的转出时间都不短于转出空间边，因而没有损失一个固定比例的指数。

### 7.3　跨任意多个二进层

记 \(e_*(t)=b(t)/t\)。C19 取对数后，对 \(t\ge1\) 得
\[
 e_*(2t)\ge e_*(t)-C_1(1+\log b(t))/t .
\]
由 \(b(2^jt)\le4^j b(t)\)，求和给出
\[
 \boxed{\quad e_*(2^kt)\ge
        [b(t)-C_2(1+\log b(t))]/t\qquad(k\ge0).\quad}             \tag{C20}
\]
取固定 \(t_0\) 充分大使 \(b(t_0)>2C_2(1+\log b(t_0))\)。因 \(b\) 非减，在整个 \([t_0,2t_0]\) 上 C20 右侧至少 \(b(t_0)/(4t_0)>0\)。任一 \(x\ge t_0\) 可写成 \(2^kt\) 且 \(t\) 在该段。其余 \(x<t_0\) 直接用 K42。C15 得证。若旁观标记非零，另有固定的 \(2\pi/\max(Y,Z)\) 下端，故**所有非零三维标记**都有同类结论。改变旁观边到任意正紧盒，由 K7 的逐轴比较只付固定倍率。

## 8　长轴测度的支撑与零行的指数估计

令 \(\eta\) 必要时缩至同时适用于非零三维标记的常数。由 [#108 (10)](../../2026-12-14/physical-cusp108/README.md)，对 \(t\ge1\) 有
\[
 d(t)\le e^{-(t-1)\eta}d(1),\qquad
             \boxed{\ \omega([0,\eta^2))=0\ }.                   \tag{C21}
\]
第二式用 [L7](../physical-light112/MEASURE.md) 的正核。若 \(\omega([0,a])>0\) 且 \(a<\eta^2\)，取 \(\delta>0\) 使 \(\sqrt{\delta^2+a}<\eta\)。只保留 \(|p|\le\delta\) 就有 \(d(t)\ge4\delta t^{-1}\omega([0,a])e^{-t\sqrt{\delta^2+a}}\)，矛盾。这里 \(\omega=\sum_h\omega_h\)。这将原来的零点无原子加强为原点邻域没有质量。

进一步，若 \(b\) 有定义，C18–C19 的方法在 \(t\le x\le R t\)、固定 \(R\) 且 \(t\) 充分大时给出
\[
 0\le\mathcal D(t,x)\le C_R(1+b(t))^{p+2}e^{-b(t)} .
\]
事实上在 §7.1 把 \(r=(x/t)^{1/(2N)}\) 取代原值。当 \(1<x/t\le R\)，C16 的系数至多
\(R(x/t-1)/(r-1)\le 2R^2 N\)，并有 \(b(t)(1-r^{-2})\le\log R\)。若非零纵标记全空，C17 直接给 \(\mathcal D\equiv0\)。因此时间及纵长均与 \(x\) 同阶时，所有普通同面积差和非零纵行热权都为 \(O(e^{-c x})\)，其中 \(c>0\) 依赖固定的比值紧段和表。M3 未微分式在 \([y/2,y]\) 的割线有同一上端，导数中的常数项由 [#108 (13)](../../2026-12-14/physical-cusp108/README.md) 非负。故对固定 \(y>0,\ r>1\) 可加强 C14 为
\[
 \boxed{\quad
  \sum_i e^{-yW_i(x)}
     \left[W_i(x)^2-r^{-4}W_i(rx)^2\right]
        =O_{y,r}(e^{-c_{y,r}x}) .\quad}                            \tag{C22}
\]
这里是真正纵零行的**总和**，无需单独控制低能根数。

## 9　固定空间的低能来源

仍按 ZA3 的共同编号取纵零正根。设 \(\epsilon_i=E_i(1)>0\)，定义
\(L_i=1+\log_+(1/\epsilon_i)\)。则存在与编号无关的 \(c_0>0\)，使
\[
 \boxed{\quad E_i(x)\ge c_0\min\{1,x\epsilon_i/L_i^2\}
                     \qquad(x\ge1).\quad}                         \tag{C23}
\]
特别地，每一固定正根在纵长趋于无穷时**能量本身**的下极限至少为 \(c_0\)，允许进入这一范围的纵长依赖编号。

确实，取 C22 的 \(y=1,\ r=2\)，以 \(K e^{-c x}\) 记右侧统一上端。只要 \(E_i(z)\le c/2\)，由 \(W_i(z)\ge\epsilon_i\)，单项给出
\[
 0\le1-\frac{E_i(2z)}{2E_i(z)}
       \le K\epsilon_i^{-2} e^{-cz/2}.
\]
选固定 \(A\ge1\) 充分大，使对所有 \(i,\ z\ge A L_i\) 右端至多 \(e^{-cz/4}\le1/4\)。于是当 \(E_i(z)\le c/2\) 时，能量在下一步至少增至原来的 \(3/2\)。高于 \(c/2\) 时则由 K7，下一步至少为 \(c/4\)。故一旦达到 \(c/4\) 就始终不低于它。

当 \(x\ge A L_i\)，取 \(z_0\in[A L_i,2A L_i)\) 使 \(x=2^k z_0\)。若整段各步皆低于 \(c/4\)，则乘积
\(\prod_{j<k}(1-e^{-c 2^jz_0/4})\) 有与 \(i,k\) 无关的正下端 \(c_1\)，故
\[
 E_i(x)\ge c_1(x/z_0)E_i(z_0)
           \ge c_1 x\epsilon_i/(4A^2L_i^2).
\]
若中间达到 \(c/4\) 就用上一段。对于 \(1\le x<A L_i\)，直接用 \(E_i(x)\ge\epsilon_i/x\)。三者给出 C23。

因此对任意固定 \(0<a<b\)，当 \(x\) 足够大时
\[
 \boxed{\quad
 a\le W_i(x)\le b\quad\Longrightarrow\quad
 \frac a{x^2}\le\epsilon_i
       \le\frac{b}{c_0 x^2}\big(1+\log_+(x^2/a)\big)^2 .
 \quad}                                                           \tag{C24}
\]
左端用 \(E_i(x)\le x\epsilon_i\)。右端先取 \(b/x<c_0\)，再用 C23 和左端。右端趋零，所以这些编号在固定空间上必来自全零三维标记。用来估计根数时可直接把左侧窗的计数上控为右侧低能窗的计数，保留重数。此结论收窄了 [ZA7 之前的回配窗](../physical-zeroaudit113/README.md)，没有排除固定空间全零行的无限累积。C15 和 C23 只涉及已经提取的 \(G\)，不把对 \(G,Y,Z\) 的依赖消掉，也不交换纵长和原历史的极限。


## 10　长轴最低能量的极限

现在假定非零纵标记非空。事实上存在一个有限正数
\[
 \boxed{\qquad
       \gamma=\lim_{x\to\infty}e_*(x)
       =\lim_{x\to\infty}\min_{m_i\ne0} E_i(x)\in(0,\infty).
 \qquad}                                                          \tag{C25}
\]
这里 \(e_*(x)=b(x)/x\)，求极小值允许纵整数和编号随 \(x\) 变化。

**极限存在。** 对 \(q\in[2,4]\)，取 \(|\alpha|\le1/4\)。此时
\(\rho=t\sqrt{1+q^2\alpha^2}\) 满足 \(t\le\rho\le\sqrt q\,t\)，故 \(U=q t^2/\rho\ge\rho\)。按 §7.2 把 \(G^\alpha(t;qt)\) 从下方估计。对这段角度作归一平均时，每个非零整数 \(m\) 的亏量乘子为 \(1-\operatorname{sinc}(\pi m/2)\ge1-2/\pi\)。联用 §8 的固定比值上端得到
\[
 (1-2/\pi)M(t;qt)
   \le\mathcal D(t,qt)+2M(t;t)
   \le C b(t)^{p+2}e^{-b(t)} .
\]
故 \(e_*(qt)\ge e_*(t)-C(1+\log b(t))/t\)。将任意 \(x\ge2t\) 写成 \(q\,2^kt\)，再用 C20 和 \(b(2^kt)\le4^k b(t)\)，得
\[
   \inf_{x\ge2t} e_*(x)\ge e_*(t)-C'(1+\log b(t))/t.
\]
误差因 \(b(t)\le t^2 b(1)\) 趋零。令 \(t\) 沿上极限列趋于无穷，得扩展实极限存在，且由 C15 严格正。

**极限有限。** 固定 \(t\) 后由 C17 有 \(2M(t;L)\ge\mathcal D(t,L)\) 于 \(L\ge t\)。

* 若某个 \(t>0\) 有 \(d(t)>0\)，则用 (67) 从 \(L,t\) 走到 \(L/2,2t\)，再用 \(\mathcal D(L/2,2t)\ge0\)。由 \(d(t)-d(2t)/4\ge(15/16)d(t)\)，得到 \(\mathcal D(t,L)\gtrsim_t L^2\) 于大 \(L\)。另一方面 \(M(t/2;L)=O_t(L^2)\) 由 [#108 (10)](../../2026-12-14/physical-cusp108/README.md) 成立。因 \(M(t;L)\le e^{-t e_*(L)/2}M(t/2;L)\)，故 \(e_*(L)\) 有界。
* 若对所有 \(t>0\) 有 \(d(t)=0\)，对其他任意两根旁观边，由 K7 以某个固定倍率 \(R\) 将时间降至 \(t/R\) 即得相同的零上端。此处用 (10) 的三维非零标记总和。故 \(A_G(t,Y,Z)=t^2 B_G(Y,Z)\) 对所有形状成立。交换三根轴可知 \(A_G(t,Y,Z)=c(tYZ)^2\)，再由 [#108 (8)](../../2026-12-14/physical-cusp108/README.md) 得 \(c=0\)。于是 [#108 (27)](../../2026-12-14/physical-cusp108/MELLIN.md) 及三点热权上端给 \(M(t/2;L)=O_t(L)\)。该处取同一表的所有整数层移，二阶原子都为零。
  
  为得到对应的一次下端，在任意固定 \(t>0\) 取一个存在的非零纵整数 \(m\)，由 K7 可配到任意纵长。选 \(n\) 使 \(r^2=1+n^2>|m|\)。在 \(t,r^2t\) 上加缝 \(\alpha=n/(1+n^2)\) 后，转成方形的余角为整数 \(n\)，故
  \(\mathcal D(t,r^2t)=G(t;r^2t)-G^\alpha(t;r^2t)>0\)，因为 \(1+n^2\) 与 \(n\) 互素，所选根有严格亏量。由 (67) 的非减性，\(J_r(L;t)\ge J_r(r^2t;t)>0\) 于 \(L\ge r^2t\)。又 \(\mathcal D(t,L)\ge L J_r(L;t)\)，故 \(M(t;L)\gtrsim_t L\)。和前一项一样比较半时间，\(e_*(L)\) 有界。

**每个纵零正根也不低于这一极限。** 对任意固定 \(r>1\)，把 (67) 直接用在 \(\mathcal D(x,r^2 x)\)。换 \(u=xv\)，弦项为
\(r^2\int(e^{-ru}-e^{-r^2u})N_{x,r}^{\rm all}(u)du\)，覆盖包括全部正根。因 \(e^{-ru}-e^{-r^2u}\ge(r^2-r)u e^{-r^2u}\)，故
\[
 \sum_i e^{-r^2 W_i(x)}
     [W_i(x)^2-r^{-4}W_i(rx)^2]\le
 \frac{2\mathcal D(x,r^2x)}{r^2(r^2-r)}
                 \le C_r b(x)^{p+2}e^{-b(x)}                      \tag{C26}
\]
对只取纵零行也成立。任取 \(0<a<\gamma/r^2\)，在 \(E_i(x)\le a\) 时，利用单项、\(W_i(x)\ge\epsilon_i\) 和 C25，得到
\(1-E_i(rx)/(r E_i(x))=O_{r,a,i}(e^{-c x})\)，其中 \(c>0\)。故固定编号在充分大 \(x\) 时若低于 \(a\)，下一步至少增长 \((1+r)/2>1\) 倍；高于 \(a\) 时下一步仍不低于 \(a/r\)。从一个固定的充分大紧段 \([x_0,r x_0]\) 起步，由 K7 该根在其上有统一正下端，故有限步后到达 \(a/r\) 并保持。先令 \(a\uparrow\gamma/r^2\)，再令 \(r\downarrow1\)，得
\[
             \liminf_{x\to\infty} E_i(x)\ge\gamma                \tag{C27}
\]
对每一个固定纵零正根成立。此处没有把向下无界的编号列当成存在最低正根。

## 11　相对纵动量的质量平方下端

有非零纵标记时，记 \(p_i=2\pi|m_i|/x,\ a_i(x)=E_i(x)^2-p_i^2\)。这里 \(a_i\) **只扣除纵动量平方**，没有再扣除横向动量平方。可得
\[
 \boxed{\begin{split}
 \lim_{x\to\infty}\inf_{i:m_i\ne0} a_i(x)&=\gamma^2,\\
 \liminf_{M\to\infty}\ \inf_{\substack{x>0,\ i\\|m_i|\ge M}}a_i(x)
                       &\ge\gamma^2,\\
 \inf_{\substack{x>0,\ i\\m_i\ne0}}a_i(x)&>0 .
 \end{split}}                                                      \tag{C28}
\]
尤其第二式逐一排除高纵整数的离群根。以下用反射只处理 \(m_i>0\)。

### 11.1　在每个固定速度上控制所有纵标记

对固定 \(s\ge1\) 写 \(g_s=(s+s^{-1})/2,\ l_s=(s-s^{-1})/2\)，定义
\[
 B_s(t,x)=\sum_{m_i>0} e^{-t(g_s E_i(x)-l_s p_i)} .
\]
取 \(x=2t\)。由 [K58 及其后的逐根比较](../physical-cone110/SHELL.md) 有
\[
 \begin{split}
 (1-e^{-3\pi/s})B_s(t,2t)
  &\le B_s(t,2t)-B_s(2t,t)\\
  &\le G(2g_s t;t)-G(g_s t;2t)+M(g_s t;2t)\\
  &\le\mathcal D(t,2g_s t)+M(t;2t)
   \le C_s b(t)^{p+2}e^{-b(t)} .
 \end{split}                                                       \tag{C29}
\]
核对第一步，完整指数为 \(t[g_s(E-p_i)+p_i/s]\)，交换后余量部分由 K52 只会增大，动量部分增加 \(3\pi m_i/s\)。第二步在 K58 两端各从普通值减去非零纵热和，再加上正、负方向的复移和。右端的负向和不超过该端被减的普通非零纵热和，左端负向和非负。第三步用同一面积方形以及 \(\mathcal D\ge0\)，最后用 §8 的固定比值界、C19。这里只需每个 \(s\) 固定，不把 \(C_s\) 当作统一常数。

保留任意一个真实副本，取对数，C25 与 C29 给
\[
 \liminf_{x\to\infty}\inf_{m_i>0}
                  (g_s E_i(x)-l_s p_i)\ge\gamma\quad(s\ge1).
\]
对任意固定 \(P<\infty\)，因此有
\[
       \liminf_{x\to\infty}\inf_{0<p_i\le P}a_i(x)\ge\gamma^2.      \tag{C30}
\]
若不然，取违反上式的有界质量平方列，提取 \(p_i\to p,\ E_i\to E\)。对每个固定 \(s\) 均有 \(g_s E-l_s p\ge\gamma\)，而左边对 \(s\ge1\) 的下确界恰为 \(\sqrt{E^2-p^2}\)，含 \(E=p\) 的极限情形，矛盾。

### 11.2　把大动量配到固定动量

若 \(p_i>P>0\)，取 \(X=2\pi m_i/P>x\)。K52 在同标记同序号上给
\[
 a_i(x)\ge 2p_i(E_i(x)-p_i)
            \ge 2P(E_i(X)-P).
\]
在 \(x\to\infty\) 或 \(m_i\to\infty\) 的任一情形，\(X\to\infty\)。由 C30，右侧下极限不小于
\(2P(\sqrt{P^2+\gamma^2}-P)\)，送 \(P\to\infty\) 得 \(\gamma^2\)。对 \(p_i\le P\) 的部分已可直接用 C30，因为 \(m_i\to\infty\) 时 \(x\ge 2\pi m_i/P\to\infty\)。因此两种下端均成立。第一式的上端取 \(E_i(x)=e_*(x)\) 的一根即可。

由前两式，只剩 \(x\le X_0,\ 1\le m_i<M_0\) 需检验严格正下端。选同一个大 \(X>X_0\)，在纵长 \(X\) 时所有 \(a_i(X)\ge\gamma^2/2\)。配回去便有
\[
 a_i(x)\ge
    2P_i\big(\sqrt{P_i^2+\gamma^2/2}-P_i\big),\qquad
                      P_i=2\pi m_i/X .
\]
右边只有有限多个严格正的候选值。证得 C28。由 [L6](../physical-light112/MEASURE.md) 的高动量质量平方测度极限，还得到
\[
                      \omega([0,\gamma^2))=0 .                   \tag{C31}
\]
具体对每个 \(a<\gamma^2\) 先取支撑在 \([0,\gamma^2)\) 且在 \([0,a]\) 为一的连续非负测试，纵动量除以大尺度后限在固定正紧段。C28 第二式使实际和最终为零，L6 右边给结论。C31 不断言 \(\gamma^2\) 为 \(\omega\) 的支撑点。


## 12　旁观边伸长和聚点族

**先固定一张表。** 由 C15 和 K7，若空间为 \((x,RY,Z)\) 且 \(R\ge1\)，任一纵标记非零的根满足 \(E_i\ge\eta(Y,Z)/R\)。对旁观标记非零者也有同一类型的界。于是 C21 在 \((RY,Z)\) 给出
\[
        \omega(RY,Z)[0,a/R^2]=0
          \qquad (0\le a<\eta(Y,Z)^2,\ R\ge1).                     \tag{C32}
\]
若使用[同轮两方向比较 V7–V10](../physical-cone114/README.md)，在 V10 首行取 \(k=0\)，固定 \(0<a<\eta(Y,Z)^2\)。左边始终为零，右边为
\(2\pi Y \kappa_Z w_0 a^{1/4}\)，其中 \(w_0=\zeta(9/2)/\zeta(11/2)>0\)。因此
\[
 \boxed{\qquad
 \kappa_Z=0,\qquad \nu_Z[0,a]=o_Z(a^{1/4})\quad(a\downarrow0),
 \qquad B_G(t,Z)-t^2 C_G(Z)=o_Z(t^{-7/2}) .
 \qquad}                                                          \tag{C33}
\]
同时 V10、V11 的各极限和 V12–V14 的各上端系数都为零。这里只对同一张表取极限，V10 是这条衔接所需的额外输入。没有把 \(x\) 和 \(Y\) 同时送往无穷。

**若整族均有 \(D=0\)。** 再设使用同一运行的全部剩余聚点，包含每个固定整数层移，且每张都满足 \(D=0\)。这是全族结论的额外量词。则存在只依赖运行的 \(c_*>0\)，对所有 \(G\)、全部 \(x,Y,Z>0\) 和任意非零纵标记有
\[
 \boxed{\qquad
 E_i(x,Y,Z)\ge\frac{c_*}{\max(Y,Z)},\qquad
 E_i(x,Y,Z)^2-\frac{4\pi^2m_i^2}{x^2}
            \ge\frac{c_*^2}{2\max(Y,Z)^2} .
 \qquad}                                                          \tag{C34}
\]
任何一条空间坐标均可作纵轴。

先取 \(Y=Z=1\)。§7 的常数可以统一。确实在 \(x=1,\ 0<v\le1\) 上用 [#108 §2 的逐轴二次上端和二进层移](../../2026-12-14/physical-cusp108/README.md)，再用三点热权上端，有 \(M(v;1)\le C v^{-6}\)，对全部聚点一致。三点差消去层移常数，把时间移到固定紧段后，三根空间边均与 \(1/v\) 同阶。其次 \(M(t;t)\to0\) 在族中一致。否则取反例列 \(t_j\to\infty,\ G_j\)，按聚点提取次序对角再取一张 \(G_*\)。对任意固定正整数 \(L\)，
\[
       M_{G_j}(t_j;t_j)\le M_{G_j}(L;L)\longrightarrow M_{G_*}(L;L).
\]
最后的收敛只需固定形状和有限有理角。用分母 \(q\) 的等距角平均亏量，漏掉的非零纵整数满足 \(|m|\ge q\)，由 K42 与半时间上端费用 \(O_L(e^{-\pi q})\)，对聚点一致。随后送 \(q\to\infty\)。再送 \(L\to\infty\) 用 C1，即矛盾。因 \(e^{-b(t)}\le M(t;t)\)，故 C20 中的 \(t_0\) 可统一选择。空行无需使用 \(b\)。这就给出 \(Y=Z=1\) 上的共同下端，减小常数即可同时用于 \([1,2]^2\)。

取二进倍率 \(r\) 使 \(\min(Y,Z)/r\in[1,2)\)。在平移后的聚点 \(G'\) 中，纵长为 \(x/r\)，旁观边为 \(Y/r,Z/r\)，能量为 \(r E_i\)。层移常数不进入非零标记。用 K7 将较大旁观边从一伸到 \(\max(Y,Z)/r\)，即得 C34 第一式。缩小 \(c_*\) 至不超过 \(2\pi\)，第一式也适用于所有非零三维标记。

为得第二式，记 \(b_*=c_*/\max(Y,Z)\)，\(p=2\pi |m_i|/x\)。当 \(p\le b_*/2\)，直接有 \(E_i^2-p^2\ge3b_*^2/4\)。当 \(p>b_*/2\)，沿 K52 配到更大纵长 \(X=4\pi|m_i|/b_*\)。此处动量为 \(b_*/2\)，故
\[
 E_i(x)^2-p^2\ge 2p(E_i(x)-p)
      \ge b_*(E_i(X)-b_*/2)\ge b_*^2/2 .
\]
这一直接证明也可在单张表上从 C15 得到 C28 的严格正下端。

在 C34 的条件下，若三根空间长度依次排序为 \(S_1\ge S_2\ge S_3\)，则
\[
       E_i(S)\ge c_*/S_2 \qquad(\mathbf m_i\ne\mathbf0).           \tag{C35}
\]
若沿最长边有非零标记，用 C34；否则用 K42。原表有限前缀只能先固定长度、能窗及严格余量再取足够晚的层。C35 在 \(S_2\to\infty\) 时仍趋零，且不约束全零标记的近零堆积。


**原物理层的零行回配检验。** 仍在整族条件下，固定 \(Y,Z>0\)，取 [#106 (1)–(5)](../../2026-12-14/physical-additive106/README.md) 的第 \(n\) 层首能归零读数 \(w_{ni}(x)\)，令
\[
 \begin{split}
 N_{n,x}(a,b)&=\#\{i:m_{ni}=0,\ a\le xw_{ni}(x)\le b\},\\
 N_{n,1}^0(I)&=\#\{i:\mathbf m_{ni}=\mathbf0,\ w_{ni}(1)\in I\}.
 \end{split}
\]
则存在固定 \(C\)，使对每个 \(0<a<b\)，每个充分大的**固定** \(x\)，都有
\[
 \boxed{\quad N_{n,x}(a,b)\le
 N_{n,1}^0\left(\left(\frac{a}{2x^2},
                 \frac{C b}{x^2}(1+\log_+(x^2/a))^2\right)\right)
              \qquad(n\ge n_0(a,b,x,Y,Z)).\quad}                 \tag{C36}
\]
事实上由 C34，固定旁观边后 \(b(t)\ge c t\) 对全族一致，非空时 §7–8 的热和常数也一致。因固定幂乘 \(e^{-b(t)}\) 可用 \(C e^{-b(t)/2}\) 控制，C22 和 C23 的常数可对全族统一。取 \(C=2/c_0\)，C24 的闭窗严格落在右边开窗内。若 C36 失败，沿反例列取共同聚点。两个固定形状在远离零的有限正窗上有带标记的计数测度收敛，见 [#106 §1](../../2026-12-14/physical-dilate106/AREA.md) 及 ZA3。\(a_n(S)\to0\) 使首能归零不改变该极限。左边闭窗的上极限至多为极限表闭窗计数，右边开窗的下极限至少为极限表开窗计数，反例至少差一份整数重数，违反 C24。这里没有让 \(x\) 随 \(n\) 漂移。

## 13　由零行空窗得到严格强于 \(7/2\) 的幂

这里还用[同轮两方向比较 V1、V5 的热核唯一性、V7–V10 的模型计算](../physical-cone114/README.md)。对固定 \(G,Z\) 以及 \(D=0\)，存在 \(\delta>0\) 使
\[
 \boxed{\begin{aligned}
 b_Z(t):=B_G(t,Z)-t^2 C_G(Z)&=O_{G,Z}(t^{-7/2-\delta})&&(t\to\infty),\\
 \nu_Z[0,a]&=O_{G,Z}(a^{1/4+\delta/2})&&(a\downarrow0).
 \end{aligned}}                                                   \tag{C37}
\]
若整族满足 §12 条件，则 \(\delta\) 和两式常数可对全族及 \(1\le Z\le2\) 统一选取。下文可减小 \(\delta\) 使 \(0<\delta<1/2\)。这一步的目标是排除临界系数缓慢降到零，不能从 C33 的小量直接推出 C37。

### 13.1　假如没有额外的正幂

按 V8，\(L(T)=T^{7/2}b_Z(T)\) 非负非增。若 C37 第一式不成立，可取 \(T_n\ge e^{n^2}\)，使 \(T_n^{1/n}L(T_n)\ge1\) 且它是 \([1,T_n]\) 上 \(T^{1/n}L(T)\) 的最大值。确实该函数无界，且在每个有限段有界并连续。对整族一致版本，若没有统一幂次和上端，则每个 \(n\) 可另取一张表及一个 \(Z\in[1,2]\) 使这样的纪录点存在。固定紧段上的原上端由 [#108 (8)](../../2026-12-14/physical-cusp108/README.md) 在族中一致。以下省略这些可能随 \(n\) 变化的 \(G,Z\)。

取 \(R_n=T_n e^{-\sqrt n}\)，\(\ell_n(s)=L(R_n s)/L(R_n)\)。则
\[
 \begin{split}
 \ell_n(s)&\longrightarrow1\quad\text{于每个正紧段一致},\\
 \ell_n(s)&\le e/s\quad (R_n^{-1}\le s\le1),\qquad
 L(R_n)\ge T_n^{-1/n}.
 \end{split}                                                       \tag{C38}
\]
因为 \(1\le R_n s\le T_n\) 时
\(1\le L(R_n s)/L(T_n)\le e^{1/\sqrt n}s^{-1/n}\)。对 \(s=1\) 同样成立，这是改用 \(R_n\) 的原因。

沿用 V5 的 \(J^\alpha(t,Y)=A_G^\alpha(t,Y,Z)-(tY)^2 C_G(Z)\) 与
\[
 g_0(t,a)=8t^{-2}\Phi(t\sqrt a),\qquad
 \Phi(u)=\int_0^\infty v e^{-v-u^2/(4v)}\,dv,\qquad
 \omega_k^\Sigma(Y,Z)=\sum_l\omega_{(k,l)}(Y,Z).
\]
设 \(S_R\) 是 \(a\mapsto R^2a\) 的推前。只在本节使用
\[
 \begin{gathered}
 J_n^\alpha(t,Y)=\frac{R_n^{3/2}}{L(R_n)}J^\alpha(R_n t,R_nY),
 \quad d_n(t,Y)=\frac{R_n^{3/2}}{L(R_n)}d(R_n t,R_nY,Z),\\
 \mu_{n,k}(Y)=\frac{R_n^{-1/2}}{L(R_n)} S_{R_n}\omega_k^\Sigma(R_nY,Z),\\
 \widehat J_{n,k}(t,Y)=\mathbf1_{k=0}t^2Y^{-7/2}\ell_n(Y)
                 +\int g_0(t,a)\,d\mu_{n,k}(Y)(a).
 \end{gathered}                                                     \tag{C39}
\]
所有热积分之和恰为 \(d_n(t,Y)\)。在 \(Y\) 上有 \(\operatorname{supp}\mu_{n,k}\subset[(2\pi k/Y)^2,\infty)\)，且 V1 对每个 \(n\) 的 \(\mu_{n,k}\) 原样成立。事实上 V1 中 \(u=Y^2 a\) 采用的是余量窗宽 \(a\)，在 \(Y\mapsto R_nY,\ a\mapsto a/R_n^2\) 下不变，路径参数 \(c\) 乘 \(R_n\)，归一化累积量只再除以 \(L(R_n)\)。最重要的是 C32 给出一个与 \(n\) 无关的 \(a_0>0\)，使
\[
                       \mu_{n,0}(1)[0,a_0]=0.                    \tag{C40}
\]
整族版本在此用 C34。

### 13.2　归一化后对任一固定面积的初步上端

令 \(D_n(t)=d_n(t,t)\)。由 [#108 (14)](../../2026-12-14/physical-cusp108/README.md)，
\[
 D_n(2t)\le t^{-3/2}\ell_n(t)+2^{-4}D_n(t).
\]
向后迭代至 \(R_n t/2^j\in[1,2)\)，末项为
\(O_t(R_n^{-5/2}/L(R_n))=o(1)\)。第 \(i\) 项为
\(2^{-4(i-1)}(t/2^i)^{-3/2}\ell_n(t/2^i)\)。由 C38 及 \(s\ge1\) 时 \(\ell_n(s)\le1\)，它受 \(C_t2^{-3i/2}\) 支配，正紧段上一致。因此
\[
 \limsup_n D_n(t)\le
       \frac{2^{3/2}}{1-2^{-5/2}}\,t^{-3/2}.
\]
此式及下文关于固定正变量的上极限界，在它们的正紧盒上一致。对 \(U\ge r\)，用 \(U^2d_n(U,r)\) 非增得
\(\limsup_n d_n(U,r)\lesssim r^{1/2}/U^2\)。对 \(c r\le U<r\)，由普通换轴，
\[
 d_n(U,r)=r^2 U^{-7/2}\ell_n(U)-U^2 r^{-7/2}\ell_n(r)+d_n(r,U),
\]
故同一上端仍成立，常数可依赖绝对的 \(c>0\)。

令 \(A=tY,\ y=t/Y,\ \tau=\alpha+i y\)，取 V10 中首系数为一的模型
\[
 \mathcal M^\alpha(t,Y)=A^{-3/4}\mathcal E_{11/4}(\tau).
\]
对所有固定的 \(t,Y>0\) 有
\[
 \limsup_n\sup_{\alpha\in\mathbb R}
       |J_n^\alpha(t,Y)-\mathcal M^\alpha(t,Y)|\le C A^{-3/4},     \tag{C41}
\]
其中 \(C\) 不依赖 \(t,Y\)。确实，把最短周期转为空间边 \(r\)，新时间 \(U=A/r\)，有 \(r\lesssim\sqrt A,\ U\gtrsim r\)。固定 \(t,Y\) 时 \(r\ge\min(t,Y)\)，可对所有角同时用紧段上端。模型和实表各自模不变。实表的首项 \(U^2r^{-7/2}\ell_n(r)\) 一致趋于 \(U^2r^{-7/2}\)，其余项绝对值由 \(d_n(U,r)\) 支付，上极限至多 \(C r^{1/2}/U^2\le C'A^{-3/4}\)。模型的首项正是 \(U^2 r^{-7/2}\)，其余各项按 V10 的绝对级数估计，因 \(U/r\gtrsim1\) 至多 \(C A^{-3/4}\)。这证明 C41。此处只有上极限后的常数是全尺度的，没有交换任意变化的面积和 \(n\)。

### 13.3　用 V1 把初步界变成每行的累积上端

记
\[
 K=(2\pi k)^2,\quad
 c_k=\frac{4\pi}{21\pi^{3/2}}\frac{\sigma_{-9/2}(k)}{\zeta(11/2)},
 \qquad \sigma_{-9/2}(0)=\zeta(9/2).
\]
由 V8 和 V10 §4.2 的模型计算，
\[
 \widehat{\mathcal M}_k(t,Y)=\mathbf1_{k=0}t^2Y^{-7/2}
      +Y c_k\int_0^\infty g_0(t,K/Y^2+v)\,d(v^{1/4}).
\]
这里 \(4\pi/(21\pi^{3/2})\) 来自 \(2\pi\) 乘以使 V8 的 \(L_Z=1\) 的系数。对固定 \(Y>0,\ a>0\) 和整数 \(k\)，要证明
\[
 \limsup_n\frac{\mu_{n,k}(Y)[0,K/Y^2+a]}{Y a^{1/4}}\le c_k .      \tag{C42}
\]

任取 \(B>a\)，写
\[
 H^2=(K+Y^2 a)(B/a)^{1/4}-K,\qquad Y'=H/\sqrt B .
\]
按 V1，C42 左侧不取上极限时至多为
\(\mu_{n,k}(Y')[0,K/Y'^2+B]/(Y' B^{1/4})\)。记
\(\sigma_{n,B}=(v\mapsto v/B)_*\mu_{n,k}(Y')/(Y' B^{1/4})\)。该上端即
\(\sigma_{n,B}[0,1+K/H^2]\)。在 \((t/\sqrt B,Y')\) 用 C41，先固定 \(B,t\)，由 C39 和模型公式得到
\[
 \limsup_n\left|
  \int g_0(t,v)\,d\sigma_{n,B}(v)
   - c_k\int g_0(t,K/H^2+v)\,d(v^{1/4})\right|
                \le C t^{-3/4}H^{-7/4}.                          \tag{C43}
\]
确实 \(g_0(t/\sqrt B,v)=B g_0(t,v/B)\)，两边傅里叶系数要除以 \(Y' B^{5/4}=H B^{3/4}\)，C41 的面积为 \(t H/B\)。零行的显式首项在固定 \(B,t\) 后相减趋零。

现送 \(B\to\infty\)，\(H\to\infty\)，由 C43 的热核唯一性，\(\sigma_{n,B}[0,1+K/H^2]\) 的逐次上极限至多 \(c_k\)。详细地，若失败，取 \(B_j\to\infty\)，再为每个 \(j\) 取足够大的 \(n_j\) 保留严格违反，并在前 \(j\) 个正有理 \(t\) 上满足 C43 的界加 \(1/j\)。固定时间的 \(g_0\) 在紧窗有正下端，半时间支付远尾。故可取局部弱极限，它在全部正有理时间、继而在全部正时间，热变换均为 \(c_k d(v^{1/4})\) 的热变换。由 V5 §2.3 的唯一性即为该测度。其在 \(1\) 无原子，不可能违反所写上端。这就证明 C42。

### 13.4　模不变性恢复模型，违反零行空窗

由 C42 得到每个 \(k,t,Y\) 的
\[
                   \limsup_n\widehat J_{n,k}(t,Y)
                                  \le \widehat{\mathcal M}_k(t,Y).
\]
确实对紧窗先用累积上端和 \(g_0(t,\cdot)\) 非增，再用半时间支付尾。固定 \(t,Y\) 时，\(k\) 方向的尾也一致指数小，因为非零行在 \(a\ge K/Y^2\) 上且 \(g_0(t,a)\le e^{-t\sqrt a/2}g_0(t/2,a)\)。令 \(\Delta_n(\tau)=\mathcal M^\alpha(t,Y)-J_n^\alpha(t,Y)\)，保持 \(A=tY\) 固定。其全部负 Fourier 系数的绝对值之和趋零，故
\[
 \begin{split}
 \limsup_n\sup_\alpha|\Delta_n(\alpha+i y)|
 &\le\limsup_n\Delta_n(i y)=\limsup_n\Delta_n(i/y)\\
 &\le A^{-3/4}\big(\mathcal E_{11/4}(i/y)-y^{-11/4}\big)
    \lesssim A^{-3/4}y^{7/4}\qquad(0<y\le1).
 \end{split}
\]
第二行在倒数域的实表中只留首项，使用 C38。余项按每个分母的最大项加积分估计即可。任一给定 \(\tau\) 先用底行为 \((j,1)\) 的换基，使新虚部为 \(y/|j\tau+1|^2\)。每个固定 \(j\) 先取上极限，再送 \(j\to\infty\)，得 \(J_n^\alpha(t,Y)\to\mathcal M^\alpha(t,Y)\)。在固定形状的角均值中取限合法，由 C39 与 §13.2 的紧段支配即可。

最后取 \(Y=1,\ k=0\)。去掉首项后，模型的零行读数为
\[
 c_0^{\rm mod}\int_0^\infty g_0(t,v)\,d(v^{1/4})
   = c_0^{\rm mod} t^{-5/2}\int_0^\infty g_0(1,v)\,d(v^{1/4})>0,
\]
这里 \(c_0^{\rm mod}\) 是 §13.3 的 \(c_k\) 在 \(k=0\) 的值。可是由 C40 和 L7 的正核表示，对 \(t\ge1\)
\[
 \int g_0(t,v)\,d\mu_{n,0}(1)(v)\le
   e^{-(t-1)\sqrt{a_0}}\int g_0(1,v)\,d\mu_{n,0}(1)(v).
\]
右边的积分有统一上端，左边先送 \(n\to\infty\) 再送 \(t\to\infty\)，与严格正的幂次主项矛盾。因此 C37 第一式成立。第二式由 V8 的非负积分限制在 \(1\le v\le2\) 给出
\(\nu_Z[0,t^{-2}]\lesssim t^{-1/2} L(t)\)。整族一致情形的反证使用相同次序，所以得到一个共同的 \(\delta>0\)。本节没有给 \(\delta\) 的数值下端。

### 13.5　每个非零横整数的窄窗也有额外正幂

以同一 \(\delta\) 记 \(\beta=1/4+\delta/2\)。则当 \(a\downarrow0\)，对全部 \(Y>0,\ k\ne0\)，有
\[
 \boxed{\quad
 \omega_k^\Sigma(Y,Z)[0,(2\pi k/Y)^2+a]\lesssim_{G,Z} Y a^\beta ,
 \qquad
 \sup_{m_0\in\mathbb Z}
 \Omega_{(k,0),m_0}(Y,Z)[0,(2\pi k/Y)^2+a]\lesssim_{G,Z} Y a^\beta .
 \quad}                                                          \tag{C44}
\]
整族版本和 C37 相同。对于 \(k=0\)，固定表时还可取全部 \(Y\ge1\)，整族版本可取全部 \(Y>0\) 与 \(1\le Z\le2\)。

具体地，记 \(s=11/2+\delta\)。沿 §13.2 的二进迭代，C37 和 \(0<\delta<1/2\) 给 \(d(r,r,Z)\lesssim r^{-3/2-\delta}\) 于 \(r\ge1\)。在 \(Y\ge t\ge1\) 上，任一实角的最短周期 \(r\) 满足 \(t\le r\lesssim\sqrt{tY}\)，转出时间 \(U=tY/r\gtrsim r\)。由首项 \(U^2 b_Z(r)\) 以及与 §13.2 相同的 \(d(U,r,Z)\) 上端，有
\[
 |J^\alpha(t,Y)|\lesssim (tY)^2r^{-s}.
\]
按 [V6](../physical-cone114/README.md) 的 \(|\{\alpha:r\le b\}|\lesssim b^2/(tY)\) 二进求和，得
\[
      |\widehat J_k(t,Y)|\lesssim (tY)t^{2-s}
                                      =Y t^{-5/2-\delta}.
\]
因此当 \(b\le1,\ Y\sqrt b\ge1,\ (2\pi k/Y)^2\le b\) 时，取 \(t=1/\sqrt b\)，在 \(0\le v\le2b\) 上 \(g_0(t,v)\ge8 b\,\Phi(\sqrt2)\)。所有系数非负，故该窗质量至多 \(C Y b^\beta\)。

对 \(k\ne0\) 用 V1 从目标 \((Y,a)\) 走到 \(b=16a\)，得到
\[
              b(Y')^2=K+2Y^2 a,\qquad K=(2\pi k)^2.
\]
于是 \(Y'\sqrt b\ge2\pi\)，\(K/(Y')^2\le b\)，可用刚证的上端。按 V1 比较的是除以 \(Y a^{1/4}\) 后的数值，故回到目标只多付固定的 \(16^{\delta/2}\)。这证明 C44 第一式。对 \(k=0,\ Y\ge1\)，C32 使非空窗满足 \(Y^2a\ge c>0\)。改取 \(b=C a\)，选固定 \(C\ge1\) 使 \(C^{1/4}c\ge1\)，同一比较即可。在整族条件下 C34 在 \(Y<1,\ Z\in[1,2]\) 给出固定空窗。最后对 [LA1 的除数和](../physical-lightaudit112/README.md) 逐项取绝对值，利用 \(|c_d(m_0)|\le d\) 和
\(\sum_{d\ge1}d^{-3-2\beta}<\infty\)，得到 C44 第二式，含 \(k=0\) 的无穷个除数。


## 14　同时求和的旁观整数可随质量窗增大

本节要求 §12 的整族条件。取 §13 的统一 \(\beta=1/4+\delta/2\in(1/4,1/2)\)，令 \(Y,Z\) 在任一给定的正紧盒 \(I\)。对 \(h=(k,l)\ne0\) 写
\[
 g=\gcd(k,l)>0,\quad v=(-l/g,k/g),\quad
 B=\operatorname{diag}(Y,Z),\quad L=|Bv|,\quad b=YZ/L,\quad
 P_h=2\pi|B^{-1}h|=2\pi g/b .
\]
存在常数 \(\epsilon_I>0\)，使所有 \(a>0,\ a L^2\le\epsilon_I\) 同时满足
\[
 \boxed{\qquad
 \sup_{m_0\in\mathbb Z}\Omega_{h,m_0}(Y,Z)[0,P_h^2+a]
       \ \lesssim_I\ YZ\,L^{\,2\beta-2}a^\beta .
 \qquad}                                                          \tag{C45}
\]
对 \(\omega_h\) 同样成立。这里对 \(h\) 的依赖已显式保留。

**层移。** 若 \(\ell\) 为二进倍率，平移后的 \(G'\) 满足
\[
 \Omega_{h,m_0}^{G'}(Y/\ell,Z/\ell)
              =S_\ell\Omega_{h,m_0}^{G}(Y,Z).
\]
可直接由 [LA1](../physical-lightaudit112/README.md) 核对。固定 \(h,m_0\) 后使用纵整数 \(m=m_0+n!>0\)，纵长趋于无穷且 \(2\pi m/x\to p>0\)。平移后纵长为 \(x/\ell\)，动量、能量均乘 \(\ell\)。在质量平方窗上端 \(A\) 的连续点，计数除以 \(4\pi x\) 的极限为 \(\sqrt{p^2+A}\,\Omega_{h,m_0}[0,A]\)。两端比较后，归一化纵长和能量的 \(\ell\) 相消，得上述等式。再由右连续性补回原子。取 \(\ell\) 使 \(L/\ell\in[1,2)\)。于是 C44 给出对任意 \(r\ge1\)
\[
 \Omega_{(g,0),m_0}(rb,L)[0,(P_h/r)^2+a']
              \lesssim r b L^{2\beta-1}(a')^\beta
       \qquad((a')L^2\text{ 充分小}).
\]

**撤去空间缝。** 在[同轮 V13 §5.2 的有限换基](../physical-cone114/README.md) 中，补列可改整数倍，使剪切 \(u\) 满足 \(|u|\le L/2\)。取 \(r=\max(1,L/b)\)，仍先固定全部这些数据。设
\[
 E=\sqrt{P_h^2+a},\quad
 \cosh d_r=\frac{r^2+1+(u/b)^2}{2r},\quad
 E'=P_h/r+e^{d_r}(E-P_h),\quad a'=(E')^2-(P_h/r)^2.
\]
该有限变换给出
\[
 E\Omega_{h,m_0}(Y,Z)[0,P_h^2+a]\le
       E'\Omega_{(g,0),m_0}(rb,L)[0,(P_h/r)^2+a'] .
\]
有 \(e^{d_r}\le2\cosh d_r\le9r/4\)。因 \(I\) 固定且 \(L\gtrsim_I1\)，
\(r^2a/P_h^2=\max(L,b)^2 a/(4\pi^2g^2)\le C_I L^2a\)。缩小 \(\epsilon_I\) 使此量不超过一。用 \(E-P_h\le a/(2P_h)\)，得
\(E'/E\le3/r,\ a'\le(9/4+81/64)a<4a\)。应用层移上端即得 C45。对 \(\omega_h\) 可在 \(m_0\bmod g\) 上作完整平均。

**全部整数的和。** 若 \(1\le H\le c_I a^{-1/2}\)，取 \(c_I\) 足够小使 \(|h|\le H\) 时 \(L^2a\le\epsilon_I\)。则
\[
 \boxed{\qquad
 \sum_{0<|h|\le H}\ \sup_{m_0\in\mathbb Z}
 \Omega_{h,m_0}(Y,Z)[0,P_h^2+a]\ \lesssim_I H a^\beta .
 \qquad}                                                          \tag{C46}
\]
固定原始向量 \(v\)，相应正整数 \(g\) 至多 \(H/|v|\) 个，\(L\asymp_I|v|\)。用 C45 后只须支付
\(\sum_{v\in\mathbb Z^2\setminus0}|v|^{2\beta-3}<\infty\)，这里正用到 \(\beta<1/2\)。

最后令 \(m\to\infty,\ x_m/m\to0\)。乘 \(2\pi m\) 的尺度由 [L31](../physical-light112/TRAJECTORY.md) 给出。按精确的联合标记 \((m,h)\) 计，设
\[
 N_m(H,a)=\#\left\{i:\ |h_i|\le H,\ m_i=m,\
          E_i(x_m)^2-(2\pi m/x_m)^2-P_{h_i}^2\le a\right\},
 \qquad P_0=0 .
\]
由 C34，\(a\) 充分小时 \(h=0\) 行不贡献。对每个固定 \(a,H\) 先将有限多个 \(h\) 和可能的同余类分别用 L31，得
\[
 \boxed{\qquad
 \limsup_{m\to\infty}\frac{N_m(H,a)}{2\pi m}\lesssim_I H a^\beta
              \qquad(1\le H\le c_I a^{-1/2},\ a\downarrow0).
 \qquad}                                                          \tag{C47}
\]
例如取任意 \(0<\theta<\beta\)，即使同时计入 \(|h|\le a^{-\theta}\)，左侧也随 \(a\downarrow0\) 趋零。此处先固定 \(a\) 再送 \(m\to\infty\)，没有把 \(a\) 换成任意 \(a_m\)。


## 15　反查和复算

* 去掉整数重数时，C5 的第一步会失败。例如每个整数箱只放一个 \(V=1\) 项，位置 \(U_m=2\pi m+1\)，权为 \(1/m\)。在 \(B=1\) 时一次和按 \(\log X\) 增长，分箱平方和却有界。该例只检验分箱，未满足 C3。
* 单靠 C9 也不能排除慢发散。只在 \(m=2^j\) 处放 \(V=1\) 的单位副本，一次和与平方和都是对数级，\(r_k\) 却不趋零。因此 §4 仍须使用 C3 的倒数相位。
* 若 \(D>0\)，则 \(g(X)\sim DX/2\)。\(1/T\) 在 \(|\theta|\le1/H_0\) 的平方积分与 \(X\) 同阶，C6 的小量不再成立。不能凭本稿排除这一支。

从项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-cusp114/check.py
~~~

程序只用标准库，不写文件。整数和有理数核对递推常数、相位曲率、同面积小步几何、复移差、层移和窗端、临界归一化、路径 V1、剪切与原始方向计数。浮点复算倒数振荡核、正频平均、纯光状非整数对照和分箱反例。实表输入、模变换及无穷极限由正文和所引上游论证承担。
