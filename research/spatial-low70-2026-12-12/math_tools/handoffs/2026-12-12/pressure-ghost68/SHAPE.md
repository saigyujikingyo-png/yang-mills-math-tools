# 固定长宽比四维环面的原配分精确到 \(o(1)\)

设 \(G\) 为固定正维紧连通矩阵群，采用 [CENTRE](CENTRE.md) 的原作用、度量及概率 Haar。令四条偶周期 \(l_i\in[c m,Cm]\)，\(0<c<C<\infty\) 固定，\(m\to\infty,\ m/\sqrt\beta\to0\)，\(N=\prod_i l_i\)。按 [CONSTANT (C1)](CONSTANT.md) 取 \(d,z,n,u_{\mathfrak g},C_{\mathfrak s}\)。取 [WICK §1](../variance62/WICK.md) 的每点高斯收缩 \(c_G^{(1)}\)，普通周期实标量 Laplace 算子记 \(\Delta_l\)，略去其唯一零模。置
\[
 \begin{split}
 f_\beta^\circ&=3\log j_G+\tfrac{3d}2\log(2\pi/\beta)+c_G^{(1)}/\beta,\\
 H_\beta&=(d/2+z)\log\beta+u_{\mathfrak g}\log\log\beta,\\
 C_G&=\log\!\big(j_G\,\mathrm{vol}(Z(G))^4(2\pi)^{-3d/2} C_{\mathfrak s}\big).
 \end{split}
\]
则
\[
 \boxed{\quad
   \log Z^{\rm raw}_\beta(l)
       =N f_\beta^\circ-d\log\det{}'\Delta_l
                +\tfrac d2\log N+H_\beta+C_G+o_{c,C}(1).
   \quad}                                                          \tag{C7}
\]
固定任意长宽比后，上式没有依赖该比的未知常数。误差不声称能在长宽比任意增长时保持小。整个主项由 [CENTRE (C4)](CENTRE.md) 的像给出，故该像的原概率趋于一。以下先复核长宽比与概率，再算该像的精确体积和余图的总上端。

## 1　先固定长宽比

令 \(r\) 为不超过 \(c m\) 的最大二幂，则 \(r\asymp m\)。取固定二幂 \(B\ge 2C/c\)，于是 \(r\le l_i\le Br\)。本节常数可依赖 \(B\) 和固定图。各图固定之后 \(\beta\) 才趋于无穷。说明从 \([r,2r]\) 的已有证明到 \([r,Br]\) 需要的修改。

* **覆盖率。** 取 \(\tau=\beta^{-1/2}\)，\(M=(r\tau)^{-1/2}\to\infty\)，\(\tau_*=M\tau\)，则 \(r\tau_*\to0\)。把 [TRANSPORT](../spatial-maxwell66/TRANSPORT.md) 的提升盒半径中 \(m\) 换成 \(Br\)，考察所有该盒内轴矩形。每条边分成当前周期半长以内的 \(O_B(1)\) 条，边界乘积用共轭和三角不等式。对各小矩形 [PERIMETER (52)](../spatial-maxwell66/PERIMETER.md) 的两旁轴至少为 \(r\)，超过所需的 \(\lceil\sqrt{Br}\rceil\)。取 \(p=\lceil C_1\log(2r)\rceil\) 足够大并对 \(O_B(r^6)\) 个矩形取并集，得 [REFINED (60)](../spatial-maxwell66/REFINED.md) 第一行以 \(\tau\) 成立，失败率 \(o(1)\)。第二行的 \(s\le r\) 二进和仍有期望 \(O_B(\tau^2)\)，由八次矩、Jensen 和 \(\sum_s s^{-1}\le 2\) 得出。用 Markov 把平方上端放到 \(C_B\tau_*^2\) 后，失败率 \(O_B(M^{-2})=o(1)\)。只放宽确定性事件的阈值，原概率未变。
* **从提升到周期。** [REFINED §1–2](../spatial-maxwell66/REFINED.md) 的框架递推以 \(Br,\tau_*\) 代入，固定 \(\alpha=1/4\)。\(Br\) 仍为二幂，\(\sum_s s\tau_*(Br/s)^\alpha=O_B(r\tau_*)=o(1)\)。提升盒内连接任两所需点只走固定段数。回到周期时，每点的副本个数 \(O_B(1)\)，分割权邻差 \(O_B(1/r)\)，同点副本比较至多 \(O_B(1)\) 次周期变换。故 (37) 的误差为 \(O_B(r\tau_*)\)，(38) 的任意长 \(u\le Br\) 的段差为 \(O_{a,B}(u\tau_*(Br/u)^\alpha)\)。[RECT §3](../variance62/RECT.md) 的有限图由精确交换四元组的紧性给出，允许每张先取任意固定小半径。令 \(b_i^0=B_i^0/l_i\)，最短周期至少 \(r\)，故交换子仍为 \(O_{a,B}(\tau_*/r)\)。[REFINED (61)](../spatial-maxwell66/REFINED.md) 只需用于 \(s\le r\) 的方形和各轴整圈，段长均不超过 \(Br\)。
* **小球选规。** [SHELLS (41)–(44)](../spatial-maxwell66/SHELLS.md) 的频段按 \(s\le r\) 分，最低壳的非零频率下端改成 \(c_{a,B}/r\)。各周期像和仍由 \(r\) 控制，归一 Young 因子 \(N^{1/8}\le B^{1/2}r^{1/2}\)，递归分盒的长宽比上端依赖 \(B\)。于是 \(Y=r\|y\|_{8,\rm av}\) 满足
\[
   Y\le C_{a,B}r\tau_*+C_{a,B}(Y+d_a)^2,\qquad
   r|b|_*\le d_a/4+C_{a,B}(r\tau_*+Y).
\]
   此处先要求 \(r|b|_*\le d_a\) 且 \(B d_a\) 小于各共轭轨道管半径，\(\|y\|_4\le B Y\)。由连续性和同一选常数次序，在概率 \(1-o_{c,C}(1)\) 上进入有限张固定图内部。可以把整个低模范围改写成 \(m|b|_*<a_0\)，任何指定小的 \(a_0>0\) 可由先缩小 \(d_a\) 得到。中心基点图都预先取在 (C4) 的范围以内。
* **核和高模。** [FOURIER (9)–(16)](../variance62/FOURIER.md) 中非零频率下端为 \(c_{a,B}/r\)，最低半壳外按原连续符号处理。球 \(\kappa\le s\) 中的点数至多 \(C_{a,B}N s^4\) 于 \(s\ge c_{a,B}/r\)，最近提升的直径 \(O_B(r)\)，每一周期像的间隔至少 \(r\)。因此核的分壳、固定格差、各阶逆幂求和及 [DET (E2)](../current-audit67/DET.md) 的光滑截断均保持原幂次。标量带质量 Sobolev 用最短周期 \(r\)。图半径先取到 \(C_a|b|_*\ll c_{a,B}/r\)，故逐频椭圆性、[体积微分](../variance62/VOLUME.md)、[高模势 Hessian](../variance62/STEIN.md) 不变。由此 [MASS (H1)](../current-audit67/MASS.md)、[SQUARE](SQUARE.md)、[GHOST](GHOST.md)、[WARD](WARD.md) 及 [OUTPUT](../spatial-pressure68/OUTPUT.md) 到 [TRIAL](../spatial-pressure68/TRIAL.md) 中每处使用的几何常数都可换成固定 \(a,B\) 的常数。特别地 \(N\asymp_B r^4\)，速度算子六次矩的上端 \(C_{a,B}Nr^2=O_{a,B}(r^6)\)。这些局部积分估计始终使用实际的 \(\tau\)。

由此对每张固定图，令 \(k\) 为共同中心化子的 Lie 代数维数。按 [WICK (42)](../variance62/WICK.md) 的真实高模积分，有
\[
 \begin{split}
 \log\mathscr I_a(b)
   =&\ \tfrac{3dN-3k}2\log(2\pi/\beta)
         +N c_G^{(1)}/\beta-\tfrac12\beta N f_b^2\\
    &+\log|\det M_b(0)|-\tfrac12\log\det D_b+o_{a,c,C}(1).
 \end{split}                                                       \tag{C8}
\]
误差对图内 \(b\) 一致。若 \(r\ge\beta^{1/4}\)，由 [TRIAL §3](../spatial-pressure68/TRIAL.md) 和 [MASS (H1)](../current-audit67/MASS.md)，误差至多
\(C_{a,B}(N/\beta^2+N/(r^2\beta))=o(1)\)。
若 \(r<\beta^{1/4}\)，直接用 [SHARP (66)–(67)](../spatial-maxwell66/SHARP.md)，两项即使各乘 \(\log(2r)\) 并另加 \(\beta^{-2}\) 仍趋于零。故没有要求 \(m\) 相对 \(\beta^{1/4}\) 的额外下端。

## 2　中心图行列式保留到常数项

在 (C4) 中 \(b=X/m,\ X\in\mathfrak s^4\)，\(k=d\)，所有扭转字符平凡。写 \(\ell=\log(2m)\)，\(\nu=N/m^4\in[c^4,C^4]\)。有
\[
 \log|\det M_b(0)|-\tfrac12\log\det D_b
   =-d\log\det{}'\Delta_l+
           O_{c,C}\big(|X|_*^2+N f_b/m+N f_b^2\ell\big).
                                                                   \tag{C9}
\]
具体地，[DET §1](../current-audit67/DET.md) 先把左式换为 \(-\log\det\Delta_b\)，付后两项。在该文 §3 的背景平移中保留全部 \(|X|_*\) 次数。普通零背景项就是 \(d\log\det{}'\Delta_l\)。一次项为零，可用网格反号对称或 \(\mathrm{Tr}\operatorname{ad}b_i=0\)。二、三、四次的对称项按 (E2) 分别至多 \(C_{c,C}|X|_*^j\)，非交换项总计至多 \(C_{c,C}N f_b^2\ell\)。逐频五次起尾为 \(O_{c,C}((|X|_* /(m\kappa))^5)\)，求和至多 \(C_{c,C}|X|_*^5\)。这给 (C9)，未把标量行列式自身的形状常数略去。

另由指数差的积分公式和
\((e^{\operatorname{ad} b_i}-I)b_j=(I+O(|b_i|))[b_i,b_j]\)，有
\[
             N f_b^2=\nu Q(X)(1+O_{c,C}(m^{-1})).
\]
更确切地两侧夹在该相对误差内，包括 \(Q=0\)。令 \(\epsilon=m/\sqrt\beta=o(1)\)。在 (C9) 对 \(N f_b/m\) 用
\[
    C_{c,C} N f_b/m\le \epsilon\beta N f_b^2+
                       C'_{c,C}N/(\epsilon\beta m^2)
                    = \epsilon\beta N f_b^2+o_{c,C}(1).
\]
另有 \(\ell/\beta=o(1)\)。因此 (C8) 的低模依赖夹在
\[
  \exp\!\left(-\tfrac12 \beta\nu(1\mp\eta)Q(X)
                          \ \pm C_{c,C}|X|_*^2\ \pm o_{c,C}(1)\right)
\]
之间，其中上符号给上端，\(\eta=O_{c,C}(m^{-1}+\epsilon+\ell/\beta)\to0\)。在两个积分里都可按 [CONSTANT (C2)](CONSTANT.md) 取 \(b=\beta\nu(1\mp\eta)\)。因 \(X\to0\) 依概率成立且 \(|X|_*\) 有界，额外指数 \(\exp(\pm C_{c,C}|X|_*^2)\) 的归一平均趋于一。两边的低模积分故同为
\[
      (1+o_{c,C}(1))(\beta\nu)^{-n}(\log\beta)^{u_{\mathfrak g}}
                         C_{\mathfrak s}.
\]

代入 [CENTRE (C6)](CENTRE.md)，把 \(j_G^{3N}\)、\((2\pi/\beta)^{3dN/2}\)、\(\exp(Nc_G^{(1)}/\beta)\) 和普通行列式提出，余因子为
\[
 (1+o_{c,C}(1))\,j_G\mathrm{vol}(Z(G))^4\,
 N^{-d/2+z}(\sqrt N/m)^{4n}(\beta/2\pi)^{3d/2}
                   (\beta\nu)^{-n}(\log\beta)^{u_{\mathfrak g}} C_{\mathfrak s}.
\]
因 \(N^{-d/2+z}(\sqrt N/m)^{4n}\nu^{-n}=N^{d/2}\) 且 \(3d/2-n=d/2+z\)，得到 (C7) 右端恰为 \(\log Z_{\mathcal C}\) 加 \(o_{c,C}(1)\)。这已经单独证明所述原配分下端，无需任何非中心图的重数信息。

## 3　余图只贡献相对小量

对有限名单中的非中心四元组 \(a\)，令 \(\mathfrak h\) 为共同中心化子 Lie 代数。按 [LOW §1](../current-audit67/LOW.md) 只除去常值稳定子的单位分支，其全部像的原积分至多
\[
      C_{a,c,C}\,j_G^{3N} N^{-k/2}
          (\sqrt N/m)^{4k}\int_{\mathfrak h^4,\ |X|_*<a_0}
                                     \mathscr I_a(X/m)\,dX .
\]
把 (C8) 与 [DET (E1)](../current-audit67/DET.md) 合并，\(N f_b/m\) 与 \(N f_b^2\ell\) 用第 2 节的吸收。同一图内有 \(N f_b^2\ge c_{a,c,C}Q(X)\)。由
\(N^{-k/2}(\sqrt N/m)^{4k}m^{-2k}=O_{c,C}(1)\)
及 [ZERO (D3)](../current-audit67/ZERO.md)，该图总量至多
\[
     C'_{a,c,C}\exp\!\big(N(f_\beta^\circ-d I_\infty)\big)
        \beta^{\gamma_{\mathfrak h}}(\log\beta)^{u_{\mathfrak h}} .
\]
普通标量式 \(\log\det{}'\Delta_l=N I_\infty+2\log m+O_{c,C}(1)\) 见 [DET (E2)](../current-audit67/DET.md)。故按 [CONSTANT (C3)](CONSTANT.md) 以上各图都是 \(o_{c,C}(Z_{\mathcal C})\)。非连通稳定子只可能增加此上端中的有限重数。没有使用交换四元组的全局环面参数化。

所有中心图的像合在一起已包含于 \(\mathcal C\)，只计一次。由第 1 节覆盖率，
\[
    Z_{\mathcal C}\le Z^{\rm raw}_\beta,\qquad
        (1-o_{c,C}(1))Z^{\rm raw}_\beta
                    \le Z_{\mathcal C}+o_{c,C}(Z_{\mathcal C}).
\]
这完成 (C7)。此处只需概率趋一。若对稀有事件作逐标签小球估计，还要把漏失压到相应负幂，不能直接删去其余图。

## 4　两种归一检验

* 对标准 \(U(1)\)，\(j_G=(2\pi)^{-1},\ \mathrm{vol}(Z(G))=2\pi,\ C_{\mathfrak s}=1\)。故 \(H_\beta=\tfrac32\log\beta,\ C_G=\tfrac32\log(2\pi)\)。
* 对标准二维表示的 \(SU(2)\)，归一实内积给 \(\sigma=2\)，群为半径一的单位三球面，\(\mathrm{vol}(G)=2\pi^2\)，中心有两点。故 \(C_{\mathfrak s}=\pi^6/8,\ H_\beta=\tfrac32\log\beta+\log\log\beta,\ e^{C_G}=\pi^4/(2\pi)^{9/2}\)。若 \(G=SU(q),\ q\ge3\)，则 \(z=u_{\mathfrak g}=0\)，中心贡献 \(q^4\)，其余常数由有限的四矩阵积分给出。
