# 双失败后还能认出中心号吗

2026-12-17，EW76–86。沿 [EW4–8](ENDPOINT.md)、[EW31–32](WINDOWS.md) 和 [EC57–61](../physical-echo174/ROOTS.md)。这里用同一原圆的一张对径片区别两种物理根。得到的公共根有**严格正的校准后指数**，而且可以要求带符号的重叠总和大。能量仍按原首根归零。

## 1　只读双失败样本上的一张片

沿 EW31，取 EW32 的 \(S\)，记 \(N=|S|\asymp X\)。也可在 EW6 后只按静态读数选 \(N\asymp X\) 个号，要求
\[
 \gamma_j(dv)=X_c\,\rho\{B=j,\ Y_-=Y_+=1,\ V\in dv\},\qquad
                  c/X\le a_j:=\gamma_j(1)\le K/X .
 \tag{EW76}
\]
此处 \(\gamma_j(1)\) 表总质量。EW32 保证存在这类集合，取空报告即可。以下证明只用 EW6、EW76 和同史热表。令
\[
 \begin{gathered}
 b_j=\sqrt{d\gamma_j/dv},\quad
 \mu_j=\gamma_j/a_j,\quad
 \mathcal A_S=\frac1N\int\left(\sum_{j\in S} b_j(v)\right)^2dv,\\
 \overline H=\frac1{N^2}\sum_{j,k\in S}
                 \int\sqrt{d\mu_j\,d\mu_k},\qquad
 \mathcal A_S\asymp\overline H .
 \end{gathered}\tag{EW77}
\]
\(dv\) 为原片底测度。最后一项按 \(N\asymp X,\ a_j\asymp1/X\) 逐项比较。归一律 \(\mu_j\) 是给中心号及双失败后的一张完整原片。它不要求两份原场上读数对齐。

**结论。** 沿任一所取子列，下列三件事等价。常数均可沿子列固定，根按每一格重选。

1. \(\liminf\mathcal A_S>0\)。等价地，有固定正比例的中心号对 \(j,k\) 在上述单片上即使作最优等先验二元判断，错率仍有同一正下端。
2. 对某些固定 \(h>0,\ R<\infty\)，有一条零空间动量单位本征向量 \(e\)，其校准指数 \(\lambda\ge-R,\ |\lambda|\ge h\)，且
   \(c_*/\sqrt X\le|\langle e,f_j\rangle|\le K_*/\sqrt X\)
   在至少 \(c_*X\) 个 \(j\in S\) 上成立。这是 EC58 的公共根。
3. 有某个固定 \(h'>0\) 及一条零空间动量单位本征向量 \(e'\) 满足
\[
        \boxed{\qquad
             \lambda'\ge h',\qquad
             \left|\sum_{j\in S}\langle e',f_j\rangle\right|
                                    \ge c'\sqrt X .
        \qquad}\tag{EW78}
\]
   用 \(f_j\ge0\) 的选向。可以在任一预选的实正交本征基中找 \(e'\)。在 EC58 只找到负偏移的公共根时，EW78 还迫使另有正偏移的公共根。

对第一项的二元说法，亲和 \(H\) 和错率 \(e_*=(1-\operatorname{TV})/2\) 满足 \(2e_*\le H\le2\sqrt{e_*(1-e_*)}\)。下端逐点用较小密度，上端对较小与较大两个密度的平方根用 Cauchy。对角对只占 \(1/N\)，故固定正比例的说法等价。

## 2　从非负核到带符号的谱差

令 \(F:\mathbb R^S\to L^2\) 的列为 \(f_j\)，\(B_\times\) 的列为 \(b_j\)，\(z=N^{-1/2}(1,\ldots,1)\)。由 EC9，\(FF^*\preceq K P_0W_{2\sigma}\)，故 \(\|F\|_{\rm op}\le K\)，每列都在零空间动量。与 EW5、7 同一片测度下，
\[
 b_j(v)=\|N_j(\cdot,v)\|_2,\quad
 \big\|b_j-\big(\nu_j^2 W_t f_j-\nu_j^{32}W_\delta f_j\big)\big\|_2
                                          \le K/X .
 \tag{EW79}
\]
第一式是给定 \(\xi,V\) 后两侧相同且独立的精确积分。第二式用 EW6 的两个秩一替换，对每个 \(v\) 用范数的反三角。这里 \(\nu_j^2 W_t f_j-\nu_j^{32} W_\delta f_j\ge0\) 逐点，理由同 EW8。若只知道核在算子序上非负，就不能省去绝对值。

置 \(\Delta=W_t-W_\delta\)。EW79 的误差逐列平方求和为 \(O(1/X)\)。另两笔误差为 \(W_t F\) 和 \(W_\delta F\) 各右乘一个范数 \(O(X^{-1/2})\) 的对角阵，故
\[
 \|B_\times-\Delta F\|_{\rm op}\le K/\sqrt X,\qquad
 \left|\sqrt{\mathcal A_S}-\|\Delta Fz\|\right|\le K/\sqrt X .
 \tag{EW80}
\]
只用 \(W_\delta\) 算子范数有界，不把它换成单位。零根与 \(F\) 正交。写
\(r(\lambda)=e^{t\lambda}-e^{\delta\lambda}\)。
因 \(t-\delta=30d\) 有固定正下端，\(r\) 与 \(\lambda\) 同号，在第 2 项的固定窗上 \(|r|\ge c_{h,R}\)。对任一单位物理根 \(e\)，逐列内积并用 \(b_j\ge0\) 得
\[
 \frac{|r(\lambda)|}{\sqrt N}
       \sum_{j\in S}|\langle e,f_j\rangle|
 \le\frac1{\sqrt N}\sum_{j\in S}|\langle e,b_j\rangle|+K/\sqrt X
 \le\langle |e|,B_\times z\rangle+K/\sqrt X
 \le\sqrt{\mathcal A_S}+K/\sqrt X .
 \tag{EW81}
\]
第一步的误差用 EW80 的伴随算子与 \(\ell^1/\sqrt N\le\ell^2\)。这已证 2 推 1，不允许用根分量的符号抵消原片上的非负亲和。

反向令 \(g=Fz\ge0\)，\(w_i=|\langle e_i,g\rangle|^2\)，\(\sum_i w_i\le K\)。因为 \(B_\times z\ge0\)，
\(\sum_i r(\lambda_i)w_i=\langle g,\Delta g\rangle\ge-K/\sqrt X\)。
又 \(|r|\le K\) 且 \(\lambda>0\) 时 \(r(\lambda)\le K\lambda\)。所以
\[
 \boxed{\quad
 \mathcal A_S
    \le K\left[X^{-1/2}+\sum_{\lambda_i>0}r(\lambda_i)w_i\right]
    \le K\left[X^{-1/2}+\lambda_{\max}\right],
 \qquad
 \lambda_{\max}=\log\frac{\operatorname{Tr}T_1}{\operatorname{Tr}T_2}.
 \quad}\tag{EW82}
\]
确实 \(\sum r_i^2 w_i\le K\sum |r_i|w_i\)，负部的绝对一阶和最多比正部多 \(K/\sqrt X\)。\(\lambda_{\max}\) 用本工作方盒首根归零的传递 \(T\)，包含真空。由 1，先取 \(h'>0\) 小，使 \(0<\lambda_i<h'\) 的正部至多支付下端的一半。由 EC59，其余正根只有固定有限个，故某个 \(w_i\ge c'>0\)，即 EW78。

最后在 EW78 选实根方向使总和为正。设 \(s_j=\langle e',f_j\rangle\)。低于 \(a/\sqrt X\) 的正项总和至多 \(Ka\sqrt X\)，高于 \(D/\sqrt X\) 的正项总和至多 \(K\sqrt X/D\)，后者用 \(\sum s_j^2\le K\)。先取 \(a\) 小，再取 \(D\) 大。中间段必须有 \(cX\) 项，且与总和同号。证得 3 推 2，三项等价。

## 3　另一支的名单和正负小根

令 \(\mathbb P_\times\) 是给 \(B\in S,\ Y_-=Y_+=1\) 的原条件律，取
\(\pi_j^\times(v)=\mathbb P_\times(B=j\mid V=v)\)。
写 \(a_*=\sum_j a_j\asymp1\)。则
\[
      \frac{\mathcal A_S}{a_*}
       = E_\times\frac{(\sum_{j\in S}\sqrt{\pi_j^\times(V)})^2}{N}.
 \tag{EW83}
\]
因此 \(\mathcal A_S\to0\) 当且仅当存在逐片可测名单 \(\mathcal L(V)\subseteq S\)，其最大长度是 \(o(X)\)，且
\[
                   \mathbb P_\times(B\in\mathcal L(V))\to1 .
 \tag{EW84}
\]
确实取概率最大的 \(k\) 项，尾质量至多 \((\sum\sqrt{\pi_j^\times})^2/k\)，用第 \(k+1\) 项的平方根界即可。取 \(k=\lceil N\sqrt{\mathcal A_S/a_*}\rceil\)。反向对名单内外分别用 Cauchy，EW83 右端至多 \(2k/N+2\mathbb P_\times(B\notin\mathcal L)\)。若第一项的亲和有正下端，即使 \(k=c_0N\) 且 \(c_0\) 为足够小的固定常数，也要漏掉固定正概率。对最大的 \(k\) 项以外每项概率至多 \(1/k\)，故此时 \(H_\times(B\mid V)\gtrsim\log X\)。没有把名单长度 \(o(X)\) 说成有界。

若 \(\mathcal A_S\to0\)，EW81 使 EC58 在 \(S\) 上的每个固定窗最终失败。更直接地，EW76 给
\(c_j=a_j/(X_cT_j)-q_j^2\asymp1/X\)，故 EC46、67 在 \(L\ge X\) 时给 \(v_j\asymp1/X\)。对每个固定窗，EW81 与
\(|\langle e_i,f_j\rangle|\le K_h/\sqrt X\)
使 EC57 的中段费用趋零。这里逐项上端由 EW79 取内积得到
\[
 |\nu_j^2 e^{t\lambda_i}-\nu_j^{32}e^{\delta\lambda_i}|\,
                  |\langle e_i,f_j\rangle|
      \le \|b_j\|+K/X\le K/\sqrt X .
\]
固定窗 \(-R\le\lambda_i,\ |\lambda_i|\ge h\) 时左系数有固定正下端，常数可依赖 \(h,R\)。先取 \(R\) 大压低 EC57 尾，再固定任意小的 \(h>0\) 作以上比较。按 [EC60–61](../physical-echo174/ROOTS.md) 有一列 \(h_k\downarrow0\) 与所取物理子列使
\[
  \sum_{\mathbf m_i=0,\ |\lambda_i|<h_k}\lambda_i^2\ge c,\qquad
  \#\{\mathbf m_i=0,\ 0<\pm\lambda_i<b_0\}\ge c'/h_k^2
     \quad\text{两个符号分别成立，任一固定 }0<b_0<1 .
 \tag{EW85}
\]
所以若工作圆的 \(\lambda_{\max}=o(1)\)，EW82 直接排除这一批号上的固定偏移公共根，迫使 EW84、85。反向若 EW1 另有零动量有界能窗的一阶绝对和上端，则不能有 EW84，必须有 EW78。二者同时出现时排除 EW31。这里没有证明原 Wilson 史满足这两个额外输入。EW78 也容许同时出现许多小根。

## 4　有理反查

[EW56–65](FLUX.md) 的两套四维权给相反答案，取全部 \(n\) 个号。在第一表，对 \(k\ne j\)，EW61、62 使 \(\mu_j(F(V)=k)\ge c/n\)。给总流后整面内部均匀，故任意 \(j,l\) 的亲和至少 \((n-2)c/n\)。第二表取唯一伙伴 \(j+n/2\)。每条臂失败时各有一张延长读面不等于 \(j\)，两张面之间经中心的弧上一定有读面等于 \(j\)。若 \(F(V)=j\)，另一条经过对径的弧也要回到 \(j\)，故至少四个不重叠的夹层各有一处非零散度。由给总和零的权分母至少一及
\(\sum_{r\ne0}k(r)\le K/(\mathcal V\sqrt n)\)，
四处以上的概率至多 \(K/n^2\)。给散度后的中心号概率至多 \(8/n\)。另对 \(k\notin\{j,j+n/2\}\)，EW60 的非对角元上端沿两段相乘，得 \(P^{(j)}(F(V)=k)\le K/n^{10}\)。所以第二表在双失败条件下，给 \(F(V)\) 报其唯一伙伴，漏率为 \(O(1/n)\)。由 EW83、84 的有限上端，
\[
  \mathcal A_{[n]}^{(1)}\asymp1,\qquad
  \mathcal A_{[n]}^{(2)}\asymp 1/n .
 \tag{EW86}
\]
第二式下端只用对角项。校准到 \(\operatorname{Tr}W_1=X_c\) 改动共同标量 \(1+O(1/n)\)。这些有理模型都能通过 EW63–65，EW77 却可把它们区别开。该区别使用完整对径片，其任意粗报告只会增大亲和。
