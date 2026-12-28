# 不用短素数窗口的长方盒下端

在 [NESTED](NESTED.md) 的相同条件下，以最短空间边为单位，三边重新排序成
\[
            1=X_1\le X_2\le X_3=R,\quad 1\le R\le m^\kappa,\qquad 0<\kappa<1/5,
            \qquad s=1/m,\quad L=\log m.
\]
假设 \(K\le m^B\)，存在非零动量且这批最小能量满足 \(s E_0\le A L\)。对固定的 \(A,B>0\) 有
\[
 \boxed{\qquad M_s e^{sE_0}\gg_{A,B,\kappa}
                      \frac{m^3}{R^6 L^{12}} .\qquad}              \tag{E1}
\]
这里 \(K\) 是全体普通热迹，\(M_s\) 只计非零动量。\(R=1\) 时本页也给出立方盒的另一种选模，完全省去短素数窗口。

用原 [RECT (27)](../physical-prime92/RECT.md) 的参考长度和参数 \(m_0,H\) 表示时，
\(m\ge m_0(\log m_0)/H,\ R\le(H/\log m_0)^2\)。当 \(H\le m_0^{1/450}\) 时 (E1) 给
\[
              M_s e^{sE_0}\gg_{A,B}m_0^3(\log m_0)^3 H^{-15}.
\]
这一步只需将固定 \(A,B\) 放大到吸收 \(\log m_0/\log m\) 的比值。

## 1　压缩半径和原点

另固定 \(\delta>0\)。在 \(1+\delta\le u\le L,\ t=u/m\) 上记 \(D=uL,\ G=H_0 D^4 R^2\)，\(H_0\) 为充分大固定数。由[第 89 轮初等素数估计](../physical-seed89/LINEAR.md)选小模
\[
               m/(16uG)\le p\le m/(uG),\qquad Y=pt.
\]
先固定旧时间 \(t\)，本页的 \(w\) 在 [NESTED 第 1 节](NESTED.md) 的同一窗 \(I\) 上取 \(e^{-t(E_i-E_0)}\)。记 \(N=\|w\|_2\ge1,\ M=\sum w,\ W=P_p w,\ Z=M p^{-3/2}\)。旧窗外非零动量总权仍至多 \(m^{-50}\)。旧 (P1) 给 \(|n_{i,k}|\ll m X_k L\)。每个非零整数点至多被一个候选 \(p\) 同时整除，因 \(p^2\gg_{H_0}m^2/(L^{18}R^4)\gg mRL\)。候选数至少常数乘 \(m/(D G)\)，故可选定 \(p\) 使
\[
               \sum_{p\mid v_1,v_2,v_3}w(v)^2=o(N^2).
\]
这里在未折叠的真整数点上求平方和。下文在两张模表上都**整块删去同时被 \(p\) 整除的点**。在模 \(p\) 上只删除原点，\(W\) 指这样删除后的表，故仍有 \(\|W\|_2\ge(1-o(1))N\)。在模 \(q\) 上须删掉一整族点。为什么删除不影响所用的行频等式，见第 2 节。这样就无需支付模原点的折叠费用。

压缩第 \(j\) 根到 \(Y\)，新时长 \(X_j/p\)。沿 [RECT 第一节](../physical-prime92/RECT.md)，首指数与实支比较中的关键比率为
\[
       \frac{m X_j(Y-1/m)}{p(X_j-1/m)}
                 =u-\frac{X_j-Y}{p(X_j-1/m)}\ge u-2/p .
\]
故取小误差仍是 \(O(L/p)\) 的相对增量，取 \(d=(1+u)/2\)，新盒在短时间 \(X_j/(pd)\) 的热迹至多 \(2K\)，因 \((u-2/p)/d\ge1\)。压缩后第 \(k\) 根长度为 \(\ell_k=X_k\) 若 \(k\ne j\)，\(\ell_j=Y\)。可保留
\[
     |n_{i,k}|\le C pD\,\ell_k/X_j
       \quad\Longrightarrow\quad
     |n_{i,k}|\le R_k=C pD X_k,\qquad |n_{i,j}|\le b_j=CpD Y/X_j ,        \tag{E2}
\]
所丢新热权乘 \(e^{tE_0}\) 后至多 \(m^{-40}\)。常数 \(C\) 独立于 \(H_0\)。

具体地，沿 [NESTED 第 1 节](NESTED.md) 先删 \(X_j E_i'/(p d)>C_2 L\)，总费用至多 \(4K e^{uAL-(d-1)C_2L}\)。在保留下来的新盒固定能窗里，按第 \(k\) 根作单位时
\[
             m'_k=p d\ell_k/X_j\gg_{H_0}m/(D^8R^5),\qquad
                         m'_k\le C m R .
\]
固定 \(\kappa<1/5\) 保证 \(\log m'_k\asymp_\kappa L\)。因此 [MOMENTS (P1)](../physical-prime92/MOMENTS.md) 直接给 (E2)，无须增长阶数的插值。后文常数亦可依赖 \(\kappa,\delta\)。

## 2　大模数只在一根轴上使用

记
\(V={\bf1}_{c\ne0}P_p(w{\bf1}_{\{\exists k,\ |v_k|>R_k\}})\)。
要证 \(\|V\|_2\gg N\)。反设沿某列 \(\|V\|_2=o(N)\)。由非负性及已删真整数点的平方和上端，原整数盒外的范数亦为 \(o(N)\)。按原整数向量中达到最大绝对值的首个坐标 \(k\) 将盒内未删点分成三组，至少一组范数 \(\ge N/2\)。取此组的 \(k\)。每一点都可以选 \(j\ne k\) 使其横行 \(A_j\not\equiv0\bmod p\)。若仅有一个坐标模 \(p\) 非零，选择与它及 \(k\) 都不同的轴即可。将此组再按两种可能的 \(j\) 分配，选出固定 \(j\) 的一组，范数至少 \(N/(2\sqrt2)\)。只要求这根轴有同盒模逆式。

置 \(F=X_j/(pt)\in[G X_j,16 G X_j]\)。可选整数 \(a\) 满足
\[
      F(1-L^{-2})\le a\le F,\qquad
                  \sum_{\ell\mid a,\ \ell\ {\rm prime}}\ell^{-1}=o(1).
                                                                    \tag{E3}
\]
事实上令 \(J=\lfloor\log\log F\rfloor\)，取 \(Q\) 为不超过 \(J\) 的素数之积。由 \(Q\le J^J\le F^{1/8}\)，窗口中 \(a\equiv1\bmod Q\) 的数目 \(n\gg F^{7/8}/L^2\gg F^{3/8}\)，末式用 \(F\ge L^4\)。对每个素数 \(\ell>J\)，被它整除的比例至多 \(1/\ell+1/n\)。故 (E3) 的和在这列上的平均至多 \(1/J+O(\log F/n)=o(1)\)。特别可取 \(a\) 为奇数。

令 \(q=ap,\ t'=X_j/q\)，此时 \(1\le t'/t\le1+O(L^{-2})\)。窗 \(I\) 上的平移后热权变化是 \(1+O(1/L)\)，窗外非零动量权只会减小。由于 \(p\mid q\)，模 \(q\) 上删去全部同时被 \(p\) 整除的点后，来自外部的范数至多 \(\|V\|_2+m^{-50}=o(N)\)。又
\[
                     \max R_k/q\ll D R/G\ll D^{-3}.
\]
故内盒点在模 \(q\) 不混叠，删去上述整族点后的非零动量表的范数为 \((1+o(1))N\)，已选组仍有至少 \((1/(2\sqrt2)-o(1))N\) 的范数。

沿轴 \(j\) 作行频变换，只在 \(A_j\not\equiv0\bmod p\) 的横行使用等式。整行从未被删过，且可逆 \(d\bmod q\) 保持这一行集，因为 \(p\mid q\)。不可逆的频率落入 \(\ell\mid d\) 的并，\(\ell\) 遍历 \(q\) 的不同素因子。由 [NESTED 第 2 节](NESTED.md) 的等差列投影，在内盒上的相对平方费用至多
\[
       \sum_{\ell\mid q,\ \ell\ {\rm prime}}(\ell^{-1}+2R_j/q)=o(1).
\]
第一项由 (E3) 及 \(1/p=o(1)\)，第二项用不同素因子数至多 \(\log_2 q=O(L)\)。外部一次按总投影范数支付即可。沿 [SHEARS (17)](../physical-prime92/SHEARS.md) 的证明，限制到这些横行后可逆部分仍为置换，补回行频后的右端由删后表的相位平方和上控。剪切不改变横行。在所选组上将 \(k\) 加到 \(j\) 的倍数取 \(3,6,\ldots,30\)，十个固定剪切的范数误差均为 \(o(N)\)。没有绕回，斜率区间互不交，十个像的总平方权至少为 \((10/8-o(1))N^2\)，与总范数矛盾。故 \(\|V\|_2\gg N\)，隐常数可取绝对。

## 3　按各根的真实宽度估八块

令 \(\mathcal T_j=\{z:|\widetilde z|\le b_j\}\)，
\[
        \gamma_j=|\mathcal T_j|/p\ll D/(GX_j)+1/p,\qquad
                       \gamma=\max\gamma_j .
\]
模 \(p\) 原点也只在 \(A_j=0\) 的横行，故去原点后的表可原样沿用 [NESTED (N6)](NESTED.md) 的 \(D_j,e_j\)，本页将 \((\sum_j\|e_j\|_2^2)^{1/2}\) 记为 \(E\)。记 \(W_J\) 为模 \(p\) 表在窄坐标集恰为 \(J\subset\{1,2,3\}\) 的块上的范数。与 (N7)–(N9) 相同，直积块减行均值给 \(W_\varnothing\ll Z+E\)，且
\[
 \begin{split}
      \|V\|_2&\ll Z+E+\sqrt\gamma\|W\|_2,\\
      W_J&\ll l_J N+E+\sqrt\gamma\|W\|_2
                                         \quad(J\ne\varnothing).
 \end{split}
\]
其中折叠倍率可按未变窄的真坐标分别计算，取
\[
   l_\varnothing=1,\quad l_{\{j\}}=D\sqrt{X_k X_l},\quad
   l_{\{j,k\}}=\sqrt{D X_l},\quad l_{\{1,2,3\}}=\sqrt{DR},
                     \qquad \{j,k,l\}=\{1,2,3\}.
\]
最后一块允许一根坐标因零横向行而不受窄界。先吸收 \(\sqrt\gamma\|W\|_2\) 得 \(\|W\|_2\ll Z+E+DRN\)。由 \(\sqrt\gamma D R=o(1)\) 和第 2 节，得到
\[
                  N\ll Z+E,\qquad W_J\ll l_J(Z+E).
\]

关键是保持 \(j\) 的宽度。对 \(J\) 不含 \(j\)，(N11) 的该块费用除以 \((Z+E)^2\) 后至多常数乘
\[
   \sqrt{\gamma_j}\,l_J l_{J\cup\{j\}}+
                         \gamma_j l_{J\cup\{j\}}^2 .
\]
最贵的是 \(J=\{k\}\)，此时
\[
 \sqrt{\frac{D}{GX_j}}\,
               D\sqrt{X_j X_l}\sqrt{D X_l}
                        =D^2 X_l/\sqrt G\le H_0^{-1/2}.
\]
\(J\) 为空或有两个坐标时，第一项中不含 \(1/p\) 的部分至多 \(D^{3/2}R/\sqrt G\)。全程可把 \(1/p\) 吸收到 \(D/(G X_j)\)，因为 \(G X_j/(pD)\ll_{H_0} D^8 R^5/m=o(1)\)。第二项至多常数乘 \((D/G)D^2 R^2=o(1)\)。(N6) 的取小误差亦然，由 \((L/p)D^2R^2\ll_{H_0} D^7R^4/m=o(1)\) 即得。于是先取 \(H_0\) 大，再取 \(m\) 大，得 \(E\le(Z+E)/2\)，从而 \(N\ll M p^{-3/2}\)。

故 (N1) 右端仅增加 \(R^6\) 的因子，因为
\(p^{-3}\ll u^{15}L^{12}R^6/m^3\)。用同一真实长方盒，保持 \(E_0,R\) 不变，加倍时长直至 \(u\asymp L\) 即得 (E1)。上述过程每次只压缩一根轴，未要求任意两根原边长之比为有理数。

## 4　任意固定稍晚时长上的平方和

在固定 \(1+\delta\le mt\le C\) 上，无须预先假定 \(E_0\) 的上端。记 \(\nu_t(v)=\sum_{\mathbf n_i=v}e^{-t E_i}\)。对任意固定 \(J>0\)，有
\[
 M_{2t}\le\sum_{v\ne0}\nu_t(v)^2
   \ll_{\delta,C,J,B,\kappa}\frac{R^6L^{12}}{m^3}M_t^2+m^{-J}.
                                                                    \tag{E4}
\]
若 \(M_t\le m^{-J/2}\)，右端的末项就够。否则 \(M_t\le m^B e^{-(mt-1)E_0/m}\)，故 \(E_0/m\le (B+J/2)L/\delta\)。把第 3 节的平方和上端除以 \(e^{2tE_0}\) 即得。立方盒 \(R=1\) 时，(E4) 将 [SPREAD (19)](../physical-prime92/SPREAD.md) 中的对数幂从 63 降到 12。
