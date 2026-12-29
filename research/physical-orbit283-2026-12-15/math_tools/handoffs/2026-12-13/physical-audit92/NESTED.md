# 让压缩模数整除同盒模数

沿用 [第 92 轮的实表与限序](../physical-prime92/README.md)，空间立方边长为 1。这里的分母 \(q\) 允许合数，必须把缺失的 Fourier 行频另计。记
\[
 L=\log m,\qquad K=\mathscr Z(1/m)\le m^B,\qquad
 M_t=\sum_{\mathbf n_i\ne0}e^{-tE_i},\qquad
 E_0=\min_{\mathbf n_i\ne0}E_i .
\]
若存在非零动量编号，则由正热迹有限、整数重数知此最小值取得。固定 \(A,B>0\)，设 \(E_0/m\le A L\)。令
\(T_t=e^{tE_0}M_t\ge1\)。以下常数可依赖 \(A,B\)。另固定 \(\delta>0\)。对 \(1+\delta\le u\le L,\ t=u/m\)，有如下估计，隐常数亦可依赖 \(\delta\)
\[
 T_{2t}\le
 \sum_{v\ne0}\left(\sum_{\mathbf n_i=v}e^{-t(E_i-E_0)}\right)^2
       \ll \frac{u^{15} L^{12}}{m^3}\, T_t^2 .                     \tag{N1}
\]
因此，固定 \(\delta=1\) 时
\[
 \boxed{\quad M_{1/m}e^{E_0/m}\gg_{A,B}m^3 L^{-12} .\quad}        \tag{N2}
\]
若只要求 \(K\) 版本，凡 \(\mathbf n_i\ne0\) 均有 \(K e^{E_i/m}\gg m^3 L^{-12}\)，隐常数绝对。确实，\(K>m^3\) 或 \(E_0/m>3L\) 时立即成立，其余只需用 \(A=B=3\)。未给临界 \(K\asymp m^3\) 时的排除。

证明分成三步。先在两张嵌套模表间传递外部质量，再在小模上按窄坐标分成八块，最后取一列加倍的热时长。关键是把实频率落在窄段的坐标和模余类落在窄段的坐标分开。

## 1　选模与截断

置 \(D=uL\)。固定充分大的常数 \(H\)，其选择在第 4 节完成。按[第 89 轮素数下端](../physical-seed89/LINEAR.md)取一枚奇素数 \(a\) 满足
\[
       H D^4\le a\le 16H D^4 .
\]
记 \(P=m/(ua)\)。按[第 91 轮短窗口](../physical-alias91/PRIMES.md)以 \(P\) 取代那里的尺度，区间 \([P e^{-1/L},P]\) 中至少有 \(\gg P/L^2\) 枚素数 \(p\)。这是因为 \(\log P=L-O_H(\log L)\)。置
\[
  q=ap,\qquad t'=1/q,\qquad u'=mt',\qquad Y=pt'=1/a .
\]
有 \(1\le u'/u\le e^{1/L}\)。以下先保留全部候选 \(p\)。在旧盒取
\[
 I=\{i:\ \mathbf n_i\ne0,\quad t(E_i-E_0)\le C_0 L\},
 \qquad w(v)=\sum_{i\in I,\ \mathbf n_i=v}e^{-t'(E_i-E_0)} .
\]
\(C_0\) 取充分大固定数。旧时长 \(t,t'\) 下的平移后热权在 \(I\) 上逐项相差至多固定倍数，\(t'\) 的较小。由 \(T_{1/m}\le m^{A+B}\)，旧窗外在 \(t,t'\) 的总平移后热权都至多
\[
      T_{1/m} \exp[-(1-1/u)C_0 L]\le m^{-50}.
\]
令 \(N=\|w\|_2\ge1,\ M=\sum w\le T_t\)。由 [MOMENTS (P1)](../physical-prime92/MOMENTS.md) 支撑在 \(|v|_\infty\le C mL\)。

令 \(P_d\) 表示按三个坐标分别模 \(d\) 后求和。选定一枚 \(p\) 使 \(W=P_p w\) 满足
\[
                         W(0)\le m^{-1/4}N .                      \tag{N3}
\]
为免选模循环，平均时先把 \(w\) 换为 \(I\) 上**固定**时长 \(t\) 的平移后权。每个旧整数点至多被一枚候选素数同时整除，因 \(p^2\gg_H m^2/L^{18}\)。一类折入至多 \(O_H(L^{30})\) 个旧点。故原点平方权的平均相对上端为 \(O_H(L^{41}/m)\)，由固定倍数比较得 (N3)。三根轴共用所选 \(p,q\)。

### 压缩盒的精度

沿 [BOX (5)](../physical-prime92/BOX.md) 压缩第 \(j\) 根至 \(Y\)，新时间为 \(1/p\)，记相应热权为 \(h_i\)，首因子保留。在 (5) 取原来 \(u\) 为这里的 \(u'\)。乘 \(e^{t'E_0}\) 后，\(I\) 上
\[
 h_i e^{t'E_0}\le(1+O(L/p))e^{-t'(E_i-E_0)} .
\]
非零动量窗外的总权至多 \(m^{-45}\)。这是将上面尾界中的 \(u-1\) 改为 \(u'-2/p-1\)，乘 \(e^{O((1+A+B)L/p)}\)。下面另取新盒的短时长
\[
            1/(p d),\qquad d=(1+u)/2.
\]
将 (5) 第二式取 \(1/d\) 次幂。因 \((u'-2/p)/d\ge1\) 对充分大的 \(m\) 一致成立，
\[
                       \sum_i e^{-E_i'/(pd)}\le 2K .
\]

可取固定 \(C_1=C_1(A,B,\delta)\) 使仅保留
\[
             |v|_\infty\le R=C_1 pD,\qquad |v_j|\le b=C_1pYD      \tag{N4}
\]
所丢热权在乘 \(e^{t'E_0}\) 后仍至多 \(m^{-40}\)。常数 \(C_1\) 无需依赖 \(H\)。确实在 \(E_i'/(pd)>C_2 L\) 的窗外，乘首因子和平移因子后的总权至多
\[
                    4K\exp[u' A L-(d-1)C_2 L] .
\]
因为 \(d-1=(u-1)/2\gg_\delta u'\)，固定充分大的 \(C_2\) 即可。在窗内，任选长 \(\ell=1,Y\) 的轴，短时长给 \(m'=p d\ell\gg_H m/L^{16}\)，亦有 \(m'=O(m)\)。于是 \(2K\) 和 \(C_2 L\) 分别是 \(m'\) 的固定幂和 \(\log m'\) 的固定倍数以内。直接按 [MOMENTS (P1)](../physical-prime92/MOMENTS.md) 得 \(|v_\ell|\ll p d\ell L\ll p\ell D\)。这里无需 [BOX (8)](../physical-prime92/BOX.md) 的另一次插值。需要同一真标记贯穿压缩，不能对压缩前后排好序的能量直接配对。

## 2　合数同盒模与外部权

在模 \(q\) 上令
\[
 G=P_q\left(\sum_{\mathbf n_i=v\ne0} e^{-t'(E_i-E_0)}\right),
 \qquad \mathcal C=\{c:0<|\widetilde c|_\infty\le R\} .
\]
仅删精确零动量。共同正数 \(e^{t'E_0}\) 不影响同盒模逆式。[整数换基](AUDIT.md) 对每个可逆的 \(d\bmod q\) 给
\(\widehat G_A(d)=\widehat G_{dA}(d^{-1})\)。不可逆的 \(d\) 属于 \(p\mid d\) 或 \(a\mid d\)。

固定纵向，设 \(\Pi_l\) 为行频限制到 \(l\mid d\) 的正交投影，\(l=p,a\)。在坐标上它是每条长 \(l\)、步距 \(q/l\) 的等差列取平均。若 \(g\) 只占 \(|\widetilde z|\le R\)，每列至多 \(1+2Rl/q\) 个点，故
\[
             \|\Pi_l g\|_2^2\le(l^{-1}+2R/q)\|g\|_2^2 .
\]
注意 \(R/q=C_1D/a=o(1)\)，且 \(p,a\to\infty\)。若沿某列
\(\|{\bf1}_{\mathcal C^c}G\|_2=o(\|G\|_2)\)，则全部不可逆行频的合成投影范数也是 \(o(\|G\|_2)\)。在 [SHEARS (17)](../physical-prime92/SHEARS.md) 第一行将它们分出，每个乘子的模至多 2。可逆部分仍能置换，补齐 Parseval 后得
\[
  \|G\circ S_{jk}(h)-G\|_2^2
   \le \sum_c |e_q(h c_k)-1|^2 G(c)^2 +o(\|G\|_2^2)
   =o(\|G\|_2^2)
\]
对六个固定 \(h\) 成立。六像不交原样给矛盾。因此
\(\|{\bf1}_{\mathcal C^c}G\|_2\ge c\|G\|_2\)，可取绝对的 \(c>0\)。

在模 \(p\) 上记
\(V=P_p(w{\bf1}_{|v|_\infty>R})\)。因 \(p\mid q\)，从 \(P_q\) 再折到 \(P_p\) 只把非负项相加。\(G\) 的补集全部来自外部，扣掉窗口尾后
\[
                      \|V\|_2\gg \|G\|_2\ge N .                 \tag{N5}
\]
若将两枚模数都取成不同的素数，这一步一般会有折叠损失。

## 3　小模上的八块

用 [SQUARE (10)–(12)](../physical-prime92/SQUARE.md) 的去行平均等式。旧、新两份全表同时乘 \(e^{t'E_0}\)。记 \(U_j\) 为第 \(j\) 轴的行平均，\(A_j\) 为其余两坐标。以 \(H_j\) 表示 \(I\) 与 (N4) 共同保留、再逐项取新旧两权较小者的模 \(p\) 表，\(D_j=W-H_j\ge V\)。记
\[
 e_j={\bf1}_{A_j\ne0}(1-U_j)D_j,\qquad
 F^2=\sum_j\|e_j\|_2^2,\qquad Z=M p^{-3/2}.
\]
展开去平均等式，删尾和正增量按第 1 节支付，得
\[
 F^2\le 2\sum_j\langle U_jH_j,U_jD_j\rangle+
                O(m^{-35}+L/p)\|W\|_2^2 .                       \tag{N6}
\]
右边可补进零横行，因行平均非负。左边从未假设零横行的等式。

令 \(\mathcal T=\{z:|\widetilde z|\le b\}\subset\mathbb F_p\)，\(\gamma=|\mathcal T|/p\ll C_1 D/a+1/p\)。按三个坐标是否落在 \(\mathcal T\) 分成八个直积块。记 \(W_s\) 为 \(W\) 在恰有 \(s\) 个窄坐标处的范数。

**无窄坐标。** 在 \(\mathcal B=(\mathcal T^c)^3\) 上，每个方向都有 \(A_j\ne0\) 且 \(W=D_j\)。沿该块的一条行，减去行内均值的平方误差至多减去整行 \(U_j D_j\) 的平方误差。三个块内平均投影可交换，故
\[
  \sum_{\mathcal B}|W-\operatorname{avg}_{\mathcal B}W|^2
       \le\sum_j\|e_j\|_2^2,\qquad
                         W_0\ll Z+F .                           \tag{N7}
\]
第一式也可逐次减去三次平均，所得三个差正交。第二式用 \(|\mathcal B|\ge p^3/8\) 和总权 \(M\)。

**至少一个窄坐标。** 在 \(c_j\in\mathcal T,\ A_j\ne0\) 处，\(D_j=U_jD_j+e_j\)，故这部分 \(D_j\) 的范数至多 \(\sqrt\gamma\|W\|_2+F\)。在任一非原点的此类块中总能选此种 \(j\)。若仅一个坐标非零，可选另一个等于零的坐标。对 \(V\le D_j\) 合并，再加 (N3)、(N7)，得到
\[
          \|V\|_2\ll Z+F+\sqrt\gamma\|W\|_2+m^{-1/4}N.             \tag{N8}
\]

现在估 \(W_s,\ s\ge1\)。对每一窄坐标且 \(A_j\ne0\)，把来自 \(|v|_\infty>R\) 或 \(|v_j|>b\) 的旧权去掉，它逐类不超过 \(D_j\)。所去部分总范数至多 \(3(\sqrt\gamma\|W\|_2+F)\)，模原点单列。其余点在真整数上满足 \(|v|_\infty\le R\)，且至少 \(\min(s,2)\) 个真坐标满足 \(|v_j|\le b\)。确实 \(s<3\) 时每个窄坐标都可使用，\(s=3\) 时一个非原点至多有一条零横行。窄坐标在模 \(p\) 上没有折叠，其余每坐标至多 \(1+2R/p\ll D\) 个原像。由 Cauchy，
\[
 W_s\ll D^{(3-\min(s,2))/2} N+
           F+\sqrt\gamma\|W\|_2+m^{-1/4}N,\qquad s=1,2,3 .         \tag{N9}
\]
对 (N7)、(N9) 求和，先吸收 \(\sqrt\gamma\|W\|_2\)，得
\(\|W\|_2\ll Z+F+DN\)。代回 (N8) 并用 (N5)。因 \(\sqrt\gamma D=o(1)\)，得
\[
              N\ll Z+F,\qquad
 (W_0,W_1,W_2,W_3)\ll (1,D,\sqrt D,\sqrt D)(Z+F) .               \tag{N10}
\]
后式逐分量读。上述常数均与 \(H\) 无关，充分大起点可依赖 \(H\)。

## 4　只在相邻两层之间估交叉项

按横行 \(A_j\) 内的窄坐标数 \(s=0,1,2\) 分组。每组中，因 \(H_j\) 只在纵坐标窄段上有值，
\[
       \|U_jH_j\|_{\rm 组}\le\sqrt\gamma W_{s+1},
       \qquad
       \|U_jD_j\|_{\rm 组}\le W_s+\sqrt\gamma W_{s+1}.
\]
第二式将 \(D_j\le W\) 按纵坐标在窄段内外拆开。两次 Cauchy 及 (N10) 给
\[
 \sum_j\langle U_jH_j,U_jD_j\rangle
   \ll\sum_{s=0}^2 \big(\sqrt\gamma W_s W_{s+1}
                                  +\gamma W_{s+1}^2\big)
   \ll(\sqrt\gamma D^{3/2}+\gamma D^2)(Z+F)^2 .                  \tag{N11}
\]
最贵的一对是一个窄坐标与两个窄坐标。若对两因子同时使用最大范数，会多付 \(D^{1/2}\)。

由于 \(\gamma\ll C_1 H^{-1}D^{-3}+1/p\)，(N6) 的总系数为 \(O_{A,B}(H^{-1/2})+o_H(1)\)。先固定 \(H\) 足够大，再取 \(m\) 足够大，得到 \(F\le(Z+F)/2\)。从而 \(N\ll Z\)。因 \(p\asymp_H m/(uD^4)\)，
\[
                  \|w\|_2^2\ll M^2 p^{-3}
                              \ll u^{15} L^{12}m^{-3}T_t^2 .
\]
旧窗内在 \(t\) 的权至多为 \(w\) 的固定倍数，旧窗外的 \(\ell^2\) 范数至多 \(m^{-50}\)。因 \(T_t\ge1\)，这项可以吸收。每个真编号的正整数重数给 (N1) 最左边。

## 5　加倍热时长

取 \(u_j=2048\cdot 2^j\)，令 \(n\) 为满足 \(u_n\le L\) 的最大整数。由 (N1)
\[
 \log T_{u_0/m}\ge
  2^{-n}\log T_{u_n/m}+
  \sum_{j=0}^{n-1}2^{-j-1}
       \left(3L-12\log L-15\log u_j-\log C\right).
\]
第一项非负，\(2^{-n}L\) 有绝对上端，\(\sum 2^{-j-1}\log u_j\) 收敛。故
\(T_{1/m}\ge T_{u_0/m}\gg m^3 L^{-12}\)，即 (N2)。这里各次都是在同一张旧实表上取不同的普通热时长。\(E_0\) 只用于平移非零动量表中的权，在普通与斜向换轴之前没有擅换真空。
