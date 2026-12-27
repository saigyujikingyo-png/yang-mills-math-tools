# 低窗读法的独立复核

这里单独核 [ROOF §7](../physical-spectral92/ROOF.md) 的最后一段。主定理只用了 [INPUT (4)](INPUT.md)。若要称低窗中所有编号都是**精确零动量**，该段另引用同轮 [POWER (29)](../physical-prime92/POWER.md)。以下给出这一固定幂版本的一条较短推论。用两枚素数，第二枚取 \(m^{1-b}\) 的固定幂，只需 [MOMENTS (P7)](../physical-prime92/MOMENTS.md) 的 \(m^{1+\epsilon}\) 动量界，不需要其 (P8) 的对数精度或对非素数时刻的插值。

以空间边长为单位，\(L=\log m\)，\(K=\mathscr Z(1/m)\le m^B\)，\(B>0\) 固定。给非零动量的热权上端 \(M_{1/m}\le m^{\rho_0}\)，其中 \(0\le\rho_0<3\)。特别可以用完整 \(K\le m^{\rho_0}\)。本页证对每个 \(0<c<3-\rho_0\)，当 \(m\) 充分大时
\[
            E_i\le c m L\quad\Longrightarrow\quad\mathbf n_i=0. \tag{1}
\]

## 1　所需的弱频率上端

为说明使用范围，核 [MOMENTS §1–4](../physical-prime92/MOMENTS.md) 的固定阶差分。将待估坐标的边长取为 1，另两边任意固定。对任意固定 \(A,B,\epsilon>0\)，有
\[
       E_i\le A mL,\quad K\le m^B
          \quad\Longrightarrow\quad |n_i|\le m^{1+\epsilon}.    \tag{2}
\]
阈值对另两边一致。与 [INPUT §3](INPUT.md) 相同，改变这一边时共用两轴面积减法，\(g(1/m)\le\log K/(1-1/m)\)。其中的粗频率证明只需 \(K\le m^B\)，因为插值节点数仍为 \(o(m)\)，\(g(1/m)=O_B(L)\)。所有斜轴几何只动这两根轴。

令 \(Q=\lfloor m/256\rfloor,\ Q\le q\le 2Q\) 为整数，\(k\) 为固定正整数，\(b_l=(-1)^l\binom{2k}{k+l}\)。
\[
 D_q(n,E)=\sum_{l=-k}^k b_l\,e^{-(E/q)l^2/(q^2-l^2)}
                      \cos(2\pi ln/(q^2-l^2)).
\]
由 [RADIAL (49)](../physical-elimination89/RADIAL.md) 的周期格，在 \(u=l/q\) 时，普通时间与平移为
\((1,-u)/(q(1-u^2))\)。斜时间 \(1/[q(1+u)]\)，斜空间 \(2/(1-u)\)，平移比例 \(-1/(2q)\)。斜空间换为时间时模逆仍为 \(-1\)，因此将这两长度写成 \(z/q,2w\) 后，交替复化 \(z,w\) 的上端相同。对实斜空间 \(V=1,3\)，未扭斜时间 \(1/(2q),1\) 的两端按 [SECOND (7)](../physical-shift87/SECOND.md) 由普通时间 \(1/(4q),1/2\) 及空间 \(V\) 上控，分别为 \(O(K), O(K^3)\)。沿斜空间及时间用对数凸性，得到 \(1\le V\le3,\ 1/(2q)\le U\le2/q\) 时 \(O(K)\)，因为 \(\log K/q=o(1)\)。斜时间和斜空间分别取正转移的复幂得相同实部上界。只须对每枚 \(q\) 单独选定共倍数格，斜表可以再取聚点，固定比的原坐标读数不变。双 Chebyshev 系数受 \(CK\rho^{-\max(i,j)}\) 控制，\(\rho>1\) 固定，故中心有固定小复双盘及 \(O(K)\) 上端。乘回普通首因子的倒数仍如此。沿 \(u\) 曲线作 \(2k\) 阶中心差，便得
\[
       \left|\sum_i e^{-E_i/q}D_q(n_i,E_i)\right|\ll_k K Q^{-2k} . \tag{3}
\]
只使用整迹的小复盘，不对个别能级作联合复化。

写 \(\xi=n/q^2,\ s=E/q,\ t=q^{-2}\)。当 \(|n|\le Q^2/4\)，在 \(t=0\) 展开 \(\sum_l b_l e^{-sl^2t/(1-l^2t)}\cos(2\pi l\xi/(1-l^2t))\) 到 \(k-1\) 阶，实余项为 \(O_k((1+s)^k t^k)\)。常数项是 \((2-2\cos(2\pi\xi))^k\)。第 \(j\) 个系数在 \(\xi=0\) 的 \(a\) 阶导数含 \(\sum_l b_l l^{2j+a}=0\) 当 \(2j+a<2k\)。因此中间项由 \(C_k[(1+s)t]^j|\xi|^{2k-2j}\) 支付，用带任意小系数的算术几何均值吸收，得
\[
    D_q(n,E)\ge c_k|\xi|^{2k}-C_k(1+s)^k Q^{-2k}.
\]
负项乘 \(e^{-s}\) 后由 \(C_k e^{-E/m}Q^{-2k}\) 付清。**大坐标**不能用这一逐项下端。

在 \(E\le(2k+2)mL\) 内，粗频率给 \(|n|\le Q^D\)，\(D>3\) 可取固定。若 \(N=|n|/Q^2>1/4\)，则
\[
 \operatorname{avg}_{Q\le q\le2Q} e^{-E/q}D_q(n,E)
     \gg_{k,D} L^{-2k-1}e^{-E/(2Q)} .                          \tag{4}
\]
为核对这一有号估计，分两段。

- \(N\le Q^{1/4}\) 时，换成非负主项 \((2-2\cos(2\pi n/q^2))^k\) 的逐项误差至多 \(C_k(L+N)Q^{-2}e^{-E/(2Q)}\)。只在 \(x=q/Q\in[2-1/\log Q,2]\) 给主项下端，热权与 \(e^{-E/(2Q)}\) 同阶。变量 \(N/x^2\) 覆盖长度 \(h\asymp N/\log Q\)，导数绝对值与 \(N\) 同阶。任意长 \(h\) 的区间上到整数距离的 \(2k\) 次幂的平均至少为 \(c_k\min(1,h^{2k})\)。格点和代替积分的误差 \(O_k((1+N)/Q)\)，足够。
- \(N>Q^{1/4}\) 时，令 \(\lambda=\log_Q N,\ j=\lceil2\lambda\rceil,\ \delta=1/8,\ H=\lfloor Q^{1-(\lambda-\delta)/j}\rfloor\)。对 \(l\ne0\) 的相位 \(f(x)=ln/(x^2-l^2)\) 做 \(j\) 次相关差分。任一子区间上将原指数序列在区间外补零，平移 \(1,\ldots,H\) 平均后 Cauchy，归一和的模平方至多 \(C/H\) 加 \(C\) 倍各步长归一相关和的模的平均。迭代并用 Jensen 得 \(2^j\) 次幂的对应上端。任何一步若 \(h_r<H Q^{-\delta/(2j)}\)，其比例为 \(O_j(Q^{-\delta/(2j)})\)。其余步长用 \(f^{(j+1)}\asymp_{k,D}\pm N Q^{-j-1}\) 的定号单调性，对步长长方体积分得最终相位导数模介于 \(c Q^{-1+\delta/2}\) 与 \(C Q^{-1+\delta}\)。相邻相位差也同样单调，用 \(1/(e^{2\pi i v}-1)\) 对邻项差分部求和，未归一和为 \(O(Q^{1-\delta/2})\)。这里 \(j\) 有固定上界，\(H\gg Q^{1/2}\)，\(jH=o(Q)\)。所以任一子区间的原指数和一致为 \(O_{k,D}(Q^{1-c_D})\)，\(c_D>0\)。热振幅 \(e^{-Eq/(q^2-l^2)}\) 单调，分部求和后 \(l\ne0\) 的项均小于 \(l=0\) 项在上述末段给的下端。

能窗外的绝对费用至多 \(4^k K m^{-2k-2}\)，因为 \(1/(2Q)\ge2/m\)。把 (3) 对分母求平均，并代入两段下端，得
\[
  \sum_i e^{-E_i/Q}\min(1,(|n_i|/Q^2)^{2k})
          \ll_{k,B} K L^{2k+1}Q^{-2k}.
\]
取 \(2k\min(1,\epsilon)>B+257A+2\)，以 \(e^{-E_i/Q}\ge m^{-257A}\) 读单个真实编号，得 (2)。全部差分阶数在选 \(m\) 前固定。

## 2　两枚相隔一个固定幂的素数

反设 \(E_*\le c mL,\ \mathbf n_*\ne0\)。取
\[
 \delta=(3-\rho_0-c)/2,\qquad \alpha=c+\delta,\qquad
 b=\min(\delta/8,1/16),\quad \epsilon=b/80 .
\]
取固定 \(T>4\) 使 \(T\delta>\rho_0+\alpha+6\)，选两枚素数
\[
          m/(16T)\le q\le m/T,\qquad
          m^{1-b}/16\le p\le m^{1-b}.
\]
先定 \(q\) 后挑 \(p\)。写 \(u=m/q,\ Y=p/q,\ a_i=e^{-E_i/q}\)。
保留集合 \(I=\{\mathbf n_i\ne0,\ E_i\le\alpha mL\}\)，在精确动量 \(v\) 上合并这些项为 \(w(v)\)。则
\[
 \#\operatorname{supp} w\le\# I\le m^{3-\delta},\qquad
 \operatorname{supp} w\subset[-m^{1+\epsilon},m^{1+\epsilon}]^3,\qquad
 \|w\|_2\ge a_*\ge m^{-16Tc}.
\]
第一式由 \(M_{1/m}\) 给出，第二式用 (2)。非零动量的旧尾和至多 \(m^{\rho_0-(u-1)\alpha}\le m^{-6}a_*\)。

压缩第 \(j\) 边至 \(Y\)，时长改用 \(1/p\)。令 \(g\) 为该边的面积余项，定义
\(h_i=\exp[g(Y)/p-g(1)/q-E_i'/p]\)，新旧标记沿同支配对。按 [BOX §2](../physical-prime92/BOX.md) 用 [INPUT (1)](INPUT.md) 取 \(\tau=1/m\) 得
\[
 h_i,\ e^{-E_i'/p}\le e^{O(L/p)}e^{-(u-2/p)E_i/m},\qquad
 h_i\le(1+O(L/p))a_i\quad(i\in I).
\]
确切地 \(\lambda=(Y-\tau)/(1-\tau)\) 时 \(m\lambda/p=u-(1-Y)/[p(1-\tau)]\)。丢弃非零动量旧窗外的 \(h_i\) 总费至多 \(m^{-5}a_*\)，且 \(\sum_i e^{-E_i'/(2p)}\le2m^B\)。取 \(A'\) 足够大，\(E_i'>A'pL\) 时丢弃的 \(h_i\) 总和至多 \(m^{-5}a_*\)。在其余新窗，用每根轴的实际长度 \(\ell\in\{1,Y\}\) 为单位，\(m'=2p\ell\gg m^{1-2b}\)。可提高固定 \(A,B\) 以满足 (2)，因为 \(E_i'\ell\le A'p\ell L\)，且 \(\log m'\gg L\)。于是只需保留
\[
 |\mathbf n_i|_\infty\le R=C p m^\epsilon,\qquad
 |n_{i,j}|\le R_j=C p Y m^\epsilon,\qquad R/q+R_j/p\ll m^{-b+\epsilon}.
\]
三方向可以共用 \(C\)。这一步允许压缩盒的长宽比随 \(m\) 变化，因为单轴估计对旁观边一致。

## 3　以平方和吸收外部质量

记 \(P_p\) 为按模 \(p\) 余类求和，\(W=P_pw,\ V=P_p(w\,\mathbf1_{|v|_\infty>R})\)。每一模类至多有 \(O(m^{3(b+\epsilon)})\) 个保留的旧整数点，每一非零旧动量最多有常数枚候选 \(p\) 使它落入模原点。因候选素数有 \(\gg m^{1-b}/L\) 枚，按 Cauchy 可选同一枚 \(p\) 使
\[
 W(0)^2\ll L m^{-1+4b+3\epsilon}\|w\|_2^2
                 \ll m^{-1/2}\|w\|_2^2,\qquad \|w\|_2\le\|W\|_2.
\]

按 [SQUARE (10)–(13)](../physical-prime92/SQUARE.md) 固定一纵轴 \(j\)，余两轴为 \(A\in\mathbb F_p^2\)，纵坐标为 \(z\)，\(U_j\) 为逐行取纵向平均。用帽号表示对 \(z\) 的未归一 Fourier 变换。原热周期乘 \(p\) 再减整轴给新空间边 \(Y\)，旧缝的纵分子 \(d\ne0\) 用模逆作新时间，横向分子同时乘 \(d^{-1}\)。对横向缝 Fourier 反演得
\[
     \widehat{W^{\rm all}}_A(d)=\widehat{H^{\rm all}}_{dA}(d^{-1}).
\]
这里两表先包含所有 \(a_i,h_i\)，两个真空因子已正确抵消。仅保留 \(A\ne0\) 的行，整块精确零动量消失。因 \((A,d)\mapsto(dA,d^{-1})\) 为置换，Parseval 给双方的 \((1-U_j)\) 投影在这些行上的平方范数相等。

以 \(H_j\) 表示压缩盒在 \(I\) 及两条坐标截断内用 \(\min(h_i,a_i)\) 后的模表。写 \(D_j=W-H_j\)。则 \(0\le V\le D_j\le W\)。将整表分别换成 \(W,H_j\)，被删尾的范数至多 \(O(m^{-5})a_*\)，取小额外损失逐点至多 \(O(L/p)W\)。投影平方差的绝对值至多 \(O(m^{-5}+L/p)\|W\|_2^2\)。\(H_j\) 的每行只占 \(2\lfloor R_j\rfloor+1\) 个位置，因此
\(\|U_jH_j\|_2\ll m^{-(b-\epsilon)/2}\|W\|_2\)。
展开平方差，用 \(\langle D_j,H_j\rangle\ge0\) 在所保留的行上成立，可得
\[
 e_j=\mathbf1_{A\ne0}|(1-U_j)D_j|,\qquad
 \|e_j\|_2^2\ll m^{-(b-\epsilon)/2}\|W\|_2^2,\qquad
             V(A,z)\le f_j(A)+e_j(A,z)\quad(A\ne0),
\]
其中 \(f_j(A)=(U_j W)(A,z)\)。

至少两个坐标非零时三份上端同时成立。对 \(S=\operatorname{supp}V\)，取最小值并用 Hölder 和两次 Cauchy，
\[
    \sum_{S}(\min_j f_j)^2\le
             |S|^{1/3}\Big(\sum_{a,b',c'} f_1(b',c')f_2(a,c')f_3(a,b')\Big)^{2/3}
         \le (m^{3-\delta}/p^3)^{1/3}\|W\|_2^2
         \ll m^{-5b/3}\|W\|_2^2 .
\]
恰有一个非零坐标时另选一根纵轴，该线上每行最多一个位置，行平均平方和至多 \(\|W\|_2^2/p\)。原点用所选 \(p\)。相加得 \(\|V\|_2^2\ll m^{-b/3}\|W\|_2^2\)。先把这一项吸收到左边，余下 \(W-V\) 中每一模类只有 \(O(m^{3\epsilon})\) 个标签，故
\[
     \sum_{|v|_\infty>R}w(v)^2\le\|V\|_2^2
                       \ll m^{-b/3+3\epsilon}\|w\|_2^2.
\]

## 4　同盒的六个剪切

令 \(G\) 为所有非零动量的 \(a_i\) 按模 \(q\) 相加的表，保留模原点。记 \(\mathcal C=\{0<|\widetilde v|_\infty\le R\}\)，波浪号取居中整数代表。旧窗中每个模 \(q\) 余类的标签数至多 \(O(m^{3\epsilon})\)。由 \(R/q=o(1)\) 及旧尾上端，
\[
    \|\mathbf1_{\mathcal C^c} G\|_2^2
           \ll (m^{-b/3+6\epsilon}+m^{-12})\|G\|_2^2
           =o(\|G\|_2^2).
\]
因为 \(G\) 的精确零动量在同盒换轴两边相等，去掉这块后同样有
\(\widehat G_A(d)=\widehat G_{dA}(d^{-1})\) 对每一纵向以及 \(d\ne0\bmod q\) 成立。令 \(S_{jk}(h)\) 给第 \(j\) 坐标加上 \(h\) 倍第 \(k\) 坐标，\(k\ne j\)。由 [SHEARS (17)](../physical-prime92/SHEARS.md)，沿 \(j\) 作 Parseval，把频率 \(d\ne0\) 的项以 \((A,d)\mapsto(dA,d^{-1})\) 换元，再补零频，得
\[
       \|G\circ S_{jk}(h)-G\|_2^2
            \le\sum_v |e^{2\pi i h v_k/q}-1|^2G(v)^2
            =o(\|G\|_2^2)\qquad (|h|\le18).
\]
把 \(\mathcal C\) 分成三块，按最大绝对值坐标 \(k\) 归类，平局取最小编号。必有一块 \(D\) 的范数至少为 \(\|G\|_2/2\)。固定任一 \(j\ne k\)，取 \(h=3,6,\ldots,18\)。当 \(19R<(q-1)/2\)，六个像互不相交，因为像中 \(j,k\) 两坐标之比落在不交的 \([h-1,h+1]\) 内。每块像的范数至少 \((1/2-o(1))\|G\|_2\)。平方相加给 \(1\ge6/4-o(1)\)，矛盾。

这证明 (1)，没有取得 [主式](../physical-prime92/README.md) 的对数精度。用于 ROOF 的低窗时取 \(sE=c\log m,\ K_0=m^{\rho_0}\)，有 \(M=TE/(sE+\log K_0+1)\sim c m/(c+\rho_0)\)。若原提取没有共同正隙，主条件定理迫使 \(N(E)>M^\rho-1\) 对每个固定 \(\rho<\rho_*\) 成立。由本页 (1)，这些低窗编号全为零动量，其中可含真实零能和所有额外零动量编号。
