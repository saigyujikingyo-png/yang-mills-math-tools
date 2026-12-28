# 不要求两根碰到相同截面的交换

2026-12-17。几何、限序和普通 S1 输入见[本轮说明](README.md)。下文用到 [CR1–6](../physical-cross181/ROOT.md)、[CR27–29](../physical-cross181/POWER.md)、[SP11–15](../physical-split182/SPLIT.md) 及 [SP21–26](../physical-split182/STEPS.md)。没有给任意不同截面直接拼接相邻原边的操作赋予统一成功率。

## 一　让两项使用同一对真根

取同一工作方盒中的两个独立原场。每个根读
\[
 G=\{\widehat Y=Y\},\quad \varepsilon=\Pr(G^c)=O(M^{-1}),
 \qquad R=\Pr(Y\mid m,V)\ \text{在实际号上的值},\quad
 B=\max(0,1+\log R/l),\quad l=\log M.
\]
\(Y\) 是 \(t=\pm3L/8\) 的远号，\(\widehat Y\) 用 \(t=\pm L/8\) 的近片。近片沿 \(x\) 分半，第一半 \(H_1=(U,m,V)\) 按第二种壳的内、环区、外划分，第二半记 \(H_2\)。其余几何严格按 CR1–3。第一项照旧取两根的第一种壳交比 \(D_1\)。第二项改变实验。下面的支配与总和针对新实验。

给一根的 \(m\)，以 \(s,t\) 记第二内壳和外壳，按需附加各自同侧全部资料。内侧含 \((U,H_2)\)，外侧含 \((V,Y)\)。写
\[
 J_m(ds,dt)=\Lambda_m(s,t)\alpha_m(ds)\lambda_m(dt),
 \qquad \widehat Y=\widehat y(s,m,V).
                                                        \tag{BR1}
\]
由两壳分隔，\(\Lambda_m\) 只读两壳。给壳后同侧资料照本侧条件核生成。它们不会改变 \(\Lambda_m\)。一切核均先在固定有限格取可测版本。

给第二种内壳的任意一族生成核 \(E_m(ds\mid z)\)，其中 \(z\sim\eta\) 的律不依 \(m\)，只要求 \(\int E_m(ds\mid z)d\eta(z)=\alpha_m(ds)\)。若生成核有噪声，以下先将该噪声纳入 \(z\)，从而 \(s=S(m,z)\) 为确定函数。可在每个原根上给 \(m,s\) 按生成关系的真后验补取 \(z\)，两根各用自己的随机数。也可先抽 \(m,z\)，生成 \(s\)，再给 \(m,s\) 依原条件律抽 \(t\)。所以对 \(z\) 和整列 \(c=(m,t)\) 的联合律有
\[
 {\cal J}(dz,dc)=\Lambda_m(S(m,z),t)\,\eta(dz)\mu(dm)\lambda_m(dt),
 \qquad \mu={\cal L}(m).
                                                        \tag{BR2}
\]
这两因子正是边缘。特别 \(z\perp m\)，没有靠把同一截面号抄给两侧制造匹配。有限表可把同一确定顺序的各行分成相应概率长度的区间，用一把均匀数，原根给定行后在本区间均匀取点。若原内壳后面另补内部资料，可再添独立均匀数，给不同 \(m\) 也用该数生成同侧内部资料。它不改变 BR2 的密度。

取第二项为 BR2 两份独立样本的交换交比
\[
 D_{2,E}=
 \frac{\Lambda_m(S(m,z),t)\Lambda_{m'}(S(m',z'),t')}
 {\Lambda_m(S(m,z'),t)\Lambda_{m'}(S(m',z),t')}.
                                                        \tag{BR3}
\]
外侧各用本根的截面，交叉时用自己的截面解释对方的内侧数。在原壳上若联合密度正比于 \(a_m(s)b_m(t)W_m(s,t)\)，内外权为 \(a_m,b_m\)，环区配分为 \(W_m\)，则每根对应的商为
\[
 \frac{\Lambda_m(s,t)}{\Lambda_m(\tilde s,t)}
   =\frac{W_m(s,t)}{W_m(\tilde s,t)}
      \frac{\int b_m(t')W_m(\tilde s,t')dt'}
           {\int b_m(t')W_m(s,t')dt'} .
                                                        \tag{BR4}
\]
两根的末因子一般不约掉。新实验消掉共用截面的抽样要求，留下各自的条件行归一和生成器。内壳、外壳都依自己的原周长和原作用计，未对整圈强行独立化。

## 二　不用共同的行坐标也成立

给 \(m,m'\) 后，可用任意从 \(\alpha_{m'}\) 送到 \(\alpha_m\) 的条件概率核 \(Q_{m'\to m}\) 作用于 \(s'\) 得 \(\tilde s\)，反方向用任意 \(Q_{m\to m'}\) 于 \(s\) 得 \(\tilde s'\)。核允许读两个截面，不许读两列其余变量。两次方向抽样给定输入后独立。BR3 的分母改为
\(\Lambda_m(\tilde s,t)\Lambda_{m'}(\tilde s',t')\)。记此比为 \(D_2^\times\)。若核只在壳上给出，交叉时再按本侧给壳的原条件核补足内部。BR2 的公共数版本正是一个特例。无需用耦合保证 \(s,\tilde s'\) 的编码相同。

令 \(H\) 为两根原号都猜中，且各列都被换来的内侧猜错。对于任何上述两核，
\[
 \begin{split}
 E\frac{{\bf1}_H}{\sqrt{RR'D_2^\times}}
     &\le (E_\mu\sqrt{e_m})^2\le\varepsilon,
       \qquad e_m=\Pr(G^c\mid m),\\
 \Pr(H^c,\ \max(R,R')\le q)&\le 2\varepsilon+2q
 \qquad(0<q\le1).
 \end{split}                                               \tag{BR5}
\]
证明。固定 \(m,m'\)。记 \(A_m={\bf1}_G\sqrt{\Lambda_m/R}\)，
\(B_m={\bf1}_{G^c}\sqrt{\Lambda_m}\)。对固定行 \(s\)，先按 \(V\) 给定，再积 \(Y\)，有 \(\int{\bf1}_G/R\,d\lambda_m\le1\)。固定列 \(t\)，有 \(\int\Lambda_m\,d\alpha_m=1\)。故 \(A_m\) 是两侧 \(L^2\) 间的收缩。两次交叉的因子是
\(\int B_m(\tilde s,t)Q_{m'\to m}(s',d\tilde s)\)
和反向核。由 Jensen 及边缘约束，HS 范数各不超过 \(\sqrt{e_m},\sqrt{e_{m'}}\)。用 CR28 于这四个核，再积两个独立截面，得第一式。第二式在真配对样本上计算。给定 \(m,m'\) 后换来的行与自己的列独立，给 \(V\) 后交叉猜中且 \(R\le q\) 的概率至多 \(q\)。两根真错另付 \(2\varepsilon\)。

以各原行和两新行的边缘耦合为基准，正律密度为两原 \(\Lambda\) 之积，反律为两交叉 \(\Lambda\) 之积，均积分为一。故 \(D_2^\times\) 是扩展空间的真似然比。两个方向无须互逆。只对 BR2–3 的公共数版本，可直接把反律称为同一联合表的行互换。

## 三　同一对根的最大值

由 BR5 对任意 \(v,w\to\infty\)，
\[
 \Pr\{\max(B,B')\le1-v/l,\
             \log D_2^\times<(4-B-B')l-w\}
 \le 2\varepsilon+2e^{-v}+ M\varepsilon e^{-w/2}.
                                                         \tag{BR6}
\]
这里 \(R\le M^{B-1}\)。在事件与 \(H\) 的交上，被积量严格大于 \(M^{-1}e^{w/2}\)。不要求 \(B,B'\) 严格为正。若条件 \(1-v/l<0\) 则左边为零。对第一项，[SP26](../physical-split182/STEPS.md) 按**同两根**给任意固定 \(d>0\)
\[
 \Pr\{\max(B,B')>d,\ \log D_1<(2+B+B')l-w\}=o(1).
                                                         \tag{BR7}
\]
所以对任意预定 \(0<\sigma\le1\)，
\[
 \boxed{\quad
 \Pr\{\max(M^{-2-\sigma} D_1,M^{-4+\sigma}D_2^\times)
                                     <e^{-w}\}=o(1).
 \quad}                                                   \tag{BR8}
\]
证明取 \(v=\min(w/3,\sqrt l)\)，以 \(B+B'>\sigma-v/l\) 划分。上侧用 BR7 的 \(d=\sigma/4\) 和 \(w/2\)。下侧用 BR6，因为两份 \(B\) 都非负。故固定 \(\sigma\) 也可换成任意有统一正下界且至多一的 \(\sigma_M\)。此处没有声称 \(\sigma=0\)。

记 \(D_2=D_2^\times\)，\(k_1,k_2\ge1\)。若 \(k_1=o(M^{2+\sigma}),\ k_2=o(M^{4-\sigma})\)，由 BR8 取 \(w\) 慢于两处对数余量得
\[
 \begin{split}
 &\max_{i=1,2}(1-k_i/D_i)_+\longrightarrow1
                           \quad\text{依概率及在 }L^1,\\
 &\Theta_1(k_1)+\Theta_2^\times(k_2)\ge1-o(1),
          \qquad \Theta_i(k_i)=E(1-k_i/D_i)_+ .
 \end{split}                                              \tag{BR9}
\]
特别 \(\sigma=1\) 时两阈都可取任意 \(o(X^3)\)。BR9 对条件行耦合一致，故可先在有限格优化。原来共用同一截面的 [SP27](../physical-split182/STEPS.md) 在三次幂下仍只给 \(2/3-o(1)\)，不能由 BR9 静默替换。这里没有主张这两种联合表谁更难交换。BR9 首行还给
\[
 E\,\min\big(1,k_1/D_1,k_2/D_2\big)=o(1).
                                                         \tag{BR10}
\]
因此，若在同一双根扩展空间有一份起点子概率，同时被正律、第一项 \(k_1\) 倍反律及第二项 \(k_2\) 倍反律支配，质量有固定正下界即矛盾。第一项扩展时给两根后仍按原规则补随机数。若只有两份分别可行的起点子概率，质量和有固定余量超过一也足够。这里两处的支配都要落在共同的正律坐标。分别把某项的低代价事件投到不同数据上，不保证它们有共同起点。

## 四　任意行核的小误差

若给 \(m,m'\) 采用的核只近似地保持目标边缘，设送达律为 \(\nu_m^{m'}\)。对 \(C\ge1\) 写
\[
 d_m^{m'}=\int(d\nu_m^{m'}-C\,d\alpha_m)_+ .
\]
在 BR5 的证明中，把送达行按 \(\min(d\nu,C\,d\alpha)/d\nu\) 独立接受。原正律中至少一次丢弃的概率至多两方向 \(E d_m^{m'}\) 的和。带此因子的两核变成次概率核，Jensen 仍适用，两个交叉 HS 范数各至多 \(\sqrt{Ce_m}\) 和 \(\sqrt{Ce_{m'}}\)。因而用原来的 \(\Lambda\) 比值，在 BR6 右端加两处丢量、末项再乘 \(C\) 即足。可让 \(C\) 缓增，只需余量 \(w\) 满足 \(Ce^{-w/2}=o(1)\)。未维持边缘时，该比值一般不再是两概率的似然比，以上只保证正律下的下尾。若需要归一交换实验，应补完被截断的边缘或另计反律质量。
