# 低频界怎样从临时规传给实际规

NR64–78。沿 [NR31–44](TRIAL.md) 和 [NR45–63](GRID.md)，只在首层四维盒 \(C\) 与首层三维新面 \(F\) 使用本页证明。两种平均宽度分别是
\[
 l_-=\lceil\beta^{0.072}\rceil,\qquad
 l_+=\lceil\beta^{0.127}\rceil,\qquad
 \sigma_0=0.054,\quad r=\lceil\beta^{0.473}\rceil,\quad
 t=\lceil\beta^{0.36}\rceil .
 \tag{NR64}
\]
[NR6](FLOW.md) 的 \(M,N\) 用 \(l_+\)，临时规的 NR32–53 用 \(l_-\)。在一只区 \(\Omega\) 内，记 \(n_4=n,\ n_3=n/r\)，上端均含 \(K\) 因子。下面的临时 \(h\) 只用于估计概率。记 \(g\) 为实际规，\(Z=\log U^g\) 只在成功小图内，\(v_e=\Im U^h_e,\ b_x=g_xh_x^{-1}-1\)。点量 \(b\) 为实四元数，不取主对数。\(h\) 在整个 \(P\) 同一份，首壁上 \(b=0\)。

## 1　去掉少数盒只为证明总和

暂把首层的三维或四维盒称为合用，如果本盒第一次成功且
\[
           r^{(4-k)/4}\|(U^h-1)_C\|_4\le c_1,\qquad k=3,4 .
 \tag{NR65}
\]
\(c_1=B^{-3}\)，用来吸收三维半阶估计中出现的 \(O(B)\) 系数。对四维还要求八面中每一张新增面都合用，已在 \(P\) 外壁上的面无此要求。由 NR52、57、59、61 和每面只邻固定数目体盒，
\[
   \#\{\text{不合用的首层四维盒}\}\le K n/\beta^2,\qquad
              \text{总体积}\le K n\,\beta^{-0.108}.
 \tag{NR66}
\]
确实试验四次价一次违反 NR65 至少 \(c B^{-12}\beta^2/r^{4-k}\)，总价 \(\le K n_k\)。这个辅助分类**不记录，也不决定动作**。所有成功的首层无缝体盒都用同一个 NR3。

切面交界处有
\[
 \sum_{F}\|b\|_{2,\partial F}^2
       \le C K(t^2/\beta)\, n/r^2 .
 \tag{NR67}
\]
旧壁为零。其余按二维 \(H\) 列出，角点的 \(b\) 由钉帽保证 \(\le\beta^{-4}\)。在每个长 \(t\) 的二维 \(H\) 上，
\(\sup_H |b|^4\le C(\beta^{-16}+t^2\sum_{e\subset H}|\partial b|^4)\)。
按逐代二分到单点，长 \(a\) 的一代均值差至多 \(Ca^{1-2/4}\|\partial b\|_{4,H}\)，代际几何和给该式。相邻差 \(|\partial b|\le |U^g-1|+|U^h-1|\) 由双不变性。乘上 \(Ct^2\) 个点，逐 \(H\) 相加，再用 Cauchy、NR52、57 及总二维点数 \(O(n/r^2)\) 得 NR67。此处允许二维散度试验失败，最终 Gibbs 的实际四次界仍有效。

## 2　均值和零边界逆

对 \(k\) 维首盒，以下 \(I\) 表非壁边。\(V_{a}\) 为其距边界 \(\le20a\) 的边。平均矩阵 \({\cal A}_a\) 在本维数的所有轴取等权平均，延零后取完整输出。临时规满足
\[
 \sum_{k\text{ 维首盒}}\!
   \big(\|{\cal A}_{l_-} v_I\|_2^2+\|v\|_{2,V_{l_+}}^2\big)
              \le K\,\frac{n_k}{\beta}\,\beta^{-2\sigma_0}.
 \tag{NR68}
\]
远离边界用实际选择的 NR52、53，读数与 NR32 完全相同，交叠有界。余下输出及边界项用扩层厚度 \(C l_+\) 的二范，按 \(O(n_k l_+/r)\) 根与总四次价 \(K n_k\)，放大到 \(\beta/n_k\) 后至多 \(K(l_+/r)^{1/2}\le K\beta^{-0.173}\)。故比 \(\beta^{-2\sigma_0}\) 小。\(V_{l_+}\) 的二范项对合用盒实际 \(Z\) 也有同一结论。三维读数之所以在选网前已经列入目标，是因为任意小四范场在一整张切面上的平均可以同号。

令 \(\mathscr D=\Delta^{-1}\delta,\ \Pi_0=\partial\Delta^{-1}\delta\)。对任意非壁边量 \(w\)，有
\[
 \begin{split}
 r^{-1}\|\mathscr D w\|_2
    &\le C\big(\|{\cal A}_{l_-}w\|_2+\|w\|_{2,V_{l_-}}
                              +(l_-/r)\|w\|_2\big),\\
 \|{\cal A}_{l_+}\Pi_0 w\|_2
    &\le C\big(\|{\cal A}_{l_-}w\|_2+\|w\|_{2,V_{l_-}}
                              +(l_-/l_+)\|w\|_2\big),\\
 \|\mathscr D w\|_2
    &\le C r^{(4-k)/4}\|w\|_{4/3}.
 \end{split}                                                      \tag{NR69}
\]
首行以单位点列 \(f\) 对偶，\(r^{-1}\partial\Delta^{-1} f\) 二范有界，相邻差二范 \(O(1/r)\)，由正弦延拓后两差乘子给出。次行对偶用 \(\Pi_0 {\cal A}_{l_+}^* f\)，平均的转置限制到非壁边。此列二范收缩，相邻差受 \(\|\delta {\cal A}_{l_+}^* f\|_2\) 控制，因 \(T\) 为边格拉普拉斯，\(\|T^{1/2}\Pi_0 v\|=\|\delta v\|\)。每个内点星的两个同向边都在 \(I\)，沿本轴的平均差是两端层差除 \(l_+\)，故此上端为 \(C/l_+\)。两行都按 [NR7](FLOW.md) 的减平均证明。若将两种平均宽度误取相同，次行不会给幂增益。

末行只用四、三维。对 \(\partial\Delta^{-1} f\) 用零壁 Sobolev。具体每个边方向沿本轴偶延到长 \(O(r)\) 的三倍盒，乘端点为零、相邻差 \(O(1/r)\) 的帐篷，横轴直接取零端。由正弦及余弦基，差二范及帐篷引入的 \(r^{-1}\|\partial\Delta^{-1}f\|\) 至多 \(C\|f\|\)。用 [XF7](../physical-fold173/CHART.md) 即得四范 \(\le C r^{(4-k)/4}\|f\|\)，再对偶。

## 3　控制相对点规的振幅

合用盒有精确关系 \(e^{Z_e} (1+b_y)=(1+b_x)U^h_e\)。于是
\[
 \partial b=v-Z+\mathcal E,\qquad
 |\mathcal E_e|\le C\big(|U_e^h-1|^2+|Z_e|^2+
                      |U_e^h-1||b_x|+|Z_e||b_y|\big).
 \tag{NR70}
\]
第一项中的实部由 \(\Re U-1=-|U-1|^2/2\)。把 \(b\) 分成给定壁值的离散调和延拓 \(H b\) 与零壁项，
\[
              b=H b+\mathscr D v-\Delta^{-1}u+\mathscr D\mathcal E,
                              \qquad u=\delta Z_I .
 \tag{NR71}
\]
\(\mathscr D\) 只读 \(I\)。壁角点不直接向内部出边。对每一个平壁的严格内源作横向正弦分解，每一层延拓系数由一维最大原理绝对值 \(\le1\)。累加层及有限多个平壁，有 \(\|H b\|_2\le C\sqrt r\|b\|_{2,\partial C}\)，含壁读数。由 NR69 末式和 NR65，\(\mathcal E\) 中含 \(b\) 的两项经 \(\mathscr D\) 后二范 \(\le C(c_1+\varepsilon)\|b\|_2\)，可吸收。其余用 \(\|\mathscr D\|_{2\to2}\le Cr\) 乘两种四范的平方。

在概率估计中，于每个首盒取 NR50 前的辅助高斯，拒绝未用的也保留作上界。每批独立，谱计数给
\[
 \begin{split}
 E\|\Delta^{-1}u\|^2&\le
      C B\beta^{-1}\begin{cases} r^4 & k=4,\\ r^4 & k=3,\end{cases}\\
 E\|{\cal A}_{l_+}\partial\Delta^{-1}u\|^2
             &\le C B\beta^{-1} r^4/l_+^2\qquad(k=4).
 \end{split}                                                       \tag{NR72}
\]
首行用 \(r^4\sum_{1\le |j|\le Cr}|j|^{-4}\)。次行用协方差的平方迹 \(\beta^{-2}\operatorname{Tr}\Delta^{-2}\le C B\beta^{-2} r^4\)，再如 NR41 作 Hilbert–Schmidt 配对。各批总和可取两倍期望加 \(n/\beta^5\)，例外 \(\le e^{-cn/\beta^7}\)。确实这些独立高斯平方和的最大特征值 \(\le C r^4/\beta\le C\beta\)，在 \(a=c/\beta\) 处有 \(-\frac12\log(1-2a\lambda)\le 2a\lambda\)。高斯值在实际成功时就是 \(u\)，没有对给定成功后的读数断言独立。

对三维合用面用 NR67–72，总平方和给
\[
 \sum_{F\ {\rm 合用}}\|b\|_{2,F}^2
        \le K\,\frac{r^2 n_3}{\beta}
          \left((t/r)^2+\beta^{-2\sigma_0}+r^{-1}+\beta^{-1}\right)
        \le K \frac{r^2 n_3}{\beta}\,\beta^{-2\sigma_0}.
 \tag{NR73}
\]
\(r^{-1}\) 为三维逆的贡献，\(\beta^{-1}\) 来自四次余项。每张面只接固定数目首体盒，旧壁 \(b=0\)。将 NR73 送到合用四维盒的壁，再用 NR68–72，
\[
 \sum_{C\ {\rm 合用}}\left(\|b\|_{2,C}^2+r\|b\|_{2,\partial C}^2\right)
              \le K \frac{r^2 n}{\beta}\,\beta^{-2\sigma_0}.
 \tag{NR74}
\]

## 4　边量的低频

四维合用盒中，边对数在非壁上的分解为
\[
 Z_I=(1-\Pi_0)v_I+\partial\Delta^{-1}u
                 -\partial H b+(1-\Pi_0)\mathcal E .
 \tag{NR75}
\]
谐和梯度项不可删除。若对整个壁值用一次薄层插值，NR74 与普通壁梯度只给 \(\beta^{-\sigma_0}\)。改在每张新增面分出二维交界数据的三维调和延拓，余下零壁部分用三维 Dirichlet 半阶谱范数控制。由[逐档证明及延拓](TRACE.md)，
\[
 \sum_{C\ {\rm 合用}}\|\partial H b\|^2
              \le K(n/\beta)\big(\beta^{-2\sigma_0}+t/r\big)
              \le K(n/\beta)\beta^{-0.108}.
 \tag{NR76}
\]
二次误差要分开核算平方和及与同盒边长的配对。记
\(A_C=\|U^h-1\|_{4,C}+\|Z\|_{4,C},\ B_C=\|b\|_{2,C}\)，均只在合用盒读。由 NR70、74 和 \(|b|\le2\)，
\[
 \begin{split}
 \sum_C\|\mathcal E_C\|^2
   &\le K(n/\beta)(\beta^{-1}+r\beta^{-1/2-\sigma_0}),\\
 \sum_C\|\mathcal E_C\|\,\|Z_C\|
   &\le K(n/\beta)(\beta^{-1/2}+r\beta^{-1/2-\sigma_0/2})
    \le K(n/\beta)\beta^{-0.054}.
 \end{split}
 \tag{NR77}
\]
首式中对含 \(b\) 乘积用全批四次 Cauchy 及
\(\sum|b|^4\le4\sum B_C^2\)。为证第二式，逐代按边二分，在包含点的各代子盒内用四次 Poincaré 比较相邻均值，每代差至多 \(C\|\partial b\|_{4,C}\)（四维），总计 \(O(B)\) 代。故
\[
 \|b\|_{\infty,C}\le C(r^{-2} B_C+B A_C),\qquad
 \|b\|_{4,C}\le C(r^{-1}B_C+\sqrt{B A_C B_C}).
\]
这里 \(|\partial b|\le |U^h-1|+|U^g-1|\)，第二式用插值。于是每盒
\(\|\mathcal E_C\|\|Z_C\|\le C r A_C^2(A_C+r^{-1}B_C+\sqrt{B A_C B_C})\)。
用 \(\# C\le Cn/r^4,\ \sum A_C^4\le K n/\beta^2,\ \sum B_C^2\le K r^2(n/\beta)\beta^{-2\sigma_0}\) 分别作 Hölder。最后一项的三份指数为 \(5/8,1/4,1/8\)，得到
\[
 C\sqrt B\,r(\sum A_C^4)^{5/8}(\sum B_C^2)^{1/4}
                (\# C)^{1/8}\le K r n\beta^{-3/2-\sigma_0/2}.
\]
这一步用到 \((0.5-0.473)+0.054/2=0.054\)，不可仅以 NR77 首式开根。

对 NR75 首项用 NR69 第二行，及 \(\|{\cal A}_{l_+}v_I\|\) 同一对偶证明（省 \(\Pi_0\)）。因 \((l_-/l_+)^2\le C\beta^{-0.110}\)，配上 NR68、72、76，除去 \((1-\Pi_0)\mathcal E\) 的平均部分，所有余项平方总和至多 \(K(n/\beta)\beta^{-0.108}\)。在 NR6 中，\((l_+/h)^2\le C\beta^{-0.110}\)，壁层项按 NR68，\(h^2\) 倍字面壁平方总和 \(\le K(n/\beta) h^2/r\le K(n/\beta)\beta^{-0.109}\)。余项各自与同盒 \(\|Z_C\|\) 作 Cauchy。误差的平均投影是二范收缩，直接用 NR77 两式，得到合用盒的乘积和及平方和均 \(\le K(n/\beta)\beta^{-0.054}\)。

补回不合用但成功的首盒，由 NR66 的体积比例和 NR61 的四次总和，
\(\sum\|Z_C\|^2\le K(n/\beta)\beta^{-0.054}\)。其 \(N(Z)^2\) 可用 \(C(\|Z\|^2+h^2\|Z_W\|^2)\)，字面壁仍用所有首盒的壁价。四维后代成功盒的总体积也至多 NR66 的上端，因为它们所在的首层四维盒必已拒绝。对全部四维成功盒记
\(N_C=N(Z_C)\) 于首层，\(N_C=\|Z_C\|\) 于后代。分三类结算得
\[
 \boxed{\qquad
  \sum_{C} N_C\|Z_C\| \le K(n/\beta)\,\beta^{-0.054},\qquad
  \sum_{C}N_C^2\le K(n/\beta)\,\beta^{-0.054}.
 \qquad}                                                         \tag{NR78}
\]
第二式仅给平方和的 \(0.054\) 幂。若把它与所有盒的 \(\|Z_C\|^2\) 总和直接配对，所得 \(0.027\) 不足支付二阶角差。第一式须保留同盒乘积，故不合用盒可以单独按 \(0.054\) 结算。

NR78 本身只读最终成功组、几何与实际规。需要光滑时，将每个范数的平方加 \(\beta^{-20}\) 再开方。因成功盒总数 \(\le Cn\)，全部附加项由 Cauchy 吸收。NR66 的临时分类、NR71 的相对规、未接受的高斯均不进入最后的截断或反向积分。NR72 的额外失败率计入 NR33 同一总例外。
