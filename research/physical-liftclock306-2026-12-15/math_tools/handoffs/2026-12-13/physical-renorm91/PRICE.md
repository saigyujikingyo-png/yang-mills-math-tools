# 单步生产保留全程标量结论的另一种改写

[SUFFIX §4](SUFFIX.md) 逐项拆开了原 Alloy。这里给另一种纸面证明，以便检查未使用的价格前提有没有隐藏在中间步骤里。这种改写保留原 Alloy 的所有字段，原 \(\mathrm{Stock.Tabs}\) 结论也保留。唯一放宽的数值式为 Overlay/Schedule 第 95 行。改写只用于辅助时钟。原历史、原 Selected 和原 Wilson 启动对象均不变。

## 1　原价格的用途

源码路径相对十月快照的 YM/。写 \(\ell_j=\log\mathscr L_j\ge\log3\)，\(C_j\) 为阶段 \(j\) 参数，\(b(z)=\lceil(\log z)^2\rceil\)，\(c=c_G\)。Overlay/Schedule 第 90–95 行的 \(\mathrm{Priced}(W)\) 先要求逐阶段的覆盖数增长上端。第二条要求对每个 \(j>\mathrm{first}\) 和每个 \(\gamma,s\in\mathbb R\)，只要 \(s\ge0,\ s\ge W.\mathrm{scaleEntry}(j,\gamma)\)，就有
\[
    \Phi_j(\gamma+cs)
        :=\mathscr L_j^4 b(\gamma+cs)^8\,
          \mathrm{Vac.fiat}(G,C_j,\gamma+cs+c\ell_j)
           \le j^{-1}(s+\ell_j).
                                                                  \tag{P1}
\]
本页用 \(\mathrm{Priced}_*(W)\)，保持以上量词与第一条，只将 (P1) 右端乘 \(1+\gamma^{20}\)。任一原价立即蕴含新价。

Overlay/Prior 第 15–18 行的 \(\mathrm{Tabs}(a)\) 要求逐层增长上端和每个 \(\varepsilon>0\) 最终小于 \(\varepsilon\) 倍对数尺度的费用。Overlay/Schedule 第 111–129 行的 \(\mathrm{consumes}\) 对新价仍成立。确实，固定 \(\mathrm{Paid}\) 的时钟以后 \(\gamma\) 为固定 \(\mathrm{Bar.value}\)，而 \(J_{i+1}\to\infty\)。因此
\[
                        (1+\gamma^{20})J_{i+1}^{-1}\to0 .
\]
在第 122 行使用这个数列，按第 124–129 行乘非负尺度并用 \(h.\mathrm{paysHigher}\) 即得**完全相同**的 \(\mathrm{Tabs.cheap}\)。逐层增长证明不变。原 \(\mathrm{raises}\) 的证明在第 109 行再用 \(1\le1+\gamma^{20}\) 即可。新价沿增大 betaEntry、scaleEntry 的传递仍为逐点操作，包括 Next/SCHEDULE/Post 第 72–74 行、Push/PRICE_COMPILER/Post 第 43–45 行和 Further/PHYSICAL_PERIOD_LIMIT_F933/Timetable 第 210–226 行。因乘数只依赖原式的全称变量 \(\gamma\)，前后价中该数相同。

## 2　给截取后的真实时钟付新价

沿 SUFFIX 第 2–3 节。令 \(\Delta=\log d_m\)，\(\gamma_*=\bar\beta+c\Delta+u=x_m\)，新时钟从旧 \(m\) 起，保留该文新 shells、growth、betaEntry、Wait。只把原文设为 0 的 scaleEntry 改为
\[
 W'.\mathrm{scaleEntry}(j,\gamma)=
 \begin{cases}
      W.\mathrm{scaleEntry}(j,\bar\beta)-\Delta,
                                        &\gamma=\gamma_*,\\
      W.\mathrm{scaleEntry}(j,\gamma),&\gamma\ne\gamma_*.
 \end{cases}                                                       \tag{P2}
\]
Price/Intent 第 115–120 行只要求这是实函数。对新的 \(\mathrm{first}=J_m\) 以上的严格较高阶段，原 \(W\) 已有 \(W.\mathrm{scaleEntry}(j,\bar\beta)\le\log d_i\)。因此改写后的门槛至多 \(\log(d_i/d_m)\)，正好为新时钟的该层对数尺度。其余 \(\mathrm{Paid}\) 条件均不读此项。旧 stage、post、Protection 和各算子不变。

核对 (P1) 的新价。若 \(\gamma\ne\gamma_*\)，由旧价直接得到。设 \(\gamma=\gamma_*\) 且 \(s\ge0\) 符合 (P2)。令 \(z=\bar\beta+c(\Delta+s)>1,\ l=\log(1+u)\ge0\)。则
\[
 b(z+u)\le (3+2l^2)b(z),\qquad
 \mathrm{Vac.fiat}(G,C_j,z+c\ell_j+u)
             \le(1+l)\mathrm{Vac.fiat}(G,C_j,z+c\ell_j).
\]
第一式由 \(\log(z+u)\le\log z+l\) 和 \(b(z)\ge1\)。第二式由 Vac/Treasury 第 111–113 行，所有不随 \(z\) 变的项均非负，其中对数项为
\(4\dim_{\mathbb R}G.\mathrm{Mat}\,[\log16+\frac12\log(z+c\ell_j)]\)。
代入旧价 \((\bar\beta,s+\Delta)\)，得
\[
 \begin{split}
  \Phi_j(\gamma_*+cs)
      &\le (3+2l^2)^8(1+l)(1+\Delta/\log3)\, j^{-1}(s+\ell_j)\\
      &\le (1+\gamma_*^{20})\, j^{-1}(s+\ell_j).
 \end{split}
\]
末行对充分大的 \(h\) 一致，因为 \(l\le\log\gamma_*\)，\(\Delta\le\gamma_*/c\)，右侧留有严格幂余量。覆盖数增长与旧价相同。得到 \(\mathrm{Priced}_*(W')\) 的完整证明和真实截取时钟的原 \(\mathrm{Tabs}\)。此论证还适用于不截取、只上移 \(\bar\beta\) 的情形，取 \(\Delta=0\)。

## 3　两条证明的核验范围

[price.py](price.py) 加参数 --diff 只输出一个文件的三处候选改动。由 Org/Input 第 42–54 行，Alloy 的 \(\mathrm{prices}\) 仍全保留，含义按上面逐点更新。单步生产的 Repeat 子树本身均无需改写。此法与 [extract.py](extract.py) 不同时使用。后者为 SUFFIX §4 的直接拆包方法，新增平行的 OneStepAlloy 结构，仅在通向 Roost/Foundry 的 Repeat 子树替换 22 处类型注记。由上述 \(\mathrm{Tabs}\) 证明，若在这条拆包路线的数学推导中另需 \(\mathrm{Stock.consumes}\) 的原输出，也能直接提供。

两种源码变换均已在原目录上通过 Git 只读的补丁可应用性检查。均未实际应用或编译。两份候选改动只核对各自的命题形状，尚未包含在 Lean 中构造截取时钟、验证局部字段及 (P2) 的代码。这里仍以纸面逐项推导为依据。
