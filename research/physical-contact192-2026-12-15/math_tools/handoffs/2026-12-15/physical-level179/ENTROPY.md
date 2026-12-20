# 标签所携信息的保留与时长平台

2026-12-17。\(A_v=A(U_v)\)，\(A_0\) 为初号。沿 [LV15–23](COVARIANCE.md) 的先验和矩阵约定，熵以自然对数为底。定义
\[
        p_\infty=\lim_{T\to\infty}\lim_{X\to\infty}p(Tv_0)
\]
时，先在原子列上按正有理 \(T\) 作进一步子列使概率存在。也可只用所有正整数 \(T\)，不改结果。不要将两限互换。固定有限格先送 \(T\to\infty\) 会只剩常数。

## 一　传递到全部时长

[LV3、LV9、LV13–14、LV20、LV23](SPARSE.md) 中 \(p(v)\) 都可在相应子列极限换为 \(p_\infty\)，因为结论对每一个固定倍数均成立，左侧报告读数与倍数无关。还有对固定 \(v=C_0 v_0\)、\(t>0\)，
\[
 d_Y\ \ge\ p(v)+{p(2v)-p(v)}-o(1)
 \ \ge\ p(v)+e^{-C_0t}\left(p(v)-C/t\right)-o(1).
 \tag{LV24}
\]
第二步由 LV22。若 \(\zeta_X\) 表示
\(\sum_i\|\mathbf1_{\{\lambda v_0\in\,\cdot\}}(H_0)\mathbf1_{\{A=i\}}\|^2\)，则 EX96 给其紧性。在弱收敛子列
\(p_\infty=1-\zeta(\{0\})\)。报告后验碰撞率只由该零原子的质量上控，正能谱尾的位置无需辨认。这里是同一放大辅助谱，绝非物理传递零能重数。

## 二　把条件律小球转成 Shannon 量

以下改用 [TF8、16](../physical-transfer178/CLUSTERS.md) 的
\(D_*/(k_0\ell^2)\to\infty\)。给 \(A_0=j\) **另抽** \(Y\sim\mu_j^{\otimes r}\)，独立于辅助轨道中其余一切。在 \(r\) 固定时，一份 TV 误差乘 \(r\) 控制这些乘积律的 TV。任意 \(0\le v\le C_0v_0\)，有
\[
 I(A_0;Y\mid A_v)=o(\ell),\qquad
 I(A_0;A_v)\ge I(A_0;Y)-o(\ell).
 \tag{LV25}
\]
第二式中的 \(I(A_0;Y)\) 可以直接取真实同场多处报告的信息，按 LV15 前的联合 TV 比较。第一式须保持另抽。它不能直接断言给定初号后原场的实际报告与扩散终号条件独立。

证明。使用 TF16 的例外集 \(S_X\)，在其内按小球取一个代表号 \(c(j)\)，其外记 \(c(j)=0\)。给 \(A_v=k,c(A_0)\)，替代输出 \(\widetilde Y\) 分别从 \(c(A_0)\) 代表行或 \(k\) 行抽出，无需知道其余信息。TF16 对 \(S_X^2\) 外按 Cauchy 及球直径给
\[
 {\rm TV}\big({\cal L}(A_0,A_v,Y),{\cal L}(A_0,A_v,\widetilde Y)\big)
 \le r\left(o(1)+\sqrt{\sum_{(j,k)\notin S_X^2}W_{jk}(v)d(j,k)^2}\right)=o(1).
 \tag{LV26}
\]
这里 \(d\) 用 Hellinger 根距离。若两联合律 TV 至多 \(\epsilon\)，有限首字母 \(A_0\) 在任意其余坐标下的条件熵差至多 \(h(\epsilon)+\epsilon\log M\)（精确取实际 TV，先分出共同部分，再向两律各给是否分出的位）。故只损失 \(o(\ell)\)，而 \(I(A_0;\widetilde Y\mid A_v)\le H(c(A_0))=o(\ell)\)。由链式法则得 LV25。整个证明不需要输出空间有计数测度，也没有将 TV 误差代入原生连续熵。

如果给 \(Y\) 的名单 \(\mathcal L(Y)\) 长至多 \(X^{\gamma+o(1)}\)，漏号率 \(\delta\)，\(0\le\gamma<1\)，则
\[
 H(A_0\mid A_v)\le H(A_0\mid Y)+o(\ell)
       \le [\gamma+\delta(1-\gamma)]\ell+o(\ell).
 \tag{LV27}
\]
第一式保留条件熵的原系数，第二式只用是否漏号的一位和两种名单大小。由时间反演也有 \(H(A_v\mid A_0)\) 同界。若一份真实报告能把原号压缩到对数 \(o(\ell)\) 的名单且漏率趋零，则真实辅助两号的条件熵也为 \(o(\ell)\)，即使换号概率未必趋零。此结论对稀有大分支只控平均。

## 三　例外集的总质量

令 \(s_X=\Pr(A\in S_X)\)。给是否例外，再给例外类的代表号，例外集内的报告可与只按代表行抽出的报告比较。同样的 TV 论证和 \(p_j\le 5/(4M)\) 给
\[
 H(A_0\mid Y)\ge
          s_X\log(4Ms_X/5)-o(\ell),\qquad
 s_X\le H(A_0\mid Y)/\ell+o(1).                             \tag{LV28}
\]
若 \(s_X=0\) 取 \(s_X\log s_X=0\)。因为 Hellinger 根距离平方至多二，故
\[
 \sup_{0\le v\le C_0v_0}\sum W_{jk}(v)d(j,k)^2
         \le 2H(A_0\mid Y)/\ell+o(1).
 \tag{LV29}
\]
后验熵损失次于 \(\log X\) 即可在 TF16 中去掉全部例外。该条件比逐行均匀稀疏要求弱在允许少量大团，也不要求近乎完全解码。若只满足 LV1，这一段仍然适用于固定有限报告（输出类别数有共同上界），因为此时可取指示向量，且 \(\ell^1\) 与 \(\ell^2\) 在共同有限维等价。对于无限字母的全部 Shannon 成本，本轮没有用 LV1 代换 TF8。
