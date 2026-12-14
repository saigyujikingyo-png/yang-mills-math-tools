# 固定总变差误差下的两片正秩

用自然对数。总变差取一范数的一半。沿 [BITS](BITS.md) 的真实各向同性原盒、指定提取、正能窗及斜向几何输入，设某支撑相在 \((0,g)\) 有正谱，
\(b=C\log R+O(1),\ Cg<3/2\)。记 \(P_b\) 为只读两张完整原片的真联合律。取
\[
 r_\epsilon(P_b)=\min\big\{r:\ {\rm TV}\big(P_b,\sum_{j=1}^r w_j
             Q_j^X\otimes Q_j^Y\big)\le\epsilon\big\}.
\]
权非负、和一。每个分量两侧可取不同的概率分布。片内无独立假设。以下把 (20) 的正概率变成一个正秩下端，不需要另加次高斯假设。

## 1　只需条件互信息上端

设 \(A,B\in\{\pm1\}^M\)，在某个律 \(H\) 下满足
\[
       E_H(A\cdot B)\ge T,\quad
       M\log2-\mathcal H_H(A),\ M\log2-\mathcal H_H(B)\le d,
       \quad I_H(A:B\mid J)\le D ,
\]
其中 \(\mathcal H\) 表示 Shannon 熵，\(J\) 最多取 \(r\) 个值。则
\[
             T\le 2(\log r+d+D)+\sqrt{2MD}.                         \tag{21}
\]
证明取 \(C_i=(J,A_{<i},B_{<i})\)，\(m_i=E[A_i\mid C_i],n_i=E[B_i\mid C_i]\)。先用完全的熵差恒等式
\[
 \begin{split}
 I_H(A:B\mid J)
 &=\sum_i I_H(A_i:B_i\mid C_i)\\
 &\quad+\sum_i I_H(A_i:B_{<i}\mid J,A_{<i})
            +\sum_i I_H(B_i:A_{<i}\mid J,B_{<i}).
 \end{split}
\]
这三个和各非负。第一项与 Pinsker、Cauchy 给
\(T\le\sum_i E(m_i n_i)+\sqrt{2MD}\)。
后两项连同 \(I(A:J),I(B:J)\le\log r\) 给
\[
 \sum_i E m_i^2/2\le
 \sum_i[\log2-\mathcal H(A_i\mid C_i)]\le d+\log r+D
\]
及 \(n_i\) 的同式。第一步是对公平位的 KL 至少为偏均值平方的一半。再用
\(2m_i n_i\le m_i^2+n_i^2\) 即得。若要略省常数，可把右边 \(2D\) 改为 \(D\)。
与[第 96 轮二态 (18)](../physical-sheet96/BINARY.md)相比，真实两栏的配对无须是坐标直积。

若 \(H_A\le K\mu\)，\({\rm TV}(\mu,U_M)\le\delta\)，\(U_M\) 是均匀位串，则
\[
 M\log2-\mathcal H_H(A)
       \le\log(2K)+2K\delta\,M\log2 .                              \tag{22}
\]
在 \(\{\mu>2U_M\}\) 上用 \(\mu\) 质量至多 \(2\delta\)，其余点用
\(H_A/U_M\le2K\)。对 \(B\) 同理。
只把总变差乘位数，没有将一个绝对误差放大到指数。

## 2　薄片生成的结论

取 [BITS (20)](BITS.md) 的 \(\gamma\) 及事件，令 \(A=B^-,B=B^+\)。
在 [BRIDGE (12)](BRIDGE.md) 的 \(H\) 下，有
\[
 T=M e^{-\gamma b}/8,\quad d=O(1),\quad
 D=O_{a_0}\big(1+(\log r)h/R\big).
\]
确实 (18) 取 \(A\) 的精度指数为 10 即够，(22) 用 \(K=2/a_0\)。给分量后的条件互信息由 (12) 对符号表数据处理得到。适用任意 \(\epsilon\le a_0/100\)。令 \(L=\log(2R)\)，有 \(h=O(L^2), M\asymp R^3/L^{12}\)。代入 (21)，由于 \(M e^{-2\gamma b}\to\infty\)，常数和 \(\sqrt M\) 项可吸收，得
\[
 \boxed{\quad
 \log r_\epsilon(P_b)
   \ \ge\ c_1 M \min\big\{e^{-\gamma b},(R/h)e^{-2\gamma b}\big\}.
 \quad}                                                             \tag{23}
\]
若选择实际 \(h\) 未取最小，保留相应的 \(R/h\)。这是薄片下端。对于直接读取两条宽 \(h\) 外带的实验，不用 (9)，直接在真事件中再截去 \(B_0\) 即有 \(D=O(1)\)，故只保留第一项。该厚带结论在同轮 [CHESS](../physical-thick97/CHESS.md) 和 [WINDOW](../physical-thick97/WINDOW.md) 中还有固定厚度的输入。

由于 \(\gamma<g\)，(23) 蕴含某个 \(\epsilon>0\) 和全部严格幂次
\[
    \boxed{\quad 0<\alpha<\min(3-Cg,4-2Cg)
       \quad\Longrightarrow\quad \log r_\epsilon(P_b)>R^\alpha .\quad} \tag{24}
\]
对每个充分大的原盒、每盒全部充分深的指定细化成立。低窗可选得严格，所以 (24) 也不需要在等号附近认为 \(\log R\) 的损失是常数。若 \(Cg=3/2\) 而窗仍是开窗，先缩到 \(g'<g\) 仍含正谱，故 (24) 同样成立。若 \(Cg>3/2\)，只对能缩到上述范围的低窗作此推断。

反向，沿同一提取能以总变差趋零、\(\log r\le R^{\alpha+o(1)}\) 实现时，每个指定支撑相有
\[
      \Delta_\xi\ge\frac1C\min\left\{\frac32,\ 3-\alpha,\
                                       \frac{4-\alpha}2\right\}
          \qquad(0\le\alpha<3).
\]
该式没有提供构造正混合的办法。将误差称为固定，指一个由正窗和原源决定的正阈值。相混合时不能擅自改为每个预定的 \(\epsilon<1\)。

## 3　哪些报告能一起用

* 若某报告 \(P_{\rm rep}\) 经两个逐栏核能以总变差 \(o(1)\) 还原 \(P_b\)，该报告也有 (24)。因为每个分量在两个核下仍为乘积，误差经核收缩再加还原误差。可直接使用[第 95 轮 BOUNDED (B4)](../physical-pair95/BOUNDED.md)中未隐藏中心的真实粗带。
* 若每侧各自隐藏了至多 \(m\) 个离散可能，只有单侧还原而没有真实联合还原，不能从一个正乘积自行猜回真实配对。可在 (12) 的路线用均匀猜回复原。真提升相对猜回的真报告律被 \(m^2\) 支配，故在整表上多付 \(2\log m\)。具体地，先在报告律下去掉 \(P_{\rm rep}>2Q_{\rm rep}\) 的坏事件，再按真条件提升到薄片，坏质量至多 \(2\epsilon\)。对 (10) 所需的信息尾，在真提升下另有
\[
       D_b\le D_{\rm rep}
          -\log p(i\mid A_{\rm rep})-\log p(j\mid B_{\rm rep}).
\]
确定性报告下直接按两个隐藏索引分解密度。若分别用本侧私有种子生成报告，先给两侧都加上各自的报告。新两栏对边缘积的密度比仍为原来的 \(e^{D_b}\)，因为逐侧报告核在分子、分母中相同。再用报告加本侧索引列出原片，仍得同一式子。两项各超过 \(\log m+s\) 的真概率至多 \(e^{-s}\)。由 (10) 应用于报告和并集界，(9) 中 \(\tau\) 增加 \(2\log m+O(1)\) 即可。于 (11) 先由正混合猜回薄片，再独立生长，额外密度比至多 \(m^2\)，(21) 的 \(D\) 增加 \(2\log m\)。因此 \(m=R^{O(1)}\) 或 \(\log m=R^{o(1)}\) 都不改变 (24) 的严格幂次。若报告本身再有 \(o(1)\) 的联合恢复误差，先恢复到有限隐藏的那张表，再用上述论证。
* 这段有限隐藏只适用于可列出候选的可逆损失，不能把相对权误差很大的连续退化映射当成有限标号。

## 4　后段的具体缺口

\(Cg\le1\) 时 (24) 给所问的 \(3-Cg\)。在 \(1<Cg<3/2\) 时这里只得到 \(4-2Cg\)，较[第 95 轮 (52)](../physical-order95/RANK.md)提高一个幂次。要把后段也推到第一项，本证明中足够的是在 (12) 的提升下将
\[
 I_H(A:B\mid J)=o(M e^{-2\gamma b})
\]
保持到全部所需的 \(\log r\) 预算，或者另找对同一真实配对有效的正生成论证。单看完整补弧的条件信息不能把 \(h/R\) 再普遍多换一个 \(1/R\)，见 [RESET](RESET.md)。该对照只否定这个中间估计，原片的更强正秩下端仍待判定。
