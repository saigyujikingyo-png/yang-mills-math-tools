# 固定空间类型内，原有限荷矩阵中实际热态的计数

## 1　陈述

用[标记闭路](MARKER.md)的连通半单群、原立方 Wilson 转移 \(A\)、真空最大值 \(\lambda_0\)，以及[荷截断](TILT.md)的 \(A_P\)，取 \(u=0\)。在本文中能量是格点单位。记
\[
 V=L^3,\qquad g=\dim G,\quad \mathfrak a=\frac{g\pi^2}{45},\qquad
 \epsilon=(1+\beta)^{-1/4}[\log(2+\beta)]^{5/4}.
\]
取 \(\beta\to\infty\)，\(L\) 偶数且 \(L\ge\max(4,[(1+\beta)/\log(2+\beta)]^{1/4})\)。可随格选择任意一个中性空间类型 \(\tau\)，包括零动量 \(E_g\)。在 \(\Pi_\tau\) 上计 \(A\) 或 \(A_P\) 的正本征值 \(\lambda_i\)，按重数计能量 \(e_i=-\log(\lambda_i/\lambda_0)\)。**两个矩阵、所有类型都用同一 \(\lambda_0\)**。结论对二者一致。

* 若 \(n\to\infty,\ n^4\epsilon\to0\)，则
\[
               \log\sum_i e^{-n e_i}
                    =(\mathfrak a+o(1))\,V/n^3 .                      \tag{1}
\]
* 若 \(\epsilon\ll_{\rm lim} E/V\ll_{\rm lim}1\)，这里 \(x\ll_{\rm lim}y\) 表示 \(x/y\to0\)，则
\[
          \log\#\{i:e_i\le E\} =
             \left(\frac{4}{3^{3/4}}\mathfrak a^{1/4}+o(1)\right)
                  V^{1/4}E^{3/4}.                                    \tag{2}
\]
  对任意固定 \(0<\theta<1\)，只计 \((1-\theta)E< e_i\le E\) 也有同一主项。这里的 \(E\) 是能量，空间边数为 \(3V\)。

(1) 与 (2) 也适用于全物理空间。基本表示 \(SU(2)\) 时可把 \(P\) 换成[前轮 Bessel 总荷截断](../../2026-12-10/charge-window/CIRCLE.md)，只要沿用该稿的热权余量。保留秩 \(\exp(gV\log\beta+O(V))\)、此处的实际热权、指定物理能窗内的谱重数是三个不同的问题。

## 2　有限荷截断不改变 (1)

先取偶数 \(n\ge4\)。全物理空间的 \(\log Z(n)\) 满足[原压力式 (2)](../charge-pressure56/README.md)，给出 (1)。[闭路式 (1)](MARKER.md) 支付至多 \(Cn\log(2+\beta V)\) 的对数损失。确有
\[
                 n^4\log(2+\beta V)/V\longrightarrow0 ,
\]
因为 \(\log(2+\beta V)/V\) 随 \(V\) 下降，而最小 \(V\) 已有量级 \((\beta/\log\beta)^{3/4}\)。所以 (1) 对 \(A\) 在每个空间类型内成立。

为移到 \(A_P\)，设 \(Z_\tau^A=\operatorname{Tr}\Pi_\tau A^n\)，这里暂不归一。利用投影与转移对易、\(A-A_P\succeq0\)，以及[荷截断式 (1)](TILT.md)，有
\[
  \begin{split}
 0&\le \operatorname{Tr}\Pi_\tau(A-A_P) A^{n-1}
                  \le\operatorname{Tr}(A-A_P)A^{n-1}\\
  &\le \eta\operatorname{Tr}A^n\le
      \eta e^{Cn\log(2+\beta V)} Z_\tau^A=:\eta' Z_\tau^A .
  \end{split}
\]
可取 \(\eta=e^{-3V}\)，或在对应的 \(SU(2)\) 专用截断中取 \(\eta=e^{-3V/1200}\)。两者均有 \(n\eta'\to0\)。用 Schatten Hölder 估计 \(\operatorname{Tr}\Pi_\tau A_P A^{n-1}\)，再用有序本征值单调性得
\[
       (1-\eta')^n Z_\tau^A\le\operatorname{Tr}\Pi_\tau A_P^n
                         \le Z_\tau^A .
\]
\(P\) 有限秩，\(A_P\) 的非零谱与 \(PDD^*P\) 相同。这说明结论在真正有限的矩阵上保留。两侧同除 \(\lambda_0^n\) 后，按能量非负在最近两个偶数间夹逼可允许任意实数 \(n\to\infty\)。

## 3　从圆周迹到能量段

令 \(L(n)=\log\sum_i e^{-n e_i}\)，符号 \(L(n)\) 在此只代表对数迹。上端直接取
\[
   \log\#\{e_i\le E\}\le nE+L(n),\qquad
                n=(3\mathfrak a V/E)^{1/4}.
\]
此 \(n\) 满足 (1) 的条件，得到 (2) 的上端。

下端固定 \(0<\delta<\theta/3\)。设
\[
       E_0=(1-\delta)E,\qquad n_0=(3\mathfrak a V/E_0)^{1/4}.
\]
给态 \(i\) 概率 \(\exp[-n_0 e_i-L(n_0)]\)。对任意充分小的固定 \(t>0\)，上尾 \(e_i>(1+\delta)E_0\) 的对数概率至多
\[
        \left((1-t)^{-3}-1-3t(1+\delta)+o(1)\right)
                           \mathfrak a V/n_0^3 .
\]
下尾 \(e_i<(1-\delta)E_0\) 对应的括号为
\((1+t)^{-3}-1+3t(1-\delta)+o(1)\)。两者均严格为负，而 \(V/n_0^3\to\infty\)。因此中间段的总概率趋一。段内每一态概率至多 \(\exp[-n_0(1-\delta)E_0-L(n_0)]\)，且整段包含在 \(((1-\theta)E,E]\) 中。取对数后再令 \(\delta\downarrow0\)，即得 (2)。无需对带误差的渐近式求导。

## 4　尺度与证伪

固定物理能窗对应 \(E=a E_{\rm phys}\)，远低于 (2) 的适用区间。由[原压力上端](../charge-pressure56/README.md) 可得全空间
\[
         \log(1+\#\{i:e_i\le a E_{\rm phys}\})
         \le C\{1+V^{1/4}(aE_{\rm phys})^{3/4}+V\epsilon^{3/4}\}.
\]
即使如此，最后一项对十月序列仍发散。

为检验逻辑，给任意满足 (1) 的谱表直和一份零动量 \(E_g\) 双重态，格点能量取 \(a^2\)。每个有限格仍只有一个真空，能窗计数只相差至多二，(1) 的对数迹至多多出 \(\log(1+2/\sum e^{-n e_i})\)，不影响 (1)、(2)。但新增态物理能量为 \(a\to0\)。这只是抽象正转移谱的检验，没有把额外双重态引入原作用，也没有给它指定连续局域场矩阵元。要从这里决定物理隙，仍须估计低能扇区的原动力学，或证明它们与相应稠密局域场的耦合消失。
