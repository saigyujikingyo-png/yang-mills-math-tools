# 两种完整热浴下都不能单靠传播去掉硬窗对数

本例针对 [SW4–6](Window.md) 的推理边界。它有真后验、完整条件重抽、正律、每次首读密度峰值至多二，且 \(n=d^3\)。先固定 \(b\) 送 \(d\to\infty\)，再送 \(b\to\infty\)。对任意 \(a=o((\log d/d)^2)\)，每一步的 \(s_x(a)=0\)，但原交换满足
\[
 S^{[b]}/b\longrightarrow 1\qquad\text{依概率}.
\]
这是局部乘积模型，不具四维 Wilson 作用、指定相或同史峰前件。仅要突破逐边硬窗这一步，须加入传播和单边峰值以外的信息。

## 信息量

取 \(n=d^3\) 条独立 Ising 圆链，每条周长 \(4d\)。用公平自旋先验和逐键正权 \(1+\rho\sigma_j\sigma_{j+1}\)，令
\[
 \delta=\sqrt{b/d^3},\qquad \rho=\delta^{1/d},\qquad d^3>b.
\]
亦可在每点用独立 \(SU(2)\) Haar 先验，以 \(\operatorname{sgn}\operatorname{ReTr}U\) 代自旋，实际读取、热浴均对完整 \(U\)。给自旋后其余自由度无关。\(A\) 读各链的零点，\(B\) 读各链的 \(\pm d\)。没有侧壁，另给独立侧壁亦可。每条链记三值为 \(X,U,V\)。逐段积分用
\(\frac12\sum_z(1+a xz)(1+b'zy)=1+ab'xy\)，得
\[
 p(x,u,v)=\frac{(1+\delta xu)(1+\delta xv)(1+\delta^2uv)}
 {8(1+\delta^4)},\qquad
 i_1=\log\frac{(1+\delta XU)(1+\delta XV)}{1+\delta^2UV}.
\]
由 \(E XU=E XV=(\delta+\delta^3)/(1+\delta^4)\)，\(E UV=2\delta^2/(1+\delta^4)\)，得
\[
 E i_1=\delta^2+O(\delta^4),\qquad
 \operatorname{Var}i_1=2\delta^2+O(\delta^4).
\]
把端点换成独立另一样本，均值改成 \(-\delta^2+O(\delta^4)\)，方差仍 \(O(\delta^2)\)。所以总 \(i/b\to1,\ D_\times/b\to4\) 依概率，直接用独立链求和和 Chebyshev 不等式即可。第二份按原联合律抽。

## 逐前缀谱

任何固定读序下，已读前缀只钉别的链。在当前链上线性自旋空间 \(V_1=\mathrm{span}\{\sigma_j\}\) 对每色热浴封闭，因为
\[
 Q_j\sigma_j=\frac{\rho}{1+\rho^2}(\sigma_{j-1}+\sigma_{j+1}),\qquad
 q=\frac{2\rho}{1+\rho^2}<1 .
\]
按 \(j\bmod4\) 着色。各色作用矩阵系数非负，更新行之和为 \(q\)，其余行是恒等行。自旋线性独立由严格正律得到。取随机一色 \(P=\sum Q_c/4\)，行和为 \((3+q)/4\)。取回文 \(P=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\)，每行首次遇自身更新颜色时总和降到 \(q\)，再右乘次随机矩阵不会升高。因此在该不变空间，谱顶上界分别为 \((3+q)/4\) 和 \(q\)。这个论证只需行和给谱半径上界，未假定自旋在原 \(L^2\) 中正交。

当前实得自旋为 \(x\) 时，随机色方案首读 \(z_x=x Q_0^{\rm site}\sigma_0\)，回文方案 \(z_x=xP\sigma_0\)。两者都在 \(V_1\)，故硬窗质量在
\[
 a\le(1-q)/4=\frac{(1-\rho)^2}{4(1+\rho^2)}
 \sim \frac9{32}\left(\frac{\log d}{d}\right)^2
\]
时同时为零。回文更可放到 \(a\le1-q\)。其余链即使未冻结也不影响此不变空间。相较之下，若改为随机奇偶两色，谱隙下端为 \((1-q)/2\sim(9/16)(\log d/d)^2\)。在 \(l=d-1,K=2,n=d^3\) 下把 SW6 的 \(1/d\) 余量放为 \(1/\log d\)，上端窗宽的主系数也是 \(9/16\)。故在这类局部更新上，连两色方案的主系数也有反向对照。
