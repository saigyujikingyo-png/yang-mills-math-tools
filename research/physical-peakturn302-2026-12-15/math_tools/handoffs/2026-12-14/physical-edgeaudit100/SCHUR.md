# 用一个边界 Schur 补同时核对 (N9) 和 (U1)

本文只比较一次固定小盒极限后出现的两张标量高斯协方差。
记号对应 [NEUMANN §1–3](../physical-limitaudit100/NEUMANN.md)、
[RATEUP §1–2](../physical-limitaudit100/RATEUP.md) 和
[RATEDOWN §2–3](../physical-limitaudit100/RATEDOWN.md)。

## 两个二次型

在 \(B=[1,q]^4\) 的内部正边空间上记梯度为 \(d\)，内面旋度为 \(C\)，
混合面旋度为 \(L\)，其中外边作零延拓。因此 \(L\) 的每行恰有一项 \(\pm1\)。
它有 \(r=24(q-1)q^2\) 行，角棱处可多次读到同一条边。
令 \(W=\ker d^*\)，\(P_W\) 为其正交投影，\(A=C^*C|_W\)。
盒内闭一形式都是梯度，故 \(A>0\)。设
\[
  F=A^{-1},\qquad
  R=(I-P_{\operatorname{ran}(Ld)})L|_W,\qquad
  K=(A+R^*R)^{-1}.                                                \tag{1}
\]
这里下标投影都是欧氏正交投影。在全边空间出现时，\(F,K\) 在梯度方向补零。

\(F\) 是自由小盒的无散协方差，\(K\) 正是给定外场后的 (N4) 在 \(W\)
上的投影协方差。证明时只对固定 \(q\) 操作。对 \(h\in W\)，条件高斯的配方公式为
\[
 \langle h,K_B h\rangle
   =\sup_{b|_T=0}\{2\langle h,b\rangle-\|Cb\|^2-\|Lb\|^2\}.
\]
沿以边界为根的内部森林 \(T\) 积分，能为任意 \(b\) 找到边界值为零的
\(u\)，使 \((b-du)|_T=0\)。三项都不变，最后一项利用混合面只读边界切边。
所以可去掉森林约束。唯一分解 \(b=w+df\) 中 \(w\in W\)，\(f\) 模常数。
在所有 \(f\) 上最小化 \(\|Lw+Ldf\|^2\) 就得到 \(\|Rw\|^2\)。
于是 \(K_B=K\)。此处消掉的是完整的梯度空间。只保留 \(L|_W\)
会把边界标量势错锁为常数。

这一差别有格上的精确见证。坐标改从零开始，\(q\ge3\) 时令 \(w\)
为从 \((0,0,1,1)\) 张成于前两轴的单位面边界，按取向带符号。
则 \(d^*w=0\)，但 \(L^*Lw\) 仅保留从这个角点出发的两条边，
故 \(d^*L^*Lw\ne0\)，从而 \(\|Rw\|^2<\|Lw\|^2\)。
\(q=2\) 时 \(L^*L=3I\)，这一误差反而不可见。
另由全边空间等于 \(W+\operatorname{ran}d\)，有
\(\operatorname{rank}R=\operatorname{rank}L-\operatorname{rank}(Ld)\)。
前者数不同的边界切向边，后者数连通边界顶点减一，故
\[
 \operatorname{rank}(F-K)
 =4(q-1)\big[q^3-(q-2)^3\big]-\big[q^4-(q-2)^4\big]+1.
\]
这里用 (3) 的第一个等式及 \(F|_W\) 可逆。

## 不需要把两个无限格压缩相乘

由 (D2) 的逐轴正余弦分解，在 \(k\in\{0,\ldots,q-1\}^4\setminus\{0\}\)
上 \(F\) 乘 \(1/\lambda_k\)，重数 \(\#\{i:k_i>0\}-1\)。
每个方向的一维归一基函数至多 \((2/q)^{1/2}\)，频块内正交投影不增范数。
所以
\[
  \|F\|\le Cq^2,\qquad
  (F^j)_{ee}\le Cq^{-4}\sum_{k\ne0}\lambda_k^{-j}
       \le\begin{cases}C&j=1,\\ C\log(2q)&j=2.\end{cases}          \tag{2}
\]
末步按四维球壳及 \(\lambda_k\ge c|k|^2/q^2\)。
从 (1) 的逆矩阵恒等式得到
\[
  0\preceq F-K=FR^*(I+RFR^*)^{-1}RF\preceq FR^*RF ,
  \quad \operatorname{tr}(F-K)\le \operatorname{tr}(LF^2L^*)
               \le C q^3\log(2q).                                 \tag{3}
\]
自由迹除以 \(q^4\) 趋于 \(3g_4\)。原点附近 \(|k|\le\delta q\)
的贡献不超过 \(C\delta^2\)，其余用有界 Riemann 和，坐标超平面给零体积。
这样直接得到 (N9)，并有 \(\operatorname{tr}K^2\le Cq^4\log(2q)\)。
此处最后一式用各根单调性，未用平方映射的算子单调性。

对任意实数 \(z\ge0\) 还存在与 \(z\) 无关的边界上端
\[
\begin{aligned}
 0&\le \log\det(I+zF)-\log\det(I+zK)\\
  &=\log\det(I+RFR^*)-
        \log\det(I+R(A+zI_W)^{-1}R^*)\\
  &\le \operatorname{tr}(LFL^*)\le C q^3 .                         \tag{4}
\end{aligned}
\]
在 \(W\) 上把两个行列式各写成加入 \(zI_W\) 前后的精度矩阵行列式之比，
再用矩阵行列式引理即可。左端非负也由 \(K\preceq F\) 得到。
注意 (4) 的一致性限于两只有限矩阵间的替换误差。

## 角向投影与网

(N5) 中 \(P\le P_W\otimes I_D\)，差为秩至多 \(D\) 的正交投影。
对差的像选正交基，每个基向量拆为 \(D\) 个边分量。这些分量在 \(W\)
里张成的空间维数至多 \(D^2\)。记其在 \(W\) 内的正交补投影为 \(Q\)，则
\(Q\otimes I_D\le P\)。\(Q\) 依赖外场子列，却可在高斯积分前固定。

固定 \(q,b\) 后取趋于上极限的可行向量子列，先按 (N2) 的同一标架变换全部顶点。
门槛 \(\beta\sum |d_U p|^2\le L_0q^4\) 及 \(V_e\to1\) 保证极限是常向量 \(w\)，
\(y=\lim\sqrt\beta\, d_U p\) 可再抽取。室代表约束在变换后不变。
用 \(P_\beta T(X_*)=0\) 得 \(Py=PA_b w\)，不要求 \(\sqrt\beta X_*\) 有界。
由 (V5)，令 \(J_w\) 为颜色空间到 \([\mathfrak g,w]\) 的投影，
\[
 \liminf\beta\mathcal A_B
 \ge \|(I\otimes J_w)y\|^2
 \ge \|(Q\otimes J_w)y\|^2
 =\|(Q\otimes I_D)A_b w\|^2 .
\]
室壁和零点都只用最后这个固定 \(w\) 的切空间。若把 \(Q\otimes I_D\)
直接换成一般 \(P\)，投影可能混合颜色，等式失去依据。

交错给
\[
 0\le\log\det(I+zK)-\log\det(I+zQKQ)
 \le D^2\log(1+Czq^2).
\]
把 \(z=2t s_i(S_w)\) 逐色代入，结合 (4) 及自由频率求和，
就得到 (U2) 中每个固定方向的体积率 \(B_w(t)\)。在任意固定有界
\(t,|w|\) 上一致，因为 \(q^{-4}\operatorname{tr} F\) 有界，对 \(z\)
得到共同 Lipschitz 常数。这里还须控制随机最优方向。
\(Y=\sum_i\|P_W b_i\|^2\) 由 (2)–(3) 给
\(\log\mathbf E e^{cY/q^2}\le C q^2\)，故 \(Y>q^7\) 的概率至多
\(e^{-c' q^5}\)。在余集取可行域内 \(q^{-5}\) 网，最多 \(C_M q^{5D}\) 点，
二次型误差 \(O_M(q^2)\)，因 \(Q\le P_W\)。这复得 (U1) 的上端。
先固定格步 \(q\) 取 \(\beta\) 极限，才可作上述 \(q\to\infty\) 比较。
