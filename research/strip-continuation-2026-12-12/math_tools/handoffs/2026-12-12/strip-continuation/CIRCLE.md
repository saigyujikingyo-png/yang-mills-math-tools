# 四种长度与近端余量的逐项核算

[第 61 轮主稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md) 的压力输入可以同一套原 Haar 圆直接读。这里独立检查其中的条件信息、长周期费用及可扣除的量。[DRIFT](DRIFT.md) 的记号沿用。把一次固定物理平移取为单位，\(R\ge2\)。

## 1　短弧的精确收支

令
\[
 \pi(x)=K_R(x,x)/Z_R,\qquad
 h_s=\int p_s\log\{K_s/\sqrt{\pi\pi'}\},\quad g_s=h_s-h_{R-s}.
\]
其中 \(\pi'=\pi(y)\)。对于 \(s,l>0,\ s+l<R\)，相对真实四维整圆，直接分解三片律和两种边缘有
\[
 I_l(s):=I(X_0;X_s\mid X_{-l})
      =h_s-h_{s+l}-(h_{R-l}-S(R)).                                  \tag{16}
\]
例如似然比是 \(Z_R\pi(X_{-l})K_s(X_0,X_s)/
 [K_{s+l}(X_{-l},X_s)K_{R-l}(X_0,X_{-l})]\)。相对质量至多一的开弧律
\(\sqrt{\pi(x)}K_l(x,y)\sqrt{\pi(y)}\) 取相对熵得到 \(h_{R-l}\ge S(R)\)。核的算子范数为一，故质量条件成立。若 \(s<v<R-l\)，割断 \(X_s,X_{-l}\) 使另外两片条件独立，由信息链式法则得到
\[
 I(X_0;X_s\mid X_{-l},X_v)= I_l(s)-I_l(v).
\]
只留第一项可能计入一个在更远片仍然共享的标签。见 [EXAMPLE](EXAMPLE.md)。

写 \(D_+(s)=D(p_s\Vert K_s^2/e^{S(2s)})\)，\(D_-(s)=D_+(R-s)\)。用 (12)、(16)，相减得
\[
\begin{split}
 I_l(s)= {}&J_R(2s)+S(2R-2s-2l)-S(2R-2s)\\
 &-D_+(s)-D_-(s+l)-2(h_{R-l}-S(R))-I_l(R-s-l).                      \tag{17}
\end{split}
\]
两项散度的时间参数不同。长圆增量在 \(2s+2l<R\) 时由凸性上控为
\(2l[S(R)-S(2R)]/(R-2s-2l)\)。特别地 \(l\le1,\ 2s+2l\le R/2\) 给 \(I_l(s)\le J_R(2s)+4[S(R)-S(2R)]/R\)。这一步不能删掉 \(S(R)-S(2R)\) 而保持其他项不动。

## 2　用同一圆的中间信息替换

设 \(4\mid R/a\)，\(d_i=I_a(i)\)，\(u=h_{R-a}-S(R)\)。定义
\[
 \chi=\frac{2}{R}\sum_{i=R/4}^{3R/4-a}d_i
      =\frac{2}{R} g_{R/4}-u/a .
\]
这里求和步长为 \(a\)。有 \(0\le\chi\le2[S(R/2)-S(R)]/R\)。
在 \([s,s+l]\subset[s,R-s]\)，\(s\le R/4\) 时，(12) 及 (16) 给
\[
 \begin{split}
 I_l(s)&\le\sum_{i=s}^{s+l-a}d_i
      \le g_s-g_{s+l}-2(l/a)u\\
      &\le 2l\chi+(2+4l/R)J_R(2s).                                  \tag{18}
 \end{split}
\]
首行第一步由真实圆的一串切片成立。将 \(I(X_0;X_s\mid X_{-l})\) 展为
\(I((X_{-l+a},\ldots,X_0);X_s\mid X_{-l})\)，先切 \(X_0\) 可见两式相等。反向展开时，早先的片在已给当前片后仍属额外条件。若 \(Y\) 是新片、\(Z=X_s\)、\(C\) 是当前片、\(W\) 是所有更早片，则给 \(C,Z\) 后 \(Y,W\) 独立。因此 \(I(Y;Z\mid C,W)=I(Y;Z\mid C)-I(Y;W\mid C)\)。第二步用 \(I_l(R-s-l)\) 对应的逐步和非负。最后代入
\[
  g_s-g_{s+l}=\widetilde g_s-\widetilde g_{s+l}+2lm,\qquad
  m-u/a=\chi-2\widetilde g_{R/4}/R .
\]
这里 \(m\) 可以很大。若单用 \(J_R\)，(18) 仍有 \(\chi\)。[PAIR](PAIR.md) 给双端响应另一种检验。

## 3　裸圆与物理范围

\(A_R=2S(R)-S(2R)=2F(R)-F(2R)\)，\(S_2(t)=2S(t)-S(2t)\)。由单调及凸性，对 \(0<t\le R/2\) 有
\[
\begin{gathered}
 \mathcal B=J_R(t)+A_R/R\le S_2(t)-(1-1/R)A_R\le S_2(t),\\
 S(t)\le J_R(t)+2A_R\le 2R\mathcal B,\qquad
 0\le\Gamma\le S_2(R/2)\le2S(t)\le4R\mathcal B .
\end{gathered}
\]
第一行首差是 \(S(t)-S(2t)-S(2R-t)+S(2R)\)。斜环上端还用到了第 59 轮实际几何。故只要 \(\mathcal B\) 在候选失败格有多项式上端，[STRIP](STRIP.md) 的最远条件就自动成立，先固定 \(R\) 再细化。\(J_R\) 单独没有这个代数推论。

对于 \(1\le t\le K\log R\)，取 \(s\ge t/2\)，正反两源各留完整空弧。上游 [PRESSURE (21)–(23)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md) 仍须原支撑相、固定正窗和有界代理。把 \((1+t)^3\) 以 \(g_1<g\) 的指数余量吸收。较长 \(K\log R\le t\le R/2\) 单用 [第 54 轮单簇](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12)。若 \(S(t)\le1\) 该段给 \(S(t)\ge cR^3e^{-g_1t}\)，从 \(S(t)\) 转回 \(\mathcal B\) 所损 \(2R\) 可以由 \(e^{(g-g_1)t}\) 支付。若 \(S(t)>1\)，用 \(\mathcal B>1/(2R)\)。两者取 \(K>\max(4/g,1/(g-g_1))\) 即可。小于一的正时距由单调性。以上是对已列输入和结算的核验，没有验证存在性构造或物理低温上端。
