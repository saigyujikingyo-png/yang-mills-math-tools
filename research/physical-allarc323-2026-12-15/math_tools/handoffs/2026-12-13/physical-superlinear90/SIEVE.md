# 有余相位时的有限算术平均

在 (1) 的同一假设下，\(D_{\mathbf X},r\ll_{\log}1,\ r/D_{\mathbf X}\to\infty\)，令 \(w=r/Y\)。仍写 \(W(r)\) 表示实际 \(\mathbf X=(X,Y,Z)\) 上的 (2)，不取谱测度极限。若 \(\kappa=d/e\in\mathbb Q,\ e\ge1,\ |d|,e\le m^{o(1)}\)，则
\[
 \begin{split}
 &W(r;n_y=0,\ n_x\ne0;\cos(2\pi w n_x/m))\\
 &\hspace{33mm}=W(r;n_x+n_y=0,\ n_x\ne0)+O(\varepsilon_m),       \tag{9}\\
 &W(r;n_y=\kappa n_x,\ n_x\ne0)
            \le W(r;n_y=0,\ n_x\ne0)+O(\varepsilon_m),          \tag{10}\\
 &W(r;n_y=\kappa n_x,\ n_x\ne0,\ n_z=0)
            \le W(r;n_y=n_z=0,\ n_x\ne0)+O(\varepsilon_m).      \tag{11}
 \end{split}
\]
分号后为一同乘入的有界系数。沿用 \(\varepsilon_m=m^{-1/100}\)。这里同时处理[第 89 轮 (57)](../physical-seed89/WINDOW.md) 及[第三坐标条件 (68)](../physical-seed89/UNBOUNDED.md)。

## 1　两种平均

令 \(B=\lfloor m^{1/16}\rfloor\)。在 \(E(\mathbf X)\le 32m\log m/r\) 的窗内，任意非零值 \(h\) 的整数线性形式重数为 \(m^{o(1)}\)。用 (5) 的二阶和再丢掉 \(|\mathbf n|>m^{1+1/64}\)，归一热权费用至多 \(m^{-1/32+o(1)}\)。令 \(\langle\,\rangle_P\) 为对 \(P=B,\ldots,2B-1\) 全部整数平均。

* 对 \(h\ne0\)，
\[
   |\langle e^{2\pi i w Ph/m}\rangle_P|
       \le\min(1,(2B\,\operatorname{dist}(wh/m,\mathbb Z))^{-1}).
\]
  若 \(h\) 的线性形式系数至多 \(m^{1/16+o(1)}\)，右端可能集中在太多整数附近。以下取平均时，参与 \(P\) 的那个 \(h\) 总是只用 \(m^{o(1)}\) 的系数。此时 \(|wh/m|\le m^{1/64+o(1)}\)。逐个最近整数按到中心的距离求调和和，再用非零值重数上端，除 \(m\) 后费用至多
  \(m^{1/64+o(1)}(1/m+1/B)=m^{-3/64+o(1)}\)。
* 对任一非零 \(|h|\le m^3\)，令 \(c_n(h)\) 为归一 Ramanujan 和。允许 \(h\) 含与本次 \(P\) 无关的标记及其它参数。则
\[
   \langle|c_{eP}(h-dP n_x)|\rangle_P
   \le\left\langle\frac{e\,\gcd(P,h)}{\varphi(eP)}\right\rangle_P
   \le B^{-1}m^{o(1)}.                                          \tag{12}
\]
  第一式由 Ramanujan 和公式或 Möbius 反演，后式用 \(\sum_{P<2B}\gcd(P,h)\le2B\,\tau(|h|)\)。这里 \(\tau(n)=n^{o(1)}\) 可把素数分成 \(p\le 2^{2/\delta}\) 和余下两组，对每个大素数用 \(a+1\le 2^a\le p^{\delta a/2}\)，固定小素数用有限常数吸收。又 \(n/\varphi(n)\le\tau(n)\)。无需 \(P\) 素或与 \(e\) 互素。

## 2　同盒模逆

取 \(a\le m^{1/16+o(1)}\)，任取 \(|b|,|l|\le m^{1/16+o(1)}\)。沿 \(y\) 在热时间 \(Y/q\) 上换轴，三根空间的平移比例为 \((b,a,l)/q\)，其中
\[
             q=m/w+O(a),\qquad j q\equiv-1\bmod a.
\]
逐个单位 \(j\bmod a\) 如此选 \(q\)。逆元为 \((1+jq)/a\)，在 \(q\) 非素时也有[同胞换轴 (3)](../physical-seed89/LINEAR.md)。把时间及相位中的 \(1/q\) 换回 \(w/m\)，每处相对误差 \(m^{-15/16+o(1)}\)，按 (4),(5) 付费即可。平均全部 \(j\) 后得到同一 \(W(r)\) 表上的等式
\[
 W(r;e^{2\pi i w(b n_x+a n_y+l n_z)/m})
   =W(r;c_a(h)e^{2\pi i w h/(am)})+O(m^{-1/4}),
 \qquad h=b n_x+n_y+l n_z .                                     \tag{13}
\]
使用 (13) 时可先在两边删掉相位和余类都恰等于一的项，如 \(l=0\) 时的 \(n_x=n_y=0\)。这一步在系数替换后操作。

取 \(a=P,b=1,l=0\)，删去 \(n_x=n_y=0\)，平均 \(P\)。第一种平均让左边只留 \(n_y=0\) 处的 \(x\) 相位，第二种让右边只留 \(n_x+n_y=0\) 且余相位恰为一。取实部即 (9)。

取 \(a=eP,b=-dP,l=0\)，同样删去 \(n_x=n_y=0\)。第一种平均留 \(e n_y=d n_x\)；右边由 (12) 仅保留 \(n_y=0\)，其余相位按模上端一处理，得 (10)。

最后取 \(a=eP,b=-dP\) 并允许 \(l\in[B,2B)\)，两边只删去三维零动量。先平均 \(P\)，左边保留 \(e n_y=d n_x\) 处的 \(z\) 相位，右边上端只留 \(n_y+l n_z=0\)。再平均 \(l\)，左边保留 \(n_z=0\)，右边除 \(n_y=n_z=0\) 外至多命中一次，支付 \(H\,O(1/B)\)。即得 (11)。本证明保留了真余类的先后顺序，不将第三根零坐标当作换轴前后共有的投影。
