# 有限步单片下端只付一次传播幂

沿用 [主控 WILSON (9)](../face-polynomial/WILSON.md)，普通 SU(2) 各向同性 \(\beta\ge2\)，相容偶周期至少四。记
\(F=(I-\tau_y^2)p,\ p=P_{yz}\)，\(g=(I-U)F,\ U=\tau_x^k,\ k\not\equiv0\)。
时间周期 N，插入在 \(0\le n<N/2\)，取靠近它的反射片，距离 \(j=\min(n,N/2-n)\)。若要求只用时间零片，以下先限 \(n\le N/4\) 且 \(j=n\)。另一半用对面片重标。记 \(W_h=E[g(X_0)g(X_h)]\)，原分母 \(D=E[F(X_0)F(X_{2n})]\)。令 \(Q=1/2881\)。

## 1　单片输入与一个平方根

主控已得
\[
 W_0\ge1/(9\beta^2),\quad W_j\ge Q^j W_0,\quad
 D\le25/(2\beta^2),\qquad E e^{\beta(1-p)/2}\le2^{3/2}.
\]
另外 \(0\le W_{2j}\le W_j\)。这是正热谱、对称和 \(j\le N/4\) 的结果。给定两张反射片 \(\zeta\) 后，两臂独立，故
\[
 |E[g(X_j)e(X_0)]|\le
        \sqrt{W_{2j}}\|e\|_2\le\sqrt{W_j}\|e\|_2.                    \tag{1}
\]
只须把单片 \(L^2\) 误差控制到 \(Q^{j/2}\) 的相对量级。

## 2　用 Chebyshev 直读值局部反演

令
\[
 L=32j+48,\qquad d=6j+8,\qquad l=\max(1,\lfloor\sqrt{\beta/L}\rfloor).
\]
以 \(v=(1-T_l(p))/2\in[0,1]\) 作为输入，取
\[
 G(p)=\sum_{a=1}^d c_a v^a,\quad c_1=1,\quad
 c_{a+1}=c_a\frac{2(a^2-l^{-2})}{(a+1)(2a+1)}.                    \tag{2}
\]
这是有理多项式，次数至多 \(ld\)。\(l=1\) 只用一次。\(l\ge2\) 时 \(ld\le2\sqrt{\beta(j+1)}\)。无限级数等于
\(l^2\sin^2(l^{-1}\arcsin\sqrt v)\)。
将该函数代入 \(v(1-v)G''+(1/2-v)G'+G/l^2=1/2\)，在零点比较系数即得 (2)。所有系数非负，故单调收敛到端点的和
\(l^2\sin^2(\pi/(2l))\le\pi^2/4<5/2\)。

写 \(p=\cos\theta,\ 0\le\theta\le\pi,\ Y=\beta(1-p),\ h=l^2(1-p)/2\)。则 \(v\le h\)，无限和至多 h，因为
\(\arcsin|\sin(l\theta/2)|\le l\theta/2\)。在 \(Y\le L\) 且 \(l\ge2\) 时 \(1-p\le l^{-2}\)，由 \(\sin(\theta/2)\ge\theta/\pi\) 得 \(l\theta/2<\pi/2\)。这时无限和恰好是 h，且 \(v\le h\le1/2\)。于是
\[
       0\le h-G\le h\left(\tfrac52\,2^{-d}+\mathbf1_{Y>L}\right).
\]
又 \(Y^2e^{-Y/4}\le64/e^2<9\)，故
\(\|Y\mathbf1_{Y>L}\|_2\le6e^{-L/8}\)，且 \(\|Y\|_2\le5/2\)。最后一式也可用 \(Y^2 e^{-Y/2}\le16/e^2\) 及上面的删面界。\(l=1\) 时 \(h=G\) 处处成立。

## 3　真实有界行

取 \(\widetilde g=-(I-U)(I-\tau_y^2)G(p)\)，则 \(|\widetilde g|\le5\)。前面的负号来自 \(1-p\)。四个面按三角不等式给
\[
 \|\widetilde g-l^2g/2\|_2
 \le \frac{l^2}{2\beta}(25\cdot2^{-d}+24e^{-L/8})
 \le\frac{l^2}{4}Q^{j/2}\|g\|_2 .                                \tag{3}
\]
所用常数为 \(64>\sqrt{2881}, e^4>\sqrt{2881}, e^6>400\) 和
\(25/256+24/400<1/6\)。由 (1) 得
\[
 E[g(X_j)\widetilde g(X_0)]\ge l^2 W_j/4\ge l^2 Q^j/(36\beta^2).
\]
取同一参照 \(A=4/\beta\)，将源作成 \((F_n+\sigma A)/\sqrt2\)，
事件 \(w_\sigma=(1+\sigma\widetilde g/5)/2\)，\(\sigma=\pm1\)。原反射分母为 \(D+A^2\)，两标签按原圆相加。展开平移差得到
\[
 \boxed{H=\frac{A E[g(X_j)\widetilde g(X_0)]}{5(D+A^2)}
        \ \ge\ \frac{2l^2Q^j}{2565\beta}
        \ \ge\ \frac{Q^j}{5130(32j+48)} .}                          \tag{4}
\]
末步用 \(l^2/\beta\ge1/(4L)\)。这里一直保留热圆完整的远臂。对 \(l=1\) 可以直接改选 \(g/4\) 为原试验，使用主控的 \(2Q^j/(513\beta)\)。两档生产耦合仍优先使用后者。原来不依赖 \(\beta\) 的 \(Q^{2j}/123120\) 在 \(j=0\) 更强。\(j\ge1\) 时新旧公共下端之比为 \(24\cdot2881^j/(32j+48)\)，第一步为 864.3。

**范围。** 这是裸磁面参照行的同盒确定性比较。固定物理时距细化时 j 趋无穷，(4) 仍趋零。若已从原作用得到更强的同源比 \(W_j/W_0\ge u>0\)，(2)–(4) 可把 \(Q^{j/2}\) 改成 \(\sqrt u\)，只需选择使 \(25\cdot2^{-d}+24e^{-L/8}\le\sqrt u/6\) 的 d、L。对重整化的稠密源族，四面恒等式及删面上端需另外证明。
