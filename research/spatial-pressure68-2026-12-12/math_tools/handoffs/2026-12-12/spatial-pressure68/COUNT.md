# 由真实热迹读激发态的数量

在 [BULK (P1)](BULK.md) 中记 \(n=V/t^3\to\infty\)，
\(c=d\pi^2/45\)，负对数能量 \(E_i=-\log(\lambda_i/\lambda_0)\)，只计正本征值且按重数。每个固定 \(e>0\) 有
\[
 \boxed{\qquad
 \frac1n\log\#\{i:E_i\le e n/t\}\ \longrightarrow\
                     4 c^{1/4}(e/3)^{3/4} .
                    \qquad}                                         \tag{N1}
\]
对任意固定 \(0<e'<e\)，把左侧窗口换成 \(e'n/t< E_i\le e n/t\) 极限也相同。即使 \(n/t\to0\) 也可用。此时给出的能量仍按格步计，不能当成趋零的物理能量。

## 1　上端与反向倾斜

对任意固定 \(x>0\)，(P2) 给 \(S(xt)/n\to c x^{-3}\)。总数的对数除以 \(n\) 的上极限至多 \(xe+c x^{-3}\)，取 \(x=(3c/e)^{1/4}\) 即得 (N1) 右端。

令 \(\mathbb P_x(i)=\exp[-xt E_i-S(xt)]\)，\(z_i=t E_i/n\)。对固定的 \(s<x\)，
\[
 \lim n^{-1}\log E_x e^{n s z}
                    =c[(x-s)^{-3}-x^{-3}] .
\]
在零点的导数为 \(e_x=3c x^{-4}\)。对任意 \(\epsilon>0\) 选一正一负两个充分小的固定 \(s\)，指数 Markov 即得
\(\mathbb P_x(|z-e_x|>\epsilon)\le e^{-\delta n}\)
对某个 \(\delta>0\) 最终成立。取 \(e'<e_x-\epsilon<e_x+\epsilon<e\)。窗口中每个这样的态概率至多 \(\exp[-n x(e_x-\epsilon)-S(xt)]\)，从而计数对数除以 \(n\) 的下极限至少 \(x(e_x-\epsilon)+c x^{-3}\)。先令 \(\epsilon\downarrow0\)，再令 \(e_x\uparrow e\)。

## 2　热尾与同盒归一

对任意固定区间 \((a,b)\subset(0,\infty)\)，同一方法给
\[
 \lim n^{-1}\log\mathbb P_1(a< z < b)
    =-\inf_{a<v<b}\big[v+c-4c^{1/4}(v/3)^{3/4}\big].
\]
上端可取零或在区间落于 \(3c\) 一侧时用相应端点的 Chernoff 界，下端在区间内任一点取上节的倾斜。这里未知的每格压力完全消去。若任一层在给定常数 \(v\ne3c\) 附近拥有大于右式允许的指数质量，会与两个固定倍数热迹直接矛盾。这里不要求各特征态具有由指定局域词生成的非零矩阵元。
