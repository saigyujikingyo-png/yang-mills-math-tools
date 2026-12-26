# 两端的奇部与局部操作的谱窗

本篇在 [TILES (83)](TILES.md) 的实时间代数上工作，费用不含生成多项式的系数和。
这与 [CLOCK (27)](CLOCK.md) 允许的原场有界词适用对象不同。

## 一、有限盒上的不等式

若 \(\phi=\phi_s\) 在小格两份代数上的范数为 \(1+\delta\)，有
\[
 |\phi(X)-\overline{\phi(X^*)}|\le
 \sqrt{2\delta}\big[
 (\operatorname{Re}\phi(X^*X)+\delta\|X\|^2/2)^{1/2}
 +(\operatorname{Re}\phi(XX^*)+\delta\|X\|^2/2)^{1/2}\big].       \tag{84}
\]
事实上在极分解的表示中写 \(\phi(X)=\langle u,Xv\rangle\)，
\(\|u\|^2=\|v\|^2=1+\delta,\ \langle u,v\rangle=1\)。
设 \(a=(u+v)/2,b=(u-v)/2\)。则 \(\|b\|^2=\delta/2\)，
左端至多 \(2\|b\|(\|Xa\|+\|X^*a\|)\)，并有
\(\operatorname{Re}\phi(X^*X)=\|Xa\|^2-\|Xb\|^2\)。

在有限物理盒取任意自伴压缩 \(O\) 与任意 \(A\)，都在同一小格实时间代数内。
令 \(X=A\otimes\bar O\)。在上述表示中直接用 \(X^*X\le A^*A\otimes1\)，
故 \(\|Xa\|^2\le\omega_R(A^*A)+\delta\|A\|^2/2\)，其中
\(\omega_R(C)=\operatorname{Tr}(e^{-RH}C)/K(R)\)。同样处理 \(X^*\)。
于是
\[
 |\phi_s(X)-\overline{\phi_s(X^*)}|
 \le\sqrt{2\delta}\big(\omega_R(A^*A)^{1/2}+\omega_R(AA^*)^{1/2}\big)
       +2\delta\|A\| .                                         \tag{85}
\]
这里仅在正的向量态中用算子序。一般的 \(\phi_s\) 不能保序。

## 二、实时间滤子

取任意 \(s>0\)，先固定之。把所有生成元限在空间边长 \(D\) 且
\(|v|\le D\) 的实时间段，允许每盒 \(O\) 不同。按
[WINDOWS §13](WINDOWS.md) 的定义取 \(\mu_R\)，即
\[
 \int k(x)d\mu_R(x)=\sum_{j,i}\lambda_i |O_{ji}|^2 k(E_j-E_i).
\]
取 \(h\) 为实奇函数，\(h(x)=\int e^{itx} f(t)dt\)，\(f\in L^1\)
支撑在 \([-L,L]\)。以弱积分取
\(A=\int f(t)\alpha_{st}(O)\,dt\)。矩阵元为 \(h(s(E_j-E_i))O_{ji}\)，
\(A^*=-A\)，两份热方均恰为 \(\int h(sx)^2 d\mu_R(x)\)。
在 (83) 中取满足 \(2^{16}(D+sL)\le l\) 的最小可用格长，故
\(l\le2^{17}(D+sL)\) 当 \(R\) 充分大。于是
\[
 \left|\int e^{-sx}h(sx)d\mu_R(x)\right|
 \le \sqrt{2\delta\int h(sx)^2 d\mu_R(x)}+\delta\|f\|_1 .
\]
可取 \(\delta\) 为 (83) 右端减一。由于 \(S(2R-2s)\le S(R)\)，
按同一张表上的压力极限得
\[
 \limsup_R\delta\le \exp[C(D/s+L)^3 B(2s)]-1,\qquad
      B(t)=t^4P(t,\infty,\infty,\infty).                           \tag{86}
\]
大写 \(C\) 表示绝对常数，各处可以不同。极限先细化，再扩盒。
沿子列取模糊极限 \(\mu\)。实自伴性给
\(d\mu_R(-x)=e^{-Rx}d\mu_R(x)\) 于 \(x>0\)，故极限只在非负轴。
负轴的左端项由反向指数估计在离零处一致去掉，近零处用 \(h(0)=0\)。
正轴的两项均在无穷处趋零。因此 (86) 的上端可在极限下用于任一这类 \(\mu\)。

## 三、只看一个热时长

取 \(g(t)=e^{-A_0\cosh t}/\int e^{-A_0\cosh r}dr\)，\(A_0\) 为足够大的
绝对常数，使 \(\widehat g(x)\ge1/2\) 于 \([1,2]\)。
这可由概率密度集中于零或 \(\cos(tx)\ge1-t^2x^2/2\) 得到。
取 \(h_*(x)=x\widehat g(x)^2\)，逆变换为 \(i(g*g)'\)。
沿 \(\operatorname{Im}t=1\) 平移积分，因 \(\cos(1)>0\)，得
\(0\le h_*(x)\le C e^{-x}\) 于 \(x\ge0\)。
逆变换在 \(|t|>L\) 上的绝对积分至多
\(\epsilon_L=C\exp(-c\exp(L/2))\)，因卷积中至少一因子在半径 \(L/2\) 以外。
直接截到 \([-L,L]\) 得实奇乘子 \(h\)，\(\|h-h_*\|_\infty\le\epsilon_L\)。

设 \(J=\int e^{-sx}h_*(sx)d\mu\)，则
\(\mu([1/s,2/s])\le4e^2J\)，
\(\int h(sx)^2d\mu\le C J+2\epsilon_L^2\)。
代回第二节并吸收 \(J/2\)，在指数小于一时展开 (86)，
其余用总质量一，得
\[
 \boxed{\quad
  q(s)\le C[(D/s+L)^3 B(2s)+\exp(-c\exp(L/2))]\qquad(L\ge1).
       \quad}                                                    \tag{87}
\]
即 \(q(s)\) 至多
\(C B(2s)[D/s+1+\log\log(e^e+1/B(2s))]^3\)。零压时先任取 \(L\) 再送大。
由模糊收敛对紧闭窗的上半连续性，同一估计对原热谱窗的上极限成立。
从微观词到热极限的提取及支撑大小仍按第一节，允许在极限代数中再取任意范数一的操作。
这里的代数没有预设等于某个指定真空表示里的整个局域代数。
更没有由热平均推出每个支撑相的谱测度上端。

## 四、同一格内任意长的非交换表

(87) 同样适用于自伴族 \((O_j)\subset\mathcal A\)，只需
\[
                \sum_j O_j^2\le1 .
\]
把 \(\mu_R\) 中的单个矩阵元平方换成这些平方的和，最后的 \(q\) 也取和后再取上极限。
每个盒可以有不同的表长。令 \(A_j\) 是逐项施以相同乘子的结果，取
\(X=\sum_j A_j\otimes\bar O_j\)。将 \(X\) 拆成行与列，先让 \(A_j\)
作用，得
\[
            X^*X\le\sum A_j^*A_j\otimes1,\qquad
            XX^*\le\sum A_jA_j^*\otimes1.
\]
列 \(A_j\) 与行 \(A_j\) 的算子范数均至多 \(\|f\|_1\)，由实时间共轭与三角不等式即得。
于是 (85) 中的两个热方均直接换为相应的和，余下不变。
一般的复表若行列范数均至多一，拆成实部和虚部两列自伴算子，
总平方恰为 \(\tfrac12\sum(O_j^*O_j+O_jO_j^*)\)，
其谱权恰为原复表和伴随表的平均，单向至多付二倍。
无限表在每个盒先取有限子表再求上确界。
例如任意正算子值测量的平方根可整表代入，不需要对测量结果数付费。
也可取有限维子代数的全部矩阵单位和其伴随，统一除以维数的平方根。

## 五、同一圆上的无界方向

固定 \(R\) 及 (83) 的小格和实时间窗口。令
\[
 \Psi=\Omega_{R/2}/\sqrt{K(R)},\qquad
 \Psi'=(H\otimes1-\omega_R(H))\Psi,\qquad
 F''=\omega_R(H^2)-\omega_R(H)^2 .
\]
对小格两端代数里任意 \(X=X^*\)，在 \(s=R/2+h\) 处用 (84)，
\(\delta\le 2 h^2 F''/M+o(h^2)\)。
\(\phi_{R/2+h}(X)\) 的一阶项纯虚，绝对值为
\(2|h|\,|\operatorname{Im}\langle\Psi',X\Psi\rangle|\)。
故
\[
   \left|\operatorname{Im}\langle\Psi',X\Psi\rangle\right|^2
        \le {F''\over M}\operatorname{Var}_\Psi X .              \tag{88}
\]
这里先减去 \(X\) 的中心值，再除以 \(|h|\)，极限中不再有 \(\|X\|\)。
自伴而从属该代数、\(\Psi\) 在定义域中的算子用谱截断即可通过。
任取同一位置任意个这样的 \(X_i\)，实对称协方差为 \(G\)，
\(b_i=\operatorname{Im}\langle\Psi',X_i\Psi\rangle\)。
于是 \(b\) 在 \(G\) 的值域中，且 \(b^\top G^\dagger b\le F''/M\)。
把它解释为实 Hilbert 空间中的投影时，应限于自伴算子产生的实闭子空间。
普通的复循环性并不能去掉这一限制。
