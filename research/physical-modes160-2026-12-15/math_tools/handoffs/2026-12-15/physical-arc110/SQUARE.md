# 单片张量平方把误差再除以一个对数

在 [CLASSES (C1)](CLASSES.md) 中，分类只用了
\[
     e_*=X\iint L^2(1-L),\qquad Q/X,\qquad\rho.
\]
据 \(\|k-\sqrt X L\|_2^2\le Q/X\) 有 \(e\le2 e_*+2Q/X\)，故 \(z\le2e_*+3Q/X+\rho\)。本页直接估 \(e_*\)。保留 [FLAT (B8),(B13)](../../2026-12-14/physical-bath109/FLAT.md) 的真实转移输入。早先的 \(O(b_j(\log X_j)^{-1/3})\) 取自短时幂的比较。本页改为在单位球上取二次读数，只付高能根的**总投影**。

## 1　同一张短圆的有限格估计

在 \(L^2(\pi)\) 令 \(F(x)=\xi_x\otimes\xi_x\)。写
\[
       R=XA^2=\kappa T_\pi^l,\qquad
       C_2(x,y)=L(x,y)^2=\langle F(x),F(y)\rangle .
\]
后者逐点平方。于是
\[
 \operatorname{Tr}C_2=1,\qquad
 0\le C_2\preceq(\kappa/X)I,\qquad
                    e_*=1-\operatorname{Tr}(RC_2).                 \tag{T1}
\]
的确 \(L\) 的核为 \(A^2\)，算子范数 \(\kappa/X\)，向量范数 \(\|\xi_x\|=1\)。逐分量写 \(C_2=\sum_a M_{\xi^a}A^2 M_{\xi^a}\) 即得。又因 \(T_\pi\) 逐点非负及 \(1-L^2\le2(1-L)\)，
\[
 \begin{split}
 \operatorname{Tr}[(1-T_\pi) C_2]
 &\le 2\operatorname{Tr}[(1-T_\pi)A^2]
          -\langle 1,(1-T_\pi)1\rangle\\
 &\le 2\operatorname{Tr}[(1-T_\pi)A^2].
 \end{split}                                                       \tag{T2}
\]
没有令 \(T_\pi1=1\)。第二项含普通真空波形与片边缘的差异。

令 \(w_i=-l\log\nu_i\)，零根的 \(w_i=+\infty\)，\(w_i e^{-w_i}=0\) 于无穷。\(y_i=\kappa e^{-w_i}\)，并记
\(\bar w=\sum_i w_i y_i/X\)，\(N(M)=\#\{w_i\le M,\ y_i<1/2\}\)。任取 \(M>0\)，则
\[
 \boxed{\displaystyle
    e_*\le\sqrt{2\kappa Q/X}+\frac{\kappa N(M)}{X}
                       +\frac{2\bar w}{l(1-e^{-M/l})}.}             \tag{T3}
\]
在 \(R\) 的本征基记 \(v_i=(C_2)_{ii}\)。于 \(y_i\ge1/2\)，\(\sum (1-y_i)v_i\) 用 Cauchy 及 \(\sum v_i^2\le\kappa/X\)。\(y_i<1/2,\ w_i\le M\) 按根数付。余下以 (T2) 付 \(1-\nu_i\ge1-e^{-M/l}\)，再用 \(1-e^{-w_i/l}\le w_i/l\)。正交补上的零转移值同样计入高端。因此本式也可在有非 Gauss 零空间的片基中使用。

不必识别每个能级。任取 \(\sigma>0\)，有
\[
 N(M)\le 4e^{\sigma M}\operatorname{Tr}\big[R^\sigma(1-R)^2\big],
 \qquad
 \bar w\le2\log\big(K(l/2)/K(l)\big) .                             \tag{T4}
\]
前者用 \(\kappa\ge1\)，后者对热权 \(y_i/X\) 用 Jensen。若只接受实际整数热时，可把 \(\sigma l\) 取上整后保持同样的实际 \(\sigma\)。右侧只需同一空间上三个相隔 \(l\) 的热迹及普通短圆的两半。由于第一式抵消了秩项，不能仅以短端绝对热迹代换该二阶差后期望原阶数。

## 2　带入真实限序

先固定物理层 \(j\)。在该层原极限上
\[
    \kappa_j=e^{b_j/2}(1+O(X_j^{-1})),\qquad
    \limsup_{\rm orig}\bar w\le b_j/2+O(1/X_j).
\]
[短端 (4)](../../2026-12-14/physical-hotrisk106/README.md) 给
\(\operatorname{Tr}[R^\sigma(1-R)^2]\) 的原上极限至多 \(C\exp(C/\sigma^3)\)，
\(2^{2-j}\le\sigma\le1/2\)。展开三项各为 \(X_j+O(\exp(C/\sigma^3))\)，常数项恰消。取
\[
  \sigma=B(\log X_j)^{-1/3},\qquad
             M=(\log X_j)^{4/3}/(8B)
\]
其中 \(B\) 为充分大的固定常数，因 \(X_j=O(1+j)\) 最终可用。在原极限中 \(N(M)\le C X_j^{1/4}\) 按上极限理解。于是
\[
           \boxed{\ \overline z_j
          \le C\big[b_j(\log X_j)^{-4/3}+X_j^{-1/2}\big].\ }       \tag{T5}
\]
仍须让固定 \(j\) 的 \(l\to\infty\) 先于增加 \(j\)。特别，若在 (C5) 取 \(s_i\ge A(\log X_j)^{-1/3}\)，同一分类的整个联合密度已可在 \(n\) 达到 \(O((\log X_j)^{1/3})\) 时逼近，不需 \(b_j\to0\)。即使时间间隔再小，(C4) 的同类结论仍没有变化；比如任意 \(n=o((\log X_j)^{4/3})\) 张预定片同属一个非零类的概率趋一，不保证这些片在类内条件独立。

## 3　单一空间的数据能否再改对数幂

下面给一个全部正时间均保正、有唯一最大根的例子。它只检验单空间的谱矩与短时上端。空间换轴、非零动量和 Wilson 局域性都没有赋给它。

给 \(n\ge4\) 个顶点 \(i\) 和所有无向边 \(\{i,j\}\) 各一个状态。顶点类、边类分别用均匀概率内积。令 \(Uf(\{i,j\})=(f(i)+f(j))/2\)，则 \(U^*\) 是从顶点对相邻边均匀取平均。取
\[
  \tau=(\log n)^{4/3},\qquad
  B=\begin{pmatrix}I&-U^*\\-\tau U&\tau I\end{pmatrix} .
\]
将两类的底概率权分别取成 \(\tau/(1+\tau),1/(1+\tau)\) 后 \(B\) 自伴，\(T=e^{-B/l}\) 是严格正转移。可在任意偶数 \(l\) 上做短圆。用计数坐标时以底概率平方根酉搬运，仍记 \(B\)。

常数方向的两根为 \(0,1+\tau\)，边的多余方向能量为 \(\tau\)。去常数的顶点子空间上 \(U^*U=\mu I,\ \mu=(n-2)/(2(n-1))\)。相应的每个正交方向给矩阵
\[
    \begin{pmatrix}1&-\sqrt{\mu\tau}\\-\sqrt{\mu\tau}&\tau\end{pmatrix}
\]
的两根。把小根记为 \(\lambda\)，有 \(\lambda\to1/2\)。故对所有固定正 \(t\)，
\[
 K(tl)=(n-1)e^{-t\lambda}+1+O(n^2 e^{-t\tau}),\qquad
 X=n+O(1),\quad Q=O(1),\quad
 |e^{t\lambda}K(tl)-n|\le C\exp(C/t^3)\quad(0<t\le1).
\]
末式用 \(\sup_{x\ge0}(2x-t x^{4/3})=O(t^{-3})\)。即使令 \(n\) 随物理层数线性增长，这些单空间界仍成立。

在计数坐标中，小根的归一向量写成
\(\big(\sqrt{1-p}v,\sqrt p\,Jv\big)\)，其中 \(J=U/\sqrt\mu\) 按各自的均匀内积搬运到计数坐标，并限制到去常数空间。于是
\(p=(1-\lambda)^2/(\mu\tau+(1-\lambda)^2)\sim1/(2\tau)\)。对顶点 \(i\) 与一条入射边 \(e\)，
\[
    J_{ei}=(1-2/n)/\sqrt{n-2}.
\]
这里是先投影到去常数空间后的矩阵元，因 \(\sqrt{n/\binom n2}/(2\sqrt\mu)=1/\sqrt{n-2}\)。常根两类间的热核项非负，另一根的异类系数是小根系数的相反数。故每个这样的片对有
\[
 \Pr\{X_0=i,\ X_{l/2}=e\}
   \ge\frac{p(1-p)}{K(l)} J_{ei}^2
          (e^{-\lambda/2}-e^{-(1+\tau-\lambda)/2})^2
    \sim\frac{1}{2\tau n^2}
\]
其中等价号描述右侧。片边缘每个顶点的概率等价于 \(1/n\)。任何一批不交类别，若每类概率至多 \(3/(2X)\)，则充分大 \(n\) 时每类至多有一个顶点。每条边的两个端点至少有一个不能同它归入同一非零类。上式保留每边一个有序对相加，故
\[
  \Pr\{\text{对径两片不在同一非零类}\}\ \ge\ (1+o(1))/(4\tau).
\]
这就把 (T5) 的最大对数项与 (C2) 的错分率同时压到了单空间假设下可达到的阶。若进一步降低这个阶，必须调用本例未实现的前提。未给质量隙的反例。
