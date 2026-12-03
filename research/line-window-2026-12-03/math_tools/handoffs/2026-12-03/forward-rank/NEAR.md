# 从真空反差到近端的传播矩阵

## 1　两个方向与原分母

沿用[字符稿](CHARACTER.md)的真空、时间和横差记号。只取负时间一侧的有限词。对整数 \(n\ge1\)，正侧放 \(F(n),F(2n)\)，近端试词放 \(f(0),f(-n)\)。若将 \(P^jF\) 视作中央片波，D 为原波的 Gram，A 为施加 \((I-U)/\sqrt2\) 后的 Gram；试词的成本 K 和响应 L 分别为
\[
 D=[\langle F,P^{(i+j)n} F\rangle]_{1\le i,j\le2},\quad
 A=[v_{(i+j)n}]_{1\le i,j\le2},\quad
 K=\begin{pmatrix}v_0&v_n\\v_n&v_0\end{pmatrix},\quad
 L=\begin{pmatrix}v_n&v_{2n}\\v_{2n}&v_{3n}\end{pmatrix}.
\]
条件于 0 片两侧独立，故 \(A\succeq L^*K^{-1}L\)，[旧试验的完整平方余项](../angular-pairs/ODD.md)不变。旧词漏掉 \(u=(-v_{2n},v_n)\)。在 u 上新词的响应为 \(\det L\)，成本按旧词扣除 \(v_n^2/v_0\)。无需读取随时间周长远离的对径面。

## 2　两个低阶量的精确传播

写 \(d\mu\) 为 f 的**未归一**转移谱，\(v_i=\int x^i d\mu\)，
\[
 D_0=v_0v_2-v_1^2,\quad D_1=v_1v_3-v_2^2,\quad
 R=v_{-1}v_1-v_0^2\le(v_1+319/(8\beta^2))v_1-v_0^2 .
\]
逆矩费用见[高斯分解](../../../../scalar/shear_charged_inverse.md)及[单面径向修正](../face-polynomial/WILSON.md)。四面不共边，\(\gamma\le v_0\le B\)。真空中相邻两片私有边给 \(v_0-v_1\ge\gamma\)。逆一步及 Cauchy 给 \(v_1/v_0\ge1/2881\)。因此
\[
 D_0=v_0\inf_r\|Pf-rf\|^2\ge\gamma e^{-600\beta}>0 .
\]
另有 \(R\le B(B+319/(8\beta^2))\)。以
\(d\sigma=(x-y)^2d\mu(x)d\mu(y)/2\)，则 \(D_0,D_1,R\) 分别是积分 \(1,xy,1/(xy)\)。算几均值给
\[
 \boxed{\begin{aligned}
 D_1&\ge D_0^2/R,\\
 \det L&=\tfrac12\iint (xy)^n(x^n-y^n)^2d\mu(x)d\mu(y)\\
 &\ge n^2\int (xy)^{2n-1}d\sigma
 \ge n^2D_0\left(\frac{D_1}{D_0}\right)^{2n-1}
 \ge n^2D_0\left(\frac{D_0}{R}\right)^{2n-1}.
 \end{aligned}}                                                    \tag{1}
\]
第一步用 \(\sum_{i=0}^{n-1}x^iy^{n-1-i}\ge n(xy)^{(n-1)/2}\)。该式适合带误差输入，最后一式只需 \(D_0\) 下端及 R 上端。倒数第二式若使用 \(D_1\) 下端，在 n>1 时分母中的 \(D_0^{2n-2}\) 要用上端。

由 \(\|L\|\le2v_0,\ K\preceq(v_0+v_1)I,\ D\preceq2B I\)，得
\[
 \boxed{A\succeq L^*K^{-1}L
          \succeq\frac{(\det L)^2}{8Bv_0^2(v_0+v_1)}\,D .}            \tag{2}
\]
特别地，任意固定 n 及固定 \(\beta\ge2\)，得到与空间盒和非恒等 x 位移无关的正数。D 也严格正定，因为它若有零方向，则同一方向的 A 也为零。这里 D 与初始行列式 \(D_0\) 不同。两时间源只就这个空间差付费，不能把下端直接写给新空间带的增量。

## 3　任意两张等长时间表

固定两张严格递增的非负整数表 \(p_i,q_j\)，长 K。试词读 \(f(-p_i)\)，正侧原源为 \(F(q_j)\)。\(L=[v_{p_i+q_j}]\)。若用同一截面上的一个词，时间 0 允许在两侧作为条件已知量。任意空间大盒的谱弱极限仍有无限多个正支撑点，见[固定表证明](CHARACTER.md) (2)。对每个这种极限，
\[
 \det L=\frac{1}{K!}\int
            \det[x_j^{p_i}]_{ij}\det[x_j^{q_i}]_{ij}\prod_jd\mu(x_j)>0 .
\]
展开两行列式即可验证等式。两个广义 Vandermonde 在严格递增正点上均为正。可用普通 Vandermonde 乘非负系数的 Schur 多项式，也可用非零 K 项多项式最多有 K−1 个正零点并连续取同号。故积分在非空开集严格为正。若空间盒及 U 变化时下确界为零，取矩收敛子列即矛盾。K、表及耦合固定时，成本与 D 的范数各至多 \(KB\)，响应最小奇异值有共同正下端。于是 (2) 的同型结论适用于这对表。该论证不要求试词表含真空截面以外的远端切口。

## 4　不能从满秩读出质量隙

在 \(x\in[1/4,1]\) 取密度正比 \((1-x)^6\)，在 \([1/4,3/4]\) 取均匀律。两者各有有限五阶逆能矩，且每对上述固定时间表行列式均正。第一种谱没有正隙。固定物理步长下，要由时间表判隙还需在同一源的完整时间方向族上统一控制向前一步的 Gram 相对于未移位 Gram 的最大商，或支付[三朝向物理行](../angular-pairs/ANGLE.md)的统一余量。格距细化时 (1)–(2) 的界衰失。
