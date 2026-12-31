# 只累计一只立方空间的截断三时长差

沿用 [CUBE](CUBE.md) 的实热谱与压强前提，写 \(x=\log(u/u_0)\)，\(Z_t=Z(tu/2;u^3)\)。记
\[
   X=Z_1^2/Z_2,\qquad D=Z_1Z_3/Z_2^2-1,\qquad
   A(Y)=\int_0^Y \min(D(x),1)\,dx,\qquad
   c_0=\frac{7}{5790\log 10}>\frac1{2000}.
\]
本页的首个结果是无须另给热秩上端的增长限制，常数项可依赖初段。第二个结果只需另加 [第 89 轮 LINEAR](../../2026-12-13/physical-seed89/LINEAR.md) 的原相接口。均不依赖小盒渐近。

1. 对每张相容实表，记 \(M(Y)=\max_{0\le x\le Y} X(x)\)，则
\[
                A(Y)\ge c_0\log\log(3+M(Y))-O(1).                 \tag{57}
\]
2. 若原运行没有全部指定支撑相的共同正隙，则
\[
       \boxed{\qquad A(Y)\ge c_0\log\log Y-O(1).\qquad}            \tag{58}
\]
因此在一列 \(Y\to\infty\) 上 \(A(Y)\le(\log\log Y)/2000\) 足够。这个条件不读 \(X\)，不需为任意大的异常值支付超过 1 的单位代价。\(Y\) 自身是物理长度的对数，故 (58) 中的增长是物理长度的三重对数。本页没有验证冷端真实 \(A(Y)\) 的上端。

## 1　增长到新高度时的速度

固定 \(M=10^j\)，先大于 \(\sup_{-\log2\le x\le0}X(x)\)。如果在正半轴上第一次达到 \(M\)，记该点为 \(t_j\)。在 \([0,t_j]\) 用 [CUBE (2)](CUBE.md) 的符号
\[
 \omega_i=u E_i(u^3)/2,\quad K_t=\sum e^{-t\omega_i},\quad
 k=K_1/K_2,\qquad y_i=k e^{-\omega_i}.
\]
有
\[
       \sum y_i=\sum y_i^2=X,\quad
       \sum y_i(y_i-1)^2=XD,\quad 1\le k\le\sqrt X\le\sqrt M .
                                                                    \tag{59}
\]
最后用 \(K_2\ge1\)。所有编号按相同次序取，允许简并，不用标记的解析延拓。

在时间 \(2u/5\) 从空间 \((4u/5)^3\) 向外伸到 \(u^3\)，三次 [换轴 (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md) 各付 \(3/2\)，故
\[
           \log K_{4/5}\le(27/8)\log M .
\]
记 \(\langle\cdot\rangle_t\) 采用权 \(e^{-t\omega_i}/K_t\)。用指数 Jensen 得
\[
    \langle\omega\rangle_1\le 5\log(K_{4/5}/K_1)
                   \le(135/8)\log M,\qquad
    \langle\omega\rangle_2\le\log k\le\tfrac12\log M .
\]
[PROJECTION (21)](PROJECTION.md) 的证明在三根空间轴上各付 \(2\omega_i+2\log X\)，无量纲化本身贡献 \(+\omega_i\)。不对该正项取反，几乎处处得到
\[
              -5\omega_i-6\log M\le\omega_i'\le7\omega_i+6\log M.
\]
于是
\[
    (\log k)'=-\langle\omega'\rangle_1+2\langle\omega'\rangle_2
                       \le(875/8)\log M .
\]
在 \(M^{-15}\le y_i\le1\) 有 \(\omega_i\le(31/2)\log M\)，所以几乎处处
\[
                     y_i'\le 193\,(\log M)\,y_i .                 \tag{60}
\]
这里要的是上升速度。对两侧都用绝对值会失去这个数值。

## 2　只为中间的热权计费

定义非减函数
\[
     f(y)=\int_0^y(1-s)_+^2\,ds,\quad
     \delta=M^{-15},\qquad L_M(x)=\sum_i(f(y_i(x))-f(\delta))_+ .
\]
在 \(0\le y\le1\) 有 \(f(y)=y-y^2+y^3/3\)，在 \(y\ge1\) 恰为 \(1/3\)。因此
\[
          (2y-y^2)/3\le f(y)\le y .
\]
结合 (59) 及 \(\sum_i \min(y_i,\delta)\le\delta^{1/5} k^{4/5}K_{4/5}\)，有
\[
               X/3-M^{31/40}\le L_M(x)\le X.                    \tag{61}
\]
删去很小的权是为了在 (60) 只使用有限的能量范围。确实 \(y_i>\delta\) 的编号至多 \(M/\delta\)，次序不变，故 \(L_M\) 是有限个局部绝对连续函数的和。在阈值等号的点集导数几乎处处为零。由 (60) 得
\[
       L_M'\le193\log M \sum_{\delta<y_i<1}y_i(1-y_i)^2
             \le193(\log M) X\min(D,1).                           \tag{62}
\]
最后一项同时用 (59) 中的实际平方偏差和与总热权。截在 1 的上端由这个导数选择得到。

从首次达到 \(M/10\) 积分到首次达到 \(M\)，只用这一段的同一个 \(\delta\) 和 \(L_M\)。由 (61)、(62) 及期间 \(X\le M\)，
\[
      \int_{t_{j-1}}^{t_j}\min(D,1)\,dx
         \ge\frac{7/30-M^{-9/40}}{193\log M}.                     \tag{63}
\]
每个足够大的整数 \(j\) 在 \(M(Y)\ge10^j\) 时都给一个这样的区间。对 \(j\) 求和，误差绝对可和，主项是 \(c_0\sum 1/j\)。有界的初段统一并入常数，证明 (57)。

## 3　不用热秩的验收

若无共同隙，按 [第 89 轮 THREE (15)](../../2026-12-13/physical-seed89/THREE.md) 的第一行，对每个 \(x\) 有
\[
       D\ge \log(1+D)>2^{-171}X^{-7} .
\]
也可用本卷 [CUBE (7)](CUBE.md) 的 \(\nu=1\)。若 \(M(Y)<Y^{1/14}\)，则
\(A(Y)>2^{-171}\sqrt Y\)；其余情形直接应用 (57)。这就证明 (58)。只有最后这个反推使用无共同隙假设，(57) 只用形状有序比较与完整真空归一。

也可只累计对数曲率
\(\log(1+D)=\log Z_1+\log Z_3-2\log Z_2\)，因
\(\log(1+D)\ge(\log2)\min(D,1)\)，无隙时它的积分至少为 \((\log2)c_0\log\log Y-O(1)\)。在普通短圆上若只作对径读数，则 (8) 另给 \(D=\chi^2(p_2\Vert p_1)\)。上述三种形式均未把未知的体积常数作为数据。

## 4　加强有符号原作用条件

现在另采用 [RESPONSE](RESPONSE.md) 和 [BLOCKS (47)](BLOCKS.md) 的前提。对任意固定 \(\theta>0\)，若无共同隙，则有
\[
     \boxed{\quad
     B_\theta(Y)\ge\log Y+(\theta c_0-1)\log\log Y-O_\theta(1).
     \quad}                                                        \tag{64}
\]
特别地，固定 \(\theta=2000\)，只要沿一列
\(B_{2000}(Y)\le\log Y+O(1)\) 即足够。使用 \(\theta=1\) 时，系数 \(1-c_0\) 比 (54) 中的次级系数 1 更小。

证明。令 \(L=\log X(0)+B_\theta(Y)\)，\(T(x)=\int_0^x D\)。则 \(\log X(x)+\theta T(x)\le L\) 对 \(0\le x\le Y\) 成立。若 \(L\ge2\log Y\)，所需下端对充分大 \(Y\) 成立。其余情形 \(T(Y)\le2\log Y/\theta\)。在 \(X\le\sqrt Y\) 处 \(\int XD\) 总量至多 \(2\sqrt Y\log Y/\theta\)。在 \(X>\sqrt Y\) 处由 (57) 已有 \(T(x)\ge c_0\log\log Y-O(1)\)。故这部分的 \(\int XD\) 至多
\[
    \int_{\{T\ge c_0\log\log Y-O(1)\}} e^{L-\theta T}\,dT
                   \le C_\theta e^L(\log Y)^{-\theta c_0}.
\]
而由 (47) 的逆否，全部积分至少 \(2^{-150}Y/\log Y\) 最终成立。比较即得 (64)。
