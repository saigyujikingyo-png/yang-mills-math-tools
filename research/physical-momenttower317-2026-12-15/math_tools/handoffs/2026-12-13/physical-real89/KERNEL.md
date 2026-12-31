# 正时间实格核的定量比较

在 [WINDOW (W4)](WINDOW.md) 和 [HOLONOMY (H5)](HOLONOMY.md) 的分母与分子中，有时短的补弧变长，有时还把端片乘上中心平移。下述估计不需先做紧性提取。它对每个温度和每个有限原格给出误差。实格外的分数幂只用于谱解析性。

## 1　假设与结论

原格时间步为 \(h=1/d_N\)。令 \(g_t\) 为按某一正标量的 \(t\) 次幂归一的实对称正半定转移，谱写作 \(e^{-tE_i}\)，\(E_i\ge0\)。零谱忽略。假设 \(g_t\) 只在格点 \(t\in h\mathbb N_{>0}\) 需要有非负核，固定正时间的迹有上端。常见选择为 [WINDOW](WINDOW.md) 的 \(H_0^{t/u}\)，此时 \(\operatorname{Tr}H_0^2=1\)，即使先有静态磁背景也适用。

给定 \(a>0\) 与 \(b>0\)，只要求 \(n=b/h\) 是整数。取 \(0<d\le\min(a,b)/16\)，沿用 [WINDOW §2](WINDOW.md) 的记号
\[
 F(x)=\sum e^{-dE_i}\psi_i(x)^2,\quad A=\operatorname{Tr}g_d,\quad
 d\nu(x)=F(x)\,dx/A,\quad
    k_t(x,y)= A g_t(x,y)/\sqrt{F(x)F(y)} .
\]
这里直接在原坐标中用 \(\nu\)。舍弃 \(F=0\) 的点。在 \(\Re t>d\)，核 \(k_t\) 关于 \(t\) 解析且模至多 \(A\)，由带权正交基 Cauchy 即得。卷积使用概率 \(\nu\)。等式对几乎每一对端点都成立。若按特征坐标的级数定义代表，则每个 \(F\) 有限正的点对都可作卷积。格点正性只需几乎处处。

写
\[
 q=\max\left(\tfrac12,\
       \max_{b/3\le t\le 2b/3}
              \left|\frac{a/2-t}{a/2+t-2d}\right|\right)<1 .
\]
对 \(n\ge32\) 与 \(1\le m\le\lfloor n/32\rfloor\)，有
\[
 \boxed{\quad
        |k_a(x,y)|\le A^2 q^m+
                 2\sqrt2\, A\,1024^m\,\sqrt{k_b(x,y)} .
       \quad}                                                       \tag{K1}
\]
因而令
\(\gamma=\min(1/4,|\log q|/(4\log1024))\)，\(c=|\log q|/32\)，则
\[
          |k_a(x,y)|\le C(1+A)^2
                     [k_b(x,y)^\gamma+e^{-c\,b d_N}].             \tag{K2}
\]
\(C\) 可取绝对常数。\(\gamma,c\) 在长宽比的任一正紧集上可统一。没有把有限格上一个短时的精确零点判为所有正时间的精确零点。

## 2　离散读数与解析插值

先证一个标量估计。设 \(f\) 在半平面 \(\Re t>d\) 解析且模 \(\le1\)，在
\[
           \mathcal T=\{kh:b/3\le kh\le 2b/3\}
\]
至少四分之一的点上 \(|f|\le\varepsilon\)。则
\[
                   |f(a/2)|\le q^m+2\cdot1024^m\varepsilon .      \tag{K3}
\]
因为 \(\#\mathcal T\ge n/4\)，好点数 \(L\ge n/16\)，按升序每隔 \(\lfloor L/m\rfloor\) 个序号取一点，共取 \(u_1<\cdots<u_m\)。间隔满足 \(u_j-u_i\ge(j-i)b/(32m)\)。置
\[
      B_i(z)=\prod_{j\ne i}\frac{z-u_j}{z+u_j-2d},\qquad
         I(z)=\sum_i f(u_i)B_i(z)/B_i(u_i).
\]
每个因子模至多一，且
\[
    |B_i(u_i)|\ge (3/(128m))^{m-1}(i-1)!(m-i)!
               \ge(3/(512e))^{m-1}.
\]
后一步由 \(\binom{m-1}{i-1}\le2^{m-1}\) 及 \(k!\ge(k/e)^k\)，\(m=1\) 直接取空积。由 \(m\le2^{m-1}\)、\(e<3\) 得 \(\|I\|_\infty\le1024^m\varepsilon\)。\(f-I\) 在选定各点为零。在半平面每次除去一个相应 Blaschke 因子不会增大上确界，由把其零点送到圆盘原点的 Schwarz 引理。故
\(|f(a/2)-I(a/2)|\le(1+\|I\|_\infty)q^m\)，即 (K3)。

固定 \(x,y\)，在卷积中令
\[
       f_z(t)=k_t(x,z)/A,\quad g_z(t)=k_t(z,y)/A,\qquad
       u(z)=\frac1{\#\mathcal T}
                   \sum_{t\in\mathcal T}f_z(t)g_z(b-t).
\]
在这些格点上因子均非负，\(\int u\,d\nu=k_b(x,y)/A^2\)。对几乎每个 \(z\)，至少一半的分点上乘积不超过 \(2u(z)\)。所以 \(f_z\) 在至少四分之一分点上模不超过 \(\sqrt{2u(z)}\)，或 \(g_z\) 有此性质，因为 \(b-\mathcal T=\mathcal T\)。对其中一个用 (K3)，另一个仅用模 \(\le1\)。在 \(a/2,a/2\) 卷积并对 \(\sqrt u\) 用 Cauchy，即得 (K1)。不要求选点规则关于 \(z\) 可测，因为最终的逐点界只含可测的 \(u(z)\)。

对 \(0<k_b<1\)，把 \(\lfloor\log(1/k_b)/(4\log1024)\rfloor\) 截入 \([1,\lfloor n/32\rfloor]\) 取为 \(m\)。则 \(1024^m\sqrt{k_b}\le1024 k_b^{1/4}\)，\(q^m\le2(k_b^\gamma+q^{n/32})\)。\(k_b=0\) 时取最大 \(m\)，\(k_b\ge1\) 时直接用 \(A\)，得 (K2)。对 \(n<32\) 同样可增大绝对常数用 \(A\)。

## 3　弧替换和带中心缝的尾

若 \(a,b,c'\) 均为正格时间，\(d\le\min(a,b,c')/16\)，则
\[
  \int k_a[k_{c'}-M k_b]_+\,d\nu d\nu
       \le C(1+A)^3\big[(A/M)^\gamma+e^{-c\,b d_N}\big].          \tag{K4}
\]
事实上正部非零只在 \(k_b\le A/M\)，用 (K2) 控制 \(k_a\)，分子只用 \(k_{c'}\le A\)。特别，若将分子换为 \(k_{c'}(x,U y)\)，且 \(U\) 保持 \(F\) 及原片参考测度，则同一个 (K4) 原样成立。故它分别给 [WINDOW (W4)](WINDOW.md) 及 [HOLONOMY (H5)](HOLONOMY.md) 的截尾，常数对固定正时间、固定横截面由 (Q1) 及所需的磁背景正比下端控制。大横截面时 \(A\) 可以随体积指数增加，本估计没有提供低温或大体积的小上端。
