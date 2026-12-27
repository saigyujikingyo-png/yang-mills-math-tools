# 同一有限正时间区间的线性行和逆 Gram 极限

取 \(C(t)=\int_0^\infty e^{-tE}d\omega(E)\)，正测度非零，所有 \(t>0\) 有限。记 \(m=\inf\operatorname{supp}\omega\)。[物理曲线](READER.md)满足这些条件。本文中各阶使用本阶自己的节点，不要求嵌套。用到的正交化与 [Borwein、Erdélyi、Zhang 的 Müntz–Legendre 系统](https://doi.org/10.1090/S0002-9947-1994-1227091-4) 同源，以下给出需要的推导。

## 1　节点只需彼此不同

取任一阶 \(n\)，实数 \(0<l\le t_i\le u<\infty\) 两两不同，\(l,u\) 不随阶数变。记 \(S_j=\sum_{i=1}^j t_i\)，定义
\[
  f_j(E)=\sqrt{2t_j}\sum_{i=1}^j r_{ij}e^{-t_i E},\qquad
  \sum_{i=1}^j\frac{r_{ij}}{z+t_i}
       =\frac1{z+t_j}\prod_{i<j}\frac{z-t_i}{z+t_i}.             \tag{52}
\]
取留数得到有理节点上的有理系数。右端在 \(t_i\)（\(i<j\)）为零，故与前面的指数正交。最后一个留数乘右端在 \(z=t_j\) 的值等于 \(1/(2t_j)\)，故 \(f_j\) 在 \(L^2(\mathbb R_+,dE)\) 的范数一。由无穷处首项 \(f_j(0)=\sqrt{2t_j}\)。写
\(K_n(E)=\sum_{j\le n}f_j(E)^2\)，这是在该指数空间内的点值泛函范数平方。右移任意长度使这个空间不变，且在半直线上收缩，故
\[
                  K_n(E)\le 2S_n\quad(E\ge0).                  \tag{53}
\]

把 (52) 在无穷处展开，代入负实变量得
\[
 \frac{f_j(-x)}{\sqrt{2t_j}}=\sum_{k\ge0} c_{jk}\frac{x^k}{k!},
 \qquad
 \sum_{k\ge0}c_{jk}z^k=\frac1{1-t_jz}\prod_{i<j}\frac{1+t_i z}{1-t_i z}.
\]
取对数，幂系数全非负，线性系数 \(2S_j-t_j\)。故 \(f_j(-x)>0\) 在 \(x\ge0\) 非降。对固定 \(x>0\)，一致于所有节点排法，
\[
 \log f_n(-x)=2\sqrt{2x S_n}+O_{x,l,u}(\log(n+1)),\qquad
 \log K_n(-x)=4\sqrt{2x S_n}+O_{x,l,u}(\log(n+1)).                \tag{54}
\]
下端取 \(k=\lfloor\sqrt{x(2S_n-t_n)}\rfloor\) 和
\(c_{nk}\ge(2S_n-t_n)^k/k!\)，用 Stirling。上端对所有 \(j\) 取 \(z=\sqrt{x/(2S_n)}\)，最终 \(uz<1/2\)。生成函数对数至多 \(2S_n z+O(u^2z^2+nu^3z^3)\)，各 \(c_{jk}\) 至多该函数值乘 \(z^{-k}\)。求和再乘 \(\exp(x/z)\) 即得。\(x=0\) 的情形直接用 (53) 的等号。

## 2　每阶一行

固定 \(s>0\) 和试探阈值 \(b>0\)。令 \(b_n\to b\) 且 \(0<b_n\le b\)，取
\[
   Y_n=\sqrt{t_n/S_n}\sum_{i=1}^n r_{in} e^{b_n t_i}
                               \frac{C(s+t_i)}{C(s)} .
\]
则
\[
 \boxed{\displaystyle
      \lim_n\frac{\log(2+Y_n)}{\sqrt{S_n}}=2\sqrt{2(b-m)_+}.}    \tag{55}
\]
若 \(m\ge b\)，每一行 \(|Y_n|\le1\)。反过来只需一个无界阶列上 \(Y_n\le1\)，甚至只需其 \(\log(2+Y_n)=o(\sqrt n)\)。带严格余量的指数上端
\(\liminf \log(2+Y_n)/\sqrt{S_n}\le c<2\sqrt{2b}\)
也给 \(m\ge b-c^2/8>0\)。

事实上 \(Y_n\) 是在概率测度 \(e^{-sE}d\omega/C(s)\) 下取
\(f_n(E-b_n)/\sqrt{2S_n}\) 的均值。对 \(E\ge b_n\) 整份积分在 \([-1,1]\) 中。其余部分非负，以 \(x=(b-m)_+\) 在 (54) 上控。若 \(m<b\)，对任意 \(0<x<b-m\)，固定 \(m+\epsilon<b-x\) 的窗 \([m,m+\epsilon)\) 有固定正概率，最终该区被积函数 至少为 \(f_n(-x)/\sqrt{2S_n}\)。依次取下极限和 \(x\uparrow b-m\)。此处不需要 (50)，允许阈点原子或任意稀小泄漏。

例如取有理 \(b>0\)、\(s=1\)、\(t_i=1+i/n\)，
\(b_n=n\log(1+b/n)\)。这给**单份有理行**
\[
       \sum_{i=1}^n r_{in}(1+b/n)^{n+i} C(2+i/n)
                      \ \le\ \lceil\sqrt{S_n/t_n}\rceil C(1).  \tag{56}
\]
全在 \([1,3]\) 中。每阶只用同一被插入的实词，不用各节点间乘积。左端相对 \(C(1)\) 的容许读数绝对误差可取 \(e^{o(\sqrt n)}\)，这是合并行的误差。各个时点的单独误差若不能抵消，须乘系数绝对值求和。因 \(b_n\le b\) 和 (55)，任一无界阶列上成立与 \(m\ge b\) 等价。对 [READER](READER.md) 给每相 \(\Delta_\xi\ge b/2\)。任意给定开时间区间内也可先取有理 \(s\) 和小的有理 \(v>0\)，用 \(v(1+i/n)\) 作节点及 \(b_n=(n/v)\log(1+bv/n)\)。只读 \(s\) 及 \(s+t_i\)。

## 3　一张正矩阵即可读出阈值

假设 (50)，即 \(r>m\) 时 \(d\omega\ge c_r\,dE\) 在 \(E\ge r\) 成立。定义
\[
    G_n=(C(t_i+t_j))_{i,j\le n},\qquad
    \mathcal K_n=C(2l)\mathbf1^*G_n^{-1}\mathbf1 .
\]
\(G_n\) 严格正定，因为指数线性无关。归一的 \(C(2l)\) 也可换成任何同表固定正读数。则
\[
               \boxed{m=\lim_n\frac{\log^2\mathcal K_n}{32S_n}.} \tag{57}
\]
证明从 \(\mathcal K_n/C(2l)=\sup_p |p(0)|^2/\int|p|^2d\omega\) 出发，其中 \(p\) 遍历 (52) 的指数空间。分母至少 \(c_r\int_r^\infty |p(E)|^2dE\)，上端即 \(K_n(-r)/c_r\)。从下取 \(0<\epsilon<l\)，以 \(t_i-\epsilon\) 作节点，记相应的 \(K_n^\epsilon,S_n^\epsilon=S_n-n\epsilon\)。令 \(p(E)=e^{-\epsilon E}v(E-m)\)，其中 \(v\) 在平移过节点后的空间中，半直线 \(L^2\) 范数一，且 \(|v(-m)|^2=K_n^\epsilon(-m)\)。由 (53) 分母至多 \(2S_n^\epsilon C(2\epsilon)\)。故
\[
 \frac{K_n^\epsilon(-m)}{2S_n^\epsilon C(2\epsilon)}
       \le \mathcal K_n/C(2l)\le \frac{K_n(-r)}{c_r}.
\]
用 \(S_n^\epsilon\ge(1-\epsilon/l)S_n\)，先取 \(n\to\infty\) 的上下极限，再 \(\epsilon\downarrow0,r\downarrow m\)。当 \(m=0\) 时左端为常数，故同样成立。

因此令
\[
              D_n=\inf_{\sum_i c_i=1}
                \frac{\sum_{ij}\overline{c_i}c_j C(t_i+t_j)}{C(2l)}
                    =\mathcal K_n^{-1}.                        \tag{58}
\]
只要能在任意无界子列上以一个固定 \(c>0\) 证明 \(D_n\le\exp(-c\sqrt{S_n})\)，即得 \(m\ge c^2/32\)，每相 \(\Delta_\xi\ge c^2/64\)。这个方向仅用 (50) 和 (54) 的上估计。可预先指定一组系数，再以真空正平方直接检验。在无隙模型中，任何非零的有限表都会有正 \(D_n\)，且 \(-\log D_n=o(\sqrt n)\)。例如 \(C(t)=1/t\)，恰有 \(\mathcal K_n=2 S_n C(2l)\)。

还有一个不用逆的等价版本。取每阶同样的节点，把 \(f_j\) 视为一行已知系数。令
\(p_j(E)=\sum_i r_{ij}\exp(t_i b)\exp(-t_i E)\)。
对 \(m\ge b\)，有
\(\int e^{-sE}|p_j(E)|^2d\omega(E)\le(S_j/t_j)C(s)\)
对每阶成立。对 \(m<b\)，同一平方的对数除 \(\sqrt{S_j}\) 趋于 \(4\sqrt{2(b-m)}\)，下端直接限制到阈下带。也可用 \(b_n\) 实现全有理系数。前一行在原格只需一张正反射平方。该式无须 (50)。

## 4　误差的尺度

(55) 和 (57) 是确定性极限。对于 (56) 若单点相对 \(C(s)\) 的误差界是 \(\epsilon_i\)，合并误差至多
\(\sum_i |r_{in}|(1+b/n)^{n+i}\epsilon_i\)，以及右侧的读数误差。对 (58) 单条冻结向量的合并误差相应要乘两份系数。倒数法不允许把统计置信区间中最小的矩阵直接求逆，尤其不能用负小特征值制造大的逆数。

此处的根号阶与 \(S_n\) 的线性依赖说明所需的是固定开区间内**随阶改善的原行**。给有隙曲线加一个再小的正无隙分量，每个固定有限深度都可任意接近原数据，但 (55) 的极限变成 \(2\sqrt{2b}\)，(57) 变成零。这个例子也排除从单一有限圆相对误差直接推出统一结论。没有取得指定 Wilson 曲线的严格指数余量。
