# 同一个无隙对照如何区分几何

以下比较的是**最坏的全部方向**，允许任意至多 k 个互异半径，系数可有两种符号。时间缓冲 T、最大允许半径和母词不变。所有极限都在原格逐表匹配之后。\(x=TM\)。用 [ORDER](../radial-contrast/ORDER.md) 的单源假设 \(d\nu(M)=M J(M)dM,\ J\ge0\) 非减，非零且有适当缓冲。把原双距离的最小份额记作 \(\eta_k^{\rm old}\)，[多距离](SCALES.md)的记作 \(\eta_{k,m}\)。等号与匹配上端在真无质量自由标量 \(\partial_z^l\phi\) 中证明，l 是任意固定非负整数。特别 l=3 保持正时间缓冲下的五阶逆能量矩有限。

## 1　结论

对无质量对照，用自然对数，有
\[
 \lim_{k\to\infty}(\log\log k)\eta_k^{\rm old}=\log 2,\qquad
 \eta_{k,m}\asymp_{m,l,a}(\log k)^{-2m}\quad(m\text{ 固定}),            \tag{6}
\]
\[
 \lim_{k\to\infty}\frac{\log \eta_{k,\infty}}{(\log\log k)^2}
                    =-\frac1{2\log a}.                               \tag{7}
\]
在一般单源假设下保留下极限或下界。前式细化了原双距离的量级。后一式另给增长阶方法，所需变量仍是同一圈表的时间或空间平移。单个有限 k 的正值均不能认证正质量。

还有一个相反的效应。若原双距离中把 2 换成 \(a_k\ge1\)，且 \(\log a_k/\log\log k\to\theta\in[0,\infty]\)，则无质量对照满足
\[
 \lim_k\inf_{\le k\ \text{圈}}(1-C_{a_k}/A)=\min(\theta,1).             \tag{8}
\]
特别 \(a_k=\sqrt{\log k}\) 可使同一无隙源也出现 1/2 的渐近份额。只要改变位移，先前固定几何的判据就需重校。

## 2　通用下端

各乘子关于 x 非减。按 ORDER 第 1、2 节的全正行列式与变号论证，可去掉非减 J，再把最弱圈表换成次数小于 k 的 \(x^2\) 多项式，并用对称权 \(\operatorname{sech}x\) 下界其均值。半径趋零的合流反向逼近只对所用**原权**进行。后一个替代权只用于下端。按其式 (6) 与调和数界，将 \(|x|\le t\) 的质量上端写为
\[
             C t H_{2k}\exp(C t H_{2k}) .
\]
因此 \(t=c_0/\log k\)，足够小的固定 \(c_0>0\)，可使外侧至少一半。取 \(t=1/(\log k\,\log\log k)\) 则外侧为 \(1-o(1)\)。代入主稿的 \(1-K_0(2t)/K_0(t)\sim\log2/\log(1/t)\)、式 (2) 的小 x 等价，以及 \(K_0(a_k t)=(\log(1/(a_k t)))_++O(1)\)，分别给 (6)、(8) 下端。固定 m 的幂率用第一种 t。

对 (7) 需先知 \(d_\infty\) 的小 x 量级。取 \(L=\log(1/x),\ q=a^2\)。由 \(d_\infty\le B_m x^{2m}\)，取 \(m=\lfloor L/\log q\rfloor\)，得
\[
                 \log d_\infty(x)\le-L^2/\log q+O(L\log L).
\]
反向，在乘积积分中只留 \(x/2\le u\le x\)，则 \(v\ge x/4\)，所占原质量至少常数除以 L。取 \(n=\lceil(L+C)/\log q\rceil\)，固定足够大 C，独立指数和在 n 之后的平均小于 \(x/16\)，故以至少一半概率不超过 \(x/8\)。前 n 个各不超过 \(x/(8n)\) 的概率至少
\[
 \prod_{j=1}^n\frac12\min\{1,(q^j-1)x/(8n)\}.
\]
对充分小 x，最大括号内的第二项也趋零。取对数，使用 \(\sum_{j\le n}\log(q^j-1)=n(n+1)\log q/2+O_q(1)\)，下端为 \(-L^2/(2\log q)-O_q(L\log L)\)。两份概率相乘得到
\[
                  \log d_\infty(x)=-L^2/\log q+O_q(L\log L).          \tag{9}
\]
故用 \(t=c_0/\log k\) 证明 (7) 下端。

## 3　匹配的上端

在无质量源的真实权 \(x^{2l+1}K_0(x)\,dx\) 中取
\(f_b(x)=\operatorname{sinc}(Lx)^{2b},\ L=\log k/(8\pi b)\)，其中 sinc 为 \(\sin y/y\)。[ORDER 的生成函数构造](../radial-contrast/ORDER.md)用 \(2b\) 份均匀频率的卷积，取偶次数至 \(2k-2\)。最大角频率恰为 \(2bL\)。[Meixner–Pollaczek 生成函数](https://dlmf.nist.gov/18.23#E7)在较宽 sech 权给出的余项是 \(O(e^{-c\sqrt k})\)，常数不随 b 增大，因频率混合总质量仍为一。原权相对宽权有界，所有乘子在 [0,1]，故误差足以覆盖下列比值。最后再由实际互异半径逼近每个偶多项式。

固定 \(b>l+1\)，置 \(y=Lx,\ w_b=y^{2l+1}\operatorname{sinc}(y)^{4b}\)。原分母乘 \(L^{2l+2}/\log L\) 后趋 \(\int w_b\)。用 \(K_0(y/L)\le C+\log L+|\log y|\) 作支配。旧分子乘 \(L^{2l+2}\) 后趋 \(\log 2\int w_b\)，用 K 差有界。对 (8)，\(K_0(a_k y/L)/\log L\to(1-\theta)_+\) 对每个 \(y>0\) 成立，且被未移位项控制。固定 m 时改取 \(b>l+m+1\)，用 \(d_m\le B_m x^{2m}\)，对多出的 \(y^{2m}\) 仍可积，得 (6)。

最后令 \(m=\lfloor\log\log k/\log q\rfloor,\ b=m+l+2\)。虽 b 变化，原分母至少为 \(c_l L^{-2l-2} b^{-l-1}\log L\)，只需在 \(0<y<b^{-1/2}\) 用 \(\sin y/y\ge1-y^2/6\)。分子上端用 \(d_\infty\le d_m\le B_m x^{2m}\)。在 \(y<1\) 用 sinc 模至多一，在 \(y\ge1\) 用 \(1/y\)，整体至多 \(C_l B_m L^{-2l-2-2m}\log L\)。因此
\[
 \log\eta_{k,\infty}\le
 m(m+1)\log q-2m\log L+O_l(\log b)
 =-\frac{(\log\log k)^2}{\log q}+o((\log\log k)^2).
\]
这里 \(\log L=\log\log k-O(\log\log\log k)\)。指数小的逼近误差相对上述上界及分母下界都趋零。与 (9) 相合。无需主张在给定整数 k 上已经进入渐近区。

## 4　可复算的有限表

取变量 \((x/2)^2\)，第 i,j 个矩令 \(n=i+j+l+1\)。\(\int_0^\infty x^{2n-1}K_0(x)\,dx=4^{n-1}((n-1)!)^2\)，由乘积积分分离可得。去掉公共因子，A 的元为 \(((n-1)!)^2\)，R 的元为
\[
               ((n-1)!)^2 P_m(q^{-n}).
\]
注意这是各个**矩阵元**的因子，不能省去非对角项。对双距离改用 \(1-q^{-n}\)。[有理工具](radial.py)检验两个矩阵差的正定性并二分，无需浮点求逆。这些是无质量对照的精确小表区间，不能称为 Wilson 观测。
